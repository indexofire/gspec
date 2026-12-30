"""The cluster-screening core models and engine seam (no I/O; math in
``cluster/math.py``).

One batched minimap2 ``asm20`` invocation per input file (query = sample
contigs, target = the cluster db's locus FASTA — the reads-mode target
orientation), then per-gene and per-locus coverage / identity from the cs
walk. Loci are ranked (coverage desc, identity desc, covered bp desc, id
asc) and the rank-1 locus becomes the file's ``best`` call when its coverage
reaches ``min_cluster_cov`` (kaptive-style confidence floor; below it no call
is made). Records from multiple contigs union naturally, so loci fragmented
across contigs still screen as present. Cluster screening takes assembly
FASTA only — reads mode rejects cluster databases. The multi-file
orchestration and rendering fan-out live in ``screening/cluster.py``.
"""

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from pydantic import BaseModel, Field, ValidationError

from gspec.align.minimap2_run import iter_minimap2
from gspec.align.paf import PafRecord
from gspec.cluster.gbfeatures import FeaturesDocument, LocusFeatures
from gspec.cluster.gene_families import load_gene_families
from gspec.cluster.locus_map_models import LocusMap
from gspec.cluster.math import (
    CsRun,
    Verdict,
    gene_verdict,
    intersect_coverage,
    locus_sort_key,
    parse_cs,
)
from gspec.cluster.profile import CoverageMode
from gspec.db.core import Database
from gspec.errors import DatabaseError, GspecError
from gspec.filecache import path_stamp
from gspec.typing.models import TypingDocument, read_typing_document
from gspec.typing.results import PhenotypeDetail, SchemeCall


class ClusterParams(BaseModel, frozen=True):
    """Parameters for one cluster-screening run; ``preset`` is always asm20
    (the vpautils engine's choice) and is recorded verbatim in the params
    block of gspec.cluster/1."""

    db: str
    preset: str = "asm20"
    coverage_mode: CoverageMode = "primary"
    fallback_evidence: bool = False
    min_gene_cov: float = Field(default=90.0, ge=0.0, le=100.0)
    min_gene_id: float = Field(default=90.0, ge=0.0, le=100.0)
    min_cluster_cov: float = Field(default=96.0, ge=0.0, le=100.0)
    secondary_alignments: int | None = Field(default=None, ge=1)
    secondary_ratio: float | None = Field(default=None, ge=0.0, le=1.0)
    locus_typeable_coverage: float | None = Field(default=None, ge=0.0, le=100.0)
    locus_typeable_identity: float | None = Field(default=None, ge=0.0, le=100.0)
    locus_quality_min_coverage: float = Field(default=80.0, ge=0.0, le=100.0)
    locus_quality_min_identity: float = Field(default=90.0, ge=0.0, le=100.0)
    locus_quality_max_missing_genes: int = Field(default=3, ge=0)
    locus_quality_max_extra_panel_genes: int = Field(default=2, ge=0)
    threads: int = Field(default=1, ge=1)


class GeneCall(BaseModel, frozen=True):
    """One gene's screen against a locus (features coordinates, 1-based)."""

    gene_id: str
    start: int
    end: int
    strand: str
    coverage_pct: float
    identity_pct: float
    verdict: Verdict
    # Table-derived typing evidence: the alignment start as a percentage of
    # the reference marker (0.0 = the 5' end is covered).  Cluster screens
    # and reads tables leave it None; only `gspec typing` populates it.
    alignment_start_pct: float | None = None
    # Reference (subject) length in bases, when the source carries it: the
    # screen table's COVERAGE cell (`sstart-send/slen`) does, the cluster path
    # knows its loci. Feeds `best_hit.rank` length-aware ordering.
    subject_len: int | None = None
    # Anchored allele-sketch score (align/sketch.py), 0-100. Only antigen panels
    # that ship k-mer sketches produce it; it breaks near-ties that alignment
    # cannot (see `serotype_engine._family_call`).
    sketch_pct: float | None = None
    # Phase affinity (0-100): how well a locus' ENDS match this family's alleles
    # of the same antigen. `fliC` and `fljB` share the middle and differ at the
    # ends, which is how a contested locus is assigned to its real phase.
    phase_pct: float | None = None
    # The hit's locus, when the source knows it (screen JSON does): one physical
    # gene cannot be both fliC and fljB, so the phase families must not both
    # score the same interval (`serotype_engine._separate_phases`).
    contig: str | None = None


class LocusCall(BaseModel, frozen=True):
    """One locus's screen: union coverage/matches-weighted identity over all
    records' target blocks, its rank, per-gene calls, and the gene ids that
    are not fully present."""

    locus: str
    label: str
    type: str
    coverage_pct: float
    identity_pct: float
    rank: int
    genes: tuple[GeneCall, ...]
    missing: tuple[str, ...]
    kmer_hits: dict[str, float] = Field(default_factory=dict)
    # Reference locus length in bases (internal alignment-strength scoring;
    # never serialized: renderers build ClusterLocusDocument explicitly).
    length_bp: int = Field(default=0, ge=0, exclude=True)


class BestCall(BaseModel, frozen=True):
    """The best-locus summary (rank 1, coverage >= min_cluster_cov; None
    when no locus clears the floor). ``phenotype`` and ``phenotype_detail``
    stay null until the stage-3 typing evaluator fills them (databases
    without a typing.json never annotate them)."""

    locus: str
    label: str
    type: str
    coverage_pct: float
    identity_pct: float
    genes_present: int
    genes_partial: int
    genes_absent: int
    phenotype: str | None = None
    phenotype_detail: PhenotypeDetail | None = None


class ClusterReport(BaseModel, frozen=True):
    """Result of cluster-screening one sample file. ``phenotypes`` carries
    the gspec.cluster/2 per-scheme calls (set only by the multi-scheme
    path; the /1 path annotates ``best`` instead and never sets it)."""

    file: str
    best: BestCall | None
    loci: tuple[LocusCall, ...]
    phenotypes: dict[str, SchemeCall] = Field(default_factory=dict)
    locus_maps: dict[str, LocusMap] = Field(default_factory=dict)


def load_features(database: Database) -> FeaturesDocument:
    """Read the cluster db's gspec.features/1 table; a cluster-kind dir
    without a readable one is a database error (rebuild it). Cached on the
    file's freshness stamps so per-file workers share one parse."""
    path = database.path / "features.json"
    if not path.is_file():
        raise DatabaseError(
            f"cluster database {database.name} lacks features.json (rebuild it: gspec db build)",
            code="FEATURES_MISSING",
            context={"db": database.name},
        )
    stamp = path_stamp(path)
    if stamp is None:
        raise DatabaseError(
            f"cluster database {database.name} lacks features.json (rebuild it: gspec db build)",
            code="FEATURES_MISSING",
            context={"db": database.name},
        )
    return _load_features_cached(database.name, *stamp)


@lru_cache(maxsize=8)
def _load_features_cached(
    database_name: str, path: str, _mtime_ns: int, _size: int, _ctime_ns: int
) -> FeaturesDocument:
    try:
        return FeaturesDocument.model_validate_json(Path(path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError) as exc:
        raise DatabaseError(
            f"cluster database {database_name} has an unreadable features.json: {exc}",
            code="FEATURES_MALFORMED",
            context={"db": database_name},
        ) from exc
    except ValidationError as exc:
        raise DatabaseError(
            f"cluster database {database_name} has a malformed features.json: {exc}",
            code="FEATURES_MALFORMED",
            context={"db": database_name},
        ) from exc


def load_typing(database: Database) -> TypingDocument | None:
    """The cluster db's typing.json as a validated document, or None when
    the database carries none (untyped screening, stage-2 output). Cached on
    the sidecar's freshness stamps so workers share one parse per database."""
    path = database.path / "typing.json"
    stamp = path_stamp(path)
    return None if stamp is None else _load_typing_cached(*stamp)


@lru_cache(maxsize=8)
def _load_typing_cached(path: str, _mtime_ns: int, _size: int, _ctime_ns: int) -> TypingDocument:
    return read_typing_document(Path(path))


def require_typing(database: Database) -> TypingDocument:
    """The database's typing document, refusing one that carries none.

    The shared guard behind designation (`gspec typing`) and pipeline stages:
    a database built without ``--typing`` has nothing to designate from, and
    that is a typed database error, never a silent skip.
    """
    document = load_typing(database)
    if document is None:
        raise DatabaseError(
            f"database {database.name!r} carries no typing scheme"
            " (only databases built with `db build --typing` designate)",
            code="TYPING_NO_SCHEME",
            context={"db": database.name},
        )
    return document


def runs_by_locus(
    rows: Iterable[PafRecord], *, coverage_mode: CoverageMode = "primary"
) -> dict[str, tuple[list[tuple[CsRun, ...]], int]]:
    """Rows grouped by target locus: each record's parsed cs runs plus the
    first-seen tlen (the reads-mode denominator contract). Primary-only is
    the historical default; ``primary_secondary`` is the opt-in Kaptive-style
    union used by databases whose profile asks for it."""
    grouped: dict[str, tuple[list[tuple[CsRun, ...]], int]] = {}
    for row in rows:
        if coverage_mode == "primary" and not row.is_primary:
            continue
        if row.cs is None:
            raise GspecError(
                f"minimap2 row without a cs tag (cannot score cluster {row.tname})",
                code="CS_MISSING",
                context={"locus": row.tname},
            )
        grouped.setdefault(row.tname, ([], row.tlen))[0].append(parse_cs(row.cs, row.tstart))
    return grouped


@dataclass(frozen=True, slots=True)
class _LocusStats:
    """Rank-intermediate: the (unranked) locus call plus its covered bases."""

    call: LocusCall
    covered_bp: int


def _kmer_hit_fractions(
    query: Path, database: Database, covered_loci: set[str]
) -> dict[str, tuple[str, float]]:
    """Per-set hit fractions for a database carrying a ``gspec.kmerdb/1``
    sidecar: count the query's canonical k-mers once, intersect every
    declared set, and return ``{set_name: (of_locus, fraction)}`` filtered
    to sets anchored on covered loci (absent loci keep an empty map).
    Databases without the sidecar return ``{}`` — the alignment-only path
    is unchanged."""
    from gspec.cluster.kmerdb import count_fasta_kmers, read_kmerdb, set_fractions

    document = read_kmerdb(database.path)
    if document is None:
        return {}
    relevant = {name: spec for name, spec in document.sets.items() if spec.of in covered_loci}
    if not relevant:
        return {}
    codes = count_fasta_kmers(query, document.k)
    fractions = set_fractions(codes, database.path, relevant)
    return {name: (spec.of, fractions[name]) for name, spec in relevant.items()}


def _locus_call(
    locus: LocusFeatures, grouped: tuple[list[tuple[CsRun, ...]], int], params: ClusterParams
) -> _LocusStats:
    """Union coverage and matches-weighted identity over every record's
    target blocks (locus denominator = first-seen tlen), per-gene calls from
    the same run set, and the not-present gene ids."""
    runs, locus_len = grouped
    covered, matched = intersect_coverage(runs, 0, locus_len)
    coverage_pct = 100.0 * covered / locus_len
    identity_pct = 100.0 * matched / covered if covered else 0.0
    genes: list[GeneCall] = []
    for gene in locus.genes:
        g_covered, g_matched = intersect_coverage(runs, gene.start - 1, gene.end)
        gene_cov = 100.0 * g_covered / (gene.end - gene.start + 1)
        gene_id_pct = 100.0 * g_matched / g_covered if g_covered else 0.0
        genes.append(
            GeneCall(
                gene_id=gene.gene_id,
                start=gene.start,
                end=gene.end,
                strand=gene.strand,
                coverage_pct=gene_cov,
                identity_pct=gene_id_pct,
                verdict=gene_verdict(
                    gene_cov,
                    gene_id_pct,
                    min_gene_cov=params.min_gene_cov,
                    min_gene_id=params.min_gene_id,
                ),
            )
        )
    return _LocusStats(
        call=LocusCall(
            locus=locus.id,
            label=locus.label,
            type=locus.type,
            coverage_pct=coverage_pct,
            identity_pct=identity_pct,
            rank=0,
            genes=tuple(genes),
            missing=tuple(gene.gene_id for gene in genes if gene.verdict != "present"),
            length_bp=locus_len,
        ),
        covered_bp=covered,
    )


def screen_cluster_file(
    query: Path,
    database: Database,
    features: FeaturesDocument,
    params: ClusterParams,
    *,
    debug: bool = False,
    detail: bool = False,
    with_kmers: bool = False,
) -> ClusterReport:
    """Screen one assembly file: one minimap2 asm20 --cs invocation (query =
    the file's contigs, target = the locus FASTA), per-gene/locus union math,
    ranked loci, best call above min_cluster_cov. Rows are primary-only unless
    the database profile opts into ``primary_secondary`` coverage. With
    ``detail``, attach the rich best-locus map (alignment pieces, indels,
    quality) without changing compact renderers. When the database carries a
    ``gspec.kmerdb/1`` sidecar and ``with_kmers`` is true, the query's
    canonical k-mers are counted once and every declared set's hit fraction
    is attached to its ``of`` locus — the ``key_kmers`` typing component
    consumes these (SNP-level calls)."""
    row_stream = iter_minimap2(
        [(query, None)],
        database,
        read_type="asm20",
        threads=params.threads,
        debug=debug,
        nm_tags=True,
        secondary_alignments=params.secondary_alignments,
        secondary_ratio=params.secondary_ratio,
    )
    if detail:
        rows = list(row_stream)
        grouped = runs_by_locus(rows, coverage_mode=params.coverage_mode)
    else:
        rows = []
        grouped = runs_by_locus(row_stream, coverage_mode=params.coverage_mode)
    stats = [
        _locus_call(locus, grouped[locus.id], params)
        for locus in features.loci
        if locus.id in grouped
    ]
    stats.sort(
        key=lambda entry: locus_sort_key(
            entry.call.locus, entry.call.coverage_pct, entry.call.identity_pct, entry.covered_bp
        )
    )
    kmer_hits = (
        _kmer_hit_fractions(query, database, {entry.call.locus for entry in stats})
        if with_kmers
        else {}
    )
    if kmer_hits:
        stats = [
            _LocusStats(
                call=entry.call.model_copy(
                    update={
                        "kmer_hits": {
                            name: fraction[1]
                            for name, fraction in kmer_hits.items()
                            if fraction[0] == entry.call.locus
                        }
                    },
                ),
                covered_bp=entry.covered_bp,
            )
            for entry in stats
        ]
    loci = tuple(
        entry.call.model_copy(update={"rank": rank}) for rank, entry in enumerate(stats, start=1)
    )
    best: BestCall | None = None
    if loci and loci[0].coverage_pct >= params.min_cluster_cov:
        top = loci[0]
        verdicts = Counter(gene.verdict for gene in top.genes)
        best = BestCall(
            locus=top.locus,
            label=top.label,
            type=top.type,
            coverage_pct=top.coverage_pct,
            identity_pct=top.identity_pct,
            genes_present=verdicts["present"],
            genes_partial=verdicts["partial"],
            genes_absent=verdicts["absent"],
        )
    locus_maps: dict[str, LocusMap] = {}
    if detail and loci:
        from gspec.cluster.alignment import build_locus_alignment, gene_query_spans
        from gspec.cluster.locus_map import build_locus_map

        family_document = load_gene_families(database.path)
        features_by_id = {locus.id: locus for locus in features.loci}
        # Extra panel genes must come from primary alignments: a secondary
        # cross-locus hit is homology, not a second locus in the sample.
        gene_spans = {
            locus_id: gene_query_spans(features_by_id[locus_id], rows, coverage_mode="primary")
            for locus_id in grouped
            if locus_id in features_by_id
        }
        locus_maps = {
            call.locus: build_locus_map(
                call,
                build_locus_alignment(
                    features_by_id[call.locus], rows, coverage_mode=params.coverage_mode
                ),
                features,
                loci,
                family_document,
                gene_spans,
                min_coverage=params.locus_quality_min_coverage,
                min_identity=params.locus_quality_min_identity,
                max_missing_genes=params.locus_quality_max_missing_genes,
                max_extra_panel_genes=params.locus_quality_max_extra_panel_genes,
            )
            for call in loci
        }
    return ClusterReport(file=str(query), best=best, loci=loci, locus_maps=locus_maps)
