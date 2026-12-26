"""K-mer-only cluster screening: cluster databases accept FASTQ reads.

When a cluster database carries a ``gspec.kmerdb/1`` sidecar, reads-mode
screening bypasses minimap2 entirely — the query's canonical k-mers are
counted from FASTQ, per-locus containment provides the coverage/identity
evidence, and the differential sets deliver SNP-level ``key_kmers`` calls.
No assembly needed; the same ``gspec.typing/3`` rules evaluate identically,
and output uses the cluster renderers (cluster/1 or cluster/2 for
multi-scheme typing documents).
"""

from __future__ import annotations

from collections import Counter
from datetime import UTC, datetime
from pathlib import Path

from gspec.cluster.core import (
    BestCall,
    ClusterParams,
    ClusterReport,
    LocusCall,
    load_features,
    load_typing,
)
from gspec.cluster.gbfeatures import FeaturesDocument
from gspec.cluster.kmerdb import (
    KmerDbDocument,
    containment_to_identity,
    count_fastq_kmers,
    locus_containment,
    read_kmerdb,
    set_fractions,
)
from gspec.db.bundled import resolve_screen_datadir
from gspec.engines import OutputFormat
from gspec.errors import usage_fail
from gspec.screening.contigs import find_database
from gspec.typing.cluster2 import evaluate_cluster2
from gspec.typing.engine import evaluate_typing
from gspec.typing.models import TypingDocument, uses_cluster_v2, validate_references


def screen_cluster_kmer(
    r1_paths: list[Path],
    r2_paths: list[Path] | None,
    db_name: str,
    datadir: Path | None,
    min_cluster_cov: float | None,
    output_format: OutputFormat | None,
    quiet: bool = True,
    *,
    min_breadth: float = 90.0,
    min_identity: float = 0.0,
    min_mapq: int = 0,
    threads: int = 1,
    min_depth: float = 0.0,
    min_relative_depth: float = 0.0,
    relative_to: str = "lpxA",
    all_genes: bool = False,
) -> str:
    """K-mer containment screening of FASTQ reads against a cluster db
    with a kmer substrate. Renders the cluster table/document (tsv/csv/json/md;
    cluster/2 when the typing document has several schemes), honoring the
    database's cluster profile and the reads-mode thresholds."""
    # The flags are accepted so the reads-mode guard cannot silently drop
    # them. Containment has no alignment MAPQ/depth/ratio evidence: MAPQ is
    # inapplicable, while a depth or relative-depth gate cannot be satisfied.
    del min_mapq, relative_to, all_genes
    database = find_database(resolve_screen_datadir(datadir, db_name), db_name, quiet=quiet)
    kmer_doc = read_kmerdb(database.path)
    if kmer_doc is None:
        usage_fail(
            f"cluster database '{db_name}' has no kmer.json sidecar;"
            " k-mer reads screening requires gspec db build -K"
        )
    from gspec.screening.cluster import resolve_cluster_params

    params = resolve_cluster_params(
        database,
        90.0,
        90.0,
        96.0 if min_cluster_cov is None else min_cluster_cov,
        threads,
    )
    features = load_features(database)
    typing_document = load_typing(database)
    if typing_document is not None:
        validate_references(typing_document, features)
    reports: list[ClusterReport] = []
    for idx, r1 in enumerate(r1_paths):
        r2 = r2_paths[idx] if r2_paths else None
        reads = [r1] + ([r2] if r2 else [])
        if not quiet:
            import click

            click.echo(f"K-mer screening: {', '.join(str(p) for p in reads)}", err=True)
        report = _screen_kmer_pair(
            reads,
            r1,
            database.path,
            features,
            kmer_doc,
            params,
            min_breadth=min_breadth,
            min_identity=min_identity,
            depth_gate=min_depth > 0.0 or min_relative_depth > 0.0,
        )
        if typing_document is not None:
            report = _annotate_report(report, typing_document, params)
        reports.append(report)
    return _render_reports(reports, params, typing_document, output_format)


def _screen_kmer_pair(
    reads: list[Path],
    label: Path,
    db_dir: Path,
    features: FeaturesDocument,
    kmer_doc: KmerDbDocument,
    params: ClusterParams,
    *,
    min_breadth: float,
    min_identity: float,
    depth_gate: bool,
) -> ClusterReport:
    """Count one lane-pair's reads once and build its cluster report."""
    query_kmers = count_fastq_kmers(*reads, k=kmer_doc.k)
    loci = locus_calls_from_kmers(query_kmers, db_dir, features, kmer_doc)
    best: BestCall | None = None
    if loci:
        top = loci[0]
        if (
            top.coverage_pct >= params.min_cluster_cov
            and top.coverage_pct >= min_breadth
            and top.identity_pct >= min_identity
            and not depth_gate
        ):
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
    return ClusterReport(file=str(label), best=best, loci=tuple(loci))


def _annotate_report(
    report: ClusterReport, document: TypingDocument, params: ClusterParams
) -> ClusterReport:
    """Annotate one k-mer report exactly like the cluster alignment path."""
    if uses_cluster_v2(document):
        return report.model_copy(
            update={
                "phenotypes": evaluate_cluster2(
                    report,
                    document,
                    fallback_evidence=params.fallback_evidence,
                    typeable_coverage=params.locus_typeable_coverage,
                    typeable_identity=params.locus_typeable_identity,
                )
            }
        )
    return evaluate_typing(report, document.schemes[0])


def _render_reports(
    reports: list[ClusterReport],
    params: ClusterParams,
    typing_document: TypingDocument | None,
    output_format: OutputFormat | None,
) -> str:
    """Render k-mer cluster reports with the shared cluster renderers."""
    from gspec.formats.cluster import (
        cluster_tsv_file_chunk,
        cluster_tsv_preamble,
        render_cluster_json,
    )
    from gspec.formats.cluster2 import (
        cluster2_tsv_file_chunk,
        cluster2_tsv_preamble,
        render_cluster2_json,
    )
    from gspec.formats.cluster_md import (
        cluster2_md_file_chunk,
        cluster2_md_head,
        cluster_md_file_chunk,
        cluster_md_head,
    )

    typed = typing_document is not None
    v2_document = (
        typing_document
        if typing_document is not None and uses_cluster_v2(typing_document)
        else None
    )
    fmt = output_format if output_format is not None else OutputFormat.tsv
    now = datetime.now(UTC)
    if fmt is OutputFormat.json:
        if v2_document is not None:
            return render_cluster2_json(reports, params, now=now)
        return render_cluster_json(reports, params, now=now, typed=typed)
    if fmt is OutputFormat.md:
        if v2_document is not None:
            return cluster2_md_head(params, now=now) + "".join(
                cluster2_md_file_chunk(report, v2_document) for report in reports
            )
        return cluster_md_head(params, now=now) + "".join(
            cluster_md_file_chunk(report, typed=typed) for report in reports
        )
    csv = fmt is OutputFormat.csv
    if v2_document is not None:
        return cluster2_tsv_preamble(csv=csv, noheader=False, document=v2_document) + "".join(
            cluster2_tsv_file_chunk(report, csv=csv, nopath=False, document=v2_document)
            for report in reports
        )
    return cluster_tsv_preamble(csv=csv, noheader=False, typed=typed) + "".join(
        cluster_tsv_file_chunk(report, csv=csv, nopath=False, typed=typed) for report in reports
    )


def locus_calls_from_kmers(
    query_kmers: set[int],
    db_dir: Path,
    features: FeaturesDocument,
    kmer_doc: KmerDbDocument,
) -> list[LocusCall]:
    """Per-locus LocusCall from k-mer containment: coverage = containment,
    identity = containment**(1/k) (mash ANI estimate), genes empty."""
    fractions = set_fractions(query_kmers, db_dir, kmer_doc.sets)
    calls: list[tuple[float, LocusCall]] = []
    for locus in features.loci:
        cov = locus_containment(query_kmers, db_dir, locus.id)
        if cov < 0.05:
            continue
        ident = containment_to_identity(cov, kmer_doc.k)
        kmer_hits = {
            set_name: fractions[set_name]
            for set_name, spec in kmer_doc.sets.items()
            if spec.of == locus.id
        }
        call = LocusCall(
            locus=locus.id,
            label=locus.label,
            type=locus.type,
            coverage_pct=round(cov * 100.0, 2),
            identity_pct=round(ident, 2),
            rank=0,
            genes=(),
            missing=(),
            kmer_hits=kmer_hits,
        )
        calls.append((cov, call))
    calls.sort(key=lambda pair: (-pair[0], pair[1].locus))
    return [call.model_copy(update={"rank": i + 1}) for i, (_, call) in enumerate(calls)]


def best_phenotype(loci: list[LocusCall], typing_document: object) -> str:
    """Evaluate typing schemes on the k-mer locus calls; return the first
    scheme's phenotype (the common single-scheme case)."""
    from gspec.typing.cluster2 import evaluate_cluster2
    from gspec.typing.models import TypingDocument

    assert isinstance(typing_document, TypingDocument)
    report = ClusterReport(file="kmer", best=None, loci=tuple(loci))
    phenotypes = evaluate_cluster2(report, typing_document)
    for _, call in phenotypes.items():
        if call.phenotype is not None:
            return call.phenotype
        if call.score > 0:
            return f"ambiguous ({call.score:.3f})"
    return "-"
