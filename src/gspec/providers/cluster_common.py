"""The cluster-database provider contract and its fetch pipeline (stage 3).

The kaptive shape: GBK/GFF sources that download at fetch time and build
through the cluster pipeline (locus FASTA + features.json, ``kind:
cluster``) — no transform, no records.jsonl. Split from providers/common.py
at the 250-LOC ceiling; the gene-pipeline Provider and the shared download
seam (``download_file``/``url_basename``) stay there.

Providers may declare MULTIPLE source URLs (every downloaded file is
parsed and the loci concatenated in ``source_urls`` order — the merge a
multi-reference provider needs) and may carry a committed
gspec.typing asset (``typing``), validated exactly like
``gspec db build --typing`` — a multi-scheme document resolves gene ids
first, then ``validate_references`` gates drift against the downloaded
content BEFORE any artifact is written.
"""

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

from gspec.cluster.build import (
    build_cluster_database,
    deduplicate_locus_genes,
    parse_cluster_input,
    resolve_gene_ids,
    validate_cluster_kmer_sidecar,
)
from gspec.cluster.gbfeatures import FeaturesDocument, LocusSequence
from gspec.db.info_models import DbGuidance
from gspec.db.txn import staged_database
from gspec.errors import DatabaseError
from gspec.jsonio import write_json
from gspec.paths import manifest_path
from gspec.proctools import note
from gspec.providers.common import (
    Dbtype,
    download_file,
    insecure_source_urls,
    security_note,
    url_basename,
)
from gspec.records import Manifest
from gspec.typing.models import (
    TypingDocument,
    read_typing_document,
    typing_schema_of,
    uses_cluster_v2,
    validate_references,
)


@dataclass(frozen=True, slots=True)
class ClusterProvider:
    """A GBK/GFF-backed cluster-database provider. ``vendor`` names the
    upstream maintainer organisation (Kaptive (klebgenomics), ...); ``name``
    is the database name users pass to ``--db``. ``license`` and ``note``
    land in the build manifest for provenance. Upstream licenses (e.g.
    Kaptive's GPL-3.0) must never ship inside the wheel — every cluster
    provider downloads on fetch. Cluster loci are always nucleotide, so
    dbtype is fixed. ``typing`` optionally points at a committed
    gspec.typing asset riding the wheel (gspec-authored, MIT) that
    installs with the database; None keeps the untyped kaptive behavior."""

    name: str
    description: str
    vendor: str
    source_urls: tuple[str, ...]
    license: str
    note: str
    # Committed extra GBK/GFF loci appended after the downloaded sources
    # (a provider-specific control locus, for example). These are wheel
    # assets, not downloads; their content is part of the provider build.
    extra_sources: tuple[Path, ...] = ()
    dbtype: Dbtype = "nucl"
    kind: Literal["cluster"] = "cluster"
    typing: Path | None = None
    # Optional parsed-locus transform: (loci) -> loci, applied after every
    # downloaded source is parsed and before gene-id resolution/typing/build.
    # Used by Kaptive providers that expose the source-note locus names as
    # database ids (the provenance accessions differ from the K/O names).
    transform_loci: Callable[[list[LocusSequence]], list[LocusSequence]] | None = None
    # Optional fetch-time typing generator: (loci) -> TypingDocument. The
    # document is built from the final (deduplicated, gene-id-resolved)
    # loci, validated, written as typing.json and recorded in the manifest
    # exactly like a committed provider typing asset. Mutually exclusive
    # with ``typing``.
    typing_builder: Callable[[Sequence[LocusSequence]], TypingDocument] | None = None
    # Literature references + interpretation caveats for `gspec db info`
    # (usage is synthesized from the kind).
    guidance: DbGuidance = field(default_factory=DbGuidance)
    # Optional pre-parse hook: (download workdir) -> None. Providers whose
    # upstream is a plain FASTA (not GBK/GFF) write a GFF3 here before the
    # cluster parser runs — pyrodigal CDS annotation, for example. The
    # generated file must end in .gff3 to be picked up by the parser.
    preprocess: Callable[[Path], Path] | None = None
    # Optional post-build hook: (download workdir, staged db dir) -> None.
    # Providers that need non-record sidecars (kmer.json, cluster.json,
    # extra .u64 sets) write them here AFTER the cluster build has written
    # the locus FASTA but BEFORE the manifest is stamped.
    finalize: Callable[[Path, Path], None] | None = None


def fetch_cluster_provider(
    provider: ClusterProvider,
    db_dir: Path,
    *,
    fetched_at: str,
    force: bool = False,
    quiet: bool = True,
    debug: bool = False,
) -> Manifest:
    """Download the provider's GBK/GFF sources (every URL, loci concatenated
    in declaration order) and build a kind-cluster database through the
    cluster pipeline. A declared ``typing`` asset validates exactly like
    ``gspec db build --typing`` (multi-scheme documents resolve gene ids
    first) BEFORE any artifact is written, so a spec drifting from upstream
    content fails TYPING_UNKNOWN_GENE with no half-built database. Otherwise
    the kaptive behavior is untouched: no typing model, phenotype calls stay
    null. Same guards as fetch_provider (DB_ALREADY_EXISTS, DOWNLOAD_FAILED)
    plus the cluster parser's typed input errors."""
    if manifest_path(db_dir).is_file() and not force:
        raise DatabaseError(
            f"won't overwrite existing database {provider.name} (use --force)",
            code="DB_ALREADY_EXISTS",
            context={"db": provider.name},
        )
    insecure = insecure_source_urls(provider.source_urls)
    if insecure:
        security_note(f"plain HTTP source(s), no transport integrity: {', '.join(insecure)}")
    with staged_database(db_dir) as build_dir:
        if manifest_path(db_dir).is_file() and not force:
            raise DatabaseError(
                f"won't overwrite existing database {provider.name} (use --force)",
                code="DB_ALREADY_EXISTS",
                context={"db": provider.name},
            )
        with TemporaryDirectory(dir=build_dir, prefix=".download.") as workdir_name:
            workdir = Path(workdir_name)
            for url in provider.source_urls:
                download_file(url, workdir / url_basename(url))
            note(quiet, f"downloaded {len(provider.source_urls)} source file(s)")
            if provider.preprocess is not None:
                gff3_path = provider.preprocess(workdir)
                note(quiet, f"preprocessed -> {gff3_path.name}")
            loci = _merged_loci(provider, workdir)
            if provider.transform_loci is not None:
                loci = provider.transform_loci(loci)
            note(quiet, f"parsed {len(loci)} loci from {provider.name}")
            typing_schema = ""
            typing_document = None
            typing_source = provider.typing
            if provider.typing_builder is not None:
                if provider.typing is not None:
                    raise DatabaseError(
                        f"provider {provider.name} declares both typing and typing_builder",
                        code="PROVIDER_INVALID",
                        context={"db": provider.name},
                    )
                loci = deduplicate_locus_genes(loci)
                loci = resolve_gene_ids(loci)
                typing_document = provider.typing_builder(loci)
                validate_references(
                    typing_document,
                    FeaturesDocument(loci=tuple(item.features for item in loci)),
                )
                typing_source = workdir / "typing.json"
                write_json(typing_document, typing_source)
                typing_schema = typing_document.schema_name
            elif provider.typing is not None:
                typing_document = read_typing_document(provider.typing)
                if uses_cluster_v2(typing_document):
                    loci = resolve_gene_ids(loci)
                validate_references(
                    typing_document,
                    FeaturesDocument(loci=tuple(item.features for item in loci)),
                )
                typing_schema = typing_schema_of(provider.typing)

            def stage_finalize(staged: Path) -> None:
                if provider.finalize is not None:
                    provider.finalize(workdir, staged)
                validate_cluster_kmer_sidecar(staged, typing_document, loci)

            return build_cluster_database(
                build_dir,
                name=provider.name,
                loci=loci,
                typing=typing_source,
                source_urls=provider.source_urls,
                fetched_at=fetched_at,
                typing_schema=typing_schema,
                content_license=provider.license,
                content_note=provider.note,
                quiet=quiet,
                debug=debug,
                stage_extra=stage_finalize,
            )


def _merged_loci(provider: ClusterProvider, workdir: Path) -> list[LocusSequence]:
    """Parse every cluster-input file in the workdir (declaration order).
    Source-url basenames first (preserving provider declaration order),
    then any additional .gff3/.gbk files a preprocess hook created."""
    from gspec.cluster.build import is_cluster_input

    loci: list[LocusSequence] = []
    parsed_names: set[str] = set()
    for url in provider.source_urls:
        path = workdir / url_basename(url)
        if path.is_file() and is_cluster_input(path):
            loci.extend(parse_cluster_input(path))
            parsed_names.add(path.name)
    for path in sorted(workdir.iterdir()):
        if path.name in parsed_names or not path.is_file():
            continue
        if is_cluster_input(path):
            loci.extend(parse_cluster_input(path))
    for extra in provider.extra_sources:
        loci.extend(parse_cluster_input(extra))
    return loci
