"""Bundled databases: license-clean content shipped inside the wheel.

A bundled database is a directory ``gspec/data/dbs/<name>/`` holding a
``bundled.json`` metadata file and kind-dependent content: gene and cluster
bundles carry ``sequences`` plus their optional typing/floors/features
companions, while a composite bundle carries ``composite.json`` (and its
relative sidecars) instead of a sequence panel. Materialization replays the
standard build pipelines into the user's datadir — the gene path through
:func:`gspec.db.build_ops.perform_build`, the cluster path through
:func:`gspec.db.bundled_cluster.materialize_cluster_bundle` (which rebuilds
from the committed locus FASTA + resolved feature table via
:func:`gspec.cluster.build.build_cluster_database`), the composite path
through :func:`gspec.composite.build.build_composite` after materializing the
panels its stages name — deterministic, zero network, so a bundled database
is ready at install time with no ``db fetch``. A gene bundle may also ship the
mash sketch library its panel prescreens with (``sketch_library`` in
``bundled.json``: gzipped beside the library's ``mash.json``, unpacked into
the database directory by :mod:`gspec.db.sketch_library` — a 27 MiB sketch is
2.7 MiB gzipped).

Only gspec-curated content with clean provenance may live here (the wheel
is MIT): our own panels and public-domain / permissive sources, never GPL,
non-commercial, or third-party provider snapshots whose redistribution terms
are uncertain. Every provider database — ncbi, card, ecoh, resfinder, ... —
is fetch-on-demand only, even when its upstream license would permit a
snapshot. The typed cluster snapshot vpa_ok is a pure built-in (no provider
behind it) carrying the resolved gspec.features/1 table a completed /2
build produced; a refresh means a new snapshot riding a wheel release.
The gene build pipeline re-headers any bundled FASTA into gspec/v1 like a
custom build, so header styles round-trip.

Bundling is the exception, not the pattern, and every new bundle clears
two gates in order (the full policy lives in AGENTS.md §6): the license
gate above, then the size gate — the whole bundled root stays within a
30 MiB wheel budget, mechanically enforced by tests/test_bundled.py.
Past the budget, split a separate data wheel or keep the database
fetch-on-demand instead of inflating the ceiling.
"""

import shutil
from functools import lru_cache
from pathlib import Path
from typing import Literal

from pydantic import BaseModel

from gspec import paths
from gspec.align.mash import SKETCH_FILENAME
from gspec.db.build_ops import perform_build
from gspec.db.bundled_cluster import materialize_cluster_bundle
from gspec.db.info_models import DbGuidance
from gspec.db.sketch_library import materialize_library
from gspec.errors import DatabaseError
from gspec.fasta import iter_fasta
from gspec.filecache import Stamp, path_stamp
from gspec.paths import BUNDLED_ROOT
from gspec.proctools import note


class BundledMetadata(BaseModel, frozen=True):
    """Parsed ``bundled.json`` — the listing-facing facts for one bundle.

    ``snapshotted`` is the ISO date the wheel copy was produced from
    upstream (provenance for humans; ``db fetch`` refreshes past it).
    ``kind`` routes materialization (gene/cluster pipelines, or the
    composite recipe path; cluster bundles additionally require
    ``features.json``, composite bundles ``composite.json``). ``license``
    and ``note`` carry content provenance into the materialized manifest
    (cluster bundles); they default to empty so the gene bundles'
    metadata stays minimal. ``guidance`` is what `gspec db info` reports:
    the literature references, the intended usage recipe, and the caveats
    a caller must not skip.
    """

    name: str
    description: str
    vendor: str
    dbtype: Literal["nucl", "prot"]
    kind: Literal["gene", "cluster", "composite"] = "gene"
    snapshotted: str
    license: str = ""
    note: str = ""
    #: Required when the bundle is a *conversion* of an upstream dataset rather
    #: than gspec-curated content (AGENTS.md §6 gate 1): the upstream project,
    #: version, URL and conversion date, kept verbatim so `db info` shows it.
    attribution: str = ""
    #: The mash sketch library the database prescreens with, when the bundle
    #: ships one: the directory inside the bundle holding the library's
    #: ``mash.json`` with the sketch and the label table beside it, gzipped
    #: (``gspec.db.sketch_library``). Empty: the database declares none.
    sketch_library: str = ""
    guidance: DbGuidance = DbGuidance()


class BundledDatabase(BaseModel, frozen=True):
    """One bundled database directory plus its parsed metadata."""

    metadata: BundledMetadata
    path: Path

    @property
    def name(self) -> str:
        return self.metadata.name

    @property
    def sequences_path(self) -> Path:
        return self.path / "sequences"

    @property
    def document_path(self) -> Path | None:
        """The bundled ``composite.json`` for a composite recipe, else None."""
        document = self.path / "composite.json"
        return document if document.is_file() else None

    @property
    def kmer_path(self) -> Path | None:
        """The bundled k-mer substrate (``kmer.json``), when the bundle ships one."""
        kmer = self.path / "kmer.json"
        return kmer if kmer.is_file() else None

    @property
    def typing_path(self) -> Path | None:
        """The bundled typing spec, when the database ships one."""
        typing = self.path / "typing.json"
        return typing if typing.is_file() else None

    @property
    def floors_path(self) -> Path | None:
        """The bundled gspec.floors/1 sidecar, when the database ships one."""
        floors = self.path / "floors.json"
        return floors if floors.is_file() else None

    @property
    def screen_path(self) -> Path | None:
        """The bundled gspec.screen/1 defaults, when the database ships one."""
        screen = self.path / "screen.json"
        return screen if screen.is_file() else None

    @property
    def features_path(self) -> Path | None:
        """The bundled gspec.features/1 table — required (and checked at
        discovery) for cluster bundles, absent from gene bundles."""
        features = self.path / "features.json"
        return features if features.is_file() else None

    @property
    def profile_path(self) -> Path | None:
        """The optional gspec.cluster_profile/1 sidecar for cluster bundles."""
        profile = self.path / "cluster.json"
        return profile if profile.is_file() else None

    @property
    def gene_families_path(self) -> Path | None:
        """The optional gspec.gene_families/1 sidecar for cluster bundles."""
        families = self.path / "gene_families.json"
        return families if families.is_file() else None

    @property
    def markers_path(self) -> Path | None:
        """The optional marker metadata sidecar for a gene bundle."""
        markers = self.path / "markers.json"
        return markers if markers.is_file() else None

    @property
    def serotype_path(self) -> Path | None:
        """The optional gspec.serotype/1 profile sidecar for a gene bundle."""
        serotype = self.path / "serotype.json"
        return serotype if serotype.is_file() else None

    @property
    def subspecies_path(self) -> Path | None:
        """The optional gspec.subspecies_kmers/1 sidecar for a gene bundle."""
        subspecies = self.path / "subspecies_kmers.json"
        return subspecies if subspecies.is_file() else None

    @property
    def snp_path(self) -> Path | None:
        """The optional ``snp.json`` sidecar: per-marker base calls."""
        snp = self.path / "snp.json"
        return snp if snp.is_file() else None

    @property
    def sketch_library_path(self) -> Path | None:
        """The bundled mash sketch library's ``mash.json``, when the bundle
        ships one (``sketch_library`` in ``bundled.json``; checked at discovery)."""
        if not self.metadata.sketch_library:
            return None
        return self.path / self.metadata.sketch_library / SKETCH_FILENAME


def bundled_databases() -> list[BundledDatabase]:
    """Every bundled database, sorted by name. A directory qualifies when it
    carries ``bundled.json`` plus its kind's content: ``sequences`` for gene
    and cluster bundles (cluster metadata additionally requires
    ``features.json`` — a cluster bundle without its feature table cannot
    materialize; typed error, no silent degradation) or ``composite.json``
    for a composite recipe. A gene bundle that declares a ``sketch_library``
    must ship the library's ``mash.json`` too (its files are checked as the
    library is unpacked).

    Parsed metadata is cached by the root's immediate child snapshot
    (``bundled.json`` + directory freshness stamps), so repeated
    ``find_bundled``/``db list``/composite materialization calls do not
    re-read all 20 JSON files; malformed metadata still raises and is never
    cached. A wheel without the data dir lists nothing."""
    if not BUNDLED_ROOT.is_dir():
        return []
    snapshot: list[tuple[str, Stamp | None, Stamp | None]] = []
    for child in sorted(BUNDLED_ROOT.iterdir()):
        metadata_path = child / "bundled.json"
        if child.is_dir() and metadata_path.is_file():
            snapshot.append((str(child), path_stamp(metadata_path), path_stamp(child)))
    return list(_bundled_databases_cached(tuple(snapshot)))


@lru_cache(maxsize=8)
def _bundled_databases_cached(
    snapshot: tuple[tuple[str, Stamp | None, Stamp | None], ...],
) -> tuple[BundledDatabase, ...]:
    databases: list[BundledDatabase] = []
    for child_name, _metadata_stamp, _dir_stamp in snapshot:
        child = Path(child_name)
        metadata_path = child / "bundled.json"
        try:
            metadata = BundledMetadata.model_validate_json(
                metadata_path.read_text(encoding="utf-8")
            )
        except (OSError, UnicodeDecodeError, ValueError) as exc:
            raise DatabaseError(
                f"bundled metadata is malformed: {metadata_path}: {exc}",
                code="BUNDLED_MALFORMED",
                context={"db": child.name, "file": str(metadata_path)},
            ) from exc
        if metadata.kind == "composite":
            if not (child / "composite.json").is_file():
                raise DatabaseError(
                    f"bundled composite {metadata.name} lacks composite.json",
                    code="BUNDLED_MALFORMED",
                    context={"db": metadata.name},
                )
        elif not (child / "sequences").is_file():
            # A metadata file without content is not a database bundle; skip
            # it exactly as the pre-composite discovery did.
            continue
        if metadata.kind == "cluster" and not (child / "features.json").is_file():
            raise DatabaseError(
                f"bundled cluster database {metadata.name} lacks features.json",
                code="BUNDLED_MALFORMED",
                context={"db": metadata.name},
            )
        if (
            metadata.sketch_library
            and not (child / metadata.sketch_library / SKETCH_FILENAME).is_file()
        ):
            raise DatabaseError(
                f"bundled database {metadata.name} declares sketch_library"
                f" {metadata.sketch_library!r} but ships no {SKETCH_FILENAME} there",
                code="BUNDLED_MALFORMED",
                context={"db": metadata.name, "library": metadata.sketch_library},
            )
        databases.append(BundledDatabase(metadata=metadata, path=child))
    return tuple(databases)


def bundled_names() -> list[str]:
    """Sorted names of every bundled database."""
    return [database.name for database in bundled_databases()]


def find_bundled(name: str) -> BundledDatabase | None:
    """The bundled database called ``name``, or None when none ships."""
    return next((database for database in bundled_databases() if database.name == name), None)


def materialize_bundled(
    name: str,
    datadir: Path,
    *,
    quiet: bool = True,
    dependencies: bool = True,
) -> None:
    """Build a bundled database into ``<datadir>/name`` via its kind's
    standard pipeline (records.jsonl/sequences for gene bundles, locus
    FASTA + features.json for cluster bundles, the installed composite
    document for a composite recipe; BLAST index, typing copy, manifest
    stamped ``source: "bundled"`` — written last, as always). A gene bundle
    that ships a sketch library unpacks it beside the panel (``mash.json``
    + ``mash/``). Zero network: every input travels inside the wheel.

    A composite bundle first materializes every panel its stages name, so
    ``db setup -d cje_penner`` yields a runnable analysis database in one
    step. ``dependencies=False`` is for the staged refresh path, where only
    the composite directory itself is being replaced: its panels already
    live in the real datadir and the staged build must not duplicate them.

    An already-materialized database (manifest present) is left untouched —
    callers short-circuit on the manifest, and each path's
    DB_ALREADY_EXISTS guard turns a racing double build into a typed error.
    """
    bundled = find_bundled(name)
    if bundled is None:
        raise DatabaseError(
            f"unknown bundled database: {name}",
            code="BUNDLED_NOT_FOUND",
            context={"db": name},
        )
    if bundled.metadata.kind == "composite":
        from gspec.composite.build import build_composite, panel_names
        from gspec.composite.models import read_composite
        from gspec.db.core import discover_databases

        document_path = bundled.document_path
        if document_path is None:  # discovery guarantees this; keep the typed guard
            raise DatabaseError(
                f"bundled composite {name} lacks composite.json",
                code="BUNDLED_MALFORMED",
                context={"db": name},
            )
        document = read_composite(document_path)
        if dependencies:
            installed = {database.name for database in discover_databases(datadir)}
            for panel in sorted(panel_names(document)):
                if panel in installed:
                    continue
                if find_bundled(panel) is None:
                    raise DatabaseError(
                        f"bundled composite {name} names database {panel!r},"
                        " which is not bundled; install it first",
                        code="BUNDLED_MALFORMED",
                        context={"db": name, "panel": panel},
                    )
                materialize_bundled(panel, datadir, quiet=quiet, dependencies=False)
        note(
            quiet,
            f"materializing bundled composite {name}"
            f" ({len(document.stages)} stages) into {datadir}",
        )
        from gspec.paths import manifest_path

        destination = paths.datadir_path(datadir) / document.name
        build_composite(
            document_path,
            datadir,
            check_panels=dependencies,
            source_kind="bundled",
            # A partial directory without a certifying manifest is repaired;
            # an existing published database still refuses overwrite.
            force=destination.exists() and not manifest_path(destination).is_file(),
        )
        return
    if bundled.metadata.kind == "cluster":
        materialize_cluster_bundle(bundled, datadir, quiet=quiet)
        return
    n_records = sum(1 for _ in iter_fasta(bundled.sequences_path))
    note(quiet, f"materializing bundled database {name} ({n_records} records) into {datadir}")

    def stage_extra(build_dir: Path) -> None:
        """Every sidecar/library/k-mer write happens in the build transaction,
        so an interrupted materialization never publishes a manifest without
        its companions."""
        if bundled.markers_path is not None:
            shutil.copyfile(bundled.markers_path, build_dir / "markers.json")
        if bundled.snp_path is not None:
            shutil.copyfile(bundled.snp_path, build_dir / "snp.json")
        if bundled.serotype_path is not None:
            shutil.copyfile(bundled.serotype_path, build_dir / "serotype.json")
        if bundled.subspecies_path is not None:
            shutil.copyfile(bundled.subspecies_path, build_dir / "subspecies_kmers.json")
        if bundled.sketch_library_path is not None:
            # The library rides the bundle gzipped; it is unpacked into the database
            # directory and declared by a relative mash.json, so the datadir moves.
            materialize_library(bundled.sketch_library_path, build_dir)
        if bundled.kmer_path is not None:
            # The substrate ships as data + a JSON document; the sets themselves are
            # computed here so the bundle does not carry the packed arrays.
            from gspec.cluster.kmerdb import materialize_kmer_sets, read_kmerdb_document

            document = read_kmerdb_document(bundled.kmer_path)
            # materialize_kmer_sets rewrites kmer.json with each set's n.
            materialize_kmer_sets(build_dir, document, build_dir / "sequences")

    perform_build(
        name,
        bundled.sequences_path,
        None,
        None,
        bundled.metadata.description,
        datadir,
        force=False,
        warn=lambda message: note(quiet, message),
        quiet=True,
        typing=bundled.typing_path,
        floors=bundled.floors_path,
        screen=bundled.screen_path,
        source="bundled",
        content_license=bundled.metadata.license,
        content_note=bundled.metadata.note,
        stage_extra=stage_extra,
    )


def resolve_screen_datadir(cli_value: Path | None, db_name: str) -> Path:
    """``resolve_datadir`` for the screening lookup — except that a MISSING
    datadir is bootstrapped when (and only when) the requested database is
    bundled: the zero-network first-use path must work on a fresh machine
    where ``~/.local/share/gspec/db`` does not exist yet. Every other
    missing-datadir case keeps the typed DATADIR_NOT_FOUND error."""
    try:
        return paths.resolve_datadir(cli_value)
    except DatabaseError as exc:
        if exc.code != "DATADIR_NOT_FOUND" or find_bundled(db_name) is None:
            raise
        return paths.ensure_datadir(cli_value)
