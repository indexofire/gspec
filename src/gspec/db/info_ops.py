"""The `db info` use-case: one database's provenance, literature, and caveats.

``db list`` answers "which databases exist and are they installed"; ``db
info`` answers "what is this database, where does it come from, how may I use
it, and where does it mislead". Everything it reports already exists in one of
four places, so the collector merges them instead of inventing a fifth:

- the **provider catalog** (:data:`gspec.providers.REGISTRY`) — description,
  vendor, license;
- the wheel's **``bundled.json``** (:mod:`gspec.db.bundled`) — the curated
  literature references, usage recipe, and caveats a bundled database ships
  with (``gspec.db.info_models.DbGuidance``);
- the installed **manifest** — what is actually on disk (record count, kind,
  dbtype, sha256, fetch time, typing schema, tool versions);
- an optional **``info.json``** sidecar in a database directory, for
  user-built databases that want to carry their own references/caveats.

The result is the ``gspec.dbinfo/1`` document (``db info --json``) or the
same facts as a stable ``FIELD<TAB>VALUE`` table (the default), list-valued
fields repeating their key — the agent-first shape ``db list`` established.
"""

from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from gspec import paths
from gspec.db.bundled import BundledDatabase, find_bundled
from gspec.db.info_models import DbGuidance, DbReference
from gspec.db.ops import LOCAL_VENDOR, db_list_entries
from gspec.errors import DatabaseError
from gspec.formats.csvutil import tsv_cell
from gspec.jsonio import read_json_optional
from gspec.paths import manifest_path
from gspec.providers import REGISTRY
from gspec.providers.cluster_common import ClusterProvider
from gspec.providers.common import Provider
from gspec.records import Manifest, read_manifest
from gspec.typing.models import read_typing_document, typing_schema_of
from gspec.typing.serotype_models import serotype_schema_of

INFO_FILENAME = "info.json"


class DbBuildInfo(BaseModel, frozen=True):
    """How the installed artifacts were produced (manifest provenance)."""

    tool: str
    fetched_at: str
    makeblastdb_version: str = ""
    minimap2_version: str = ""


class DbInfoDocument(BaseModel, frozen=True):
    """gspec.dbinfo/1 — one database's identity, provenance, and guidance.

    ``status`` mirrors ``db list``: ``installed`` (manifest on disk),
    ``bundled`` (ships in the wheel, materializes on first use), or
    ``available`` (fetch-time download). Provenance fields are omitted rather
    than null-filled when a source does not carry them, so a bundled panel and
    a fetched provider produce differently-shaped-but-honest documents.
    """

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.dbinfo/1"] = Field(default="gspec.dbinfo/1", alias="schema")
    name: str
    description: str
    vendor: str
    kind: Literal["gene", "cluster", "composite"]
    dbtype: Literal["nucl", "prot"]
    status: Literal["installed", "bundled", "available"]
    records: int | None = None
    destination: str | None = None
    license: str | None = None
    attribution: str | None = None
    snapshot: str | None = None
    typing_schema: str | None = None
    #: Typing scheme names the database declares, in declaration order: the
    #: values accepted by ``gspec typing --scheme NAME`` (a serotype panel
    #: renders its single ``serotype`` call).
    schemes: tuple[str, ...] = ()
    source_urls: tuple[str, ...] = ()
    note: str | None = None
    build: DbBuildInfo | None = None
    references: tuple[DbReference, ...] = ()
    caveats: tuple[str, ...] = ()
    usage: tuple[str, ...] = ()
    #: The sketch library declared beside the installed database (``mash.json``,
    #: ``gspec.sketchdb/1``) — the mash prescreen a ``gspec screen`` of this
    #: database performs — as one line: its name, how many labelled sketches,
    #: k and hash count. None when the database declares none; a declared
    #: library that does not read is said so here rather than hidden.
    sketch_library: str | None = None


def _read_guidance(directory: Path) -> DbGuidance:
    """The optional ``info.json`` sidecar of one database directory.

    A user-built database can carry its own literature and caveats; a broken
    sidecar is a typed error rather than silently ignored provenance.
    """
    path = directory / INFO_FILENAME
    guidance = read_json_optional(
        DbGuidance, path, code="DBINFO_MALFORMED", noun="database info sidecar"
    )
    return DbGuidance() if guidance is None else guidance


def _bundled_guidance(bundled: BundledDatabase | None) -> DbGuidance:
    """The wheel-declared literature/usage/caveats, or nothing."""
    if bundled is None:
        return DbGuidance()
    return bundled.metadata.guidance


def _default_usage(name: str, kind: str, typed: bool) -> tuple[str, ...]:
    """The workflow every database of this kind participates in.

    Declared guidance wins; this keeps every database's page runnable without
    each provider restating the same two commands.
    """
    if kind in ("cluster", "composite"):
        return (f"gspec screen -d {name} [FILE]... --format json",)
    if typed:
        return (
            f"gspec screen -d {name} [FILE]... -o RESULT.json",
            "gspec typing RESULT.json",
        )
    return (f"gspec screen -d {name} [FILE]... --format json",)


def _provider_guidance(name: str) -> DbGuidance:
    """Guidance declared by the provider module (empty for local databases)."""
    provider = REGISTRY.get(name)
    return provider.guidance if provider is not None else DbGuidance()


def _build_info(manifest: Manifest) -> DbBuildInfo:
    return DbBuildInfo(
        tool=f"{manifest.tool.name} {manifest.tool.version}",
        fetched_at=manifest.fetched_at,
        makeblastdb_version=manifest.makeblastdb_version,
        minimap2_version=manifest.minimap2_version,
    )


def _sketch_library(directory: Path) -> str | None:
    """The sketch library declared in an installed database directory, or None.

    A declared library that does not load is reported, not hidden: the screen
    would fail on it with the same typed error, and ``db info`` is where a
    user looks first.
    """
    from gspec.align.mash import SKETCH_FILENAME, load_sketch_library

    document = directory / SKETCH_FILENAME
    if not document.is_file():
        return None
    try:
        library = load_sketch_library(document)
    except DatabaseError as exc:
        return f"declared in {SKETCH_FILENAME} but unusable: {exc.code} ({exc})"
    return (
        f"{library.name}: {len(library.labels)} labelled sketches"
        f" (k={library.k}, {library.hashes} hashes); `gspec screen` takes each"
        " genome's nearest labels from it"
    )


def _typing_candidates(
    name: str,
    directory: Path,
    manifest: Manifest | None,
    bundled: BundledDatabase | None,
) -> list[Path]:
    """Candidate ``typing.json`` assets appropriate to the install state."""
    candidates: list[Path] = []
    installed_typing = directory / "typing.json"
    if manifest is not None:
        # Installed state reports what is on disk: never promise a wheel or
        # provider typing asset the installed directory does not carry.
        if installed_typing.is_file():
            candidates.append(installed_typing)
    else:
        if installed_typing.is_file():
            candidates.append(installed_typing)
        if bundled is not None and bundled.typing_path is not None:
            candidates.append(bundled.typing_path)
        provider = REGISTRY.get(name)
        if isinstance(provider, (Provider, ClusterProvider)) and provider.typing is not None:
            candidates.append(provider.typing)
    return candidates


def _typing_schema_of(
    name: str,
    directory: Path,
    manifest: Manifest | None,
    bundled: BundledDatabase | None,
) -> str | None:
    """The database's typing schema tag from manifest or shipped asset."""
    if manifest is not None and manifest.typing_schema:
        return manifest.typing_schema
    for path in _typing_candidates(name, directory, manifest, bundled):
        if not path.is_file():
            continue
        try:
            return typing_schema_of(path)
        except DatabaseError:
            return None
    return None


def _typing_schemes(
    name: str,
    directory: Path,
    manifest: Manifest | None,
    bundled: BundledDatabase | None,
    *,
    typing_schema: str | None,
) -> tuple[str, ...]:
    """Scheme names declared by the database's typing asset(s)."""
    if typing_schema is None:
        return ()
    if typing_schema.startswith("gspec.serotype/"):
        return ("serotype",)
    for path in _typing_candidates(name, directory, manifest, bundled):
        if not path.is_file():
            continue
        try:
            return tuple(scheme.name for scheme in read_typing_document(path).schemes)
        except DatabaseError:
            return ()
    return ()


def collect_db_info(name: str, datadir: Path | None) -> DbInfoDocument:
    """Assemble one database's ``gspec.dbinfo/1`` document.

    Resolution order for the identity fields: the installed manifest (what is
    on disk) wins over the bundled metadata, which wins over the provider
    catalog; a name that is none of those is a ``DATABASE_NOT_FOUND``. The
    datadir bootstraps on a missing root (the ``db list`` rule) so ``db info``
    works on a fresh install before anything is fetched.
    """
    root = paths.ensure_datadir(datadir)
    entry = next((row for row in db_list_entries(root) if row.name == name), None)
    if entry is None:
        raise DatabaseError(
            f"unknown database: {name} (see: gspec db list)",
            code="DATABASE_NOT_FOUND",
            context={"db": name},
        )
    directory = root / name
    bundled = find_bundled(name)
    manifest_file = manifest_path(directory)
    manifest = read_manifest(manifest_file) if manifest_file.is_file() else None
    guidance = _bundled_guidance(bundled)
    if not guidance.references and not guidance.caveats:
        # Provider-declared guidance (the catalog's own literature notes).
        provider_guidance = _provider_guidance(name)
        guidance = provider_guidance
    if manifest is not None:
        sidecar = _read_guidance(directory)
        # The database's own sidecar wins over the wheel's declared guidance
        # (a user may override a bundled panel's caveats in their datadir).
        guidance = DbGuidance(
            references=sidecar.references or guidance.references,
            caveats=sidecar.caveats or guidance.caveats,
            usage=sidecar.usage or guidance.usage,
        )
    status: Literal["installed", "bundled", "available"]
    status = (
        "installed"
        if entry.installed
        else ("bundled" if entry.source == "bundled" else "available")
    )
    typing_schema = _typing_schema_of(name, directory, manifest, bundled)
    if typing_schema is None:
        serotype_path = directory / "serotype.json"
        if (
            manifest is None
            and not serotype_path.is_file()
            and bundled is not None
            and bundled.serotype_path is not None
        ):
            serotype_path = bundled.serotype_path
        if serotype_path.is_file():
            try:
                typing_schema = serotype_schema_of(serotype_path)
            except DatabaseError:
                typing_schema = None
    typing_schemes = _typing_schemes(
        name, directory, manifest, bundled, typing_schema=typing_schema
    )
    return DbInfoDocument(
        name=name,
        description=entry.description or (bundled.metadata.description if bundled else ""),
        vendor=entry.vendor
        if entry.vendor != LOCAL_VENDOR
        else (bundled.metadata.vendor if bundled else LOCAL_VENDOR),
        kind=manifest.kind if manifest else entry.kind,
        dbtype=manifest.dbtype if manifest else entry.dbtype,
        status=status,
        records=manifest.n_records if manifest else None,
        destination=str(directory) if manifest else None,
        # A materialized bundled panel keeps the wheel-declared licence (the
        # gene build does not carry one into the manifest).
        license=(manifest.license if manifest and manifest.license else entry.license),
        attribution=(bundled.metadata.attribution or None) if bundled else None,
        snapshot=bundled.metadata.snapshotted if bundled else None,
        typing_schema=typing_schema,
        schemes=typing_schemes,
        source_urls=manifest.source_urls if manifest else (),
        note=(
            (manifest.note if manifest and manifest.note else None)
            or (bundled.metadata.note if bundled else None)
        ),
        build=_build_info(manifest) if manifest else None,
        references=guidance.references,
        caveats=guidance.caveats,
        usage=guidance.usage
        or _default_usage(
            name,
            manifest.kind if manifest else entry.kind,
            entry.typing,
        ),
        sketch_library=(_sketch_library(directory) if manifest is not None else None),
    )


def render_db_info(document: DbInfoDocument) -> str:
    """The default ``FIELD<TAB>VALUE`` rendering, one row per fact.

    List-valued fields (``REFERENCE``, ``CAVEAT``, ``USAGE``, ``SOURCE_URL``)
    repeat their key, so the table stays two-column and stream-parseable while
    ordered lists survive verbatim; a reference's DOI/URL/note rows follow
    its own ``REFERENCE`` row. Empty fields are omitted — a bundled panel that
    is not yet materialized simply has no ``TOOL`` row.
    """
    rows: list[tuple[str, str]] = [
        ("NAME", document.name),
        ("DESCRIPTION", document.description),
        ("VENDOR", document.vendor),
        ("KIND", document.kind),
        ("DBTYPE", document.dbtype),
        ("STATUS", document.status),
        ("RECORDS", str(document.records) if document.records is not None else ""),
        ("DESTINATION", document.destination or ""),
        ("LICENSE", document.license or ""),
        ("ATTRIBUTION", document.attribution or ""),
        ("SNAPSHOT", document.snapshot or ""),
        ("TYPING_SCHEMA", document.typing_schema or ""),
    ]
    rows.extend(("SCHEME", scheme) for scheme in document.schemes)
    rows.extend(
        [
            ("SKETCH_LIBRARY", document.sketch_library or ""),
            ("NOTE", document.note or ""),
        ]
    )
    if document.build is not None:
        rows.extend(
            [
                ("TOOL", document.build.tool),
                ("FETCHED_AT", document.build.fetched_at),
                ("MAKEBLASTDB_VERSION", document.build.makeblastdb_version),
                ("MINIMAP2_VERSION", document.build.minimap2_version),
            ]
        )
    rows.extend(("SOURCE_URL", url) for url in document.source_urls)
    # One block per reference, so a DOI/URL/note never floats free of the
    # citation it belongs to.
    for reference in document.references:
        rows.append(("REFERENCE", reference.citation))
        if reference.doi:
            rows.append(("REFERENCE_DOI", reference.doi))
        if reference.url:
            rows.append(("REFERENCE_URL", reference.url))
        if reference.note:
            rows.append(("REFERENCE_NOTE", reference.note))
    rows.extend(("CAVEAT", caveat) for caveat in document.caveats)
    rows.extend(("USAGE", step) for step in document.usage)
    return "".join(f"{field}\t{tsv_cell(value)}\n" for field, value in rows if value != "")
