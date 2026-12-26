"""Building a composite database: several panels and methods in one artifact.

A composite database is a database directory whose ``composite.json`` describes
an analysis plan instead of a single panel:

    <datadir>/cje_penner/composite.json          # the document
    <datadir>/cje_penner/cje_penner_primers.json # relative sidecars travel along
    <datadir>/cje_penner/dbs/cje_hs_marker/      # optional bundled panels
    <datadir>/cje_penner/dbs/cje_cps_locus/

It is discovered like any other database (``gspec db list`` shows it with
``KIND=composite``), addressed like any other database (``gspec screen -d
cje_penner``), and runs all of its stages — blastn panels, minimap2 loci, k-mer
sets, in-silico PCR, mash sketch libraries — before emitting the fused typing
result. There is no
separate command and no separate namespace: composite-ness is a property of the
database directory.

``--bundle`` copies every panel the stages name into ``dbs/<panel>`` and pins
``db_root``, so the directory runs on a machine where none of those databases is
installed. Without it the stages resolve against the datadir as usual.

A mash stage's sketch library named by a relative ``library`` travels with the
document like a primer set: its ``mash.json``, sketch and label table are copied
into a directory of the same name beside the installed document, so the relative
path keeps resolving. (A mash stage without ``library`` reads the library its
``db`` database declares; ``--bundle`` copies that database's directory but not
the sketch files its ``mash.json`` names elsewhere — give such a document
absolute paths.)
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any, Literal

from gspec import paths
from gspec.align.mash import SKETCH_FILENAME, load_sketch_library
from gspec.composite.models import DOCUMENT_FILENAME, CompositeDocument, read_composite
from gspec.db import core as db
from gspec.db.txn import staged_database
from gspec.errors import DatabaseError, InputError
from gspec.paths import MANIFEST_NAME
from gspec.records import Manifest, write_manifest

BUNDLE_DIRNAME = "dbs"


def composite_document_path(name: str, datadir: Path | None) -> Path:
    """``<datadir>/<name>/composite.json`` (may not exist)."""
    return paths.datadir_path(datadir) / name / DOCUMENT_FILENAME


def composite_names(datadir: Path | None) -> tuple[str, ...]:
    """Installed composite database names, sorted."""
    root = paths.datadir_path(datadir)
    if not root.is_dir():
        return ()
    return tuple(
        database.name for database in db.discover_databases(root) if database.kind == "composite"
    )


def panel_names(document: CompositeDocument) -> set[str]:
    """The databases a composite's stages screen (PCR stages name no database,
    and neither does a mash stage that names its own sketch library)."""
    return {
        stage.db
        for stage in document.stages
        if stage.kind in ("db", "kmer") or (stage.kind == "mash" and stage.library is None)
    }


def _copy_library(source: Path, target: Path, *, document_name: str = SKETCH_FILENAME) -> None:
    """Copy a validated sketch library into ``target``, preserving nested paths.

    ``source`` may be the library directory or its document; the copied
    directory must be the exact relative path the document names, so nested
    library paths keep resolving after install. The sketch and label table
    keep their relative path under the library directory (the installed
    document is written under the caller-named ``document_name``).
    """
    library = load_sketch_library(source)
    directory = (source if source.is_dir() else source.parent).resolve()
    document_path = directory / SKETCH_FILENAME if source.is_dir() else source
    if directory == target.resolve():
        return  # the document is installed from the library's own directory
    target.mkdir(parents=True, exist_ok=True)
    shutil.copy2(document_path, target / document_name)
    for asset in (Path(library.sketches), Path(library.label_table)):
        resolved = asset.resolve()
        try:
            relative = resolved.relative_to(directory)
        except ValueError:
            relative = Path(resolved.name)
        destination = target / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(resolved, destination)


def _relative_part(path: Path, *, label: str, composite: str) -> Path:
    """A relative sidecar path that cannot escape the installed database."""
    if path.is_absolute() or ".." in path.parts or path == Path("."):
        raise DatabaseError(
            f"composite {composite!r} has an invalid relative {label} path {str(path)!r}",
            code="COMPOSITE_MALFORMED",
            context={"composite": composite, label: str(path)},
        )
    return path


def _installed_databases(datadir: Path | None) -> dict[str, Path]:
    """Installed panel databases: name → directory."""
    root = paths.datadir_path(datadir)
    return {database.name: database.path for database in db.discover_databases(root)}


def _write_manifest(
    destination: Path,
    name: str,
    document: CompositeDocument,
    *,
    source: Literal["bundled"] | None = None,
) -> None:
    """A manifest so ``db list``/``db info``/rename treat this as a database."""
    write_manifest(
        Manifest(
            name=name,
            source_urls=("local",),
            fetched_at="2026-01-01T00:00:00Z",
            sha256="0" * 64,
            n_records=len(document.stages),
            dbtype="nucl",
            kind="composite",
            source=source,
        ),
        destination / MANIFEST_NAME,
    )


def build_composite(
    source: Path,
    datadir: Path | None,
    *,
    name: str | None = None,
    force: bool = False,
    bundle: bool = False,
    check_panels: bool = True,
    source_kind: Literal["bundled"] | None = None,
) -> Path:
    """Create ``<datadir>/<name>/`` from a ``gspec.composite/1`` document.

    Returns the installed document path. ``force`` replaces an existing
    database of that name. ``bundle`` copies the panels into ``dbs/`` and pins
    ``db_root`` so the directory is self-contained. ``check_panels=False`` is
    the wheel's composite-materialization path: the recipe's stages name
    databases the same wheel ships, and the screen's own lookup materializes
    them; it is not valid together with ``bundle``. ``source_kind="bundled"``
    stamps the manifest so `db list`/`db info` show the wheel provenance.
    """
    document = read_composite(source)
    composite_name = name or document.name
    if not composite_name or "/" in composite_name or composite_name.startswith("."):
        raise DatabaseError(
            f"invalid composite name {composite_name!r}",
            code="COMPOSITE_MALFORMED",
            context={"composite": composite_name},
        )
    if bundle and not check_panels:
        raise DatabaseError(
            "a self-contained composite bundle needs its panels installed first",
            code="COMPOSITE_MALFORMED",
            context={"composite": composite_name},
        )
    installed = _installed_databases(datadir)
    unknown = sorted(panel_names(document) - set(installed))
    if check_panels and unknown:
        raise DatabaseError(
            f"composite {composite_name!r} names database(s) that are not installed:"
            f" {', '.join(unknown)} (install them first with `gspec db setup`/`gspec db fetch`)",
            code="DATABASE_NOT_FOUND",
            context={"composite": composite_name, "databases": ", ".join(unknown)},
        )

    destination = paths.datadir_path(datadir) / composite_name
    if destination.exists() and not force:
        raise DatabaseError(
            f"database {composite_name!r} already exists at {destination}"
            " (pass --force to replace)",
            code="DB_ALREADY_EXISTS",
            context={"name": composite_name, "destination": str(destination)},
        )

    # Validate every relative sidecar before touching the destination: a bad
    # recipe must never delete or truncate an existing database.
    source_dir = source.resolve().parent
    primer_copies: list[tuple[Path, Path]] = []
    for stage in document.stages:
        if stage.kind != "pcr" or not stage.primers:
            continue
        primer = Path(stage.primers)
        if primer.is_absolute():
            continue
        primer = _relative_part(primer, label="primer", composite=composite_name)
        origin = source_dir / primer
        if not origin.is_file():
            raise InputError(
                f"composite {composite_name!r} references primer file {primer} that does not"
                f" exist next to {source}",
                code="INPUT_NOT_FOUND",
                context={"file": str(origin), "composite": composite_name},
            )
        primer_copies.append((origin, primer))
    library_copies: list[tuple[Path, Path, str]] = []
    for stage in document.stages:
        if stage.kind != "mash" or stage.library is None:
            continue
        given = Path(stage.library)
        if given.is_absolute():
            continue
        given = _relative_part(given, label="library", composite=composite_name)
        origin = source_dir / given
        if not origin.exists():
            raise InputError(
                f"composite {composite_name!r} references sketch library {given} that does not"
                f" exist next to {source}",
                code="INPUT_NOT_FOUND",
                context={"file": str(origin), "composite": composite_name},
            )
        load_sketch_library(origin)  # typed SKETCHLIB_MALFORMED before any write
        target_relative = given if origin.is_dir() else given.parent
        document_name = SKETCH_FILENAME if origin.is_dir() else origin.name
        library_copies.append((origin, target_relative, document_name))

    with staged_database(destination) as build_dir:
        if destination.exists() and not force:
            raise DatabaseError(
                f"database {composite_name!r} already exists at {destination}"
                " (pass --force to replace)",
                code="DB_ALREADY_EXISTS",
                context={"name": composite_name, "destination": str(destination)},
            )
        installed_document = build_dir / DOCUMENT_FILENAME
        if bundle:
            bundled = document.model_copy(update={"db_root": BUNDLE_DIRNAME})
            installed_document.write_text(
                json.dumps(bundled.model_dump(by_alias=True, exclude_none=True), indent=1) + "\n",
                encoding="utf-8",
            )
            # Stages share panels (three tiers of one database): copy each once.
            for panel in sorted(panel_names(document)):
                shutil.copytree(installed[panel], build_dir / BUNDLE_DIRNAME / panel)
        else:
            shutil.copy2(source, installed_document)

        for origin, relative in primer_copies:
            target = build_dir / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(origin, target)
        for origin, relative, document_name in library_copies:
            _copy_library(origin, build_dir / relative, document_name=document_name)
        _write_manifest(build_dir, composite_name, document, source=source_kind)
    return destination / DOCUMENT_FILENAME


def composite_summary(document: CompositeDocument) -> dict[str, Any]:
    """The list view of one composite: stages, panels and tiers."""
    return {
        "name": document.name,
        "kind": "composite",
        "fallback": document.fallback,
        "databases": sorted(panel_names(document)),
        "stages": [
            {
                "name": stage.name,
                "kind": stage.kind,
                "db": stage.db,
                "scheme": stage.scheme,
                "tier": stage.tier,
                # mash stages: the sketch library by its document path (None: the db's own);
                # every other stage: None
                "library": stage.library,
            }
            for stage in document.stages
        ],
        "conflicts": len(document.conflicts),
    }


__all__ = [
    "BUNDLE_DIRNAME",
    "build_composite",
    "composite_document_path",
    "composite_names",
    "composite_summary",
    "panel_names",
]
