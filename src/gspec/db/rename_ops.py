"""The `db rename` use-case: re-home an installed database under a new name.

gspec's naming convention (genus initial + first two species letters, or the
first three genus letters) exists so database names read predictably — but the
first generation of names (`cam`, `vpa`, `cdi`, `enterotoxin`) predates it.
Renaming must not mean re-downloading or hand-editing a datadir, so this
use-case rebuilds the directory under the new name from its own truth source
and then removes the old one:

- **gene** databases carry the name inside every ``records.jsonl`` record and
  every ``gspec/v1`` header, so the directory is rebuilt through
  :func:`gspec.db.build.build_database` with ``db`` re-pointed (sequences,
  self-check, BLAST index, manifest — the standard pipeline, not a file copy);
- **cluster** databases carry the name *only* in the manifest (locus FASTA
  headers are bare locus ids), so their content is copied verbatim and the
  manifest is re-stamped — the committed artifacts stay byte-identical.
- **composite** databases copy their ``composite.json``, primer/library
  sidecars and optional ``dbs/`` bundle; the document's pipeline name and the
  manifest are re-stamped.

All branches write through :func:`gspec.db.txn.staged_database`, so a failure
while building the new name leaves the old database fully intact; the source
directory is removed only after the target is published. Typing/floors/feature/
cluster-profile sidecars travel along unchanged: they reference gene or locus
ids, not names.
"""

import json
import shutil
from pathlib import Path
from typing import Literal

from pydantic import BaseModel

from gspec import paths
from gspec.composite.models import DOCUMENT_FILENAME, read_composite
from gspec.db.build import (
    SIDECARS,
    copy_sidecars,
    optional_tool_version_line,
    rebuild_from_records,
    sha256_file,
    tool_version_line,
)
from gspec.db.core import make_blast_db, validate_database_name
from gspec.db.sketch_library import carry_library
from gspec.db.txn import staged_database
from gspec.errors import DatabaseError
from gspec.paths import MANIFEST_NAME, manifest_path
from gspec.proctools import note
from gspec.records import Manifest, read_manifest, write_manifest

# Sidecars a database may carry; all of them reference ids, never the db name.
# Cluster databases add their own documents (kmer.json included — a rename
# must not silently drop the k-mer substrate).
CLUSTER_SIDECARS = (
    *SIDECARS,
    "features.json",
    "cluster.json",
    "gene_families.json",
    "kmer.json",
    "markers.json",
    "serotype.json",
)


class RenameReceipt(BaseModel, frozen=True):
    """One-line JSON success receipt for `db rename` (no biological data)."""

    db: str
    renamed_from: str
    records: int
    kind: Literal["gene", "cluster", "composite"]
    destination: str


def _rename_gene(source: Path, target: Path, manifest: Manifest, quiet: bool) -> int:
    """Re-point every gene record at the new name and rebuild the artifacts."""
    return rebuild_from_records(source, target, manifest, name=manifest.name, quiet=quiet)


def _rename_cluster(source: Path, target: Path, manifest: Manifest, quiet: bool) -> int:
    """Copy the locus artifacts verbatim (their headers carry no db name)."""
    with staged_database(target) as build_dir:
        shutil.copyfile(source / "sequences", build_dir / "sequences")
        copy_sidecars(source, build_dir, sidecars=CLUSTER_SIDECARS)
        carry_library(source, build_dir)
        make_blast_db(build_dir / "sequences", manifest.name, dbtype=manifest.dbtype)
        note(quiet, f"BLAST index built ({manifest.dbtype})")
        write_manifest(
            Manifest(
                name=manifest.name,
                source_urls=manifest.source_urls,
                fetched_at=manifest.fetched_at,
                sha256=sha256_file(build_dir / "sequences"),
                n_records=manifest.n_records,
                dbtype=manifest.dbtype,
                kind="cluster",
                header_format="plain",
                upstream_version=manifest.upstream_version,
                typing_schema=manifest.typing_schema,
                license=manifest.license,
                note=manifest.note,
                source=manifest.source,
                makeblastdb_version=tool_version_line(["makeblastdb", "-version"]),
                minimap2_version=optional_tool_version_line(["minimap2", "--version"]),
            ),
            build_dir / MANIFEST_NAME,
        )
        return manifest.n_records


def _rename_composite(source: Path, target: Path, manifest: Manifest, quiet: bool) -> int:
    """Copy a composite directory and re-stamp its document + manifest.

    Composite content (``composite.json``, primer/library sidecars, the
    optional ``dbs/`` bundle) is name-agnostic; only the document's pipeline
    name and the manifest name change. Copying through ``staged_database``
    keeps a failed rename from touching the source.
    """
    with staged_database(target) as build_dir:
        for child in source.iterdir():
            if child.name == MANIFEST_NAME:
                continue
            if child.is_dir():
                shutil.copytree(child, build_dir / child.name)
            else:
                shutil.copy2(child, build_dir / child.name)
        document = read_composite(source / DOCUMENT_FILENAME)
        updated = document.model_copy(update={"name": manifest.name})
        (build_dir / DOCUMENT_FILENAME).write_text(
            json.dumps(updated.model_dump(by_alias=True, exclude_none=True), indent=1) + "\n",
            encoding="utf-8",
        )
        write_manifest(manifest, build_dir / MANIFEST_NAME)
        note(quiet, f"composite copied ({manifest.n_records} stages)")
        return manifest.n_records


def perform_rename(
    old: str,
    new: str,
    datadir: Path | None,
    *,
    force: bool = False,
    quiet: bool = True,
) -> RenameReceipt:
    """Rename an installed database ``old`` -> ``new`` under the datadir.

    Guards, in order: both names must be plain names (no path separators or
    control characters); they must differ; the source must be an installed
    gspec database (its manifest supplies the provenance the rebuild keeps —
    an abricate-style directory has no name to rewrite); the target must not
    already exist unless ``force``.
    """
    validate_database_name(old)
    validate_database_name(new)
    if old == new:
        raise DatabaseError(
            f"database is already named {new!r}",
            code="DB_ALREADY_EXISTS",
            context={"db": new},
        )
    root = paths.resolve_datadir(datadir)
    source = root / old
    target = root / new
    manifest_file = manifest_path(source)
    if not manifest_file.is_file():
        raise DatabaseError(
            f"database not found: {old}",
            code="DATABASE_NOT_FOUND",
            context={"db": old, "datadir": str(root)},
        )
    if target.exists() and not force:
        raise DatabaseError(
            f"won't overwrite existing database {new} (use --force)",
            code="DB_ALREADY_EXISTS",
            context={"db": new},
        )
    manifest = read_manifest(manifest_file).model_copy(update={"name": new})
    note(quiet, f"renaming {old} -> {new} ({manifest.kind} database)")
    if manifest.kind == "composite":
        rename = _rename_composite
    elif manifest.kind == "cluster":
        rename = _rename_cluster
    else:
        rename = _rename_gene
    n_records = rename(source, target, manifest, quiet)
    try:
        shutil.rmtree(source)
    except OSError as exc:
        raise DatabaseError(
            f"renamed to {new} but could not remove the old directory {source}: {exc}",
            code="FILE_IO_ERROR",
            context={"db": new, "old": str(source)},
        ) from exc
    return RenameReceipt(
        db=new,
        renamed_from=old,
        records=n_records,
        kind=manifest.kind,
        destination=str(target),
    )
