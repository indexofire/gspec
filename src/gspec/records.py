"""The per-database truth source: Record JSONL store and gspec.manifest/1.

``records.jsonl`` is the editable truth a database directory is built from
(the ``sequences`` FASTA and its BLAST index are generated projections, built
later in Wave A3); ``gspec-manifest.json`` is the provenance sidecar describing
how that truth was obtained. Both are FILE contracts — they never appear on
stdout and are not registered in ``gspec schema``.
"""

import re
from collections.abc import Iterable, Iterator
from functools import lru_cache
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator

from gspec.db.txn import TXN_PREFIX
from gspec.errors import InputError
from gspec.filecache import path_stamp
from gspec.formats.json import ToolDocument
from gspec.jsonio import validation_reason, write_json
from gspec.paths import manifest_path

_SHA256_SHAPE = re.compile(r"[0-9a-fA-F]{64}")
_BACKUP_DIR_NAME = re.compile(r"\.(?:bak|backup)(?:$|[-._])", re.IGNORECASE)


class Record(BaseModel, frozen=True):
    """One known gene — the unit of truth a database projection is built from.

    ``function`` carries functional categories (AMR classes, virulence,
    O-antigen, replicon, biocide) — gspec answers presence/absence, so the
    slot's old ``resistance`` name was a misnomer (Wave F1).
    """

    db: str
    gene: str
    sequence: str
    accession: str = ""
    function: tuple[str, ...] = ()
    product: str = "n/a"
    source_id: str = ""


def write_records(records: Iterable[Record], path: Path) -> None:
    """Write records as deterministic JSONL: given order, one JSON object per
    line, LF endings, UTF-8."""
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(record.model_dump_json())
            handle.write("\n")


def read_records(path: Path) -> Iterator[Record]:
    """Stream records back line by line (nothing is materialized).

    Blank lines are skipped; a non-parsing line raises InputError
    RECORDS_MALFORMED with the physical line number in context. The path is
    checked eagerly; iteration itself is lazy.
    """
    if not path.is_file():
        raise InputError(
            f"records file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        )
    return _iter_records(path)


def _iter_records(path: Path) -> Iterator[Record]:
    try:
        handle = path.open(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise InputError(
            f"records file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        ) from exc
    with handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            try:
                yield Record.model_validate_json(line)
            except ValidationError as exc:
                raise InputError(
                    f"malformed record at {path}:{line_number}: {validation_reason(exc)}",
                    code="RECORDS_MALFORMED",
                    context={"file": str(path), "line": str(line_number)},
                ) from exc


def count_records(path: Path) -> int:
    """Count record lines by streaming (blank lines excluded, no list built)."""
    return sum(1 for _ in read_records(path))


class Manifest(BaseModel, frozen=True):
    """gspec.manifest/1 — provenance sidecar for one database directory."""

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.manifest/1"] = Field(default="gspec.manifest/1", alias="schema")
    name: str
    source_urls: tuple[str, ...]
    fetched_at: str
    sha256: str
    n_records: int = Field(ge=0)
    dbtype: Literal["nucl", "prot"]
    # gene: per-gene records pipeline.
    # cluster: GBK/GFF-built gene-cluster db (features.json + locus FASTA).
    # composite: an analysis database whose composite.json plans several panels
    # and methods (no sequences panel of its own).
    kind: Literal["gene", "cluster", "composite"] = "gene"
    # gspec/v1: tagged per-gene headers; plain: bare locus-id headers (cluster).
    header_format: Literal["gspec/v1", "plain"] = "gspec/v1"

    upstream_version: str = ""
    # Typing provenance: the gspec.typing schema tag of the installed
    # typing.json (None when the database is untyped; omitted at
    # serialization so pre-typing manifests stay byte-identical).
    typing_schema: str | None = None
    # Database-content provenance (kaptive-style cluster providers); None is
    # omitted at serialization so pre-license manifests stay byte-identical.
    license: str | None = None
    note: str | None = None
    # "bundled" marks a database materialized from the wheel's own content
    # (gspec.db.bundled — public-domain panels); None is omitted at
    # serialization so every other manifest stays byte-identical.
    source: Literal["bundled"] | None = None
    tool: ToolDocument = ToolDocument()
    makeblastdb_version: str = ""
    minimap2_version: str = ""

    @field_validator("sha256")
    @classmethod
    def _sha256_hex(cls, value: str) -> str:
        """Exactly 64 hex chars; case-insensitive on input, stored lowercase."""
        if not _SHA256_SHAPE.fullmatch(value):
            raise ValueError("sha256 must be exactly 64 hex characters")
        return value.lower()


def write_manifest(manifest: Manifest, path: Path) -> None:
    """Write the manifest as indented JSON (by alias, ``schema`` first) with a
    trailing newline, LF endings, UTF-8. None-valued optional fields
    (license/note) are omitted — every pre-existing manifest byte-identical."""
    write_json(manifest, path, exclude_none=True)


def read_manifest(path: Path) -> Manifest:
    """Parse and validate a gspec.manifest/1 file, cached on its freshness stamps."""
    if not path.is_file():
        raise InputError(
            f"manifest file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        )
    stamp = path_stamp(path)
    if stamp is None:
        raise InputError(
            f"manifest file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        )
    return _read_manifest_cached(*stamp)


@lru_cache(maxsize=128)
def _read_manifest_cached(path: str, _mtime_ns: int, _size: int, _ctime_ns: int) -> Manifest:
    file = Path(path)
    try:
        return Manifest.model_validate_json(file.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError) as exc:
        raise InputError(
            f"manifest file not found or unreadable: {file}",
            code="INPUT_NOT_FOUND",
            context={"file": str(file)},
        ) from exc
    except ValidationError as exc:
        raise InputError(
            f"malformed manifest {file}: {validation_reason(exc)}",
            code="MANIFEST_MALFORMED",
            context={"file": str(file)},
        ) from exc


def ignored_datadir_name(name: str) -> bool:
    """Whether a datadir child name is a structural/backup entry, not a database.

    Hidden transaction siblings start with :data:`TXN_PREFIX`; hand-made
    backup directories such as ``sen_sero.bak-20261202`` or ``foo.backup``
    would otherwise carry a valid copied manifest and masquerade as installed
    databases in listings and queries.
    """
    return name.startswith(TXN_PREFIX) or _BACKUP_DIR_NAME.search(name) is not None


def installed_db_dirs(root: Path) -> list[Path]:
    """Datadir subdirectories holding a manifest, sorted by name.

    Hidden transaction siblings and backup-looking directory names are
    skipped (see :func:`ignored_datadir_name`).
    """
    return sorted(
        (
            child
            for child in root.iterdir()
            if child.is_dir()
            and not ignored_datadir_name(child.name)
            and manifest_path(child).is_file()
        ),
        key=lambda child: child.name,
    )
