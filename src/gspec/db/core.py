"""Database layer: manifest-backed discovery and makeblastdb/blastdbcmd wrappers."""

import os
import re
import shlex
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Literal

from pydantic import BaseModel

from gspec.db.txn import database_lock
from gspec.errors import DatabaseError, DependencyError, UsageError
from gspec.fasta import iter_fasta
from gspec.paths import manifest_path
from gspec.proctools import run_tool


class DbHeader(BaseModel, frozen=True):
    """Decoded fields of a database sequence id (gspec/v1, dbcodec).

    ``function`` carries functional categories (AMR classes, virulence, ...),
    serialized in the table's frozen ``RESISTANCE`` column.
    """

    database: str
    gene: str
    accession: str
    function: str


class BlastDbInfo(BaseModel, frozen=True):
    """Introspection of one built BLAST database (``blastdbcmd -info``)."""

    n_sequences: int
    dbtype: Literal["nucl", "prot"]
    title: str
    date: str


class Database(BaseModel, frozen=True):
    """One discovered database directory under the datadir. ``kind`` comes
    from the gspec manifest; directories without a manifest are not databases.

    ``kind="composite"`` is an analysis composite: the directory carries a
    ``composite.json`` (several panels, methods and fusion rules) instead of a
    ``sequences`` panel, and ``sequences_path`` is simply the conventional
    (absent) path — screening dispatches on ``kind`` before touching it.
    """

    name: str
    path: Path
    sequences_path: Path
    kind: Literal["gene", "cluster", "composite"] = "gene"
    #: ``<dir>/composite.json`` for composite databases, None otherwise.
    document_path: Path | None = None


class DatabaseInfo(BaseModel, frozen=True):
    """One row of ``gspec db list`` output."""

    name: str
    n_sequences: int
    dbtype: Literal["nucl", "prot"]
    date: str


def validate_database_name(name: str) -> None:
    """Reject a database NAME that could escape the datadir or corrupt a table.

    ``Path(datadir) / name`` REPLACES the base when ``name`` is absolute (and
    ``..`` escapes it), so only plain names are allowed; tabs/line breaks would
    break the frozen 15-column table. Both failures are usage errors.
    """
    if not name or name in (".", "..") or "/" in name or "\\" in name:
        raise UsageError(
            f"database name must be a plain name without path separators: {name!r}",
            code="USAGE_ERROR",
            context={"name": name},
        )
    if any(control in name for control in "\t\r\n"):
        raise UsageError(
            f"database name must not contain tabs or line breaks: {name!r}",
            code="USAGE_ERROR",
            context={"name": name},
        )


_AGTC_TABLE = str.maketrans("", "", "AGTCagtc")


def mol_type(letters: str) -> Literal["nucl", "prot"]:
    """Abricate heuristic (SPEC.md §2): protein iff non-[AGTC] letters are
    strictly more than half of the input (empty input is nucleotide)."""
    non_agtc = len(letters.translate(_AGTC_TABLE))
    return "prot" if 2 * non_agtc > len(letters) else "nucl"


def make_blast_db(
    sequences_path: Path,
    name: str,
    *,
    dbtype: Literal["nucl", "prot"] | None = None,
    debug: bool = False,
) -> None:
    """(Re)build the BLAST index for one database directory.

    ``dbtype=None`` (test/tooling fallback) infers the type with the letter
    heuristic; an explicit ``"nucl"``/``"prot"`` — always supplied from a
    gspec manifest on managed paths — skips the heuristic entirely. With
    ``debug``, echo the makeblastdb argv to stderr.
    """
    if dbtype is None:
        letters = "".join(record.sequence for record in iter_fasta(sequences_path))
        dbtype = mol_type(letters)
    if shutil.which("makeblastdb") is None:
        raise DependencyError(
            "required binary not found on PATH: makeblastdb",
            code="MISSING_DEPENDENCY",
            context={"binary": "makeblastdb"},
        )
    with tempfile.TemporaryDirectory(dir=sequences_path.parent, prefix=".gspec-index.") as tmp:
        temp_prefix = Path(tmp) / sequences_path.name
        argv = [
            "makeblastdb",
            "-in",
            str(sequences_path),
            "-out",
            str(temp_prefix),
            "-title",
            name,
            "-dbtype",
            dbtype,
            "-logfile",
            "/dev/null",
        ]
        if debug:
            print(f"gspec: run: {shlex.join(argv)}", file=sys.stderr)
        result = run_tool(argv)
        if result.returncode != 0:
            raise DatabaseError(
                f"makeblastdb failed for {name}: {result.stderr.strip()}",
                code="MAKEBLASTDB_FAILED",
            )
        generated = sorted(Path(tmp).glob(f"{sequences_path.name}.*"))
        if not generated:
            raise DatabaseError(
                f"makeblastdb produced no index files for {name}",
                code="MAKEBLASTDB_FAILED",
            )
        for index_file in sequences_path.parent.glob(f"{sequences_path.name}.[np]??"):
            index_file.unlink()
        for index_file in generated:
            os.replace(index_file, sequences_path.parent / index_file.name)


_SEQUENCES_RE = re.compile(r"([\d,]+)\s+sequences;")
_TITLE_RE = re.compile(r"^Database:[ \t]*(.*)$", re.MULTILINE)
_DATE_RE = re.compile(r"Date:\s*([A-Za-z]{3})\s+(\d{1,2}),\s+(\d{4})")


def parse_blastdbcmd_info(text: str) -> BlastDbInfo:
    """Parse ``blastdbcmd -info`` output (SPEC.md §2)."""
    sequences_match = _SEQUENCES_RE.search(text)
    title_match = _TITLE_RE.search(text)
    date_match = _DATE_RE.search(text)
    if sequences_match is None or title_match is None or date_match is None:
        raise DatabaseError(
            f"could not parse blastdbcmd output: {text!r}",
            code="BLASTDBCMD_PARSE_FAILED",
        )
    month, day, year = date_match.group(1), date_match.group(2), date_match.group(3)
    return BlastDbInfo(
        n_sequences=int(sequences_match.group(1).replace(",", "")),
        dbtype="prot" if "total residues" in text else "nucl",
        title=title_match.group(1).strip(),
        date=f"{year}-{month}-{int(day):02d}",
    )


def has_blast_index(sequences_path: Path) -> bool:
    """Whether either BLAST index family exists for this sequences file."""
    return any(
        (sequences_path.parent / f"{sequences_path.name}{suffix}").exists()
        for suffix in (".nin", ".pin")
    )


def blast_db_info(db_prefix: Path) -> BlastDbInfo:
    """Introspect a built BLAST database via ``blastdbcmd -info``."""
    result = run_tool(["blastdbcmd", "-info", "-db", str(db_prefix)])
    if result.returncode != 0:
        raise DatabaseError(
            f"Database {db_prefix} is not indexed, please try: gspec db setup",
            code="DATABASE_NOT_INDEXED",
            context={"db": str(db_prefix)},
        )
    return parse_blastdbcmd_info(result.stdout)


def discover_databases(datadir: Path) -> list[Database]:
    """Immediate subdirectories of the datadir holding a readable ``sequences``
    file (or a composite document) AND a gspec manifest, sorted by name. A
    missing datadir yields no databases: catalog listing (``db list``) must
    work on a fresh install before any datadir exists. Manifest-less legacy or
    abricate directories are ignored; a malformed manifest propagates."""
    from gspec.records import ignored_datadir_name, read_manifest

    if not datadir.is_dir():
        return []
    databases: list[Database] = []
    for child in datadir.iterdir():
        if ignored_datadir_name(child.name):
            # hidden transaction siblings and backup-looking directories
            continue
        if not child.is_dir():
            continue
        manifest_file = manifest_path(child)
        if not manifest_file.is_file():
            continue
        manifest = read_manifest(manifest_file)
        if manifest.kind == "composite":
            composite = child / "composite.json"
            if composite.is_file():
                databases.append(
                    Database(
                        name=child.name,
                        path=child,
                        sequences_path=child / "sequences",
                        kind="composite",
                        document_path=composite,
                    )
                )
            continue
        sequences = child / "sequences"
        if sequences.is_file() and os.access(sequences, os.R_OK):
            databases.append(
                Database(
                    name=child.name,
                    path=child,
                    sequences_path=sequences,
                    kind=manifest.kind,
                )
            )
    return sorted(databases, key=lambda database: database.name)


def manifest_dbtype(db_dir: Path) -> Literal["nucl", "prot"]:
    """The dbtype declared by a database's gspec manifest (always present:
    manifest-less directories are not discovered as databases)."""
    from gspec.records import read_manifest

    return read_manifest(manifest_path(db_dir)).dbtype


def list_databases(
    datadir: Path,
    *,
    reindex: bool,
    debug: bool = False,
    names: frozenset[str] | None = None,
    skip_reindex: frozenset[str] = frozenset(),
) -> list[DatabaseInfo]:
    """Enumerate databases (rebuilding indices first when ``reindex``), requiring
    every database to be indexed; returns one DatabaseInfo per database.
    ``names`` restricts the set (``None`` means every discovered database).
    Composite databases carry no sequence panel and no BLAST index of their
    own — their stages are screened individually — so they are skipped."""
    infos: list[DatabaseInfo] = []
    databases = discover_databases(datadir)
    if names is not None:
        databases = [database for database in databases if database.name in names]
    for database in databases:
        if database.kind == "composite":
            continue
        if reindex and database.name not in skip_reindex:
            with database_lock(database.path):
                make_blast_db(
                    database.sequences_path,
                    database.name,
                    dbtype=manifest_dbtype(database.path),
                    debug=debug,
                )
        sequences = database.sequences_path
        if not has_blast_index(sequences):
            raise DatabaseError(
                f"Database {database.name} is not indexed, please try:"
                f" gspec db setup {database.name}",
                code="DATABASE_NOT_INDEXED",
                context={"db": database.name},
            )
        info = blast_db_info(sequences)
        infos.append(
            DatabaseInfo(
                name=database.name,
                n_sequences=info.n_sequences,
                dbtype=info.dbtype,
                date=info.date,
            )
        )
    return infos
