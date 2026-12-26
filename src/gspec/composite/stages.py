"""Stage resolution and shared screening parameters: which database a stage reads,
which scheme it designates with, and the cache keys that keep re-runs and
parallel workers cheap.
"""

import hashlib
import os
import tempfile
from collections.abc import Mapping
from contextlib import suppress
from pathlib import Path
from typing import Any

from gspec.align.mash import SketchLibrary, load_sketch_library
from gspec.composite.calls import Call
from gspec.composite.models import CompositeDocument, CompositeStage
from gspec.db import core as db
from gspec.db.bundled import resolve_screen_datadir
from gspec.errors import DatabaseError
from gspec.report import ScreeningParams
from gspec.screening.contigs import find_database, find_sketch_library
from gspec.typing.models import TypingDocument


def bundled_panel_root(document: CompositeDocument) -> Path | None:
    """The pipeline's own database directory (``db_root``), when it declares one."""
    if not document.db_root or document.source_dir is None:
        return None
    root = document.source_dir / document.db_root
    return root if root.is_dir() else None


def stage_database(document: CompositeDocument, name: str, datadir: Path | None) -> db.Database:
    """Resolve a stage's database: the bundle's copy first, then the datadir."""
    root = bundled_panel_root(document)
    if root is not None:
        for database in db.discover_databases(root):
            if database.name == name:
                return database
    return find_database(resolve_screen_datadir(datadir, name), name, quiet=True)


def stage_library(
    document: CompositeDocument, stage: CompositeStage, datadir: Path | None
) -> SketchLibrary:
    """Resolve a mash stage's sketch library.

    ``stage.library`` wins: read next to the composite document (where install
    copies it) or absolute. Otherwise the stage's ``db`` is a database, and the
    library is the one it declares beside itself (``mash.json``) — the same
    library a plain screen of that database takes its neighbours from.
    """
    if stage.library is not None:
        given = Path(stage.library)
        if not given.is_absolute():
            if document.source_dir is None:
                raise DatabaseError(
                    f"mash stage {stage.name!r} names a library by a relative path,"
                    f" but the document has no directory",
                    code="COMPOSITE_MALFORMED",
                    context={"stage": stage.name, "library": stage.library},
                )
            given = document.source_dir / given
        if not given.exists():
            raise DatabaseError(
                f"mash stage {stage.name!r} names a sketch library that is not there: {given}",
                code="SKETCHLIB_NOT_FOUND",
                context={"stage": stage.name, "library": stage.library},
            )
        return load_sketch_library(given)
    library = find_sketch_library(stage_database(document, stage.db, datadir))
    if library is None:
        raise DatabaseError(
            f"mash stage {stage.name!r} needs a sketch library: give `library`, or name a"
            f" database that declares one beside it (mash.json) — {stage.db!r} does not",
            code="COMPOSITE_MALFORMED",
            context={"stage": stage.name, "db": stage.db},
        )
    return library


def stage_scheme(document: TypingDocument, stage: CompositeStage) -> str:
    """The scheme a stage reads; defaults to the document's only scheme."""
    names = [scheme.name for scheme in document.schemes]
    if stage.scheme is None:
        if len(names) != 1:
            raise DatabaseError(
                f"pipeline stage {stage.name!r} names no scheme, but database"
                f" {stage.db!r} declares {len(names)} ({', '.join(names)})",
                code="COMPOSITE_MALFORMED",
                context={"stage": stage.name, "db": stage.db, "schemes": ", ".join(names)},
            )
        return names[0]
    if stage.scheme not in names:
        raise DatabaseError(
            f"pipeline stage {stage.name!r} names scheme {stage.scheme!r}, which database"
            f" {stage.db!r} does not declare (has: {', '.join(names)})",
            code="COMPOSITE_MALFORMED",
            context={"stage": stage.name, "db": stage.db, "scheme": stage.scheme},
        )
    return stage.scheme


def gene_params(database: db.Database, defaults: Any, threads: int) -> ScreeningParams:
    """The gene-path parameters: mode-wide ``screen.json`` defaults + pipeline threads."""
    contigs = defaults.contigs if defaults is not None else None
    return ScreeningParams(
        db=database.name,
        minid=(contigs.minid if contigs and contigs.minid is not None else 80.0),
        mincov=(contigs.mincov if contigs and contigs.mincov is not None else 80.0),
        threads=threads,
        merge_fragments=bool(contigs.merge_fragments) if contigs else False,
        coverage=(contigs.coverage or "best_hsp") if contigs else "best_hsp",
        dedup=(contigs.dedup or "query") if contigs else "query",
        min_aligned_len=contigs.min_aligned_len if contigs else None,
        allele_sketch=bool(contigs.allele_sketch) if contigs else False,
        blast_task=(contigs.blast_task or "blastn") if contigs else "blastn",
        blast_word_size=contigs.blast_word_size if contigs else None,
    )


def inputs_digest(paths: list[Path]) -> str:
    """A short digest of the input list: identity, size and mtime per file.

    The cache key must change when the *inputs* change, not just when their
    count does — otherwise a second single-file run silently reuses the first
    file's screening table.
    """
    digest = hashlib.sha256()
    for path in sorted(str(item) for item in paths):
        digest.update(path.encode("utf-8"))
        try:
            stat = Path(path).stat()
        except OSError:  # pragma: no cover - unreadable input fails later
            digest.update(b"|missing")
            continue
        digest.update(f"|{stat.st_size}|{stat.st_mtime_ns}".encode())
        digest.update(b"\n")
    return digest.hexdigest()[:16]


def cache_path(cache_dir: Path, key: str, suffix: str) -> Path:
    """One stage's screen result path (keyed by database + parameters).

    Lookup must not create directories: a cache miss on a read-only or fresh
    path stays cheap. Writers use :func:`write_cache_text`.
    """
    return cache_dir / f"{key}.{suffix}"


def write_cache_text(path: Path, text: str) -> None:
    """Atomically write one cached document with a UNIQUE temp file.

    Two workers can race to cache the same stage result; a shared
    ``.<name>.tmp`` temp name lets them truncate each other's file before one
    replaces it, leaving a corrupt cache entry. ``mkstemp`` is unique per
    writer and the final ``os.replace`` is atomic.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
        os.replace(temporary, path)
    except BaseException:
        with suppress(FileNotFoundError):
            os.unlink(temporary)
        raise


def database_fingerprint(database: db.Database) -> str:
    """Short digest of a database's artifacts and sidecars for stage caches.

    Covers every input a screen can consult — sequences/manifest, typing and
    screen/floors defaults, k-mer substrate (document plus every materialized
    ``kmers/*.u64``), subspecies signatures, SNP/serotype sidecars, mash sketch
    library directory, and cluster features/profile/gene families — so any
    content edit invalidates cached stage tables/results.
    """
    from gspec.filecache import Stamp, path_stamp

    names = (
        "gspec-manifest.json",
        "sequences",
        "typing.json",
        "screen.json",
        "floors.json",
        "kmer.json",
        "kmers",
        "subspecies_kmers.json",
        "mash.json",
        "mash",
        "snp.json",
        "serotype.json",
        "markers.json",
        "features.json",
        "cluster.json",
        "gene_families.json",
    )
    parts: list[str] = []
    for name in names:
        path = database.path / name
        if path.is_dir():
            entries: list[str] = []
            for child in sorted(path.rglob("*")):
                if child.is_file():
                    stamp: Stamp | None = path_stamp(child)
                    entries.append(
                        f"{child.relative_to(path).as_posix()}:"
                        + ("missing" if stamp is None else f"{stamp[1]}:{stamp[2]}:{stamp[3]}")
                    )
            parts.append(f"{name}/" + ",".join(entries))
        else:
            stamp = path_stamp(path)
            parts.append(
                name + ":" + ("missing" if stamp is None else f"{stamp[1]}:{stamp[2]}:{stamp[3]}")
            )
    return hashlib.sha256("|".join(parts).encode("utf-8")).hexdigest()[:16]


def filter_scheme_calls(
    evaluated: Mapping[str, Mapping[str, Call]], scheme: str
) -> dict[str, Call]:
    """Pick one scheme's calls from an evaluated/all-schemes table."""
    return {file: calls[scheme] for file, calls in evaluated.items() if scheme in calls}
