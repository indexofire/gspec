"""Batched gene screening through gseek.align_many.

The batch is an optimization layer over the normal per-file gene path: only
all-FASTA inputs with a gseek build exposing ``annotate_batch`` are eligible.
Records are split by gseek's ``batch_index`` tag, then each file goes through
the same ``report_from_rows`` fold as the sequential path, and the whole-genome
annotations (subspecies, mash neighbours) are applied inside the worker too,
so they overlap with the other workers' BLAST waits instead of running one
after another in the main thread at the end. With ``--jobs`` the inputs are
split into chunks of ``CHUNK_GENOMES``; each chunk is one aligner invocation,
and chunk results are reassembled in input order.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from gspec.align.blast import report_from_rows
from gspec.align.gseek import batch_supported, engine_mode, run_blast_many_gseek
from gspec.align.mash import SketchLibrary
from gspec.db import core as db
from gspec.errors import GspecError, InputError
from gspec.progress import map_processes
from gspec.report import Report, ScreeningParams
from gspec.screening import whole_genome
from gspec.seqconvert import SeqFormat, detect_format

#: Genomes per `gseek.align_many` call. One, measured on 48 genomes with
#: ``-j 3`` (sen_sero, megablast, allele sketch, mash): 30.9 s against 35.7 s
#: for chunks of 16. The per-call setup is negligible, and a worker that holds
#: a whole chunk's BLAST first and then folds it keeps the GIL from the other
#: workers for that whole fold; one genome per call lets the fold of one worker
#: overlap the BLAST wait of the next.
CHUNK_GENOMES = 1


def _all_fasta(paths: Sequence[Path]) -> bool:
    try:
        return all(detect_format(path) is SeqFormat.fasta for path in paths)
    except InputError:
        # Let the per-file path produce the documented invalid-input envelope.
        return False


@dataclass(frozen=True)
class ChunkTask:
    """What a worker needs for one chunk: the ``gseek.align_many`` call, the
    fold of every genome's rows, and the whole-genome annotations — picklable,
    so a chunk can run in a worker process (``map_processes``)."""

    chunk: tuple[Path, ...]
    database: db.Database
    params: ScreeningParams
    dbtype: Literal["nucl", "prot"]
    debug: bool
    merge_fragments: bool
    library: SketchLibrary | None
    neighbours: int
    threads: int


def screen_chunk(task: ChunkTask) -> list[Report]:
    """Screen one chunk: align, fold, annotate — all in the worker."""
    groups = run_blast_many_gseek(
        list(task.chunk),
        task.database,
        task.params,
        dbtype=task.dbtype,
        debug=task.debug,
    )
    if groups is None:
        raise GspecError(
            "gseek lost its batch API between the check and the call",
            code="GSEEK_FAILED",
            context={"backend": "blast"},
        )
    reports = [
        report_from_rows(
            rows, path, task.database, task.params, merge_fragments=task.merge_fragments
        )
        for path, rows in zip(task.chunk, groups, strict=True)
    ]
    return [
        whole_genome.annotate(
            report, task.database, task.library, neighbours=task.neighbours, threads=task.threads
        )
        for report in reports
    ]


def screen_batch(
    paths: list[Path],
    database: db.Database,
    params: ScreeningParams,
    *,
    dbtype: Literal["nucl", "prot"],
    debug: bool,
    merge_fragments: bool,
    jobs: int,
    library: SketchLibrary | None,
    neighbours: int,
    threads: int,
) -> list[Report] | None:
    """Return reports for a gseek batch, or None when batching is unavailable.

    Chunks run in worker processes under ``--jobs`` (``map_processes``): the
    whole-genome annotations are applied inside the chunk, so they overlap
    with the other chunks' alignments rather than running one after another
    in the main thread at the end.
    """
    if engine_mode() != "gseek" or not batch_supported() or not _all_fasta(paths):
        return None
    tasks = [
        ChunkTask(
            chunk=tuple(paths[start : start + CHUNK_GENOMES]),
            database=database,
            params=params,
            dbtype=dbtype,
            debug=debug,
            merge_fragments=merge_fragments,
            library=library,
            neighbours=neighbours,
            threads=threads,
        )
        for start in range(0, len(paths), CHUNK_GENOMES)
    ]
    results = list(map_processes(tasks, screen_chunk, jobs=jobs))
    return [report for result in results for report in result]


__all__ = ["CHUNK_GENOMES", "screen_batch"]
