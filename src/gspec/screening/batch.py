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

import sys
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

from gspec.align.blast import (
    filter_blast_rows,
    normalize_query,
    report_from_rows,
)
from gspec.align.gseek import batch_supported, run_blast_many_gseek
from gspec.align.mash import SketchLibrary
from gspec.db import core as db
from gspec.errors import GspecError, InputError
from gspec.fasta import contigs_from_fasta_text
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
    compat_abricate: bool = False


def screen_chunk(task: ChunkTask) -> list[Report]:
    """Screen one chunk: normalize, align, filter, fold, annotate — in the worker."""
    texts: list[str] = []
    with TemporaryDirectory(prefix="gspec-batch-") as scratch_name:
        scratch = Path(scratch_name)
        normalized: list[Path] = []
        for index, path in enumerate(task.chunk):
            fasta_text, fmt = normalize_query(path)
            if task.debug:
                sys.stderr.write(f"gspec: normalize: {path} ({fmt.value})\n")
            texts.append(fasta_text)
            target = scratch / f"query-{index}.fa"
            target.write_text(fasta_text, encoding="utf-8")
            normalized.append(target)
        groups = run_blast_many_gseek(
            normalized,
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
            filter_blast_rows(
                rows,
                task.params,
                dbtype=task.dbtype,
                compat_abricate=task.compat_abricate,
            ),
            path,
            task.database,
            task.params,
            merge_fragments=task.merge_fragments,
            compat_abricate=task.compat_abricate,
            contigs=contigs_from_fasta_text(text),
        )
        for path, rows, text in zip(task.chunk, groups, texts, strict=True)
    ]
    if task.compat_abricate:
        return reports
    return [
        whole_genome.annotate(
            report,
            task.database,
            task.library,
            neighbours=task.neighbours,
            threads=task.threads,
            fasta_text=text,
        )
        for report, text in zip(reports, texts, strict=True)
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
    compat_abricate: bool = False,
) -> Iterator[Report] | None:
    """Yield reports for a gseek batch, or None when batching is unavailable.

    Batching is the multi-file parallel path: it is used only when ``--jobs``
    asks for more than one worker and every input is FASTA (a single worker
    keeps the streaming per-file path). Chunks run in worker processes under
    ``--jobs`` (``map_processes``): the whole-genome annotations are applied
    inside the chunk, so they overlap with the other chunks' alignments rather
    than running one after another in the main thread at the end. Results
    stream in input order, so earlier files are emitted before a later
    failure like the per-file path.
    """
    if jobs <= 1 or len(paths) <= 1 or not batch_supported() or not _all_fasta(paths):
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
            compat_abricate=compat_abricate,
        )
        for start in range(0, len(paths), CHUNK_GENOMES)
    ]
    return (report for result in map_processes(tasks, screen_chunk, jobs=jobs) for report in result)


__all__ = ["CHUNK_GENOMES", "screen_batch"]
