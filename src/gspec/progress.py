"""Shared stderr-bound rich progress bar for long batch runs (gmlst design).

Modeled on gmlst's ``make_progress``: spinner, description, bar, M-of-N,
percent, elapsed time — on a console bound to stderr so bar rendering can
never pollute stdout data streams (gspec's stdout-purity law). One
deliberate deviation from the gmlst constructor: rich's Live normally
REDIRECTS the process's real stdout/stderr through the bar's console on a
terminal, which would reroute streamed report bytes onto stderr here — so
``redirect_stdout=False`` / ``redirect_stderr=False`` are pinned.

The bar is ACTIVE only when ``--quiet`` is off and stderr is a TTY. When
inactive, :func:`screen_progress` yields a no-op shim (task id ``None``)
so call sites keep one code path and the legacy per-file stderr notes
print byte-identically; when active the bar REPLACES those notes (its
M/N + description carry them).
"""

import multiprocessing
import os
import shutil
import sys
from collections.abc import Callable, Generator, Iterable, Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import AbstractContextManager, contextmanager, nullcontext
from typing import Final, Literal, Protocol

from rich.console import Console
from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    SpinnerColumn,
    TaskID,
    TaskProgressColumn,
    TextColumn,
    TimeElapsedColumn,
)

from gspec.engines import Emit

# Module-level so tests can substitute a recording (record=True) console.
STATUS_CONSOLE: Final = Console(stderr=True)


class BatchProgress(Protocol):
    """The single-task bar slice the batch call sites use."""

    def describe(self, text: str) -> None:
        """Set the bar's description (e.g. the file/sample/db being worked)."""
        ...

    def advance(self) -> None:
        """Mark one batch item completed."""
        ...

    def write(self, text: str) -> None:
        """Write a stdout data chunk with the live bar suspended."""
        ...

    def notice(self, text: str) -> None:
        """Write a stderr notice without corrupting the live bar."""
        ...

    def suspend(self) -> AbstractContextManager[None]:
        """Suspend the live bar around an arbitrary stdout/file write."""
        ...


class IdleBatch:
    """No-op shim used when the bar is disabled (quiet or non-TTY stderr).

    Absorbs describe/advance so call sites stay branch-free; the legacy
    per-file stderr notes keep printing at the call sites exactly as
    before.
    """

    def describe(self, text: str) -> None:
        return None

    def advance(self) -> None:
        return None

    def write(self, text: str) -> None:
        print(text, end="", flush=True)

    def notice(self, text: str) -> None:
        print(text, file=sys.stderr)

    def suspend(self) -> AbstractContextManager[None]:
        return nullcontext()


class _LiveBatch:
    """Adapter pinning a rich Progress to its one batch task."""

    def __init__(self, progress: Progress, task_id: TaskID, prefix: str) -> None:
        self._progress = progress
        self._task_id = task_id
        self._prefix = prefix

    def describe(self, text: str) -> None:
        self._progress.update(self._task_id, description=f"{self._prefix} {text}")

    def advance(self) -> None:
        self._progress.advance(self._task_id)

    def write(self, text: str) -> None:
        self._progress.stop()
        try:
            sys.stdout.write(text)
            sys.stdout.flush()
        finally:
            self._progress.start()

    def notice(self, text: str) -> None:
        self._progress.stop()
        try:
            print(text, file=sys.stderr)
        finally:
            self._progress.start()

    @contextmanager
    def suspend(self) -> Generator[None, None, None]:
        self._progress.stop()
        try:
            yield
        finally:
            sys.stdout.flush()
            self._progress.start()


_IDLE: Final = IdleBatch()


class ChunkSink:
    """The rendered-chunk sink every streaming call site shares.

    Chunks are collected (the call site returns ``text()``) and mirrored to
    the caller's ``emit`` when one is given: with ``stdout`` the chunk goes
    through the live bar, otherwise the bar is suspended around the caller's
    write (the file/``--output`` path). Empty chunks — a suppressed header
    under ``--noheader`` — are dropped everywhere, so emitted bytes and the
    returned document stay identical.
    """

    __slots__ = ("_bar", "_chunks", "_emit", "_stdout")

    def __init__(
        self, emit: Emit | None = None, *, stdout: bool = False, bar: BatchProgress = _IDLE
    ) -> None:
        self._bar = bar
        self._chunks: list[str] = []
        self._emit = emit
        self._stdout = stdout

    def __call__(self, chunk: str) -> None:
        if not chunk:
            return
        self._chunks.append(chunk)
        if self._emit is None:
            return
        if self._stdout:
            self._bar.write(chunk)
            return
        with self._bar.suspend():
            self._emit(chunk)

    def text(self) -> str:
        """The whole document — the buffered return value of the call site."""
        return "".join(self._chunks)


def _tracked[R](results: Iterable[R], on_done: Callable[[], None] | None) -> Iterator[R]:
    """Yield results in order, firing ``on_done`` as each one arrives."""
    for result in results:
        if on_done is not None:
            on_done()
        yield result


def map_inputs[T, R](
    items: Sequence[T],
    worker: Callable[[T], R],
    *,
    jobs: int,
    on_done: Callable[[], None] | None = None,
) -> Iterator[R]:
    """Run ``worker`` over ``items``, yielding results in input order.

    The work is subprocess-bound (the GIL is irrelevant), and
    ``executor.map`` yields positionally: a failing item raises at its
    position exactly like the sequential loop (SPEC.md §4). ``on_done``
    fires as each result is yielded — the bar advance shared by every
    batch call site.
    """

    if jobs == 1:
        yield from _tracked((worker(item) for item in items), on_done)
        return
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        yield from _tracked(executor.map(worker, items), on_done)


#: Set to ``threads`` to keep ``--jobs`` in one process (``map_inputs``): where
#: spawning is not allowed, or on a box too small for a copy of the panel per job.
WORKERS_ENV = "GSPEC_JOBS_WORKERS"


def workers_kind() -> Literal["processes", "threads"]:
    """How ``--jobs`` runs its workers: processes, or threads when
    ``GSPEC_JOBS_WORKERS=threads``."""
    raw = os.environ.get(WORKERS_ENV, "processes").strip().lower() or "processes"
    return "threads" if raw == "threads" else "processes"


def map_processes[T, R](
    items: Sequence[T],
    worker: Callable[[T], R],
    *,
    jobs: int,
    on_done: Callable[[], None] | None = None,
) -> Iterator[R]:
    """Run ``worker`` over ``items`` in worker processes, yielding in input order.

    ``map_inputs`` runs the same shape on threads, which is right while the
    work is subprocess-bound. Screening a genome no longer is: about 60 % of
    it is pure Python (the union fold, the locus assignment, the allele-sketch
    annotation, the subspecies scan), and threads serialize that on the GIL —
    measured on 48 genomes with ``-j 3``, threads gave 1.9x and ``-j 6`` no
    more; processes give each worker its own interpreter.

    Workers are started with ``spawn``: a worker inherits neither the parent's
    memory nor its threads (the progress bar runs one), and pays the import and
    the panel-index build once, in about a second. ``worker`` and its argument
    must be picklable — a module-level function over a small dataclass — and a
    failing item raises at its position exactly like ``executor.map``.
    """
    if jobs <= 1 or len(items) <= 1 or workers_kind() == "threads":
        yield from map_inputs(items, worker, jobs=jobs, on_done=on_done)
        return
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=min(jobs, len(items)), mp_context=context) as executor:
        yield from _tracked(executor.map(worker, items), on_done)


def warn_oversubscription(jobs: int, threads: int, *, quiet: bool) -> None:
    """Stderr note when ``--jobs`` x ``--threads`` exceeds the CPU count."""
    cpu_count = os.cpu_count()
    if not quiet and cpu_count is not None and jobs * threads > cpu_count:
        print(f"--jobs {jobs} --threads {threads} oversubscribes {cpu_count} cpus", file=sys.stderr)


def terminal_rule() -> str:
    """A full-width horizontal rule for interactive sample separation.

    Returns "" unless stdout is a TTY, so redirected/collector output stays
    machine-readable and byte-identical to the non-interactive contract.
    """
    if not sys.stdout.isatty():
        return ""
    columns = shutil.get_terminal_size((80, 20)).columns
    return "─" * max(20, columns) + "\n"


def make_progress() -> Progress:
    """The gmlst column set (spinner, description, bar, M/N, %, elapsed) on
    the stderr console; stdout/stderr redirection stays OFF (see module
    docstring) so the process's stdout data stream is never captured."""
    return Progress(
        SpinnerColumn(),
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TaskProgressColumn(),
        TimeElapsedColumn(),
        console=STATUS_CONSOLE,
        redirect_stdout=False,
        redirect_stderr=False,
        transient=True,
    )


@contextmanager
def screen_progress(
    items: Sequence[object], *, quiet: bool, description: str = "Screening"
) -> Generator[tuple[BatchProgress, TaskID | None], None, None]:
    """Drive a batch over ``items`` behind the bar; yields ``(bar,
    task_id)``.

    ``task_id`` is None when the bar is INACTIVE — under ``--quiet`` or
    when stderr is not a TTY (piped/CI output keeps logs clean) — and then
    ``bar`` is the no-op shim: call sites describe/advance freely and keep
    printing the legacy per-file notes. Active, the task starts at
    ``description`` with total ``len(items)`` and call sites REPLACE their
    per-file notes with bar updates.
    """
    progress = None if quiet or len(items) <= 1 else make_progress()
    if progress is not None and progress.console.is_terminal:
        with progress:
            task_id = progress.add_task(description, total=len(items))
            yield _LiveBatch(progress, task_id, description), task_id
        return
    yield _IDLE, None
