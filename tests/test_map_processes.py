"""``--jobs`` runs each worker in its own process (``map_processes``).

Screening a genome is no longer subprocess-bound: about 60 % of it is pure
Python, which a thread pool serializes on the GIL. Workers are started with
``spawn`` and exchange only small picklable values, so a typed error raised in
a worker has to come back as itself.
"""

from __future__ import annotations

import os
import pickle
from dataclasses import dataclass

import pytest

from gspec.errors import GspecError, InputError
from gspec.progress import map_processes, workers_kind


@dataclass(frozen=True)
class _Task:
    value: int
    fail: bool = False


def _double(task: _Task) -> tuple[int, int]:
    """Twice the value, and the pid the work ran in."""
    if task.fail:
        raise InputError(
            f"bad {task.value}", code="INPUT_NOT_FOUND", context={"value": str(task.value)}
        )
    return task.value * 2, os.getpid()


def test_results_come_back_in_input_order_from_other_processes() -> None:
    tasks = [_Task(value) for value in range(7)]
    done: list[int] = []
    results = list(map_processes(tasks, _double, jobs=3, on_done=lambda: done.append(1)))
    assert [value for value, _ in results] == [0, 2, 4, 6, 8, 10, 12]
    assert len(done) == 7  # the bar advances once per yielded result
    pids = {pid for _, pid in results}
    assert os.getpid() not in pids  # the work ran in worker processes, not here
    assert len(pids) >= 2  # and in more than one of them


def test_a_typed_error_from_a_worker_comes_back_as_itself_at_its_position() -> None:
    tasks = [_Task(1), _Task(2, fail=True), _Task(3), _Task(4)]
    seen: list[int] = []
    with pytest.raises(InputError) as failed:
        for value, _ in map_processes(tasks, _double, jobs=2):
            seen.append(value)
    assert seen == [2]  # everything before the failing position, nothing after
    assert failed.value.code == "INPUT_NOT_FOUND"
    assert failed.value.context == {"value": "2"}
    assert str(failed.value) == "bad 2"


def test_one_job_or_one_item_runs_in_this_process() -> None:
    (single,) = map_processes([_Task(5)], _double, jobs=4)
    assert single == (10, os.getpid())
    results = list(map_processes([_Task(1), _Task(2)], _double, jobs=1))
    assert [value for value, _ in results] == [2, 4]
    assert all(pid == os.getpid() for _, pid in results)


@pytest.mark.parametrize(
    "error",
    [
        InputError("nope", code="INPUT_NOT_FOUND", context={"file": "g.fna"}),
        GspecError("bare", code="UNEXPECTED"),
    ],
)
def test_typed_errors_round_trip_through_pickle(error: GspecError) -> None:
    """``code`` and ``context`` are keyword-only, which the default pickling of
    an Exception cannot supply; a worker process must not turn them into a
    TypeError on the way back."""
    clone = pickle.loads(pickle.dumps(error))
    assert type(clone) is type(error)
    assert (clone.code, clone.context, str(clone)) == (error.code, error.context, str(error))


def test_threads_escape_hatch_keeps_the_workers_in_this_process(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """``GSPEC_JOBS_WORKERS=threads`` runs the same mapping on ``map_inputs``:
    for a caller that patches the worker's dependencies in-process, or a box
    too small for a copy of the panel per job."""
    monkeypatch.setenv("GSPEC_JOBS_WORKERS", "threads")
    assert workers_kind() == "threads"
    results = list(map_processes([_Task(1), _Task(2), _Task(3)], _double, jobs=3))
    assert [value for value, _ in results] == [2, 4, 6]
    assert {pid for _, pid in results} == {os.getpid()}
    monkeypatch.setenv("GSPEC_JOBS_WORKERS", "processes")
    assert workers_kind() == "processes"
