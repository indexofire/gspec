"""Mash neighbours (align/mash.py): the sketch-library document, `mash dist` output,
and the synthetic rows that carry a genome's nearest reference genomes to the
designation step.
"""

import json
import os
import stat
from pathlib import Path

import pytest

from gspec.align.mash import (
    DEFAULT_NEIGHBOURS,
    NEIGHBOUR_PREFIX,
    load_sketch_library,
    nearest_per_label,
    neighbour_hits,
    neighbours,
    parse_dist,
    screen_neighbours,
)
from gspec.cluster.core import GeneCall
from gspec.errors import DatabaseError, DependencyError, InputError
from gspec.formats.tsv import HEADER, tsv_file_chunk
from gspec.report import Report
from gspec.typing.table import parse_table

DIST = (
    "ref1\tgenome.fna\t0.00144387\t0\t942/1000\n"
    "ref2\tgenome.fna\t0.0005\t1e-20\t960/1000\n"
    "ref3\tgenome.fna\t0.03\t0.5\t700/1000\n"
    "nolabel\tgenome.fna\t0.0001\t0\t999/1000\n"
)
LABELS = {"ref1": "Typhimurium", "ref2": "Typhimurium", "ref3": "Enteritidis"}


def _library(tmp_path: Path, *, label_column: str = "label") -> Path:
    """A sketch-library directory: document, labels and an (empty) sketch file."""
    (tmp_path / "lib").mkdir()
    (tmp_path / "lib" / "refs.msh").write_bytes(b"msh")
    (tmp_path / "lib" / "labels.tsv").write_text(
        f"sketch\t{label_column}\nref1\tTyphimurium\nref2\tTyphimurium\n", encoding="utf-8"
    )
    (tmp_path / "lib" / "mash.json").write_text(
        json.dumps(
            {
                "schema": "gspec.sketchdb/1",
                "name": "tiny",
                "sketches": "refs.msh",
                "labels": "labels.tsv",
                "label_column": label_column,
                "k": 21,
                "hashes": 1000,
                "note": "for the test",
            }
        ),
        encoding="utf-8",
    )
    return tmp_path / "lib"


def _fake_mash(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, output: str, code: int = 0
) -> Path:
    """A `mash` on PATH that records its argv and prints ``output``."""
    binary = tmp_path / "bin" / "mash"
    binary.parent.mkdir(exist_ok=True)
    argv_file = tmp_path / "argv.txt"
    binary.write_text(
        "#!/bin/sh\n"
        f'printf "%s\\n" "$@" > "{argv_file}"\n'
        f'cat "{tmp_path / "dist.txt"}"\n'
        f"exit {code}\n",
        encoding="utf-8",
    )
    binary.chmod(binary.stat().st_mode | stat.S_IXUSR)
    (tmp_path / "dist.txt").write_text(output, encoding="utf-8")
    monkeypatch.setenv("PATH", f"{binary.parent}{os.pathsep}{os.environ.get('PATH', '')}")
    return argv_file


def test_parse_dist_drops_unlabelled_sketches_and_sorts_nearest_first() -> None:
    parsed = parse_dist(DIST, LABELS)
    assert [(n.sketch, n.label, n.matching, n.total) for n in parsed] == [
        ("ref2", "Typhimurium", 960, 1000),
        ("ref1", "Typhimurium", 942, 1000),
        ("ref3", "Enteritidis", 700, 1000),
    ]
    assert parsed[0].identity_pct == pytest.approx(99.95)
    assert parsed[0].coverage_pct == pytest.approx(96.0)


@pytest.mark.parametrize(
    "line", ["ref1\tg\t0.01\t0\t942", "ref1\tg\tfar\t0\t942/1000", "ref1\tg\t0.01\t0\tmany/1000"]
)
def test_parse_dist_refuses_a_malformed_line(line: str) -> None:
    with pytest.raises(InputError) as refused:
        parse_dist(line, LABELS)
    assert refused.value.code == "MASH_MALFORMED"


def test_one_representative_per_label_and_at_most_top() -> None:
    every = parse_dist(DIST, LABELS)
    assert [n.sketch for n in nearest_per_label(every, DEFAULT_NEIGHBOURS)] == ["ref2", "ref3"]
    assert [n.label for n in nearest_per_label(every, 1)] == ["Typhimurium"]


def test_neighbour_rows_carry_the_label_in_the_gene_id_and_travel_through_the_table() -> None:
    """The 15-column table has no free text the typing step reads, so the label
    rides after ``mash__`` in the GENE column; identity is mash's estimate and
    the COVERAGE cell the shared hashes."""
    hits = neighbour_hits(nearest_per_label(parse_dist(DIST, LABELS), 10), "sen_sero")
    table = (
        HEADER + "\n" + tsv_file_chunk(Report(file="/x/g.fna", hits=hits), csv=False, nopath=True)
    )
    rows = parse_table("t", table)
    assert [(r.gene, r.identity_pct, r.coverage_pct, r.subject_len) for r in rows] == [
        (f"{NEIGHBOUR_PREFIX}Typhimurium", 99.95, 96.0, 1000),
        (f"{NEIGHBOUR_PREFIX}Enteritidis", 97.0, 70.0, 1000),
    ]
    assert all(row.database == "sen_sero" for row in rows)
    calls = {
        row.gene: GeneCall(
            gene_id=row.gene,
            start=1,
            end=1,
            strand="+",
            coverage_pct=row.coverage_pct,
            identity_pct=row.identity_pct,
            verdict="present",
            contig=row.contig,
        )
        for row in rows
    }
    assert neighbours(calls) == [("Typhimurium", 99.95), ("Enteritidis", 97.0)]
    calls["h1_i"] = GeneCall(
        gene_id="h1_i",
        start=1,
        end=2,
        strand="+",
        coverage_pct=100.0,
        identity_pct=100.0,
        verdict="present",
    )
    assert neighbours({}) == [] and len(neighbours(calls)) == 2  # gene rows are not neighbours


def test_a_neighbour_sharing_no_hash_still_renders_a_row_the_typing_reader_accepts() -> None:
    """A tiny genome (a plasmid, a few contigs) shares no hash with the library:
    `mash dist` reports 0/1000, and the row must still carry an ascending
    COVERAGE range, because `gspec typing` refuses `1-0/1000` as a malformed
    table — the %COVERAGE cell carries the real 0."""
    dist = "ref9\tgenome.fna\t1\t1\t0/1000\n"
    hits = neighbour_hits(
        nearest_per_label(parse_dist(dist, {"ref9": "Abortusequi"}), 10), "sen_sero"
    )
    table = (
        HEADER + "\n" + tsv_file_chunk(Report(file="/x/g.fna", hits=hits), csv=False, nopath=True)
    )
    rows = parse_table("t", table)
    assert [(r.gene, r.identity_pct, r.coverage_pct, r.subject_len) for r in rows] == [
        (f"{NEIGHBOUR_PREFIX}Abortusequi", 0.0, 0.0, 1000)
    ]
    assert "\t1-1/1000\t" in table


def test_sketch_library_is_read_from_its_document(tmp_path: Path) -> None:
    library = load_sketch_library(_library(tmp_path))
    assert (library.name, library.k, library.hashes) == ("tiny", 21, 1000)
    assert library.labels == {"ref1": "Typhimurium", "ref2": "Typhimurium"}
    assert Path(library.sketches) == tmp_path / "lib" / "refs.msh"
    assert load_sketch_library(tmp_path / "lib" / "mash.json") == library


def test_sketch_library_names_its_label_column(tmp_path: Path) -> None:
    library = load_sketch_library(_library(tmp_path, label_column="serovar"))
    assert library.labels == {"ref1": "Typhimurium", "ref2": "Typhimurium"}


def test_a_broken_sketch_library_is_a_typed_error(tmp_path: Path) -> None:
    directory = _library(tmp_path)
    document = json.loads((directory / "mash.json").read_text(encoding="utf-8"))
    for broken, code in (
        ({**document, "label_column": "nope"}, "SKETCHLIB_MALFORMED"),
        ({**document, "schema": "gspec.other/1"}, "SKETCHLIB_MALFORMED"),
        ({**document, "labels": "gone.tsv"}, "SKETCHLIB_NOT_FOUND"),
        ({**document, "sketches": "gone.msh"}, "SKETCHLIB_NOT_FOUND"),
    ):
        (directory / "mash.json").write_text(json.dumps(broken), encoding="utf-8")
        with pytest.raises(DatabaseError) as refused:
            load_sketch_library(directory)
        assert refused.value.code == code, broken
    with pytest.raises(DatabaseError) as absent:
        load_sketch_library(tmp_path / "elsewhere")
    assert absent.value.code == "SKETCHLIB_NOT_FOUND"


def test_screen_neighbours_runs_mash_with_the_library_parameters(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    argv_file = _fake_mash(tmp_path, monkeypatch, output=DIST)
    (tmp_path / "g.fna").write_text(">c\nACGT\n", encoding="utf-8")
    library = load_sketch_library(_library(tmp_path))
    library = library.model_copy(update={"labels": LABELS})

    found = screen_neighbours(library, tmp_path / "g.fna", threads=3)

    assert [(n.label, n.identity_pct) for n in found] == [
        ("Typhimurium", 99.95),
        ("Enteritidis", 97.0),
    ]
    argv = argv_file.read_text(encoding="utf-8").splitlines()
    assert argv[:3] == ["dist", "-p", "3"]
    # the query is sketched with the library's hash count; the k-mer size is
    # inherited from the sketch (mash refuses -k beside a sketch file)
    assert "-k" not in argv and argv[argv.index("-s") + 1] == "1000"
    assert argv[-2:] == [str(tmp_path / "lib" / "refs.msh"), str(tmp_path / "g.fna")]
    assert [n.label for n in screen_neighbours(library, tmp_path / "g.fna", top=1)] == [
        "Typhimurium"
    ]


def test_a_failing_mash_is_a_typed_input_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _fake_mash(tmp_path, monkeypatch, output="", code=1)
    (tmp_path / "g.fna").write_text(">c\nACGT\n", encoding="utf-8")
    with pytest.raises(InputError) as failed:
        screen_neighbours(load_sketch_library(_library(tmp_path)), tmp_path / "g.fna")
    assert failed.value.code == "MASH_FAILED"


def test_without_mash_on_path_the_screen_names_the_missing_binary(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("PATH", str(tmp_path / "nothing"))
    (tmp_path / "g.fna").write_text(">c\nACGT\n", encoding="utf-8")
    with pytest.raises(DependencyError) as missing:
        screen_neighbours(load_sketch_library(_library(tmp_path)), tmp_path / "g.fna")
    assert missing.value.code == "MISSING_DEPENDENCY"
    # a bundled library turns the prescreen on by itself: the error says which
    # library asked for mash and how to screen without it
    assert "sketch library 'tiny'" in str(missing.value)
    assert "-N / --no-mash" in str(missing.value)
    assert missing.value.context == {"binary": "mash", "library": "tiny"}


def test_mash_runs_pinned_to_one_core_where_taskset_exists(monkeypatch: pytest.MonkeyPatch) -> None:
    """mash's thread pool busy-waits while it loads the library (1.1 s of CPU
    for 0.09 s of work on 16 cores; `-p 1` does not limit it), so the call is
    prefixed with `taskset -c` a core the process may run on — chosen by pid,
    so the workers of a --jobs screen spread out. Without taskset (macOS) or
    an affinity (not Linux) mash runs unpinned."""
    import gspec.align.mash as module

    taskset: str | None = "/usr/bin/taskset"

    def which(name: str) -> str | None:
        return taskset if name == "taskset" else "/usr/bin/mash"

    def affinity(_pid: int) -> set[int]:
        return {2, 5, 9}

    def no_affinity(_pid: int) -> set[int]:
        return set()

    monkeypatch.setattr(module.shutil, "which", which)
    monkeypatch.setattr(module.os, "sched_getaffinity", affinity, raising=False)
    prefix = module.pinned_argv_prefix()
    assert prefix[:2] == ["taskset", "-c"] and int(prefix[2]) in {2, 5, 9}
    assert module.pinned_argv_prefix() == prefix  # one process, one core

    taskset = None
    assert module.pinned_argv_prefix() == []
    taskset = "/usr/bin/taskset"
    monkeypatch.setattr(module.os, "sched_getaffinity", no_affinity, raising=False)
    assert module.pinned_argv_prefix() == []
