"""Phase-affinity annotation for screen TSV inputs: `gspec typing` re-derives the
phase score the 15-column table drops (typing/phase.py), so the engine's phase
guard has the same head/tail evidence on a table that a screen JSON document
carries."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from pathlib import Path

import pytest

from gspec.align.sketch import AlleleSketch, SketchIndex
from gspec.cluster.core import GeneCall
from gspec.db.core import Database
from gspec.typing.input import FileGeneCalls
from gspec.typing.phase import annotate_phase_calls

#: One H1 allele whose k-mer codes are {1, 2}; H2 is a declared family without
#: sketches. `annotate_phase_calls` only asks the index for a family's sketches
#: and its k, so the index needs nothing else.
_INDEX = SketchIndex(
    k=27,
    families=(
        ("h1", (AlleleSketch(family="h1", antigen="z39", codes=frozenset({1, 2})),)),
        ("h2", ()),
    ),
)


def _fake_index(_db_dir: Path) -> SketchIndex | None:
    return _INDEX


def _fake_end_kmers(
    _contigs: Mapping[str, str], _sequence_field: str, _start: int, _end: int, _k: int
) -> frozenset[int]:
    return frozenset({1, 2})


def _fake_affinity(_ends: frozenset[int], _sketches: Iterable[AlleleSketch]) -> float | None:
    return 0.42


def _call(gene: str, *, phase: float | None = None, contig: str | None = "ctg1") -> GeneCall:
    return GeneCall(
        gene_id=gene,
        start=1,
        end=100,
        strand="+",
        coverage_pct=100.0,
        identity_pct=100.0,
        verdict="present",
        contig=contig,
        phase_pct=phase,
    )


def _database(tmp_path: Path) -> Database:
    return Database(name="fake", path=tmp_path, sequences_path=tmp_path / "sequences")


def _genome(tmp_path: Path) -> Path:
    path = tmp_path / "genome.fna"
    path.write_text(">ctg1 test\n" + "ACGT" * 25 + "\n", encoding="utf-8")
    return path


def _patch(monkeypatch: pytest.MonkeyPatch) -> None:
    import gspec.typing.phase as phase_module

    monkeypatch.setattr(phase_module, "allele_sketches", _fake_index)
    monkeypatch.setattr(phase_module, "end_kmers", _fake_end_kmers)
    monkeypatch.setattr(phase_module, "phase_affinity", _fake_affinity)


def test_phase_is_filled_from_the_genome_and_existing_values_are_kept(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a table row with a locus but no phase score, When the genome and
    the database sketches are available, Then H1/H2 calls get the phase score
    and an already-annotated call is untouched."""
    _patch(monkeypatch)
    entry = FileGeneCalls(
        file=str(_genome(tmp_path)),
        calls={
            "h1_z39": _call("h1_z39"),
            "h2_12": _call("h2_12", phase=25.0),
            "invA": _call("invA"),
            "h1_no_locus": _call("h1_no_locus", contig=None),
        },
    )
    annotated = annotate_phase_calls(entry, _database(tmp_path))
    assert annotated.calls["h1_z39"].phase_pct == 42.0
    assert annotated.calls["h2_12"].phase_pct == 25.0  # the table's own value stands
    assert annotated.calls["invA"].phase_pct is None  # not a phase family
    assert annotated.calls["h1_no_locus"].phase_pct is None  # no locus, nothing to look at


def test_a_family_without_sketches_is_left_alone(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A database whose k-mer substrate holds no allele for a family cannot say
    anything about that family's loci: the call is passed through."""
    _patch(monkeypatch)
    entry = FileGeneCalls(file=str(_genome(tmp_path)), calls={"h2_12": _call("h2_12")})
    annotated = annotate_phase_calls(entry, _database(tmp_path))
    assert annotated.calls["h2_12"].phase_pct is None


def test_missing_genome_leaves_the_calls_unchanged(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A table from another machine must still type: a missing genome simply
    leaves the phase score absent and the old fallback runs."""
    _patch(monkeypatch)
    entry = FileGeneCalls(
        file=str(tmp_path / "absent.fna"),
        calls={"h1_z39": _call("h1_z39")},
    )
    annotated = annotate_phase_calls(entry, _database(tmp_path))
    assert annotated.calls["h1_z39"].phase_pct is None


def test_calls_that_already_carry_a_phase_open_no_genome(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A screen JSON document (or a table that carries the score) pays nothing:
    the genome is not even looked for."""
    import gspec.typing.phase as phase_module

    def _never(_db_dir: Path) -> SketchIndex | None:
        raise AssertionError("the index must not be built")

    monkeypatch.setattr(phase_module, "allele_sketches", _never)
    entry = FileGeneCalls(
        file=str(tmp_path / "absent.fna"),
        calls={"h1_z39": _call("h1_z39", phase=80.0), "invA": _call("invA")},
    )
    assert annotate_phase_calls(entry, _database(tmp_path)) is entry


def test_a_table_without_a_contested_locus_never_opens_the_genome(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The two phase families at different loci is a settled genome, whatever
    the ends would say: a table gspec's own screen produced always looks like
    this (every block is assigned to its gene before the table is written), and
    reading every genome for it cost 0.26 s each on a 300-genome table without
    changing a call. Only hits of both families on one stretch of one contig are
    worth the genome."""
    import gspec.typing.phase as phase_module

    def _never(_db_dir: Path) -> SketchIndex | None:
        raise AssertionError("the index must not be built")

    monkeypatch.setattr(phase_module, "allele_sketches", _never)
    apart = FileGeneCalls(
        file=str(_genome(tmp_path)),
        calls={
            "h1_z39": _call("h1_z39", contig="ctg1"),
            "h2_12": _call("h2_12", contig="ctg2"),
            "invA": _call("invA", contig="ctg1"),  # overlaps h1_z39, but is no phase family
        },
    )
    assert annotate_phase_calls(apart, _database(tmp_path)) is apart
    # an H1 hit and an H2 hit at different places of one contig are not contested either
    elsewhere = _call("h2_12", contig="ctg1").model_copy(update={"start": 5000, "end": 5100})
    spaced = FileGeneCalls(
        file=str(_genome(tmp_path)),
        calls={"h1_z39": _call("h1_z39", contig="ctg1"), "h2_12": elsewhere},
    )
    assert annotate_phase_calls(spaced, _database(tmp_path)) is spaced
