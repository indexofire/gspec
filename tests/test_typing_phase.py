"""Phase-affinity annotation for screen TSV inputs."""

from __future__ import annotations

from pathlib import Path

from gspec.cluster.core import GeneCall
from gspec.db.core import Database
from gspec.typing.input import FileGeneCalls
from gspec.typing.phase import annotate_phase_calls


class _Index:
    k = 27

    def of(self, family: str) -> list[str]:
        return [family]


def _call(
    gene: str,
    *,
    phase: float | None = None,
    contig: str | None = "ctg1",
) -> GeneCall:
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
    return Database(
        name="fake",
        path=tmp_path,
        sequences_path=tmp_path / "sequences",
    )


def _genome(tmp_path: Path) -> Path:
    path = tmp_path / "genome.fna"
    path.write_text(">ctg1 test\n" + "ACGT" * 25 + "\n", encoding="utf-8")
    return path


def test_phase_is_filled_from_the_genome_and_existing_values_are_kept(
    tmp_path: Path, monkeypatch
) -> None:
    """Given a table row with a locus but no phase score, When the genome and
    the database sketches are available, Then H1/H2 calls get the phase score
    and an already-annotated call is untouched."""
    import gspec.typing.phase as phase_module

    monkeypatch.setattr(phase_module, "allele_sketches", lambda _path: _Index())
    monkeypatch.setattr(phase_module, "end_kmers", lambda *args, **kwargs: {1, 2})
    monkeypatch.setattr(phase_module, "phase_affinity", lambda *args, **kwargs: 0.42)
    entry = FileGeneCalls(
        file=str(_genome(tmp_path)),
        calls={
            "h1_z39": _call("h1_z39"),
            "h2_12": _call("h2_12", phase=25.0),
            "invA": _call("invA"),
            "h2_no_locus": _call("h2_no_locus", contig=None),
        },
    )
    annotated = annotate_phase_calls(entry, _database(tmp_path))
    assert annotated.calls["h1_z39"].phase_pct == 42.0
    assert annotated.calls["h2_12"].phase_pct == 25.0
    assert annotated.calls["invA"].phase_pct is None
    assert annotated.calls["h2_no_locus"].phase_pct is None


def test_missing_genome_leaves_the_calls_unchanged(tmp_path: Path, monkeypatch) -> None:
    """A table from another machine must still type: a missing genome simply
    leaves the phase score absent and the old fallback runs."""
    import gspec.typing.phase as phase_module

    monkeypatch.setattr(phase_module, "allele_sketches", lambda _path: _Index())
    entry = FileGeneCalls(
        file=str(tmp_path / "absent.fna"),
        calls={"h1_z39": _call("h1_z39")},
    )
    annotated = annotate_phase_calls(entry, _database(tmp_path))
    assert annotated.calls["h1_z39"].phase_pct is None
