"""Unit tests for the short-read aligners (bwa-mem2 / bowtie2) of reads screening.

These two have no legacy recipe: they run through gseek's SAM backends and
are mapped onto gspec's PAF boundary model, so the reads use-case and its
gspec.reads/2 contract stay unchanged.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace

import pytest

from gspec.align import gseek as gseek_bridge
from gspec.align.paf import PafRecord
from gspec.db.core import Database
from gspec.errors import DependencyError, GspecError


@dataclass
class _SamRecord:
    """A gseek SAM record: no PAF ``nmatch``, edits in the NM tag."""

    query_id: str = "read1"
    target_id: str = "gspec|db=test|gene=abc|acc=1|func=x"
    query_length: int | None = 150
    target_length: int | None = 600
    query_start: int | None = 0
    query_end: int | None = 150
    target_start: int | None = 5
    target_end: int | None = 155
    identity: float | None = 98.0
    aligned_length: int | None = 150
    matches: int | None = None
    gap_count: int | None = 0
    gap_openings: int | None = 0
    evalue: float | None = None
    mapq: int | None = 60
    target_description: str | None = "abc product"
    is_primary: bool = True
    is_supplementary: bool = False
    reverse: bool = False
    tags: Mapping[str, str] = field(default_factory=lambda: {"NM": "3"})

    @property
    def is_reverse(self) -> bool:
        return self.reverse


class _FakeGseek:
    def __init__(self, records: list[_SamRecord]) -> None:
        self.records = records
        self.kwargs: dict[str, object] = {}

    def align(self, **kwargs: object) -> SimpleNamespace:
        self.kwargs = kwargs
        return SimpleNamespace(records=tuple(self.records))


def _database(tmp_path: Path) -> Database:
    return Database(name="test", path=tmp_path, sequences_path=tmp_path / "sequences")


def _lane(tmp_path: Path, paired: bool = False) -> list[tuple[Path, Path | None]]:
    r1 = tmp_path / "r1.fq"
    r1.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    if not paired:
        return [(r1, None)]
    r2 = tmp_path / "r2.fq"
    r2.write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")
    return [(r1, r2)]


# ---------------------------------------------------------------------------
# Aligner selection
# ---------------------------------------------------------------------------


def test_reads_aligner_defaults_to_minimap2(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("GSPEC_READS_ALIGNER", raising=False)
    assert gseek_bridge.reads_aligner() == "minimap2"


@pytest.mark.parametrize("raw", ["bwa-mem2", "BOWTIE2", " bowtie2 "])
def test_reads_aligner_reads_the_env_var(monkeypatch: pytest.MonkeyPatch, raw: str) -> None:
    monkeypatch.setenv("GSPEC_READS_ALIGNER", raw)
    assert gseek_bridge.reads_aligner() == raw.strip().lower()


def test_reads_aligner_rejects_unknown_values(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("GSPEC_READS_ALIGNER", "bwa-mem")
    with pytest.raises(GspecError) as excinfo:
        gseek_bridge.reads_aligner()
    assert excinfo.value.code == "INVALID_READS_ALIGNER"


# ---------------------------------------------------------------------------
# SAM record -> PafRecord
# ---------------------------------------------------------------------------


def test_paf_from_sam_derives_nmatch_from_nm() -> None:
    row = gseek_bridge.paf_from_sam(_SamRecord())
    assert row == PafRecord(
        qname="read1",
        qlen=150,
        qstart=0,
        qend=150,
        strand="+",
        tname="gspec|db=test|gene=abc|acc=1|func=x",
        tlen=600,
        tstart=5,
        tend=155,
        nmatch=147,  # alen 150 - NM 3
        alen=150,
        mapq=60,
        is_primary=True,
        nm=3,
        cs=None,
    )


def test_paf_from_sam_keeps_reverse_strand() -> None:
    row = gseek_bridge.paf_from_sam(_SamRecord(reverse=True, tags={"NM": "0"}))
    assert row.strand == "-"
    assert row.nmatch == 150


def test_paf_from_sam_treats_supplementary_as_non_primary() -> None:
    """minimap2 marks supplementary rows tp:A:S; SAM uses flag 0x800."""
    supplementary = _SamRecord(is_supplementary=True)
    secondary = _SamRecord(is_primary=False)
    assert gseek_bridge.paf_from_sam(supplementary).is_primary is False
    assert gseek_bridge.paf_from_sam(secondary).is_primary is False


@pytest.mark.parametrize("tags", [{"": ""}, {"NM": "x"}])
def test_paf_from_sam_requires_an_integer_nm(tags: dict[str, str]) -> None:
    with pytest.raises(GspecError) as excinfo:
        gseek_bridge.paf_from_sam(_SamRecord(tags=tags))
    assert excinfo.value.code == "GSEEK_RECORD_INVALID"


def test_paf_from_sam_identity_matches_gspec_paf_identity() -> None:
    """(alen - NM) / alen is what gspec's PAF identity computes from a PAF row."""
    from gspec.align.paf import alignment_identity

    row = gseek_bridge.paf_from_sam(_SamRecord())
    assert row.nmatch / row.alen == pytest.approx(alignment_identity(row) / 100.0)


# ---------------------------------------------------------------------------
# iter_short_reads
# ---------------------------------------------------------------------------


def test_iter_short_reads_passes_paired_reads_and_planner_defaults(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GSPEC_ENGINE", "gseek")
    fake = _FakeGseek([_SamRecord()])
    lane = _lane(tmp_path, paired=True)
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: fake)
    database = _database(tmp_path)

    rows = list(
        gseek_bridge.iter_short_reads(
            lane,
            database,
            backend="bwa-mem2",
            threads=4,
        )
    )

    assert [row.qname for row in rows] == ["read1"]
    assert fake.kwargs["backend"] == "bwa-mem2"
    assert fake.kwargs["paired"] is True
    assert fake.kwargs["query"] == lane[0]
    assert fake.kwargs["target"] == database.sequences_path
    assert fake.kwargs["threads"] == 4
    assert fake.kwargs["index"] == "auto"
    assert fake.kwargs["record_manifest"] is False
    # No preset (a minimap2 concept) and no align-only params: gseek plans the
    # index from the same mapping, and both planners default to primary output.
    assert "params" not in fake.kwargs


@pytest.mark.parametrize("backend", ["bwa-mem2", "bowtie2"])
def test_iter_short_reads_runs_each_backend(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, backend: str
) -> None:
    monkeypatch.setenv("GSPEC_ENGINE", "gseek")
    fake = _FakeGseek([])
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: fake)
    list(
        gseek_bridge.iter_short_reads(
            _lane(tmp_path), _database(tmp_path), backend=backend, threads=1
        )
    )
    assert fake.kwargs["backend"] == backend
    assert fake.kwargs["paired"] is False


def test_iter_short_reads_refuses_the_legacy_engine(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GSPEC_ENGINE", "legacy")
    with pytest.raises(DependencyError) as excinfo:
        list(
            gseek_bridge.iter_short_reads(
                _lane(tmp_path), _database(tmp_path), backend="bowtie2", threads=1
            )
        )
    assert excinfo.value.code == "MISSING_DEPENDENCY"
    assert excinfo.value.exit_code == 3
    assert "GSPEC_ENGINE=gseek" in str(excinfo.value)


def test_iter_short_reads_rejects_minimap2_and_unknown_backends(tmp_path: Path) -> None:
    for backend in ("minimap2", "bwa"):
        with pytest.raises(GspecError) as excinfo:
            list(
                gseek_bridge.iter_short_reads(
                    _lane(tmp_path), _database(tmp_path), backend=backend, threads=1
                )
            )
        assert excinfo.value.code == "INVALID_READS_ALIGNER"


def test_iter_short_reads_missing_tool_is_a_dependency_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    errors = pytest.importorskip("gseek.errors")
    monkeypatch.setenv("GSPEC_ENGINE", "gseek")

    class MissingTool:
        def align(self, **kwargs: object) -> object:
            raise errors.ToolNotFoundError("bwa-mem2: not found")

    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: MissingTool())
    with pytest.raises(DependencyError) as excinfo:
        list(
            gseek_bridge.iter_short_reads(
                _lane(tmp_path), _database(tmp_path), backend="bwa-mem2", threads=1
            )
        )
    assert excinfo.value.code == "MISSING_DEPENDENCY"
    assert excinfo.value.context["binary"] == "bwa-mem2"


def test_iter_short_reads_gseek_failure_is_typed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GSPEC_ENGINE", "gseek")

    class Broken:
        def align(self, **kwargs: object) -> object:
            raise RuntimeError("boom")

    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: Broken())
    with pytest.raises(GspecError) as excinfo:
        list(
            gseek_bridge.iter_short_reads(
                _lane(tmp_path), _database(tmp_path), backend="bowtie2", threads=1
            )
        )
    assert excinfo.value.code == "GSEEK_FAILED"


# ---------------------------------------------------------------------------
# screen_reads dispatch
# ---------------------------------------------------------------------------


def test_screen_reads_uses_the_selected_aligner(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import gspec.screening.reads as reads_use_case

    monkeypatch.setenv("GSPEC_READS_ALIGNER", "bwa-mem2")
    seen: dict[str, object] = {}

    def _short(*args: object, **kwargs: object) -> list[PafRecord]:
        seen["backend"] = kwargs.get("backend")
        return [
            gseek_bridge.paf_from_sam(_SamRecord(target_start=0, target_end=600, tags={"NM": "0"}))
        ]

    def _minimap2(*args: object, **kwargs: object) -> object:
        raise AssertionError("minimap2 ran although another aligner was selected")

    monkeypatch.setattr(reads_use_case, "iter_short_reads", _short)
    monkeypatch.setattr(reads_use_case, "iter_minimap2", _minimap2)
    database = _database(tmp_path)
    database.sequences_path.write_text(">gspec|db=test|gene=abc|acc=1|func=x\nACGT\n")

    report = reads_use_case.screen_reads(
        _lane(tmp_path),
        database,
        read_type="sr",
        min_breadth=0.0,
        threads=1,
    )
    assert seen["backend"] == "bwa-mem2"
    assert [gene.gene for gene in report.genes] == ["abc"]


def test_screen_reads_keeps_minimap2_by_default(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import gspec.screening.reads as reads_use_case

    monkeypatch.delenv("GSPEC_READS_ALIGNER", raising=False)
    calls: list[str] = []

    def _short(*args: object, **kwargs: object) -> list[PafRecord]:
        calls.append("short")
        return []

    def _minimap2(*args: object, **kwargs: object) -> list[PafRecord]:
        calls.append("minimap2")
        return []

    monkeypatch.setattr(reads_use_case, "iter_short_reads", _short)
    monkeypatch.setattr(reads_use_case, "iter_minimap2", _minimap2)
    database = _database(tmp_path)
    database.sequences_path.write_text(">gene\nACGT\n", encoding="utf-8")
    reads_use_case.screen_reads(
        _lane(tmp_path),
        database,
        read_type="sr",
        min_breadth=0.0,
        threads=1,
    )
    assert calls == ["minimap2"]
