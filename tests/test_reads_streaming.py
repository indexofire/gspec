"""Iterator contract tests for the gseek-backed reads path.

``iter_minimap2`` is an iterator over gseek's PAF records, and ``screen_reads``
consumes that stream without requiring a materialized list.
"""

from collections.abc import Iterator
from pathlib import Path

import pytest

from gspec.align.minimap2_run import iter_minimap2
from gspec.align.paf import PafRecord
from gspec.db.core import Database
from gspec.screening.reads import screen_reads


def _database(tmp_path: Path) -> Database:
    return Database(name="fakedb", path=tmp_path, sequences_path=tmp_path / "sequences")


def test_iter_minimap2_delegates_to_gseek(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Given iter_minimap2, When consumed, Then it forwards the lanes, preset,
    threads, debug and nm_tags to the gseek minimap2 bridge."""
    database = _database(tmp_path)
    lanes: list[tuple[Path, Path | None]] = [(tmp_path / "r1.fq", tmp_path / "r2.fq")]
    captured: dict[str, object] = {}

    def fake_rows(
        got_lanes: list[tuple[Path, Path | None]],
        got_db: Database,
        *,
        read_type: str,
        threads: int,
        debug: bool = False,
        nm_tags: bool = False,
        secondary_alignments: int | None = None,
        secondary_ratio: float | None = None,
    ) -> Iterator[PafRecord]:
        captured.update(
            lanes=got_lanes,
            db=got_db,
            read_type=read_type,
            threads=threads,
            debug=debug,
            nm_tags=nm_tags,
            secondary_alignments=secondary_alignments,
            secondary_ratio=secondary_ratio,
        )
        return iter(())

    monkeypatch.setattr("gspec.align.minimap2_run.iter_paf_gseek", fake_rows)

    rows = iter_minimap2(
        lanes,
        database,
        read_type="sr",
        threads=3,
        debug=True,
        nm_tags=True,
        secondary_alignments=1000,
        secondary_ratio=0.5,
    )

    assert list(rows) == []
    assert captured == {
        "lanes": lanes,
        "db": database,
        "read_type": "sr",
        "threads": 3,
        "debug": True,
        "nm_tags": True,
        "secondary_alignments": 1000,
        "secondary_ratio": 0.5,
    }


def test_screen_reads_consumes_an_iterator(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Given a streaming row iterator, When screen_reads aggregates, Then the
    pipeline consumes it without requiring a materialized list."""
    sequences = tmp_path / "sequences"
    sequences.write_text(">gspec|db=db|gene=g1|acc=A|func=f product\n" + "ACGT" * 25 + "\n")
    database = Database(name="db", path=tmp_path, sequences_path=sequences)
    reads = tmp_path / "reads.fq"
    reads.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")

    def rows() -> Iterator[PafRecord]:
        yield PafRecord(
            qname="r1",
            qlen=100,
            qstart=0,
            qend=100,
            strand="+",
            tname="gspec|db=db|gene=g1|acc=A|func=f",
            tlen=100,
            tstart=0,
            tend=100,
            nmatch=100,
            alen=100,
            mapq=60,
        )

    def fake_iter(*args: object, **kwargs: object) -> Iterator[PafRecord]:
        return rows()

    monkeypatch.setattr("gspec.screening.reads.iter_minimap2", fake_iter)
    report = screen_reads(
        [(reads, None)],
        database,
        read_type="sr",
        min_breadth=90.0,
        threads=1,
    )
    assert report.genes[0].gene == "g1"
    assert report.genes[0].present is True
