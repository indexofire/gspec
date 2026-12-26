"""Unit tests for the gseek alignment bridge."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Literal

import pytest

from gspec.align import blast, minimap2_run
from gspec.align import gseek as gseek_engine
from gspec.align.gseek import (
    blast_db_ready,
    cached_target_refs,
    iter_paf_gseek,
    run_blast_gseek,
    supports_api_refs,
)
from gspec.align.paf import PafRecord
from gspec.db.core import Database
from gspec.errors import DependencyError, GspecError, InputError
from gspec.report import ScreeningParams


@dataclass
class _Record:
    query_id: str = "contig1"
    target_id: str = "gspec|db=test|gene=abc|acc=1|func=x"
    query_length: int | None = 100
    target_length: int | None = 100
    query_start: int | None = 10
    query_end: int | None = 20
    target_start: int | None = 30
    target_end: int | None = 40
    identity: float | None = 99.0
    aligned_length: int | None = 11
    matches: int | None = 10
    gap_count: int | None = 1
    gap_openings: int | None = 1
    evalue: float | None = 1e-20
    mapq: int | None = 42
    target_description: str | None = "abc product"
    is_primary: bool = True
    tags: dict[str, str] | None = None
    reverse: bool = False

    def __post_init__(self) -> None:
        if self.tags is None:
            self.tags = {}

    @property
    def is_reverse(self) -> bool:
        return self.reverse


class _FakeGseek:
    def __init__(self, records: list[_Record]) -> None:
        self.records = records
        self.kwargs: dict[str, object] = {}

    def align(self, **kwargs: object) -> SimpleNamespace:
        self.kwargs = kwargs
        return SimpleNamespace(records=tuple(self.records))


def _database(tmp_path: Path) -> Database:
    return Database(name="test", path=tmp_path, sequences_path=tmp_path / "sequences")


class _FakeBatchGseek(_FakeGseek):
    """A gseek with the multi-query API: records tagged with their batch index."""

    def align_many(self, *, annotate_batch: bool, **kwargs: object) -> SimpleNamespace:
        self.kwargs = kwargs
        return SimpleNamespace(records=tuple(self.records))


def test_gseek_bridge_passes_the_panels_task_and_word_size(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The bridge hands gseek the search the panel asked for in ``screen.json``
    — ``blast_task`` (megablast, dc-megablast) and ``blast_word_size`` — so a
    panel calibrated on megablast is screened on megablast and protein
    databases keep their ``blastx-fast``."""
    from gspec.align.gseek import blast_params

    params = ScreeningParams(db="test", blast_task="megablast", blast_word_size=16)
    got = blast_params(params, dbtype="nucl")
    assert (got["task"], got["word_size"], got["min_identity"], got["dust"]) == (
        "megablast",
        16,
        params.minid,
        False,
    )
    assert blast_params(ScreeningParams(db="test"), dbtype="nucl")["task"] == "blastn"
    assert "word_size" not in blast_params(ScreeningParams(db="test"), dbtype="nucl")
    assert blast_params(params, dbtype="prot")["task"] == "blastx-fast"

    fake = _FakeGseek([_Record()])
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: fake)
    run_blast_gseek(">q\nACGT\n", _database(tmp_path), params, dbtype="nucl")
    sent = fake.kwargs["params"]
    assert isinstance(sent, dict) and sent["task"] == "megablast" and sent["word_size"] == 16


@pytest.mark.parametrize(("coverage", "culled"), [("best_hsp", True), ("union", False)])
def test_culling_follows_the_coverage_model(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    coverage: Literal["best_hsp", "union"],
    culled: bool,
) -> None:
    """``culling_limit 1`` keeps one HSP per subject — right for parity
    coverage, wrong for ``union``, which needs every block of a split locus.
    Both the single-file and batch bridges take the policy from the coverage
    model instead of culling unconditionally."""
    from gspec.align.gseek import culling_limit, run_blast_many_gseek

    params = ScreeningParams(db="test", coverage=coverage)
    assert culling_limit(params) == (1 if culled else None)

    single = _FakeGseek([_Record()])
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: single)
    run_blast_gseek(">q\nACGT\n", _database(tmp_path), params, dbtype="nucl")
    sent_single = single.kwargs["params"]
    assert isinstance(sent_single, dict) and ("culling_limit" in sent_single) is culled

    batch = _FakeBatchGseek(
        [_Record(tags={"batch_index": "0"}), _Record(tags={"batch_index": "1"})]
    )
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: batch)
    groups = run_blast_many_gseek(
        [tmp_path / "a.fna", tmp_path / "b.fna"], _database(tmp_path), params, dbtype="nucl"
    )
    assert groups is not None and [len(group) for group in groups] == [1, 1]
    sent = batch.kwargs["params"]
    assert isinstance(sent, dict) and ("culling_limit" in sent) is culled
    assert sent["task"] == "blastn"


def test_blast_mapping_preserves_blast_coordinates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake = _FakeGseek([_Record()])
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: fake)
    rows = run_blast_gseek(
        ">contig1\nACGT\n",
        _database(tmp_path),
        ScreeningParams(db="test", threads=2),
        dbtype="nucl",
    )
    assert len(rows) == 1
    row = rows[0]
    assert (row.qseqid, row.qstart, row.qend, row.qlen) == ("contig1", 11, 20, 100)
    assert (row.sseqid, row.sstart, row.send, row.slen) == (
        "gspec|db=test|gene=abc|acc=1|func=x",
        31,
        40,
        100,
    )
    assert row.sstrand == "plus"
    assert (row.evalue, row.length, row.pident, row.gaps, row.gapopen) == (
        1e-20,
        11,
        99.0,
        1,
        1,
    )
    assert row.stitle == "abc product"
    assert fake.kwargs["threads"] == 2
    assert fake.kwargs["record_manifest"] is False


def test_gseek_session_reuses_resolver_across_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given two BLAST queries in one process, When both go through gseek,
    Then the bridge reuses the same ToolResolver — avoiding per-file
    blastn/makeblastdb (and optional BLAST tool) version probes."""
    pytest.importorskip("gseek")
    fake = _FakeGseek([_Record()])
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: fake)
    db = _database(tmp_path)
    run_blast_gseek(">contig1\nACGT\n", db, ScreeningParams(db="test"), dbtype="nucl")
    first = fake.kwargs["resolver"]
    run_blast_gseek(">contig1\nACGT\n", db, ScreeningParams(db="test"), dbtype="nucl")
    assert fake.kwargs["resolver"] is first


def testcached_target_refs_are_cached_until_the_file_changes(tmp_path: Path) -> None:
    """Given an unchanged target, When the bridge needs refs twice, Then it
    reuses the same InputRef tuple; touching the file invalidates the cache."""
    pytest.importorskip("gseek")
    db = _database(tmp_path)
    db.sequences_path.write_text(">target\nACGT\n", encoding="utf-8")
    first = cached_target_refs(db)
    second = cached_target_refs(db)
    assert first is not None and first is second
    db.sequences_path.write_text(">target\nACGTACGT\n", encoding="utf-8")
    third = cached_target_refs(db)
    assert third is not None and third is not first


def testblast_db_ready_detects_the_index_prefix(tmp_path: Path) -> None:
    """Given a sequences file with/without a BLAST index, When checked, Then
    the external-db optimization is enabled only when the prefix exists."""
    db = _database(tmp_path)
    db.sequences_path.write_text(">target\nACGT\n", encoding="utf-8")
    assert blast_db_ready(db) is False
    (tmp_path / "sequences.nin").touch()
    assert blast_db_ready(db) is True


def testsupports_api_refs_checks_the_align_signature() -> None:
    """Given an align() without target_refs, When probed, Then the bridge does
    not pass the newer keyword (gseek 0.10.2 compatibility)."""

    class OldGseek:
        def align(self, **kwargs: object) -> object:
            return kwargs

    class NewGseek:
        def align(self, *, target_refs: object = None) -> object:
            return target_refs

    assert supports_api_refs(OldGseek()) is False
    assert supports_api_refs(NewGseek()) is True


def test_blast_mapping_reverse_and_protein_params(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake = _FakeGseek([_Record(reverse=True)])
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: fake)
    rows = run_blast_gseek(
        ">contig1\nACGT\n",
        _database(tmp_path),
        ScreeningParams(db="test"),
        dbtype="prot",
    )
    assert (rows[0].sstart, rows[0].send, rows[0].sstrand) == (40, 31, "N/A")
    params = fake.kwargs["params"]
    assert isinstance(params, dict)
    assert params["task"] == "blastx-fast"
    assert params["seg"] is False
    assert "min_identity" not in params


def test_paf_mapping_and_paired_query(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    record = _Record(
        query_id="read1",
        target_id="gene1",
        query_start=0,
        query_end=99,
        target_start=5,
        target_end=104,
        matches=99,
        aligned_length=100,
        mapq=7,
        tags={"NM": "1", "cs": ":100"},
    )
    fake = _FakeGseek([record])
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: fake)
    r1 = tmp_path / "r1.fq"
    r2 = tmp_path / "r2.fq"
    r1.write_text("@r1\nACGT\n+\nIIII\n")
    r2.write_text("@r2\nACGT\n+\nIIII\n")
    rows = list(
        iter_paf_gseek(
            [(r1, r2)],
            _database(tmp_path),
            read_type="sr",
            threads=2,
            nm_tags=True,
        )
    )
    assert rows == [
        PafRecord(
            qname="read1",
            qlen=100,
            qstart=0,
            qend=99,
            strand="+",
            tname="gene1",
            tlen=100,
            tstart=5,
            tend=104,
            nmatch=99,
            alen=100,
            mapq=7,
            is_primary=True,
            nm=1,
            cs=":100",
        )
    ]
    assert fake.kwargs["query"] == (r1, r2)
    assert fake.kwargs["paired"] is True
    params = fake.kwargs["params"]
    assert isinstance(params, dict)
    assert params == {"preset": "sr", "secondary": "all", "cs": True, "k": 11, "w": 6, "B": 2}


def test_run_blastn_dispatches_to_gseek(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    query = tmp_path / "q.fa"
    query.write_text(">contig1\nACGT\n")
    database = _database(tmp_path)
    params = ScreeningParams(db="test")
    sentinel = blast.BlastRow(
        qseqid="contig1",
        qstart=1,
        qend=10,
        qlen=100,
        sseqid="gene1",
        sstart=1,
        send=10,
        slen=100,
        sstrand="plus",
        evalue=1e-20,
        length=10,
        pident=100.0,
        gaps=0,
        gapopen=0,
        stitle="x",
    )

    def _new(*args: object, **kwargs: object) -> list[blast.BlastRow]:
        return [sentinel]

    monkeypatch.setattr(blast, "run_blast_gseek", _new)
    assert blast.run_blastn(query, database, params, dbtype="nucl") == [sentinel]


def test_iter_minimap2_dispatches_to_gseek(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    database = _database(tmp_path)
    expected = PafRecord(
        qname="read1",
        qlen=100,
        qstart=0,
        qend=99,
        strand="+",
        tname="gene1",
        tlen=100,
        tstart=1,
        tend=100,
        nmatch=99,
        alen=100,
        mapq=60,
    )

    def _rows(*args: object, **kwargs: object) -> object:
        return iter([expected])

    monkeypatch.setattr(minimap2_run, "iter_paf_gseek", _rows)
    rows = list(
        minimap2_run.iter_minimap2([(tmp_path / "r.fq", None)], database, read_type="sr", threads=1)
    )
    assert rows == [expected]


def test_minimap2_long_target_names_disable_index(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    long = Database(name="long", path=tmp_path, sequences_path=tmp_path / "long.fa")
    long.sequences_path.write_text(">" + "x" * 256 + "\nACGT\n")
    fake = _FakeGseek([])
    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: fake)
    rows = list(
        iter_paf_gseek(
            [(tmp_path / "r.fq", None)],
            long,
            read_type="sr",
            threads=1,
        )
    )
    assert rows == []
    assert fake.kwargs["index"] == "none"


def test_index_policy_cache_invalidates_when_target_changes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a cached long-name policy, When the target is replaced with short
    names, Then the policy is recomputed instead of reusing the stale entry."""

    database = Database(name="changing", path=tmp_path, sequences_path=tmp_path / "changing.fa")
    database.sequences_path.write_text(">" + "x" * 256 + "\nACGT\n", encoding="utf-8")
    fake = _FakeGseek([])
    monkeypatch.setattr(gseek_engine, "_gseek", lambda: fake)
    list(iter_paf_gseek([(tmp_path / "r.fq", None)], database, read_type="sr", threads=1))
    assert fake.kwargs["index"] == "none"

    database.sequences_path.write_text(">short\nACGT\n", encoding="utf-8")
    list(iter_paf_gseek([(tmp_path / "r.fq", None)], database, read_type="sr", threads=1))
    assert fake.kwargs["index"] == "auto"


def test_gseek_missing_minimap2_maps_to_dependency_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given gseek reports a missing minimap2, When the bridge runs, Then the
    MISSING_DEPENDENCY contract (exit 3) is preserved."""
    errors = pytest.importorskip("gseek.errors")

    class MissingTool:
        def align(self, **kwargs: object) -> object:
            raise errors.ToolNotFoundError("minimap2: not found")

    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: MissingTool())
    database = _database(tmp_path)
    with pytest.raises(DependencyError) as excinfo:
        list(iter_paf_gseek([(tmp_path / "r.fq", None)], database, read_type="sr", threads=1))

    assert excinfo.value.code == "MISSING_DEPENDENCY"
    assert excinfo.value.exit_code == 3
    assert excinfo.value.context["binary"] == "minimap2"


def test_gseek_batch_input_error_maps_to_invalid_input(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given gseek rejects a batch query as malformed input, When the batch
    bridge runs, Then gspec raises INVALID_INPUT (exit 5), not GSEEK_FAILED."""
    errors = pytest.importorskip("gseek.errors")
    from gspec.align.gseek import run_blast_many_gseek

    class BadBatch:
        def align_many(self, *, annotate_batch: bool, **kwargs: object) -> object:
            assert annotate_batch is True
            raise errors.InputError("input stream is truncated or corrupt")

    monkeypatch.setattr("gspec.align.gseek._gseek", lambda: BadBatch())
    with pytest.raises(InputError) as excinfo:
        run_blast_many_gseek(
            [tmp_path / "a.fa"],
            _database(tmp_path),
            ScreeningParams(db="test"),
            dbtype="nucl",
        )

    assert excinfo.value.code == "INVALID_INPUT"
    assert excinfo.value.exit_code == 5
    assert "truncated or corrupt" in str(excinfo.value)


def test_iter_paf_gseek_keeps_typed_record_errors(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    record = _Record(query_start=None)

    class Fake:
        def align(self, **kwargs: object) -> object:
            return SimpleNamespace(records=(record,))

    monkeypatch.setattr(gseek_engine, "_gseek", lambda: Fake())
    with pytest.raises(GspecError) as excinfo:
        list(
            iter_paf_gseek(
                [(tmp_path / "r.fq", None)], _database(tmp_path), read_type="sr", threads=1
            )
        )
    assert excinfo.value.code == "GSEEK_RECORD_INVALID"


def test_gseek_tool_version_error_is_a_dependency_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    errors = pytest.importorskip("gseek.errors")

    class OldTool:
        def align(self, **kwargs: object) -> object:
            raise errors.ToolVersionError("minimap2 2.0 too old")

    monkeypatch.setattr(gseek_engine, "_gseek", lambda: OldTool())
    with pytest.raises(DependencyError) as excinfo:
        list(
            iter_paf_gseek(
                [(tmp_path / "r.fq", None)], _database(tmp_path), read_type="sr", threads=1
            )
        )
    assert excinfo.value.code == "MISSING_DEPENDENCY"
    assert excinfo.value.context["binary"] == "minimap2"
