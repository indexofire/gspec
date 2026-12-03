"""Integration tests: real bwa-mem2 / bowtie2 read screening on committed fixtures.

The two short-read aligners have no legacy recipe; they run through gseek and
must reach the same gene call as minimap2 on the tiled tetX reads. Each
aligner is skipped when its binary (or gseek) is missing.
"""

from __future__ import annotations

import importlib.util
import shutil
from pathlib import Path

import pytest

from gspec.align.gseek import SHORT_READ_ALIGNERS, reads_aligner
from gspec.db.core import Database, discover_databases
from gspec.screening.reads import GeneCoverage, screen_reads

READS_DB_DIR = Path(__file__).parent / "data" / "reads_db"
READS = Path(__file__).parent / "data" / "reads"


@pytest.fixture(scope="module")
def readsdb(tmp_path_factory: pytest.TempPathFactory) -> Database:
    datadir = tmp_path_factory.mktemp("short_reads") / "datadir"
    shutil.copytree(READS_DB_DIR, datadir)
    (database,) = discover_databases(datadir)
    return database


def _gseek_installed() -> bool:
    return importlib.util.find_spec("gseek") is not None


def _tetx(
    readsdb: Database, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, aligner: str
) -> GeneCoverage:
    """Screen the tiled tetX reads with *aligner* and return the tetX entry."""
    monkeypatch.setenv("GSPEC_READS_ALIGNER", aligner)
    monkeypatch.setenv("GSPEC_ENGINE", "gseek")
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
    assert reads_aligner() == aligner
    (entry,) = screen_reads(
        [(READS / "tetx_full.fq", None)], readsdb, read_type="sr", min_breadth=90.0, threads=1
    ).genes
    assert entry.gene == "tetX"
    return entry


@pytest.mark.skipif(not _gseek_installed(), reason="gseek not installed")
@pytest.mark.parametrize("aligner", SHORT_READ_ALIGNERS)
def test_short_read_aligner_calls_tetx_present(
    readsdb: Database, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, aligner: str
) -> None:
    if shutil.which(aligner) is None:
        pytest.skip(f"{aligner} not on PATH")
    entry = _tetx(readsdb, tmp_path, monkeypatch, aligner)
    assert entry.database == "tinyreads"
    assert entry.accession == "SYN-001"
    assert entry.function == "TETRACYCLINE"
    assert entry.present is True
    # End-to-end exact matches: no clipping, 100 % identity, every read counted.
    assert entry.breadth_pct == pytest.approx(100.0, abs=0.5)
    assert entry.mean_identity_pct == pytest.approx(100.0, abs=1e-6)
    assert entry.reads_mapped == 12
    assert entry.tlen == 522
    assert entry.mean_depth == pytest.approx(12 * 100 / 522, abs=0.05)


@pytest.mark.skipif(
    not (_gseek_installed() and shutil.which("minimap2") is not None),
    reason="gseek or minimap2 not installed",
)
def test_short_read_aligners_agree_with_minimap2(
    readsdb: Database, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    reference = _tetx(readsdb, tmp_path, monkeypatch, "minimap2")
    assert reference.present is True
    compared = 0
    for aligner in SHORT_READ_ALIGNERS:
        if shutil.which(aligner) is None:
            continue
        entry = _tetx(readsdb, tmp_path, monkeypatch, aligner)
        compared += 1
        # MAPQ scales differ between aligners; the call and its evidence agree.
        assert entry.present is reference.present
        assert entry.breadth_pct == pytest.approx(reference.breadth_pct, abs=0.5)
        assert entry.reads_mapped == reference.reads_mapped
        assert entry.tlen == reference.tlen
        assert entry.mean_depth == pytest.approx(reference.mean_depth, abs=0.05)
        assert entry.mean_identity_pct == pytest.approx(reference.mean_identity_pct, abs=0.5)
    if not compared:
        pytest.skip(f"none of {list(SHORT_READ_ALIGNERS)} on PATH")
