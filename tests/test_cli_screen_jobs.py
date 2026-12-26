"""Integration tests: --jobs parallel screening (gspec extension) — input-order
stdout, threads determinism, and validation, over the real pipeline on tinyamr."""

import gzip
import json
import os
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from gspec.align.gseek import batch_supported
from gspec.cli import app
from gspec.db.build import build_database
from gspec.db.core import make_blast_db
from gspec.records import Record, write_records

FIXTURE_DB_DIR = Path(__file__).parent / "data" / "db"
CONTIGS = Path(__file__).parent / "data" / "contigs"
# Six inputs with duplicate paths (dedup only exists in summary mode).
SIX_FILES = [
    CONTIGS / name for name in ("full.fa", "sort.fa", "gap.fa", "full.fa", "none.fa", "sort.fa")
]

runner = CliRunner()


@pytest.fixture()
def datadir(tmp_path: Path) -> Path:
    """Fresh datadir with a built tinyamr index, one per test."""
    target = tmp_path / "datadir"
    shutil.copytree(FIXTURE_DB_DIR, target)
    make_blast_db(target / "tinyamr" / "sequences", "tinyamr")
    return target


def screen(datadir: Path, *extra: str) -> Result:
    """Invoke `gspec screen ... --db tinyamr --datadir <dd> [extra]`."""
    return runner.invoke(app, ["screen", "--db", "tinyamr", "--datadir", str(datadir), *extra])


@pytest.mark.skipif(not batch_supported(), reason="gseek batch API unavailable")
def test_gseek_batch_stdout_matches_per_file(
    datadir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given several FASTA inputs, When gseek's batch path screens them, Then
    stdout is byte-identical to the per-file gseek path (batch only changes
    execution, not the report)."""
    files = [str(path) for path in SIX_FILES]
    args = ["screen", "--db", "tinyamr", "--datadir", str(datadir), "--nopath", "--jobs", "2"]
    batch = runner.invoke(app, [*args, *files])
    monkeypatch.setattr("gspec.screening.batch.batch_supported", lambda: False)
    per_file = runner.invoke(app, [*args, *files])
    assert batch.exit_code == 0, batch.stderr
    assert per_file.exit_code == 0, per_file.stderr
    assert batch.stdout == per_file.stdout


@pytest.mark.skipif(not batch_supported(), reason="gseek batch API unavailable")
def test_gseek_batch_jobs_4_stdout_matches_per_file(
    datadir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given --jobs 4, When the gseek batch path splits inputs into chunks,
    Then stdout still matches the per-file gseek path in input order."""
    files = [str(path) for path in SIX_FILES]
    args = ["screen", "--db", "tinyamr", "--datadir", str(datadir), "--nopath", "--jobs", "4"]
    batch = runner.invoke(app, [*args, *files])
    monkeypatch.setattr("gspec.screening.batch.batch_supported", lambda: False)
    per_file = runner.invoke(app, [*args, *files])
    assert batch.exit_code == 0, batch.stderr
    assert per_file.exit_code == 0, per_file.stderr
    assert batch.stdout == per_file.stdout


def test_jobs_2_corrupt_gzip_in_batch_is_invalid_input(datadir: Path, tmp_path: Path) -> None:
    """Given --jobs 2 and a truncated .fa.gz among FASTA inputs, When the batch
    worker rejects it, Then the typed INVALID_INPUT error survives the process
    boundary and exits 5."""
    blob = gzip.compress((CONTIGS / "full.fa").read_bytes())
    truncated = tmp_path / "truncated.fa.gz"
    truncated.write_bytes(blob[: len(blob) * 3 // 5])
    result = runner.invoke(
        app,
        [
            "screen",
            str(CONTIGS / "full.fa"),
            str(truncated),
            "--db",
            "tinyamr",
            "--datadir",
            str(datadir),
            "--jobs",
            "2",
            "--quiet",
        ],
    )
    assert result.exit_code == 5
    assert json.loads(result.stderr.splitlines()[-1])["code"] == "INVALID_INPUT"


def test_jobs_4_stdout_identical_to_jobs_1(datadir: Path) -> None:
    """Given six inputs (duplicates included), When screened --jobs 1 vs
    --jobs 4, Then stdout is byte-identical (SPEC §4: input order always)."""
    files = [str(path) for path in SIX_FILES]
    seq = screen(datadir, "--jobs", "1", "--nopath", *files)
    par = screen(datadir, "--jobs", "4", "--nopath", *files)
    assert seq.exit_code == 0
    assert par.exit_code == 0
    assert par.stdout == seq.stdout


def test_jobs_default_matches_explicit_1(datadir: Path) -> None:
    """Given the same inputs with no --jobs and with --jobs 1, When compared,
    Then stdout AND stderr are byte-identical (default = sequential path)."""
    files = [str(path) for path in SIX_FILES]
    default = screen(datadir, "--nopath", *files)
    explicit = screen(datadir, "--jobs", "1", "--nopath", *files)
    assert default.exit_code == 0
    assert explicit.exit_code == 0
    assert explicit.stdout == default.stdout
    assert explicit.stderr == default.stderr


def test_gseek_batch_normalizes_lowercase_and_blank_line_fasta(
    datadir: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given FASTA inputs with lowercase bases and blank lines, When the batch
    path screens them, Then the result matches the per-file path byte-for-byte."""
    source = (CONTIGS / "full.fa").read_text(encoding="utf-8")
    lowercase = "\n\n".join(source.lower().splitlines()) + "\n\n"
    first = tmp_path / "lower_a.fa"
    second = tmp_path / "lower_b.fa"
    first.write_text(lowercase, encoding="utf-8")
    second.write_text(lowercase, encoding="utf-8")
    args = ["--db", "tinyamr", "--datadir", str(datadir), "--nopath", "--jobs", "2"]
    batch = runner.invoke(app, ["screen", *args, str(first), str(second)])
    assert batch.exit_code == 0, batch.stderr
    monkeypatch.setattr("gspec.screening.batch.batch_supported", lambda: False)
    per_file = runner.invoke(app, ["screen", *args, str(first), str(second)])
    assert per_file.exit_code == 0, per_file.stderr
    assert batch.stdout == per_file.stdout
    assert "tetA" in batch.stdout


def test_gseek_batch_enforces_protein_minid(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a protein database and --minid above a mutated hit's identity,
    When --jobs 2 screens exact and mutated assemblies, Then the mutated hit is
    filtered in the batch path exactly as in the per-file path."""
    codons = {
        "A": "GCT",
        "C": "TGT",
        "D": "GAT",
        "E": "GAA",
        "F": "TTT",
        "G": "GGT",
        "H": "CAT",
        "I": "ATT",
        "K": "AAA",
        "L": "CTG",
        "M": "ATG",
        "N": "AAT",
        "P": "CCT",
        "Q": "CAA",
        "R": "CGT",
        "S": "TCT",
        "T": "ACT",
        "V": "GTT",
        "W": "TGG",
        "Y": "TAT",
    }
    protein = (
        "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTL"
        "GQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFA"
    )
    dna = "".join(codons[aa] for aa in protein)
    datadir = tmp_path / "datadir"
    db_dir = datadir / "tinyprot"
    db_dir.mkdir(parents=True)
    write_records(
        [
            Record(
                db="tinyprot",
                gene="tox",
                sequence=protein,
                accession="ACC",
                function=("virulence",),
                product="toxin",
            )
        ],
        db_dir / "records.jsonl",
    )
    build_database(
        db_dir,
        name="tinyprot",
        dbtype="prot",
        source_urls=(),
        fetched_at="2026-01-01T00:00:00Z",
    )
    exact = tmp_path / "exact.fna"
    exact.write_text(f">ctg1\n{dna}\n", encoding="utf-8")
    mutated_dna = list(protein)
    for index in (45, 55, 65):
        mutated_dna[index] = "A" if protein[index] != "A" else "G"
    mutated = tmp_path / "mutated.fna"
    mutated.write_text(f">ctg1\n{''.join(codons[aa] for aa in mutated_dna)}\n", encoding="utf-8")
    args = [
        "screen",
        "--db",
        "tinyprot",
        "--datadir",
        str(datadir),
        "--nopath",
        "--jobs",
        "2",
        "--minid",
        "99.5",
        str(exact),
        str(mutated),
    ]
    batch = runner.invoke(app, args)
    assert batch.exit_code == 0, batch.stderr
    monkeypatch.setattr("gspec.screening.batch.batch_supported", lambda: False)
    per_file = runner.invoke(app, args)
    assert per_file.exit_code == 0, per_file.stderr
    assert batch.stdout == per_file.stdout
    assert "exact.fna" in batch.stdout
    assert "mutated.fna" not in batch.stdout


def test_jobs_4_stderr_chatter_multiset_matches_jobs_1(
    datadir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given six inputs, When screened --jobs 1 vs --jobs 4, Then stderr holds
    the SAME lines as a multiset — order may interleave under --jobs > 1, so
    lines are compared sorted, never in sequence. cpu_count is pinned high so
    the oversubscription note (fires only on machines with < 4 cpus) stays out
    of the comparison."""
    monkeypatch.setattr(os, "cpu_count", lambda: 64)
    files = [str(path) for path in SIX_FILES]
    seq = screen(datadir, "--jobs", "1", *files)
    par = screen(datadir, "--jobs", "4", *files)
    assert seq.exit_code == 0
    assert par.exit_code == 0
    assert sorted(par.stderr.splitlines()) == sorted(seq.stderr.splitlines())


def test_threads_4_stdout_identical_to_threads_1(datadir: Path) -> None:
    """Given six inputs, When screened --threads 1 vs --threads 4 (jobs=1),
    Then stdout is byte-identical (blastn -num_threads never changes results)."""
    files = [str(path) for path in SIX_FILES]
    single = screen(datadir, "--threads", "1", "--nopath", *files)
    multi = screen(datadir, "--threads", "4", "--nopath", *files)
    assert single.exit_code == 0
    assert multi.exit_code == 0
    assert multi.stdout == single.stdout


def test_invalid_jobs_exits_2(datadir: Path) -> None:
    """Given --jobs 0, When screening, Then exit 2 with a USAGE_ERROR envelope."""
    result = screen(datadir, "--jobs", "0", str(CONTIGS / "full.fa"))
    assert result.exit_code == 2
    assert json.loads(result.stderr)["code"] == "USAGE_ERROR"


def test_jobs_4_error_envelope_matches_sequential(datadir: Path, tmp_path: Path) -> None:
    """Given a junk file mid-list, When screened --jobs 1 vs --jobs 4, Then
    both fail identically (same exit code, same JSON envelope)."""
    junk = tmp_path / "junk.txt"
    junk.write_text("this is not sequence data at all\n", encoding="utf-8")
    files = [str(CONTIGS / "full.fa"), str(junk), str(CONTIGS / "none.fa")]
    seq = screen(datadir, "--jobs", "1", *files)
    par = screen(datadir, "--jobs", "4", *files)
    assert seq.exit_code == 5
    assert par.exit_code == 5
    # The envelope is stderr's last line (Processing chatter precedes it).
    assert json.loads(par.stderr.splitlines()[-1]) == json.loads(seq.stderr.splitlines()[-1])
