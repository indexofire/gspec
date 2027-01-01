"""``gspec screen -d <composite>``: a composite database through the screen surface.

A composite carries ``composite.json`` instead of a panel: `screen` runs its
stages (panels, k-mer sets, in-silico PCR), refuses single-panel flags (a
composite configures its own stages) and emits the fused typing result.
"""

from __future__ import annotations

import csv
import io
import json
import random
import time
from pathlib import Path

import pytest
from click.testing import CliRunner

from gspec.cli import app
from gspec.composite.build import build_composite
from gspec.db.build import build_database
from gspec.records import Record, write_records

DB = "scheme_gene"


def _synthetic_dna(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


SEQ_DEMO = _synthetic_dna(240, seed=11)
SEQ_OTHER = _synthetic_dna(240, seed=12)

RECORDS = (
    Record(db=DB, gene="demo", sequence=SEQ_DEMO, accession="SYN-1", product="demo"),
    Record(db=DB, gene="other", sequence=SEQ_OTHER, accession="SYN-2", product="other"),
)


@pytest.fixture()
def datadir(tmp_path: Path) -> Path:
    db_dir = tmp_path / "datadir" / DB
    db_dir.mkdir(parents=True)
    write_records(RECORDS, db_dir / "records.jsonl")
    build_database(
        db_dir, name=DB, dbtype="nucl", source_urls=(), fetched_at="2026-09-17T00:00:00Z"
    )
    typing = tmp_path / "typing.json"
    typing.write_text(
        json.dumps(
            {
                "schema": "gspec.typing/2",
                "schemes": [
                    {
                        "name": "only",
                        "cutoff": 0.5,
                        "ambiguity_margin": 0.0,
                        "fallback": "untypeable",
                        "rules": [
                            {
                                "model": "best_hit",
                                "phenotype": "TypeA",
                                "gene": "demo",
                                "identity_floor": 90.0,
                                "coverage_floor": 90.0,
                            }
                        ],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    built = CliRunner().invoke(
        app,
        [
            "db",
            "build",
            DB,
            str(db_dir / "sequences"),
            "-T",
            str(typing),
            "-D",
            str(tmp_path / "datadir"),
            "-f",
        ],
    )
    assert built.exit_code == 0, built.output
    return tmp_path / "datadir"


@pytest.fixture()
def scheme(tmp_path: Path, datadir: Path) -> str:
    document = tmp_path / "scheme.json"
    document.write_text(
        json.dumps(
            {
                "schema": "gspec.composite/1",
                "name": "demo_scheme",
                "fallback": "untypeable",
                "stages": [{"name": "panel", "db": DB, "tier": "A"}],
            }
        ),
        encoding="utf-8",
    )
    build_composite(document, datadir, bundle=True)
    return "demo_scheme"


def _sample(tmp_path: Path) -> Path:
    path = tmp_path / "sample.fna"
    path.write_text(f">ctg1\n{SEQ_DEMO}\n", encoding="utf-8")
    return path


def test_screen_runs_an_installed_scheme(tmp_path: Path, datadir: Path, scheme: str) -> None:
    result = CliRunner().invoke(
        app, ["screen", "-d", scheme, str(_sample(tmp_path)), "-D", str(datadir)]
    )
    assert result.exit_code == 0, result.output
    header = result.stdout.splitlines()[0]
    assert header.split("\t")[:5] == ["FILE", "PIPELINE", "PHENOTYPE", "TIER", "STAGE"]
    row = result.stdout.splitlines()[1].split("\t")
    assert row[2] == "TypeA"
    assert row[4] == "panel"


def test_screen_scheme_json_is_the_pipeline_result(
    tmp_path: Path, datadir: Path, scheme: str
) -> None:
    result = CliRunner().invoke(
        app, ["screen", "-d", scheme, str(_sample(tmp_path)), "-D", str(datadir), "-f", "json"]
    )
    assert result.exit_code == 0, result.output
    document = json.loads(result.stdout)
    assert document["schema"] == "gspec.composite_result/1"
    assert document["files"][0]["phenotype"] == "TypeA"


def test_screen_scheme_csv_quotes_fields(tmp_path: Path, datadir: Path, scheme: str) -> None:
    import csv
    import io

    sample = tmp_path / "sample,comma.fna"
    sample.write_text(f">ctg1\n{SEQ_DEMO}\n", encoding="utf-8")
    result = CliRunner().invoke(
        app,
        ["screen", "-d", scheme, str(sample), "-D", str(datadir), "--format", "csv"],
    )
    assert result.exit_code == 0, result.output
    rows = list(csv.reader(io.StringIO(result.stdout)))
    assert rows[0] == [
        "FILE",
        "PIPELINE",
        "PHENOTYPE",
        "TIER",
        "STAGE",
        "SCORE",
        "EVIDENCE",
    ]
    assert rows[1][0] == str(sample)
    assert rows[1][2] == "TypeA"


def test_screen_rejects_database_flags_for_a_scheme(
    tmp_path: Path, datadir: Path, scheme: str
) -> None:
    result = CliRunner().invoke(
        app,
        ["screen", "-d", scheme, str(_sample(tmp_path)), "-D", str(datadir), "-i", "95"],
    )
    assert result.exit_code == 2
    assert "--minid" in result.stderr
    assert "composite database" in result.stderr


def test_composite_all_negative_returns_untypeable(
    tmp_path: Path, datadir: Path, scheme: str
) -> None:
    """A stage that finds nothing must fall through to untypeable, not abort
    the pipeline with TYPING_NO_DATA."""
    negative = tmp_path / "negative.fna"
    negative.write_text(f">ctg1\n{_synthetic_dna(240, seed=99)}\n", encoding="utf-8")
    result = CliRunner().invoke(app, ["screen", "-d", scheme, str(negative), "-D", str(datadir)])
    assert result.exit_code == 0, result.stderr
    row = result.stdout.splitlines()[1].split("\t")
    assert row[2] == "untypeable"
    assert row[4] == "-"


def test_composite_reads_mode_is_a_clear_usage_error(
    tmp_path: Path, datadir: Path, scheme: str
) -> None:
    result = CliRunner().invoke(
        app,
        [
            "screen",
            "-d",
            scheme,
            "-D",
            str(datadir),
            "-1",
            str(Path(__file__).parent / "data" / "reads" / "s1_1.fq.gz"),
        ],
    )
    assert result.exit_code == 2
    assert "composite" in result.stderr
    assert "INVALID_FASTA" not in result.stderr


def test_composite_minimap2_assembly_is_a_clear_usage_error(
    tmp_path: Path, datadir: Path, scheme: str
) -> None:
    result = CliRunner().invoke(
        app,
        ["screen", "-d", scheme, str(_sample(tmp_path)), "-D", str(datadir), "-a", "minimap2"],
    )
    assert result.exit_code == 2
    assert "composite" in result.stderr
    assert "INVALID_FASTA" not in result.stderr


def test_unknown_name_is_a_database_not_found(tmp_path: Path, datadir: Path) -> None:
    result = CliRunner().invoke(
        app, ["screen", "-d", "nope", str(_sample(tmp_path)), "-D", str(datadir)]
    )
    assert result.exit_code != 0
    assert "DATABASE_NOT_FOUND" in result.stderr


def test_a_bundled_composite_runs_from_a_bare_datadir(
    tmp_path: Path, datadir: Path, scheme: str
) -> None:
    """The composite directory goes anywhere; only it needs to be in the datadir."""
    import shutil

    bare = tmp_path / "bare"
    bare.mkdir()
    shutil.copytree(datadir / scheme, bare / scheme)
    result = CliRunner().invoke(
        app, ["screen", "-D", str(bare), "-d", scheme, str(_sample(tmp_path))]
    )
    assert result.exit_code == 0, result.output
    assert result.stdout.splitlines()[1].split("\t")[2] == "TypeA"


def test_composite_build_pins_db_root_and_copies_panels(
    tmp_path: Path, datadir: Path, scheme: str
) -> None:
    """`db build -C --bundle` is how a distributable composite is made."""
    document = json.loads((datadir / scheme / "composite.json").read_text(encoding="utf-8"))
    assert document["db_root"] == "dbs"
    assert (datadir / scheme / "dbs" / DB / "sequences").is_file()


def test_composite_rejects_mash_prescreen_flags(tmp_path: Path, datadir: Path, scheme: str) -> None:
    """A composite's stages own the prescreen declaration; a CLI mash flag
    must not be silently ignored."""
    library = tmp_path / "mash.json"
    library.write_text("{}", encoding="utf-8")
    result = CliRunner().invoke(
        app,
        [
            "screen",
            "-d",
            scheme,
            str(_sample(tmp_path)),
            "-D",
            str(datadir),
            "--mash-library",
            str(library),
        ],
    )
    assert result.exit_code == 2
    assert "USAGE_ERROR" in result.stderr
    assert "--mash-library" in result.stderr


def test_screen_composite_honors_nopath(tmp_path: Path, datadir: Path, scheme: str) -> None:
    sample = _sample(tmp_path)
    result = CliRunner().invoke(
        app, ["screen", "-d", scheme, str(sample), "-D", str(datadir), "-p"]
    )
    assert result.exit_code == 0, result.stderr
    assert result.stdout.splitlines()[1].split("\t")[0] == sample.name


def _sample_named(tmp_path: Path, name: str, sequence: str) -> Path:
    path = tmp_path / name
    path.write_text(f">ctg1\n{sequence}\n", encoding="utf-8")
    return path


@pytest.mark.parametrize("output_format", ["tsv", "csv"])
def test_composite_screen_streams_one_chunk_per_file(
    tmp_path: Path, datadir: Path, scheme: str, output_format: str
) -> None:
    """Given a multi-file composite run with emit, When streamed, Then the
    header chunk leads and every file's fused row arrives as its own chunk in
    input order, with byte-identical chunk concatenation and buffered text."""
    from gspec.engines import OutputFormat
    from gspec.screening.contigs import run_screen

    files = [
        _sample_named(tmp_path, "a.fna", SEQ_DEMO),
        _sample_named(tmp_path, "b.fna", SEQ_OTHER),
        _sample_named(tmp_path, "c.fna", SEQ_DEMO),
    ]
    fmt = OutputFormat.tsv if output_format == "tsv" else OutputFormat.csv
    collected: list[str] = []
    streamed = run_screen(
        files,
        scheme,
        datadir,
        80.0,
        80.0,
        1,
        1,
        None,
        quiet=True,
        noheader=False,
        nopath=False,
        debug=False,
        output_format=fmt,
        emit=collected.append,
    )
    buffered = run_screen(
        files,
        scheme,
        datadir,
        80.0,
        80.0,
        1,
        1,
        None,
        quiet=True,
        noheader=False,
        nopath=False,
        debug=False,
        output_format=fmt,
    )
    assert streamed == buffered == "".join(collected)
    assert len(collected) == len(files) + 1
    delimiter = "," if output_format == "csv" else "\t"
    assert next(csv.reader(io.StringIO(collected[0]), delimiter=delimiter))[0] == "FILE"
    assert [
        next(csv.reader(io.StringIO(chunk), delimiter=delimiter))[0] for chunk in collected[1:]
    ] == [str(path) for path in files]


def test_composite_json_emit_is_single_document(tmp_path: Path, datadir: Path, scheme: str) -> None:
    """Given --format json, When streamed, Then emit receives exactly one
    complete gspec.composite_result/1 document at the end."""
    from gspec.engines import OutputFormat
    from gspec.screening.contigs import run_screen

    files = [
        _sample_named(tmp_path, "a.fna", SEQ_DEMO),
        _sample_named(tmp_path, "b.fna", SEQ_OTHER),
    ]
    collected: list[str] = []
    streamed = run_screen(
        files,
        scheme,
        datadir,
        80.0,
        80.0,
        1,
        1,
        None,
        quiet=True,
        noheader=False,
        nopath=False,
        debug=False,
        output_format=OutputFormat.json,
        emit=collected.append,
    )
    assert len(collected) == 1 and collected[0] == streamed
    document = json.loads(collected[0])
    assert document["schema"] == "gspec.composite_result/1"
    assert [entry["phenotype"] for entry in document["files"]] == ["TypeA", "untypeable"]


def test_composite_file1_emits_before_slow_file2_completes(
    tmp_path: Path, datadir: Path, scheme: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given --jobs 2 with file 2 delayed, When streaming a composite, Then
    file 1's row is emitted while file 2 is still running."""
    import gspec.composite.runner as runner
    from gspec.composite.calls import FileCall
    from gspec.engines import OutputFormat
    from gspec.screening.contigs import run_screen

    files = [
        _sample_named(tmp_path, "a.fna", SEQ_DEMO),
        _sample_named(tmp_path, "b.fna", SEQ_DEMO),
    ]
    real = runner.run_planned_file
    slow_done: dict[str, float] = {}

    def slow(plan: runner.CompositePlan, path: Path) -> FileCall:
        result = real(plan, path)
        if path.name == "b.fna":
            time.sleep(0.4)
            slow_done["at"] = time.monotonic()
        return result

    monkeypatch.setattr(runner, "run_planned_file", slow)
    monkeypatch.setenv("GSPEC_JOBS_WORKERS", "threads")
    stamps: list[tuple[str, float]] = []
    run_screen(
        files,
        scheme,
        datadir,
        80.0,
        80.0,
        1,
        2,
        None,
        quiet=True,
        noheader=False,
        nopath=False,
        debug=False,
        output_format=OutputFormat.tsv,
        emit=lambda chunk: stamps.append((chunk, time.monotonic())),
    )
    first = next((at, chunk) for chunk, at in stamps if chunk.startswith(str(files[0])))
    assert first[0] < slow_done["at"]


def test_composite_rejects_invalid_threads_and_jobs(
    tmp_path: Path, datadir: Path, scheme: str
) -> None:
    for flag, value in (("-t", "0"), ("-j", "0")):
        result = CliRunner().invoke(
            app,
            ["screen", "-d", scheme, str(_sample(tmp_path)), "-D", str(datadir), flag, value],
        )
        assert result.exit_code == 2
        assert "must be" in result.stderr
