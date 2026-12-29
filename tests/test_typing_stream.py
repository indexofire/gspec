"""Streaming stdin typing: `screen | typing` flushes per file.

The streaming table parser and stdin session make piped typing incremental:
`gspec screen` ends each completed file's TSV/CSV chunk with the
`# gspec: file-end` comment and typing emits that file's result before the
next file arrives. These tests pin parser/buffered equivalence, the
head-of-line emission timing, and the typed stdin errors.
"""

from __future__ import annotations

import io
import os
import threading
import time
from collections.abc import Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner

from gspec.cli import app
from gspec.engines import OutputFormat
from gspec.errors import InputError
from gspec.tables import STREAM_BOUNDARY, STREAM_BOUNDARY_LINE
from gspec.typing.ops import run_typing
from gspec.typing.stream import iter_row_chunks
from gspec.typing.table import iter_table_stream, parse_table

DATA = Path(__file__).parent / "data" / "typing"
DB = "markers"
HEADER = (
    "#FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t"
    "%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE"
)
runner = CliRunner()


def data_row(file: str, gene: str, database: str = DB, sep: str = "\t") -> str:
    return sep.join(
        (
            file,
            "c1",
            "1",
            "90",
            "+",
            gene,
            "1-90/90",
            "===============",
            "0/0",
            "100.00",
            "100.00",
            database,
            "-",
            "-",
            "-",
        )
    )


@pytest.fixture(scope="module")
def typed_db(tmp_path_factory: pytest.TempPathFactory) -> Path:
    datadir = tmp_path_factory.mktemp("typing_stream")
    built = runner.invoke(
        app,
        [
            "db",
            "build",
            DB,
            str(DATA / "markers.fa"),
            "--datadir",
            str(datadir),
            "--typing",
            str(DATA / "typing_markers_v2.json"),
        ],
    )
    assert built.exit_code == 0, built.stderr
    return datadir


def _lines(text: str) -> Iterator[str]:
    return iter(text.splitlines(keepends=True))


@pytest.mark.parametrize("sep", ["\t", ","])
def test_stream_parser_matches_buffered_parser_and_marks_boundaries(sep: str) -> None:
    """Given a multi-file table with boundaries and comments, When parsed
    incrementally, Then rows equal parse_table's output and the boundaries
    split the stream into per-file chunks."""
    header = HEADER.replace("\t", sep)
    text = (
        f"{header}\n"
        f"{data_row('a.fa', 'marker_a', sep=sep)}\n"
        f"{STREAM_BOUNDARY_LINE}"
        f"{data_row('b.fa', 'marker_b', sep=sep)}\n"
        f"# comment skipped by both parsers\n"
        f"{data_row('b.fa', 'marker_c', sep=sep)}\n"
    )
    expected = parse_table("-", text)
    events = list(iter_table_stream(_lines(text), "-"))
    assert [event for event in events if event is None] == [None]
    assert [event for event in events if event is not None] == expected
    chunks = list(iter_row_chunks(_lines(text), label="-"))
    assert [[row.file for row in chunk] for chunk in chunks] == [
        ["a.fa"],
        ["b.fa", "b.fa"],
    ]


def test_piped_boundary_flushes_first_file_before_second_arrives(typed_db: Path) -> None:
    """Given a pipe that emits file 1 and its boundary then waits, When
    run_typing reads it, Then file 1's TSV chunk is emitted before file 2 is
    even written — the actual `screen | typing` streaming contract."""
    read_fd, write_fd = os.pipe()
    reader = os.fdopen(read_fd, "r", encoding="utf-8", newline=None)
    writer = os.fdopen(write_fd, "w", encoding="utf-8", newline="\n")
    seen_first = threading.Event()
    stop = threading.Event()
    stamps: dict[str, float] = {}
    chunks: list[str] = []

    def emit(chunk: str) -> None:
        chunks.append(chunk)
        if chunk.startswith("a.fa\t") and "a_emitted" not in stamps:
            stamps["a_emitted"] = time.monotonic()
            seen_first.set()

    def feed() -> None:
        try:
            writer.write(HEADER + "\n" + data_row("a.fa", "marker_a") + "\n" + STREAM_BOUNDARY_LINE)
            writer.flush()
            while not seen_first.is_set() and not stop.is_set():
                seen_first.wait(0.05)
            if not seen_first.is_set():
                return
            stamps["b_written"] = time.monotonic()
            writer.write(data_row("b.fa", "marker_b") + "\n")
            writer.flush()
        finally:
            writer.close()

    feeder = threading.Thread(target=feed, daemon=True)
    feeder.start()
    try:
        output = run_typing(
            [],
            typed_db,
            OutputFormat.tsv,
            True,
            emit=emit,
            stdin_stream=reader,
        )
    finally:
        stop.set()
        feeder.join(timeout=5)
        reader.close()
    assert "a_emitted" in stamps and "b_written" in stamps
    assert stamps["a_emitted"] < stamps["b_written"]
    assert "a.fa\t" in output and "b.fa\t" in output
    assert any(chunk.startswith("a.fa\t") for chunk in chunks)
    full_text = (
        HEADER
        + "\n"
        + data_row("a.fa", "marker_a")
        + "\n"
        + STREAM_BOUNDARY_LINE
        + data_row("b.fa", "marker_b")
        + "\n"
    )
    buffered = run_typing([], typed_db, OutputFormat.tsv, True, stdin_text=full_text)
    assert output == buffered


def test_piped_csv_output_uses_comma_streaming_rows(typed_db: Path) -> None:
    """Given a piped TSV table with --format csv, When typed, Then the
    streamed output is the comma spelling of the nine-column report."""
    text = (
        HEADER
        + "\n"
        + data_row("a.fa", "marker_a")
        + "\n"
        + STREAM_BOUNDARY_LINE
        + data_row("b.fa", "marker_b")
        + "\n"
    )
    result = runner.invoke(
        app,
        ["typing", "--datadir", str(typed_db), "--format", "csv", "--quiet"],
        input=text,
    )
    assert result.exit_code == 0, result.stderr
    assert result.stdout.startswith(
        "FILE,SCHEME,PHENOTYPE,FORMULA,GENES,CONFIDENCE,SCORE,RUNNER_UP,NOTES\n"
    )
    assert "a.fa," in result.stdout and "b.fa," in result.stdout
    assert "\t" not in result.stdout


def test_piped_invalid_utf8_is_typed_stdin_error(typed_db: Path) -> None:
    """Given stdin bytes that are not UTF-8, When typed incrementally, Then
    the SCREEN_TABLE_MALFORMED envelope names `-` like the buffered reader."""
    stream = io.TextIOWrapper(io.BytesIO(b"\xff\n"), encoding="utf-8")
    with pytest.raises(InputError) as excinfo:
        run_typing([], typed_db, OutputFormat.tsv, True, stdin_stream=stream)
    assert excinfo.value.code == "SCREEN_TABLE_MALFORMED"
    assert excinfo.value.context["file"] == "-"
    assert "not valid UTF-8" in str(excinfo.value)


def test_piped_cluster_tsv_keeps_the_targeted_pointer_error() -> None:
    """Given a cluster/2 TSV on stdin, When typed, Then the targeted
    TYPING_CLUSTER_TABLE error still fires (not a generic header error)."""
    result = runner.invoke(
        app,
        ["typing", "-q"],
        input="FILE\tSEROTYPE\tO_GROUP\tK_GROUP\n",
    )
    assert result.exit_code == 5
    assert STREAM_BOUNDARY not in result.stdout
    assert '"code":"TYPING_CLUSTER_TABLE"' in result.stderr


def test_piped_json_with_leading_blank_lines_is_accepted(typed_db: Path) -> None:
    """Given a screen JSON document preceded by blank lines on stdin, When
    typed, Then it parses as JSON and names stdin as the source."""
    screened = runner.invoke(
        app,
        [
            "screen",
            str(DATA / "exact.fa"),
            "--db",
            DB,
            "--datadir",
            str(typed_db),
            "--format",
            "json",
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    result = runner.invoke(
        app,
        ["typing", "-", "--datadir", str(typed_db), "--format", "tsv", "--quiet"],
        input="\n\n" + screened.stdout,
    )
    assert result.exit_code == 0, result.stderr
    assert result.stdout.startswith("FILE\tSCHEME\t")
    assert "exact.fa" in result.stdout


def test_colliding_nopath_labels_stream_identically_to_buffered(
    typed_db: Path, tmp_path: Path
) -> None:
    """Given two inputs sharing a basename under --nopath, When their table
    is piped to typing, Then no boundary splits them (they fold into one
    FILE result, byte-identical to typing the saved table)."""
    left = tmp_path / "left" / "same.fa"
    right = tmp_path / "right" / "same.fa"
    left.parent.mkdir()
    right.parent.mkdir()
    content = (DATA / "exact.fa").read_text(encoding="utf-8")
    left.write_text(content, encoding="utf-8")
    right.write_text(content, encoding="utf-8")
    screened = runner.invoke(
        app,
        [
            "screen",
            str(left),
            str(right),
            "--db",
            DB,
            "--datadir",
            str(typed_db),
            "--nopath",
            "--format",
            "tsv",
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    assert STREAM_BOUNDARY not in screened.stdout
    piped = runner.invoke(
        app,
        ["typing", "--datadir", str(typed_db), "--quiet"],
        input=screened.stdout,
    )
    assert piped.exit_code == 0, piped.stderr
    table = tmp_path / "table.tsv"
    table.write_text(screened.stdout, encoding="utf-8")
    by_path = runner.invoke(app, ["typing", str(table), "--datadir", str(typed_db), "--quiet"])
    assert by_path.exit_code == 0, by_path.stderr
    assert piped.stdout == by_path.stdout
    assert piped.stdout.count("same.fa\t") == len(piped.stdout.splitlines()) - 1


def test_piped_database_mismatch_across_boundaries(typed_db: Path) -> None:
    """Given two streamed files naming different databases, When the second
    boundary chunk arrives, Then DATABASE_MISMATCH lists both values (after
    the first file's already-streamed TSV result)."""
    text = (
        HEADER
        + "\n"
        + data_row("a.fa", "marker_a")
        + "\n"
        + STREAM_BOUNDARY_LINE
        + data_row("b.fa", "marker_b", database="other")
        + "\n"
    )
    result = runner.invoke(
        app,
        ["typing", "--datadir", str(typed_db), "--quiet"],
        input=text,
    )
    assert result.exit_code == 5
    assert "a.fa\t" in result.stdout
    assert result.stderr.count('"code":"DATABASE_MISMATCH"') == 1
    assert result.stderr.count('"databases":"markers, other"') == 1
