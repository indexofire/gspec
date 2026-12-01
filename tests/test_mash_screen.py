"""The mash prescreen in `gspec screen`: neighbour rows from a sketch library.

A fake `mash` on PATH answers `mash dist` with canned lines, so these tests
pin the plumbing without the binary: how a library is found, what the screen
writes, and that the rows reach the designation step.
"""

from __future__ import annotations

import json
import os
import shutil
import stat
from collections.abc import Callable
from pathlib import Path

import pytest
from click.testing import CliRunner

from gspec.cli import app
from gspec.db.bundled import find_bundled, materialize_bundled
from gspec.dbcodec import decode_seqid
from gspec.fasta import iter_fasta

runner = CliRunner()
#: sketch -> (label, mash distance, matching hashes of 1000)
NEIGHBOURS = {
    "ref1": ("Typhimurium", "0.001", "990"),
    "ref2": ("Typhimurium", "0.004", "960"),
    "ref3": ("Enteritidis", "0.031", "700"),
}


@pytest.fixture(scope="module")
def datadir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A plain installed ``sen_sero``: the bundle ships a sketch library, and
    these tests build their own (the fake `mash` never reads a sketch), so the
    shipped one is taken out — the shipped library itself is covered with the
    real binary in tests/test_bundled_sketch.py."""
    target = tmp_path_factory.mktemp("dd")
    materialize_bundled("sen_sero", target, quiet=True)
    (target / "sen_sero" / "mash.json").unlink()
    shutil.rmtree(target / "sen_sero" / "mash")
    return target


@pytest.fixture()
def library(tmp_path: Path) -> Path:
    """A sketch-library directory; the sketch file is a placeholder (the fake
    `mash` never reads it)."""
    directory = tmp_path / "lib"
    directory.mkdir()
    (directory / "refs.msh").write_bytes(b"placeholder")
    (directory / "labels.tsv").write_text(
        "sketch\tlabel\n"
        + "".join(f"{sketch}\t{label}\n" for sketch, (label, _, _) in NEIGHBOURS.items()),
        encoding="utf-8",
    )
    (directory / "mash.json").write_text(
        json.dumps(
            {
                "schema": "gspec.sketchdb/1",
                "name": "tiny",
                "sketches": "refs.msh",
                "labels": "labels.tsv",
                "k": 21,
                "hashes": 1000,
            }
        ),
        encoding="utf-8",
    )
    return directory


@pytest.fixture()
def mash_argv(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Callable[[], list[list[str]]]:
    """Puts a fake `mash` on PATH; returns a reader of the argv of every call.

    Each call appends one tab-separated line to a log, then prints the
    `mash dist` lines of NEIGHBOURS for whatever query it was given.
    """
    binary = tmp_path / "bin" / "mash"
    binary.parent.mkdir(exist_ok=True)
    log = tmp_path / "argv.txt"
    lines = "".join(
        f'printf "{sketch}\\t%s\\t{distance}\\t0\\t{matching}/1000\\n" "$6"\n'
        for sketch, (_, distance, matching) in NEIGHBOURS.items()
    )
    binary.write_text(
        f'#!/bin/sh\nprintf "%s\\t" "$@" >> "{log}"\nprintf "\\n" >> "{log}"\n{lines}',
        encoding="utf-8",
    )
    binary.chmod(binary.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{binary.parent}{os.pathsep}{os.environ.get('PATH', '')}")

    def calls() -> list[list[str]]:
        if not log.exists():
            return []
        return [
            line.rstrip("\t").split("\t") for line in log.read_text(encoding="utf-8").splitlines()
        ]

    return calls


def _genome(tmp_path: Path, *, with_o: bool = True) -> Path:
    """A genome built from the panel's own references: group B, H1 `i`, H2 `1,2`
    (Typhimurium); without the O genes the O group cannot be read."""
    bundled = find_bundled("sen_sero")
    assert bundled is not None
    genes = {
        decode_seqid(record.id, "sen_sero").gene: record.sequence
        for record in iter_fasta(bundled.sequences_path)
    }
    wanted = ["o_B__3", "h1_i", "h2_1_2"] if with_o else ["h1_i", "h2_1_2"]
    genome = tmp_path / "g.fna"
    genome.write_text(">ctg1\n" + "".join(genes[gene] for gene in wanted) + "\n", encoding="utf-8")
    return genome


def _screen(genome: Path, datadir: Path, *extra: str) -> str:
    """The screen table's text."""
    result = runner.invoke(
        app,
        ["screen", str(genome), "-d", "sen_sero", "--datadir", str(datadir), "--quiet", *extra],
    )
    assert result.exit_code == 0, result.stderr
    return result.stdout


def _neighbour_rows(table: str) -> list[dict[str, str]]:
    lines = table.splitlines()
    return [
        dict(zip(lines[0].lstrip("#").split("\t"), line.split("\t"), strict=True))
        for line in lines[1:]
        if "\tmash__" in line
    ]


def test_screen_appends_one_row_per_neighbour_label(
    datadir: Path, library: Path, tmp_path: Path, mash_argv: Callable[[], list[list[str]]]
) -> None:
    table = _screen(_genome(tmp_path), datadir, "--mash-library", str(library))

    rows = _neighbour_rows(table)
    assert [(row["GENE"], row["%IDENTITY"], row["COVERAGE"], row["%COVERAGE"]) for row in rows] == [
        ("mash__Typhimurium", "99.90", "1-990/1000", "99.00"),
        ("mash__Enteritidis", "96.90", "1-700/1000", "70.00"),
    ]
    assert {row["ACCESSION"] for row in rows} == {"ref1", "ref3"}
    assert all(row["RESISTANCE"] == "mash" and row["DATABASE"] == "sen_sero" for row in rows)
    # one representative per label (ref2 is Typhimurium too, and farther)
    assert "ref2" not in table
    (argv,) = mash_argv()
    assert argv[:2] == ["dist", "-p"] and argv[argv.index("-s") + 1] == "1000"
    assert "-k" not in argv  # inherited from the sketch


def test_without_a_library_the_table_has_no_neighbour_rows(
    datadir: Path, tmp_path: Path, mash_argv: Callable[[], list[list[str]]]
) -> None:
    assert "mash__" not in _screen(_genome(tmp_path), datadir)
    assert mash_argv() == []  # the binary is not even called


def test_a_database_directory_may_declare_its_own_library(
    datadir: Path, library: Path, tmp_path: Path, mash_argv: Callable[[], list[list[str]]]
) -> None:
    """`mash.json` beside the installed database turns the prescreen on;
    `--no-mash` turns it off; `--mash-neighbours` caps the labels."""
    document = json.loads((library / "mash.json").read_text(encoding="utf-8"))
    document.update(sketches=str(library / "refs.msh"), labels=str(library / "labels.tsv"))
    declared = datadir / "sen_sero" / "mash.json"
    declared.write_text(json.dumps(document), encoding="utf-8")
    try:
        genome = _genome(tmp_path)
        assert [row["GENE"] for row in _neighbour_rows(_screen(genome, datadir))] == [
            "mash__Typhimurium",
            "mash__Enteritidis",
        ]
        assert _neighbour_rows(_screen(genome, datadir, "--no-mash")) == []
        assert [
            row["GENE"]
            for row in _neighbour_rows(_screen(genome, datadir, "--mash-neighbours", "1"))
        ] == ["mash__Typhimurium"]
    finally:
        declared.unlink()


def test_contradicting_flags_and_a_missing_library_are_usage_errors(
    datadir: Path, library: Path, tmp_path: Path, mash_argv: Callable[[], list[list[str]]]
) -> None:
    genome = _genome(tmp_path)
    base = ["screen", str(genome), "-d", "sen_sero", "--datadir", str(datadir), "--quiet"]
    both = runner.invoke(app, [*base, "--mash-library", str(library), "--no-mash"])
    assert both.exit_code == 2
    assert json.loads(both.stderr.splitlines()[-1])["code"] == "USAGE_ERROR"
    assert runner.invoke(app, [*base, "--mash-library", str(tmp_path / "nope")]).exit_code == 2
    zero = runner.invoke(app, [*base, "--mash-neighbours", "0", "--mash-library", str(library)])
    assert zero.exit_code == 2
    assert mash_argv() == []


def test_neighbour_hits_ride_the_json_report(
    datadir: Path, library: Path, tmp_path: Path, mash_argv: Callable[[], list[list[str]]]
) -> None:
    report = json.loads(
        _screen(_genome(tmp_path), datadir, "--mash-library", str(library), "--format", "json")
    )
    hits = [
        hit
        for entry in report["files"]
        for hit in entry["hits"]
        if hit["gene"].startswith("mash__")
    ]
    assert [(hit["gene"], hit["identity_pct"], hit["coverage_pct"]) for hit in hits] == [
        ("mash__Typhimurium", 99.9, 99.0),
        ("mash__Enteritidis", 96.9, 70.0),
    ]


def test_a_genome_that_lost_its_o_genes_is_named_through_the_prescreen(
    datadir: Path, library: Path, tmp_path: Path, mash_argv: Callable[[], list[list[str]]]
) -> None:
    """H1 `i` and H2 `1,2` read, no O gene: `-:i:1,2`, an ambiguous call. The
    nearest neighbour is Typhimurium at distance 0.001: the typing step supplies
    group B from it, names Typhimurium, and says so."""
    genome = _genome(tmp_path, with_o=False)
    table = _screen(genome, datadir, "--mash-library", str(library))
    typed = runner.invoke(
        app, ["typing", "-", "--datadir", str(datadir), "--format", "json", "--quiet"], input=table
    )
    assert typed.exit_code == 0, typed.stderr
    call = json.loads(typed.stdout)["files"][0]["phenotypes"]["serotype"]
    assert call["phenotype"] == "Typhimurium"
    assert call["antigenic_formula"] == "_1_,4,[5],12:i:1,2"
    assert call["confidence"] == "medium"  # never high on a supplied antigen
    assert call["neighbours"] == ["Typhimurium 99.90", "Enteritidis 96.90"]
    assert any(
        note.startswith("O: B inferred from the nearest reference genomes (Typhimurium 99.90%);")
        for note in call["notes"]
    )
    assert all(component["name"] != "antigen:o_B__3" for component in call["components"])

    plain = runner.invoke(
        app,
        ["typing", "-", "--datadir", str(datadir), "--format", "json", "--quiet"],
        input=_screen(genome, datadir),
    )
    assert json.loads(plain.stdout)["files"][0]["phenotypes"]["serotype"]["phenotype"] is None
