"""The sketch library a bundle ships: declared in ``bundled.json``, gzipped in the
wheel, unpacked beside the installed panel, carried across rebuilds.

``sen_sero`` is the bundle that ships one (AGENTS.md §6): the 3,405-genome mash
library the panel's mash prescreen takes its neighbours from. The wheel cannot
afford the 27 MiB sketch, but min-hash sketches of near-identical genomes share
their smallest hashes, so gzipped it is 2.7 MiB — and the unpacked file is the
byte-identical sketch the panel's ``neighbours`` rules were measured with.
"""

from __future__ import annotations

import gzip
import json
import shutil
import subprocess
from pathlib import Path

import pytest
from click.testing import CliRunner

from gspec.align.mash import SKETCH_FILENAME, load_sketch_library, read_sketch_document
from gspec.cli import app
from gspec.db.bundled import (
    BundledDatabase,
    bundled_databases,
    find_bundled,
    materialize_bundled,
)
from gspec.db.info_ops import collect_db_info, render_db_info
from gspec.db.sketch_library import carry_library, materialize_library
from gspec.dbcodec import decode_seqid
from gspec.errors import DatabaseError
from gspec.fasta import iter_fasta

runner = CliRunner()
REAL_MASH = pytest.mark.skipif(shutil.which("mash") is None, reason="mash is not on PATH")


@pytest.fixture()
def datadir(tmp_path: Path) -> Path:
    """A fresh machine's datadir: nothing materialized yet."""
    return tmp_path / "dd"


def _library_bundle(tmp_path: Path, *, packed: bool = True, column: str = "label") -> Path:
    """A stand-in bundle library directory: ``mash.json`` naming ``lib.msh`` and
    ``labels.tsv``, shipped gzipped (or plain, as a small library might be)."""
    directory = tmp_path / "bundle" / "mash"
    directory.mkdir(parents=True)
    (directory / SKETCH_FILENAME).write_text(
        json.dumps(
            {
                "schema": "gspec.sketchdb/1",
                "name": "tiny",
                "sketches": "lib.msh",
                "labels": "labels.tsv",
                "label_column": column,
                "k": 21,
                "hashes": 1000,
                "note": "a stand-in",
            }
        ),
        encoding="utf-8",
    )
    sketch, labels = b"sketch-bytes", b"sketch\tlabel\nref1\tTyphimurium\n"
    if packed:
        (directory / "lib.msh.gz").write_bytes(gzip.compress(sketch, mtime=0))
        (directory / "labels.tsv.gz").write_bytes(gzip.compress(labels, mtime=0))
    else:
        (directory / "lib.msh").write_bytes(sketch)
        (directory / "labels.tsv").write_bytes(labels)
    return directory


def _shipped_library(bundled: BundledDatabase) -> Path:
    """The directory of the library the bundle ships (it declares one)."""
    document = bundled.sketch_library_path
    assert document is not None
    return document.parent


# --------------------------------------------------------------------------- the bundle


def test_sen_sero_declares_the_library_it_ships() -> None:
    """``bundled.json`` names the library's directory; its document names the
    sketch and the label table unpacked, with the parameters the panel's
    neighbour rules were measured with; the files ride beside it gzipped."""
    bundled = find_bundled("sen_sero")
    assert bundled is not None
    assert bundled.metadata.sketch_library == "mash"
    packed = _shipped_library(bundled)
    document = read_sketch_document(packed / SKETCH_FILENAME)
    assert (document.name, document.k, document.hashes, document.label_column) == (
        "sen_sero_candidates",
        21,
        1000,
        "serovar",
    )
    assert (document.sketches, document.labels) == ("sen_sero_candidates.msh", "labels.tsv")
    assert (packed / "sen_sero_candidates.msh.gz").is_file()
    assert (packed / "labels.tsv.gz").is_file()
    assert not (packed / "sen_sero_candidates.msh").exists()  # the wheel carries it packed
    # the licence is stated (AGENTS.md §6 gate 2), and the selection is recorded
    assert document.license.startswith("Public domain (INSDC assemblies)")
    assert "White-Kauffmann-Le Minor scheme, 9th edition (2007)" in document.note
    assert [
        database.name for database in bundled_databases() if database.metadata.sketch_library
    ] == ["sen_sero"]


def test_materializing_sen_sero_unpacks_the_library_beside_the_panel(
    tmp_path: Path, datadir: Path
) -> None:
    """The installed database declares the library by paths relative to its own
    directory, so the datadir can be copied; the unpacked sketch is the bundle's
    bytes, and every sketch of the label table is a serovar the panel spells."""
    bundled = find_bundled("sen_sero")
    assert bundled is not None
    materialize_bundled("sen_sero", datadir, quiet=True)
    installed = datadir / "sen_sero"
    document = read_sketch_document(installed / SKETCH_FILENAME)
    assert (document.sketches, document.labels) == (
        "mash/sen_sero_candidates.msh",
        "mash/labels.tsv",
    )
    packed = _shipped_library(bundled)
    assert (installed / "mash/sen_sero_candidates.msh").read_bytes() == gzip.decompress(
        (packed / "sen_sero_candidates.msh.gz").read_bytes()
    )
    library = load_sketch_library(installed)
    assert len(library.labels) == 3405
    assert "Typhimurium" in library.labels.values() and "Enteritidis" in library.labels.values()

    moved = tmp_path / "elsewhere"
    shutil.copytree(datadir, moved)
    assert load_sketch_library(moved / "sen_sero").labels == library.labels


@REAL_MASH
def test_the_unpacked_sketch_is_the_one_mash_made(datadir: Path) -> None:
    """``mash info`` reads the installed sketch back: one sketch per label, each
    with the hash count the document states."""
    materialize_bundled("sen_sero", datadir, quiet=True)
    library = load_sketch_library(datadir / "sen_sero")
    info = collect_db_info("sen_sero", datadir)
    assert info.sketch_library is not None
    assert info.sketch_library.startswith(
        "sen_sero_candidates: 3405 labelled sketches (k=21, 1000 hashes)"
    )
    assert "SKETCH_LIBRARY\tsen_sero_candidates: 3405 labelled sketches" in render_db_info(info)
    table = subprocess.run(
        ["mash", "info", "-t", library.sketches], capture_output=True, text=True, check=True
    ).stdout.splitlines()[1:]
    assert len(table) == 3405
    assert {line.split("\t")[0] for line in table} == {str(library.hashes)}
    assert {line.split("\t")[2] for line in table} == set(library.labels)


@REAL_MASH
def test_a_screen_of_the_materialized_database_prescreens_with_the_shipped_library(
    tmp_path: Path, datadir: Path
) -> None:
    """A fresh machine: no datadir, no hand-written mash.json — the first
    `gspec screen -d sen_sero` materializes the bundle and takes the genome's
    nearest labels from the library it shipped; `-N` switches that off."""
    bundled = find_bundled("sen_sero")
    assert bundled is not None
    # Three antigen genes of the panel (as tests/test_mash_screen.py builds it):
    # the whole panel concatenated would make BLAST cross-align every allele.
    genes = {
        decode_seqid(record.id, "sen_sero").gene: record.sequence
        for record in iter_fasta(bundled.sequences_path)
    }
    genome = tmp_path / "g.fna"
    genome.write_text(
        ">ctg1\n" + "".join(genes[gene] for gene in ("o_B__3", "h1_i", "h2_1_2")) + "\n",
        encoding="utf-8",
    )

    def screen(*extra: str) -> list[str]:
        result = runner.invoke(
            app,
            ["screen", str(genome), "-d", "sen_sero", "--datadir", str(datadir), "--quiet", *extra],
        )
        assert result.exit_code == 0, result.stderr
        return [line for line in result.stdout.splitlines() if "\tmash__" in line]

    rows = screen()
    labels = set(load_sketch_library(datadir / "sen_sero").labels.values())
    assert 1 <= len(rows) <= 10
    assert all(row.split("\t")[5][len("mash__") :] in labels for row in rows)
    assert screen("-N") == []


# --------------------------------------------------------------------------- the unpacker


def test_the_unpacker_takes_packed_or_plain_files_and_re_points_the_document(
    tmp_path: Path,
) -> None:
    for packed in (True, False):
        bundle = _library_bundle(tmp_path / f"packed={packed}", packed=packed)
        db_dir = tmp_path / f"packed={packed}" / "dd" / "tiny_db"
        db_dir.mkdir(parents=True)
        library = materialize_library(bundle / SKETCH_FILENAME, db_dir)
        assert library.sketches == str(db_dir / "mash/lib.msh")
        assert library.label_table == str(db_dir / "mash/labels.tsv")
        assert library.labels == {"ref1": "Typhimurium"}
        assert (db_dir / "mash/lib.msh").read_bytes() == b"sketch-bytes"
        document = read_sketch_document(db_dir / SKETCH_FILENAME)
        assert (document.sketches, document.labels) == ("mash/lib.msh", "mash/labels.tsv")
        assert document.note == "a stand-in"


def test_a_declared_file_the_bundle_lacks_is_malformed(tmp_path: Path) -> None:
    bundle = _library_bundle(tmp_path)
    (bundle / "lib.msh.gz").unlink()
    db_dir = tmp_path / "dd"
    db_dir.mkdir()
    with pytest.raises(DatabaseError) as refused:
        materialize_library(bundle / SKETCH_FILENAME, db_dir)
    assert refused.value.code == "BUNDLED_MALFORMED" and "lib.msh" in str(refused.value)
    assert not (db_dir / SKETCH_FILENAME).exists()  # nothing half-installed is declared


def test_a_label_table_without_the_declared_column_fails_at_materialization(
    tmp_path: Path,
) -> None:
    bundle = _library_bundle(tmp_path, column="serovar")
    db_dir = tmp_path / "dd"
    db_dir.mkdir()
    with pytest.raises(DatabaseError) as refused:
        materialize_library(bundle / SKETCH_FILENAME, db_dir)
    assert refused.value.code == "SKETCHLIB_MALFORMED" and "serovar" in str(refused.value)


# --------------------------------------------------------------------------- rebuilds


def _declare_library(database: Path, *, files: bool = True) -> None:
    """A relative library beside an installed database (optionally without its files)."""
    (database / "mash").mkdir(exist_ok=True)
    (database / SKETCH_FILENAME).write_text(
        json.dumps(
            {
                "schema": "gspec.sketchdb/1",
                "name": "tiny",
                "sketches": "mash/lib.msh",
                "labels": "mash/labels.tsv",
                "k": 21,
                "hashes": 1000,
            }
        ),
        encoding="utf-8",
    )
    if files:
        (database / "mash/lib.msh").write_bytes(b"sketch-bytes")
        (database / "mash/labels.tsv").write_text(
            "sketch\tlabel\nref1\tTyphimurium\n", encoding="utf-8"
        )


def _build_lmo(datadir: Path, name: str) -> None:
    bundled = find_bundled("lmo_sero")
    assert bundled is not None
    command = [
        "db",
        "build",
        name,
        str(bundled.sequences_path),
        "--datadir",
        str(datadir),
        "--quiet",
    ]
    if bundled.typing_path is not None:
        command.extend(["--typing", str(bundled.typing_path)])
    built = runner.invoke(app, command)
    assert built.exit_code == 0, built.stderr


def test_a_rebuild_and_a_rename_carry_the_library_with_its_document(tmp_path: Path) -> None:
    """`db build NAME` (re-projection) and `db rename` stage a new directory and
    carry the sidecars over; ``mash.json`` is one, so the files it names inside
    the old directory follow it — otherwise the rebuilt database would declare a
    library that is not there."""
    datadir = tmp_path / "dd"
    _build_lmo(datadir, "old_lm")
    _declare_library(datadir / "old_lm")

    rebuilt = runner.invoke(app, ["db", "build", "old_lm", "--datadir", str(datadir), "--quiet"])
    assert rebuilt.exit_code == 0, rebuilt.stderr
    assert load_sketch_library(datadir / "old_lm").labels == {"ref1": "Typhimurium"}

    renamed = runner.invoke(app, ["db", "rename", "old_lm", "lm_panel", "--datadir", str(datadir)])
    assert renamed.exit_code == 0, renamed.stderr
    assert (datadir / "lm_panel/mash/lib.msh").read_bytes() == b"sketch-bytes"
    assert load_sketch_library(datadir / "lm_panel").labels == {"ref1": "Typhimurium"}
    assert not (datadir / "old_lm").exists()


def test_a_library_kept_elsewhere_is_left_where_it_is(tmp_path: Path) -> None:
    """A ``mash.json`` naming its files by absolute paths (a library outside the
    datadir) travels as written; nothing is copied into the rebuilt database."""
    datadir = tmp_path / "dd"
    _build_lmo(datadir, "old_lm")
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / "lib.msh").write_bytes(b"sketch-bytes")
    (elsewhere / "labels.tsv").write_text("sketch\tlabel\nref1\tTyphimurium\n", encoding="utf-8")
    (datadir / "old_lm" / SKETCH_FILENAME).write_text(
        json.dumps(
            {
                "schema": "gspec.sketchdb/1",
                "name": "tiny",
                "sketches": str(elsewhere / "lib.msh"),
                "labels": str(elsewhere / "labels.tsv"),
                "k": 21,
                "hashes": 1000,
            }
        ),
        encoding="utf-8",
    )
    rebuilt = runner.invoke(app, ["db", "build", "old_lm", "--datadir", str(datadir), "--quiet"])
    assert rebuilt.exit_code == 0, rebuilt.stderr
    assert load_sketch_library(datadir / "old_lm").sketches == str(elsewhere / "lib.msh")
    assert not (datadir / "old_lm/mash").exists()


def test_a_dangling_library_is_a_typed_error_and_leaves_the_database_as_it_was(
    tmp_path: Path,
) -> None:
    _build_lmo(tmp_path / "dd", "old_lm")
    database = tmp_path / "dd" / "old_lm"
    _declare_library(database, files=False)
    before = (database / "records.jsonl").read_bytes()
    with pytest.raises(DatabaseError) as refused:
        carry_library(database, tmp_path / "staging")
    assert refused.value.code == "SKETCHLIB_NOT_FOUND"
    assert (database / "records.jsonl").read_bytes() == before
