"""Composite databases: ``gspec db build NAME --composite FILE``.

A composite is a database directory whose ``composite.json`` plans several
panels and methods instead of describing one panel. It is discovered like any
database (``db list`` shows ``KIND=composite``), addressed like any database
(``screen -d NAME``) and can carry its panels so it runs on a machine that has
none of them installed.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from gspec.composite.build import (
    BUNDLE_DIRNAME,
    build_composite,
    composite_document_path,
    composite_names,
    composite_summary,
)
from gspec.composite.models import DOCUMENT_FILENAME, read_composite
from gspec.db.core import discover_databases
from gspec.db.query_ops import perform_search
from gspec.db.rename_ops import perform_rename
from gspec.errors import DatabaseError, InputError
from gspec.records import read_manifest


def _database(datadir: Path, name: str = "panel_a") -> None:
    directory = datadir / name
    directory.mkdir(parents=True)
    (directory / "sequences").write_text(
        f">gspec|db={name}|gene=g|acc=a|func= x\nACGT\n", encoding="utf-8"
    )
    (directory / "gspec-manifest.json").write_text(
        json.dumps(
            {
                "schema": "gspec.manifest/1",
                "name": name,
                "source_urls": ["local"],
                "fetched_at": "2026-01-01T00:00:00Z",
                "sha256": "0" * 64,
                "n_records": 1,
                "dbtype": "nucl",
                "kind": "gene",
            }
        ),
        encoding="utf-8",
    )


def _document(tmp_path: Path, *, panel: str = "panel_a", primers: bool = False) -> Path:
    stages: list[dict[str, object]] = [{"name": "s1", "db": panel, "tier": "A"}]
    if primers:
        (tmp_path / "primers.tsv").write_text(
            "name\tforward\treverse\np\tACGT\tACGT\n", encoding="utf-8"
        )
        stages.append(
            {
                "name": "pcr",
                "kind": "pcr",
                "db": "primers",  # a label: PCR stages screen no database
                "primers": "primers.tsv",
                "rules": [{"products": [{"name": "p"}], "set": "X"}],
            }
        )
    payload = {
        "schema": "gspec.composite/1",
        "name": "demo",
        "fallback": "untypeable",
        "stages": stages,
    }
    path = tmp_path / "demo.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


@pytest.fixture()
def datadir(tmp_path: Path) -> Path:
    root = tmp_path / "datadir"
    _database(root)
    return root


def test_build_creates_a_database_directory(tmp_path: Path, datadir: Path) -> None:
    installed = build_composite(_document(tmp_path), datadir)
    assert installed == composite_document_path("demo", datadir)
    assert installed.is_file()
    assert (installed.parent / "gspec-manifest.json").is_file()
    assert composite_names(datadir) == ("demo",)


def test_a_composite_is_discovered_as_a_database(tmp_path: Path, datadir: Path) -> None:
    build_composite(_document(tmp_path), datadir)
    kinds = {database.name: database.kind for database in discover_databases(datadir)}
    assert kinds == {"demo": "composite", "panel_a": "gene"}
    composite = next(d for d in discover_databases(datadir) if d.name == "demo")
    assert composite.document_path == datadir / "demo" / "composite.json"


def test_composite_names_ignores_txn_and_manifestless_dirs(tmp_path: Path, datadir: Path) -> None:
    """Transaction leftovers and manifest-less composites are not discovered."""
    build_composite(_document(tmp_path), datadir)
    hidden = datadir / ".gspec-txn.build.demo.dead"
    hidden.mkdir()
    shutil.copy2(datadir / "demo" / "composite.json", hidden / "composite.json")
    stray = datadir / "stray"
    stray.mkdir()
    shutil.copy2(datadir / "demo" / "composite.json", stray / "composite.json")

    assert composite_names(datadir) == ("demo",)


def test_build_rejects_a_missing_panel(tmp_path: Path, datadir: Path) -> None:
    with pytest.raises(DatabaseError) as exc_info:
        build_composite(_document(tmp_path, panel="not_installed"), datadir)
    assert exc_info.value.code == "DATABASE_NOT_FOUND"
    assert "not_installed" in str(exc_info.value)


def test_build_copies_relative_primer_sidecars(tmp_path: Path, datadir: Path) -> None:
    installed = build_composite(_document(tmp_path, primers=True), datadir)
    assert (installed.parent / "primers.tsv").is_file()


def test_rebuild_needs_force(tmp_path: Path, datadir: Path) -> None:
    build_composite(_document(tmp_path), datadir)
    with pytest.raises(DatabaseError) as exc_info:
        build_composite(_document(tmp_path), datadir)
    assert exc_info.value.code == "DB_ALREADY_EXISTS"
    build_composite(_document(tmp_path), datadir, force=True)


def test_rename_composite_updates_document_manifest_and_sidecars(
    tmp_path: Path, datadir: Path
) -> None:
    """A composite is a database: rename must move its document, manifest,
    primer sidecar and bundled panels, and update the pipeline name."""
    build_composite(_document(tmp_path, primers=True), datadir, bundle=True)
    receipt = perform_rename("demo", "renamed", datadir, quiet=True)

    assert receipt.kind == "composite"
    assert receipt.records == 2
    assert not (datadir / "demo").exists()
    installed = datadir / "renamed"
    document = read_composite(installed / DOCUMENT_FILENAME)
    assert document.name == "renamed"
    manifest = read_manifest(installed / "gspec-manifest.json")
    assert manifest.name == "renamed"
    assert manifest.kind == "composite"
    assert (installed / "primers.tsv").is_file()
    assert (installed / BUNDLE_DIRNAME / "panel_a" / "sequences").is_file()


def test_bundle_copies_panels_and_pins_db_root(tmp_path: Path, datadir: Path) -> None:
    installed = build_composite(_document(tmp_path, primers=True), datadir, bundle=True)
    document = json.loads(installed.read_text(encoding="utf-8"))
    assert document["db_root"] == BUNDLE_DIRNAME
    assert (installed.parent / BUNDLE_DIRNAME / "panel_a" / "sequences").is_file()
    assert (installed.parent / "primers.tsv").is_file()

    moved = tmp_path / "elsewhere"
    moved.mkdir()
    import shutil

    shutil.copytree(installed.parent, moved / "demo")
    copied = read_composite(moved / "demo" / DOCUMENT_FILENAME)
    root = moved / "demo" / (copied.db_root or "")
    assert [database.name for database in discover_databases(root)] == ["panel_a"]


def test_bundle_rejects_a_missing_panel(tmp_path: Path, datadir: Path) -> None:
    with pytest.raises(DatabaseError) as exc_info:
        build_composite(_document(tmp_path, panel="absent"), datadir, bundle=True)
    assert exc_info.value.code == "DATABASE_NOT_FOUND"


def test_missing_primer_sidecar_is_a_typed_error(tmp_path: Path, datadir: Path) -> None:
    source = _document(tmp_path, primers=True)
    (tmp_path / "primers.tsv").unlink()
    with pytest.raises(InputError) as exc_info:
        build_composite(source, datadir)
    assert exc_info.value.code == "INPUT_NOT_FOUND"


def test_failed_forced_rebuild_leaves_the_existing_database_intact(
    tmp_path: Path, datadir: Path
) -> None:
    """Given an installed composite, When a forced rebuild fails sidecar
    validation, Then the old document/manifest survive and no staging dir is
    left behind."""
    source = _document(tmp_path, primers=True)
    installed = build_composite(source, datadir)
    original = installed.read_text(encoding="utf-8")
    (tmp_path / "primers.tsv").unlink()

    with pytest.raises(InputError) as exc_info:
        build_composite(source, datadir, force=True)
    assert exc_info.value.code == "INPUT_NOT_FOUND"
    assert installed.is_file() and installed.read_text(encoding="utf-8") == original
    assert (datadir / "demo" / "gspec-manifest.json").is_file()
    assert not [p for p in datadir.iterdir() if p.name.startswith(".gspec-txn.build")]


def test_summary_lists_stages_and_panels(tmp_path: Path, datadir: Path) -> None:
    installed = build_composite(_document(tmp_path, primers=True), datadir)
    summary = composite_summary(read_composite(installed))
    assert summary["kind"] == "composite"
    assert summary["databases"] == ["panel_a"]
    assert [stage["kind"] for stage in summary["stages"]] == ["db", "pcr"]


def test_search_skips_composite_without_incomplete_warning(
    tmp_path: Path, datadir: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """A composite has no records.jsonl by design; `db search` must skip it
    quietly instead of calling a complete database incomplete."""
    build_composite(_document(tmp_path), datadir)
    hits, total = perform_search("anything", datadir, quiet=False)
    assert (hits, total) == ([], 0)
    assert "skipping demo:" not in capsys.readouterr().err


def test_build_preserves_nested_library_asset_paths(tmp_path: Path, datadir: Path) -> None:
    source = tmp_path / "lib"
    (source / "sketches").mkdir(parents=True)
    (source / "meta").mkdir()
    (source / "sketches" / "refs.msh").write_bytes(b"sketch")
    (source / "meta" / "labels.tsv").write_text(
        "sketch\tlabel\nr1\tTyphimurium\n", encoding="utf-8"
    )
    (source / "mash.json").write_text(
        json.dumps(
            {
                "schema": "gspec.sketchdb/1",
                "name": "nested",
                "sketches": "sketches/refs.msh",
                "labels": "meta/labels.tsv",
                "k": 21,
                "hashes": 1000,
            }
        ),
        encoding="utf-8",
    )
    pipeline = tmp_path / "pipeline.json"
    pipeline.write_text(
        json.dumps(
            {
                "schema": "gspec.composite/1",
                "name": "nested_lib",
                "stages": [
                    {
                        "name": "near",
                        "kind": "mash",
                        "db": "refs",
                        "library": "lib",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    installed = build_composite(pipeline, datadir)
    target = installed.parent / "lib"
    assert (target / "mash.json").is_file()
    assert (target / "sketches" / "refs.msh").read_bytes() == b"sketch"
    assert (target / "meta" / "labels.tsv").is_file()
