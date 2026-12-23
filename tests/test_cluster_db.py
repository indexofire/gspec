"""Cluster-kind surface tests: schema selectors, Database.kind discovery,
and `gspec db list --json` kind exposure (stage 1 of the cluster feature).
"""

import json
from collections.abc import Iterable
from pathlib import Path

import pytest
from click.testing import CliRunner

from gspec.cli import app
from gspec.db.core import discover_databases
from gspec.fasta import iter_fasta
from gspec.providers.common import Provider
from gspec.records import Manifest, Record, read_manifest, write_manifest

DATA = Path(__file__).parent / "data" / "cluster"

runner = CliRunner()


def test_schema_features_selector() -> None:
    """Given the new features document, When `gspec schema features`, Then
    its JSON Schema prints with the locus table property."""
    result = runner.invoke(app, ["schema", "features"])
    assert result.exit_code == 0
    payload = json.loads(result.stdout)
    assert "loci" in payload["properties"]


def test_schema_typing_selector() -> None:
    """Given the typing document, When `gspec schema typing`, Then its JSON
    Schema prints the gspec.typing/2 surface: named schemes (each carrying
    rules/cutoff/margin/fallback inside the TypingScheme definition), no
    flat document-level rule fields."""
    result = runner.invoke(app, ["schema", "typing"])
    assert result.exit_code == 0
    payload = json.loads(result.stdout)
    assert "gspec.typing/2" in payload["properties"]["schema"]["enum"]
    assert "schemes" in payload["properties"]
    assert not {"rules", "cutoff", "ambiguity_margin", "fallback"} & set(payload["properties"])
    scheme = payload["$defs"]["TypingScheme"]["properties"]
    for key in ("name", "rules", "cutoff", "ambiguity_margin", "fallback"):
        assert key in scheme


def _installed_gene_dir(datadir: Path, name: str) -> None:
    """A manifest-backed gene database directory (gspec/v1 header)."""
    db_dir = datadir / name
    db_dir.mkdir(parents=True)
    (db_dir / "sequences").write_text(
        f">gspec|db={name}|gene=gene1|acc=|func= ACGT\nACGTACGTACGTACGTACGT\n",
        encoding="utf-8",
    )
    write_manifest(
        Manifest(
            name=name,
            source_urls=(),
            fetched_at="2026-01-01T00:00:00Z",
            sha256="0" * 64,
            n_records=1,
            dbtype="nucl",
        ),
        db_dir / "gspec-manifest.json",
    )


def test_discover_databases_ignores_manifestless_dirs(tmp_path: Path) -> None:
    """Given a directory with sequences but no manifest, When discovered,
    Then it is ignored (manifest-less legacy directories are not supported)."""
    db_dir = tmp_path / "legacy"
    db_dir.mkdir()
    (db_dir / "sequences").write_text(">s\nACGT\n", encoding="utf-8")

    assert discover_databases(tmp_path) == []


def test_discover_databases_reports_cluster_kind(tmp_path: Path) -> None:
    """Given a datadir with a cluster-built database, When discovered, Then
    the Database model reports kind cluster."""
    datadir = tmp_path / "dd"
    datadir.mkdir()
    result = runner.invoke(
        app, ["db", "build", "cps", str(DATA / "bakta_style.gbk"), "--datadir", str(datadir)]
    )
    assert result.exit_code == 0, result.stderr
    assert read_manifest(datadir / "cps" / "gspec-manifest.json").kind == "cluster"

    (database,) = discover_databases(datadir)

    assert database.kind == "cluster"


def _syn_provider(name: str) -> Provider:
    """A synthetic registry provider whose upstream is never fetched (the
    db-list tests only need REGISTRY shape; `db build` stays local)."""

    def transform(workdir: Path) -> Iterable[Record]:
        return (
            Record(db=name, gene=record.id, sequence=record.sequence)
            for record in iter_fasta(workdir / "upstream.fa")
        )

    return Provider(
        name=name,
        description="synthetic provider for the cluster-kind tests",
        vendor="Synthetica",
        source_urls=("file://unused",),
        dbtype="nucl",
        transform=transform,
    )


def test_db_list_json_exposes_kind(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Given a patched provider registry with one cluster-built provider and
    one manifest-backed gene database, When `db list --json`, Then every entry
    carries kind — cluster or gene from its manifest."""
    syn, other = "synamr", "synavail"
    monkeypatch.setattr(
        "gspec.db.ops.REGISTRY", {syn: _syn_provider(syn), other: _syn_provider(other)}
    )
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    built = runner.invoke(
        app, ["db", "build", syn, str(DATA / "bakta_style.gbk"), "--datadir", str(datadir)]
    )
    assert built.exit_code == 0, built.stderr
    _installed_gene_dir(datadir, other)

    result = runner.invoke(app, ["db", "list", "--datadir", str(datadir), "--json"])

    assert result.exit_code == 0, result.stderr
    document = json.loads(result.stdout)
    by_name = {entry["name"]: entry for entry in document["providers"]}
    assert by_name[syn]["kind"] == "cluster"
    assert by_name[other]["kind"] == "gene"
