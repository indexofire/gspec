"""Phase 0 smoke tests: package version and CLI entrypoint."""

import json
import tomllib
from pathlib import Path

from click.testing import CliRunner

from gspec import __version__
from gspec.cli import app

runner = CliRunner()


def test_version_is_semver() -> None:
    major, minor, patch = __version__.split(".")
    assert major.isdigit() and minor.isdigit() and patch.isdigit()


def test_version_matches_pyproject() -> None:
    """Given the source tree, When read, Then __version__ matches the
    version pyproject.toml ships — release bumps cannot silently drift."""
    pyproject = Path(__file__).resolve().parents[1] / "pyproject.toml"
    document = tomllib.loads(pyproject.read_text(encoding="utf-8"))
    assert document["project"]["version"] == __version__


def test_cli_version_flag() -> None:
    result = runner.invoke(app, ["--version"])
    assert result.exit_code == 0
    assert result.stdout == f"gspec {__version__}\n"


def test_cli_version_json() -> None:
    """Given --version --json, When run, Then one compact line with the
    gspec.version/1 contract."""
    result = runner.invoke(app, ["--version", "--json"])
    assert result.exit_code == 0
    assert "\n" not in result.stdout.rstrip("\n")
    payload = json.loads(result.stdout)
    assert payload == {
        "schema": "gspec.version/1",
        "name": "gspec",
        "version": __version__,
    }


def test_release_metadata_tracks_pyproject_version() -> None:
    """Given the project version, When metadata files are read, Then pixi,
    recipe, CITATION and environment floors stay in sync with it."""
    import re

    root = Path(__file__).resolve().parents[1]
    pixi = tomllib.loads((root / "pixi.toml").read_text(encoding="utf-8"))
    assert pixi["workspace"]["version"] == __version__
    recipe = (root / "recipe" / "meta.yaml").read_text(encoding="utf-8")
    assert f'{{% set version = "{__version__}" %}}' in recipe
    citation = (root / "CITATION.cff").read_text(encoding="utf-8")
    assert re.search(rf'^version: "{re.escape(__version__)}"$', citation, re.MULTILINE)
    environment = (root / "environment.yml").read_text(encoding="utf-8")
    assert f"- gspec>={__version__}" in environment


def test_both_command_names_ship() -> None:
    """Given the built metadata, When read, Then the gspec command and the
    MCP entry point are declared — a rename must not break existing pipelines."""
    pyproject = Path(__file__).resolve().parents[1] / "pyproject.toml"
    document = tomllib.loads(pyproject.read_text(encoding="utf-8"))
    scripts = document["project"]["scripts"]
    assert scripts["gspec"] == "gspec.cli:app"
    assert scripts["gspec-mcp"] == "gspec.mcp.server:main"
    assert document["project"]["name"] == "gspec"
