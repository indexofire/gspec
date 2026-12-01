"""The MCP `screen` tool's prescreen controls: `mash_library`, `no_mash`,
`mash_neighbours` (the screen's `-L`/`-N`/`-K`).

The bundled `sen_sero` ships a sketch library, so an agent screening it gets the
mash prescreen whether it asked for it or not; these arguments let it turn the
prescreen off, point at a library of its own, or cap the labels. A fake `mash`
on PATH answers for any query and logs its argv, as in tests/test_mash_screen.py.
"""

from __future__ import annotations

import json
import os
import stat
from collections.abc import Callable
from io import StringIO
from pathlib import Path
from typing import Any

import pytest

from gspec.db.bundled import find_bundled, materialize_bundled
from gspec.dbcodec import decode_seqid
from gspec.fasta import iter_fasta
from gspec.mcp.schemas import TOOLS
from gspec.mcp.server import serve

#: sketch -> (label, mash distance, matching hashes of 1000)
NEIGHBOURS = {
    "ref1": ("Typhimurium", "0.001", "990"),
    "ref2": ("Typhimurium", "0.004", "960"),
    "ref3": ("Enteritidis", "0.031", "700"),
}


def exchange(*lines_or_messages: object) -> list[dict[str, Any]]:
    """Feed the loop one line per item (str = raw line, dict = JSON-RPC
    message); return the parsed response objects."""
    raw = "".join(
        (item if isinstance(item, str) else json.dumps(item)) + "\n" for item in lines_or_messages
    )
    out = StringIO()
    serve(StringIO(raw), out)
    return [json.loads(line) for line in out.getvalue().splitlines()]


def tool_call(name: str, arguments: dict[str, object], *, id_value: int = 1) -> dict[str, object]:
    return {
        "jsonrpc": "2.0",
        "id": id_value,
        "method": "tools/call",
        "params": {"name": name, "arguments": arguments},
    }


def call_tool(name: str, arguments: dict[str, object]) -> tuple[bool, str]:
    """One tools/call round trip -> (isError, text)."""
    (response,) = exchange(tool_call(name, arguments))
    result = response["result"]
    return result["isError"], result["content"][0]["text"]


@pytest.fixture(scope="module")
def datadir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A fresh install of the bundled sen_sero — shipped sketch library and all,
    so the prescreen is on by itself."""
    target = tmp_path_factory.mktemp("dd")
    materialize_bundled("sen_sero", target, quiet=True)
    return target


@pytest.fixture()
def mash_argv(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Callable[[], list[list[str]]]:
    """Puts a fake `mash` on PATH; returns a reader of the argv of every call."""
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
        return [line.rstrip("\t").split("\t") for line in log.read_text().splitlines()]

    return calls


@pytest.fixture()
def library(tmp_path: Path) -> Path:
    """A sketch library of the test's own, whose labels the fake `mash` names."""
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
def genome(tmp_path: Path) -> Path:
    """Three antigen genes of the panel (as tests/test_mash_screen.py builds it)."""
    bundled = find_bundled("sen_sero")
    assert bundled is not None
    genes = {
        decode_seqid(record.id, "sen_sero").gene: record.sequence
        for record in iter_fasta(bundled.sequences_path)
    }
    path = tmp_path / "g.fna"
    path.write_text(
        ">ctg1\n" + "".join(genes[gene] for gene in ("o_B__3", "h1_i", "h2_1_2")) + "\n",
        encoding="utf-8",
    )
    return path


def _tsv(datadir: Path, genome: Path, **extra: object) -> list[str]:
    """The GENE column of a TSV screen through the MCP tool."""
    arguments: dict[str, object] = {
        "files": [str(genome)],
        "db": "sen_sero",
        "datadir": str(datadir),
        "format": "tsv",
        **extra,
    }
    is_error, text = call_tool("screen", arguments)
    assert not is_error, text
    return [line.split("\t")[5] for line in text.splitlines()[1:]]


def test_the_tool_declares_the_controls() -> None:
    # as a client sees it on the wire
    (screen,) = [json.loads(json.dumps(tool)) for tool in TOOLS if tool["name"] == "screen"]
    schema = screen["inputSchema"]
    properties = schema["properties"]
    assert properties["mash_library"] == {"type": "string"}
    assert properties["no_mash"] == {"type": "boolean", "default": False}
    assert properties["mash_neighbours"] == {"type": "integer", "minimum": 1}
    assert schema["required"] == ["files", "db"]  # all three optional
    assert "prescreens every genome with mash" in str(screen["description"])


def test_a_shipped_library_prescreens_by_itself_and_no_mash_turns_it_off(
    datadir: Path, genome: Path, mash_argv: Callable[[], list[list[str]]]
) -> None:
    """The bundled sen_sero ships a library, so a plain call runs `mash dist`
    once per genome; `no_mash` skips it without touching the gene rows."""
    plain = _tsv(datadir, genome)
    # the fake logs `$@`, which starts after the binary's own name
    assert len(mash_argv()) == 1 and mash_argv()[0][:2] == ["dist", "-p"]
    (genome.parent / "argv.txt").unlink()
    skipped = _tsv(datadir, genome, no_mash=True)
    assert mash_argv() == []
    assert skipped == plain  # the gene rows are the same either way


def test_mash_library_replaces_the_shipped_one_and_mash_neighbours_caps_the_labels(
    datadir: Path, genome: Path, mash_argv: Callable[[], list[list[str]]], library: Path
) -> None:
    """The fake `mash` names ref1/ref2/ref3, which only the test's own library
    labels, so a screen with it gains the two labels; `mash_neighbours: 1`
    keeps the nearest alone."""
    genes = _tsv(datadir, genome, mash_library=str(library))
    assert [g for g in genes if g.startswith("mash__")] == [
        "mash__Typhimurium",
        "mash__Enteritidis",
    ]
    # the sketch the library names is the one mash was pointed at
    assert mash_argv()[0][-2] == str(library / "refs.msh")

    (genome.parent / "argv.txt").unlink()
    capped = _tsv(datadir, genome, mash_library=str(library), mash_neighbours=1)
    assert [g for g in capped if g.startswith("mash__")] == ["mash__Typhimurium"]
    assert capped.count("mash__Typhimurium") == 1


@pytest.mark.parametrize(
    ("arguments", "message"),
    [
        ({"no_mash": True, "mash_library": "/nowhere/lib"}, "no_mash and mash_library contradict"),
        ({"mash_neighbours": 0}, "mash_neighbours must be an integer >= 1"),
        ({"mash_neighbours": True}, "mash_neighbours must be an integer >= 1"),
        ({"no_mash": True, "aligner": "minimap2"}, "require aligner blastn"),
        ({"mash_library": "/nowhere/lib", "aligner": "minimap2"}, "require aligner blastn"),
    ],
)
def test_contradicting_controls_are_usage_errors(
    datadir: Path,
    genome: Path,
    mash_argv: Callable[[], list[list[str]]],
    arguments: dict[str, object],
    message: str,
) -> None:
    """The same refusals the CLI makes, in the MCP error envelope (exit code 2
    is the CLI's; the envelope carries USAGE_ERROR)."""
    is_error, text = call_tool(
        "screen",
        {"files": [str(genome)], "db": "sen_sero", "datadir": str(datadir), **arguments},
    )
    assert is_error
    envelope = json.loads(text)
    assert envelope["schema"] == "gspec.error/1"
    assert envelope["code"] == "USAGE_ERROR"
    assert message in envelope["message"]
    assert mash_argv() == []  # refused before anything ran
