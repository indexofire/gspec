"""Parity harness: byte-diff gspec --compat abricate against real abricate.

Run with: pixi run -e parity parity
Requires the parity environment (abricate) and the default environment (gspec);
the harness runs on the default env's python and merges both envs' PATHs so
both tools share the same blast binaries. DB_NAMES covers the two nucl
databases the corpus genes are drawn from (ncbi, card) plus one protein
database (bacmet2) to exercise the blastx leg; the prot db ships inside
abricate's own datadir.

Because gspec no longer reads legacy abricate `~~~` databases, this harness
converts the abricate snapshots into native `gspec/v1` databases under a
temporary datadir and screens those with `gspec screen --compat abricate`.
The conversion is harness-only (the production code has no `~~~` parser).
"""

import difflib
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import NoReturn

from gspec.db.core import make_blast_db
from gspec.dbcodec import encode_seqid
from gspec.records import Manifest, write_manifest

PROJECT = Path(__file__).resolve().parents[2]
CORPUS = Path(__file__).resolve().parent / "corpus"
DEFAULT_BIN = PROJECT / ".pixi" / "envs" / "default" / "bin"
DB_NAMES = ("ncbi", "card", "bacmet2")


def fail(message: str) -> NoReturn:
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(1)


def locate() -> tuple[Path, Path, Path]:
    """(abricate binary, abricate datadir, gspec binary)."""
    abricate = shutil.which("abricate")
    if abricate is None:
        fail("abricate not on PATH (run via: pixi run -e parity parity)")
    abricate_bin = Path(abricate).resolve()
    datadir = abricate_bin.parents[1] / "db"
    if not datadir.is_dir():
        fail(f"abricate datadir not found: {datadir}")
    gspec_bin = DEFAULT_BIN / "gspec"
    if not gspec_bin.is_file():
        fail(f"gspec CLI not found: {gspec_bin} (run: pixi install)")
    return abricate_bin, datadir, gspec_bin


def tool_env(abricate_bin: Path) -> dict[str, str]:
    """PATH with the parity env first (abricate's perl must win over the perl
    that ships with blast in the default env); both tools then share the parity
    env's blastn (and abricate's any2fasta), keeping the comparison same-binary."""
    env = os.environ.copy()
    env["PATH"] = os.pathsep.join([str(abricate_bin.parent), str(DEFAULT_BIN), env.get("PATH", "")])
    return env


def ensure_indices(datadir: Path) -> None:
    for name in DB_NAMES:
        db_dir = datadir / name
        has_index = (db_dir / "sequences.nin").exists() or (db_dir / "sequences.pin").exists()
        if not has_index:
            print(f"building missing BLAST index for {name} ...")
            make_blast_db(db_dir / "sequences", name)


def _converted_sequences(source: Path, name: str) -> tuple[str, str]:
    """Native ``gspec/v1`` projection of an abricate FASTA (harness-only)."""
    lines: list[str] = []
    letters: list[str] = []
    for raw in source.read_text(encoding="utf-8").splitlines():
        if raw.startswith(">"):
            without_marker = raw[1:].strip()
            parts = without_marker.split(maxsplit=1)
            seqid = parts[0] if parts else ""
            description = parts[1] if len(parts) > 1 else ""
            if "~~~" in seqid:
                fields = seqid.split("~~~")
                fields += [""] * (4 - len(fields))
                db, gene, accession, function = fields[:4]
                if not db:
                    db = name
                seqid = encode_seqid(db, gene, accession, [function] if function else [])
            else:
                seqid = encode_seqid(name, seqid, "", [])
            lines.append(f">{seqid}{f' {description}' if description else ''}")
        else:
            letters.append(raw.strip())
            lines.append(raw)
    return "\n".join(lines) + "\n", "".join(letters)


def build_native_datadir(abricate_datadir: Path, root: Path) -> None:
    """Write a native gspec datadir mirroring DB_NAMES from abricate's datadir."""
    for name in DB_NAMES:
        source = abricate_datadir / name / "sequences"
        if not source.is_file():
            fail(f"abricate database missing sequences: {source}")
        directory = root / name
        directory.mkdir(parents=True)
        text, letters = _converted_sequences(source, name)
        sequences = directory / "sequences"
        sequences.write_text(text, encoding="utf-8")
        original = abricate_datadir / name
        if (original / "sequences.pin").is_file():
            dbtype = "prot"
        elif (original / "sequences.nin").is_file():
            dbtype = "nucl"
        else:
            dbtype = (
                "prot" if 2 * sum(c not in "AGTCagtc" for c in letters) > len(letters) else "nucl"
            )
        make_blast_db(sequences, name, dbtype=dbtype)
        write_manifest(
            Manifest(
                name=name,
                source_urls=(f"file://{source.resolve()}",),
                fetched_at="2026-01-01T00:00:00Z",
                sha256=hashlib.sha256(sequences.read_bytes()).hexdigest(),
                n_records=text.count("\n>") + 1,
                dbtype=dbtype,
            ),
            directory / "gspec-manifest.json",
        )


def run_tool(argv: list[str], env: dict[str, str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(argv, cwd=CORPUS, env=env, capture_output=True, text=True, check=False)


def main() -> int:
    abricate_bin, datadir, gspec_bin = locate()
    ensure_indices(datadir)
    env = tool_env(abricate_bin)
    corpora = sorted(CORPUS.glob("*.fa"))
    if not corpora:
        fail(f"no corpus files in {CORPUS} (run tests/parity/make_corpus.py)")
    failures = 0
    with tempfile.TemporaryDirectory(prefix="gspec-parity-") as tmp:
        native_datadir = Path(tmp)
        build_native_datadir(datadir, native_datadir)
        for db_name in DB_NAMES:
            for corpus in corpora:
                abricate_result = run_tool(
                    [
                        "abricate",
                        "--db",
                        db_name,
                        "--datadir",
                        str(datadir),
                        "--nopath",
                        corpus.name,
                    ],
                    env,
                )
                gspec_result = run_tool(
                    [
                        str(gspec_bin),
                        "screen",
                        "--compat",
                        "abricate",
                        "--db",
                        db_name,
                        "--datadir",
                        str(native_datadir),
                        "--nopath",
                        corpus.name,
                    ],
                    env,
                )
                if abricate_result.returncode != 0 or gspec_result.returncode != 0:
                    failures += 1
                    print(
                        f"FAIL {db_name} {corpus.name}: abricate"
                        f" rc={abricate_result.returncode}, gspec rc={gspec_result.returncode}"
                    )
                    continue
                identical = abricate_result.stdout == gspec_result.stdout
                print(f"{'OK  ' if identical else 'DIFF'} {db_name} {corpus.name}")
                if not identical:
                    failures += 1
                    sys.stdout.writelines(
                        difflib.unified_diff(
                            abricate_result.stdout.splitlines(True),
                            gspec_result.stdout.splitlines(True),
                            fromfile=f"abricate/{db_name}/{corpus.name}",
                            tofile=f"gspec/{db_name}/{corpus.name}",
                        )
                    )
    total = len(DB_NAMES) * len(corpora)
    print(f"parity: {total - failures}/{total} cases byte-identical")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
