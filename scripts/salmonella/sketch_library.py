#!/usr/bin/env python3
"""Pack the Salmonella serovar sketch library into the ``sen_sero`` bundle.

The ``sen_sero`` panel prescreens every genome against a mash sketch library of
labelled reference genomes (``gspec.sketchdb/1``: one sketch per genome, a label
table naming its serovar). The library rides the wheel with the panel, gzipped:
min-hash sketches of near-identical genomes share their smallest hashes, so the
3,405-sketch library of 27 MiB is 2.7 MiB gzipped, and ``gspec db setup`` /
the first ``gspec screen -d sen_sero`` unpacks it beside the installed panel.

Two steps, so the shipped bytes are reproducible from the selected genomes:

``sketch``  rebuild the library's sketch from its genomes with mash's defaults
            (k = 21, 1000 hashes — the settings the panel's ``neighbours``
            rules were measured with; ``mash dist`` inherits k from the sketch,
            so a sketch made with other settings silently shifts the rules).
``pack``    validate the library and write ``src/gspec/data/dbs/sen_sero/mash/``:
            the sketch and the label table gzipped, beside the library's
            ``mash.json`` with the files named unpacked (the bundle unpacker
            looks for ``<name>.gz``).

Usage (``LIB`` is the selection pipeline's library directory)::

    python scripts/salmonella/sketch_library.py sketch --library LIB
    python scripts/salmonella/sketch_library.py pack   --library LIB

The library directory is the selection pipeline's output (``select_representatives.py
library`` in the data area): ``fna/`` with one genome per sketch, ``labels.tsv`` with
``sketch`` and ``serovar`` columns (and the provenance columns beside them), and the
sketch ``sen_sero_candidates.msh``. The genomes were admitted on a CheckM2 pass and on
SISTR and SeqSero2 agreeing with the label, and chosen per clonal lineage (99.5 % ANI
over at least 80 % of both; 10 per lineage by farthest-first, more while uncovered at
99.8 %, 100 per serovar at most); every serovar of the White-Kauffmann-Le Minor scheme,
9th edition (2007), that has a genome passing those checks is represented. A refresh of
the selection or of the sketch is a new wheel release.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path

BUNDLE = Path(__file__).resolve().parents[2] / "src/gspec/data/dbs/sen_sero"
SKETCH_NAME = "sen_sero_candidates.msh"
LABELS_NAME = "labels.tsv"
LIBRARY_NAME = "sen_sero_candidates"
#: mash's defaults, the settings the panel's neighbour rules were measured with.
K, HASHES = 21, 1000

DOCUMENT_NOTE = (
    "Mash sketch (mash defaults: k = 21, 1000 hashes) of the 3,405 reference genomes chosen"
    " for the Salmonella serovar candidate library (2026-11-30): every serovar of the"
    " White-Kauffmann-Le Minor scheme, 9th edition (2007), that has a genome passing the"
    " label checks, represented per clonal lineage. A genome was admitted on a CheckM2 pass"
    " (95 / 5) and on SISTR and SeqSero2 agreeing with its label (a reference culture that"
    " passes CheckM2 is an anchor); lineages join genomes at 99.5 % ANI (skani) over at least"
    " 80 % of both, and each lineage gives 10 genomes chosen farthest-first from its anchors,"
    " more only while the lineage is still uncovered at 99.8 %, 100 per serovar at most."
    " Rebuilt with scripts/salmonella/sketch_library.py; a refresh is a wheel release."
)
ATTRIBUTION = (
    "Genomes: INSDC assemblies (RefSeq, GenBank, PubMLST) and the laboratory's own reference"
    " cultures; sketch made with mash 2.3 (k = 21, 1000 hashes, mash defaults)."
)
LICENSE = (
    "Public domain (INSDC assemblies) and gspec-owned laboratory reference cultures; the"
    " sketch is a min-hash summary and carries no sequence."
)


def _mash() -> str:
    found = shutil.which("mash")
    if found is None:
        sys.exit("mash is not on PATH (pixi env)")
    return found


def _labels(library: Path) -> dict[str, str]:
    """sketch name -> serovar, in table order."""
    with (library / LABELS_NAME).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for column in ("sketch", "serovar"):
            if column not in (reader.fieldnames or ()):
                sys.exit(f"{LABELS_NAME} lacks column {column!r}")
        rows = [(row["sketch"], row["serovar"]) for row in reader if row["sketch"]]
    sketches = [sketch for sketch, _ in rows]
    if len(set(sketches)) != len(sketches):
        sys.exit(f"{LABELS_NAME} names a sketch twice")
    return dict(rows)


def cmd_sketch(args: argparse.Namespace) -> int:
    """Rebuild the sketch from the labelled genomes, in label-table order."""
    library: Path = args.library
    labels = _labels(library)
    missing = [sketch for sketch in labels if not (library / "fna" / sketch).is_file()]
    if missing:
        sys.exit(f"fna/ lacks {len(missing)} labelled genome(s), e.g. {missing[0]}")
    sketch = library / SKETCH_NAME
    if sketch.exists():
        sketch.unlink()  # mash sketch appends to a sketch file that exists: build afresh
    subprocess.run(
        [_mash(), "sketch", "-p", str(args.threads), "-o", str(sketch), *labels],
        cwd=library / "fna",
        check=True,
    )
    return _verify(library, labels)


def _verify(library: Path, labels: dict[str, str]) -> int:
    """``mash info`` agrees with the label table: every sketch labelled, mash defaults."""
    table = subprocess.run(
        [_mash(), "info", "-t", str(library / SKETCH_NAME)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines()[1:]
    ids = {line.split("\t")[2] for line in table}
    unlabelled = sorted(ids - labels.keys())
    absent = sorted(labels.keys() - ids)
    if unlabelled or absent:
        sys.exit(f"sketch and labels disagree: {len(unlabelled)} unlabelled, {len(absent)} absent")
    hashes = {line.split("\t")[0] for line in table}
    if hashes != {str(HASHES)}:
        sys.exit(f"sketch has {sorted(hashes)} hashes, the rules were measured with {HASHES}")
    print(
        f"{SKETCH_NAME}: {len(ids)} sketches, {len(set(labels.values()))} serovars, {HASHES} hashes"
    )
    return 0


def _gzip_into(source: Path, destination: Path) -> None:
    """Gzip a file deterministically: no name and no time in the header, so the
    shipped bytes depend on the content alone."""
    with destination.open("wb") as raw:
        packed = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
        with source.open("rb") as handle, packed:
            shutil.copyfileobj(handle, packed)


def cmd_pack(args: argparse.Namespace) -> int:
    """Validate the library and write it gzipped into the bundle."""
    library: Path = args.library
    labels = _labels(library)
    _verify(library, labels)
    target = BUNDLE / "mash"
    target.mkdir(parents=True, exist_ok=True)
    for name in (SKETCH_NAME, LABELS_NAME):
        packed = target / f"{name}.gz"
        _gzip_into(library / name, packed)
        print(f"{packed.relative_to(BUNDLE)}: {packed.stat().st_size / 1024:.0f} KiB")
    (target / "mash.json").write_text(
        json.dumps(
            {
                "schema": "gspec.sketchdb/1",
                "name": LIBRARY_NAME,
                "sketches": SKETCH_NAME,
                "labels": LABELS_NAME,
                "label_column": "serovar",
                "k": K,
                "hashes": HASHES,
                "note": DOCUMENT_NOTE,
                "license": LICENSE,
                "attribution": ATTRIBUTION,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"{target / 'mash.json'} written; {len(labels)} labelled sketches")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("sketch", "pack"):
        sub = commands.add_parser(name)
        sub.add_argument("--library", type=Path, required=True, help="the selection's library dir")
        if name == "sketch":
            sub.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    return cmd_sketch(args) if args.command == "sketch" else cmd_pack(args)


if __name__ == "__main__":
    sys.exit(main())
