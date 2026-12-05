#!/usr/bin/env python3
"""Build the ``cje_penner`` composite: cje_cpsv2 locus + Poly 2015 PCR.

The composite is an ordinary gspec database directory, so the output is
addressed like any other database::

    gspec screen -d cje_penner assembly.fna -f json

This script installs the two dependency panels from the wheel when needed,
then builds the composite with ``--bundle`` so the installed directory is
self-contained.  It never modifies an existing ``cje_cps``/``cje_cpsv2``
installation; refresh those with ``gspec db setup --force`` first if the
datadir is stale.

Usage (from a checkout, with the pixi environment)::

    .pixi/envs/default/bin/python scripts/cje_penner/build.py

    # explicit datadir / name / replace an existing composite
    .pixi/envs/default/bin/python scripts/cje_penner/build.py \
        --datadir ~/.local/share/gspec/db --name cje_penner --force
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from gspec.composite.build import build_composite  # noqa: E402
from gspec.db import core as db  # noqa: E402
from gspec.db.bundled import materialize_bundled  # noqa: E402
from gspec.paths import datadir_path  # noqa: E402

DEPENDENCIES = ("cje_cpsv2", "cje_cps")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--datadir",
        type=Path,
        default=None,
        help="gspec datadir (default: $GSPEC_DATADIR / XDG / ~/.local/share/gspec/db)",
    )
    parser.add_argument(
        "--name",
        default="cje_penner",
        help="installed composite name (default: cje_penner)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="replace an existing composite of the same name",
    )
    parser.add_argument(
        "--no-bundle",
        action="store_true",
        help="reference installed panels instead of copying them into the composite",
    )
    parser.add_argument("--quiet", action="store_true", help="suppress progress messages")
    args = parser.parse_args()

    datadir = datadir_path(args.datadir)
    datadir.mkdir(parents=True, exist_ok=True)

    installed = {database.name for database in db.discover_databases(datadir)}
    for dependency in DEPENDENCIES:
        if dependency in installed:
            continue
        if not args.quiet:
            print(f"materializing bundled dependency {dependency} ...")
        materialize_bundled(dependency, datadir, quiet=args.quiet)

    document = Path(__file__).with_name("composite.json")
    installed_document = build_composite(
        document,
        datadir,
        name=args.name,
        force=args.force,
        bundle=not args.no_bundle,
    )

    print(f"installed composite {args.name!r} at {installed_document}")
    print()
    print("FASTA (assembly):")
    print(f"  gspec screen -d {args.name} -D {datadir} assembly.fna -f json")
    print()
    print("FASTQ (reads; amplicon-level, not full-locus):")
    print(f"  gspec screen -d cje_cps -D {datadir} -1 R1.fq.gz -2 R2.fq.gz -f json")


if __name__ == "__main__":
    main()
