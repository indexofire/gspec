"""The sketch library of an installed database: unpacked from the bundle, carried
across rebuilds.

A bundle may ship the mash sketch library its database prescreens with
(``sketch_library`` in its ``bundled.json``, AGENTS.md §6). It keeps it the way the
wheel can afford: the sketch and the label table gzipped beside the library's
``mash.json``. Min-hash sketches of near-identical genomes share their smallest
hashes, so a 3,405-genome Salmonella library of 27 MiB is 2.7 MiB gzipped —
lossless, and ``mash`` itself reads nothing but the unpacked file, so
materializing the database unpacks it.

The unpacked library lives inside the database directory, ``<db>/mash/``, and the
installed ``<db>/mash.json`` names both files relative to that directory, so the
datadir can be copied anywhere. A rebuild (``db build NAME`` from edited records)
and a rename stage a new directory and carry the sidecars over; the library files
follow ``mash.json`` the same way.
"""

from __future__ import annotations

import gzip
import shutil
from pathlib import Path

from gspec.align.mash import (
    SKETCH_FILENAME,
    SketchLibrary,
    load_sketch_library,
    read_sketch_document,
)
from gspec.errors import DatabaseError
from gspec.jsonio import write_json

#: The directory an installed database keeps its library's files in.
LIBRARY_DIRNAME = "mash"
#: How a bundle packs a file the library document names: ``<name>.gz`` beside the
#: document, which keeps naming ``<name>`` — the installed document is the
#: bundle's, re-pointed at the unpacked files.
PACKED_SUFFIX = ".gz"


def materialize_library(document_path: Path, db_dir: Path) -> SketchLibrary:
    """Unpack the library a bundle ships into ``db_dir``; returns it loaded.

    ``document_path`` is the bundle's ``mash.json``. Every file it names is
    taken from beside the document — packed as ``<name>.gz`` (the usual case),
    or plain — and lands under ``db_dir/mash/`` by its own name; the installed
    ``mash.json`` then names both files relative to the database directory. A
    file the document names but the bundle does not carry is a typed error
    (``BUNDLED_MALFORMED``): a bundle that declares a library must ship it.
    """
    document = read_sketch_document(document_path)
    source = document_path.parent
    target = db_dir / LIBRARY_DIRNAME
    target.mkdir(parents=True, exist_ok=True)
    unpacked: dict[str, str] = {}
    for named, field in ((document.sketches, "sketches"), (document.labels, "labels")):
        packed = source / f"{named}{PACKED_SUFFIX}"
        plain = source / named
        if not plain.is_file() and not packed.is_file():
            raise DatabaseError(
                f"bundled sketch library {document.name!r} names {named!r}, which the bundle"
                f" does not carry (nor {named}{PACKED_SUFFIX})",
                code="BUNDLED_MALFORMED",
                context={"library": document.name, "file": str(source / named)},
            )
        name = Path(named).name
        destination = target / name
        if plain.is_file():
            shutil.copyfile(plain, destination)
        else:
            with gzip.open(packed, "rb") as handle, destination.open("wb") as out:
                shutil.copyfileobj(handle, out)
        unpacked[field] = f"{LIBRARY_DIRNAME}/{name}"
    installed = document.model_copy(update=unpacked)
    write_json(installed, db_dir / SKETCH_FILENAME)
    # Loaded once here, so a label table without the declared column is a typed
    # error at materialization rather than at the first screen.
    return load_sketch_library(db_dir / SKETCH_FILENAME)


def carry_library(source: Path, target: Path) -> None:
    """Copy the library ``source/mash.json`` declares into ``target``.

    ``db build`` (re-projection) and ``db rename`` rebuild a database in a
    staging directory and carry its sidecars over verbatim; ``mash.json`` is one,
    so the files it names must follow it, or the rebuilt database would declare
    a library that is not there. Only files inside the old directory are copied:
    a library kept elsewhere (absolute paths) travels with the document as
    written. A library that does not load is the same typed error here as it
    would be at the next screen.
    """
    document = source / SKETCH_FILENAME
    if not document.is_file():
        return
    library = load_sketch_library(document)
    for named in (library.sketches, library.label_table):
        path = Path(named)
        if not path.is_absolute():
            path = source / path
        try:
            relative = path.relative_to(source)
        except ValueError:
            continue  # kept elsewhere: mash.json names it absolutely, and travels as written
        (target / relative).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target / relative)


__all__ = ["LIBRARY_DIRNAME", "PACKED_SUFFIX", "carry_library", "materialize_library"]
