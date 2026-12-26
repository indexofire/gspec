"""Mash neighbours: a genome against a sketch library of labelled reference genomes.

The third evidence layer of a serotype panel (``sen_sero``). The antigen genes
say which O and H factors a genome carries; a MinHash sketch of the whole genome
says which labelled reference genomes it is. `mash dist` answers that in a
fraction of a second, without alignment, and the answer is worth carrying into
the designation step for three reasons, each measured on the 24,939-genome
corpus before it was used (scripts/salmonella/README.md, 2026-12):

- **an O group the assembly lost.** `wzx`/`wzy` sit in a repeat-rich cluster
  that short-read assemblies break; such a genome reads `-:i:1,2` and names
  nothing. The nearest reference genomes of 222 such genomes carried the
  label's O group in 219 cases when the neighbour was within mash distance
  0.005 and phase 1 had been read;
- **a cross-reaction outranking the true allele.** A panel of near-identical
  references scores cross-reactions on the conserved ends of a sibling gene;
  cutting the antigen evidence down to the antigens of the neighbours'
  serovars took 43 calls from wrong to right and 3 from right to wrong;
- **a tie the margin kept open.** Twins and phase-off aliases read alike; the
  neighbours say which of the tied names the genome is.

A **sketch library** is a directory holding a ``mash.json`` document
(``gspec.sketchdb/1``: the sketch file, a label table, k and the hash count),
the mash sketch itself and the labels. A screen that is given one — by
``--mash-library``, or because the database directory declares its own
``mash.json`` — appends one synthetic hit per neighbour label to the report:

    GENE                COVERAGE     %COVERAGE  %IDENTITY  ACCESSION       PRODUCT
    mash__Typhimurium  1-942/1000   94.20      99.86      <sketch name>   mash neighbour

The hit is not a gene, like the subspecies hit beside it: ``%IDENTITY`` is
mash's identity estimate ``100 x (1 - distance)``, ``COVERAGE`` the shared
hashes ``1-<matching>/<total>``, and the label rides in the gene id after
``mash__`` because the 15-column table carries no other free text the typing
step reads. ``gspec typing`` folds those rows into calls the serotype engine
uses when the panel declares ``neighbours`` rules (``NeighbourRules``);
without them the rows are ignored.
"""

from __future__ import annotations

import csv
import os
import shutil
from collections.abc import Iterable, Mapping
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal, NamedTuple

from pydantic import BaseModel, ConfigDict, Field

from gspec.cluster.core import GeneCall
from gspec.errors import DatabaseError, DependencyError, InputError, ensure_input_file
from gspec.filecache import Stamp, path_stamp
from gspec.jsonio import read_json
from gspec.proctools import run_tool
from gspec.report import Hit

#: Gene-id prefix of a neighbour row; the label follows verbatim.
NEIGHBOUR_PREFIX = "mash__"
#: The library document's file name, looked for in the database directory.
SKETCH_FILENAME = "mash.json"
#: Neighbour rows written per genome when neither the CLI nor the database says.
DEFAULT_NEIGHBOURS = 10


class SketchLibrary(BaseModel, frozen=True):
    """``gspec.sketchdb/1`` — a mash sketch of labelled genomes and its labels.

    ``k`` and ``hashes`` describe the sketch. `mash dist` inherits the k-mer
    size from the sketch it is given and takes ``-s`` from ``hashes`` for the
    query it sketches on the fly, so the two are always comparable; the
    document states them so a reader does not have to run ``mash info``.
    """

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.sketchdb/1"] = Field(default="gspec.sketchdb/1", alias="schema")
    name: str = Field(min_length=1)
    #: The sketch file, relative to the document's directory (or absolute).
    sketches: str = Field(min_length=1)
    k: int = Field(ge=1, le=32)
    hashes: int = Field(ge=1)
    #: sketch name -> label (a serovar, as the panel spells it)
    labels: dict[str, str] = Field(min_length=1)
    #: The label table ``labels`` was read from, as a path (so a composite can
    #: copy a library without re-reading its document).
    label_table: str = ""
    note: str = ""
    license: str = ""
    attribution: str = ""
    #: The directory the document was read from; resolves ``sketches``.
    directory: str = ""


class Neighbour(NamedTuple):
    """One labelled sketch and its distance to the query."""

    sketch: str
    label: str
    distance: float
    matching: int
    total: int

    @property
    def identity_pct(self) -> float:
        """Mash's identity estimate for the distance, as a percentage."""
        return 100.0 * (1.0 - self.distance)

    @property
    def coverage_pct(self) -> float:
        """The share of the sketch's hashes the query shares."""
        return 100.0 * self.matching / self.total if self.total else 0.0


def parse_dist(text: str, labels: Mapping[str, str]) -> list[Neighbour]:
    """`mash dist` output against the library's labels, nearest first.

    A line is ``<sketch>\\t<query>\\t<distance>\\t<p-value>\\t<matching>/<total>``.
    Sketches without a label are not evidence and are dropped; ties order by
    sketch name so the output is deterministic.
    """
    out: list[Neighbour] = []
    for line in text.splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 5:
            raise InputError(
                "mash dist printed a line that is not 5 tab-separated fields",
                code="MASH_MALFORMED",
                context={"line": line[:200]},
            )
        sketch, _, distance, _, hashes = fields
        label = labels.get(sketch)
        if label is None:
            continue
        try:
            matching, total = (int(part) for part in hashes.split("/"))
            far = float(distance)
        except ValueError as exc:
            raise InputError(
                "mash dist printed a distance or hash count that is not a number",
                code="MASH_MALFORMED",
                context={"line": line[:200]},
            ) from exc
        out.append(Neighbour(sketch, label, far, matching, total))
    out.sort(key=lambda neighbour: (neighbour.distance, neighbour.sketch))
    return out


def nearest_per_label(neighbours: Iterable[Neighbour], top: int) -> list[Neighbour]:
    """The nearest representative of each label, nearest label first, at most ``top``.

    Several representatives of one serovar are one piece of evidence: the
    typing step reads the label, and the row must not repeat it.
    """
    seen: set[str] = set()
    out: list[Neighbour] = []
    for neighbour in neighbours:  # nearest first
        if neighbour.label in seen:
            continue
        seen.add(neighbour.label)
        out.append(neighbour)
        if len(out) >= top:
            break
    return out


def neighbour_hits(neighbours: Iterable[Neighbour], database: str) -> tuple[Hit, ...]:
    """One synthetic hit per neighbour, as the 15-column table carries it."""
    return tuple(
        Hit(
            sequence="*",
            start=1,
            end=1,
            strand="+",
            gene=f"{NEIGHBOUR_PREFIX}{neighbour.label}",
            database=database,
            accession=neighbour.sketch,
            product="mash neighbour",
            function="mash",
            s_start=1,
            # COVERAGE is `1-<matching>/<total>`; a neighbour sharing no hash at
            # all (a tiny genome) must still render an ascending range, or the
            # typing reader refuses the whole table — %COVERAGE carries the 0.
            s_end=max(1, neighbour.matching),
            s_len=neighbour.total,
            coverage_map="=",
            gap_openings=0,
            gaps=0,
            identity_pct=round(neighbour.identity_pct, 2),
            coverage_pct=round(neighbour.coverage_pct, 2),
            aligned_len=neighbour.matching,
        )
        for neighbour in neighbours
    )


def neighbours(calls: Mapping[str, GeneCall]) -> list[tuple[str, float]]:
    """The neighbour labels of one genome from its folded calls, nearest first.

    ``(label, identity_pct)`` for every ``mash__<label>`` gene the table
    carries; an empty list when the screen ran without a sketch library.
    """
    found = [
        (gene[len(NEIGHBOUR_PREFIX) :], call.identity_pct)
        for gene, call in calls.items()
        if gene.startswith(NEIGHBOUR_PREFIX) and len(gene) > len(NEIGHBOUR_PREFIX)
    ]
    return sorted(found, key=lambda item: (-item[1], item[0]))


def read_labels(path: Path, label_column: str) -> dict[str, str]:
    """The label table: ``sketch`` and the label column, one row per sketch."""
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [
            column for column in ("sketch", label_column) if column not in (reader.fieldnames or ())
        ]
        if missing:
            raise DatabaseError(
                f"sketch library label table {path.name} lacks column(s) {', '.join(missing)}",
                code="SKETCHLIB_MALFORMED",
                context={"file": str(path), "columns": ", ".join(missing)},
            )
        return {
            row["sketch"]: row[label_column]
            for row in reader
            if row["sketch"] and row[label_column]
        }


_LIBRARY_CACHE: dict[Path, tuple[tuple[tuple[Path, Stamp | None], ...], SketchLibrary]] = {}


def load_sketch_library(path: Path) -> SketchLibrary:
    """Read ``mash.json`` (``path`` itself, or the directory holding it) and its labels.

    Cached on the freshness stamps of the document, label table and sketch
    file, so repeated stage resolution never re-parses the 3,405-label table
    while any file edit still invalidates the cache.
    """
    document_path = path / SKETCH_FILENAME if path.is_dir() else path
    if not document_path.is_file():
        raise DatabaseError(
            f"sketch library document not found: {document_path}",
            code="SKETCHLIB_NOT_FOUND",
            context={"file": str(document_path)},
        )
    cached = _LIBRARY_CACHE.get(document_path)
    if cached is not None and all(stamp == path_stamp(file) for file, stamp in cached[0]):
        return cached[1]
    # the label table is read before the document is validated against it: the
    # labels are content the document only names
    document = read_sketch_document(document_path)
    directory = document_path.parent
    labels_path = directory / document.labels
    sketches_path = directory / document.sketches
    for required in (labels_path, sketches_path):
        if not required.is_file():
            raise DatabaseError(
                f"sketch library {document.name!r} names a file that is not there: {required}",
                code="SKETCHLIB_NOT_FOUND",
                context={"file": str(required), "library": document.name},
            )
    labels = read_labels(labels_path, document.label_column)
    library = SketchLibrary(
        name=document.name,
        sketches=str(sketches_path),
        k=document.k,
        hashes=document.hashes,
        labels=labels,
        label_table=str(labels_path),
        note=document.note,
        license=document.license,
        attribution=document.attribution,
        directory=str(directory),
    )
    stamps = tuple((file, path_stamp(file)) for file in (document_path, labels_path, sketches_path))
    _LIBRARY_CACHE[document_path] = (stamps, library)
    return library


def read_sketch_document(path: Path) -> SketchDocument:
    """``mash.json`` as written — before the files it names are looked for.

    The bundle unpacker (:mod:`gspec.db.sketch_library`) reads a library's
    document while its files are still gzipped; a loader that resolves the
    files goes through :func:`load_sketch_library`.
    """
    return read_json(
        SketchDocument, path, code="SKETCHLIB_MALFORMED", noun="sketch library document"
    )


class SketchDocument(BaseModel, frozen=True):
    """``mash.json`` as written: the labels are a file, resolved on load."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    schema_name: Literal["gspec.sketchdb/1"] = Field(default="gspec.sketchdb/1", alias="schema")
    name: str = Field(min_length=1)
    #: The sketch file and the label table, relative to the document's directory
    #: (or absolute).
    sketches: str = Field(min_length=1)
    labels: str = Field(min_length=1)
    label_column: str = "label"
    k: int = Field(ge=1, le=32)
    hashes: int = Field(ge=1)
    note: str = ""
    license: str = ""
    attribution: str = ""


def mash_dist(library: SketchLibrary, genome: Path, *, threads: int = 1) -> str:
    """`mash dist` of one genome against the library's sketch: the raw output.

    The k-mer size is not passed: mash refuses ``-k`` beside a sketch file and
    inherits it from the sketch (a library sketched with another k therefore
    compares correctly, with the query sketched at that k).
    """
    ensure_input_file(genome)
    if shutil.which("mash") is None:
        raise _without_mash(library)
    try:
        result = run_tool(
            [
                *pinned_argv_prefix(),
                "mash",
                "dist",
                "-p",
                str(max(1, threads)),
                "-s",
                str(library.hashes),
                library.sketches,
                str(genome),
            ]
        )
    except DependencyError as exc:
        raise _without_mash(library) from exc
    if result.returncode != 0:
        raise InputError(
            "mash dist failed",
            code="MASH_FAILED",
            context={
                "genome": str(genome),
                "library": library.name,
                "stderr": result.stderr.strip()[-400:],
            },
        )
    return result.stdout


def _without_mash(library: SketchLibrary) -> DependencyError:
    """A bundled library turns the prescreen on by itself, so a machine that
    upgrades gspec meets this before it has installed mash: say which library
    asked, where mash comes from, and how to screen without it."""
    return DependencyError(
        f"mash is not on PATH, and the sketch library {library.name!r} needs it for the"
        " prescreen: install mash (>=2.3; conda-forge/bioconda), or screen without the"
        " prescreen (-N / --no-mash)",
        code="MISSING_DEPENDENCY",
        context={"binary": "mash", "library": library.name},
    )


def pinned_argv_prefix() -> list[str]:
    """A ``taskset -c <cpu>`` prefix for mash, when that is possible.

    mash's own thread pool busy-waits while it loads the library: on a 16-core
    machine one `mash dist` burned 1.1 s of CPU for 0.09 s of work against the
    3,405-sketch `sen_sero` library, and `-p 1` does not limit it. Pinned to
    one core the same call costs 0.09 s of CPU in the same wall time (measured;
    a batch screen's CPU time fell by half). The core is one the process may
    run on; without taskset (macOS) or a CPU affinity (not Linux) mash runs
    unpinned.
    """
    if shutil.which("taskset") is None or not hasattr(os, "sched_getaffinity"):
        return []
    allowed = sorted(os.sched_getaffinity(0))
    if not allowed:
        return []
    # one core per process, chosen by pid: the workers of a --jobs screen land
    # on different cores, and one worker keeps its core for all its genomes
    return ["taskset", "-c", str(allowed[os.getpid() % len(allowed)])]


def screen_neighbours(
    library: SketchLibrary,
    genome: Path,
    *,
    top: int = DEFAULT_NEIGHBOURS,
    threads: int = 1,
    query_text: str | None = None,
) -> list[Neighbour]:
    """The nearest labelled sketches of one genome, one per label.

    ``query_text`` is the already-normalized FASTA text of a non-FASTA input
    (GBK/EMBL/FASTQ): mash gets a temporary FASTA instead of a file it cannot
    parse, and the source is never re-read.
    """
    if query_text is not None:
        with TemporaryDirectory(prefix="gspec-mash-") as tmp:
            normalized = Path(tmp) / genome.name
            normalized.write_text(query_text, encoding="utf-8")
            distance = mash_dist(library, normalized, threads=threads)
    else:
        distance = mash_dist(library, genome, threads=threads)
    return nearest_per_label(parse_dist(distance, library.labels), top)
