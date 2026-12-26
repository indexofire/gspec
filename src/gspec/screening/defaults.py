"""Per-database screening defaults (gspec.screen/1).

A database may ship a ``screen.json`` sidecar declaring the thresholds that
make sense for ITS reference set. Sequence length, allele diversity, and the
presence of a control gene all change what "a good hit" means: a 62 bp
amplicon needs a higher identity floor than an 857 bp one, and a panel with
an lpxA control can gate presence on relative depth.

The file is optional. A database without it keeps the global CLI defaults
byte-identically (the floorless-database precedent in
:mod:`gspec.screening.floors`). CLI flags always override the database defaults;
only options the user did NOT pass are filled from this document.

Schema (all keys optional)::

    {
      "schema": "gspec.screen/1",
      "reads": {
        "min_breadth": 90.0,
        "min_identity": 80.0,
        "min_mapq": 20,
        "min_depth": 5.0,
        "min_relative_depth": 0.10,
        "relative_to": "lpxA"
      },
      "contigs": {
        "minid": 80.0,
        "mincov": 80.0,
        "merge_fragments": true,
        "coverage": "best_hsp",
        "dedup": "query",
        "min_aligned_len": 3000
      }
    }

``min_relative_depth`` is a ratio (0..1), not a percentage: 0.10 means the
gene's mean depth must be >= 10% of the ``relative_to`` control gene's mean
depth. Per-gene identity floors stay in ``floors.json``
(:mod:`gspec.screening.floors`); this sidecar owns the mode-wide defaults.
"""

from functools import lru_cache
from pathlib import Path
from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field

from gspec import paths
from gspec.db.core import Database, validate_database_name
from gspec.errors import DatabaseError
from gspec.filecache import path_stamp
from gspec.jsonio import read_json

SCREEN_FILENAME = "screen.json"

_Pct = Annotated[float, Field(ge=0.0, le=100.0)]
_Ratio = Annotated[float, Field(ge=0.0, le=1.0)]


class ReadsScreenDefaults(BaseModel, frozen=True):
    """Reads-mode defaults for one database; None = use the CLI default."""

    min_breadth: _Pct | None = None
    min_identity: _Pct | None = None
    min_mapq: int | None = Field(default=None, ge=0)
    min_depth: float | None = Field(default=None, ge=0.0)
    min_relative_depth: _Ratio | None = None
    relative_to: str | None = None


class ContigScreenDefaults(BaseModel, frozen=True):
    """Contig-mode defaults for one database; None = use the CLI default.

    ``coverage``/``dedup``/``min_aligned_len`` (schema ``gspec.screen/2``) move
    the blastn path's evidence model into configuration: ``coverage="union"``
    aggregates a reference's blocks into union breadth instead of reporting the
    single best HSP, ``dedup="subject"`` keeps per-subject HSPs, and
    ``min_aligned_len`` guards against spurious short-HSP inflation. Omitting
    them keeps the default SPEC.md §4 arithmetic; abricate byte-parity is
    the explicit ``--compat abricate`` mode.
    """

    minid: _Pct | None = None
    mincov: _Pct | None = None
    merge_fragments: bool | None = None
    coverage: Literal["best_hsp", "union"] | None = None
    dedup: Literal["query", "subject"] | None = None
    min_aligned_len: int | None = Field(default=None, ge=1)
    # Anchor an allele-sketch score on every hit (align/sketch.py). Needs the
    # database's k-mer substrate; a database without one ignores it.
    allele_sketch: bool | None = None
    # The BLAST search itself (gspec.screen/2). Omitted keeps SPEC.md §3
    # (`blastn`, BLAST's default word size). `megablast`/`dc-megablast` trade
    # alignment shape for speed: every downstream threshold (the identity bar,
    # ownership, the margin) reads the shapes ONE task produces, so a panel
    # that switches task must be calibrated on that task's output.
    blast_task: Literal["blastn", "megablast", "dc-megablast"] | None = None
    blast_word_size: int | None = Field(default=None, ge=4, le=30)
    # Neighbour labels written per genome when a sketch library is in use
    # (align/mash.py); the library itself is declared by ``mash.json`` beside
    # the database or given with ``--mash-library``. None keeps the default.
    mash_neighbours: int | None = Field(default=None, ge=1)


class ScreenDefaults(BaseModel, frozen=True):
    """gspec.screen/1 or /2 — one database's mode-wide screening defaults."""

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.screen/1", "gspec.screen/2"] = Field(
        default="gspec.screen/1", alias="schema"
    )
    reads: ReadsScreenDefaults = Field(default_factory=ReadsScreenDefaults)
    contigs: ContigScreenDefaults = Field(default_factory=ContigScreenDefaults)


def read_screen_defaults(path: Path) -> ScreenDefaults:
    """Parse one screen-defaults document; missing file = INPUT_NOT_FOUND,
    malformed content = SCREEN_DEFAULTS_MALFORMED (typing/floors precedent)."""
    return read_json(
        ScreenDefaults, path, code="SCREEN_DEFAULTS_MALFORMED", noun="screen defaults document"
    )


def validate_screen_defaults(
    defaults: ScreenDefaults, genes: frozenset[str], *, source: Path
) -> None:
    """Build-time guard: a relative-depth control must exist in the database.

    A typo in ``relative_to`` would otherwise make every call absent at
    screen time (the control-missing rule), which looks like a silent
    false-negative panel. A relative gate without a control is dead config,
    so both are hard errors before any artifact is written.
    """
    if defaults.reads.min_relative_depth is None:
        return
    control = defaults.reads.relative_to or "lpxA"
    if control not in genes:
        raise DatabaseError(
            f"screen defaults {source} names unknown relative-depth control"
            f" {control!r} (not in the FASTA records)",
            code="SCREEN_DEFAULTS_UNKNOWN_GENE",
            context={"gene": control, "file": str(source)},
        )


def _defaults_at(path: Path) -> ScreenDefaults | None:
    """Read one screen.json through the freshness-stamped cache."""
    stamp = path_stamp(path)
    return None if stamp is None else _cached_screen_defaults(*stamp)


@lru_cache(maxsize=32)
def _cached_screen_defaults(
    path: str, _mtime_ns: int, _size: int, _ctime_ns: int
) -> ScreenDefaults:
    return read_screen_defaults(Path(path))


def screen_defaults(db: Database) -> ScreenDefaults | None:
    """The lazy loader for an installed database's screen.json sidecar."""
    return _defaults_at(db.path / SCREEN_FILENAME)


def screen_defaults_for(db_name: str, datadir: Path | None) -> ScreenDefaults | None:
    """Resolve a database's screen defaults before it is opened.

    Installed databases win; a bundled database that has not been
    materialized yet is read from the wheel's copy (the zero-network first-use
    path). A malformed sidecar is never swallowed.
    """
    # The name reaches the CLI before database lookup; validate before it is
    # joined into a path so ``--db ../evil`` cannot read outside the datadir.
    validate_database_name(db_name)
    installed = paths.datadir_path(datadir) / db_name / SCREEN_FILENAME
    defaults = _defaults_at(installed)
    if defaults is not None:
        return defaults
    # Lazy import: bundled -> db_build_ops -> screen_defaults would otherwise
    # be a module-level cycle.
    from gspec.db.bundled import find_bundled

    bundled = find_bundled(db_name)
    if bundled is not None:
        return _defaults_at(bundled.path / SCREEN_FILENAME)
    return None
