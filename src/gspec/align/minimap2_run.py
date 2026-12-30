"""The minimap2 invocation layer for reads and cluster mode (docs/reads.md).

Split from reads.py (which was over the 250 pure-LOC ceiling) so this module
owns exactly one thing: getting PAF rows from gseek for one lane at a time.
The minimap2 invocation's own preset vocabulary (``ReadType``) lives in
paf.py, the lowest layer of the reads stack. The blastn-side COVERAGE_MAP
arithmetic lives in report.py.
"""

from collections.abc import Iterator
from pathlib import Path

from gspec.align.gseek import iter_paf_gseek
from gspec.align.paf import PafRecord, Preset
from gspec.db.core import Database


def iter_minimap2(
    lanes: list[tuple[Path, Path | None]],
    database: Database,
    *,
    read_type: Preset,
    threads: int,
    debug: bool = False,
    nm_tags: bool = False,
    secondary_alignments: int | None = None,
    secondary_ratio: float | None = None,
) -> Iterator[PafRecord]:
    """Yield PAF rows from gseek minimap2 for every lane."""
    yield from iter_paf_gseek(
        lanes,
        database,
        read_type=read_type,
        threads=threads,
        debug=debug,
        nm_tags=nm_tags,
        secondary_alignments=secondary_alignments,
        secondary_ratio=secondary_ratio,
    )
