"""The `mash` composite stage: the genome's nearest labelled reference genome → a call.

A sketch library (:mod:`gspec.align.mash`) says which labelled reference
genomes the genome is like, without alignment. As a pipeline stage that is one
more evidence source beside alignment (``db``), k-mer sets (``kmer``) and
in-silico PCR (``pcr``): useful on its own for a library of labelled genomes
(a serovar, a sequence type, a species per label), and as the fallback or the
evidence column of an antigen cascade.

The call is the nearest label when its mash distance is within the stage's
``max_distance`` — confidence ``high`` within ``strong_distance``, ``medium``
beyond. Two situations end in a call that is **never accepted** (confidence
``low``, as a marker scheme's own fallback) yet still shows in the evidence, so
the next stage decides:

- a tie: another label within ``margin`` of the nearest's distance reads
  ``A or B`` — twins and phase variants share a genome, and a mash sketch
  cannot tell them apart;
- a distant or poorly shared neighbour: beyond ``max_distance``, or sharing
  fewer hashes than ``min_shared``, reads as its label at ``low`` confidence.
"""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from gspec.align.mash import Neighbour, SketchLibrary, screen_neighbours
from gspec.composite.calls import Call
from gspec.composite.models import CompositeStage

#: Distinct labels examined per genome: the nearest, and the runners-up close
#: enough to tie with it. More labels only cost `mash dist` output.
LABELS_EXAMINED = 8

SCHEME = "mash"


def mash_call(neighbours: Sequence[Neighbour], stage: CompositeStage) -> Call:
    """One genome's mash call from its nearest labels (nearest first).

    See the module docstring for the three outcomes; ``score`` is mash's
    identity estimate `100 x (1 - distance)` scaled to 0..1.
    """
    if not neighbours:
        return Call(phenotype=None, score=0.0, confidence="low", scheme=SCHEME)
    nearest = neighbours[0]
    score = round(nearest.identity_pct / 100.0, 4)
    if nearest.distance > stage.max_distance or nearest.coverage_pct / 100.0 < stage.min_shared:
        return Call(phenotype=nearest.label, score=score, confidence="low", scheme=SCHEME)
    tied = [
        neighbour.label
        for neighbour in neighbours
        if neighbour.distance - nearest.distance <= stage.margin
    ]
    if len(tied) > 1:
        return Call(phenotype=" or ".join(tied), score=score, confidence="low", scheme=SCHEME)
    confidence = "high" if nearest.distance <= stage.strong_distance else "medium"
    return Call(phenotype=nearest.label, score=score, confidence=confidence, scheme=SCHEME)


def mash_calls(
    library: SketchLibrary,
    stage: CompositeStage,
    paths: list[Path],
    *,
    jobs: int,
    threads: int = 1,
) -> dict[str, Call]:
    """Designate every file from its nearest labels in the library.

    One `mash dist` per genome; with ``jobs`` the runs overlap in threads —
    the work is a subprocess, so nothing large is shared or forked.
    """

    def one(path: Path) -> tuple[str, Call]:
        neighbours = screen_neighbours(library, path, top=LABELS_EXAMINED, threads=threads)
        return str(path), mash_call(neighbours, stage)

    if jobs <= 1 or len(paths) <= 1:
        results = [one(path) for path in paths]
    else:
        with ThreadPoolExecutor(max_workers=min(jobs, len(paths))) as executor:
            results = list(executor.map(one, paths))
    return dict(results)


__all__ = ["LABELS_EXAMINED", "SCHEME", "mash_call", "mash_calls"]
