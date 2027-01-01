"""Running a ``gspec.composite/1`` document: screen, type, fuse.

The pipeline is a second-stage orchestration over the existing contracts:
each stage screens its database with the same per-database settings
``gspec screen`` uses (``screen.json`` defaults and the ``gspec.screen/2``
coverage model), then designates through the database's own typing document.
Nothing about thresholds or phenotype logic lives here: the pipeline only
decides *which stage's accepted call wins* and keeps every stage's evidence.

Stages that name the same database share its screening and typing per genome,
so a locus database carrying several tier schemes (``tier_a``/``tier_b``/
``tier_c``) is aligned once and typed once; cluster stages honour per-stage
``min_cluster_cov``/``min_gene_cov`` overrides (one locus database, several
gates). A ``kind="mash"`` stage reads a sketch library
(:mod:`gspec.composite.mash`) instead of a database's own screen: it joins the
cascade in document order like any other evidence stage. Per-genome execution
and streaming live in :mod:`gspec.composite.runner`.
"""

from pathlib import Path

from gspec.composite.calls import FileCall
from gspec.composite.models import CompositeDocument
from gspec.composite.runner import accept, apply_conflicts, iter_composite


def run_composite(
    paths: list[Path],
    document: CompositeDocument,
    *,
    datadir: Path | None,
    threads: int = 1,
    jobs: int = 1,
    quiet: bool = True,
    cache_dir: Path | None = None,
) -> list[FileCall]:
    """Run every stage for each file and fuse in stage order (the first accepted
    call wins; every stage's call stays as evidence), returning input-order
    results.

    ``kind="pcr"`` stages run after the database cascade: they refine the
    winning call (override, or bracket a complex type) from the primer products
    that amplified, and their evidence lands next to the database calls.
    ``kind="mash"`` stages read a sketch library instead of a screen table: one
    `mash dist` per genome, and the nearest label joins the cascade like any
    other stage's call.
    """
    del quiet  # kept for API compatibility; the CLI progress bar owns stderr
    return list(
        iter_composite(
            paths,
            document,
            datadir=datadir,
            threads=threads,
            jobs=jobs,
            cache_dir=cache_dir,
        )
    )


__all__ = [
    "FileCall",
    "accept",
    "apply_conflicts",
    "iter_composite",
    "run_composite",
]
