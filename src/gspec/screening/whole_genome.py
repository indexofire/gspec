"""The whole-genome evidence a screen appends beside the gene hits.

Two synthetic hits ride every report of a database that ships the sidecars:
``subspecies_<name>`` from the differential k-mer signatures
(``subspecies_kmers.json``) and one ``mash__<label>`` per neighbour label from
the sketch library (``mash.json`` or ``--mash-library``). Neither is a gene:
they carry verdicts about the genome itself into the 15-column table, where
``gspec typing`` reads them.

They are applied in the worker that screened the genome — thread or process —
so they overlap with the other workers' alignments. (:func:`annotate` is a
module-level function with picklable arguments for that reason.)
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

from gspec.align.mash import (
    DEFAULT_NEIGHBOURS,
    SketchLibrary,
    neighbour_hits,
    screen_neighbours,
)
from gspec.db import core as db
from gspec.fasta import contigs_from_fasta_text
from gspec.report import Hit, Report
from gspec.subspecies import (
    SUBSPECIES_FILENAME,
    classify_fasta,
    classify_sequences,
    load_subspecies_signatures,
)


def annotate_subspecies(
    report: Report,
    database: db.Database,
    *,
    fasta_text: str | None = None,
    contigs: Mapping[str, str] | None = None,
) -> Report:
    """Append a synthetic ``subspecies_*`` hit when the database ships a
    subspecies k-mer signature sidecar (``sen_sero`` does).

    The hit is not a gene: it threads the whole-genome subspecies verdict into
    the screen table, which ``gspec typing`` then folds into a gene call the
    serotype engine reads for the non-enterica ``NUMERAL O:H1:H2`` rendering.
    """
    sidecar = database.path / SUBSPECIES_FILENAME
    if not sidecar.is_file():
        return report
    k, signatures = load_subspecies_signatures(sidecar)
    if contigs is None and fasta_text is not None:
        contigs = contigs_from_fasta_text(fasta_text)
    scored = (
        classify_sequences(contigs.values(), signatures, k)
        if contigs is not None
        else classify_fasta(Path(report.file), signatures, k)
    )
    top = scored[0]
    hit = Hit(
        sequence="*",
        start=1,
        end=1,
        strand="+",
        gene=f"subspecies_{top.name}",
        database=database.name,
        accession="upstream:subspecies",
        product=top.name,
        function="subspecies",
        s_start=1,
        s_end=1,
        s_len=1,
        coverage_map="=",
        gap_openings=0,
        gaps=0,
        identity_pct=100.0,
        # The coverage cell carries the match share (purity), not recovery:
        # the classifier's early stop truncates recovery to a lower bound,
        # while the share is stable — a strong call must not look weak.
        coverage_pct=round(top.share * 100.0, 2),
        aligned_len=1,
    )
    return report.model_copy(update={"hits": (*report.hits, hit)})


def annotate_neighbours(
    report: Report,
    library: SketchLibrary,
    database: db.Database,
    *,
    top: int = DEFAULT_NEIGHBOURS,
    threads: int = 1,
    fasta_text: str | None = None,
) -> Report:
    """Append one synthetic ``mash__<label>`` hit per neighbour label (align/mash.py).

    The hits are not genes: they carry the genome's nearest labelled reference
    genomes into the screen table, where ``gspec typing`` reads them when the
    panel declares ``neighbours`` rules.
    """
    near = screen_neighbours(
        library,
        Path(report.file),
        top=top,
        threads=threads,
        query_text=fasta_text,
    )
    return report.model_copy(update={"hits": (*report.hits, *neighbour_hits(near, database.name))})


def annotate(
    report: Report,
    database: db.Database,
    library: SketchLibrary | None,
    *,
    neighbours: int = DEFAULT_NEIGHBOURS,
    threads: int = 1,
    fasta_text: str | None = None,
) -> Report:
    """The whole-genome evidence beside the gene hits: the subspecies verdict,
    then the mash neighbours when a sketch library is in use.

    ``fasta_text`` is the already-normalized query, so non-FASTA inputs work
    and neither sidecar re-reads the source file.
    """
    contigs = contigs_from_fasta_text(fasta_text) if fasta_text is not None else None
    report = annotate_subspecies(report, database, contigs=contigs)
    if library is not None:
        report = annotate_neighbours(
            report,
            library,
            database,
            top=neighbours,
            threads=threads,
            fasta_text=fasta_text,
        )
    return report


__all__ = [
    "annotate",
    "annotate_neighbours",
    "annotate_subspecies",
]
