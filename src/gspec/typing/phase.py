"""Phase-affinity annotation for table inputs.

A screen TSV is the frozen 15-column abricate surface, so it cannot carry the
anchored allele-sketch score or the phase affinity (``fliC`` vs ``fljB``)
that a screen JSON document can. `gspec typing` therefore re-derives the phase
affinity from the genome and the database's allele sketches when the table
does not provide it. This keeps the existing TSV workflow working without
changing the public table format, and lets ``_separate_phases`` use the same
head/tail evidence the JSON path already carries.

The computation is the screen stage's own: take the 150 bp at each end of the
hit window, count canonical k-mers, and score containment against every
reference allele of the same family. Only H1/H2 calls need it; other families
are left untouched. A missing/unreadable genome simply leaves the calls
unannotated (the phase guard then falls back to its pre-existing behaviour).
"""

from pathlib import Path

from gspec.align.sketch import allele_sketches, end_kmers, phase_affinity
from gspec.cluster.core import GeneCall
from gspec.db.core import Database
from gspec.fasta import iter_fasta
from gspec.typing.input import FileGeneCalls

_PHASE_PREFIXES = ("h1_", "h2_")


def _needs_phase(call: GeneCall) -> bool:
    return call.phase_pct is None and call.gene_id.startswith(_PHASE_PREFIXES)


def annotate_phase_calls(entry: FileGeneCalls, database: Database) -> FileGeneCalls:
    """Attach ``phase_pct`` to H1/H2 calls that arrived without it.

    A table row carries the locus (contig/start/end) but not the phase score;
    the genome and the database's ``.full.u64`` sketches are still available at
    typing time. Cache by window+family because one physical locus produces
    hundreds of near-identical allele rows.
    """
    if not any(_needs_phase(call) for call in entry.calls.values()):
        return entry
    index = allele_sketches(database.path)
    if index is None or entry.file in {"-", ""}:
        return entry
    genome = Path(entry.file)
    if not genome.is_file():
        return entry
    try:
        contigs = {
            record.id.split()[0]: record.sequence for record in iter_fasta(genome)
        }
    except OSError:
        return entry
    cache: dict[tuple[str, int, int, str], float | None] = {}
    calls: dict[str, GeneCall] = {}
    for gene, call in entry.calls.items():
        if not _needs_phase(call) or call.contig is None:
            calls[gene] = call
            continue
        family = gene.partition("_")[0]
        sketches = index.of(family)
        if not sketches:
            calls[gene] = call
            continue
        key = (call.contig, call.start, call.end, family)
        if key not in cache:
            ends = end_kmers(contigs, call.contig, call.start, call.end, index.k)
            affinity = phase_affinity(ends, sketches)
            cache[key] = None if affinity is None else 100.0 * affinity
        phase = cache[key]
        calls[gene] = call if phase is None else call.model_copy(update={"phase_pct": phase})
    return entry.model_copy(update={"calls": calls})


__all__ = ["annotate_phase_calls"]
