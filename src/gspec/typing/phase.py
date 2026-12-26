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

Only a **contested** locus is worth the genome: a stretch of one contig that
carries hits of both phase families is the only thing the phase guard can have
an opinion about. A table gspec's own screen produced has none — every block is
assigned to its gene before the table is written (``gspec.align.loci``) — so a
300-genome table types in the same 2.6 s as before; a table from another tool,
or an older one, still gets the ends evidence where it matters. (Annotating
every H hit instead cost 0.26 s per genome and changed no call.)
"""

from collections.abc import Mapping
from pathlib import Path

from gspec.align.sketch import allele_sketches, end_kmers, phase_affinity
from gspec.cluster.core import GeneCall
from gspec.db.core import Database
from gspec.fasta import contigs_from_fasta_text
from gspec.tables import STDIN_LABEL
from gspec.typing.input import FileGeneCalls

_PHASE_PREFIXES = ("h1_", "h2_")
#: The antigen families whose genes are the two flagellin phases.
_PHASE_FAMILIES = frozenset({"h1", "h2"})


def _needs_phase(call: GeneCall) -> bool:
    return call.phase_pct is None and call.gene_id.startswith(_PHASE_PREFIXES)


def _contested(calls: Mapping[str, GeneCall]) -> frozenset[str]:
    """The phase-family calls on a contig where the two families overlap.

    Only hits of both families on one stretch of DNA are something the phase
    guard can decide about, and the only ones worth reading the genome for. The
    sweep is by start with each family's furthest end so far; once a contig has
    one cross-family overlap every phase call on it is taken (a locus carries
    hundreds of near-identical allele rows, and they all want the same ends).
    """
    by_contig: dict[str, list[tuple[int, int, str, str]]] = {}
    for gene, call in calls.items():
        family = gene.partition("_")[0]
        if call.contig is not None and family in _PHASE_FAMILIES:
            by_contig.setdefault(call.contig, []).append((call.start, call.end, gene, family))
    contested: set[str] = set()
    for intervals in by_contig.values():
        intervals.sort()
        furthest: dict[str, int] = {}
        for start, end, _gene, family in intervals:
            if any(start <= limit for other, limit in furthest.items() if other != family):
                contested.update(gene for _s, _e, gene, _f in intervals)
                break
            furthest[family] = max(furthest.get(family, 0), end)
    return frozenset(contested)


def annotate_phase_calls(entry: FileGeneCalls, database: Database) -> FileGeneCalls:
    """Attach ``phase_pct`` to the contested H1/H2 calls that arrived without it.

    A table row carries the locus (contig/start/end) but not the phase score;
    the genome and the database's ``.full.u64`` sketches are still available at
    typing time. Only calls at a locus both phase families hit are annotated
    (``_contested``), and the genome is not even looked for without one.
    """
    contested = _contested(entry.calls)
    if not contested or not any(_needs_phase(entry.calls[gene]) for gene in contested):
        return entry
    index = allele_sketches(database.path)
    if index is None or entry.file == STDIN_LABEL:
        return entry
    genome = Path(entry.file)
    if not genome.is_file():
        return entry
    from gspec.align.blast import normalize_query
    from gspec.errors import InputError

    try:
        fasta_text, _fmt = normalize_query(genome)
        contigs = contigs_from_fasta_text(fasta_text)
    except (OSError, InputError):
        return entry
    cache: dict[tuple[str, int, int, str], float | None] = {}
    calls: dict[str, GeneCall] = {}
    for gene, call in entry.calls.items():
        if gene not in contested or not _needs_phase(call) or call.contig is None:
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
