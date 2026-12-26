"""Which physical gene a BLAST block lies on, decided before a reference's union is summed.

Every flagellin reference matches both flagellin genes over their conserved ends, so a
reference's union freely sums a piece of ``fliC`` and a piece of ``fljB`` into one
"100 % covered" hit (measured on a Typhimurium genome: an ``i`` reference read 100 %
coverage at 99.29 % identity from two pieces of each gene; asked to separate the phases
afterwards, the typing engine gave the real ``1,2`` gene up and typed the strain Tsevie).
By then the engine sees only the frozen 15 columns, where a cross-reaction and a gene the
assembly broke are the same identity over the same coverage. The place that still knows is
here: a block is a piece of one contig, and a piece of one contig is a piece of one gene.

The assignment works on genomic segments, not on references:

* a segment is a set of blocks on one contig whose query intervals overlap, from any
  reference of either phase — one stretch of DNA, whatever aligns to it; two genes that
  merely sit next to each other on a contig are two segments;
* each phase's best reference on a segment is the one that explains the most of it: the
  largest aligned length, then identity, then an antigen that occurs in that phase only;
* the segment goes to the phase that explains more. When both explain it equally (a piece
  made of conserved end only), identity settles it when the two matches are
  ``MISMATCH_DECISIVE`` mismatches apart, then an antigen exclusive to one phase, then any
  one-mismatch difference. A piece neither phase separates is an end the two genes share
  (their conserved ends are identical): every phase reference keeps it. A gene-sized
  segment neither phase separates is a gene without a phase, and is assigned below.

Two axioms, read from the typing document's own formula table rather than chosen, complete
the assignment:

* an antigen occurs in phase 1 only, in phase 2 only, or in either, and a reference may
  only name its antigen in a phase the antigen occurs in. A reference that may not name
  the phase of the pool it was filed under takes no part at all: SISTR's ``fljB`` pool
  holds 46 of them, labelled ``l,v``, ``l,z13`` and ``l,z28``, which no serovar has in
  phase 2 (and those labels are noisy — some of the sequences match ``fljB`` pieces at
  100 %), which is why the table, not the label, decides;
* each phase has one gene, so a phase without one takes whichever segment is left: the
  weaker of two copies the other phase holds (a flagellin allele missing from the panel
  matches both phases about equally well), or a gene-sized segment neither phase could
  claim (both pools hold a 100 % match for it, as with ``z39`` in subspecies II).

References outside the phase families are returned untouched; every phase reference keeps
only the blocks on its own phase's segments.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path
from typing import TYPE_CHECKING, Literal

from gspec.dbcodec import decode_seqid
from gspec.filecache import Stamp, path_stamp
from gspec.typing.serotype_models import SEROTYPE_FILENAME, SerotypeDocumentV2, load_serotype

if TYPE_CHECKING:  # `blast` imports this module for the union fold; the alias is lazy
    from gspec.align.blast import BlastRow

type Block = tuple[BlastRow, int, int]
type Phase = Literal["h1", "h2"]
type Assigner = Callable[[Mapping[str, list[Block]]], Mapping[str, list[Block]]]
#: One block on a segment, with the phase its reference may name and that reference's gene.
type Placed = tuple[Phase, str, Block]

#: The two flagellin phases — the panel's family keys.
PHASES: tuple[Phase, Phase] = ("h1", "h2")

#: Two explained lengths this close are the same evidence.
LENGTH_TIE_BP = 30
LENGTH_TIE_FRAC = 0.1

#: How many mismatches apart two matches must be before identity alone settles a piece that
#: both phases explain equally. One or two are sequencing noise, and there the phase an
#: antigen is exclusive to is the better guide; with no exclusive antigen on either side, the
#: sign of a one-mismatch difference is all there is.
MISMATCH_DECISIVE = 3
MISMATCH_TIE = 1

#: Two segments of one phase that share this much of the shorter one's reference interval
#: show the same part of the gene twice — a second copy, not another piece of one gene —
#: provided the second explains at least ``COPY_SHARE`` of what the first does (measured on
#: an Enteritidis genome: a 271 bp piece nested in the gene's interval must not pass for a
#: second copy of the gene and hand the real one to the other phase).
COPY_OVERLAP = 0.3
COPY_SHARE = 0.5

#: An antigen-specific match this identical means the panel holds the gene's own allele.
CONFIDENT_IDENTITY = 98.0


def _norm(name: str) -> str:
    """An antigen name as the formula table and the antigen entries both spell it."""
    return re.sub(r"[\[\]]", "", name.strip()).lower()


@dataclass(frozen=True)
class PhasePanel:
    """The phase table of a typing document: which family and antigen every reference
    carries, and in which phases the antigen occurs."""

    family_of: Mapping[str, str]
    antigen_of: Mapping[str, str]
    phases_of: Mapping[str, frozenset[Phase]]

    @classmethod
    def of(cls, document: SerotypeDocumentV2) -> PhasePanel | None:
        """``None`` for a document that does not declare both phase families."""
        if not set(PHASES) <= {family.key for family in document.antigens}:
            return None
        families = [family for family in document.antigens if family.key in PHASES]
        family_of = {
            gene: family.key
            for family in families
            for entry in family.entries
            for gene in entry.genes
        }
        antigen_of = {
            gene: _norm(entry.name)
            for family in families
            for entry in family.entries
            for gene in entry.genes
        }
        allowed: dict[str, set[Phase]] = {}
        for row in document.formulas:
            columns: tuple[tuple[Phase, str], ...] = (("h1", row.h1), ("h2", row.h2))
            for phase, antigen in columns:
                if _norm(antigen):
                    allowed.setdefault(_norm(antigen), set()).add(phase)
        return cls(
            family_of, antigen_of, {name: frozenset(phases) for name, phases in allowed.items()}
        )

    def namable_phase(self, gene: str, family: Phase) -> Phase | None:
        """The phase a phase-family reference may name: its family's own, unless the
        reference's antigen never occurs in that phase — then ``None``, because the
        reference can never name it."""
        phases = self.phases_of.get(self.antigen_of.get(gene, ""))
        if phases is None or family in phases:
            return family
        return None

    def exclusive(self, gene: str) -> Phase | None:
        """The one phase ``gene``'s antigen occurs in, when it occurs in one only."""
        phases = self.phases_of.get(self.antigen_of.get(gene, ""))
        if phases is not None and len(phases) == 1:
            return next(iter(phases))
        return None


@dataclass(frozen=True)
class Evidence:
    """One phase's best reference on a segment."""

    phase: Phase
    length: float
    identity: float
    gene: str
    blocks: list[Block]
    #: Whether the reference's midpoint lies in what the segment matches: a segment that
    #: covers the middle is a copy of the gene, not an end of one.
    covers_middle: bool


@dataclass
class Segment:
    """A run of overlapping blocks on one contig, from any reference of either phase."""

    items: list[Placed] = field(default_factory=list)
    evidence: dict[Phase, Evidence] = field(default_factory=dict)
    owner: Phase | None = None
    #: 2 = an antigen exclusive to the phase, matched near-identically; 1 = every other
    #: verdict; 0 = neither phase separated the piece.
    tier: int = 0
    #: An end piece that neither phase separates: consistent with both genes, so every
    #: phase reference keeps it (a gene-sized segment is assigned instead, below).
    shared: bool = False


@dataclass(frozen=True)
class PhaseAssigner:
    """Assign every flagellin block to the phase of the gene it lies on."""

    panel: PhasePanel
    default_db: str

    def segments(self, groups: Mapping[str, list[Block]]) -> list[Segment]:
        """The judged genomic segments of one genome's blocks."""
        placed: dict[str, list[Placed]] = {}
        for seqid, blocks in groups.items():
            gene = decode_seqid(seqid, self.default_db).gene
            family = self.panel.family_of.get(gene)
            if family is None or family not in PHASES:
                continue
            phase = self.panel.namable_phase(gene, family)
            if phase in PHASES:
                for block in blocks:
                    placed.setdefault(block[0].qseqid, []).append((phase, gene, block))
        return _reallocate(_judge(_segment(placed), self.panel))

    def __call__(self, groups: Mapping[str, list[Block]]) -> dict[str, list[Block]]:
        own: dict[str, dict[Phase, list[Block]]] = {}
        for segment in self.segments(groups):
            targets: tuple[Phase, ...]
            if segment.owner is not None:
                targets = (segment.owner,)
            elif segment.shared:
                targets = PHASES
            else:
                continue
            for _phase, _gene, block in segment.items:
                bucket = own.setdefault(block[0].sseqid, {})
                for target in targets:
                    bucket.setdefault(target, []).append(block)
        kept: dict[str, list[Block]] = {}
        for seqid, blocks in groups.items():
            gene = decode_seqid(seqid, self.default_db).gene
            family = self.panel.family_of.get(gene)
            if family is None or family not in PHASES:
                kept[seqid] = list(blocks)  # not a phase reference: every block counts
                continue
            phase = self.panel.namable_phase(gene, family)
            if phase is None:
                kept[seqid] = []  # can never name its phase: not a candidate at all
            else:
                kept[seqid] = own.get(seqid, {}).get(phase, [])
        return kept


def _segment(placed: Mapping[str, list[Placed]]) -> list[Segment]:
    """The genomic segments of every contig: the runs of blocks whose query intervals
    overlap. A block that starts past everything seen so far begins a new segment, so a
    block nested in another one stays in its segment and an adjoining gene starts its own."""
    segments: list[Segment] = []
    for items in placed.values():
        items.sort(key=lambda item: (item[2][0].qstart, item[2][0].qend))
        current: Segment | None = None
        reach = -1
        for item in items:
            if current is None or item[2][0].qstart > reach:
                current = Segment()
                segments.append(current)
            current.items.append(item)
            reach = max(reach, item[2][0].qend)
    return segments


def _explain(segment: Segment, panel: PhasePanel) -> None:
    """Record each phase's best reference on the segment: the one that explains the most
    of it (aligned length, then identity, then an antigen exclusive to that phase)."""
    length_of: dict[tuple[Phase, str], float] = {}
    weighted_of: dict[tuple[Phase, str], float] = {}
    blocks_of: dict[tuple[Phase, str], list[Block]] = {}
    genes: dict[tuple[Phase, str], str] = {}
    for phase, gene, block in segment.items:
        key = (phase, block[0].sseqid)
        row = block[0]
        aligned = row.length - row.gaps
        length_of[key] = length_of.get(key, 0.0) + aligned
        weighted_of[key] = weighted_of.get(key, 0.0) + aligned * row.pident
        blocks_of.setdefault(key, []).append(block)
        genes[key] = gene
    best: dict[Phase, tuple[tuple[float, float, bool], Evidence]] = {}
    for key, length in length_of.items():
        phase, _seqid = key
        blocks = blocks_of[key]
        slen = blocks[0][0].slen
        evidence = Evidence(
            phase=phase,
            length=length,
            identity=weighted_of[key] / length,
            gene=genes[key],
            blocks=blocks,
            covers_middle=any(min(s, e) <= slen / 2 <= max(s, e) for _, s, e in blocks),
        )
        rank = (length, evidence.identity, panel.exclusive(genes[key]) == phase)
        if phase not in best or rank > best[phase][0]:
            best[phase] = (rank, evidence)
    segment.evidence = {phase: evidence for phase, (_rank, evidence) in best.items()}


def _mismatches(evidence: Evidence) -> int:
    return round((100.0 - evidence.identity) / 100.0 * evidence.length)


def _tier(evidence: Evidence, panel: PhasePanel) -> int:
    if panel.exclusive(evidence.gene) == evidence.phase and evidence.identity >= CONFIDENT_IDENTITY:
        return 2
    return 1


def _own(segment: Segment, winner: Evidence, panel: PhasePanel) -> None:
    segment.owner = winner.phase
    segment.tier = _tier(winner, panel)


def _judge(segments: list[Segment], panel: PhasePanel) -> list[Segment]:
    """Give every segment its tentative owner and tier (the axioms about one gene per
    phase are applied afterwards, in ``_reallocate``)."""
    for segment in segments:
        _explain(segment, panel)
        first, second = segment.evidence.get("h1"), segment.evidence.get("h2")
        if first is None or second is None:
            only = first or second
            if only is not None:
                _own(segment, only, panel)
                if panel.exclusive(only.gene) is None and only.identity >= CONFIDENT_IDENTITY:
                    segment.tier = (
                        2  # a near-identical match on its own is as good as an exclusive one
                    )
            continue
        longer, shorter = (first, second) if first.length >= second.length else (second, first)
        if longer.length - shorter.length > max(LENGTH_TIE_BP, LENGTH_TIE_FRAC * longer.length):
            _own(segment, longer, panel)
            continue
        near, far = sorted((_mismatches(first), _mismatches(second)))
        if far - near >= MISMATCH_DECISIVE:
            _own(segment, first if first.identity > second.identity else second, panel)
            continue
        exclusive_first, exclusive_second = (
            panel.exclusive(first.gene),
            panel.exclusive(second.gene),
        )
        if (exclusive_first == "h1") != (exclusive_second == "h2"):
            _own(segment, first if exclusive_first == "h1" else second, panel)
            continue
        if far - near >= MISMATCH_TIE:
            segment.owner = first.phase if first.identity > second.identity else second.phase
            segment.tier = 1
            continue
        segment.owner, segment.tier = None, 0
        # An end piece both genes share (their conserved ends are identical) is evidence
        # for whichever gene it belongs to and misleading for neither: keep it for both.
        segment.shared = not any(e.covers_middle for e in segment.evidence.values())
    return segments


def _overlap(keep: Segment, other: Segment, phase: Phase) -> float:
    """How much of the shorter reference interval two segments of one phase share."""
    low = min(s for _, s, _ in keep.evidence[phase].blocks)
    high = max(e for _, _, e in keep.evidence[phase].blocks)
    spans = [(s, e) for _, s, e in other.evidence[phase].blocks]
    shared = sum(max(0, min(e, high) - max(s, low) + 1) for s, e in spans)
    width = min(high - low + 1, max(e - s + 1 for s, e in spans))
    return shared / width if width else 0.0


def _strongest_first(copies: list[Segment], phase: Phase) -> list[Segment]:
    """Copies of one phase's gene, the one that explains the most of it first (a nested
    fragment never outranks the gene however identical it is), then by how sure the
    phase is, then by identity."""
    return sorted(
        copies,
        key=lambda s: (s.evidence[phase].length, s.tier, s.evidence[phase].identity),
        reverse=True,
    )


def _reallocate(segments: list[Segment]) -> list[Segment]:
    """One gene per phase: a phase without one takes whichever segment is left."""
    swaps: tuple[tuple[Phase, Phase], tuple[Phase, Phase]] = (("h2", "h1"), ("h1", "h2"))
    for have, lack in swaps:
        if any(segment.owner == lack for segment in segments):
            continue
        copies = _strongest_first(
            [
                s
                for s in segments
                if s.owner == have and have in s.evidence and s.evidence[have].covers_middle
            ],
            have,
        )
        for weaker in copies[1:] if copies else ():
            if (
                weaker.evidence[have].length >= COPY_SHARE * copies[0].evidence[have].length
                and _overlap(copies[0], weaker, have) >= COPY_OVERLAP
            ):
                weaker.owner, weaker.tier = lack, 1
        if any(segment.owner == lack for segment in segments):
            continue
        for segment in segments:
            if segment.owner is None and any(e.covers_middle for e in segment.evidence.values()):
                segment.owner, segment.tier = lack, 1
    return segments


@cache
def _assigner(db_dir: Path, default_db: str, _stamp: Stamp | None) -> Assigner | None:
    document = load_serotype(db_dir)
    if not isinstance(document, SerotypeDocumentV2):
        return None
    panel = PhasePanel.of(document)
    return None if panel is None else PhaseAssigner(panel, default_db)


def phase_assigner(db_dir: Path, default_db: str) -> Assigner | None:
    """The assigner for the typing document beside a database, or ``None`` when the
    database has none that declares both phase families."""
    stamp = path_stamp(db_dir / SEROTYPE_FILENAME)
    return _assigner(db_dir, default_db, stamp)


__all__ = [
    "PHASES",
    "Assigner",
    "Block",
    "PhaseAssigner",
    "PhasePanel",
    "phase_assigner",
]
