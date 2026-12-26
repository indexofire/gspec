"""Anchored allele sketches: which reference allele sits in THIS window?

Antigen panels are full of near-identical references, and a BLAST HSP cannot
always tell them apart: gapped extension and partial coverage move an
identity x coverage score by more than the true difference between two alleles
(measured on real genomes: `fljB` `1,6` lost to `1,7`, `fliC` `e,h` lost to
`e,n,x`). Counting k-mers only inside the window the alignment already found asks
a cleaner question — "whose k-mers are here" — and it separated near-ties that
alignment could not (78.7 % -> 94.7 % agreement with SISTR's antigen tokens over
94 H1/H2 calls, 60 genomes).

Two shapes were measured and only the anchored one works:

- a whole *genome* against an antigen's k-mer set saturates (a 4.8 Mb query
  against a 1.5 kb set) and degenerates into "which antigen has the biggest
  reference pool" — 53 %, worse than alignment;
- the anchored window against each reference *allele* is the signal.

This module is deliberately free of BLAST types: it takes a window and a set of
allele sketches.
"""

from __future__ import annotations

import struct
import threading
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

from gspec.cluster.kmerdb import count_sequence_kmers, read_kmerdb
from gspec.dbcodec import decode_seqid, is_gspec_header
from gspec.errors import DatabaseError
from gspec.fasta import iter_fasta
from gspec.filecache import Stamp, path_stamp

#: Bases of flanking sequence included either side of the aligned window. The
#: window edges sit on the alignment boundary, which for a partial HSP can fall
#: inside the gene; the padding keeps the k-mers that straddle it.
WINDOW_PAD = 60

#: Bases at each end of a hit's window used to classify its phase. `fliC` and
#: `fljB` share their central region (that is why one gene can score in both
#: families) but differ at the 5' and 3' ends, which is what SeqSero2's head/tail
#: markers exploit.
PHASE_END_BASES = 150

#: How far apart two sketch scores must be before the sketch is allowed to
#: decide a margin tie. 100 % containment of one allele against 95 % of another
#: is a real call; two alleles both at ~100 % are indistinguishable by k-mers.
SKETCH_MARGIN = 0.05

#: Lowest sketch score that names an antigen. Below this the window simply does
#: not carry the allele (a divergent locus, a partial hit, or the wrong family).
MIN_SKETCH = 0.5


@dataclass(frozen=True)
class AlleleSketch:
    """One reference allele's canonical k-mer set."""

    family: str
    antigen: str
    codes: frozenset[int]


def _gene_of(header: str) -> str | None:
    """The decoded ``gene=`` field of a gspec/v1 header (None for other
    formats or malformed headers). Uses the strict codec so percent-escaped
    identifiers decode exactly as they did when the database was built."""
    if is_gspec_header(header):
        try:
            return decode_seqid(header, "").gene
        except DatabaseError:
            return None
    return None


def split_gene(gene: str) -> tuple[str, str]:
    """``h1_e_h__3`` -> ``("h1", "e,h")``.

    Allele suffixes (``__3``) are stripped and the antigen's underscores are the
    table's commas, so the name matches what ``serotype.json`` declares.
    """
    antigen = gene.rsplit("__", 1)[0]
    family, _, name = antigen.partition("_")
    return family, name.replace("_", ",")


@dataclass(frozen=True)
class FamilyMasks:
    """The bitmask layer over one family's sketches: the fast scoring path.

    Every distinct k-mer code of the family becomes a bit index, and each
    allele becomes a Python big-int mask over that universe, so a
    window-versus-allele containment is one C-level ``&`` plus
    ``int.bit_count`` instead of a set intersection over ~1.5 K hashed probes
    per allele. Real panels have hundreds of alleles per family (``sen_sero``:
    651 ``h1`` alleles over a 60 K-bit universe), and a screen scores dozens of
    windows, which is why the set path measured 1.2 s per genome and this
    layer runs in milliseconds.
    """

    bit_of: dict[int, int]
    entries: tuple[tuple[str, int, int], ...]


def _build_masks(sketches: tuple[AlleleSketch, ...]) -> FamilyMasks:
    """Build one family's bitmask layer (once, with the index)."""
    universe = sorted({code for sketch in sketches for code in sketch.codes})
    bit_of: dict[int, int] = {code: bit for bit, code in enumerate(universe)}
    nbytes = (len(universe) + 7) // 8
    entries: list[tuple[str, int, int]] = []
    for sketch in sketches:
        buf = bytearray(nbytes)
        for code in sketch.codes:
            bit = bit_of[code]
            buf[bit >> 3] |= 1 << (bit & 7)
        entries.append((sketch.antigen, int.from_bytes(buf, "little"), len(sketch.codes)))
    return FamilyMasks(bit_of=bit_of, entries=tuple(entries))


def _to_mask(codes: frozenset[int], masks: FamilyMasks) -> int:
    """A window's (or ends') k-mer set as a bitmask over the family universe."""
    bit_of = masks.bit_of
    buf = bytearray((len(bit_of) + 7) // 8)
    for code in codes:
        bit = bit_of.get(code)
        if bit is not None:
            buf[bit >> 3] |= 1 << (bit & 7)
    return int.from_bytes(buf, "little")


@dataclass(frozen=True)
class SketchIndex:
    """Every reference allele of one database, grouped by antigen family.

    The bitmask layer (``FamilyMasks``) is built with the index rather than
    memoized on the sketches: a content-keyed cache of these tuples is a trap
    under ``--jobs`` — equal-but-distinct index objects make every lookup
    compare hundreds of ``AlleleSketch`` frozensets (~1 M set probes, ~2.5 s
    per genome, GIL-serialized), which is what flattened batch parallelism
    before this field existed.
    """

    k: int
    families: tuple[tuple[str, tuple[AlleleSketch, ...]], ...]
    masks: Mapping[str, FamilyMasks] = field(init=False, compare=False, repr=False)

    def __post_init__(self) -> None:
        object.__setattr__(
            self, "masks", {name: _build_masks(sketches) for name, sketches in self.families}
        )

    def of(self, family: str) -> tuple[AlleleSketch, ...]:
        """The sketches of one family (empty when the family is not a panel)."""
        for name, sketches in self.families:
            if name == family:
                return sketches
        return ()

    def scores(self, family: str, window: frozenset[int]) -> dict[str, float]:
        """``antigen_scores`` over the bitmask layer (identical result)."""
        masks = self.masks.get(family)
        if masks is None or not window:
            return {}
        wmask = _to_mask(window, masks)
        best: dict[str, float] = {}
        for antigen, allele_mask, n_codes in masks.entries:
            shared = (wmask & allele_mask).bit_count()
            if not shared:
                continue
            fraction = shared / n_codes
            if fraction > best.get(antigen, 0.0):
                best[antigen] = fraction
        return best

    def affinity(self, family: str, ends: frozenset[int]) -> float | None:
        """``phase_affinity`` over the bitmask layer (identical result)."""
        masks = self.masks.get(family)
        if masks is None or not ends:
            return None
        emask = _to_mask(ends, masks)
        denom = len(ends)
        return max(
            ((emask & allele_mask).bit_count() / denom for _, allele_mask, _ in masks.entries),
            default=0.0,
        )


#: Guards the index build: a thread pool's first genome used to miss the
#: cache in every worker at once and each build its own copy (GIL-serialized,
#: so ``--jobs 16`` paid 16x the build before any BLAST ran).
_INDEX_LOCK = threading.Lock()


def allele_sketches(db_dir: Path) -> SketchIndex | None:
    """Per-family allele sketches for one database, plus the k they use.

    Built at most once per database per process, under ``_INDEX_LOCK``; the
    lock wraps the cached lookup so late arrivals find the entry instead of
    rebuilding it. The cache is keyed on the sidecar and sequence file stamps
    so a rebuilt database invalidates a long-lived process's copy.
    """
    kmer_stamp = path_stamp(db_dir / "kmer.json")
    if kmer_stamp is None:
        return None
    seq_stamp = path_stamp(db_dir / "sequences")
    with _INDEX_LOCK:
        return _index_uncached(str(db_dir), kmer_stamp, seq_stamp)


@lru_cache(maxsize=8)
def _index_uncached(
    db_dir_str: str, _kmer_stamp: Stamp, _seq_stamp: Stamp | None
) -> SketchIndex | None:
    """Read the packed ``.full.u64`` arrays ``db build --kmerdb`` materializes: one
    entry per reference allele, which is what makes an anchored comparison an
    allele-level question instead of a pool-level one.
    """
    db_dir = Path(db_dir_str)
    document = read_kmerdb(db_dir)
    if document is None:
        return None
    k = document.k
    antigen_of: dict[str, str] = {}
    for record in iter_fasta(db_dir / "sequences"):
        gene = _gene_of(record.id)
        if gene is not None:
            antigen_of[record.id] = gene
    by_family: dict[str, list[AlleleSketch]] = {}
    for path in sorted((db_dir / "kmers").glob("*.full.u64")):
        gene = antigen_of.get(path.name[: -len(".full.u64")])
        if gene is None:
            continue
        raw = path.read_bytes()
        codes = frozenset(struct.unpack(f"<{len(raw) // 8}Q", raw))
        if not codes:
            continue
        family, antigen = split_gene(gene)
        by_family.setdefault(family, []).append(AlleleSketch(family, antigen, codes))
    return SketchIndex(
        k=k, families=tuple((family, tuple(items)) for family, items in by_family.items())
    )


def window_kmers(
    contigs: Mapping[str, str],
    sequence_field: str,
    start: int,
    end: int,
    k: int,
    *,
    pad: int = WINDOW_PAD,
) -> frozenset[int]:
    """The canonical k-mers of a hit's genomic window.

    ``sequence_field`` is the hit's SEQUENCE cell, which union coverage renders as
    a comma-joined contig list (a locus split across contigs), and query
    coordinates are shared by every contig in it.
    """
    codes: set[int] = set()
    for contig in sequence_field.split(","):
        sequence = contigs.get(contig)
        if sequence:
            codes |= count_sequence_kmers(sequence[max(0, start - pad) : end + pad], k)
    return frozenset(codes)


def end_kmers(
    contigs: Mapping[str, str], sequence_field: str, start: int, end: int, k: int
) -> frozenset[int]:
    """The k-mers of a window's two ends, where the phase signal lives."""
    codes: set[int] = set()
    for contig in sequence_field.split(","):
        sequence = contigs.get(contig)
        if not sequence or end - start < 2 * PHASE_END_BASES:
            continue
        head = sequence[max(0, start) : start + PHASE_END_BASES + k]
        tail = sequence[max(0, end - PHASE_END_BASES - k) : end]
        codes |= count_sequence_kmers(head, k)
        codes |= count_sequence_kmers(tail, k)
    return frozenset(codes)


def phase_affinity(ends: frozenset[int], sketches: Iterable[AlleleSketch]) -> float | None:
    """How well a locus' ends look like ANY allele of this family.

    The head and tail of a flagellin gene are conserved *within* a phase and differ
    *between* phases, which is what SeqSero2's head/tail markers exploit — so the
    comparison is family-wide, not antigen-specific. Measured on a real phase
    conflict: one locus' ends matched the `fliC` pool at 0.861 (antigen `k`) and the
    `fljB` pool at 0.742 (`l,v`), a 12-point gap that says phase 1 outright, while a
    same-antigen comparison gave a 5-point gap.
    """
    if not ends:
        return None
    return max(
        (len(ends & sketch.codes) / len(ends) for sketch in sketches),
        default=None,
    )


def antigen_scores(
    window: frozenset[int],
    sketches: Iterable[AlleleSketch],
) -> dict[str, float]:
    """``antigen -> best allele containment`` for one window.

    The score is ``|window ∩ allele| / |allele|`` over the best allele of that
    antigen: an antigen is "present" when one of its alleles is fully covered,
    which is the reads-path definition applied to a locus instead of a read set.
    """
    if not window:
        return {}
    scores: dict[str, float] = {}
    for sketch in sketches:
        shared = len(window & sketch.codes)
        if not shared:
            continue
        fraction = shared / len(sketch.codes)
        if fraction > scores.get(sketch.antigen, 0.0):
            scores[sketch.antigen] = fraction
    return scores


__all__ = [
    "MIN_SKETCH",
    "PHASE_END_BASES",
    "SKETCH_MARGIN",
    "WINDOW_PAD",
    "AlleleSketch",
    "SketchIndex",
    "allele_sketches",
    "antigen_scores",
    "end_kmers",
    "phase_affinity",
    "split_gene",
    "window_kmers",
]
