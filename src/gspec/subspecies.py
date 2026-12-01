"""Salmonella subspecies identification from differential k-mer signatures.

Subspecies is a whole-genome property: the antigen panel cannot decide it.
SISTR uses cgMLST and SeqSero2/SalmID uses clade-specific k-mers; gspec follows
the latter with differential k-mer sets derived from public-domain NCBI
references (``scripts/salmonella/build_subspecies_kmers.py``). A query genome is
classified by the highest recovery fraction — the share of one subspecies'
differential k-mers it carries.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from gspec.errors import DatabaseError

SUBSPECIES_FILENAME = "subspecies_kmers.json"

#: The six S. enterica subspecies, with their Kauffmann-White roman numerals.
SUBSPECIES = (
    ("enterica", "I"),
    ("salamae", "II"),
    ("arizonae", "IIIa"),
    ("diarizonae", "IIIb"),
    ("houtenae", "IV"),
    ("indica", "VI"),
)


@dataclass(frozen=True)
class SubspeciesScore:
    """One subspecies' evidence for a query genome.

    ``recovery`` is the share of the subspecies' differential k-mers the query
    carries; ``matched`` is that count; ``share`` is the fraction of ALL
    matched signature k-mers belonging to this subspecies — the purity figure
    the screen table's synthetic row shows, stable under the scanner's early
    stop (which truncates ``recovery`` to a lower bound but not ``share``).
    """

    name: str
    numeral: str
    recovery: float
    matched: int = 0
    share: float = 0.0


def load_subspecies_signatures(path: Path) -> tuple[int, dict[str, frozenset[int]]]:
    """``(k, {subspecies: canonical k-mer codes})`` from a signature document.

    Cached on ``(path, mtime, size)``: the document is ~1.6 MB of hex codes and
    a batch screen asks for it once per genome, so re-parsing it per input file
    cost ~0.15 s of GIL-serialized time on every genome.
    """
    stat = path.stat()
    return _cached_signatures(str(path), stat.st_mtime_ns, stat.st_size)


@lru_cache(maxsize=8)
def _cached_signatures(
    path: str, mtime_ns: int, size: int
) -> tuple[int, dict[str, frozenset[int]]]:
    """Parse the signature document (cache key carries the freshness stamps)."""
    document = json.loads(Path(path).read_text(encoding="utf-8"))
    if document.get("schema") != "gspec.subspecies_kmers/1":
        raise DatabaseError(
            f"{path}: unsupported subspecies signature schema {document.get('schema')!r}",
            code="SUBSPECIES_MALFORMED",
            context={"file": str(path)},
        )
    k = int(document["k"])
    signatures = {
        name: frozenset(int(code, 16) for code in payload["kmers_hex"])
        for name, payload in document["subspecies"].items()
    }
    for name, _ in SUBSPECIES:
        if name not in signatures:
            raise DatabaseError(
                f"{path}: missing subspecies {name!r}",
                code="SUBSPECIES_MALFORMED",
                context={"file": str(path)},
            )
    return k, signatures


def classify_kmers(query: set[int], signatures: dict[str, frozenset[int]]) -> list[SubspeciesScore]:
    """Recovery fraction per subspecies, best first."""
    numeral = dict(SUBSPECIES)
    counts = {name: len(codes & query) for name, codes in signatures.items()}
    total = sum(counts.values())
    scored = [
        SubspeciesScore(
            name=name,
            numeral=numeral[name],
            recovery=counts[name] / len(codes) if codes else 0.0,
            matched=counts[name],
            share=counts[name] / total if total else 0.0,
        )
        for name, codes in signatures.items()
    ]
    return sorted(scored, key=lambda item: item.recovery, reverse=True)


#: Stop scanning once this many signature k-mers have matched in total —
#: enough for a confident classification without finishing the genome
#: (10,000 per subspecies; the sets are differential, so 1,500 matches with
#: a clear leader settles any realistic call). Recovery stays a lower bound;
#: the reported match share is stable under this stop.
SUBSPECIES_EARLY_STOP = 1500
#: ... and earlier once this many have matched and one subspecies holds at
#: least ``SUBSPECIES_EARLY_SHARE`` of them: a genome of the subspecies the
#: signatures were cut for (an `enterica` genome, nearly every genome there is)
#: hits its own set alone, so the leader is settled from the first matches and
#: the scan stops after ~200 (~100 kb); a genome with mixed signal — the
#: non-enterica subspecieses cross-react a little — keeps scanning to the stop
#: above. Measured on the 93 non-enterica and 60 enterica labelled RefSeq
#: genomes: the call is the 1,500-stop call on every one of them.
SUBSPECIES_EARLY_MIN = 200
SUBSPECIES_EARLY_SHARE = 0.90

#: Skip contigs shorter than this — they carry at most a handful of the
#: 31-mer signatures but cost the same per-character scan.
SUBSPECIES_MIN_CONTIG = 5000


def _settled(counts: Mapping[str, int]) -> bool:
    """Has the scan seen enough to stop: the hard stop reached, or the earlier
    stop — enough matches with one subspecies clearly in the lead."""
    total = sum(counts.values())
    if total >= SUBSPECIES_EARLY_STOP:
        return True
    return total >= SUBSPECIES_EARLY_MIN and max(counts.values()) >= SUBSPECIES_EARLY_SHARE * total


def classify_fasta(
    fasta: Path, signatures: dict[str, frozenset[int]], k: int
) -> list[SubspeciesScore]:
    """Classify one assembly FASTA against the signature sets.

    Three optimizations keep this fast (measured 6.5 s → < 1 s → ~10 ms for
    an `enterica` genome on a 4.8 Mb assembly): the union of all signature
    k-mers (~60 K entries) serves as a membership filter during an inlined
    rolling hash, the scan stops early once enough matches accumulate for a
    confident call (:func:`_settled`), and contigs shorter than
    ``SUBSPECIES_MIN_CONTIG`` are skipped — they carry at most a few 31-mer
    signatures but cost the same character-level pass.
    """
    from gspec.cluster.kmerdb import BASE_INDEX
    from gspec.fasta import open_text

    union = frozenset(code for codes in signatures.values() for code in codes)
    matched: set[int] = set()

    mask = (1 << (2 * k)) - 1
    top = 2 * (k - 1)

    # Read contigs, keep only the long ones, sort by length descending so
    # the early-stop threshold is reached after scanning the least sequence.
    contigs: list[str] = []
    chunks: list[str] = []
    with open_text(fasta) as handle:
        for line in handle:
            if line.startswith(">"):
                if chunks:
                    seq = "".join(chunks).upper()
                    if len(seq) >= SUBSPECIES_MIN_CONTIG:
                        contigs.append(seq)
                    chunks.clear()
            else:
                chunks.append(line.strip())
        if chunks:
            seq = "".join(chunks).upper()
            if len(seq) >= SUBSPECIES_MIN_CONTIG:
                contigs.append(seq)
    contigs.sort(key=len, reverse=True)

    # matched k-mers per subspecies, kept as the scan goes so the stop rule can
    # see the leader's share (the sets are disjoint: one owner per k-mer)
    counts: dict[str, int] = dict.fromkeys(signatures, 0)
    settled = False
    base_index = BASE_INDEX
    for seq in contigs:
        fwd = rev = seen = 0
        for char in seq:
            code = base_index.get(char)
            if code is None:
                fwd = rev = seen = 0
                continue
            fwd = ((fwd << 2) | code) & mask
            rev = (rev >> 2) | (3 - code) << top
            seen += 1
            if seen >= k:
                canonical = fwd if fwd <= rev else rev
                # a k-mer seen twice (a repeat) counts once, as the set did
                if canonical in union and canonical not in matched:
                    matched.add(canonical)
                    for name, codes in signatures.items():
                        if canonical in codes:
                            counts[name] += 1
                            break
                    if _settled(counts):
                        settled = True
                        break
        if settled:
            break

    numeral = dict(SUBSPECIES)
    total = sum(counts.values())
    scored = [
        SubspeciesScore(
            name=name,
            numeral=numeral[name],
            recovery=counts[name] / len(codes) if codes else 0.0,
            matched=counts[name],
            share=counts[name] / total if total else 0.0,
        )
        for name, codes in signatures.items()
    ]
    return sorted(scored, key=lambda item: item.recovery, reverse=True)


__all__ = [
    "SUBSPECIES",
    "SUBSPECIES_FILENAME",
    "SubspeciesScore",
    "classify_fasta",
    "classify_kmers",
    "load_subspecies_signatures",
]
