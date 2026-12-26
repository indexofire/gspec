"""Salmonella subspecies identification from differential k-mer signatures.

Subspecies is a whole-genome property: the antigen panel cannot decide it.
SISTR uses cgMLST and SeqSero2/SalmID uses clade-specific k-mers; gspec follows
the latter with differential k-mer sets derived from public-domain NCBI
references (``scripts/salmonella/build_subspecies_kmers.py``). A query genome is
classified by the highest recovery fraction — the share of one subspecies'
differential k-mers it carries.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from gspec.errors import DatabaseError
from gspec.filecache import path_stamp
from gspec.jsonio import read_json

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
    stamp = path_stamp(path)
    if stamp is None:
        raise DatabaseError(
            f"{path}: subspecies signature sidecar is missing or unreadable",
            code="SUBSPECIES_MALFORMED",
            context={"file": str(path)},
        )
    return _cached_signatures(*stamp)


class _SubspeciesEntry(BaseModel, frozen=True):
    n: int = Field(default=0, ge=0)
    kmers_hex: tuple[str, ...]


class _SubspeciesDocument(BaseModel, frozen=True):
    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.subspecies_kmers/1"] = Field(
        default="gspec.subspecies_kmers/1", alias="schema"
    )
    k: int = Field(ge=1, le=31)
    subspecies: dict[str, _SubspeciesEntry]


@lru_cache(maxsize=8)
def _cached_signatures(
    path: str, _mtime_ns: int, _size: int, _ctime_ns: int
) -> tuple[int, dict[str, frozenset[int]]]:
    """Parse the signature document (cache key carries the freshness stamps)."""
    document = read_json(
        _SubspeciesDocument,
        Path(path),
        code="SUBSPECIES_MALFORMED",
        noun="subspecies signature document",
    )
    limit = 1 << (2 * document.k)
    signatures: dict[str, frozenset[int]] = {}
    for name, entry in document.subspecies.items():
        try:
            codes = frozenset(int(code, 16) for code in entry.kmers_hex)
        except ValueError as exc:
            raise DatabaseError(
                f"{path}: subspecies {name!r} has a non-hex k-mer code: {exc}",
                code="SUBSPECIES_MALFORMED",
                context={"file": path, "subspecies": name},
            ) from exc
        if any(code < 0 or code >= limit for code in codes):
            raise DatabaseError(
                f"{path}: subspecies {name!r} has a k-mer code out of range for k={document.k}",
                code="SUBSPECIES_MALFORMED",
                context={"file": path, "subspecies": name},
            )
        signatures[name] = codes
    for name, _ in SUBSPECIES:
        if name not in signatures:
            raise DatabaseError(
                f"{path}: missing subspecies {name!r}",
                code="SUBSPECIES_MALFORMED",
                context={"file": path},
            )
    return document.k, signatures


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


def classify_sequences(
    sequences: Iterable[str], signatures: dict[str, frozenset[int]], k: int
) -> list[SubspeciesScore]:
    """Classify raw contig sequences against the signature sets.

    Contigs shorter than ``SUBSPECIES_MIN_CONTIG`` are skipped and the rest
    are scanned longest-first so the early-stop threshold is reached after
    scanning the least sequence.
    """
    from gspec.cluster.kmerdb import BASE_INDEX

    union = frozenset(code for codes in signatures.values() for code in codes)
    matched: set[int] = set()

    mask = (1 << (2 * k)) - 1
    top = 2 * (k - 1)

    contigs = [sequence.upper() for sequence in sequences if len(sequence) >= SUBSPECIES_MIN_CONTIG]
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


def classify_fasta(
    fasta: Path, signatures: dict[str, frozenset[int]], k: int
) -> list[SubspeciesScore]:
    """Classify one assembly FASTA against the signature sets by streaming its
    contigs into :func:`classify_sequences` (the retained metrics and early
    stop are byte-identical to the former in-function scanner)."""
    from gspec.fasta import open_text

    contigs: list[str] = []
    chunks: list[str] = []
    with open_text(fasta) as handle:
        for line in handle:
            if line.startswith(">"):
                if chunks:
                    contigs.append("".join(chunks))
                    chunks.clear()
            else:
                chunks.append(line.strip())
        if chunks:
            contigs.append("".join(chunks))
    return classify_sequences(contigs, signatures, k)


__all__ = [
    "SUBSPECIES",
    "SUBSPECIES_FILENAME",
    "SubspeciesScore",
    "classify_fasta",
    "classify_kmers",
    "classify_sequences",
    "load_subspecies_signatures",
]
