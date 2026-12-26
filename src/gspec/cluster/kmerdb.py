"""gspec.kmerdb/1 — the k-mer substrate for cluster databases.

A cluster database may carry an optional ``kmer.json`` sidecar declaring
k-mer sets over its loci, materialized at build time as sorted arrays of
canonical k-mer codes (little-endian uint64) under ``kmers/``:

    {"schema": "gspec.kmerdb/1",
     "k": 31,
     "sets": {"06A.diff": {"of": "06A", "against": ["06B", "06F", "06G"], "n": 1182}}}

``of`` names the anchor locus; ``against`` the sibling loci whose union is
subtracted. Differential sets (SNP-spanning k-mers unique to one locus
against its family) are the k-mer granularity analogue of ``key_genes`` and
resolve reference pairs that locus-level coverage/identity cannot (a single
SNP moves the identity component by ~0.001 but flips the differential set
from 1.0 to 0.0).

The canonical code is the lexicographically smaller of a k-mer and its
reverse complement, packed two bits per base (A=0, C=1, G=2, T=3) — the
same convention as the gmlst cgMLST prefilter. Counting is a single
streaming pass; query codes are counted once per file and intersected with
each declared set (sets are small: hundreds to a few thousand members).

FASTQ support: ``count_fastq_kmers`` reads Illumina/PacBio/ONT reads
directly — no assembly needed. Per-locus containment (fraction of the
locus's full k-mer set present in the reads) provides the coverage/identity
evidence for the k-mer-only screening path; the mash-style identity
estimate ``containment**(1/k)`` is accurate enough for the family-level
call while ``key_kmers`` delivers SNP-level resolution.
"""

from __future__ import annotations

import struct
from collections.abc import Iterable, Iterator, Mapping
from functools import lru_cache
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, Field

from gspec.errors import DatabaseError
from gspec.filecache import path_stamp
from gspec.jsonio import read_json, read_json_optional

_BASE_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3}
_BASE_CODES = {
    **_BASE_INDEX,
    **{base.lower(): code for base, code in _BASE_INDEX.items()},
}

#: Public read-only view of the two-bit base codes, for hot loops that inline
#: the rolling hash instead of calling ``iter_canonical_kmer_codes``.
BASE_INDEX: Mapping[str, int] = _BASE_INDEX


def iter_canonical_kmer_codes(sequence: str, k: int) -> Iterator[int]:
    """Yield the canonical (min of forward/reverse-complement) two-bit
    packed code for every non-ambiguous k-mer window. Runs with a rolling
    forward code and a rolling reverse code; any N (or other IUPAC letter)
    resets both windows so windows spanning it are skipped."""
    if k <= 0 or k > 31:
        raise ValueError(f"k must be in [1, 31]: got {k}")
    mask = (1 << (2 * k)) - 1
    top = 2 * (k - 1)
    fwd = 0
    rev = 0
    seen = 0
    for char in sequence:
        code = _BASE_CODES.get(char)
        if code is None:
            fwd = rev = seen = 0
            continue
        fwd = ((fwd << 2) | code) & mask
        rev = (rev >> 2) | (3 - code) << top
        seen += 1
        if seen >= k:
            yield fwd if fwd <= rev else rev


def count_sequence_kmers(sequence: str, k: int) -> set[int]:
    """The set of distinct canonical k-mer codes of one sequence."""
    return set(iter_canonical_kmer_codes(sequence, k))


def count_fasta_kmers(path: Path, k: int) -> set[int]:
    """Distinct canonical k-mer codes over every record of a FASTA file."""
    from gspec.fasta import open_text

    codes: set[int] = set()
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if chunks:
                    codes.update(iter_canonical_kmer_codes("".join(chunks), k))
                    chunks.clear()
            else:
                chunks.append(line.strip())
    if chunks:
        codes.update(iter_canonical_kmer_codes("".join(chunks), k))
    return codes


def count_fastq_kmers(*paths: Path, k: int) -> set[int]:
    """Distinct canonical k-mer codes over every read of one or more FASTQ
    files (plain or gzip/bzip2). Sequences are lines 2, 6, 10, ... of each
    4-line record; quality/header lines are skipped."""
    from gspec.fasta import open_text

    codes: set[int] = set()
    for path in paths:
        with open_text(path) as handle:
            for line_no, line in enumerate(handle, start=1):
                if line_no % 4 == 2:
                    codes.update(iter_canonical_kmer_codes(line.strip(), k))
    return codes


# ---------------------------------------------------------------------------
# Identity estimate (mash-style ANI from k-mer containment)
# ---------------------------------------------------------------------------


def containment_to_identity(containment: float, k: int) -> float:
    """Mash-style identity estimate: ``containment**(1/k)`` maps the k-mer
    containment ratio to per-base identity. Accurate to ~0.1% at k=31 for
    divergence <= 5%; below ~0.5 containment the estimate degrades (but the
    family-level call is already wrong there — the floors catch it)."""
    if containment <= 0.0:
        return 0.0
    return 100.0 * containment ** (1.0 / k)


# ---------------------------------------------------------------------------
# k-mer set document + materialization
# ---------------------------------------------------------------------------


class KmerSetSpec(BaseModel, frozen=True):
    """One declared set: the ``of`` locus's k-mers minus the union of the
    ``against`` loci. ``n`` is filled at materialization time."""

    of: str = Field(min_length=1)
    against: tuple[str, ...] = ()
    n: int = Field(default=0, ge=0)


class KmerDbDocument(BaseModel, frozen=True):
    """The ``kmer.json`` sidecar: one k size for every set in the document
    (one k per database keeps counting single-pass)."""

    schema_name: Literal["gspec.kmerdb/1"] = Field(default="gspec.kmerdb/1", alias="schema")
    k: int = Field(ge=1, le=31)
    sets: dict[str, KmerSetSpec] = Field(default_factory=dict)


def read_kmerdb_document(path: Path) -> KmerDbDocument:
    """Read and validate one explicit kmer document (a ``kmer.json`` path or
    committed asset). Malformed JSON/fields are the typed KMERDB_MALFORMED
    database error, never a raw pydantic/JSON parser leak."""
    return read_json(KmerDbDocument, path, code="KMERDB_MALFORMED", noun="kmer sidecar")


def read_kmerdb(db_dir: Path) -> KmerDbDocument | None:
    """Load ``<db_dir>/kmer.json``; None when the database carries no
    k-mer substrate. Cached on the sidecar's freshness stamps."""
    path = db_dir / "kmer.json"
    stamp = path_stamp(path)
    if stamp is None:
        return None
    return _read_kmerdb_cached(*stamp)


@lru_cache(maxsize=32)
def _read_kmerdb_cached(
    path: str, _mtime_ns: int, _size: int, _ctime_ns: int
) -> KmerDbDocument | None:
    return read_json_optional(
        KmerDbDocument, Path(path), code="KMERDB_MALFORMED", noun="kmer sidecar"
    )


def _pack(codes: set[int]) -> bytes:
    return struct.pack(f"<{len(codes)}Q", *sorted(codes))


def materialize_kmer_sets(db_dir: Path, document: KmerDbDocument, sequences: Path) -> None:
    """Compute every declared set from the locus FASTA and write it as a
    sorted little-endian uint64 array under ``kmers/``, plus a full set
    per locus for the reads-mode containment path, updating each spec's
    ``n`` in the stored ``kmer.json``."""
    from gspec.fasta import iter_fasta

    loci: dict[str, str] = {}
    for record in iter_fasta(sequences):
        loci[record.id] = record.sequence.upper()
    stray = sorted(
        {
            name
            for spec in document.sets.values()
            for name in (spec.of, *spec.against)
            if name not in loci
        }
    )
    if stray:
        raise DatabaseError(
            f"kmer sets reference unknown loci: {stray}",
            code="KMERDB_UNKNOWN_LOCUS",
            context={"loci": ", ".join(stray)},
        )
    kmers_dir = db_dir / "kmers"
    kmers_dir.mkdir(parents=True, exist_ok=True)
    cache: dict[str, set[int]] = {}

    def kmers_of(locus_id: str) -> set[int]:
        cached = cache.get(locus_id)
        if cached is None:
            cached = count_sequence_kmers(loci[locus_id], document.k)
            cache[locus_id] = cached
        return cached

    sized: dict[str, KmerSetSpec] = {}
    for name, spec in document.sets.items():
        codes = set(kmers_of(spec.of))
        for other in spec.against:
            codes -= kmers_of(other)
        (kmers_dir / f"{name}.u64").write_bytes(_pack(codes))
        sized[name] = KmerSetSpec(of=spec.of, against=spec.against, n=len(codes))
    for locus_id in loci:
        (kmers_dir / f"{locus_id}.full.u64").write_bytes(_pack(kmers_of(locus_id)))
    updated = KmerDbDocument(k=document.k, sets=sized)
    (db_dir / "kmer.json").write_text(
        updated.model_dump_json(indent=1, by_alias=True), encoding="utf-8"
    )


def load_kmer_set(db_dir: Path, name: str) -> frozenset[int]:
    """Read one materialized set back (differential or ``.full``), cached on
    the array's freshness stamps."""
    path = db_dir / "kmers" / f"{name}.u64"
    stamp = path_stamp(path)
    if stamp is None:
        raise DatabaseError(
            f"kmer set not materialized: {name}",
            code="KMERDB_SET_MISSING",
            context={"set": name},
        )
    return _load_kmer_set_cached(*stamp)


@lru_cache(maxsize=256)
def _load_kmer_set_cached(path: str, _mtime_ns: int, _size: int, _ctime_ns: int) -> frozenset[int]:
    try:
        raw = Path(path).read_bytes()
    except OSError as exc:
        raise DatabaseError(
            f"cannot read kmer set {path}: {exc}",
            code="KMERDB_MALFORMED",
            context={"file": path},
        ) from exc
    if len(raw) % 8:
        raise DatabaseError(
            f"corrupt kmer set {path}: size {len(raw)} is not a multiple of 8 bytes",
            code="KMERDB_MALFORMED",
            context={"file": path, "size": str(len(raw))},
        )
    count = len(raw) // 8
    try:
        return frozenset(struct.unpack(f"<{count}Q", raw))
    except struct.error as exc:
        raise DatabaseError(
            f"corrupt kmer set {path}: {exc}",
            code="KMERDB_MALFORMED",
            context={"file": path},
        ) from exc


def set_hit_fraction(query: set[int], reference: frozenset[int]) -> float:
    """|query ∩ reference| / |reference| — the fraction of the declared
    set the query carries. An empty declared set or empty query scores 0.0."""
    if not query or not reference:
        return 0.0
    smaller, larger = (query, reference) if len(query) <= len(reference) else (reference, query)
    return sum(1 for code in smaller if code in larger) / len(reference)


def set_fractions(query: set[int], db_dir: Path, names: Iterable[str]) -> dict[str, float]:
    """Hit fraction for each named materialized set, loading each set once."""
    return {name: set_hit_fraction(query, load_kmer_set(db_dir, name)) for name in names}


def locus_containment(query: set[int], db_dir: Path, locus_id: str) -> float:
    """Fraction of a locus's full k-mer set present in the query — the
    reads-mode coverage proxy."""
    full = load_kmer_set(db_dir, f"{locus_id}.full")
    return set_hit_fraction(query, full)


__all__ = [
    "BASE_INDEX",
    "KmerDbDocument",
    "KmerSetSpec",
    "containment_to_identity",
    "count_fasta_kmers",
    "count_fastq_kmers",
    "count_sequence_kmers",
    "iter_canonical_kmer_codes",
    "load_kmer_set",
    "locus_containment",
    "materialize_kmer_sets",
    "read_kmerdb",
    "read_kmerdb_document",
    "set_fractions",
    "set_hit_fraction",
]
