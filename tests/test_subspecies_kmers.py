"""gspec.subspecies_kmers/1: differential k-mer signatures for the six
S. enterica subspecies.

Subspecies is a whole-genome property the antigen panel cannot decide. The
signatures here follow SalmID's clade-specific k-mer idea but are derived from
public-domain NCBI references (one per subspecies). Each set is that subspecies'
canonical k-mers minus every other subspecies', so the sets are disjoint by
construction and a query genome is classified by the highest recovery fraction.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, cast

import pytest

DOC_PATH = (
    Path(__file__).resolve().parents[1]
    / "src"
    / "gspec"
    / "data"
    / "dbs"
    / "sen_sero"
    / "subspecies_kmers.json"
)

SUBSPECIES = ("enterica", "salamae", "arizonae", "diarizonae", "houtenae", "indica")


def _load() -> dict[str, Any]:
    return cast(dict[str, Any], json.loads(DOC_PATH.read_text(encoding="utf-8")))


def _signatures(document: dict[str, Any]) -> dict[str, frozenset[int]]:
    """``subspecies -> canonical k-mer codes`` (the document stores hex strings)."""
    payload = cast(dict[str, Any], document["subspecies"])
    out: dict[str, frozenset[int]] = {}
    for name in SUBSPECIES:
        entry = cast(dict[str, Any], payload[name])
        hex_codes = cast(list[str], entry["kmers_hex"])
        out[name] = frozenset(int(code, 16) for code in hex_codes)
    return out


def test_document_covers_all_six_subspecies() -> None:
    document = _load()
    assert document["schema"] == "gspec.subspecies_kmers/1"
    assert document["k"] == 31
    subspecies = cast(dict[str, Any], document["subspecies"])
    assert set(subspecies) == set(SUBSPECIES)
    for name in SUBSPECIES:
        entry = cast(dict[str, Any], subspecies[name])
        assert cast(int, entry["n"]) > 0


def test_differential_sets_are_disjoint() -> None:
    """A k-mer may belong to at most one subspecies (it is differential)."""
    signatures = _signatures(_load())
    memberships: dict[int, int] = {}
    for codes in signatures.values():
        for code in codes:
            memberships[code] = memberships.get(code, 0) + 1
    shared = {code: count for code, count in memberships.items() if count > 1}
    assert not shared, f"{len(shared)} k-mers shared across subspecies"


def test_classify_recovers_the_right_subspecies() -> None:
    """A genome carrying only one subspecies' k-mers scores that subspecies top."""
    signatures = _signatures(_load())
    query = set(list(signatures["enterica"])[:1000])
    scored = sorted(
        ((name, len(query & codes) / len(codes)) for name, codes in signatures.items()),
        key=lambda item: item[1],
        reverse=True,
    )
    assert scored[0][0] == "enterica"
    assert scored[0][1] > 0.0
    # The other five must score zero (the query has no member of their sets).
    assert all(score == 0.0 for _, score in scored[1:])


def test_match_share_reads_as_purity() -> None:
    """``share`` is the fraction of matched k-mers the winner owns — the
    figure the screen table shows, unlike recovery which the scanner's early
    stop truncates to a lower bound."""
    from gspec.subspecies import classify_kmers

    signatures = _signatures(_load())
    query = set(list(signatures["enterica"])[:900]) | set(list(signatures["salamae"])[:100])
    scored = classify_kmers(query, signatures)
    assert scored[0].name == "enterica"
    assert scored[0].matched == 900
    assert scored[0].share == 900 / 1000
    runner_up = next(item for item in scored if item.name == "salamae")
    assert runner_up.matched == 100
    assert runner_up.share == 100 / 1000


def test_no_matches_leave_share_at_zero() -> None:
    from gspec.subspecies import classify_kmers

    signatures = _signatures(_load())
    scored = classify_kmers(set(), signatures)
    assert all(item.matched == 0 and item.share == 0.0 and item.recovery == 0.0 for item in scored)


def test_subspecies_smoke(tmp_path: Path) -> None:
    """A short random assembly still classifies without error (every recovery
    is ~0, but the command path must run end to end)."""
    query = tmp_path / "query.fna"
    query.write_text(
        ">q\n" + "A" * 500 + "C" * 500 + "G" * 500 + "T" * 500 + "\n",
        encoding="utf-8",
    )
    from gspec.cluster.kmerdb import count_fasta_kmers
    from gspec.subspecies import classify_kmers

    document = _load()
    signatures = _signatures(document)
    scored = classify_kmers(count_fasta_kmers(query, cast(int, document["k"])), signatures)
    assert len(scored) == 6
    assert all(0.0 <= item.recovery <= 1.0 for item in scored)


def _kmer_of(code: int, k: int) -> str:
    """The k-mer a canonical two-bit code spells (one orientation of it)."""
    return "".join("ACGT"[(code >> (2 * (k - 1 - i))) & 3] for i in range(k))


def _genome_of(kmers: list[str], k: int) -> str:
    """The k-mers one after another, each in a window of its own."""
    gap = "ACGTTGCACCA" * 4
    return gap + gap.join(kmers) + gap


def test_the_scan_stops_once_one_subspecies_leads(tmp_path: Path) -> None:
    """A genome of the subspecies the signatures were cut for hits that set
    alone: the leader is settled from the first matches, so the scan stops at
    ``SUBSPECIES_EARLY_MIN`` instead of 1,500. A genome with mixed signal but a
    clear leader (about 19 : 1) stops there too; a weak leader (about 3 : 2)
    never settles and the scan runs to the hard stop. The call is the same in
    every case. (The signature sets hold overlapping k-mers of their reference
    genomes, so a junction of the synthetic genome can add a match or two:
    the totals are exact — every window yields at most one — the shares are
    not.)"""
    from gspec.subspecies import (
        SUBSPECIES_EARLY_MIN,
        SUBSPECIES_EARLY_STOP,
        SubspeciesScore,
        classify_fasta,
    )

    document = _load()
    signatures = _signatures(document)
    k = document["k"]
    assert isinstance(k, int)
    enterica = [_kmer_of(code, k) for code in sorted(signatures["enterica"])]
    salamae = [_kmer_of(code, k) for code in sorted(signatures["salamae"])]

    def classify(sequence: str) -> list[SubspeciesScore]:
        genome = tmp_path / "g.fna"
        genome.write_text(">ctg1\n" + sequence + "\n", encoding="utf-8")
        return classify_fasta(genome, signatures, k)

    clean = classify(_genome_of(enterica[:3000], k))
    assert [(item.name, item.matched) for item in clean[:2]] == [
        ("enterica", SUBSPECIES_EARLY_MIN),
        ("salamae", 0),
    ]
    assert clean[0].share == 1.0

    clear_leader = [
        kmer for i in range(10) for kmer in [*enterica[i * 19 : (i + 1) * 19], salamae[i]]
    ]
    led = classify(_genome_of(clear_leader, k))
    assert sum(item.matched for item in led) == SUBSPECIES_EARLY_MIN
    assert led[0].name == "enterica" and led[0].share >= 0.9
    assert led[1].name == "salamae" and 0 < led[1].share <= 0.1

    weak_leader = [
        kmer
        for i in range(300)
        for kmer in enterica[i * 3 : (i + 1) * 3] + salamae[500 + i * 2 : 502 + i * 2]
    ]
    contested = classify(_genome_of(weak_leader, k))
    assert sum(item.matched for item in contested) == SUBSPECIES_EARLY_STOP
    assert contested[0].name == "enterica" and 0.5 <= contested[0].share < 0.9
    assert contested[1].name == "salamae"


def test_malformed_subspecies_sidecar_is_typed(tmp_path: Path) -> None:
    from gspec.errors import DatabaseError
    from gspec.subspecies import load_subspecies_signatures

    path = tmp_path / "subspecies_kmers.json"
    path.write_text("{not json", encoding="utf-8")
    with pytest.raises(DatabaseError) as excinfo:
        load_subspecies_signatures(path)
    assert excinfo.value.code == "SUBSPECIES_MALFORMED"
