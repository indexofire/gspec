"""The ``snp.json`` sidecar: one base decides a biotype marker."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from gspec.align.snp import annotate_snp, load_snp_spec
from gspec.report import Hit

REFERENCE_LEN = 61
SNP_POSITION = 31  # 1-based on the reference record


def _hit(
    *,
    start: int,
    end: int,
    strand: str,
    s_start: int,
    s_end: int,
    gaps: int = 0,
) -> Hit:
    return Hit(
        sequence="c1",
        start=start,
        end=end,
        strand=strand,  # type: ignore[arg-type]
        gene="marker",
        database="test_db",
        accession="test:marker",
        product="marker",
        function="antigen",
        s_start=s_start,
        s_end=s_end,
        s_len=REFERENCE_LEN,
        coverage_map="===============",
        gap_openings=0,
        gaps=gaps,
        identity_pct=97.0,
        coverage_pct=100.0,
        aligned_len=REFERENCE_LEN - gaps,
    )


def _db(tmp_path: Path, allele: str) -> Path:
    db = tmp_path / "db"
    db.mkdir(exist_ok=True)
    (db / "snp.json").write_text(
        json.dumps(
            {
                "schema": "gspec.snp/1",
                "genes": {"marker": {"position": SNP_POSITION, "allele": allele}},
            }
        ),
        encoding="utf-8",
    )
    return db


def _genome(tmp_path: Path, sequence: str) -> Path:
    fasta = tmp_path / "genome.fna"
    fasta.write_text(f">c1\n{sequence}\n", encoding="utf-8")
    return fasta


def test_plus_strand_reads_the_base_at_the_snp(tmp_path: Path) -> None:
    genome = _genome(tmp_path, "A" * 39 + "G" + "A" * 20)
    hit = _hit(start=10, end=70, strand="+", s_start=1, s_end=REFERENCE_LEN)
    out = annotate_snp([hit], genome, _db(tmp_path, "G"))
    assert (out[0].identity_pct, out[0].coverage_pct) == (100.0, 100.0)


def test_plus_strand_other_allele_loses_outright(tmp_path: Path) -> None:
    genome = _genome(tmp_path, "A" * 39 + "A" + "A" * 20)
    hit = _hit(start=10, end=70, strand="+", s_start=1, s_end=REFERENCE_LEN)
    out = annotate_snp([hit], genome, _db(tmp_path, "G"))
    assert (out[0].identity_pct, out[0].coverage_pct) == (0.0, 100.0)


def test_minus_strand_compares_the_reverse_complement(tmp_path: Path) -> None:
    # Reference G on its own strand pairs with C on the genome's plus strand.
    genome = _genome(tmp_path, "A" * 39 + "C" + "A" * 20)
    hit = _hit(start=10, end=70, strand="-", s_start=1, s_end=REFERENCE_LEN)
    out = annotate_snp([hit], genome, _db(tmp_path, "G"))
    assert (out[0].identity_pct, out[0].coverage_pct) == (100.0, 100.0)


def test_gapped_or_uncovered_alignment_is_not_read(tmp_path: Path) -> None:
    genome = _genome(tmp_path, "A" * 60)
    gapped = _hit(start=10, end=70, strand="+", s_start=1, s_end=REFERENCE_LEN, gaps=1)
    out = annotate_snp([gapped], genome, _db(tmp_path, "G"))
    assert (out[0].identity_pct, out[0].coverage_pct) == (0.0, 0.0)

    # A hit whose reference span stops before the SNP cannot say which base is
    # there: absent, never guessed from the probe's identity.
    partial = _hit(start=10, end=40, strand="+", s_start=1, s_end=20)
    out = annotate_snp([partial], genome, _db(tmp_path, "G"))
    assert (out[0].identity_pct, out[0].coverage_pct) == (0.0, 0.0)


def test_no_sidecar_is_a_no_op(tmp_path: Path) -> None:
    assert load_snp_spec(tmp_path) is None
    genome = _genome(tmp_path, "A" * 60)
    hit = _hit(start=10, end=70, strand="+", s_start=1, s_end=REFERENCE_LEN)
    assert annotate_snp([hit], genome, tmp_path) == [hit]


def test_malformed_snp_sidecar_is_typed(tmp_path: Path) -> None:
    from gspec.errors import DatabaseError

    db = tmp_path / "bad"
    db.mkdir()
    (db / "snp.json").write_text("{not json", encoding="utf-8")
    with pytest.raises(DatabaseError) as excinfo:
        load_snp_spec(db)
    assert excinfo.value.code == "SNP_MALFORMED"
