"""Unit tests for hit processing (SPEC.md §4, exact processing order)."""

from collections.abc import Callable

import pytest

from gspec.align.blast import BlastRow
from gspec.dbcodec import encode_seqid
from gspec.errors import DatabaseError
from gspec.report import Hit, process_rows

TET_A_ID = encode_seqid("tinyamr", "tetA", "NC_000913.3:100-900", ["TETRACYCLINE"])
TET_A_TITLE = TET_A_ID + " tetracycline efflux pump TetA"
SUL1_ID = encode_seqid("tinyamr", "sul1", "U12338.4:1-940", ["SULFONAMIDE"])
# A native gspec/v1 seqid (dbcodec encoding of gene "de|mo%A=1" and function
# classes ampicillin;gentamicin) plus its makeblastdb-style stitle.
TAGGED_ID = "gspec|db=tinyamr|gene=de%7Cmo%25A%3D1|acc=SYN-DEMO-001|func=ampicillin%3Bgentamicin"
TAGGED_TITLE = TAGGED_ID + " demo beta-lactamase, variant A"


def row(
    qseqid: str = "contig1",
    qstart: int = 1,
    qend: int = 100,
    qlen: int = 100,
    sseqid: str = TET_A_ID,
    sstart: int = 1,
    send: int = 100,
    slen: int = 100,
    sstrand: str = "plus",
    evalue: float = 1e-40,
    length: int = 100,
    pident: float = 100.0,
    gaps: int = 0,
    gapopen: int = 0,
    stitle: str = TET_A_TITLE,
) -> BlastRow:
    """A full-length 100%-identity tetA hit, with per-test overrides."""
    return BlastRow(
        qseqid=qseqid,
        qstart=qstart,
        qend=qend,
        qlen=qlen,
        sseqid=sseqid,
        sstart=sstart,
        send=send,
        slen=slen,
        sstrand=sstrand,
        evalue=evalue,
        length=length,
        pident=pident,
        gaps=gaps,
        gapopen=gapopen,
        stitle=stitle,
    )


def process(rows: list[BlastRow], mincov: float = 80.0, default_db: str = "tinyamr") -> list[Hit]:
    """process_rows with test-friendly defaults."""
    return process_rows(rows, mincov=mincov, default_db=default_db)


def test_full_length_hit_fields() -> None:
    """Given a canonical full-length hit, When processed, Then every field is
    populated from the row (coverage 100%, all-'=' map, '+' strand)."""
    (hit,) = process([row()])
    assert hit.sequence == "contig1"
    assert (hit.start, hit.end) == (1, 100)
    assert hit.strand == "+"
    assert hit.gene == "tetA"
    assert hit.database == "tinyamr"
    assert hit.accession == "NC_000913.3:100-900"
    assert hit.function == "TETRACYCLINE"
    assert hit.product == "tetracycline efflux pump TetA"
    assert (hit.s_start, hit.s_end, hit.s_len) == (1, 100, 100)
    assert hit.coverage_map == "==============="
    assert hit.gap_openings == 0
    assert hit.gaps == 0
    assert hit.identity_pct == 100.0
    assert hit.coverage_pct == 100.0


def test_minus_strand_swaps_subject_coords_only() -> None:
    """Given a minus-strand row with descending subject coords, When processed,
    Then s_start/s_end are swapped ascending, strand is '-', and the query
    coords are untouched."""
    hit = process([row(sstrand="minus", sstart=100, send=1, qstart=5, qend=104)])[0]
    assert (hit.s_start, hit.s_end) == (1, 100)
    assert (hit.start, hit.end) == (5, 104)
    assert hit.strand == "-"


def test_coverage_map_uses_post_swap_coords() -> None:
    """Given a full-length minus-strand hit, When processed, Then the map is
    computed from the ascending (post-swap) coords -> all '='."""
    hit = process([row(sstrand="minus", sstart=100, send=1)])[0]
    assert hit.coverage_map == "==============="


def test_dedup_first_row_wins_on_identical_query_span() -> None:
    """Given two genes aligned to the same (qseqid, qstart, qend), When
    processed, Then only the first BLAST row survives."""
    rows = [row(), row(sseqid=SUL1_ID)]
    hits = process(rows)
    assert len(hits) == 1
    assert hits[0].gene == "tetA"


def test_dedup_ignores_strand() -> None:
    """Given a plus-strand and a minus-strand row on the same query span, When
    processed, Then only the first survives with its own strand '+'."""
    rows = [row(), row(sstrand="minus", sstart=100, send=1)]
    hits = process(rows)
    assert len(hits) == 1
    assert hits[0].strand == "+"


def test_dedup_marks_key_even_when_first_row_is_filtered() -> None:
    """Given a below-threshold row followed by an above-threshold row on the
    same query span, When processed, Then zero hits — dedup (step 2) runs
    before the coverage filter (step 3) and the first row claims the key."""
    rows = [row(length=50), row()]
    assert process(rows) == []


def test_different_qstart_both_kept() -> None:
    """Given two hits on the same contig at different qstart, When processed,
    Then both survive dedup."""
    rows = [row(qstart=1), row(qstart=50, qend=100)]
    assert len(process(rows)) == 2


def test_coverage_exactly_threshold_is_kept() -> None:
    """Given 100*(80-0)/100 = 80.0%, When filtered at mincov=80, Then kept."""
    hits = process([row(length=80, qend=80)], mincov=80.0)
    assert len(hits) == 1
    assert hits[0].coverage_pct == 80.0


def test_coverage_just_below_threshold_is_dropped() -> None:
    """Given 100*(796-0)/1000 = 79.6%, When filtered at mincov=80, Then dropped."""
    assert process([row(length=796, slen=1000, qend=796, qlen=1000)]) == []


def test_coverage_79_996_displays_80_but_is_dropped() -> None:
    """Given 100*(20000-1)/25000 = 79.996% (displays as 80.00), When filtered
    at mincov=80, Then dropped — the comparison is on the unrounded float."""
    rows = [row(length=20000, gaps=1, slen=25000, qend=20000, qlen=20000)]
    assert process(rows) == []


def test_coverage_raw_float_is_stored_when_kept() -> None:
    """Given the 79.996% hit and mincov=79.99, When processed, Then it is kept
    with the raw unrounded coverage_pct."""
    rows = [row(length=20000, gaps=1, slen=25000, qend=20000, qlen=20000)]
    (hit,) = process(rows, mincov=79.99)
    assert hit.coverage_pct == pytest.approx(79.996)


def test_identity_is_never_filtered() -> None:
    """Given pident=10.0 with full coverage, When processed at default mincov,
    Then the hit is kept — identity is never post-filtered."""
    (hit,) = process([row(pident=10.0)])
    assert hit.identity_pct == 10.0


def test_product_keeps_commas_and_strips_tabs() -> None:
    """Given a stitle containing ',' and a tab, When processed normally, Then
    the comma stays and the tab is removed."""
    (hit,) = process([row(stitle="foo,bar\tbaz")])
    assert hit.product == "foo,barbaz"


def test_product_compat_strips_commas() -> None:
    """Given a stitle containing ',', When processed with compat_abricate,
    Then abricate's comma stripping is restored."""
    hit = process_rows(
        [row(stitle="foo,bar\tbaz")], mincov=80.0, default_db="tinyamr", compat_abricate=True
    )[0]
    assert hit.product == "foobarbaz"


def test_product_drops_leading_token_when_native_header() -> None:
    """Given a makeblastdb-style stitle prefixed with the gspec/v1 id, When
    processed, Then the leading whitespace-delimited token is dropped."""
    assert process([row()])[0].product == "tetracycline efflux pump TetA"


def test_product_empty_stitle_becomes_na() -> None:
    """Given an empty stitle, When processed, Then product is 'n/a'."""
    assert process([row(stitle="")])[0].product == "n/a"


def test_product_bare_id_token_without_description_stays() -> None:
    """Given a stitle that is only the gspec/v1 id (no trailing description),
    When processed, Then it is kept verbatim — the leading-token regex requires
    trailing whitespace, so a bare id is not stripped."""
    assert process([row(stitle=TET_A_ID)])[0].product == TET_A_ID


def test_empty_sstrand_counts_as_plus() -> None:
    """Given sstrand='' (blastx rows), When processed, Then strand is '+'."""
    assert process([row(sstrand="")])[0].strand == "+"


def test_plain_seqid_is_rejected() -> None:
    """Given a seqid without the gspec| prefix, When processed, Then
    HEADER_MALFORMED surfaces instead of the removed legacy fallback."""
    with pytest.raises(DatabaseError) as excinfo:
        process([row(sseqid="tetA(1)")], default_db="resfinder")
    assert excinfo.value.code == "HEADER_MALFORMED"
    assert excinfo.value.context["reason"] == "missing_gspec_prefix"


def test_empty_rows_yield_no_hits() -> None:
    """Given no BLAST rows, When processed, Then no hits and no error."""
    assert process([]) == []


def test_stable_order_on_equal_sequence_start_keys() -> None:
    """Given two hits sharing (sequence, start), When Report-sorted, Then
    process order is preserved — the sort key must not extend to end/gene."""
    rows = [
        row(sseqid=encode_seqid("db", "geneA", "acc", ["RES"]), qstart=5, qend=99),
        row(sseqid=encode_seqid("db", "geneB", "acc", ["RES"]), qstart=5, qend=10),
    ]
    first, second = process(rows, mincov=0.0, default_db="db")

    def sort_key(hit: Hit) -> tuple[str, int]:
        return (hit.sequence, hit.start)

    assert sorted([first, second], key=sort_key) == [first, second]
    assert sorted([second, first], key=sort_key) == [second, first]


def test_gspec_seqid_decodes_tagged_fields() -> None:
    """Given a native gspec/v1 sseqid (metachar gene, joined function classes),
    When processed, Then the gene decodes verbatim and function renders in the
    abricate display form 'a;b'."""
    (hit,) = process([row(sseqid=TAGGED_ID, stitle=TAGGED_TITLE)])
    assert hit.gene == "de|mo%A=1"
    assert hit.database == "tinyamr"
    assert hit.accession == "SYN-DEMO-001"
    assert hit.function == "ampicillin;gentamicin"


def test_gspec_stitle_strips_leading_tagged_seqid() -> None:
    """Given a makeblastdb-style stitle prefixed with the tagged seqid, When
    processed, Then the leading token is dropped (tabs stripped; commas are
    kept by default and stripped only under abricate compatibility)."""
    (hit,) = process([row(sseqid=TAGGED_ID, stitle=TAGGED_TITLE)])
    assert hit.product == "demo beta-lactamase, variant A"


def test_gspec_bare_seqid_stitle_stays() -> None:
    """Given a stitle that is only the tagged seqid (no description), When
    processed, Then it stays verbatim — the Perl leading-token regex requires
    trailing whitespace, so a bare id is never stripped (quirk parity)."""
    (hit,) = process([row(sseqid=TAGGED_ID, stitle=TAGGED_ID)])
    assert hit.product == TAGGED_ID


def test_native_rows_decode_side_by_side() -> None:
    """Given two native gspec| rows in the same batch, When processed, Then
    each decodes its own gene fields (distinct query spans, so dedup keeps
    both) and both strip the leading seqid from stitle."""
    rows = [
        row(),
        row(sseqid=TAGGED_ID, stitle=TAGGED_TITLE, qstart=200, qend=439, qlen=439),
    ]
    tet_a, native = process(rows)
    assert tet_a.gene == "tetA"
    assert tet_a.accession == "NC_000913.3:100-900"
    assert tet_a.product == "tetracycline efflux pump TetA"
    assert native.gene == "de|mo%A=1"
    assert native.function == "ampicillin;gentamicin"
    assert native.product == "demo beta-lactamase, variant A"


def test_malformed_header_raises_database_error() -> None:
    """Given a corrupt gspec| sseqid (bad percent escape in the gene), When
    processed, Then DatabaseError HEADER_MALFORMED with exit 4 — the
    documented no-silent-failure contract."""
    with pytest.raises(DatabaseError) as excinfo:
        process([row(sseqid="gspec|db=tinyamr|gene=tet%ZZ")])
    error = excinfo.value
    assert error.code == "HEADER_MALFORMED"
    assert error.exit_code == 4
    assert error.context["reason"] == "invalid_percent_escape:gene"


def test_union_ignores_a_paralogous_duplicate_of_the_same_reference() -> None:
    """Given one reference hit perfectly at one site and weakly at a second,
    When union coverage folds the subject, Then the identity comes from the
    better placement only.

    A reference that is a perfect full-length gene at locus A and a paralogous
    remnant at locus B used to be averaged into a mediocre identity (measured on
    real data: a 98.9 % fljB block merged with an 80.6 % remnant reported 90.6 %
    and the antigen was lost), because union breadth is additive while identity
    must come from one locus.
    """
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="contig1",
            qstart=1000,
            qend=2499,
            sstart=1,
            send=1500,
            slen=1500,
            length=1500,
        ),
        row(
            qseqid="contig2",
            qstart=500,
            qend=1999,
            sstart=1,
            send=1500,
            slen=1500,
            pident=80.6,
            length=1500,
        ),
    ]
    (hit,) = union_hits(rows, mincov=60.0, min_aligned_len=None, default_db="panel")
    assert hit.identity_pct == 100.0
    assert hit.sequence == "contig1"


def test_union_prefers_identity_over_length_for_overlapping_blocks() -> None:
    """Given a long divergent HSP and a near-perfect partial over the same
    reference, When union coverage picks the locus, Then it keeps the faithful
    partial. Measured on 22 genomes (20 Newport, 2 Bardo) whose fljB 1,2 locus
    is forced into an 85.5 % full-length e,h alignment while the true e,h fliC
    is 99.9 % over 74 %: ranking by length x identity chose the fljB locus and
    hid the real gene behind a z39 call."""
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="fljB_locus",
            qstart=1,
            qend=1500,
            sstart=1,
            send=1500,
            slen=1500,
            length=1500,
            pident=85.5,
        ),
        row(
            qseqid="fliC_locus",
            qstart=1,
            qend=1123,
            sstart=388,
            send=1510,
            slen=1510,
            length=1123,
            pident=99.9,
        ),
    ]
    (hit,) = union_hits(rows, mincov=60.0, min_aligned_len=None, default_db="panel")
    assert hit.sequence == "fliC_locus"
    assert hit.identity_pct == 99.9
    assert hit.coverage_pct == pytest.approx(74.37, abs=0.05)


def test_union_still_adds_disjoint_blocks_of_one_split_locus() -> None:
    """Given two blocks covering different halves of one reference, When union
    coverage folds them, Then both count (a split assembly still reads 100 %)."""
    from gspec.align.blast import union_hits

    rows = [
        row(qseqid="ctg1", qstart=1, qend=500, sstart=1, send=500, slen=1000, length=500),
        row(qseqid="ctg2", qstart=1, qend=500, sstart=501, send=1000, slen=1000, length=500),
    ]
    (hit,) = union_hits(rows, mincov=60.0, min_aligned_len=None, default_db="panel")
    assert hit.coverage_pct == 100.0
    assert hit.identity_pct == 100.0
    assert hit.sequence == "ctg1,ctg2"


def test_the_true_partial_site_beats_a_full_length_paralog_placement() -> None:
    """Given a reference aligned full-length to a paralog at ~82 % and partially
    (74 %) to its own site at 99.9 %, When union coverage folds the subject,
    Then the own site survives.

    Measured on 20 NCBI Newport genomes: the ``fljB`` locus aligned to an
    ``fliC`` ``e,h`` reference over all 1,510 bases at 82.1 %, the true ``fliC``
    site aligned 388-1510 at 99.9 %. A raw length x identity rank kept the
    paralog (1,461 ungapped x 82.1 > 1,121 x 99.9), the true block was dropped,
    ``h1_z39`` was left as the best phase-1 antigen and the genomes typed
    ``6,8:z39:1,2`` — a serovar the formula table does not have.
    """
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="ctg",
            qstart=14284,
            qend=15804,
            qlen=70901,
            sstart=1,
            send=1510,
            slen=1510,
            pident=82.08,
            length=1510,
            gaps=49,
        ),
        row(
            qseqid="ctg",
            qstart=285648,
            qend=286769,
            qlen=70901,
            sstart=1510,
            send=388,
            slen=1510,
            sstrand="minus",
            pident=99.911,
            length=1122,
            gaps=1,
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.identity_pct == pytest.approx(99.911)
    assert hit.coverage_pct == pytest.approx(100.0 * 1123 / 1510)
    assert (hit.start, hit.end) == (285648, 286769)


def test_placements_within_the_identity_margin_keep_the_longer_block() -> None:
    """Two placements 2.4 identity points apart are the same evidence: the
    better-observed (longer) block wins, as it always did — identity only
    decides outright beyond ``_ALTERNATE_IDENTITY_MARGIN``."""
    from gspec.align.blast import union_hits

    rows = [
        row(
            qstart=1, qend=1500, qlen=1500, sstart=1, send=1500, slen=1500, pident=97.5, length=1500
        ),
        row(
            qseqid="contig2",
            qstart=100,
            qend=399,
            qlen=2000,
            sstart=1,
            send=300,
            slen=1500,
            pident=99.9,
            length=300,
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.identity_pct == 97.5
    assert hit.coverage_pct == 100.0
    assert hit.sequence == "contig1"


def test_union_drops_a_block_that_only_partly_overlaps_a_better_placement() -> None:
    """A block overlapping ~36 % of a better placement is a paralogous remnant,
    not a fragment of the same locus.

    Measured on a Bovismorbificans genome: an fljB-locus block overlapping an
    fliC reference block by 36 % (85.4 % identity) extended that reference's
    coverage to 78.7 % and dragged its identity to 91.7 %. A 50 % overlap gate
    let it through; the gate now sits at a third, and only disjoint blocks of a
    split locus add coverage.
    """
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="ctg1",
            qstart=1,
            qend=500,
            sstart=1,
            send=500,
            slen=1000,
            length=500,
            pident=99.9,
        ),
        row(
            qseqid="ctg2",
            qstart=1,
            qend=501,
            sstart=320,
            send=820,
            slen=1000,
            length=501,
            pident=85.0,
        ),
        row(
            qseqid="ctg3",
            qstart=1,
            qend=101,
            sstart=900,
            send=1000,
            slen=1000,
            length=101,
            pident=99.0,
        ),
    ]
    (hit,) = union_hits(rows, mincov=60.0, min_aligned_len=None, default_db="panel")
    assert hit.sequence == "ctg1,ctg3"
    assert hit.coverage_pct == pytest.approx(60.1)
    assert hit.identity_pct == pytest.approx(99.75, abs=0.01)


def test_union_joins_a_locus_broken_across_overlapping_contigs() -> None:
    """Given a reference whose left part ends one contig and whose right part starts
    the next contig inside that overlap, When union coverage folds the subject, Then
    both blocks count.

    Measured on four Paratyphi A genomes (``wzx``, 1,299 bp): one contig ended with
    bases 1-1,097 and the next began with 987-1,299, both at 100 % identity. The
    111-base overlap passed the alternate-placement gate and the shorter block lost,
    so the A references stopped at 84.45 % coverage while the 99 %-identical D1/D2
    references happened to be visited in the other order and reached 100 %. The O
    call went to D2 and the strains typed Detmold.
    """
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="contigA",
            qstart=171946,
            qend=173042,
            qlen=173042,
            sstart=1,
            send=1097,
            slen=1299,
            length=1097,
        ),
        row(
            qseqid="contigB",
            qstart=1,
            qend=313,
            qlen=2610,
            sstart=987,
            send=1299,
            slen=1299,
            length=313,
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.coverage_pct == 100.0
    assert hit.identity_pct == 100.0
    assert hit.sequence == "contigA,contigB"


def test_the_contig_junction_is_read_on_the_minus_strand_and_a_few_bases_short() -> None:
    """The same junction on the minus strand, each block stopping a few bases short
    of its contig end: there reference-left is a block's right end, and BLAST does
    not reach the few terminal bases an assembler leaves unresolved."""
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="contigC",
            qstart=11,
            qend=1107,
            qlen=2610,
            sstart=1097,
            send=1,
            slen=1299,
            length=1097,
            sstrand="minus",
        ),
        row(
            qseqid="contigD",
            qstart=6,
            qend=318,
            qlen=318,
            sstart=1299,
            send=987,
            slen=1299,
            length=313,
            sstrand="minus",
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.coverage_pct == 100.0
    assert hit.identity_pct == 100.0
    assert hit.sequence == "contigC,contigD"


def test_the_contig_junction_needs_no_shared_contig_orientation() -> None:
    """The two contigs of a junction carry no common orientation. Measured on a
    Paratyphi A genome whose left block lay on the plus strand and ended its
    contig, while the right block lay on the minus strand and also ended its
    contig: it begins that contig once read in the gene's orientation."""
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="contigA",
            qstart=171890,
            qend=172986,
            qlen=172986,
            sstart=1,
            send=1097,
            slen=1299,
            length=1097,
        ),
        row(
            qseqid="contigB",
            qstart=548,
            qend=860,
            qlen=860,
            sstart=1299,
            send=987,
            slen=1299,
            length=313,
            sstrand="minus",
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.coverage_pct == 100.0
    assert hit.identity_pct == 100.0
    assert hit.sequence == "contigA,contigB"


@pytest.mark.parametrize(
    "remnant",
    [
        # nested inside the accepted block: it adds no reference interval
        lambda: row(
            qseqid="contigE",
            qstart=1,
            qend=223,
            qlen=223,
            sstart=875,
            send=1097,
            slen=1299,
            length=223,
        ),
        # reaches beyond, but sits inside its contig: the bases before it would have
        # aligned too, were it the same locus
        lambda: row(
            qseqid="contigF",
            qstart=500,
            qend=812,
            qlen=2610,
            sstart=987,
            send=1299,
            slen=1299,
            length=313,
        ),
        # at a contig end, but ten identity points away: another gene's copy
        lambda: row(
            qseqid="contigB",
            qstart=1,
            qend=313,
            qlen=2610,
            sstart=987,
            send=1299,
            slen=1299,
            length=313,
            pident=90.0,
        ),
    ],
)
def test_only_the_two_sides_of_a_contig_junction_are_joined(
    remnant: Callable[[], BlastRow],
) -> None:
    """A block overlapping an accepted one is still an alternate placement unless it
    is the other side of a contig junction carrying the same allele: nested,
    interior and divergent blocks are dropped as before."""
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="contigA",
            qstart=171946,
            qend=173042,
            qlen=173042,
            sstart=1,
            send=1097,
            slen=1299,
            length=1097,
        ),
        remnant(),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.sequence == "contigA"
    assert hit.coverage_pct == pytest.approx(100.0 * 1097 / 1299)
    assert hit.identity_pct == 100.0


def test_a_disjoint_block_far_less_identical_is_not_part_of_the_gene() -> None:
    """Given a reference whose gene lies on three contigs and a block from the middle
    of a fourth, far less identical, When union coverage folds the subject, Then the
    block on the fourth contig is left out.

    Which additive blocks are pieces of the gene is a question of place, not of
    identity: the pieces of one gene do NOT agree in identity, because a reference
    allele can differ from the genome's allele over one end of the gene (measured on
    a Typhimurium genome: the 5' 289 bp of a split `fljB` was 96.19 % identical to
    one `1,2` reference and 99.50 % to the rest of the same gene). A gene the
    assembly broke reaches a contig end; a block that reaches none lies in another
    locus and is kept only on the anchor's own evidence. Measured on a Typhimurium
    genome: `fljB` `1,2` pieces at 99.9-100 % on three contigs took a 428 bp block
    at 85.6 % from the middle of another contig into their union and read 95.7 %
    identical over 100 % — low enough to lose their own phase to a 98 %-identical
    half-covered cross-reaction.
    """
    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="ctgA",
            qstart=1,
            qend=867,
            qlen=977,
            sstart=336,
            send=1202,
            slen=1509,
            length=867,
            pident=99.885,
        ),
        row(
            qseqid="ctgB",
            qstart=877,
            qend=1149,
            qlen=1149,
            sstart=1,
            send=273,
            slen=1509,
            length=273,
        ),
        row(
            qseqid="ctgC", qstart=1, qend=284, qlen=284, sstart=163, send=446, slen=1509, length=284
        ),
        row(
            qseqid="ctgD",
            qstart=1439,
            qend=1867,
            qlen=2579,
            sstart=1509,
            send=1081,
            slen=1509,
            length=428,
            pident=85.581,
            sstrand="minus",
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.sequence == "ctgA,ctgB,ctgC"
    assert hit.coverage_pct == pytest.approx(100.0 * 1202 / 1509)
    assert hit.identity_pct == pytest.approx((273 * 100.0 + 284 * 100.0 + 867 * 99.885) / 1424)


def test_a_disjoint_block_within_the_margin_is_still_added() -> None:
    """The same layout with the block on the fourth contig 2.4 points under the
    anchor: it carries the anchor's own evidence, so it is still added."""

    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="ctgA",
            qstart=1,
            qend=867,
            qlen=977,
            sstart=336,
            send=1202,
            slen=1509,
            length=867,
            pident=99.885,
        ),
        row(
            qseqid="ctgD",
            qstart=1439,
            qend=1867,
            qlen=2579,
            sstart=1509,
            send=1081,
            slen=1509,
            length=428,
            pident=97.5,
            sstrand="minus",
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.sequence == "ctgA,ctgD"
    assert (hit.s_start, hit.s_end) == (336, 1509)  # the block reaches past the anchor


def test_a_piece_at_a_contig_end_is_kept_whatever_its_identity() -> None:
    """The gene's own 5' end, broken off onto another contig's end, joins the union
    even when the reference differs from the genome over that end.

    Measured on a Typhimurium genome of a 1,124-genome corpus: `fljB` `1,2` ended
    contig A over s 320-1521 at 99.50 %, and its first 289 bp began contig B at
    96.19 %. A rule that dropped additive blocks 3 points under the anchor dropped
    this piece, the `1,2` references lost their coverage lead, and the genome typed
    Lagos (`1,4,[5],12:i:1,5`).
    """

    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="ctgA",
            qstart=1916,
            qend=3117,
            qlen=3117,
            sstart=320,
            send=1521,
            slen=1521,
            length=1202,
            pident=99.50,
        ),
        row(
            qseqid="ctgB",
            qstart=602017,
            qend=602305,
            qlen=602305,
            sstart=1,
            send=289,
            slen=1521,
            length=289,
            pident=96.19,
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.sequence == "ctgA,ctgB"
    assert hit.coverage_pct == pytest.approx(100.0 * (1202 + 289) / 1521)


def test_a_piece_across_an_assembly_gap_on_one_contig_is_kept() -> None:
    """The two halves of a gene with a gap inside the contig are one gene however
    they differ.

    Measured on a Mbandaka genome of the same corpus: `fliC` `b` came back as
    s 1-515 at 98.25 % and, 710 bases further along the contig, s 1216-1491 at
    93.84 % — the assembler left a run of Ns inside the gene, and this strain's 3'
    end differs from the `b` references.
    """

    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="ctgA",
            qstart=46952,
            qend=47466,
            qlen=211182,
            sstart=1,
            send=515,
            slen=1491,
            length=515,
            pident=98.25,
        ),
        row(
            qseqid="ctgA",
            qstart=45967,
            qend=46242,
            qlen=211182,
            sstart=1216,
            send=1491,
            slen=1491,
            length=276,
            pident=93.84,
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.sequence == "ctgA"
    assert hit.coverage_pct == pytest.approx(100.0 * (515 + 276) / 1491)


def test_a_paralog_far_along_the_same_contig_is_left_out() -> None:
    """On a finished chromosome both flagellin genes sit on one contig, so "same
    contig" alone says nothing: a block far from the anchor is another locus, and
    only its identity can vouch for it (`fliC` and `fljB` are about 200 kb apart)."""

    from gspec.align.blast import union_hits

    rows = [
        row(
            qseqid="ctgA",
            qstart=356000,
            qend=357189,
            qlen=1550000,
            sstart=1,
            send=1190,
            slen=1500,
            length=1190,
            pident=99.9,
        ),
        row(
            qseqid="ctgA",
            qstart=1190000,
            qend=1190299,
            qlen=1550000,
            sstart=1200,
            send=1500,
            slen=1500,
            length=300,
            pident=93.84,
        ),
    ]
    (hit,) = union_hits(rows, mincov=45.0, min_aligned_len=None, default_db="panel")
    assert hit.sequence == "ctgA"
    assert hit.coverage_pct == pytest.approx(100.0 * 1190 / 1500)
