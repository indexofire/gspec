"""Assigning BLAST blocks to the physical gene they lie on (``gspec.align.loci``).

Every case below is a measured genome, reduced to the blocks that decide it.
"""

from pathlib import Path

from gspec.align.blast import BlastRow, union_hits
from gspec.align.loci import PHASES, Block, Phase, PhaseAssigner, PhasePanel, phase_assigner
from gspec.dbcodec import encode_seqid
from gspec.typing.serotype_models import (
    AntigenEntry,
    AntigenFamily,
    SerotypeDocumentV2,
    SerotypeFormula,
)

ASSET = Path(__file__).resolve().parents[1] / "src/gspec/data/dbs/sen_sero"


def _phases(*phases: Phase) -> frozenset[Phase]:
    return frozenset(phases)


#: The phase table the cases need: `i` and `1,2` belong to one phase each, `e,n,z15`,
#: `k` and `z39` to either, and `l,v` — which SISTR's `fljB` pool also holds — to phase 1 only.
PANEL = PhasePanel(
    family_of={
        "h1_i": "h1",
        "h1_eh": "h1",
        "h1_gq": "h1",
        "h1_k": "h1",
        "h1_z39": "h1",
        "h2_12": "h2",
        "h2_enz15": "h2",
        "h2_lv": "h2",
        "h2_k": "h2",
        "h2_z39": "h2",
        "h2_z65": "h2",
        "o_B": "o",
    },
    antigen_of={
        "h1_i": "i",
        "h1_eh": "e,h",
        "h1_gq": "g,q",
        "h1_k": "k",
        "h1_z39": "z39",
        "h2_12": "1,2",
        "h2_enz15": "e,n,z15",
        "h2_lv": "l,v",
        "h2_k": "k",
        "h2_z39": "z39",
        "h2_z65": "z65",
        "o_B": "b",
    },
    phases_of={
        "i": _phases("h1"),
        "e,h": _phases("h1"),
        "g,q": _phases("h1"),
        "1,2": _phases("h2"),
        "e,n,z15": _phases("h1", "h2"),
        "k": _phases("h1", "h2"),
        "z39": _phases("h1", "h2"),
        "z65": _phases("h1", "h2"),
        "l,v": _phases("h1"),
        "b": _phases("h1"),  # the O antigen "B" shares its spelling with the H1 antigen `b`
    },
)


def _blk(
    gene: str,
    contig: str,
    qstart: int,
    qend: int,
    qlen: int,
    sstart: int,
    send: int,
    *,
    pident: float = 100.0,
    slen: int = 1500,
) -> Block:
    row = BlastRow(
        qseqid=contig,
        qstart=qstart,
        qend=qend,
        qlen=qlen,
        sseqid=encode_seqid("panel", gene, "ACC", ()),
        sstart=sstart,
        send=send,
        slen=slen,
        sstrand="plus",
        evalue=1e-50,
        length=abs(send - sstart) + 1,
        pident=pident,
        gaps=0,
        gapopen=0,
        stitle="",
    )
    return (row, min(sstart, send), max(sstart, send))


def _assign(**genes: list[Block]) -> dict[str, list[Block]]:
    groups = {encode_seqid("panel", gene, "ACC", ()): blocks for gene, blocks in genes.items()}
    return PhaseAssigner(PANEL, "panel")(groups)


def _seqid(gene: str) -> str:
    return encode_seqid("panel", gene, "ACC", ())


def _contigs(kept: dict[str, list[Block]], gene: str) -> list[str]:
    return [block[0].qseqid for block in kept[_seqid(gene)]]


def test_a_phase_reference_keeps_only_the_blocks_on_its_own_genes() -> None:
    """Both flagellin genes intact on their own contigs (LT2, a finished Typhimurium).

    Each reference also matches the OTHER gene over the conserved ends at 96 %; those
    blocks belong to the gene they lie on, not to the reference that produced them.
    """
    kept = _assign(
        h1_i=[
            _blk("h1_i", "ctgA", 1, 1500, 4000, 1, 1500),
            _blk("h1_i", "ctgB", 1, 250, 3000, 1250, 1500, pident=96.0),
        ],
        h2_12=[
            _blk("h2_12", "ctgB", 1, 1500, 3000, 1, 1500, pident=99.9),
            _blk("h2_12", "ctgA", 1, 500, 4000, 1, 500, pident=96.0),
        ],
    )
    assert _contigs(kept, "h1_i") == ["ctgA"]
    assert _contigs(kept, "h2_12") == ["ctgB"]


def test_the_phase_that_explains_more_of_the_segment_owns_it() -> None:
    """A conserved-end cross-reaction carries a high identity over little of the
    reference. It is the explained length that gives the gene away, not the identity."""
    kept = _assign(
        h1_i=[_blk("h1_i", "ctgA", 1, 1500, 4000, 1, 1500, pident=99.5)],
        h2_12=[_blk("h2_12", "ctgA", 1, 500, 4000, 1, 500)],  # 100 % over a third of the gene
    )
    assert _contigs(kept, "h1_i") == ["ctgA"]
    assert kept[_seqid("h2_12")] == []


def test_a_gene_broken_across_contigs_keeps_every_piece() -> None:
    """GCF_001955235.1, a Typhimurium whose `fljB` the assembly left in four pieces.

    A `1,2` reference had spliced two pieces of `fljB` and two of `fliC` into one
    100 %-covered hit, and the typing engine then typed the strain Tsevie. The 288 bp
    piece is kept out of neither gene: both match it at 100 % (see the end-piece test).
    """
    kept = _assign(
        h1_i=[
            _blk("h1_i", "ctgB", 1, 241, 55494, 1, 241, pident=96.27),
            _blk("h1_i", "ctgC", 1, 1091, 1091, 370, 1460, pident=96.15),
            _blk("h1_i", "ctgE", 1, 1069, 1069, 370, 1438, pident=99.81),
            _blk("h1_i", "ctgF", 1395, 1530, 1530, 1371, 1506),
            _blk("h1_i", "ctgG", 1, 288, 288, 159, 446),
        ],
        h2_12=[
            _blk("h2_12", "ctgB", 1, 241, 55494, 1, 241),
            _blk("h2_12", "ctgC", 1, 1091, 1091, 370, 1460, pident=99.91),
            _blk("h2_12", "ctgD", 1, 150, 1587, 1372, 1521),
            _blk("h2_12", "ctgE", 937, 1453, 1069, 937, 1453, pident=85.71),
            _blk("h2_12", "ctgF", 1395, 1530, 1530, 1371, 1506, pident=95.59),
            _blk("h2_12", "ctgG", 1, 288, 288, 159, 446),
        ],
    )
    assert sorted(_contigs(kept, "h2_12")) == ["ctgB", "ctgC", "ctgD", "ctgG"]
    assert sorted(_contigs(kept, "h1_i")) == ["ctgE", "ctgF", "ctgG"]


def test_an_end_piece_neither_phase_separates_is_kept_for_both() -> None:
    """The 288 bp piece of the same genome: an `i` reference and a `1,2` reference both
    match it at 100 %. The two genes' conserved ends are identical, so the piece is
    evidence for whichever gene it belongs to and misleading for neither — each phase
    reference keeps it. Dropping it from both cost more than coverage: on five Uganda
    genomes each gene's 5' end is such a piece, and without it `l,z13` and `l,v` were
    both 100 % identical over the same 74 % of the gene, leaving reference length to
    decide (they typed Sinstorf)."""
    kept = _assign(
        h1_i=[
            _blk("h1_i", "ctgE", 1, 1069, 1069, 370, 1438, pident=99.81),
            _blk("h1_i", "ctgG", 1, 288, 288, 159, 446),
        ],
        h2_12=[
            _blk("h2_12", "ctgC", 1, 1091, 1091, 370, 1460, pident=99.91),
            _blk("h2_12", "ctgG", 1, 288, 288, 159, 446),
        ],
    )
    assert sorted(_contigs(kept, "h1_i")) == ["ctgE", "ctgG"]
    assert sorted(_contigs(kept, "h2_12")) == ["ctgC", "ctgG"]


def test_a_nested_fragment_does_not_pass_for_a_second_copy_of_the_gene() -> None:
    """GCF_058596745.1, an Enteritidis: next to the intact `fliC` gene lies a 271 bp piece
    that an `i` reference matches at 100 %. It covers the gene's midpoint, so it looks
    like a copy of the gene — and being the more identical one, it took the gene's place
    and the real `fliC` was handed to phase 2, which typed the strain Gallinarum. The
    copy of the gene is the segment that explains the most of it; a second copy must
    explain at least half as much."""
    kept = _assign(
        h1_gq=[_blk("h1_gq", "ctgA", 1, 1518, 1518, 1, 1518, pident=99.93, slen=1518)],
        h1_i=[_blk("h1_i", "ctgB", 1, 271, 271, 551, 821, slen=1518)],
        h2_z65=[
            _blk("h2_z65", "ctgA", 1251, 1506, 1518, 1251, 1506, pident=82.1, slen=1506),
            _blk("h2_z65", "ctgA", 1, 480, 1518, 1, 480, pident=86.07, slen=1506),
        ],
    )
    assert _contigs(kept, "h1_gq") == ["ctgA"]
    assert _contigs(kept, "h1_i") == ["ctgB"]
    assert kept[_seqid("h2_z65")] == []


def test_identity_settles_a_tied_piece_however_exclusive_the_other_antigen_is() -> None:
    """23SAL0032, a Mbandaka: the `fljB` gene matched an `e,n,z15` reference at 100 %
    and an `e,h` reference — an antigen of phase 1 only — at 88.7 %. A label is a
    weak prior beside 120 mismatches."""
    kept = _assign(
        h1_eh=[_blk("h1_eh", "ctgX", 1, 1070, 1079, 428, 1497, pident=88.7)],
        h2_enz15=[_blk("h2_enz15", "ctgX", 1, 1079, 1079, 428, 1506)],
    )
    assert kept[_seqid("h1_eh")] == []
    assert _contigs(kept, "h2_enz15") == ["ctgX"]


def test_an_antigen_of_one_phase_only_settles_a_tied_piece_within_the_mismatch_noise() -> None:
    """A piece both phases match equally well goes to the phase whose antigen can occur
    in no other; one mismatch is noise, so identity alone does not decide it."""
    kept = _assign(
        h1_z39=[_blk("h1_z39", "ctgX", 1, 241, 241, 1, 241, pident=99.59)],  # one mismatch
        h2_12=[_blk("h2_12", "ctgX", 1, 241, 241, 1, 241)],
    )
    assert _contigs(kept, "h2_12") == ["ctgX"]
    assert kept[_seqid("h1_z39")] == []


def test_without_an_exclusive_antigen_the_sign_of_the_difference_decides() -> None:
    """`z39` occurs in both phases: with two mismatches against none, identity alone
    picks the phase."""
    kept = _assign(
        h1_z39=[_blk("h1_z39", "ctgX", 1, 241, 241, 1, 241, pident=99.17)],  # two mismatches
        h2_z39=[_blk("h2_z39", "ctgX", 1, 241, 241, 1, 241)],
    )
    assert _contigs(kept, "h2_z39") == ["ctgX"]
    assert kept[_seqid("h1_z39")] == []


def test_a_reference_that_cannot_name_its_phase_takes_no_part() -> None:
    """No serovar has `l,v` in phase 2, so a `l,v` reference filed in the `fljB` pool can
    never be phase 2 — and, its label being noise, it does not vouch for phase 1 either:
    it is simply not a candidate."""
    kept = _assign(
        h1_i=[_blk("h1_i", "ctgA", 1, 1500, 4000, 1, 1500)],
        h2_lv=[_blk("h2_lv", "ctgA", 1, 1500, 4000, 1, 1500)],
    )
    assert _contigs(kept, "h1_i") == ["ctgA"]
    assert kept[_seqid("h2_lv")] == []


def test_references_outside_the_phase_families_keep_every_block() -> None:
    """The O antigen `B` is not the phase-1 antigen `b`: nothing is assigned for it."""
    kept = _assign(o_B=[_blk("o_B", "ctgA", 1, 1293, 4000, 1, 1293, slen=1293)])
    assert _contigs(kept, "o_B") == ["ctgA"]


def test_a_flagellin_allele_missing_from_the_panel_falls_to_the_phase_without_a_gene() -> None:
    """A gene about 95 % identical to both pools' references is nobody's by identity.
    Phase 2 already holds its own gene, so the leftover one is phase 1's."""
    kept = _assign(
        h1_i=[
            _blk("h1_i", "ctgP", 1, 1500, 4000, 1, 1500, pident=95.0),
            _blk("h1_i", "ctgQ", 1, 1500, 3000, 1, 1500, pident=93.0),
        ],
        h2_12=[
            _blk("h2_12", "ctgP", 1, 1500, 4000, 1, 1500, pident=95.2),
            _blk("h2_12", "ctgQ", 1, 1500, 3000, 1, 1500),
        ],
    )
    assert _contigs(kept, "h1_i") == ["ctgP"]
    assert _contigs(kept, "h2_12") == ["ctgQ"]


def test_a_locus_neither_pool_can_claim_falls_to_the_phase_without_a_gene() -> None:
    """GCF_002211865.1 (`55:k:z39`): both pools hold a `z39` reference that matches the
    phase-2 gene at 100 %. Phase 1's gene is settled by identity, so the other locus
    is phase 2's."""
    kept = _assign(
        h1_k=[_blk("h1_k", "ctgM", 1, 1488, 1488, 1, 1488, pident=99.39)],
        h2_k=[_blk("h2_k", "ctgM", 1, 1488, 1488, 1, 1488, pident=99.06)],
        h1_z39=[_blk("h1_z39", "ctgN", 1, 1500, 1500, 1, 1500)],
        h2_z39=[_blk("h2_z39", "ctgN", 1, 1500, 1500, 1, 1500)],
    )
    assert _contigs(kept, "h1_k") == ["ctgM"]
    assert kept[_seqid("h2_k")] == []
    assert _contigs(kept, "h2_z39") == ["ctgN"]
    assert kept[_seqid("h1_z39")] == []


def test_two_genes_next_to_each_other_on_one_contig_are_two_segments() -> None:
    """A synthetic genome concatenates the genes end to end. A segment is one stretch
    of overlapping blocks; a block nested in another stays in its segment, an adjoining
    gene starts its own."""
    kept = _assign(
        h1_i=[
            _blk("h1_i", "ctgA", 1, 1500, 3000, 1, 1500),
            _blk("h1_i", "ctgA", 2751, 3000, 3000, 1250, 1500, pident=96.0),
        ],
        h2_12=[
            _blk("h2_12", "ctgA", 1501, 3000, 3000, 1, 1500),
            _blk("h2_12", "ctgA", 1, 500, 3000, 1, 500, pident=96.0),
        ],
    )
    (h1_block,) = kept[_seqid("h1_i")]
    (h2_block,) = kept[_seqid("h2_12")]
    assert h1_block[0].qstart == 1
    assert h2_block[0].qstart == 1501


def _tiny_document(*, with_h2: bool = True) -> SerotypeDocumentV2:
    families = [
        AntigenFamily(key="o", entries=(AntigenEntry(name="B", genes=("o_B",), locus="wzx"),)),
        AntigenFamily(
            key="h1",
            entries=(
                AntigenEntry(name="l,v", genes=("h1_lv",), locus="fliC"),
                AntigenEntry(name="i", genes=("h1_i",), locus="fliC"),
            ),
        ),
    ]
    if with_h2:
        families.append(
            AntigenFamily(
                key="h2",
                entries=(
                    AntigenEntry(name="l,v", genes=("h2_lv",), locus="fljB"),
                    AntigenEntry(name="1,2", genes=("h2_12",), locus="fljB"),
                ),
            )
        )
    return SerotypeDocumentV2(
        name="tiny",
        antigens=tuple(families),
        formulas=(
            SerotypeFormula(o="B", h1="l,v", h2="1,2", serovar="Fyris"),
            SerotypeFormula(o="B", h1="b", h2="1,2", serovar="Typhimurium"),
        ),
    )


def test_the_phase_table_is_read_from_the_formula_table() -> None:
    """Which phases an antigen occurs in is the formula table's statement, not the
    reference pools': `l,v` is filed under both pools here and occurs in phase 1 only."""
    panel = PhasePanel.of(_tiny_document())
    assert panel is not None
    assert panel.phases_of == {"l,v": _phases("h1"), "1,2": _phases("h2"), "b": _phases("h1")}
    assert panel.namable_phase("h2_lv", "h2") is None
    assert panel.namable_phase("h2_12", "h2") == "h2"
    assert panel.namable_phase("h1_lv", "h1") == "h1"


def test_a_document_without_both_phase_families_has_no_phase_table() -> None:
    assert PhasePanel.of(_tiny_document(with_h2=False)) is None


def test_the_bundled_panel_declares_which_fljb_references_can_never_be_phase_2() -> None:
    """The shipped `sen_sero` conversion of SISTR: 46 `fljB`-pool references carry an
    antigen no serovar has in phase 2."""
    assigner = phase_assigner(ASSET, "sen_sero")
    assert isinstance(assigner, PhaseAssigner)
    panel = assigner.panel
    barred = {
        gene
        for gene, family in panel.family_of.items()
        if family == "h2" and panel.namable_phase(gene, "h2") is None
    }
    assert len(barred) == 46
    assert {panel.antigen_of[gene] for gene in barred} == {"l,v", "l,z13", "l,z28"}
    assert panel.namable_phase("h2_1_2", "h2") == "h2"
    assert panel.phases_of["e,n,z15"] == set(PHASES)


def test_a_database_without_a_typing_document_gets_no_assigner(tmp_path: Path) -> None:
    assert phase_assigner(tmp_path, "any") is None


def test_union_hits_leaves_out_a_reference_that_kept_no_block() -> None:
    """Through the union fold: the cross-reaction is gone from each reference's union and
    a reference with nothing left yields no hit."""
    rows = [
        block[0]
        for block in (
            _blk("h1_i", "ctgA", 1, 1500, 4000, 1, 1500),
            _blk("h1_i", "ctgB", 1, 250, 3000, 1250, 1500, pident=96.0),
            _blk("h2_12", "ctgB", 1, 1500, 3000, 1, 1500, pident=99.9),
            _blk("h2_12", "ctgA", 1, 500, 4000, 1, 500, pident=96.0),
            _blk("h2_lv", "ctgA", 1, 1500, 4000, 1, 1500),
        )
    ]
    hits = union_hits(
        rows,
        mincov=45.0,
        min_aligned_len=None,
        default_db="panel",
        assign=PhaseAssigner(PANEL, "panel"),
    )
    assert {hit.gene: hit.sequence for hit in hits} == {"h1_i": "ctgA", "h2_12": "ctgB"}
