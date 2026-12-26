"""Anchored allele sketches: the alignment-free tiebreak for antigen panels.

The measured facts these tests pin (see `scripts/salmonella/README.md`):

- a window's k-mers identify its allele far better than a BLAST HSP does, so a
  family whose alignment scores sit inside the margin can still be decided;
- a *whole genome* against an antigen's k-mer set cannot (it saturates), which is
  why the API takes a window;
- a margin near-tie names the winner's own formula (the sibling rides as a
  note) while an exact-score tie with no sketch decision stays a tie — the
  candidates are the honest answer when no mechanism chose.
"""

from __future__ import annotations

import json
from pathlib import Path

from gspec.align.sketch import (
    SKETCH_MARGIN,
    AlleleSketch,
    SketchIndex,
    antigen_scores,
    split_gene,
    window_kmers,
)
from gspec.cluster.core import GeneCall
from gspec.typing.serotype_engine import evaluate_serotype
from gspec.typing.serotype_models import (
    AntigenEntry,
    AntigenFamily,
    SerotypeDocumentV2,
    SerotypeFormula,
)

K = 21
GENE_A = "ACGTTGCAAGGCTTACGATCGATCGTAGCTAGGCTAACGTTAGGCATCGATCGTAGCTAGGCTAAC"
GENE_B = "ACGTTGCAAGGCTTACGATCGATCGTAGCTAGGCTAACGTTAGGCATCGATCGTAGCAAGGCTAAC"


def _codes(sequence: str) -> frozenset[int]:
    return window_kmers({"contig1": sequence}, "contig1", 1, len(sequence), K, pad=0)


def test_a_window_scores_the_allele_it_came_from() -> None:
    """Given a window that is allele A, When scored, Then A wins outright."""
    sketches = [
        AlleleSketch("h1", "a", _codes(GENE_A)),
        AlleleSketch("h1", "b", _codes(GENE_B)),
    ]
    scores = antigen_scores(_codes(GENE_A), sketches)
    assert scores["a"] == 1.0
    assert scores["b"] < scores["a"]


def test_an_antigen_scores_by_its_best_allele() -> None:
    """Two alleles of one antigen: the better one represents the antigen."""
    sketches = [
        AlleleSketch("h1", "a", _codes(GENE_A)),
        AlleleSketch("h1", "a", _codes(GENE_B[:40])),
        AlleleSketch("h1", "b", _codes(GENE_B)),
    ]
    scores = antigen_scores(_codes(GENE_A), sketches)
    assert scores["a"] == 1.0
    assert scores["a"] > scores["b"]


def test_a_window_with_no_shared_k_mers_scores_nothing() -> None:
    """An unrelated window names no antigen at all (no zero-score entries)."""
    unrelated = "TTTTAAAA" * 20
    assert antigen_scores(_codes(unrelated), [AlleleSketch("h1", "a", _codes(GENE_A))]) == {}


def test_split_gene_strips_allele_suffix_and_maps_underscores() -> None:
    """The allele sketch index and the screen annotation agree on the antigen
    key for suffixed alleles (`h1_e_h__3` -> (`h1`, `e,h`))."""
    assert split_gene("h1_e_h__3") == ("h1", "e,h")
    assert split_gene("o_J") == ("o", "J")


def test_the_index_groups_sketches_by_family() -> None:
    index = SketchIndex(
        k=K,
        families=(
            ("h1", (AlleleSketch("h1", "a", _codes(GENE_A)),)),
            ("o", (AlleleSketch("o", "B", _codes(GENE_B)),)),
        ),
    )
    assert [sketch.antigen for sketch in index.of("h1")] == ["a"]
    assert index.of("h2") == ()


def test_the_bitmask_layer_scores_identically_to_the_set_semantics() -> None:
    """``SketchIndex.scores``/``affinity`` are the fast path over the same
    arithmetic: over windows that match fully, partially, or not at all, the
    bitmask results equal the plain set-function results exactly."""
    from gspec.align.sketch import end_kmers, phase_affinity

    alleles = [
        AlleleSketch("h1", "a", _codes(GENE_A)),
        AlleleSketch("h1", "a", _codes(GENE_A[:40])),
        AlleleSketch("h1", "b", _codes(GENE_B)),
    ]
    index = SketchIndex(k=K, families=(("h1", tuple(alleles)),))
    windows = [
        _codes(GENE_A),  # a full allele
        _codes(GENE_A[:30] + GENE_B[30:]),  # a chimera of both
        _codes(GENE_B[:20]),  # a partial fragment
        _codes("TTTTAAAA" * 20),  # nothing shared
    ]
    for window in windows:
        assert index.scores("h1", window) == antigen_scores(window, alleles)
    ends = end_kmers({"contig1": GENE_A}, "contig1", 1, len(GENE_A), K)
    for window in windows:
        assert index.affinity("h1", window) == phase_affinity(window, alleles)
    assert index.affinity("h1", ends) == phase_affinity(ends, alleles)


def _call(identity: float, sketch: float | None = None) -> GeneCall:
    return GeneCall(
        gene_id="g",
        start=0,
        end=0,
        strand="+",
        coverage_pct=100.0,
        identity_pct=identity,
        verdict="present",
        sketch_pct=sketch,
    )


def _document() -> SerotypeDocumentV2:
    """Two H1 antigens inside the margin, each with its own serovar row."""
    return SerotypeDocumentV2(
        name="panel",
        control_gene=None,
        identity_floor=80.0,
        coverage_floor=60.0,
        margin=0.01,
        antigens=(
            AntigenFamily(key="o", entries=(AntigenEntry(name="C2", genes=("o_C2",)),)),
            AntigenFamily(
                key="h1",
                entries=(
                    AntigenEntry(name="e,h", genes=("h1_eh",)),
                    AntigenEntry(name="e,n,x", genes=("h1_enx",)),
                ),
            ),
            AntigenFamily(key="h2", entries=(AntigenEntry(name="1,2,7", genes=("h2_127",)),)),
        ),
        formulas=(
            SerotypeFormula(o="C2", h1="e,h", h2="1,2,7", serovar="Newport"),
            SerotypeFormula(o="C2", h1="e,n,x", h2="1,2,7", serovar="Other"),
        ),
    )


def test_the_sketch_breaks_a_margin_tie() -> None:
    """Given two antigens 0.005 apart in alignment but far apart in sketch,
    When the family is ranked, Then the sketch winner is the call — not a
    widened candidate list."""
    calls = {
        "o_C2": _call(100.0, 100.0),
        "h1_eh": _call(99.5, 100.0),
        "h1_enx": _call(100.0, 60.0),  # alignment winner, sketch loser
        "h2_127": _call(100.0, 100.0),
    }
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Newport"
    assert "formula C2:e,h:1,2,7" in call.notes


def test_a_tie_the_sketch_cannot_drop_names_the_leader_takes_its_row() -> None:
    """Both antigens inside the sketch margin: the sketch puts `e,h` ahead of
    the alignment winner (`e,n,x` at 1.0), `e,n,x` stays a near-tie note, and
    the leader's own formula row is the call — the sketch reorder is the whole
    point of the tiebreak, not a reason to refuse to name."""
    calls = {
        "o_C2": _call(100.0, 100.0),
        "h1_eh": _call(99.5, 100.0),
        "h1_enx": _call(100.0, 100.0 - 100 * SKETCH_MARGIN / 2),
        "h2_127": _call(100.0, 100.0),
    }
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Newport"
    # Graduated confidence (the subspecies work): a named call that needed a
    # resolution step — here the sketch reorder — reads "medium", not "low".
    assert call.confidence == "medium"
    assert any(note.startswith("H1 near-tie within 0.01: e,n,x") for note in call.notes)


def test_an_exact_score_tie_stays_a_candidate_list() -> None:
    """Two antigens at the SAME alignment score, no sketch: there is no winner
    to name, so the call is the candidate list — never declaration order."""
    calls = {
        "o_C2": _call(100.0),
        "h1_eh": _call(100.0),
        "h1_enx": _call(100.0),
        "h2_127": _call(100.0),
    }
    call = evaluate_serotype(calls, _document())
    assert call.phenotype is None
    assert call.confidence == "ambiguous"
    assert {entry.phenotype for entry in call.ambiguous} == {"Newport", "Other"}


def test_without_any_sketch_the_tie_names_the_winner() -> None:
    """A database that ships no sketches keeps the same doctrine: the margin
    sibling cannot block the winner's own row, it rides as a note."""
    calls = {
        "o_C2": _call(100.0),
        "h1_eh": _call(99.5),
        "h1_enx": _call(100.0),
        "h2_127": _call(100.0),
    }
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Other"
    assert any(note.startswith("H1 near-tie within 0.01: e,h") for note in call.notes)


def test_typing_reads_the_sketch_from_a_screen_document(tmp_path: Path) -> None:
    """Given a screen JSON report, When typing parses it, Then each gene call
    carries its anchored sketch score; the TSV twin cannot (frozen columns)."""
    from gspec.typing.input import read_typing_input

    document = {
        "schema": "gspec.report/1",
        "tool": {"name": "gspec", "version": "0.0.0"},
        "created_at": "2026-01-01T00:00:00Z",
        "params": {"db": "panel", "minid": 80.0, "mincov": 60.0, "threads": 1},
        "files": [
            {
                "file": "genome.fna",
                "hits": [
                    {
                        "sequence": "ctg1",
                        "start": 1,
                        "end": 1500,
                        "strand": "+",
                        "gene": "h1_e_h",
                        "coverage": "1-1500/1500",
                        "coverage_map": "==========",
                        "gaps": "0/0",
                        "coverage_pct": 100.0,
                        "identity_pct": 99.5,
                        "database": "panel",
                        "accession": "upstream:e,h",
                        "product": "antigen eh",
                        "resistance": "antigen",
                        "sketch_pct": 100.0,
                    }
                ],
            }
        ],
    }
    path = tmp_path / "screen.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    parsed = read_typing_input([path])
    (calls,) = parsed.files
    assert calls.calls["h1_e_h"].sketch_pct == 100.0
    assert calls.calls["h1_e_h"].subject_len == 1500


def _phase_document() -> SerotypeDocumentV2:
    """H1 `l,v`; H2 `l,v` (the cross-pool allele) versus `1,2` (the real fljB)."""
    return SerotypeDocumentV2(
        name="panel",
        control_gene=None,
        identity_floor=80.0,
        coverage_floor=60.0,
        margin=0.01,
        antigens=(
            AntigenFamily(key="o", entries=(AntigenEntry(name="C2", genes=("o_C2",)),)),
            AntigenFamily(key="h1", entries=(AntigenEntry(name="l,v", genes=("h1_l_v",)),)),
            AntigenFamily(
                key="h2",
                entries=(
                    AntigenEntry(name="l,v", genes=("h2_l_v",)),
                    AntigenEntry(name="1,2", genes=("h2_1_2",)),
                ),
            ),
        ),
        formulas=(
            SerotypeFormula(o="C2", h1="l,v", h2="l,v", serovar="CrossPhase"),
            SerotypeFormula(o="C2", h1="l,v", h2="1,2", serovar="TwoPhases"),
        ),
    )


def _phase_call(identity: float, contig: str | None, start: int, end: int) -> GeneCall:
    return GeneCall(
        gene_id="g",
        start=start,
        end=end,
        strand="+",
        coverage_pct=100.0,
        identity_pct=identity,
        verdict="present",
        contig=contig,
    )


def test_a_shared_phase_locus_goes_to_the_family_with_no_alternative() -> None:
    """Both pools score the same physical gene (SISTR ships `l,v` in `fliC` and
    `fljB`), and phase 2 has a gene of its own: phase 2 must use it."""
    calls = {
        "o_C2": _phase_call(99.9, "ctgC", 1, 1299),
        "h1_l_v": _phase_call(97.0, "ctgA", 6510, 8012),  # phase-1 gene
        "h2_l_v": _phase_call(99.5, "ctgA", 6510, 8012),  # same gene, phase-2 pool
        "h2_1_2": _phase_call(98.8, "ctgB", 13392, 14912),  # the real fljB
    }
    call = evaluate_serotype(calls, _phase_document())
    assert call.phenotype == "TwoPhases"
    assert "formula C2:l,v:1,2" in call.notes


def test_without_loci_the_phase_guard_does_nothing() -> None:
    """A frozen 15-column table carries no coordinates, so the LOCUS guard cannot
    fire. The duplicate-name rule still applies: `l,v` in both phases is not a
    serovar (no WHO row has H1 == H2), so the weaker phase is dropped and the
    fixture's impossible `C2:l,v:l,v` row is never reached."""
    calls = {
        "o_C2": _phase_call(99.9, None, 0, 0),
        "h1_l_v": _phase_call(97.0, None, 0, 0),
        "h2_l_v": _phase_call(99.5, None, 0, 0),
    }
    call = evaluate_serotype(calls, _phase_document())
    # H2 scores higher (99.5 % vs 97.0 %), so H2 survives and H1 is dropped.
    assert call.phenotype == "Salmonella C2:-:l,v (serovar not in the formula table)"
    assert any("repeats H2" in note for note in call.notes)


def _owner_document() -> SerotypeDocumentV2:
    """H1 `e,h` (the true `fliC`) with `e,n,x`/`z39`/`z` (which cross-react with
    `fljB`); H2 `1,2` plus the same `z` (both SISTR pools carry it)."""
    return SerotypeDocumentV2(
        name="panel",
        control_gene=None,
        identity_floor=80.0,
        coverage_floor=60.0,
        margin=0.01,
        antigens=(
            AntigenFamily(key="o", entries=(AntigenEntry(name="C2", genes=("o_C2",)),)),
            AntigenFamily(
                key="h1",
                entries=(
                    AntigenEntry(name="e,h", genes=("h1_e_h",)),
                    AntigenEntry(name="e,n,x", genes=("h1_e_n_x",)),
                    AntigenEntry(name="z39", genes=("h1_z39",)),
                    AntigenEntry(name="z", genes=("h1_z",)),
                ),
            ),
            AntigenFamily(
                key="h2",
                entries=(
                    AntigenEntry(name="1,2", genes=("h2_1_2",)),
                    AntigenEntry(name="z", genes=("h2_z",)),
                ),
            ),
        ),
        formulas=(
            SerotypeFormula(o="C2", h1="e,h", h2="1,2", serovar="Newport"),
            SerotypeFormula(o="C2", h1="e,n,x", h2="1,2", serovar="NotNewport"),
            SerotypeFormula(o="C2", h1="z39", h2="1,2", serovar="NotNewportEither"),
        ),
    )


def _locus_call(
    gene: str, identity: float, coverage: float, contig: str, start: int, end: int
) -> GeneCall:
    return GeneCall(
        gene_id=gene,
        start=start,
        end=end,
        strand="+",
        coverage_pct=coverage,
        identity_pct=identity,
        verdict="present",
        contig=contig,
    )


def test_a_near_identical_gene_owns_its_locus_against_cross_reactive_siblings() -> None:
    """One physical gene is one phase: `fljB` `1,2` at 99.9 % owns its locus, and
    the `fliC` pool's `z39`/`e,n,x` hits there are the conserved flagellin middle
    cross-reacting — they must not be named H1 however fully they align.

    Measured on 16 NCBI Newport genomes: the `fljB` locus scored `h1 z39` 96.4 %
    and `h1 e,n,x` 94.9 % over 100 % coverage, the true `fliC` `e,h` sat split
    across two contigs at 99.9 % over 90.2 % (0.90 by identity x coverage), and
    the genomes typed `6,8:z39:1,2` / `6,8:e,n,x:1,2` — serovars the formula
    table does not have. SISTR and SeqSero2 call them Newport.
    """
    calls = {
        "o_C2": _locus_call("o_C2", 100.0, 100.0, "ctgC", 1, 1340),
        "h2_1_2": _locus_call("h2_1_2", 99.93, 100.0, "ctgB", 14284, 15804),
        "h1_e_n_x": _locus_call("h1_e_n_x", 94.94, 100.0, "ctgB", 14284, 15804),
        "h1_z39": _locus_call("h1_z39", 96.41, 100.0, "ctgB", 14303, 15804),
        # Both pools carry `z`, so the locus also counts as a shared-antigen
        # one (the real panel does this on every contested flagellin locus);
        # those rules cannot settle it and the ownership fallback must.
        "h1_z": _locus_call("h1_z", 92.97, 100.0, "ctgB", 14284, 15804),
        "h2_z": _locus_call("h2_z", 84.0, 100.0, "ctgB", 14284, 15804),
        "h1_e_h": _locus_call("h1_e_h", 99.93, 90.2, "ctgA", 285648, 286769),
    }
    call = evaluate_serotype(calls, _owner_document())
    assert call.phenotype == "Newport"
    assert "formula C2:e,h:1,2" in call.notes


def test_a_hit_spliced_across_two_genes_joins_the_locus_of_its_anchor() -> None:
    """Union coverage is additive across contigs, so a reference that
    cross-reacts with the `fljB` gene AND matches the 5' piece of a split
    `fliC` (sitting at the start of another contig) reports 100 % coverage.

    Measured on NCBI Newport genomes: `h1 e,n,x` carried contigs
    `47,3` — the `fljB` gene on 47 plus the 239 bp `fliC` 5' piece on 3 —
    at 94.9 % over 100 % (0.95). The comma-joined contig made it a locus of
    its own that never entered the `fljB` contest, so it outranked the real
    `e,h` (0.90) after every honest cross-reaction had yielded. Every piece
    sat at the start of its own contig, so the anchor's contig cannot be
    told from the coordinates: the hit joins the contest on each of them.
    """
    calls = {
        "o_C2": _locus_call("o_C2", 100.0, 100.0, "ctgE", 1, 1340),
        "h2_1_2": _locus_call("h2_1_2", 99.93, 100.0, "ctgB", 1, 1520),
        "h1_e_n_x": _locus_call("h1_e_n_x", 94.94, 100.0, "ctgC,ctgB", 1, 1520),
        "h1_e_h": _locus_call("h1_e_h", 99.93, 90.2, "ctgC,ctgD", 1, 1122),
    }
    call = evaluate_serotype(calls, _owner_document())
    assert call.phenotype == "Newport"


def test_a_split_gene_that_keeps_its_own_locus_survives_the_cross_reaction_purge() -> None:
    """A hit unioned across contigs sits on every locus it has a block on, so
    the yielding rule must not delete it when its family keeps it elsewhere.

    Measured on an NCBI Newport genome: the real `fljB` `1,2` gene picked up
    the conserved 5' piece of the split `fliC` (it started its own contig) as
    an extra block, so the hit also sat on the `fliC` locus. Phase 2 yields
    that locus (it owns the `fljB` one); deleting the gene there erased `1,2`
    and the genome read `6,8:e,h:-`.
    """
    calls = {
        "o_C2": _locus_call("o_C2", 100.0, 100.0, "ctgD", 1, 1340),
        "h1_z39": _locus_call("h1_z39", 95.76, 100.0, "ctgB", 518, 1155),  # on the fljB gene
        "h2_1_2": _locus_call("h2_1_2", 99.85, 86.59, "ctgB,ctgA", 50, 1155),
        "h1_z": _locus_call("h1_z", 92.97, 100.0, "ctgA", 1, 1094),
        "h2_z": _locus_call("h2_z", 84.0, 100.0, "ctgA", 1, 1094),
        "h1_e_h": _locus_call("h1_e_h", 99.92, 86.49, "ctgC,ctgA", 1, 1094),
    }
    call = evaluate_serotype(calls, _owner_document())
    assert call.phenotype == "Newport"
    assert "formula C2:e,h:1,2" in call.notes


def test_a_contested_locus_stays_unresolved_inside_one_identity_tier() -> None:
    """The ownership rule is a tier test, not a comparison: two different
    antigens both below the near-identical bar (or both above it) resolve
    nothing — the locus is left to the ranker exactly as before."""
    below = {
        "o_C2": _locus_call("o_C2", 100.0, 100.0, "ctgC", 1, 1340),
        "h2_1_2": _locus_call("h2_1_2", 96.0, 100.0, "ctgB", 14284, 15804),
        "h1_e_n_x": _locus_call("h1_e_n_x", 94.94, 100.0, "ctgB", 14284, 15804),
    }
    # `e,n,x` is H1's only evidence: had the locus been taken from H1, the
    # phase would read `-` instead of the antigen the ranker keeps.
    assert evaluate_serotype(below, _owner_document()).phenotype == "NotNewport"
    above = {
        **below,
        "h2_1_2": _locus_call("h2_1_2", 99.93, 100.0, "ctgB", 14284, 15804),
        "h1_e_n_x": _locus_call("h1_e_n_x", 98.6, 100.0, "ctgB", 14284, 15804),
    }
    assert evaluate_serotype(above, _owner_document()).phenotype == "NotNewport"


def _wien_document() -> SerotypeDocumentV2:
    """H1 `b` with H2 `l,v`: the `b:l,v` row is Wien, the `b:-` row a phase-off `b` strain."""
    return SerotypeDocumentV2(
        name="panel",
        control_gene=None,
        identity_floor=80.0,
        coverage_floor=60.0,
        margin=0.01,
        antigens=(
            AntigenFamily(key="o", entries=(AntigenEntry(name="B", genes=("o_B",)),)),
            AntigenFamily(key="h1", entries=(AntigenEntry(name="b", genes=("h1_b",)),)),
            AntigenFamily(key="h2", entries=(AntigenEntry(name="l,v", genes=("h2_l_v",)),)),
        ),
        formulas=(
            SerotypeFormula(o="B", h1="b", h2="l,v", serovar="Wien"),
            SerotypeFormula(o="B", h1="b", h2="-", serovar="PhaseOff"),
        ),
    )


def test_a_half_covered_hit_inside_the_other_phases_whole_gene_is_a_cross_reaction() -> None:
    """A whole gene owns its locus over a half-covered hit of the other phase family,
    even when both clear the near-identical bar.

    Measured on eight Paratyphi B var. Java genomes: `fljB` `l,v` hit 98.23 % over
    52.63 % at 205998-206512, entirely inside the intact `fliC` `b` gene (100 % over
    100 % at 205025-206512, opposite strand) — an inverted repeat at the gene's end,
    not a phase-2 gene. Both owned the locus by identity, the ranker kept both, and
    the genomes typed Wien (`1,4,12,[27]:b:l,v`); the antigen tools find no second
    phase (`1,4,[5],12:b:-`).
    """
    calls = {
        "o_B": _locus_call("o_B", 100.0, 100.0, "ctgA", 1, 1299),
        "h1_b": _locus_call("h1_b", 100.0, 100.0, "ctgA", 205025, 206512),
        "h2_l_v": _locus_call("h2_l_v", 98.23, 52.63, "ctgA", 205998, 206512),
    }
    call = evaluate_serotype(calls, _wien_document())
    assert call.phenotype == "PhaseOff"
    assert "formula B:b:-" in call.notes


def test_a_truncated_gene_is_not_made_to_yield_to_a_less_identical_whole_hit() -> None:
    """The limit of the rule: a gene the assembly cut in half is still its family's
    own when it is meaningfully the more identical (`l,v` 100 % over 52 % against
    the other family's 98.2 % over 100 % on the same interval). Whole beats partial
    only up to the identity margin the ranker holds a partial hit to; it is not a
    licence to erase the more identical evidence."""
    calls = {
        "o_B": _locus_call("o_B", 100.0, 100.0, "ctgA", 1, 1299),
        "h1_b": _locus_call("h1_b", 98.2, 100.0, "ctgB", 1, 1500),
        "h2_l_v": _locus_call("h2_l_v", 100.0, 52.0, "ctgB", 1, 1500),
    }
    call = evaluate_serotype(calls, _wien_document())
    assert "H2: l,v via h2_l_v (100.00% id, 52.00% cov) (not a perfect match)" in call.notes
