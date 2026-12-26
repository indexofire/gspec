"""gspec.serotype/2: ranked antigen families + the formula table.

This is the shape a full Salmonella panel needs (tens of O groups, hundreds of
H alleles, thousands of O:H1:H2 rows). The tests pin the two steps that make it
work: the per-family ranking (near-identical alleles resolved by score and a
margin) and the formula lookup (monophasic rows use "-", so an unresolved phase
must look up as "-").

The importer tests run the upstream *parsers* on tiny inline fixtures: the real
SISTR/SeqSero2 databases are never committed (Apache-2.0 attribution and
GPL-2.0 separation, see the script docstring).
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from gspec.cluster.core import GeneCall
from gspec.dbcodec import decode_seqid
from gspec.errors import DatabaseError
from gspec.fasta import iter_fasta
from gspec.typing.serotype_engine import evaluate_serotype
from gspec.typing.serotype_models import (
    SerotypeDocumentV2,
    SerotypeFormula,
    read_serotype_document,
    unreachable_families,
    validate_serotype_references,
)

IMPORTER = Path(__file__).resolve().parents[1] / "scripts" / "salmonella" / "import_upstream.py"


def _import(*args: str) -> None:
    """Run the conversion CLI exactly as a curator would."""
    result = subprocess.run(
        [sys.executable, str(IMPORTER), *args], capture_output=True, text=True, check=False
    )
    assert result.returncode == 0, result.stderr


def _call(
    gene: str,
    *,
    identity: float = 100.0,
    coverage: float = 100.0,
    contig: str | None = None,
    start: int = 1,
    end: int = 600,
    phase: float | None = None,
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
        phase_pct=phase,
    )


def _document(**overrides: object) -> SerotypeDocumentV2:
    payload: dict[str, object] = {
        "schema": "gspec.serotype/2",
        "name": "sal_test",
        "control_gene": "invA",
        "identity_floor": 90.0,
        "coverage_floor": 60.0,
        "margin": 0.01,
        "antigens": [
            {
                "key": "o",
                "entries": [
                    {"name": "4", "genes": ["o_4"]},
                    {"name": "9", "genes": ["o_9"]},
                    {"name": "2", "genes": ["o_2"]},
                ],
            },
            {
                "key": "h1",
                "entries": [
                    {"name": "i", "genes": ["h1_i"]},
                    {"name": "g,m", "genes": ["h1_gm"]},
                    {"name": "a", "genes": ["h1_a"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        "formulas": [
            {"o": "4", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"},
            {"o": "9", "h1": "g,m", "h2": "-", "serovar": "Enteritidis"},
            {"o": "2", "h1": "a", "h2": "-", "serovar": "Paratyphi A"},
        ],
    }
    payload.update(overrides)
    return SerotypeDocumentV2.model_validate(payload)


def test_complete_formula_is_named() -> None:
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, _document())
    assert (call.phenotype, call.confidence) == ("Typhimurium", "high")
    assert "formula 4:i:1,2" in call.notes


def test_monophasic_serovar_looks_up_the_dash_row() -> None:
    """Enteritidis is tabulated with h2 "-", and a genome without the phase
    resolves to "-": the two must be the same token."""
    calls = {"invA": _call("invA"), "o_9": _call("o_9"), "h1_gm": _call("h1_gm")}
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Enteritidis"
    assert "formula 9:g,m:-" in call.notes


def test_near_identical_alleles_are_ranked_not_merged() -> None:
    """O:2 and O:9 references sit at ~99 % identity: the higher score wins and
    a narrow margin keeps them apart (the SeqSero2 tyr comparison, in data)."""
    calls = {
        "invA": _call("invA"),
        "o_2": _call("o_2", identity=100.0),
        "o_9": _call("o_9", identity=98.9),
        "h1_a": _call("h1_a"),
    }
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Paratyphi A"


def test_margin_tie_makes_the_family_ambiguous() -> None:
    """Two alleles inside the margin leave the family undecided, so the call
    falls back to the partial/unresolved path instead of picking one."""
    calls = {
        "invA": _call("invA"),
        "o_2": _call("o_2", identity=100.0),
        "o_9": _call("o_9", identity=99.9),  # closer than margin 0.01
        "h1_a": _call("h1_a"),
    }
    call = evaluate_serotype(calls, _document(margin=0.01))
    # The O family is undecided, so the lookup widens to every serogroup; only
    # one row pairs H:a, so the table still resolves it (SISTR's widening order).
    assert call.phenotype == "Paratyphi A"


def test_unknown_formula_reports_the_partial_template() -> None:
    calls = {"invA": _call("invA"), "o_4": _call("o_4"), "h1_a": _call("h1_a")}
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Salmonella 4:a:- (serovar not in the formula table)"


def test_missing_control_gene_falls_back() -> None:
    calls = {"o_4": _call("o_4"), "h1_i": _call("h1_i"), "h2_12": _call("h2_12")}
    call = evaluate_serotype(calls, _document())
    assert (call.phenotype, call.confidence) == ("Not Salmonella", "low")


def _widened_document() -> SerotypeDocumentV2:
    """Two rows whose H1 tokens only meet through a similarity class."""
    return _document(
        antigens=[
            {
                "key": "o",
                "entries": [{"name": "B", "genes": ["o_B"]}],
            },
            {
                "key": "h1",
                "entries": [
                    {"name": "z13,z28", "genes": ["h1_z13_z28"]},
                    {"name": "l,z13,[z28]", "genes": ["h1_never"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "B", "h1": "l,z13,[z28]", "h2": "1,2", "serovar": "Widened"},
            {"o": "B", "h1": "z13,z28", "h2": "1,2", "serovar": "Exact"},
        ],
        similarity_groups={"h1": (("z13,z28", "l,z13,[z28]"),)},
    )


def test_the_exact_formula_row_is_the_call() -> None:
    """The table carries the observed formula: that row IS the call, and the
    similarity class cannot import sibling rows the antigens never named.

    Measured on a Muenchen genome (`C2-C3:d:1,2`): widening the ``1,2`` token
    to its class also reached the `1,5` rows, so a four-candidate ambiguous
    call buried a formula the table carries verbatim."""
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_z13_z28": _call("h1_z13_z28"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, _widened_document())
    assert call.phenotype == "Exact"
    assert call.confidence == "high"
    assert not call.ambiguous


def test_widening_resolves_a_bracket_token() -> None:
    """Only the bracket token has a reference allele; its class mate resolves it."""
    document = _widened_document()
    document = document.model_copy(
        update={"formulas": tuple(row for row in document.formulas if row.serovar != "Exact")}
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_z13_z28": _call("h1_z13_z28"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Widened"


def test_widening_to_several_serovars_is_ambiguous() -> None:
    """Widening can match more than one row; gspec reports the candidates instead
    of pipe-joining them (SISTR's behaviour) or picking one."""
    document = _widened_document().model_copy(
        update={
            "formulas": (
                # No row carries the allele's own token, so widening decides; two
                # rows share the widened key, which is genuine ambiguity.
                SerotypeFormula(o="B", h1="l,z13,[z28]", h2="1,2", serovar="Widened"),
                SerotypeFormula(o="B", h1="l,z13,[z28]", h2="1,2", serovar="Other"),
            )
        }
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_z13_z28": _call("h1_z13_z28"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype is None
    assert call.confidence == "ambiguous"
    assert {entry.phenotype for entry in call.ambiguous} == {"Widened", "Other"}


def test_two_serovars_sharing_one_formula_keep_the_primary() -> None:
    """The table can list several serovars for one formula (57 keys do): the
    first-declared name is the call — the WHO table lists the common serovar
    first (`C2-C3:d:1,2` is Muenchen, then Virginia) — and the twin rides in
    RUNNER_UP with a note, instead of refusing to name the formula at all."""
    document = _widened_document().model_copy(
        update={
            "formulas": (
                SerotypeFormula(o="B", h1="z13,z28", h2="1,2", serovar="Exact"),
                SerotypeFormula(o="B", h1="z13,z28", h2="1,2", serovar="Twin"),
            )
        }
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_z13_z28": _call("h1_z13_z28"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Exact"
    assert call.runner_up is not None and call.runner_up.phenotype == "Twin"
    assert any("formula shared with Twin" in note for note in call.notes)


def _g_subfactor_document() -> SerotypeDocumentV2:
    """The Diguel (O:22) / Telelkebir (O:23) pair: one G:d:e,n,z15 formula."""
    return _document(
        antigens=[
            {"key": "o", "entries": [{"name": "G", "genes": ["o_G"]}]},
            {"key": "h1", "entries": [{"name": "d", "genes": ["h1_d"]}]},
            {"key": "h2", "entries": [{"name": "e,n,z15", "genes": ["h2_en_z15"]}]},
        ],
        formulas=[
            {"o": "G", "h1": "d", "h2": "e,n,z15", "serovar": "Diguel"},
            {"o": "G", "h1": "d", "h2": "e,n,z15", "serovar": "Telekebir"},
        ],
        o_subfactor={
            "o22_genes": ["o22_g1", "o22_g2", "o22_g3"],
            "o23_genes": ["o23_g1", "o23_g2", "o23_g3"],
            "pairs": [["Diguel", "Telekebir"]],
            "min_gap": 0.5,
        },
    )


def test_o22_o23_subfactor_breaks_a_shared_formula() -> None:
    """Diguel and Telelkebir share G:d:e,n,z15; only the dedicated O:22/O:23
    genes separate them, and they decide the tie the antigen references cannot."""
    calls = {
        "invA": _call("invA"),
        "o_G": _call("o_G"),
        "h1_d": _call("h1_d"),
        "h2_en_z15": _call("h2_en_z15"),
        "o23_g1": _call("o23_g1"),
        "o23_g2": _call("o23_g2"),
        "o23_g3": _call("o23_g3"),
    }
    call = evaluate_serotype(calls, _g_subfactor_document())
    assert call.phenotype == "Telekebir"
    assert call.runner_up is None
    assert any("O:22/O:23 sub-factor" in note for note in call.notes)


def test_o22_o23_subfactor_stays_ambiguous_when_the_gap_is_small() -> None:
    """One weak gene on each side is noise, not a verdict: the call stays with
    the formula's ambiguity instead of a lucky pick."""
    calls = {
        "invA": _call("invA"),
        "o_G": _call("o_G"),
        "h1_d": _call("h1_d"),
        "h2_en_z15": _call("h2_en_z15"),
        "o22_g1": _call("o22_g1", coverage=60.0),
        "o23_g1": _call("o23_g1", coverage=60.0),
    }
    call = evaluate_serotype(calls, _g_subfactor_document())
    assert call.phenotype == "Diguel"
    assert call.runner_up is not None and call.runner_up.phenotype == "Telekebir"
    assert any("not separated" in note for note in call.notes)


def test_special_check_annotates_the_decided_serovar() -> None:
    """oafA O5- is not an antigen: it annotates a Typhimurium call it can prove."""
    document = _document(
        special_checks=[
            {
                "serovar": "Typhimurium",
                "markers": ["oafA_o5minus"],
                "versus": ["oafA_full"],
                "note": "oafA deletion: Typhimurium O5- variant",
            }
        ]
    )
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12"),
        "oafA_o5minus": _call("oafA_o5minus"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Typhimurium"
    assert "oafA deletion: Typhimurium O5- variant" in call.notes


def test_special_check_when_absent_annotates_a_deletion() -> None:
    """``when: absent`` fires when the marker gene is missing entirely — the
    oafA-deletion O5- signal — and stays silent when the gene is present."""
    document = _document(
        special_checks=[
            {
                "serovar": "Typhimurium",
                "markers": ["oafA"],
                "versus": [],
                "when": "absent",
                "note": "oafA absent: O5- variant",
            }
        ]
    )
    base = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(dict(base), document)
    assert call.phenotype == "Typhimurium"
    assert "oafA absent: O5- variant" in call.notes

    call_with_gene = evaluate_serotype({**base, "oafA": _call("oafA")}, document)
    assert "oafA absent: O5- variant" not in call_with_gene.notes


def test_special_check_without_markers_annotates_the_decided_row() -> None:
    """A check with no marker is the row's own note: nothing to test, so it rides
    with the call whenever that serovar is the answer — and with no other.

    The unnamed formula ``I 1,4,[5],12:r:-`` is not a serovar, so the call stays
    the formula; what the literature calls strains of this formula (the
    monophasic variant of Heidelberg) is attached this way.
    """
    note = "strains of this formula are described as the monophasic variant of Heidelberg"
    checks: list[dict[str, object]] = [{"serovar": "Enteritidis", "markers": [], "note": note}]
    document = _document(special_checks=checks)
    enteritidis = {"invA": _call("invA"), "o_9": _call("o_9"), "h1_gm": _call("h1_gm")}
    call = evaluate_serotype(enteritidis, document)
    assert call.phenotype == "Enteritidis"
    assert note in call.notes

    typhimurium = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(typhimurium, document)
    assert call.phenotype == "Typhimurium"
    assert note not in call.notes


def test_special_check_without_markers_refuses_what_it_cannot_use() -> None:
    """``when`` and ``versus`` compare markers, and ``*`` needs one to speak: a
    marker-less check that declares any of them is an authoring mistake and is
    refused when the document is read."""
    check: dict[str, object] = {"serovar": "Enteritidis", "markers": [], "note": "x"}
    contradictions: tuple[dict[str, object], ...] = (
        {"when": "absent"},
        {"versus": ["h1_i"]},
        {"serovar": "*"},
    )
    for contradiction in contradictions:
        with pytest.raises(ValueError, match="without markers"):
            _document(special_checks=[{**check, **contradiction}])


def test_special_check_without_markers_must_name_a_formula_row() -> None:
    """Keyed by the serovar alone, a misspelled name would never fire: the
    reference check refuses it instead of dropping the note in silence."""
    genes = frozenset({"invA", "o_4", "o_9", "o_2", "h1_i", "h1_gm", "h1_a", "h2_12"})
    misspelled: list[dict[str, object]] = [{"serovar": "Enteritidis ", "markers": [], "note": "x"}]
    with pytest.raises(DatabaseError) as refused:
        validate_serotype_references(_document(special_checks=misspelled), genes)
    assert refused.value.code == "SEROTYPE_UNKNOWN_SEROVAR"

    named: list[dict[str, object]] = [{"serovar": "Enteritidis", "markers": [], "note": "x"}]
    validate_serotype_references(_document(special_checks=named), genes)


_ROWS: list[dict[str, object]] = [
    {"o": "4", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"},
    {"o": "9", "h1": "g,m", "h2": "-", "serovar": "Enteritidis"},
    {"o": "2", "h1": "a", "h2": "-", "serovar": "Paratyphi A"},
]


def test_a_row_no_genome_can_resolve_is_kept_and_marked() -> None:
    """A formula row whose token has no reference sequence (directly or through
    a similarity class) can never be called. It used to be dropped at
    conversion, which made the serovar vanish from the panel and from
    everything that reads names from it; it is kept now and marked
    ``unreachable``, and a callable row carries no mark."""
    document = _document(
        formulas=[
            *_ROWS,
            {"o": "4", "h1": "z91", "h2": "1,2", "serovar": "Mygdal", "unreachable": ["h1"]},
        ]
    )
    assert document.formulas[-1].unreachable == ("h1",)
    assert unreachable_families(document, document.formulas[-1]) == ("h1",)
    assert unreachable_families(document, document.formulas[0]) == ()
    assert document.formulas[0].unreachable == ()


def test_an_unreachable_mark_must_be_true() -> None:
    """The mark says "this row can never be called". A token that has a
    reference, that a similarity class reaches, or that is ``-`` can be
    resolved, so marking its family is refused when the document is read: a
    reference added later cannot leave a stale mark behind. An unresolvable row
    left unmarked is not an error — a panel may simply not record it."""
    with pytest.raises(ValueError, match="marked unreachable"):
        _document(formulas=[{**_ROWS[0], "unreachable": ["h2"]}])
    with pytest.raises(ValueError, match="marked unreachable"):
        _document(formulas=[{**_ROWS[1], "unreachable": ["h2"]}])
    with pytest.raises(ValueError, match="marked unreachable"):
        _document(
            similarity_groups={"h1": [["i", "z91"]]},
            formulas=[
                *_ROWS,
                {"o": "4", "h1": "z91", "h2": "1,2", "serovar": "Mygdal", "unreachable": ["h1"]},
            ],
        )
    unmarked = _document(
        formulas=[*_ROWS, {"o": "47", "h1": "z44", "h2": "z64", "serovar": "Quinhon"}]
    )
    assert unmarked.formulas[-1].unreachable == ()
    assert unreachable_families(unmarked, unmarked.formulas[-1]) == ("o", "h1", "h2")


def test_unreachable_families_are_listed_once_in_family_order() -> None:
    row: dict[str, object] = {"o": "47", "h1": "z44", "h2": "z64", "serovar": "Quinhon"}
    with pytest.raises(ValueError, match="in that order"):
        SerotypeFormula.model_validate({**row, "unreachable": ["h2", "o"]})
    with pytest.raises(ValueError, match="at most once"):
        SerotypeFormula.model_validate({**row, "unreachable": ["o", "o"]})
    assert SerotypeFormula.model_validate({**row, "unreachable": ["o", "h2"]}).unreachable == (
        "o",
        "h2",
    )


def test_an_unreachable_row_is_never_called() -> None:
    """Nothing a genome reads can reach such a row: its unresolvable token is
    never read, and an undecided O widens only to the declared serogroups."""
    document = _document(
        formulas=[
            *_ROWS,
            {"o": "4", "h1": "z91", "h2": "1,2", "serovar": "Mygdal", "unreachable": ["h1"]},
            {"o": "O:48", "h1": "i", "h2": "1,2", "serovar": "Toucra", "unreachable": ["o"]},
        ]
    )
    without_phase_1 = evaluate_serotype(
        {"invA": _call("invA"), "o_4": _call("o_4"), "h2_12": _call("h2_12")}, document
    )
    assert without_phase_1.phenotype != "Mygdal"
    without_o = evaluate_serotype(
        {"invA": _call("invA"), "h1_i": _call("h1_i"), "h2_12": _call("h2_12")}, document
    )
    assert without_o.phenotype == "Typhimurium"
    assert without_o.runner_up is None or without_o.runner_up.phenotype != "Toucra"


def test_non_enterica_subspecies_renders_numeric_formula() -> None:
    """A non-enterica subspecies is reported as ``NUMERAL O:H1:H2``, not as a
    serovar name from the enterica-only table."""
    document = _document(
        o_numeric={"indica": {"C1": "6,7"}, "enterica": {"X": "47"}},
        antigens=[
            {"key": "o", "entries": [{"name": "C1", "genes": ["o_C1"]}]},
            {"key": "h1", "entries": [{"name": "z41", "genes": ["h1_z41"]}]},
            {"key": "h2", "entries": [{"name": "1,7", "genes": ["h2_1_7"]}]},
        ],
        formulas=[{"o": "C1", "h1": "z41", "h2": "1,7", "serovar": "Koumra"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_C1": _call("o_C1"),
        "h1_z41": _call("h1_z41"),
        "h2_1_7": _call("h2_1_7"),
        "subspecies_indica": _call("subspecies_indica"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "VI 6,7:z41:1,7"
    assert call.antigenic_formula == "6,7:z41:1,7"
    assert any("subspecies indica" in note for note in call.notes)


def test_special_check_versus_compares_two_alleles() -> None:
    """The gntR dt SNP is an allele comparison: whichever probe scores higher
    names the variant, and the other is suppressed."""
    document = _document(
        special_checks=[
            {
                "serovar": "Paratyphi B",
                "markers": ["gntR_dtminus"],
                "versus": ["gntR_dtplus"],
                "note": "dt- allele (Paratyphi B var. Java)",
            },
            {
                "serovar": "Paratyphi B",
                "markers": ["gntR_dtplus"],
                "versus": ["gntR_dtminus"],
                "note": "dt+ allele (Paratyphi B var. L(+) tartrate+)",
            },
        ],
        formulas=[
            {"o": "4", "h1": "b", "h2": "1,2", "serovar": "Paratyphi B"},
        ],
        antigens=[
            {"key": "o", "entries": [{"name": "4", "genes": ["o_4"]}]},
            {"key": "h1", "entries": [{"name": "b", "genes": ["h1_b"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
    )
    base = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_b": _call("h1_b"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype({**base, "gntR_dtminus": _call("gntR_dtminus")}, document)
    assert call.phenotype == "Paratyphi B"
    assert any("dt- allele" in n for n in call.notes)
    assert not any("dt+ allele" in n for n in call.notes)

    call2 = evaluate_serotype({**base, "gntR_dtplus": _call("gntR_dtplus")}, document)
    assert any("dt+ allele" in n for n in call2.notes)
    assert not any("dt- allele" in n for n in call2.notes)


def test_variant_check_names_the_formula_by_its_allele() -> None:
    """``1,4,[5],12:b:-`` has no Kauffmann-White name: the gntR d-tartrate
    allele decides between Paratyphi B var. Java (dt+) and the classical
    Paratyphi B (dt-). With no allele read the call stays the formula and says
    why, rather than picking a name by declaration order."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {"key": "h1", "entries": [{"name": "b", "genes": ["h1_b"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "B", "h1": "b", "h2": "1,2", "serovar": "Paratyphi B"},
            {"o": "B", "h1": "b", "h2": "1,2", "serovar": "Paratyphi B var. Java"},
        ],
        variant_checks=[
            {
                "o": "B",
                "h1": "b",
                "h2": "-",
                "positive": "Paratyphi B var. Java",
                "negative": "Paratyphi B",
                "markers": ["gntR_dtplus"],
                "versus": ["gntR_dtminus"],
                "note_positive": "dt+ allele",
                "note_negative": "dt- allele",
                "note_undetermined": "dt allele undetermined",
            }
        ],
    )
    base = {"invA": _call("invA"), "o_B": _call("o_B"), "h1_b": _call("h1_b")}

    dt_plus = evaluate_serotype({**base, "gntR_dtplus": _call("gntR_dtplus")}, document)
    assert dt_plus.phenotype == "Paratyphi B var. Java"
    assert dt_plus.confidence == "medium"
    assert "dt+ allele" in dt_plus.notes
    assert dt_plus.runner_up is not None
    assert dt_plus.runner_up.phenotype == "Paratyphi B"

    dt_minus = evaluate_serotype({**base, "gntR_dtminus": _call("gntR_dtminus")}, document)
    assert dt_minus.phenotype == "Paratyphi B"
    assert "dt- allele" in dt_minus.notes

    undetermined = evaluate_serotype(base, document)
    assert undetermined.phenotype is not None
    assert "not in the formula table" in undetermined.phenotype
    assert "dt allele undetermined" in undetermined.notes


def test_variant_check_reads_the_h2_present_formula_too() -> None:
    """The H2 phase may be read (b:1,2) and the biotype still decides: the
    table carries both names for that formula, so the allele, not row order,
    must choose."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {"key": "h1", "entries": [{"name": "b", "genes": ["h1_b"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "B", "h1": "b", "h2": "1,2", "serovar": "Paratyphi B"},
            {"o": "B", "h1": "b", "h2": "1,2", "serovar": "Paratyphi B var. Java"},
        ],
        variant_checks=[
            {
                "o": "B",
                "h1": "b",
                "h2": "1,2",
                "positive": "Paratyphi B var. Java",
                "negative": "Paratyphi B",
                "markers": ["gntR_dtplus"],
                "versus": ["gntR_dtminus"],
                "note_positive": "dt+ allele",
                "note_negative": "dt- allele",
                "note_undetermined": "dt allele undetermined",
            }
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_b": _call("h1_b"),
        "h2_12": _call("h2_12"),
        "gntR_dtplus": _call("gntR_dtplus"),
    }
    assert evaluate_serotype(calls, document).phenotype == "Paratyphi B var. Java"


def test_a_near_tie_still_names_the_formula_with_a_visible_margin_note() -> None:
    """The margin keeps a sibling antigen alive (`g,m` at 0.9993 against `g,q`
    at 0.9987 — one SNP of difference on a real Enteritidis genome): the exact
    formula row is still the call, the sibling rides along as a note, and the
    winning allele's own identity/coverage is in the per-family note so the
    call is auditable without opening the screen table."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "9", "genes": ["o_9"]}]},
            {
                "key": "h1",
                "entries": [
                    {"name": "g,m", "genes": ["h1_gm"]},
                    {"name": "g,q", "genes": ["h1_gq"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_9": _call("o_9", identity=99.85),
        "h1_gm": _call("h1_gm", identity=99.93),
        "h1_gq": _call("h1_gq", identity=99.87),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Enteritidis"
    assert any(note.startswith("H1 near-tie within 0.01: g,q") for note in call.notes)
    assert any(note.startswith("H1: g,m via h1_gm (99.93% id, 100.00% cov)") for note in call.notes)


def _o_hit(
    gene: str, identity: float, *, contig: str, start: int, end: int, reference: int
) -> GeneCall:
    """An O-antigen hit with its place on the contig and its reference length."""
    return GeneCall(
        gene_id=gene,
        start=start,
        end=end,
        strand="+",
        coverage_pct=100.0,
        identity_pct=identity,
        verdict="present",
        subject_len=reference,
        contig=contig,
    )


def _two_gene_o_document() -> SerotypeDocumentV2:
    """Two O groups 0.3 % apart, each met by a reference of its own length."""
    return _document(
        antigens=[
            {
                "key": "o",
                "entries": [
                    {"name": "F", "genes": ["o_F"], "locus": "wzx"},
                    {"name": "C1", "genes": ["o_C1"], "locus": "wzx"},
                ],
            },
            {"key": "h1", "entries": [{"name": "k", "genes": ["h1_k"]}]},
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[
            {"o": "F", "h1": "k", "h2": "1,5", "serovar": "Abaetetuba"},
            {"o": "C1", "h1": "k", "h2": "1,5", "serovar": "Thompson"},
        ],
    )


def test_o_reference_length_is_evidence_only_between_hits_on_one_gene() -> None:
    """A longer reference outranks a shorter one only where both sit on the same
    gene: there it shows more of that gene. On two different genes each hit is
    the whole of its own gene, the length is the locus's, and the more identical
    hit leads (measured on an O:11 reference strain: an O:11 reference at 100 %
    over 1080 bp lost to O:6,7 at 99.72 % over 1445 bp on a gene 6 kb away)."""
    document = _two_gene_o_document()
    phases = {"invA": _call("invA"), "h1_k": _call("h1_k"), "h2_15": _call("h2_15")}
    apart = {
        "o_F": _o_hit("o_F", 100.0, contig="c", start=100, end=1179, reference=1080),
        "o_C1": _o_hit("o_C1", 99.72, contig="c", start=6441, end=7885, reference=1445),
    }
    call = evaluate_serotype({**phases, **apart}, document)
    assert call.phenotype == "Abaetetuba"
    assert any(note.startswith("O near-tie within 0.01: C1") for note in call.notes)

    together = {
        "o_F": _o_hit("o_F", 100.0, contig="c", start=366, end=1445, reference=1080),
        "o_C1": _o_hit("o_C1", 99.5, contig="c", start=1, end=1445, reference=1445),
    }
    call = evaluate_serotype({**phases, **together}, document)
    assert call.phenotype == "Thompson"


def _two_locus_o_document() -> SerotypeDocumentV2:
    """One O gene met by group E1 and another met by group E4, as for O:3,10
    against O:1,3,19: the first gene is shared and leans E1, the second is an
    E4 reference exactly."""
    return _document(
        antigens=[
            {
                "key": "o",
                "entries": [
                    {"name": "E1", "genes": ["o_E1_shared"], "locus": "wzx"},
                    {"name": "E4", "genes": ["o_E4_specific"], "locus": "wzy"},
                ],
            },
            {"key": "h1", "entries": [{"name": "k", "genes": ["h1_k"]}]},
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[
            {"o": "E1", "h1": "k", "h2": "1,5", "serovar": "Alpha"},
            {"o": "E4", "h1": "k", "h2": "1,5", "serovar": "Beta"},
        ],
    )


def test_o_genes_that_disagree_are_reconciled_by_identity_not_by_length() -> None:
    """The two O genes name different groups: the more identical hit settles it,
    however long its reference is, and a lead inside the margin keeps both names
    live. Gene length belongs to the locus (wzx genes are ~1.1 kb, wzy ~1.5 kb),
    so score x length let the longer reference win every such disagreement
    (measured on a Senftenberg reference strain: an E4 hit at 100 % over 1191 bp
    lost to E1 at 99.87 % over 1539 bp)."""
    document = _two_locus_o_document()
    phases = {"invA": _call("invA"), "h1_k": _call("h1_k"), "h2_15": _call("h2_15")}
    shared = _o_hit("o_E1_shared", 99.87, contig="c", start=100, end=1638, reference=1539)
    specific = _o_hit("o_E4_specific", 100.0, contig="c", start=1820, end=3010, reference=1191)

    call = evaluate_serotype({**phases, "o_E1_shared": shared, "o_E4_specific": specific}, document)
    assert call.phenotype == "Beta"
    assert any(note.startswith("O near-tie within 0.01: E1") for note in call.notes)

    weaker = _o_hit("o_E1_shared", 98.5, contig="c", start=100, end=1638, reference=1539)
    call = evaluate_serotype({**phases, "o_E1_shared": weaker, "o_E4_specific": specific}, document)
    assert call.phenotype == "Beta"
    assert not any(note.startswith("O near-tie") for note in call.notes)


def _g_m_class_document(montevideo: bool) -> SerotypeDocumentV2:
    """The phase-1 antigens of the ``g,m`` class, with and without the row a
    ``g,m,s`` call is really about."""
    rows: list[dict[str, str]] = [
        {"o": "C1", "h1": "f,g", "h2": "-", "serovar": "Rissen"},
        {"o": "C1", "h1": "g,m,[t]", "h2": "-", "serovar": "Othmarschen"},
        {"o": "C1", "h1": "g,s,q", "h2": "-", "serovar": "Plumaugat"},
        {"o": "C1", "h1": "m,t", "h2": "-", "serovar": "Oranienburg"},
    ]
    if montevideo:
        rows.insert(0, {"o": "C1", "h1": "g,m,[p],s", "h2": "-", "serovar": "Montevideo"})
    return _document(
        antigens=[
            {"key": "o", "entries": [{"name": "C1", "genes": ["o_C1"]}]},
            {"key": "h1", "entries": [{"name": "g,m,s", "genes": ["h1_gms"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=rows,
        similarity_groups={"h1": [["g,m,s", "f,g", "g,m,[t]", "g,s,q", "m,t"]]},
    )


def test_a_candidate_must_carry_every_detected_factor() -> None:
    """Between the exact row and the similarity class sits the factor rule: a
    row is the same antigen when its factors are the detected ones, bracketed
    (optional) factors aside. ``6,7:g,m,s:-`` is Montevideo (``g,m,[p],s``) and
    nobody else — Rissen is ``f,g``, Othmarschen ``g,m,[t]``, Plumaugat
    ``g,s,q`` and Oranienburg ``m,t``: each lacks a detected factor, and only
    the class pass, which carries them as cross-reacting relatives, ever
    reached them (measured: the Montevideo reference strains stayed unnamed
    behind those four)."""
    calls = {"invA": _call("invA"), "o_C1": _call("o_C1"), "h1_gms": _call("h1_gms")}
    call = evaluate_serotype(calls, _g_m_class_document(montevideo=True))
    assert call.phenotype == "Montevideo"
    assert call.confidence == "medium"
    assert any(note.startswith("matched on its factors") for note in call.notes)

    # Without that row the class pass still runs, relatives and all.
    call = evaluate_serotype(calls, _g_m_class_document(montevideo=False))
    assert call.phenotype is None
    assert {entry.phenotype for entry in call.ambiguous} == {
        "Rissen",
        "Othmarschen",
        "Plumaugat",
        "Oranienburg",
    }


def test_an_optional_factor_detected_is_still_that_antigen() -> None:
    """The rule reads both ways: a bracketed factor the engine did detect
    (``g,m,s,t`` against the row ``g,m,[s],t``) is the same antigen, while a
    row without that factor at all is not a candidate."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "C1", "genes": ["o_C1"]}]},
            {"key": "h1", "entries": [{"name": "g,m,s,t", "genes": ["h1_gmst"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "C1", "h1": "g,m,[s],t", "h2": "-", "serovar": "Othmarschen"},
            {"o": "C1", "h1": "g,m,t", "h2": "-", "serovar": "Tyresoe"},
        ],
        similarity_groups={"h1": [["g,m,s,t", "g,m,t", "g,m,[s],t"]]},
    )
    call = evaluate_serotype(
        {"invA": _call("invA"), "o_C1": _call("o_C1"), "h1_gmst": _call("h1_gmst")}, document
    )
    assert call.phenotype == "Othmarschen"


def test_an_absent_phase_is_not_an_optional_only_phase() -> None:
    """The rule reads a phase that WAS detected. An absent phase is matched to
    the ``-`` row only: a row whose phase is optional throughout (``[1,7]``)
    stays with the class pass and its alias rows, as before."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "D1", "genes": ["o_D1"]}]},
            {"key": "h1", "entries": [{"name": "g,m", "genes": ["h1_gm"]}]},
            {"key": "h2", "entries": [{"name": "1,7", "genes": ["h2_17"]}]},
        ],
        formulas=[{"o": "D1", "h1": "g,m", "h2": "[1,7]", "serovar": "Enteritidis"}],
    )
    call = evaluate_serotype(
        {"invA": _call("invA"), "o_D1": _call("o_D1"), "h1_gm": _call("h1_gm")}, document
    )
    assert call.phenotype == "Salmonella D1:g,m:- (serovar not in the formula table)"


def test_loader_dispatches_on_the_schema_tag(tmp_path: Path) -> None:
    path = tmp_path / "serotype.json"
    path.write_text(json.dumps(_document().model_dump(by_alias=True)), encoding="utf-8")
    document = read_serotype_document(path)
    assert isinstance(document, SerotypeDocumentV2)

    path.write_text(json.dumps({"schema": "gspec.serotype/9", "name": "x"}), encoding="utf-8")
    with pytest.raises(Exception, match="unsupported serotype schema tag"):
        read_serotype_document(path)


def test_imported_bundle_is_discoverable_and_attributed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """``--bundle`` produces a wheel-eligible bundle: `gspec.bundled` discovers it,
    its metadata parses, and the Apache-2.0 attribution is carried verbatim
    (AGENTS.md §6 gate 1) while SeqSero2 (GPL-2.0) is refused outright."""
    from gspec.db.bundled import bundled_databases

    sistr = tmp_path / "sistr"
    (sistr / "antigens").mkdir(parents=True)
    (sistr / "antigens" / "wzy.fasta").write_text(
        ">ref|gene|O:4\n" + "ACGT" * 200 + "\n", encoding="utf-8"
    )
    (sistr / "antigens" / "fliC.fasta").write_text(
        ">ref|gene|i\n" + "TTTT" * 200 + "\n", encoding="utf-8"
    )
    table = tmp_path / "table.csv"
    table.write_text("Serovar,Serogroup,H1,H2\nTyphimurium,O:4,i,-\n", encoding="utf-8")

    root = tmp_path / "bundles"
    dest = root / "sen_sero"
    _import(
        "sistr",
        "--source",
        str(sistr),
        "--dest",
        str(dest),
        "--name",
        "sen_sero",
        "--formulas",
        str(table),
        "--bundle",
    )
    monkeypatch.setattr("gspec.db.bundled.BUNDLED_ROOT", root)
    found = {database.name: database for database in bundled_databases()}
    assert "sen_sero" in found
    metadata = found["sen_sero"].metadata
    assert metadata.license == "Apache-2.0"
    assert "PHAC-NML" in metadata.attribution
    assert "15078586" in metadata.attribution
    assert (dest / "screen.json").is_file()

    result = subprocess.run(
        [
            sys.executable,
            str(IMPORTER),
            "seqsero2",
            "--source",
            str(sistr / "antigens" / "fliC.fasta"),
            "--dest",
            str(tmp_path / "db_seqsero"),
            "--name",
            "sal_seqsero",
            "--formulas",
            str(table),
            "--bundle",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode != 0
    assert "GPL-2.0" in result.stderr


def test_importer_parses_both_upstream_layouts(tmp_path: Path) -> None:
    """The parsers handle SISTR's ``...|<antigen>`` ids and SeqSero2's
    ``fliC_<antigen>_...``/``O-<group>_wzy__<len>`` ids, and build a /2 document."""
    sistr = tmp_path / "sistr"
    (sistr / "antigens").mkdir(parents=True)
    (sistr / "antigens" / "wzy.fasta").write_text(
        ">ref|gene|O:4\n" + "ACGT" * 200 + "\n>ref|gene|O:9\n" + "ACGT" * 200 + "\n",
        encoding="utf-8",
    )
    (sistr / "antigens" / "fliC.fasta").write_text(
        ">ref|gene|i\n" + "TTTT" * 200 + "\n", encoding="utf-8"
    )
    (sistr / "antigens" / "fljB.fasta").write_text(
        ">ref|gene|1,2\n" + "GGGG" * 200 + "\n", encoding="utf-8"
    )
    table = sistr / "table.csv"
    table.write_text(
        "Serovar,Serogroup,H1,H2\nTyphimurium,O:4,i,1,2\n",
        encoding="utf-8",
    )
    dest = tmp_path / "db_sistr"
    _import(
        "sistr",
        "--source",
        str(sistr),
        "--dest",
        str(dest),
        "--name",
        "sal_sistr",
        "--formulas",
        str(table),
    )
    from gspec.db.core import discover_databases
    from gspec.records import read_manifest, read_records

    document = json.loads((dest / "serotype.json").read_text(encoding="utf-8"))
    assert document["schema"] == "gspec.serotype/2"
    assert [entry["name"] for entry in document["antigens"][0]["entries"]] == ["O:4", "O:9"]
    assert (dest / "sequences").read_text(encoding="utf-8").count(">") == 4
    manifest = read_manifest(dest / "gspec-manifest.json")
    assert manifest.name == "sal_sistr" and manifest.n_records == 4
    assert manifest.license == "Apache-2.0"
    assert "indexofire@gmail.com" in (manifest.note or "")
    assert len(tuple(read_records(dest / "records.jsonl"))) == 4
    assert "db_sistr" in {database.name for database in discover_databases(tmp_path)}

    seqsero = tmp_path / "H_and_O_and_specific_genes.fasta"
    seqsero.write_text(
        ">fliC_i_Typhimuriumstr_AUQT01000018_r,i__1476\n" + "AAAA" * 200 + "\n"
        ">fljB_1,2_Saintpaulstr_AYDS01000021_1__1511\n" + "CCCC" * 200 + "\n"
        ">O-9,46_wzy__1191\n" + "GGGG" * 200 + "\n"
        ">tyr-O-2__608\n" + "TTTT" * 200 + "\n"
        ">O-1,3,19_not_in_3,10__130\n" + "ACGT" * 30 + "\n",
        encoding="utf-8",
    )
    dest2 = tmp_path / "db_seqsero"
    _import(
        "seqsero2",
        "--source",
        str(seqsero),
        "--dest",
        str(dest2),
        "--name",
        "sal_seqsero",
        "--formulas",
        str(table),
    )
    document2 = json.loads((dest2 / "serotype.json").read_text(encoding="utf-8"))
    families = {
        family["key"]: [entry["name"] for entry in family["entries"]]
        for family in document2["antigens"]
    }
    assert families["h1"] == ["i"]
    assert families["h2"] == ["1,2"]
    assert families["o"] == ["2", "9,46"]
    assert document2["formulas"][0]["serovar"] == "Typhimurium"
    manifest2 = read_manifest(dest2 / "gspec-manifest.json")
    assert manifest2.name == "sal_seqsero" and manifest2.n_records == 4
    assert "GPL-2.0" in (manifest2.license or "")


COMPLETE = Path(__file__).resolve().parents[1] / "scripts" / "salmonella" / "complete_formulas.py"
ADD_REFERENCES = (
    Path(__file__).resolve().parents[1] / "scripts" / "salmonella" / "add_antigen_references.py"
)


def _run(script: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(script), *args], capture_output=True, text=True, check=False
    )


def _sistr_fixture(tmp_path: Path, table: str) -> Path:
    """A tiny SISTR data directory: two O groups, one phase-1 allele, one phase-2
    allele, and the real column layout of the WHO-2007 table."""
    sistr = tmp_path / "sistr"
    (sistr / "antigens").mkdir(parents=True)
    (sistr / "antigens" / "wzy.fasta").write_text(
        ">ref|gene|O:4\n" + "ACGT" * 200 + "\n>ref|gene|O:9\n" + "ACGT" * 200 + "\n",
        encoding="utf-8",
    )
    (sistr / "antigens" / "fliC.fasta").write_text(
        ">ref|gene|i\n" + "TTTT" * 200 + "\n", encoding="utf-8"
    )
    (sistr / "antigens" / "fljB.fasta").write_text(
        ">ref|gene|1,2\n" + "GGGG" * 200 + "\n", encoding="utf-8"
    )
    (sistr / "Salmonella-serotype_serogroup_antigen_table-WHO_2007.csv").write_text(
        table, encoding="utf-8"
    )
    return sistr


WHO_HEADER = "Serovar,O_antigen,H1,H2,H_other,Serogroup,can_h2_be_missing,subspecies\n"
SUPPLEMENT_TABLE = (
    "# source: the scheme, for the test\n"
    "serovar\tserogroup\to_antigen\th1\th2\n"
    "Midway\tO:4\t4\ti\t1,2\n"
    "Oxford\tO:4\t[4]\ta\t1,7\n"
    "Typhimurium\tO:4\t4\ti\t1,2\n"
)


def test_importer_keeps_an_unresolvable_row_and_marks_it(tmp_path: Path) -> None:
    """A formula row whose antigen has no reference sequence can never be
    called. It used to be dropped at conversion, which made the serovar vanish
    from the panel and from everything that reads names from it. It is kept
    now, marked ``unreachable``, a callable row carries no mark, and the
    bundle's caveats say how many and which."""
    sistr = _sistr_fixture(
        tmp_path,
        WHO_HEADER
        + 'Typhimurium,4,i,"1,2",,O:4,TRUE,enterica\n'
        + 'Mygdal,"4,12",z91,-,,O:4,FALSE,enterica\n'
        + 'Toucra,48,z,"1,5",,O:48,FALSE,enterica\n',
    )
    dest = tmp_path / "db"
    _import("sistr", "--source", str(sistr), "--dest", str(dest), "--name", "sal_sistr", "--bundle")
    raw = json.loads((dest / "serotype.json").read_text(encoding="utf-8"))
    assert "unreachable" not in raw["formulas"][0]  # Typhimurium is callable
    document = read_serotype_document(dest / "serotype.json")
    assert isinstance(document, SerotypeDocumentV2)
    marks = {row.serovar: row.unreachable for row in document.formulas}
    assert marks == {"Typhimurium": (), "Mygdal": ("h1",), "Toucra": ("o", "h1")}
    caveats = json.loads((dest / "bundled.json").read_text(encoding="utf-8"))["guidance"]["caveats"]
    kept = next(text for text in caveats if "carry" in text)
    assert "2 upstream serovar rows" in kept and "Mygdal" in kept and "Toucra" in kept
    assert not any("dropped" in text for text in caveats)


def test_importer_appends_the_supplement_after_the_upstream_rows(tmp_path: Path) -> None:
    """Names the upstream table lacks come from a curated supplement and go
    after the upstream rows: a formula the two share keeps its upstream serovar
    as the call, the new one rides in RUNNER_UP. A name upstream already has is
    not added twice; the supplement's O formula lands in ``serovar_o``; its
    ``# source:`` line is required and travels into the notes."""
    sistr = _sistr_fixture(tmp_path, WHO_HEADER + 'Typhimurium,4,i,"1,2",,O:4,TRUE,enterica\n')
    supplement = tmp_path / "supplement.tsv"
    supplement.write_text(SUPPLEMENT_TABLE, encoding="utf-8")
    dest = tmp_path / "db"
    _import(
        "sistr",
        "--source",
        str(sistr),
        "--dest",
        str(dest),
        "--name",
        "sal_sistr",
        "--supplement",
        str(supplement),
        "--bundle",
    )
    document = read_serotype_document(dest / "serotype.json")
    assert isinstance(document, SerotypeDocumentV2)
    assert [row.serovar for row in document.formulas] == [
        "Typhimurium",
        "Typhimurium",
        "Midway",
        "Oxford",
    ]
    assert [row.unreachable for row in document.formulas] == [(), (), (), ("h1", "h2")]
    assert document.serovar_o["Midway"] == "4" and document.serovar_o["Oxford"] == "[4]"
    gene = {(f.key, e.name): e.genes[0] for f in document.antigens for e in f.entries}
    call = evaluate_serotype(
        {
            gene[("o", "O:4")]: _call(gene[("o", "O:4")]),
            gene[("h1", "i")]: _call(gene[("h1", "i")]),
            gene[("h2", "1,2")]: _call(gene[("h2", "1,2")]),
        },
        document,
    )
    assert call.phenotype == "Typhimurium"
    assert call.runner_up is not None and call.runner_up.phenotype == "Midway"
    info = json.loads((dest / "info.json").read_text(encoding="utf-8"))
    assert "2 formula row(s) were added by gspec curation" in info["note"]
    assert "the scheme, for the test" in info["note"]
    assert "4 serovar formulas" in info["description"]

    anonymous = tmp_path / "anonymous.tsv"
    anonymous.write_text(
        SUPPLEMENT_TABLE.replace("# source: the scheme, for the test\n", ""), encoding="utf-8"
    )
    refused = _run(
        IMPORTER,
        "sistr",
        "--source",
        str(sistr),
        "--dest",
        str(tmp_path / "refused"),
        "--name",
        "sal_sistr",
        "--supplement",
        str(anonymous),
    )
    assert refused.returncode != 0 and "'# source:' line" in refused.stderr


#: a curated reference for an antigen the fixture has none for: phase 1 ``z91``
Z91_SEQUENCE = "ACGTTGCAGGCATCTA" * 40
REFERENCE: dict[str, str] = {
    "family": "h1",
    "antigen": "z91",
    "accession": "insdc:AY000000.1",
    "serovar": "Mygdal",
    "source": "GenBank AY000000.1: fliC of the scheme's reference strain",
    "citation": "Nobody 2026: the record's publication",
    "note": "nearest declared antigen i, 90 % identity",
    "sequence": Z91_SEQUENCE,
}
REFERENCES_DOCUMENT: dict[str, object] = {
    "schema": "gspec.antigen_references/1",
    "references": [REFERENCE],
}
CROSS_LABEL_DOCUMENT = {
    "schema": "gspec.cross_labels/1",
    "groups": {"o": [["O:4", "O:48"]]},
    "pairs": [{"family": "o", "first": "O:4", "second": "O:48", "note": "one O group, two names"}],
}


def _write_json(path: Path, payload: object) -> Path:
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def test_importer_adds_curated_references_with_their_provenance(tmp_path: Path) -> None:
    """A reference gspec curated for an antigen upstream has none for (an INSDC
    record, with its citation) rides the bundle under its own accession: the
    row that names the antigen becomes reachable, the k-mer substrate gains the
    antigen's set, and ``info.json`` / ``bundled.json`` say which records are
    gspec's, where they came from and how far each sits from the nearest
    declared antigen. A reference without its provenance is refused."""
    sistr = _sistr_fixture(
        tmp_path,
        WHO_HEADER
        + 'Typhimurium,4,i,"1,2",,O:4,TRUE,enterica\n'
        + 'Mygdal,"4,12",z91,-,,O:4,FALSE,enterica\n'
        + 'Toucra,48,z,"1,5",,O:48,FALSE,enterica\n',
    )
    references = _write_json(tmp_path / "references.json", REFERENCES_DOCUMENT)
    dest = tmp_path / "db"
    _import(
        "sistr",
        "--source",
        str(sistr),
        "--dest",
        str(dest),
        "--name",
        "sal_sistr",
        "--bundle",
        "--kmerdb",
        "15",
        "--antigen-references",
        str(references),
    )
    document = read_serotype_document(dest / "serotype.json")
    assert isinstance(document, SerotypeDocumentV2)
    assert {row.serovar: row.unreachable for row in document.formulas} == {
        "Typhimurium": (),
        "Mygdal": (),
        "Toucra": ("o", "h1"),
    }
    h1 = next(family for family in document.antigens if family.key == "h1")
    assert [(entry.name, entry.genes) for entry in h1.entries if entry.name == "z91"] == [
        ("z91", ("h1_z91",))
    ]
    records = {
        decode_seqid(record.id, "sal_sistr"): record.sequence
        for record in iter_fasta(dest / "sequences")
    }
    (header,) = [key for key in records if key.gene == "h1_z91"]
    assert records[header] == Z91_SEQUENCE
    assert header.accession == "insdc:AY000000.1" and header.function == "antigen"
    # the record sits in its family's block, after the last upstream h1 record
    order = [decode_seqid(record.id, "sal_sistr").gene for record in iter_fasta(dest / "sequences")]
    assert order.index("h1_i") < order.index("h1_z91") < order.index("h2_1_2")
    sets = json.loads((dest / "kmer.json").read_text(encoding="utf-8"))["sets"]
    assert "acc=insdc:AY000000.1" in sets["h1_z91"]["of"]
    assert any("gene=h1_z91" in other for other in sets["h1_i"]["against"])
    bundle = json.loads((dest / "bundled.json").read_text(encoding="utf-8"))
    caveats = bundle["guidance"]["caveats"]
    caveat = next(text for text in caveats if "antigen reference(s) are gspec-curated" in text)
    for expected in ("insdc:AY000000.1", "h1 z91", "Mygdal", "nearest declared antigen i"):
        assert expected in caveat
    assert any(
        entry["citation"] == "Nobody 2026: the record's publication"
        for entry in bundle["guidance"]["references"]
    )
    note = json.loads((dest / "info.json").read_text(encoding="utf-8"))["note"]
    assert "1 antigen reference(s) are gspec-curated, not upstream: insdc:AY000000.1" in note

    refusals: list[tuple[dict[str, object], str]] = [
        ({**REFERENCE, "citation": ""}, "missing ['citation']"),
        ({**REFERENCE, "sequence": "ACGTN" * 100}, "ACGT only"),
        ({**REFERENCES_DOCUMENT, "schema": "gspec.other/1"}, "gspec.antigen_references/1"),
    ]
    for broken, message in refusals:
        document = (
            broken if "references" in broken else {**REFERENCES_DOCUMENT, "references": [broken]}
        )
        path = _write_json(tmp_path / "broken.json", document)
        refused = subprocess.run(
            [
                sys.executable,
                str(IMPORTER),
                "sistr",
                "--source",
                str(sistr),
                "--dest",
                str(tmp_path / "refused"),
                "--name",
                "sal_sistr",
                "--antigen-references",
                str(path),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert refused.returncode != 0 and message in refused.stderr, (message, refused.stderr)


def test_in_place_update_matches_a_fresh_import(tmp_path: Path) -> None:
    """The bundled panel cannot be imported again to gain a curated reference
    or an audited class (it carries edits a fresh import would lose), so
    ``add_antigen_references.py`` applies both to the converted panel in place.
    What it writes — the antigen entry, the appended record, the class, the
    marks, the k-mer set — is what the importer produces with the same inputs,
    and a second run changes nothing."""
    sistr = _sistr_fixture(
        tmp_path,
        WHO_HEADER
        + 'Typhimurium,4,i,"1,2",,O:4,TRUE,enterica\n'
        + 'Mygdal,"4,12",z91,-,,O:4,FALSE,enterica\n'
        + 'Toucra,48,z,"1,5",,O:48,FALSE,enterica\n',
    )
    references = _write_json(tmp_path / "references.json", REFERENCES_DOCUMENT)
    cross_labels = _write_json(tmp_path / "cross_labels.json", CROSS_LABEL_DOCUMENT)
    fresh = tmp_path / "fresh"
    _import(
        "sistr",
        "--source",
        str(sistr),
        "--dest",
        str(fresh),
        "--name",
        "sal_sistr",
        "--bundle",
        "--kmerdb",
        "15",
        "--antigen-references",
        str(references),
        "--cross-labels",
        str(cross_labels),
    )
    staged = tmp_path / "staged"
    _import(
        "sistr",
        "--source",
        str(sistr),
        "--dest",
        str(staged),
        "--name",
        "sal_sistr",
        "--bundle",
        "--kmerdb",
        "15",
    )
    args = (
        "--dest",
        str(staged),
        "--references",
        str(references),
        "--cross-labels",
        str(cross_labels),
    )
    done = _run(ADD_REFERENCES, *args)
    assert done.returncode == 0, done.stderr
    assert "references added: insdc:AY000000.1 (genes h1_z91)" in done.stdout
    for name in ("serotype.json", "kmer.json"):
        assert json.loads((staged / name).read_text(encoding="utf-8")) == json.loads(
            (fresh / name).read_text(encoding="utf-8")
        ), name
    assert (staged / "sequences").read_bytes() == (fresh / "sequences").read_bytes()
    document = read_serotype_document(staged / "serotype.json")
    assert isinstance(document, SerotypeDocumentV2)
    assert {row.serovar: row.unreachable for row in document.formulas} == {
        "Typhimurium": (),
        "Mygdal": (),
        "Toucra": ("h1",),
    }
    once = {
        name: (staged / name).read_bytes()
        for name in ("serotype.json", "kmer.json", "sequences", "bundled.json", "info.json")
    }
    again = _run(ADD_REFERENCES, *args)
    assert again.returncode == 0, again.stderr
    assert "already carried: insdc:AY000000.1" in again.stdout
    assert {name: (staged / name).read_bytes() for name in once} == once
    caveats = json.loads((staged / "bundled.json").read_text(encoding="utf-8"))["guidance"][
        "caveats"
    ]
    assert any(
        "1 widening classes are gspec-curated" in text and "o: O:4/O:48" in text for text in caveats
    )


def test_complete_formulas_marks_restores_and_supplements_in_place(tmp_path: Path) -> None:
    """A panel converted while unresolvable rows were still dropped is brought up
    to date without being imported again (it may carry edits a fresh import
    would lose): its rows stay first and untouched, the dropped upstream rows
    are appended and marked, the supplement follows, and a second run changes
    nothing. A panel that already stands must be valid."""
    sistr = _sistr_fixture(
        tmp_path,
        WHO_HEADER
        + 'Typhimurium,4,i,"1,2",,O:4,FALSE,enterica\n'
        + 'Mygdal,"4,12",z91,-,,O:4,FALSE,enterica\n'
        + 'Toucra,48,z,"1,5",,O:48,FALSE,enterica\n',
    )
    panel = tmp_path / "panel"
    panel.mkdir()
    # the panel spells its O groups the way the upstream table does (``O:4``)
    payload = _document().model_dump(mode="json", by_alias=True)
    for family in payload["antigens"]:
        if family["key"] == "o":
            for entry in family["entries"]:
                entry["name"] = f"O:{entry['name']}"
    for formula in payload["formulas"]:
        formula["o"] = f"O:{formula['o']}"
    (panel / "serotype.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    (panel / "info.json").write_text(
        json.dumps(
            {
                "schema": "gspec.dbinfo/1",
                "name": "sal_test",
                "description": "x: 3 serovar formulas",
                "note": "converted",
            }
        ),
        encoding="utf-8",
    )
    (panel / "bundled.json").write_text(
        json.dumps(
            {
                "guidance": {
                    "caveats": [
                        "a caveat",
                        "220 upstream serovar rows were dropped at conversion: A, B",
                    ]
                }
            }
        ),
        encoding="utf-8",
    )
    supplement = tmp_path / "supplement.tsv"
    supplement.write_text(SUPPLEMENT_TABLE, encoding="utf-8")
    args = (
        "--dest",
        str(panel),
        "--source",
        str(sistr),
        "--supplement",
        str(supplement),
    )
    done = _run(COMPLETE, *args)
    assert done.returncode == 0, done.stderr
    document = read_serotype_document(panel / "serotype.json")
    assert isinstance(document, SerotypeDocumentV2)
    assert [(row.serovar, row.unreachable) for row in document.formulas] == [
        ("Typhimurium", ()),
        ("Enteritidis", ()),
        ("Paratyphi A", ()),
        ("Mygdal", ("h1",)),
        ("Toucra", ("o", "h1", "h2")),
        ("Midway", ()),
        ("Oxford", ("h2",)),
    ]
    assert document.serovar_o["Oxford"] == "[4]"
    once = (panel / "serotype.json").read_bytes()
    again = _run(COMPLETE, *args)
    assert again.returncode == 0, again.stderr
    assert (panel / "serotype.json").read_bytes() == once
    info = json.loads((panel / "info.json").read_text(encoding="utf-8"))
    assert info["description"] == "x: 7 serovar formulas"
    assert info["note"].count("Formula table completed on") == 1
    caveats = json.loads((panel / "bundled.json").read_text(encoding="utf-8"))["guidance"][
        "caveats"
    ]
    assert caveats[0] == "a caveat"
    assert any(
        "3 serovar rows (3 serovars) carry an antigen" in text for text in caveats
    )  # Mygdal, Toucra, Oxford
    assert any("2 formula row(s) are gspec-curated" in text for text in caveats)
    assert not any("were dropped" in text for text in caveats)

    stale = tmp_path / "stale"
    stale.mkdir()
    stale_payload = {
        **payload,
        "formulas": [{**payload["formulas"][0], "unreachable": ["h1"]}, *payload["formulas"][1:]],
    }
    (stale / "serotype.json").write_text(json.dumps(stale_payload), encoding="utf-8")
    refused = _run(COMPLETE, "--dest", str(stale), "--source", str(sistr))
    assert refused.returncode != 0 and "marked unreachable" in refused.stderr


def test_a_disagreeing_hit_set_is_not_a_perfect_call() -> None:
    """SISTR's rule: a family is perfect only when a 100 %-id/100 %-cov hit
    exists AND every hit names the same antigen. A cross-labelled reference
    (`1,2` vs `1,2,7`) makes the names disagree, so the call is downgraded."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {
                "key": "h1",
                "entries": [
                    {"name": "i", "genes": ["h1_i"]},
                    {"name": "r,[i]", "genes": ["h1_r_i"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[{"o": "B", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"}],
    )
    # Both H1 alleles hit at 100 %/100 %: the names disagree.
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_i": _call("h1_i"),
        "h1_r_i": _call("h1_r_i"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Typhimurium"
    # Named, but two H1 names hold identical evidence: resolved, not certain.
    assert call.confidence == "medium"
    assert any("not a perfect match" in note for note in call.notes)


def test_a_single_perfect_allele_keeps_high_confidence() -> None:
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(
        calls,
        _document(
            antigens=[
                {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
                {"key": "h1", "entries": [{"name": "i", "genes": ["h1_i"]}]},
                {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
            ],
            formulas=[{"o": "B", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"}],
        ),
    )
    assert call.confidence == "high"


def test_a_near_tie_inside_the_margin_widens_every_name() -> None:
    """Given two antigens within the document's margin, When the lookup runs,
    Then both names' rows are reported.

    Committing to the winner discards the right name: on real data Newport's
    `e,h` scored 0.9103 against `e,n,x`'s 0.9152, and the winner's rows have no
    serovar, so the serovar the upstream tool reports was unreachable.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "C2", "genes": ["o_C2"]}]},
            {
                "key": "h1",
                "entries": [
                    {"name": "e,h", "genes": ["h1_eh"]},
                    {"name": "e,n,x", "genes": ["h1_enx"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,2,7", "genes": ["h2_127"]}]},
        ],
        formulas=[
            {"o": "C2", "h1": "e,h", "h2": "1,2,7", "serovar": "Newport"},
            # `e,n,x` with `1,2,7` is not a tabulated serovar.
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_C2": _call("o_C2"),
        "h1_eh": _call("h1_eh", identity=99.5),
        "h1_enx": _call("h1_enx", identity=100.0),  # the winner, by 0.005
        "h2_127": _call("h2_127"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Newport"
    # The observed formula is not in the table (the name came from the wide
    # pass), which is `medium` evidence: named, but not read off a row.
    assert call.confidence == "medium"
    assert any("widening" in note for note in call.notes)


def test_a_high_identity_partial_hit_counts_as_assembled_breakage() -> None:
    """A locus the assembly failed to close is evidence, not absence.

    Real case: a D1 genome carried `wzx` at 99.85 % identity over 52 % union
    coverage because the rfb cluster was split across two contigs; the coverage
    floor discarded it and the serogroup vanished (SeqSero2 called O:9).
    """
    document = _document()
    calls = {
        "invA": _call("invA"),
        "o_9": _call("o_9", coverage=52.0, identity=99.85),
        "h1_gm": _call("h1_gm"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Enteritidis"
    # Truncated evidence names the serovar but can never reach `high`.
    assert call.confidence == "medium"


def test_a_divergent_partial_hit_is_still_rejected() -> None:
    """The weaker rule needs near-identity: a 52 %-covered 85 % hit is noise.

    The serogroup then stays undecided — the formula records ``-`` and the
    lookup widens, which is the honest answer — instead of being pinned to 9.
    """
    calls = {
        "invA": _call("invA"),
        "o_9": _call("o_9", coverage=52.0, identity=85.0),
        "h1_gm": _call("h1_gm"),
    }
    call = evaluate_serotype(calls, _document())
    assert "formula -:g,m:-" in call.notes


def _phase_floor_document() -> SerotypeDocumentV2:
    """H1 `i` with H2 `1,2`: Typhimurium, or monophasic when the second phase is absent."""
    return _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {"key": "h1", "entries": [{"name": "i", "genes": ["h1_i"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "B", "h1": "i", "h2": "-", "serovar": "I 1,4,[5],12:i:-"},
            {"o": "B", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"},
        ],
        phase_floor=0.75,
    )


def test_a_partial_hit_below_the_rank_bar_cannot_name_a_phase() -> None:
    """A hit below the coverage floor is ranked by identity alone only from 99.5 %.

    Measured on the 18,970-genome RefSeq corpus: of the antigens the engine named
    on a hit below the coverage floor, those at 95-99.5 % identity were wrong in 42
    of 55 cases (ten `fljB` `1,7` over 46 % on monophasic Typhimurium, `l,v` over
    52 % inside `fliC`, a `wzx` F over 48 % on Mbandaka), and those at 99.5 % or
    more were right or a class mate in 90 of 94. Ranked by identity, a 98 %-identical
    half gene cleared the phase floor and named the phase; by identity x coverage
    it reads 0.52, below the floor, and the phase is simply not there.
    """
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12", identity=98.23, coverage=52.63),
    }
    call = evaluate_serotype(calls, _phase_floor_document())
    assert call.phenotype == "I 1,4,[5],12:i:-"


def test_a_truncated_phase_gene_above_the_rank_bar_still_names() -> None:
    """The case the weaker rule exists for is untouched: a `fljB` the assembly cut
    at 55 % that is 99.66 % identical to its reference is the family's own gene."""
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12", identity=99.66, coverage=55.0),
    }
    call = evaluate_serotype(calls, _phase_floor_document())
    assert call.phenotype == "Typhimurium"


def test_a_partial_hit_outranks_a_far_less_identical_whole_hit_below_the_bar() -> None:
    """The bar is for a family with nothing whole to compare against. Next to a whole
    hit, a partial one keeps the identity rank when it is meaningfully the more
    identical — the standard that already applied — even below the bar.

    Measured on three Enteritidis genomes of the RefSeq corpus: `fliC` `g,m` cut at
    49 % and 99.3-99.5 % identical, beside a `d` reference that covered 100 % at
    91-92 % identity (the conserved flagellin middle). With the partial demoted the
    `d` hit named the phase and the genomes read `Typhi` (`9,12[Vi]:d:-`, medium);
    led by the partial, the formula has no row and the call stays unresolved.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {
                "key": "h1",
                "entries": [{"name": "d", "genes": ["h1_d"]}, {"name": "b", "genes": ["h1_b"]}],
            },
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "B", "h1": "d", "h2": "-", "serovar": "CrossReaction"},
            {"o": "B", "h1": "b", "h2": "1,2", "serovar": "Paratyphi B"},
        ],
        phase_floor=0.75,
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_d": _call("h1_d", identity=91.2),
        "h1_b": _call("h1_b", identity=99.4, coverage=49.4),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype != "CrossReaction"
    assert any(note.startswith("H1: b via h1_b") for note in call.notes)


def test_a_partial_hit_somewhat_ahead_of_whole_cross_reactions_is_demoted() -> None:
    """Between the two: a partial hit a few points ahead of whole cross-reactions is one
    of them, and loses the identity rank.

    Measured on ten monophasic Typhimurium genomes of the RefSeq corpus: `fljB` `1,7`
    at 97.72 % over 46 % led `1,2` references covered 74 % at 94.63 % by 3.09 points,
    kept the identity rank under a one-point margin, and named a second phase the
    strain does not have (`1,4,[5],12:i:1,7`). Across the corpus such leads of 1-5
    points named the right antigen in 4 of 22 cases and leads of 5 points or more in
    11 of 12.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {"key": "h1", "entries": [{"name": "i", "genes": ["h1_i"]}]},
            {
                "key": "h2",
                "entries": [
                    {"name": "1,2", "genes": ["h2_12"]},
                    {"name": "1,7", "genes": ["h2_17"]},
                ],
            },
        ],
        formulas=[
            {"o": "B", "h1": "i", "h2": "-", "serovar": "I 1,4,[5],12:i:-"},
            {"o": "B", "h1": "i", "h2": "1,7", "serovar": "InventedPhase"},
            {"o": "B", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"},
        ],
        phase_floor=0.75,
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_i": _call("h1_i"),
        "h2_17": _call("h2_17", identity=97.72, coverage=46.15),
        "h2_12": _call("h2_12", identity=94.63, coverage=74.36),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "I 1,4,[5],12:i:-"


def test_a_partial_serogroup_hit_below_the_bar_is_named_only_as_low() -> None:
    """The O family has no naming floor — a serogroup is still read off the best
    evidence there is — but a half-covered `wzx` at 98 % identity is weak evidence
    and must say so."""
    calls = {
        "invA": _call("invA"),
        "o_9": _call("o_9", coverage=52.0, identity=98.0),
        "h1_gm": _call("h1_gm"),
    }
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Enteritidis"
    assert call.confidence == "low"


def test_the_discriminator_settles_a_serogroup_the_references_cannot() -> None:
    """Given O:2 and O:9 at the same score, When rfbS separates them, Then the
    call follows the marker (SeqSero2's `tyr` comparison, curated from RefSeq)."""
    document = _document(
        antigens=[
            {
                "key": "o",
                "entries": [
                    {"name": "A", "genes": ["o_A"]},
                    {"name": "D1", "genes": ["o_D1"]},
                ],
            },
            {"key": "h1", "entries": [{"name": "g,m", "genes": ["h1_gm"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "A", "h1": "g,m", "h2": "-", "serovar": "Paratyphi A"},
            {"o": "D1", "h1": "g,m", "h2": "-", "serovar": "Enteritidis"},
        ],
        o_discriminator={
            "favours": {"A": "o_disc_A", "D1": "o_disc_D1"},
            "min_gap_pct": 0.5,
            "min_coverage": 60.0,
        },
    )
    calls = {
        "invA": _call("invA"),
        "o_A": _call("o_A", identity=99.4),
        "o_D1": _call("o_D1", identity=99.3),
        "o_disc_A": _call("o_disc_A", identity=99.2),
        "o_disc_D1": _call("o_disc_D1", identity=100.0),
        "h1_gm": _call("h1_gm"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Enteritidis"
    assert any("D1 over A" in note for note in call.notes)


def test_a_snp_level_gap_without_a_marker_stays_ambiguous() -> None:
    """A partial locus shows a few tenths of a point: that is noise, so the
    marker abstains and the ambiguity stays visible."""
    calls = {
        "invA": _call("invA"),
        "o_A": _call("o_A", identity=99.4),
        "o_D1": _call("o_D1", identity=99.3),
        "o_disc_A": _call("o_disc_A", identity=99.9, coverage=30.0),
        "o_disc_D1": _call("o_disc_D1", identity=100.0, coverage=30.0),
        "h1_gm": _call("h1_gm"),
    }
    document = _document(
        antigens=[
            {
                "key": "o",
                "entries": [
                    {"name": "A", "genes": ["o_A"]},
                    {"name": "D1", "genes": ["o_D1"]},
                ],
            },
            {"key": "h1", "entries": [{"name": "g,m", "genes": ["h1_gm"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "A", "h1": "g,m", "h2": "-", "serovar": "Paratyphi A"},
            {"o": "D1", "h1": "g,m", "h2": "-", "serovar": "Enteritidis"},
        ],
        o_discriminator={
            "favours": {"A": "o_disc_A", "D1": "o_disc_D1"},
            "min_gap_pct": 0.5,
            "min_coverage": 60.0,
        },
    )
    call = evaluate_serotype(calls, document)
    assert any("not separated" in note for note in call.notes)


def test_a_monophasic_call_does_not_borrow_the_other_phase() -> None:
    """Given h1 `i` and no h2 at all, When the table is searched, Then only the
    `i:-` row matches.

    Substituting "-" for a phase that WAS resolved matched every `B:-:-` serovar:
    on the in-house corpus `I 1,4,[5],12:i:-` (a fifth of the genomes) arrived with
    11 unrelated candidates and never as a single call.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {"key": "h1", "entries": [{"name": "i", "genes": ["h1_i"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "B", "h1": "i", "h2": "-", "serovar": "I 1,4,[5],12:i:-"},
            {"o": "B", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"},
        ],
    )
    calls = {"invA": _call("invA"), "o_B": _call("o_B"), "h1_i": _call("h1_i")}
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "I 1,4,[5],12:i:-"
    # An absent H2 is a monophasic signal, not weak evidence: the row is read off
    # the table with 100 %-id/full-coverage O and H1, so this is a `high` call.
    assert call.confidence == "high"


def test_a_weak_phase_hit_is_absent_not_named() -> None:
    """Below the naming bar a phase is absent: monophasic genomes still carry
    weak `fljB` cross-reactions (a 0.69 `l,z13` hit invented a second phase)."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {"key": "h1", "entries": [{"name": "i", "genes": ["h1_i"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "B", "h1": "i", "h2": "-", "serovar": "I 1,4,[5],12:i:-"},
            {"o": "B", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"},
        ],
        phase_floor=0.75,
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12", identity=92.0, coverage=75.0),  # 0.69
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "I 1,4,[5],12:i:-"


def test_confidence_high_needs_a_table_row_whole_evidence_and_no_conflict() -> None:
    """The ladder's top tier: exact row, full-length, one name per family.

    Calibrated on the 100-genome corpus, where this tier holds 22 genomes and
    every one of them agrees with both reference tools — the tier means what a
    lab needs it to mean, which the old binary `perfect` flag did not (it
    required a 100 %-identity hit *and* no other antigen scoring at all, so
    0/100 genomes ever reached `high`).
    """
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4", identity=99.5),
        "h1_i": _call("h1_i", identity=99.2),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, _document())
    assert (call.phenotype, call.confidence) == ("Typhimurium", "high")


def test_confidence_drops_to_medium_when_the_formula_row_is_shared() -> None:
    """A one-to-many formula row names a serovar by declaration order, so the
    twin keeps the call out of the top tier even with perfect evidence."""
    document = _widened_document().model_copy(
        update={
            "formulas": (
                SerotypeFormula(o="B", h1="z13,z28", h2="1,2", serovar="Exact"),
                SerotypeFormula(o="B", h1="z13,z28", h2="1,2", serovar="Twin"),
            )
        }
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_z13_z28": _call("h1_z13_z28"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Exact"
    assert call.confidence == "medium"


def test_confidence_drops_to_low_when_the_weakest_antigen_is_soft() -> None:
    """Below `MEDIUM_SCORE_FLOOR` the name is still produced, but as `low`: this
    is the tier that held the weak-H2 `P:k:k` genome and the 0.74-scoring one."""
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i", identity=99.0),
        # 95 % id over 85 % coverage = 0.8075, under MEDIUM_SCORE_FLOOR (0.90)
        # but still above the document's 90 %/60 % presence floors.
        "h2_12": _call("h2_12", identity=95.0, coverage=85.0),
    }
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Typhimurium"
    assert call.confidence == "low"


def test_an_identical_antigen_in_both_phases_drops_the_weaker_phase() -> None:
    """H1 and H2 cannot be the same antigen: no WHO-2007 row has H1 == H2.

    Measured case: a genome arrived as `P:k:k` because `h2 k` hit at 87.15 %
    identity while `h1 k` was perfect — a `fljB` cross-reaction on a monophasic
    genome. The weaker phase is dropped, so the formula stays a real one.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "P", "genes": ["o_P"]}]},
            {"key": "h1", "entries": [{"name": "k", "genes": ["h1_k"]}]},
            {"key": "h2", "entries": [{"name": "k", "genes": ["h2_k"]}]},
        ],
        formulas=[
            {"o": "P", "h1": "k", "h2": "-", "serovar": "Inverness"},
            {"o": "P", "h1": "k", "h2": "k", "serovar": "NotASerovar"},
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_P": _call("o_P"),
        "h1_k": _call("h1_k"),
        # above the document's 90 % identity floor, so it IS a phase — and
        # it duplicates H1, which is what the rule must reject.
        "h2_k": _call("h2_k", identity=95.0),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Inverness"
    assert any("repeats H1" in note for note in call.notes)
    assert "formula P:k:-" in call.notes


def test_the_weaker_phase_is_the_one_dropped() -> None:
    """The rule is asymmetric on purpose: the strong phase must survive."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "P", "genes": ["o_P"]}]},
            {"key": "h1", "entries": [{"name": "k", "genes": ["h1_k"]}]},
            {"key": "h2", "entries": [{"name": "k", "genes": ["h2_k"]}]},
        ],
        formulas=[{"o": "P", "h1": "-", "h2": "k", "serovar": "OtherPhaseWins"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_P": _call("o_P"),
        "h1_k": _call("h1_k", identity=95.0),
        "h2_k": _call("h2_k"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "OtherPhaseWins"
    assert any("repeats H2" in note for note in call.notes)


def test_an_unambiguous_serogroup_reports_its_numeric_o() -> None:
    """`P` is O:38 and nothing else, so the letter can be translated for a lab
    comparing against SeqSero2's numeric notation."""
    document = _document(
        o_numeric={"enterica": {"P": "38"}},
        antigens=[
            {"key": "o", "entries": [{"name": "P", "genes": ["o_P"]}]},
            {"key": "h1", "entries": [{"name": "k", "genes": ["h1_k"]}]},
            {"key": "h2", "entries": [{"name": "junk", "genes": ["h2_junk"]}]},
        ],
        formulas=[{"o": "P", "h1": "k", "h2": "-", "serovar": "Inverness"}],
    )
    calls = {"invA": _call("invA"), "o_P": _call("o_P"), "h1_k": _call("h1_k")}
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Inverness"
    assert "O group P = O:38" in call.notes


def test_a_near_perfect_partial_beside_a_whole_hit_is_measured_against_it() -> None:
    """The 99.5 % bar is for a family with nothing whole in it. Next to a whole hit
    a partial one is a cross-reaction until it leads by the full margin, however
    near-perfect it looks on its own.

    Measured on the RefSeq corpus: `i` over 49-59 % at 99.50-99.86 % identity
    beside `r` covered 95-100 % turned a Heidelberg and two Infantis genomes into
    Typhimurium and Oritamerin, and an E1 `wzx` over 46 % at 99.72 % beside C2-C3
    covered end to end at 99.70 % turned a Bovismorbificans into Ughelli. None of
    the partials the bar kept beside a whole hit rescued a call: where they named
    the right antigen, the whole hit named it too.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {
                "key": "h1",
                "entries": [{"name": "i", "genes": ["h1_i"]}, {"name": "r", "genes": ["h1_r"]}],
            },
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[{"o": "B", "h1": "r", "h2": "1,2", "serovar": "Heidelberg"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h2_12": _call("h2_12"),
        "h1_i": _call("h1_i", identity=99.86, coverage=49.68),
        "h1_r": _call("h1_r", identity=99.72, coverage=94.67),
    }
    call = evaluate_serotype(calls, document)
    assert (call.phenotype, call.confidence) == ("Heidelberg", "high")
    assert any(note.startswith("H1: r via h1_r") for note in call.notes)


def test_a_near_perfect_partial_beside_a_whole_hit_keeps_the_one_point_standard() -> None:
    """The five-point lead is for partials below the bar. A near-perfect partial is
    the assembly's own cut in the allele and needs only the original full point.

    Measured on the RefSeq corpus: beside a whole hit, near-perfect partials named
    the right antigen with leads of 1.3-2.3 points in 3 of 3 cases (a Gombe genome:
    `d` over 52.6 % at 99.62 % beside `k` covered end to end at 98.32 %), while
    partials under the bar with a lead of 1-3.5 points were wrong in 17 of 17.
    """

    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "C1", "genes": ["o_C1"]}]},
            {
                "key": "h1",
                "entries": [{"name": "d", "genes": ["h1_d"]}, {"name": "k", "genes": ["h1_k"]}],
            },
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[{"o": "C1", "h1": "d", "h2": "1,5", "serovar": "Isangi"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_C1": _call("o_C1"),
        "h2_15": _call("h2_15"),
        "h1_d": _call("h1_d", identity=99.62, coverage=52.6),
        "h1_k": _call("h1_k", identity=98.32),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Isangi"
    assert any(note.startswith("H1: d via h1_d") for note in call.notes)


def test_a_near_perfect_partial_serogroup_hit_yields_to_a_whole_slightly_less_identical_one() -> (
    None
):
    """The O family is held to the same standard beside a whole hit.

    Measured on a Bovismorbificans genome of the RefSeq corpus: an E1 `wzx` over
    45.7 % at 99.72 % identity led C2-C3 references covered end to end at 99.70 %
    by 0.02 points. Ranked by identity alone it won the family and the genome
    typed Ughelli (`3,10:r:1,5`); the conserved half of a sibling `wzx` is all the
    partial hit is.
    """

    document = _document(
        antigens=[
            {
                "key": "o",
                "entries": [
                    {"name": "C2-C3", "genes": ["o_C2C3"]},
                    {"name": "E1", "genes": ["o_E1"]},
                ],
            },
            {"key": "h1", "entries": [{"name": "r", "genes": ["h1_r"]}]},
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[
            {"o": "C2-C3", "h1": "r", "h2": "1,5", "serovar": "Bovismorbificans"},
            {"o": "E1", "h1": "r", "h2": "1,5", "serovar": "Ughelli"},
        ],
    )
    calls = {
        "invA": _call("invA"),
        "h1_r": _call("h1_r"),
        "h2_15": _call("h2_15"),
        "o_C2C3": _call("o_C2C3", identity=99.70),
        "o_E1": _call("o_E1", identity=99.72, coverage=45.74),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Bovismorbificans"


def test_an_antigen_is_evidenced_by_its_best_observed_hit_among_equal_scores() -> None:
    """The identity rank scores a 78 %-covered gene like a 96 %-covered one. Which
    of the equal scores becomes the antigen's recorded hit must not fall to gene
    order: everything downstream (the coverage guards, the locus, the confidence)
    reads that one call.

    Measured on a Typhimurium genome of a 1,124-genome corpus: the `1,2` entry held
    one reference at 100.00 % over 77.98 % and others at 100.00 % over 95.79 %. The
    poorly covered one came first, the complete-hit guard read the antigen as a
    half-observed gene and demoted it to 0.78, and a `1,5` cross-reaction at
    99.18 % over 95.92 % named the phase (`1,4,[5],12:i:1,5`, Lagos).
    """

    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {"key": "h1", "entries": [{"name": "i", "genes": ["h1_i"]}]},
            {
                "key": "h2",
                "entries": [
                    {"name": "1,2", "genes": ["h2_12_cut", "h2_12"]},
                    {"name": "1,5", "genes": ["h2_15"]},
                ],
            },
        ],
        formulas=[
            {"o": "B", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"},
            {"o": "B", "h1": "i", "h2": "1,5", "serovar": "Lagos"},
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_i": _call("h1_i"),
        "h2_12_cut": _call("h2_12_cut", identity=100.0, coverage=77.98),
        "h2_12": _call("h2_12", identity=100.0, coverage=95.79),
        "h2_15": _call("h2_15", identity=99.18, coverage=95.92),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Typhimurium"
    assert any(note.startswith("H2: 1,2 via h2_12 ") for note in call.notes)


def test_the_o_length_tie_break_ranks_whole_hits_only() -> None:
    """The O family breaks a margin tie by reference length — a whole longer gene is
    the real `wzx` — but a truncated hit's reference length is not evidence.

    Measured on two Rissen genomes: the `wzx` gene ended its contig at 55.6 %, the C1
    references were 100 % identical over 55.57 % and the F reference 99.50 % over
    52.46 %. Both scored by identity alone, both sat inside the margin, and the F
    reference being the longer named serogroup F (O:11) — the formula read `11:f,g:-`
    for a `6,7:f,g:-` strain.
    """
    document = _document(
        antigens=[
            {
                "key": "o",
                "entries": [{"name": "C1", "genes": ["o_C1"]}, {"name": "F", "genes": ["o_F"]}],
            },
            {"key": "h1", "entries": [{"name": "f,g", "genes": ["h1_f_g"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "C1", "h1": "f,g", "h2": "-", "serovar": "Rissen"},
            {"o": "F", "h1": "f,g", "h2": "-", "serovar": "Moers"},
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_C1": _call("o_C1", identity=100.0, coverage=55.57).model_copy(
            update={"subject_len": 1446}
        ),
        "o_F": _call("o_F", identity=99.5, coverage=52.46).model_copy(update={"subject_len": 1530}),
        "h1_f_g": _call("h1_f_g"),
    }
    call = evaluate_serotype(calls, document)
    assert "formula C1:f,g:-" in call.notes


def test_a_whole_longer_gene_still_leads_an_o_margin_tie() -> None:
    """The tie-break itself is unchanged for whole hits: a 1,539 bp `wzx` at the same
    score as a 1,293 bp paralog leads (measured: an E1 `wzx` against a B-like one)."""
    document = _document(
        antigens=[
            {
                "key": "o",
                "entries": [{"name": "E1", "genes": ["o_E1"]}, {"name": "B", "genes": ["o_B"]}],
            },
            {"key": "h1", "entries": [{"name": "f,g", "genes": ["h1_f_g"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "E1", "h1": "f,g", "h2": "-", "serovar": "Give"},
            {"o": "B", "h1": "f,g", "h2": "-", "serovar": "Derby"},
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_E1": _call("o_E1", identity=99.93).model_copy(update={"subject_len": 1539}),
        "o_B": _call("o_B", identity=99.93).model_copy(update={"subject_len": 1293}),
        "h1_f_g": _call("h1_f_g"),
    }
    call = evaluate_serotype(calls, document)
    assert "formula E1:f,g:-" in call.notes
    assert any(note.startswith("O: E1 via o_E1") for note in call.notes)


def test_a_multi_factor_serogroup_gets_no_numeric_claim() -> None:
    """`C2-C3` covers 6,8 / 8,20 / 8 / 6,8,20, so there is no single number to
    print and the note must stay absent."""
    document = _document(
        o_numeric={"enterica": {"P": "38"}},
        formulas=[{"o": "4", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, document)
    assert not any(note.startswith("O group") for note in call.notes)


def test_the_partial_formula_prefers_the_numeric_o() -> None:
    """A formula the table does not carry renders with the numeric O, which is
    what makes `Salmonella 38:k:-` comparable to SeqSero2's `I 38:k:-`."""
    document = _document(
        o_numeric={"enterica": {"P": "38"}},
        antigens=[
            {"key": "o", "entries": [{"name": "P", "genes": ["o_P"]}]},
            {"key": "h1", "entries": [{"name": "k", "genes": ["h1_k"]}]},
            {"key": "h2", "entries": [{"name": "junk", "genes": ["h2_junk"]}]},
        ],
    )
    calls = {"invA": _call("invA"), "o_P": _call("o_P"), "h1_k": _call("h1_k")}
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Salmonella 38:k:- (serovar not in the formula table)"


def test_merge_evidence_keeps_the_strongest_layer_and_flags_conflicts() -> None:
    """The evidence merge decides which of several labels for one accession wins.

    A lab's own agglutination outranks a culture-collection strain, which
    outranks a paper table, which outranks the INSDC submitter attribute. Two
    different labels on one accession are kept in ``conflict`` and the row is
    flagged: a genome whose own sources disagree cannot support a marker call.
    """
    # Loaded by path: other tests change the process working directory, so the
    # repo root is not reliably on sys.path by the time this runs.
    import importlib.util

    script = Path(__file__).resolve().parents[1] / "scripts" / "salmonella"
    script = script / "merge_compare_serotypes.py"
    spec = importlib.util.spec_from_file_location("merge_compare_serotypes", script)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    # `@dataclass` resolves annotations through sys.modules, so register first.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    Evidence, merge_evidence = module.Evidence, module.merge_evidence

    rows = merge_evidence(
        [
            Evidence("GCF_000000001.1", "Enteritidis", "asserted", "ncbi"),
            Evidence("GCF_000000001.2", "Enteritidis", "published", "doi:10.1/x"),
            Evidence("GCF_000000001.2", "Kentucky", "asserted", "ncbi"),
            Evidence("GCF_000000002.1", "Typhimurium", "culture", "NCTC:1"),
            Evidence("GCF_000000002.1", "Typhimurium", "verified", "lab"),
        ]
    )
    by_base = {str(row["base"]): row for row in rows}
    # Version suffixes collapse onto one base accession.
    assert set(by_base) == {"GCF_000000001", "GCF_000000002"}
    # The published label outranks the asserted one, and the clash is visible.
    assert by_base["GCF_000000001"]["serovar"] == "Enteritidis"
    assert by_base["GCF_000000001"]["conflict"] == "Enteritidis;Kentucky"
    assert by_base["GCF_000000001"]["n_labels"] == 3
    # The verified layer wins without a conflict.
    assert by_base["GCF_000000002"]["serovar"] == "Typhimurium"
    assert by_base["GCF_000000002"]["layer"] == "verified"
    assert by_base["GCF_000000002"]["conflict"] == "Typhimurium"


def test_cross_reactive_partial_cannot_outrank_the_full_allele() -> None:
    """A partial hit that aligns only a sibling antigen's conserved ends must
    not beat the true full-length allele on identity alone.

    Measured on a published Bovismorbificans genome whose fliC gene sits across
    two contigs: the true `r` is 99.82 % identical over 76.8 %, while a
    cross-reactive `i` reference is 99.30 % over 51.0 %. The partial ranker used
    to score the `i` hit at 0.993 and the `r` hit at 0.767, naming `i`; the
    partial must be demoted unless it is *more* identical than the full hit.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "4", "genes": ["o_4"]}]},
            {
                "key": "h1",
                "entries": [
                    {"name": "r", "genes": ["h1_r"]},
                    {"name": "i", "genes": ["h1_i"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[{"o": "4", "h1": "r", "h2": "1,5", "serovar": "Testovar"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_r": _call("h1_r", identity=99.82, coverage=76.8),
        "h1_i": _call("h1_i", identity=99.30, coverage=51.0),
        "h2_15": _call("h2_15", identity=100.0, coverage=77.4),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Testovar"
    assert call.antigenic_formula == "4:r:1,5"
    assert any(note.startswith("H1: r via h1_r") for note in call.notes)


def test_truncated_near_perfect_allele_clears_the_phase_floor() -> None:
    """A 99.8 %-identical `r` over 68.6 % is an assembly break, not a weak
    cross-reaction: it must be named, not dropped by the phase floor, and must
    beat a lower-identity full-length cross-reaction (`z39` 94.9 % over 79.3 %).
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "4", "genes": ["o_4"]}]},
            {
                "key": "h1",
                "entries": [
                    {"name": "r", "genes": ["h1_r"]},
                    {"name": "z39", "genes": ["h1_z39"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[{"o": "4", "h1": "r", "h2": "1,5", "serovar": "Testovar"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_r": _call("h1_r", identity=99.80, coverage=68.6),
        "h1_z39": _call("h1_z39", identity=94.94, coverage=79.3),
        "h2_15": _call("h2_15", identity=99.25, coverage=79.3),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Testovar"
    assert any(note.startswith("H1: r via h1_r") for note in call.notes)


def test_partial_true_allele_still_beats_a_full_cross_reaction() -> None:
    """The partial rule's motivating case must not regress: a 99.85 %-identical
    truncated `wzx` still outranks a 95 %-identical full-length cross-reaction.

    Here the partial is *more* identical than every full hit, so the guard leaves
    it on the identity-only rank and the O group resolves to O:9 (Enteritidis).
    """
    calls = {
        "invA": _call("invA"),
        "o_9": _call("o_9", identity=99.85, coverage=52.0),
        "o_4": _call("o_4", identity=95.0, coverage=100.0),
        "h1_gm": _call("h1_gm"),
    }
    call = evaluate_serotype(calls, _document())
    assert call.phenotype == "Enteritidis"
    assert any(note.startswith("O: 9 via o_9") for note in call.notes)


def test_a_complete_cross_reaction_trimmed_to_the_core_cannot_outrank_the_true_allele() -> None:
    """Under a search that trims at the divergence (``megablast``) the same
    cross-reaction clears the strict floors: `i` is 100.00 % identical over
    64.17 % of its reference ON the true `r` locus, against `r` at 99.64 % over
    87.86 %. Both hits are complete, so the partial guard never sees it. A hit
    that explains less of its reference keeps the identity-only rank only when
    it is meaningfully more identical than the most completely aligned one.

    Measured on eight NCBI Bovismorbificans genomes that typed `8,20:i:1,5`
    (Bargny) under megablast and `6,8,20:r:1,5` under blastn.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "4", "genes": ["o_4"]}]},
            {
                "key": "h1",
                "entries": [{"name": "r", "genes": ["h1_r"]}, {"name": "i", "genes": ["h1_i"]}],
            },
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[{"o": "4", "h1": "r", "h2": "1,5", "serovar": "Testovar"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_r": _call("h1_r", identity=99.64, coverage=87.86),
        "h1_i": _call("h1_i", identity=100.0, coverage=64.17),
        "h2_15": _call("h2_15"),
    }
    call = evaluate_serotype(calls, document)
    assert call.antigenic_formula == "4:r:1,5"
    assert any(note.startswith("H1: r via h1_r") for note in call.notes)


def test_a_hundredth_of_coverage_is_not_a_coverage_deficit() -> None:
    """The guard keys on a real gap. A true `1,2` at 100.00 % over 97.90 % keeps
    its lead over siblings at 97.96 %: measured on an NCBI genome where the
    guard firing on 0.06 pp promoted `1,2,7`, turned the phase ambiguous and
    lost the serovar."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "4", "genes": ["o_4"]}]},
            {"key": "h1", "entries": [{"name": "i", "genes": ["h1_i"]}]},
            {
                "key": "h2",
                "entries": [
                    {"name": "1,2", "genes": ["h2_12"]},
                    {"name": "1,2,7", "genes": ["h2_127"]},
                    {"name": "1,5", "genes": ["h2_15"]},
                ],
            },
        ],
        formulas=[{"o": "4", "h1": "i", "h2": "1,2", "serovar": "Testovar"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i", identity=99.24, coverage=97.85),
        "h2_12": _call("h2_12", identity=100.0, coverage=97.90),
        "h2_127": _call("h2_127", identity=99.80, coverage=97.96),
        "h2_15": _call("h2_15", identity=99.13, coverage=97.96),
    }
    call = evaluate_serotype(calls, document)
    assert any(note.startswith("H2: 1,2 via h2_12") for note in call.notes)


def test_an_antigen_keeps_its_whole_hits_when_its_cut_hit_is_demoted() -> None:
    """The guards judge a hit; an antigen is the best of the hits that survive them.

    Measured on a RefSeq Heidelberg genome: antigen `1,2` had one reference
    100.00 % identical over 93.29 % (the identity rank: 1.0000) and two 99.94 %
    identical over 100 % (0.9994). The antigen was recorded by its cut hit, the
    complete-hit guard saw a hit explaining less of its reference than `1,2,7`
    at 99.88 % over 100 % and not a point more identical, and demoted `1,2` to
    0.9329 — its whole hits, each ahead of `1,2,7`, went with it. The phase read
    `1,2,7`, which is no serovar's formula, and the genome was left unresolved.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "B", "genes": ["o_B"]}]},
            {"key": "h1", "entries": [{"name": "r", "genes": ["h1_r"]}]},
            {
                "key": "h2",
                "entries": [
                    {"name": "1,2", "genes": ["h2_12_cut", "h2_12_a", "h2_12_b"]},
                    {"name": "1,2,7", "genes": ["h2_127"]},
                    {"name": "1,5", "genes": ["h2_15"]},
                ],
            },
        ],
        formulas=[
            {"o": "B", "h1": "r", "h2": "1,2", "serovar": "Heidelberg"},
            {"o": "B", "h1": "r", "h2": "1,5", "serovar": "Bradford"},
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_B": _call("o_B"),
        "h1_r": _call("h1_r"),
        "h2_12_cut": _call("h2_12_cut", identity=100.0, coverage=93.29),
        "h2_12_a": _call("h2_12_a", identity=99.94),
        "h2_12_b": _call("h2_12_b", identity=99.94),
        "h2_127": _call("h2_127", identity=99.88),
        "h2_15": _call("h2_15", identity=99.26),
    }
    call = evaluate_serotype(calls, document)
    assert (call.phenotype, call.confidence) == ("Heidelberg", "medium")
    assert any(
        note.startswith("H2: 1,2 via h2_12_a (99.94% id, 100.00% cov)") for note in call.notes
    )


def test_an_antigen_keeps_its_whole_hit_when_its_partial_is_demoted() -> None:
    """The partial guard judges the partial, not the antigen it belongs to.

    Antigen `a` has a reference 99.00 % identical over 50 % — the conserved half
    of some other gene, which does not lead the family's whole hits by the five
    points a partial under the bar needs — and another reference of its own,
    97.50 % identical over 100 %. Demoting the antigen to the partial's identity
    x coverage (0.4950) handed the family to `b` at 95.00 % over 100 %, though
    the best whole hit on the DNA is `a`'s.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "4", "genes": ["o_4"]}]},
            {
                "key": "h1",
                "entries": [
                    {"name": "a", "genes": ["h1_a_cut", "h1_a_whole"]},
                    {"name": "b", "genes": ["h1_b"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "4", "h1": "a", "h2": "1,2", "serovar": "Paratum"},
            {"o": "4", "h1": "b", "h2": "1,2", "serovar": "Paratum B"},
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h2_12": _call("h2_12"),
        "h1_a_cut": _call("h1_a_cut", identity=99.0, coverage=50.0),
        "h1_a_whole": _call("h1_a_whole", identity=97.5),
        "h1_b": _call("h1_b", identity=95.0),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Paratum"
    assert any(
        note.startswith("H1: a via h1_a_whole (97.50% id, 100.00% cov)") for note in call.notes
    )


def test_the_hit_that_explains_most_is_the_most_identical_of_the_widest_ones() -> None:
    """The complete-hit guard measures a truncated hit against the candidate that
    explains most of its reference: the widest coverage, and among the hits within
    the coverage gap of it the most identical one — not the single widest hit.

    Measured on the Bristol reference strain NCTC 9853 (`13,22:z:1,7`): a `1,2`
    cross-reaction covered 98.25 % of its reference at 96.49 % identity, 0.03
    points more than the true `1,7` at 99.57 %, and an `e,n,z15` reference matched
    the conserved middle of the gene at 98.96 % over 74.70 %. Measured against
    the widest single hit the middle cross-reaction was `meaningfully more
    identical` than its 96.49 %, kept the identity rank 0.0061 behind `1,7`, and
    turned a `high` call into a near-tie.
    """
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "G", "genes": ["o_G"]}]},
            {"key": "h1", "entries": [{"name": "z", "genes": ["h1_z"]}]},
            {
                "key": "h2",
                "entries": [
                    {"name": "1,7", "genes": ["h2_17"]},
                    {"name": "1,2", "genes": ["h2_12"]},
                    {"name": "e,n,z15", "genes": ["h2_enz15"]},
                ],
            },
        ],
        formulas=[{"o": "G", "h1": "z", "h2": "1,7", "serovar": "Bristol"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_G": _call("o_G", identity=99.92),
        "h1_z": _call("h1_z"),
        "h2_17": _call("h2_17", identity=99.57, coverage=98.22),
        "h2_12": _call("h2_12", identity=96.49, coverage=98.25),
        "h2_enz15": _call("h2_enz15", identity=98.96, coverage=74.70),
    }
    call = evaluate_serotype(calls, document)
    assert (call.phenotype, call.confidence) == ("Bristol", "high")
    assert not any("near-tie" in note for note in call.notes)


def test_a_partial_needs_a_full_point_of_extra_identity_to_outrank_the_complete_allele() -> None:
    """0.57 pp is not "meaningfully more identical". Under megablast a
    cross-reactive `i` reads 99.49 % over 56.03 % — partial evidence — against
    a complete `r` at 98.92 % over 100 %, and named H1 on an NCBI genome. On
    blastn-shaped alignments the two margins type the corpus identically."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "4", "genes": ["o_4"]}]},
            {
                "key": "h1",
                "entries": [{"name": "r", "genes": ["h1_r"]}, {"name": "i", "genes": ["h1_i"]}],
            },
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[{"o": "4", "h1": "r", "h2": "1,5", "serovar": "Testovar"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_4": _call("o_4"),
        "h1_r": _call("h1_r", identity=98.92, coverage=100.0),
        "h1_i": _call("h1_i", identity=99.49, coverage=56.03),
        "h2_15": _call("h2_15"),
    }
    call = evaluate_serotype(calls, document)
    assert any(note.startswith("H1: r via h1_r") for note in call.notes)


def test_a_naming_rule_renames_the_twin_of_a_spelling_pair() -> None:
    """`C2-C3:r:1,5` and `C2-C3:r,[i]:1,5` are two KEYS, so the lookup resolves
    one row and never sees the twin — the tie lives in the H1 spelling. A rule
    that lists the name among its `others` therefore acts as a rename
    (SeqSero2's `rename_dict`: Hindmarsh → Bovismorbificans)."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "C2-C3", "genes": ["o_C2"]}]},
            {"key": "h1", "entries": [{"name": "r", "genes": ["h1_r"]}]},
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[{"o": "C2-C3", "h1": "r", "h2": "1,5", "serovar": "Hindmarsh"}],
        naming_priority=[
            {
                "primary": "Bovismorbificans",
                "others": ["Hindmarsh"],
                "formula": "C2-C3:r:1,5",
            }
        ],
    )
    calls = {
        "invA": _call("invA"),
        "o_C2": _call("o_C2"),
        "h1_r": _call("h1_r"),
        "h2_15": _call("h2_15"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Bovismorbificans"
    assert any(
        note.startswith("nomenclature priority: Hindmarsh reported as") for note in call.notes
    )
    # A renamed call is still a resolved ambiguity, never `high`.
    assert call.confidence == "medium"


def test_a_naming_rule_prefers_the_primary_when_one_row_carries_two_names() -> None:
    """A single formula key can literally carry two serovar names (`6,8,20:e,h:1,2`
    is Newport and Bardo). The rule names the primary instead of leaving it to
    row order, and the twin rides in RUNNER_UP."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "C2-C3", "genes": ["o_C2"]}]},
            {"key": "h1", "entries": [{"name": "e,h", "genes": ["h1_eh"]}]},
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "C2-C3", "h1": "e,h", "h2": "1,2", "serovar": "Bardo"},
            {"o": "C2-C3", "h1": "e,h", "h2": "1,2", "serovar": "Newport"},
        ],
        naming_priority=[{"primary": "Newport", "others": ["Bardo"], "formula": "6,8,20:e,h:1,2"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_C2": _call("o_C2"),
        "h1_eh": _call("h1_eh"),
        "h2_12": _call("h2_12"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Newport"
    assert call.runner_up is not None and call.runner_up.phenotype == "Bardo"
    assert any(note.startswith("nomenclature priority: Newport over Bardo") for note in call.notes)


def test_a_naming_rule_does_not_touch_a_third_serovar() -> None:
    """The preference is a convention about two names, not evidence about a third:
    an unrelated extra candidate must keep the ambiguity."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "C2-C3", "genes": ["o_C2"]}]},
            {"key": "h1", "entries": [{"name": "r", "genes": ["h1_r"]}]},
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[
            {"o": "C2-C3", "h1": "r", "h2": "1,5", "serovar": "Newport"},
            {"o": "C2-C3", "h1": "r", "h2": "1,5", "serovar": "Bardo"},
            {"o": "C2-C3", "h1": "r", "h2": "1,5", "serovar": "Haardt"},
        ],
        naming_priority=[{"primary": "Newport", "others": ["Bardo"]}],
    )
    calls = {
        "invA": _call("invA"),
        "o_C2": _call("o_C2"),
        "h1_r": _call("h1_r"),
        "h2_15": _call("h2_15"),
    }
    call = evaluate_serotype(calls, document)
    # The rule does not fire: the third name is not one of its twins, so the call
    # falls back to the documented shared-formula behaviour (first row named, the
    # rest in RUNNER_UP) without any nomenclature note.
    assert not any(note.startswith("nomenclature priority") for note in call.notes)
    assert call.runner_up is not None and call.runner_up.phenotype == "Bardo"


@pytest.mark.parametrize(
    ("names", "rule", "expected"),
    [
        (("Houston", "Panama"), {"primary": "Panama", "others": ["Houston"]}, "Panama or Houston"),
        (
            ("Choleraesuis", "Paratyphi C", "Typhisuis"),
            {"primary": "Paratyphi C", "others": ["Choleraesuis", "Typhisuis"]},
            "Paratyphi C or Choleraesuis or Typhisuis",
        ),
    ],
)
def test_a_naming_rule_can_report_every_name_of_the_formula(
    names: tuple[str, ...], rule: dict[str, object], expected: str
) -> None:
    """``9,12:l,v:1,5`` is Panama and Houston; ``6,7:c:1,5`` is Choleraesuis,
    Paratyphi C or Typhisuis until a biochemical test decides. No antigen
    separates them and no convention should pick one: a rule with
    ``report: all`` names every one of them, the primary first."""
    trio = len(names) == 3
    document = _document(
        antigens=[
            {
                "key": "o",
                "entries": [{"name": "C1", "genes": ["o_C1"]}, {"name": "D1", "genes": ["o_D1"]}],
            },
            {"key": "h1", "entries": [{"name": "c" if trio else "l,v", "genes": ["h1_x"]}]},
            {"key": "h2", "entries": [{"name": "1,5", "genes": ["h2_15"]}]},
        ],
        formulas=[
            {
                "o": "C1" if trio else "D1",
                "h1": "c" if trio else "l,v",
                "h2": "1,5",
                "serovar": name,
            }
            for name in names
        ],
        naming_priority=[{**rule, "report": "all"}],
    )
    calls = {
        "invA": _call("invA"),
        "o_C1" if trio else "o_D1": _call("o_C1" if trio else "o_D1"),
        "h1_x": _call("h1_x"),
        "h2_15": _call("h2_15"),
    }
    call = evaluate_serotype(calls, document)
    assert call.phenotype == expected
    # Every name is real, none is THE serovar: never `high`, no runner-up picked.
    assert call.confidence == "medium"
    assert call.runner_up is None
    assert any(note.startswith("formula shared by ") for note in call.notes)


def test_importer_renames_the_monophasic_typhimurium_formula() -> None:
    """SISTR's table names ``1,4,[5],12:i:-`` by its own formula; the import renames
    it everywhere the document keys on the serovar — the formula row, the oafA
    special check written for it, ``naming_priority`` — and gives the name the
    Typhimurium row's WHO O, so the formula column is unchanged by the rename."""
    import importlib.util

    from pydantic import TypeAdapter

    spec = importlib.util.spec_from_file_location("import_upstream", IMPORTER)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)

    formulas: list[dict[str, str]] = [
        {"o": "B", "h1": "i", "h2": "-", "serovar": "I 1,4,[5],12:i:-", "subspecies": "enterica"},
        {"o": "B", "h1": "i", "h2": "1,2", "serovar": "Typhimurium", "subspecies": "enterica"},
    ]
    checks: list[dict[str, str | list[str]]] = [
        {"serovar": "I 1,4,[5],12:i:-", "markers": ["special_oafA"], "when": "absent", "note": "x"},
        {"serovar": "Typhimurium", "markers": ["special_oafA"], "when": "absent", "note": "y"},
    ]
    rules: list[dict[str, str | list[str]]] = [
        {"primary": "I 1,4,[5],12:i:-", "others": ["Other"], "formula": "B:i:-"}
    ]
    document: dict[str, object] = {
        "formulas": formulas,
        "special_checks": checks,
        "naming_priority": rules,
        "serovar_o": {"Typhimurium": "_1_,4,[5],12", "I 1,4,[5],12:i:-": "stale", "Zzz": "z"},
    }
    assert module._apply_serovar_renames(document) == 1
    assert [row["serovar"] for row in formulas] == [
        "Typhimurium monophasic variant",
        "Typhimurium",
    ]
    assert [check["serovar"] for check in checks] == [
        "Typhimurium monophasic variant",
        "Typhimurium",
    ]
    (rule,) = rules
    assert rule["primary"] == "Typhimurium monophasic variant"
    assert rule["others"] == ["Other"]
    renamed_o = document["serovar_o"]
    assert isinstance(renamed_o, dict)
    assert renamed_o == {
        "Typhimurium": "_1_,4,[5],12",
        "Typhimurium monophasic variant": "_1_,4,[5],12",
        "Zzz": "z",
    }
    # In place: the renamed entry keeps the upstream label's position.
    ordered = TypeAdapter(dict[str, str]).validate_python(renamed_o)
    assert list(ordered) == ["Typhimurium", "Typhimurium monophasic variant", "Zzz"]


def test_importer_carries_a_naming_rule_report_field() -> None:
    """``report`` is what tells a rule to name every serovar of the formula
    instead of a primary; the importer must not drop it on the way into the
    panel. The curated source and the bundled panel carry the same two rules."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("import_upstream", IMPORTER)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)

    scripts = IMPORTER.parent
    rules = module._read_naming_priority(scripts / "naming_priority.json")
    joint = [rule for rule in rules if rule.get("report") == "all"]
    assert [(rule["primary"], rule["others"]) for rule in joint] == [
        ("Paratyphi C", ["Choleraesuis", "Typhisuis"]),
    ]
    assert all(rule.get("report") == "primary" for rule in rules if rule not in joint)

    panel = json.loads(
        (
            scripts.parents[1] / "src" / "gspec" / "data" / "dbs" / "sen_sero" / "serotype.json"
        ).read_text(encoding="utf-8")
    )
    assert [
        (rule["primary"], rule["others"])
        for rule in panel["naming_priority"]
        if rule.get("report") == "all"
    ] == [
        ("Paratyphi C", ["Choleraesuis", "Typhisuis"]),
    ]


def test_pullorum_is_reported_as_gallinarum() -> None:
    """The White-Kauffmann-Le Minor scheme lists Pullorum as a biovar of Gallinarum,
    not as a serovar of its own. The two rows are one formula (`D1:-:-`), so the rule
    makes Gallinarum the only name — whichever of the two rows the lookup reaches."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "D1", "genes": ["o_D1"]}]},
            {"key": "h1", "entries": [{"name": "g,m", "genes": ["h1_gm"]}]},
            {"key": "h2", "entries": [{"name": "1,7", "genes": ["h2_17"]}]},
        ],
        formulas=[
            {"o": "D1", "h1": "-", "h2": "-", "serovar": "Pullorum"},
            {"o": "D1", "h1": "-", "h2": "-", "serovar": "Gallinarum"},
        ],
        serovar_o={"Gallinarum": "_1_,9,12", "Pullorum": "_1_,9,12"},
        naming_priority=[{"primary": "Gallinarum", "others": ["Pullorum"], "formula": "D1:-:-"}],
    )
    calls = {"invA": _call("invA"), "o_D1": _call("o_D1")}  # non-motile: no phase read
    call = evaluate_serotype(calls, document)
    assert call.phenotype == "Gallinarum"
    assert call.antigenic_formula == "_1_,9,12:-:-"
    assert call.runner_up is not None and call.runner_up.phenotype == "Pullorum"
    # A twin named by convention is a resolved ambiguity, never `high`.
    assert call.confidence == "medium"


def test_a_strain_with_h1_z4_z23_and_no_phase_2_is_corvallis() -> None:
    """`C2-C3:z4,z23:-` is reached through the H2-may-be-missing rows of Corvallis
    (`8,20:z4,z23:z6`) and of Chailey (`6,8:z4,z23:e,n,z15`) alike, and the O call stops
    at the group, so the antigens cannot choose. Row order used to name Chailey and print
    its O (`6,8`); the rule names Corvallis, and the formula carries Corvallis's own O."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "C2-C3", "genes": ["o_C2"]}]},
            {"key": "h1", "entries": [{"name": "z4,z23", "genes": ["h1_z4z23"]}]},
            {
                "key": "h2",
                "entries": [
                    {"name": "e,n,z15", "genes": ["h2_enz15"]},
                    {"name": "z6", "genes": ["h2_z6"]},
                ],
            },
        ],
        formulas=[
            {"o": "C2-C3", "h1": "z4,z23", "h2": "e,n,z15", "serovar": "Chailey"},
            {"o": "C2-C3", "h1": "z4,z23", "h2": "-", "serovar": "Chailey"},
            {"o": "C2-C3", "h1": "z4,z23", "h2": "z6", "serovar": "Corvallis"},
            {"o": "C2-C3", "h1": "z4,z23", "h2": "-", "serovar": "Corvallis"},
        ],
        serovar_o={"Corvallis": "8,_20_", "Chailey": "6,8"},
        naming_priority=[
            {
                "primary": "Corvallis",
                "others": ["Chailey"],
                "scope": "h2_absent",
                "formula": "C2-C3:z4,z23:-",
            }
        ],
    )
    base = {"invA": _call("invA"), "o_C2": _call("o_C2"), "h1_z4z23": _call("h1_z4z23")}
    call = evaluate_serotype(base, document)
    assert call.phenotype == "Corvallis"
    assert call.antigenic_formula == "8,_20_:z4,z23:-"
    assert call.runner_up is not None and call.runner_up.phenotype == "Chailey"
    assert any(
        note.startswith("nomenclature priority: Corvallis over Chailey") for note in call.notes
    )
    # With a phase 2 read, each row stands alone and the rule stays out of it.
    assert (
        evaluate_serotype({**base, "h2_enz15": _call("h2_enz15")}, document).phenotype == "Chailey"
    )
    assert evaluate_serotype({**base, "h2_z6": _call("h2_z6")}, document).phenotype == "Corvallis"


def test_a_rule_speaks_for_every_call_of_its_twin_unless_scoped() -> None:
    """A naming rule takes its twins' name wherever it comes up — that is what makes
    `Hindmarsh → Bovismorbificans` a rename. It is why the Corvallis rule must carry
    `scope: h2_absent`: unscoped, it would also take a Chailey read on its own phase 2."""

    def document(scope: str) -> SerotypeDocumentV2:
        return _document(
            antigens=[
                {"key": "o", "entries": [{"name": "C2-C3", "genes": ["o_C2"]}]},
                {"key": "h1", "entries": [{"name": "z4,z23", "genes": ["h1_z4z23"]}]},
                {"key": "h2", "entries": [{"name": "e,n,z15", "genes": ["h2_enz15"]}]},
            ],
            formulas=[
                {"o": "C2-C3", "h1": "z4,z23", "h2": "e,n,z15", "serovar": "Chailey"},
            ],
            naming_priority=[
                {
                    "primary": "Corvallis",
                    "others": ["Chailey"],
                    "scope": scope,
                    "formula": "C2-C3:z4,z23:-",
                }
            ],
        )

    calls = {
        "invA": _call("invA"),
        "o_C2": _call("o_C2"),
        "h1_z4z23": _call("h1_z4z23"),
        "h2_enz15": _call("h2_enz15"),
    }
    assert evaluate_serotype(calls, document("any")).phenotype == "Corvallis"
    assert evaluate_serotype(calls, document("h2_absent")).phenotype == "Chailey"


def test_the_bundled_panel_carries_every_curated_naming_rule() -> None:
    """The curated file and the bundled panel must name the same twins in the same
    order: a rule added to one and not to the other silently never fires."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("import_upstream", IMPORTER)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)

    scripts = IMPORTER.parent
    curated = module._read_naming_priority(scripts / "naming_priority.json")
    panel = json.loads(
        (
            scripts.parents[1] / "src" / "gspec" / "data" / "dbs" / "sen_sero" / "serotype.json"
        ).read_text(encoding="utf-8")
    )

    panel_rules = panel["naming_priority"]
    panel_rules = panel["naming_priority"]
    assert [
        (r["primary"], list(r["others"]), r.get("report") or "primary", r.get("scope") or "any")
        for r in panel_rules
    ] == [
        (r["primary"], list(r["others"]), r.get("report") or "primary", r.get("scope") or "any")
        for r in curated
    ]
    serovars = {row["serovar"] for row in panel["formulas"]}
    assert ("Gallinarum", ["Pullorum"], "primary", "any") in [
        (r["primary"], list(r["others"]), r.get("report") or "primary", r.get("scope") or "any")
        for r in curated
    ]
    assert ("Corvallis", ["Chailey"], "primary", "h2_absent") in [
        (r["primary"], list(r["others"]), r.get("report") or "primary", r.get("scope") or "any")
        for r in curated
    ]
    assert {"Gallinarum", "Pullorum", "Corvallis", "Chailey"} <= serovars


def test_a_genome_with_neither_o_nor_phase_1_read_is_not_named() -> None:
    """The non-motile rows (`-` in both phases) are the only ones an absent phase 1
    can reach, and a missing O group widens to every serogroup: a genome in which
    neither the O antigen nor phase 1 was read therefore matched Gallinarum and
    Pullorum on what was *not* read. Their tie hid it (the call read as unnamed);
    the naming rule that resolves the tie would have named it Gallinarum."""
    document = _document(
        antigens=[
            {"key": "o", "entries": [{"name": "D1", "genes": ["o_D1"]}]},
            {"key": "h1", "entries": [{"name": "g,m", "genes": ["h1_gm"]}]},
            {"key": "h2", "entries": [{"name": "z6", "genes": ["h2_z6"]}]},
        ],
        formulas=[
            {"o": "D1", "h1": "-", "h2": "-", "serovar": "Pullorum"},
            {"o": "D1", "h1": "-", "h2": "-", "serovar": "Gallinarum"},
        ],
        serovar_o={"Gallinarum": "_1_,9,12", "Pullorum": "_1_,9,12"},
        naming_priority=[{"primary": "Gallinarum", "others": ["Pullorum"], "formula": "D1:-:-"}],
    )
    nothing = evaluate_serotype({"invA": _call("invA")}, document)
    assert nothing.phenotype is None  # unnamed, as it reads in the TSV (`-`)
    assert nothing.confidence == "low"
    assert not nothing.ambiguous
    assert any("neither the O antigen nor phase 1 was read" in n for n in nothing.notes)
    # A phase 2 alone does not change that.
    only_h2 = evaluate_serotype({"invA": _call("invA"), "h2_z6": _call("h2_z6")}, document)
    assert only_h2.phenotype is None
    assert only_h2.confidence == "low"
    # With the O antigen read, the non-motile formula is evidence and stands.
    named = evaluate_serotype({"invA": _call("invA"), "o_D1": _call("o_D1")}, document)
    assert named.phenotype == "Gallinarum"


def _phase_document() -> SerotypeDocumentV2:
    """Minimal Newport/Z39 panel: H1 z39 and e,h, H2 1,2, O:6,8."""
    return _document(
        antigens=[
            {"key": "o", "entries": [{"name": "6,8", "genes": ["o_68"]}]},
            {
                "key": "h1",
                "entries": [
                    {"name": "z39", "genes": ["h1_z39"]},
                    {"name": "e,h", "genes": ["h1_e_h"]},
                ],
            },
            {"key": "h2", "entries": [{"name": "1,2", "genes": ["h2_12"]}]},
        ],
        formulas=[
            {"o": "6,8", "h1": "e,h", "h2": "1,2", "serovar": "Newport"},
            {"o": "6,8", "h1": "z39", "h2": "1,2", "serovar": "Z39"},
        ],
    )


def test_phase_ends_demote_a_cross_reacting_h1_locus() -> None:
    """H1 z39 and H2 1,2 at one locus: the ends say H2 (phase 100 vs 54), so
    the z39 reading is removed and the real e,h fliC elsewhere is called."""
    calls = {
        "invA": _call("invA"),
        "o_68": _call("o_68"),
        "h1_z39": _call(
            "h1_z39",
            identity=96.4,
            coverage=100.0,
            contig="ctg1",
            start=100,
            end=1500,
            phase=54.0,
        ),
        "h2_12": _call(
            "h2_12",
            identity=99.9,
            coverage=100.0,
            contig="ctg1",
            start=100,
            end=1500,
            phase=100.0,
        ),
        "h1_e_h": _call(
            "h1_e_h",
            identity=99.9,
            coverage=90.0,
            contig="ctg2",
            start=100,
            end=1400,
            phase=100.0,
        ),
    }
    call = evaluate_serotype(calls, _phase_document())
    assert call.phenotype == "Newport"


def test_a_locus_one_family_matches_near_identically_is_its_gene_without_the_ends() -> None:
    """Different antigens at one locus and an ends signal that does not separate
    them: the locus is still one physical gene, and it is the family's whose hit
    is near-identical — the other family's hit there is the conserved flagellin
    middle cross-reacting. (The typing-stage phase guard once left both names in
    place in this case; the engine now settles such a locus by ownership, so the
    z39 reading is demoted and the genome, with no phase 1 read, carries a
    formula the table does not list, at low confidence.)"""
    calls = {
        "invA": _call("invA"),
        "o_68": _call("o_68"),
        "h1_z39": _call(
            "h1_z39",
            identity=96.4,
            coverage=100.0,
            contig="ctg1",
            start=100,
            end=1500,
            phase=100.0,
        ),
        "h2_12": _call(
            "h2_12",
            identity=99.9,
            coverage=100.0,
            contig="ctg1",
            start=100,
            end=1500,
            phase=100.0,
        ),
    }
    call = evaluate_serotype(calls, _phase_document())
    assert call.phenotype == "Salmonella 6,8:-:1,2 (serovar not in the formula table)"
    assert call.confidence == "low"
