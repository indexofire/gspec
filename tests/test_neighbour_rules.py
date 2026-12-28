"""Neighbour rules (typing/neighbours.py): how a genome's mash neighbours steer a
serotype call, on synthetic calls. Three promises are pinned: the neighbours never
name a serovar on their own (the antigens decide), a settled call yields only to a
close neighbour, and whatever the neighbours changed is said in the notes.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from gspec.cli import app
from gspec.cluster.core import GeneCall
from gspec.db.bundled import find_bundled, materialize_bundled
from gspec.dbcodec import decode_seqid
from gspec.fasta import iter_fasta
from gspec.typing.results import SchemeCall
from gspec.typing.serotype_engine import evaluate_serotype
from gspec.typing.serotype_models import (
    NeighbourRules,
    SerotypeDocumentV2,
    read_serotype_document,
)

# A small panel: three O groups, three phase-1 antigens, one phase-2 antigen.
#   Alpha   4:i:1,2      Beta  9:g,m:-     Gamma 4:g,m:1,2 (what a cross-reaction completes)
#   Delta   2:a:-        Alpha-twin shares Alpha's formula row
ANTIGENS = (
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
)
FORMULAS = (
    {"o": "4", "h1": "i", "h2": "1,2", "serovar": "Alpha"},
    {"o": "9", "h1": "g,m", "h2": "-", "serovar": "Beta"},
    {"o": "4", "h1": "g,m", "h2": "1,2", "serovar": "Gamma"},
    {"o": "2", "h1": "a", "h2": "-", "serovar": "Delta"},
    {"o": "4", "h1": "i", "h2": "1,2", "serovar": "Alpha-twin"},
)
RULES = NeighbourRules()
runner = CliRunner()


def _panel(rules: NeighbourRules | None = RULES, **overrides: object) -> SerotypeDocumentV2:
    payload: dict[str, object] = {
        "schema": "gspec.serotype/2",
        "name": "sal_test",
        "identity_floor": 90.0,
        "coverage_floor": 60.0,
        "margin": 0.01,
        "antigens": [dict(family) for family in ANTIGENS],
        "formulas": [dict(row) for row in FORMULAS],
        "fallback": "Not Salmonella",
        "neighbours": rules,
    }
    payload.update(overrides)
    return SerotypeDocumentV2.model_validate(payload)


def _call(gene: str, identity: float = 100.0, coverage: float = 100.0) -> GeneCall:
    return GeneCall(
        gene_id=gene,
        start=1,
        end=600,
        strand="+",
        coverage_pct=coverage,
        identity_pct=identity,
        verdict="present",
        contig=f"ctg_{gene}",
    )


def _mash(label: str, identity: float) -> GeneCall:
    """A neighbour row as `gspec typing` folds it from a screen table."""
    return GeneCall(
        gene_id=f"mash__{label}",
        start=1,
        end=1,
        strand="+",
        coverage_pct=95.0,
        identity_pct=identity,
        verdict="present",
        contig="*",
    )


def _genes(call: SchemeCall) -> set[str]:
    return {component.name.removeprefix("antigen:") for component in call.components}


def test_without_neighbour_rows_the_call_is_the_plain_one() -> None:
    calls = {"o_4": _call("o_4"), "h1_i": _call("h1_i"), "h2_12": _call("h2_12")}
    plain = evaluate_serotype(calls, _panel(None))
    steered = evaluate_serotype(calls, _panel())
    assert steered.phenotype == plain.phenotype == "Alpha"
    assert steered.notes == plain.notes and steered.neighbours is None


def test_neighbour_rows_are_ignored_when_the_panel_declares_no_rules() -> None:
    calls = {"o_9": _call("o_9"), "h1_gm": _call("h1_gm"), "mash__Alpha": _mash("Alpha", 99.99)}
    call = evaluate_serotype(calls, _panel(None))
    assert call.phenotype == "Beta" and call.neighbours is None
    assert not any("reference genomes" in note for note in call.notes)


def test_a_cross_reaction_is_cut_away_by_the_candidates() -> None:
    """An `i` genome whose `g,m` cross-reaction scores higher reads `4:g,m:1,2`
    (Gamma); the neighbours forward Alpha, the cut keeps only Alpha's antigens,
    and the true `i` names Alpha."""
    calls = {
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i", identity=97.0),
        "h1_gm": _call("h1_gm", identity=99.0),
        "h2_12": _call("h2_12"),
        "mash__Alpha": _mash("Alpha", 99.9),
        "mash__Alpha-twin": _mash("Alpha-twin", 99.8),
    }
    call = evaluate_serotype(calls, _panel())
    assert call.phenotype == "Alpha"
    assert call.antigenic_formula == "4:i:1,2"
    assert _genes(call) == {"o_4", "h1_i", "h2_12"}
    assert any(
        "named from the antigens of the serovars the nearest reference genomes put forward" in n
        for n in call.notes
    )
    assert any("the whole panel gave" in n for n in call.notes)
    assert call.neighbours == ("Alpha 99.90", "Alpha-twin 99.80")
    assert any(
        note.startswith("nearest reference genomes: Alpha 99.90, Alpha-twin 99.80")
        for note in call.notes
    )


def test_a_settled_call_the_candidates_agree_with_stands() -> None:
    calls = {"o_9": _call("o_9"), "h1_gm": _call("h1_gm"), "mash__Beta": _mash("Beta", 99.99)}
    call = evaluate_serotype(calls, _panel())
    assert call.phenotype == "Beta" and call.confidence == "high"
    assert not any("named from the antigens" in note for note in call.notes)
    # the neighbours ride along as evidence either way
    assert call.neighbours == ("Beta 99.99",)


@pytest.mark.parametrize(("identity", "expected"), [(99.95, "Alpha"), (99.0, "Gamma")])
def test_a_settled_call_the_candidates_contradict_yields_only_to_a_close_neighbour(
    identity: float, expected: str
) -> None:
    """Gamma read on a cross-reaction; the neighbours forward Alpha. At mash
    distance 0.0005 the cut's Alpha replaces Gamma, at 0.01 the read antigens stand."""
    calls = {
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i", identity=97.0),
        "h1_gm": _call("h1_gm", identity=99.0),
        "h2_12": _call("h2_12"),
        "mash__Alpha": _mash("Alpha", identity),
    }
    call = evaluate_serotype(calls, _panel())
    assert call.phenotype == expected
    assert any("named from the antigens" in note for note in call.notes) == (expected == "Alpha")


def test_a_cut_that_names_a_serovar_the_neighbours_did_not_forward_is_refused() -> None:
    """The antigens read group 44 (Epsilon); the neighbour forwards Alpha, whose
    group 4 is a class mate of 44, so the cut keeps everything and names
    Epsilon again. A call the neighbours did not forward is not the cut's to make:
    the whole panel's call stands, untouched."""
    panel = _panel(
        antigens=[
            {
                "key": "o",
                "entries": [{"name": "4", "genes": ["o_4"]}, {"name": "44", "genes": ["o_44"]}],
            },
            *ANTIGENS[1:],
        ],
        formulas=[*FORMULAS, {"o": "44", "h1": "i", "h2": "1,2", "serovar": "Epsilon"}],
        similarity_groups={"o": [["4", "44"]]},
    )
    calls = {
        "o_44": _call("o_44"),
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12"),
        "mash__Alpha": _mash("Alpha", 99.99),
    }
    plain = evaluate_serotype({g: c for g, c in calls.items() if not g.startswith("mash__")}, panel)
    call = evaluate_serotype(calls, panel)
    assert call.phenotype == plain.phenotype == "Epsilon"
    assert call.confidence == plain.confidence == "high"
    assert not any("named from the antigens" in note for note in call.notes)


def test_a_twin_of_a_forwarded_serovar_is_a_forwarded_serovar() -> None:
    """The cut names Alpha (first-declared of the shared formula) while the
    neighbour was labelled Alpha-twin: one formula, so the cut decides."""
    calls = {
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i", identity=97.0),
        "h1_gm": _call("h1_gm", identity=99.0),
        "h2_12": _call("h2_12"),
        "mash__Alpha-twin": _mash("Alpha-twin", 99.9),
    }
    call = evaluate_serotype(calls, _panel())
    assert call.phenotype == "Alpha"
    assert any("put forward (Alpha-twin)" in note for note in call.notes)


def test_a_distant_neighbour_is_no_candidate() -> None:
    """Gamma read on a cross-reaction; the only neighbour is Alpha at distance
    0.06: beyond ``max_distance`` it forwards nothing and Gamma stands."""
    calls = {
        "o_4": _call("o_4"),
        "h1_i": _call("h1_i", identity=97.0),
        "h1_gm": _call("h1_gm", identity=99.0),
        "h2_12": _call("h2_12"),
        "mash__Alpha": _mash("Alpha", 94.0),
    }
    call = evaluate_serotype(calls, _panel())
    assert call.phenotype == "Gamma" and call.confidence == "high"
    assert not any("named from the antigens" in note for note in call.notes)
    assert call.neighbours == ("Alpha 94.00",)


def test_an_unread_o_group_is_supplied_when_the_neighbours_agree() -> None:
    """Phase 1 and 2 read, no O gene: `-:i:1,2` names nothing. One close
    neighbour carries group 4; it is supplied and the formula looked up again."""
    calls = {"h1_i": _call("h1_i"), "h2_12": _call("h2_12"), "mash__Alpha": _mash("Alpha", 99.95)}
    plain = evaluate_serotype(calls, _panel(None))
    assert plain.antigenic_formula == "-:i:1,2"
    call = evaluate_serotype(calls, _panel())
    assert call.phenotype == "Alpha" and call.antigenic_formula == "4:i:1,2"
    assert call.confidence == "medium"  # never high on a supplied antigen
    assert "o_4" not in _genes(call)  # the supplied gene is not evidence a lab can check
    note = next(note for note in call.notes if note.startswith("O: "))
    assert note == (
        "O: 4 inferred from the nearest reference genomes (Alpha 99.95%);"
        " the O-antigen genes were not read"
    )
    assert any("supplied from the reference genomes" in note for note in call.notes)


def test_no_o_group_is_supplied_without_phase_1() -> None:
    """The neighbours never name a serovar on their own: with no phase-1 antigen
    read, the unread O stays unread."""
    calls = {"h2_12": _call("h2_12"), "mash__Alpha": _mash("Alpha", 99.99)}
    call = evaluate_serotype(calls, _panel())
    assert call.antigenic_formula == "-:-:1,2"
    assert not any("supplied" in note for note in call.notes)


def test_no_o_group_is_supplied_when_the_neighbours_disagree() -> None:
    calls = {
        "h1_i": _call("h1_i"),
        "h2_12": _call("h2_12"),
        "mash__Alpha": _mash("Alpha", 99.99),
        "mash__Beta": _mash("Beta", 99.98),
    }
    call = evaluate_serotype(calls, _panel())
    assert call.antigenic_formula == "-:i:1,2"


def test_no_o_group_is_supplied_from_a_distant_neighbour() -> None:
    calls = {"h1_i": _call("h1_i"), "h2_12": _call("h2_12"), "mash__Alpha": _mash("Alpha", 99.0)}
    call = evaluate_serotype(calls, _panel())
    assert call.antigenic_formula == "-:i:1,2"


def test_a_class_token_is_supplied_as_its_declared_member() -> None:
    """The neighbour's serovar is keyed `Y1`, a class of the declared `Y`: the
    supplied gene is Y's."""
    panel = _panel(
        antigens=[{"key": "o", "entries": [{"name": "Y", "genes": ["o_Y"]}]}, *ANTIGENS[1:]],
        formulas=[{"o": "Y1", "h1": "i", "h2": "1,2", "serovar": "Alpha"}],
        similarity_groups={"o": [["Y", "Y1"]]},
    )
    calls = {"h1_i": _call("h1_i"), "h2_12": _call("h2_12"), "mash__Alpha": _mash("Alpha", 99.99)}
    call = evaluate_serotype(calls, panel)
    assert call.phenotype == "Alpha" and "o_Y" not in _genes(call)
    assert any(
        note.startswith("O: Y inferred from the nearest reference genomes") for note in call.notes
    )


def test_the_cut_and_the_supplied_o_work_together() -> None:
    """A cross-reaction cut away, then an O group the assembly lost supplied."""
    calls = {
        "h1_i": _call("h1_i", identity=97.0),
        "h1_gm": _call("h1_gm", identity=99.0),
        "h2_12": _call("h2_12"),
        "mash__Alpha": _mash("Alpha", 99.95),
    }
    call = evaluate_serotype(calls, _panel())
    assert call.phenotype == "Alpha" and call.antigenic_formula == "4:i:1,2"
    assert call.confidence == "medium"
    assert sum("named from the antigens" in note for note in call.notes) == 1
    assert sum("supplied from the reference genomes" in note for note in call.notes) == 1


def test_candidate_cut_keeps_every_overlapping_similarity_class() -> None:
    """Overlapping similarity groups are common in sen_sero (one token appears
    in several groups): the candidate cut must keep the union of all classes,
    not only the first group."""
    from gspec.typing.neighbours import candidate_antigens

    panel = _panel(similarity_groups={"h1": [("i", "g,m"), ("i", "a")]})
    antigens = candidate_antigens(["Alpha"], panel)
    assert ("h1", "i") in antigens
    assert ("h1", "g,m") in antigens
    assert ("h1", "a") in antigens


def test_rules_travel_through_the_typing_json(tmp_path: Path) -> None:
    """`gspec typing --format json` carries the neighbours of a serotype call as
    an additive member; the TSV carries them in NOTES. The genome is built from
    the panel's own references (group B, H1 `i`, H2 `1,2`), so the call is
    Typhimurium whether or not a neighbour was recorded."""
    bundled = find_bundled("sen_sero")
    assert bundled is not None
    datadir = tmp_path / "dd"
    materialize_bundled("sen_sero", datadir, quiet=True)
    document = read_serotype_document(datadir / "sen_sero" / "serotype.json")
    assert isinstance(document, SerotypeDocumentV2)
    genes = {
        decode_seqid(record.id, "sen_sero").gene: record.sequence
        for record in iter_fasta(bundled.sequences_path)
    }
    wanted = [
        next(
            entry.genes[0]
            for family in document.antigens
            if family.key == key
            for entry in family.entries
            if entry.name == name
        )
        for key, name in (("o", "B"), ("h1", "i"), ("h2", "1,2"))
    ]
    genome = tmp_path / "g.fna"
    genome.write_text(">ctg1\n" + "".join(genes[gene] for gene in wanted) + "\n", encoding="utf-8")
    table = tmp_path / "screen.tsv"
    # -N: the bundled sen_sero prescreens with its shipped library, and this
    # test writes the neighbour evidence by hand below
    screened = runner.invoke(
        app,
        [
            "screen",
            str(genome),
            "-d",
            "sen_sero",
            "--datadir",
            str(datadir),
            "-o",
            str(table),
            "--format",
            "tsv",
            "--quiet",
            "-N",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    with table.open("a", encoding="utf-8") as handle:
        handle.write(
            f"{genome}\t*\t1\t1\t+\tmash__Enteritidis\t1-950/1000\t=\t0/0\t95.00\t99.50\t"
            "sen_sero\tref1\tmash neighbour\tmash\n"
        )
    typed = runner.invoke(
        app, ["typing", str(table), "--datadir", str(datadir), "--format", "json", "--quiet"]
    )
    assert typed.exit_code == 0, typed.stderr
    call = json.loads(typed.stdout)["files"][0]["phenotypes"]["serotype"]
    assert call["phenotype"] == "Typhimurium"
    assert call["neighbours"] == ["Enteritidis 99.50"]
    flat = runner.invoke(app, ["typing", str(table), "--datadir", str(datadir), "--quiet"])
    assert "nearest reference genomes: Enteritidis 99.50" in flat.stdout
