"""The gene-panel section of docs/databases(.zh).md names only genes the panels carry.

Every backticked token in that section that is a gene of some bundled panel must belong to
one of the panels the subsection heading names, so a gene cannot be documented under the
wrong organism (or invented) without this failing. Tokens that are not genes — antigen
names, scheme names, call labels, terms the prose explains — are skipped explicitly.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from gspec.dbcodec import decode_seqid, is_gspec_header
from gspec.fasta import iter_fasta

REPO = Path(__file__).resolve().parents[1]
BUNDLED = REPO / "src" / "gspec" / "data" / "dbs"
HEADINGS = {
    "docs/databases.md": "## Gene panels by organism",
    "docs/databases.zh.md": "## 各菌种基因面板",
}

#: Backticked prose terms that are not gene ids of any panel.
NOT_GENES = frozenset(
    {
        # notation
        "_n_",
        # gene families and loci the prose names generically
        "wzx",
        "wzy",
        "rfb",
        "fliC",
        "fljB",
        "fljA",
        "hin",
        "gtr",
        "oac",
        "ctxAB",
        "stx",
        "ctx",
        "ipaH",
        "rfp",
        "lacY",
        "galE",
        "gntR",
        "gac",
        "gcc",
        "cps",
        "wbeT",
        "cpn60",
        "tcdC",
        "egc",
        "OL*",
        "KL*",
        "lpg0745",
        "lpg0779",
        "stx2c",  # documented as NOT recorded by the panel
        "stx2d",
        "ompW",  # the key gene behind vch_oagc's `VCH_OMPW_CONTROL` record
        # schemes, calls, columns, fallbacks, biotype labels
        "RUNNER_UP",
        "PHENOTYPE",
        "dt+",
        "dt-",
        "naming_priority",
        "risk_monitoring",
        "gb4789_6",
        "OUT",
        "KUT",
        "IIa",
        "IIb",
        "IIc",
        "IVb",
        "IVb-v",
        "non-typeable",
        "2av",  # serotype-variant labels, not genes
        "Yv",
        # non-bundled providers the intro names, and the composite recipe that
        # screens two bundled panels rather than carrying genes of its own
        "card",
        "resfinder",
        "ncbi",
        "cje_penner",
        # the formula-row field that marks a row no genome can resolve, and the antigen
        # factors the sen_sero prose names as having no reference in the panel
        "unreachable",
        "z44",
        "z60",
        "z64",
        "z67",
        "z91",
        # SISTR's spelling of the O:48 group on its formula rows (its FASTAs name the
        # antigen `Y`); a formula token the widening class reaches, not an antigen entry
        "Y1",
        # the mash prescreen's prose: the panel's rule block, the screen option that names
        # a sketch library, and the row prefix its neighbour labels ride in
        "neighbours",
        # optional serotype display-name table field (gspec.serotype/2)
        "serovar_names_zh",
        "--mash-library",
        "mash",
    }
)


def _panel_genes() -> dict[str, frozenset[str]]:
    out: dict[str, frozenset[str]] = {}
    for bundled in sorted(BUNDLED.iterdir()):
        sequences = bundled / "sequences"
        if not sequences.is_file():
            continue
        genes: set[str] = set()
        for record in iter_fasta(sequences):
            gene = (
                decode_seqid(record.id, bundled.name).gene
                if is_gspec_header(record.id)
                else record.id
            )
            genes.add(gene)
        out[bundled.name] = frozenset(genes)
    return out


def _antigen_names() -> frozenset[str]:
    """Antigen names a bundled panel declares (H1 `i`, `z10`, …): prose, not genes."""
    names: set[str] = set()
    for document in BUNDLED.glob("*/serotype.json"):
        for family in json.loads(document.read_text(encoding="utf-8")).get("antigens", []):
            names.update(entry["name"] for entry in family.get("entries", []))
    return frozenset(names)


PANELS = _panel_genes()
ANTIGENS = _antigen_names()


def _token_matches(token: str, gene: str) -> bool:
    """Exact, or a `*` wildcard standing for any run of characters."""
    if "*" not in token:
        return token == gene
    return re.fullmatch(re.escape(token).replace(r"\*", ".*"), gene) is not None


def _gene_shaped(token: str) -> bool:
    """Not a formula, a phrase or bare punctuation."""
    has_word = re.search(r"[A-Za-z0-9]", token) is not None
    return has_word and not re.search(r"[\s:/.,()\[\]{}<>=…]", token)


def _sections(text: str, heading: str) -> list[tuple[list[str], str]]:
    """``(panels named in the heading, body)`` for each organism subsection."""
    start = text.index(heading)
    end = text.index("\n## ", start + len(heading))
    intro, *rest = re.split(r"\n### ", text[start:end])
    sections: list[tuple[list[str], str]] = [([], intro)]
    for part in rest:
        title, _, body = part.partition("\n")
        panels = [name for name in re.findall(r"`([^`]+)`", title) if name in PANELS]
        assert panels, f"subsection heading names no bundled panel: {title!r}"
        sections.append((panels, title + "\n" + body))
    return sections


def _carried_by(token: str) -> set[str]:
    return {name for name, genes in PANELS.items() if any(_token_matches(token, g) for g in genes)}


@pytest.mark.parametrize(("doc", "heading"), sorted(HEADINGS.items()))
def test_documented_genes_exist_in_the_organisms_panels(doc: str, heading: str) -> None:
    text = (REPO / doc).read_text(encoding="utf-8")
    checked = 0
    for panels, body in _sections(text, heading):
        for token in re.findall(r"`([^`]+)`", body):
            if not _gene_shaped(token) or token in NOT_GENES or token in ANTIGENS:
                continue
            if token in PANELS:  # a database name mentioned in the prose
                continue
            carrying = _carried_by(token)
            assert carrying, (
                f"{doc}: `{token}` is neither a gene of any bundled panel nor a listed prose term"
            )
            if panels:
                assert carrying & set(panels), f"{doc}: `{token}` is not carried by {panels}"
            checked += 1
    assert checked > 80, (
        f"{doc}: only {checked} gene tokens checked; the section moved or the parser broke"
    )


def test_both_languages_name_the_same_genes() -> None:
    """The Chinese section documents exactly the genes the English one does."""
    documented: list[set[str]] = []
    for doc, heading in sorted(HEADINGS.items()):
        text = (REPO / doc).read_text(encoding="utf-8")
        found: set[str] = set()
        for _panels, body in _sections(text, heading):
            for token in re.findall(r"`([^`]+)`", body):
                if (
                    _gene_shaped(token)
                    and token not in NOT_GENES
                    and token not in PANELS
                    and _carried_by(token)
                ):
                    found.add(token)
        documented.append(found)
    assert documented[0] == documented[1]
