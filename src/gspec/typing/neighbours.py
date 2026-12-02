"""How a genome's nearest reference genomes steer a serotype call.

The antigen panel and a sketch library of labelled genomes answer different
questions. ``wzx``/``wzy`` and the flagellins say which O and H factors a genome
carries — the serovar, when every antigen is read; nothing, when the assembly
broke the ``rfb`` cluster. A mash distance says which labelled reference genomes
the genome is — never the serovar on its own, since twins and O variants share
a genome. This module is the policy that keeps each in its place:

1. the whole panel is evaluated as before (``full``);
2. the serovars of the nearest labels are the **candidates**; the panel is
   evaluated again, cut down to the antigens their formulas name (``cut``), and
   the cut's call is taken when it names one of them and the whole panel did
   not settle on a name — or named one the candidates contradict, with the
   nearest candidate close;
3. an O group the antigen genes did not read is supplied from the candidates
   when they agree on one, and the formula is looked up again.

Every threshold lives in the panel (``NeighbourRules``); nothing here decides
on its own. The module wraps the engine rather than entering it: the caller
passes the panel evaluation, and the rules only choose between its answers.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping

from gspec.align.mash import neighbours as neighbour_labels
from gspec.cluster.core import GeneCall
from gspec.typing.results import SchemeCall
from gspec.typing.serotype_models import (
    FALLBACK_PHASE,
    FamilyKey,
    NeighbourRules,
    SerotypeDocumentV2,
    VariantCheck,
)

#: The panel evaluation these rules wrap: one genome's calls and the document in,
#: the call out (``serotype_engine._evaluate_v2``).
Core = Callable[[Mapping[str, GeneCall], SerotypeDocumentV2], SchemeCall]

#: What the engine prints for a formula the table does not carry.
_PARTIAL = "serovar not in the formula table"


def _names(call: SchemeCall) -> bool:
    """Whether the call names one serovar — not a fallback, a bare formula or a tie."""
    phenotype = call.phenotype
    return phenotype is not None and phenotype != FALLBACK_PHASE and _PARTIAL not in phenotype


def _settled(call: SchemeCall) -> bool:
    return _names(call) and call.confidence != "low"


def _describe(call: SchemeCall) -> str:
    if call.phenotype is None:
        tied = ", ".join(entry.phenotype for entry in call.ambiguous)
        return f"an ambiguous call ({tied})" if tied else "an ambiguous call"
    if not _names(call):
        return call.phenotype
    return f"{call.confidence} {call.phenotype}"


def _distance(identity_pct: float) -> float:
    return 1.0 - identity_pct / 100.0


def _variant_formula_labels(document: SerotypeDocumentV2) -> dict[str, VariantCheck]:
    """Library labels that name a formula a variant rule owns.

    A sketch library labels its references with the serovar when the table has
    one and with the antigenic formula otherwise (``I 1,4,[5],12:b:-``). A
    formula the panel no longer carries as a row — because a biotype marker,
    not an antigen row, decides its name — must still steer the neighbour
    policy: its label is a candidate for the O-group supply and for the
    candidate-antigen cut, exactly like a serovar label.
    """
    numeric = document.o_numeric.get("enterica", {})
    labels: dict[str, VariantCheck] = {}
    for rule in document.variant_checks:
        o = numeric.get(rule.o)
        if o:
            labels[f"I {o}:{rule.h1}:{rule.h2}"] = rule
            labels[f"{o}:{rule.h1}:{rule.h2}"] = rule
    return labels


def _forward(
    near: list[tuple[str, float]], rules: NeighbourRules, document: SerotypeDocumentV2
) -> list[str]:
    """The candidate serovars: the nearest labels the table knows, nearest first.

    A label counts towards ``candidates`` whether or not the table carries it
    (the neighbours are ranked without regard to the panel), and none beyond
    ``max_distance`` is a candidate however highly it ranks.
    """
    known = {row.serovar for row in document.formulas}
    variant = _variant_formula_labels(document)
    forward: list[str] = []
    for rank, (label, identity) in enumerate(near, 1):
        if rank > rules.candidates or _distance(identity) > rules.max_distance:
            break
        if label in known or label in variant:
            forward.append(label)
    return forward


def _antigen_of(document: SerotypeDocumentV2) -> dict[str, tuple[FamilyKey, str]]:
    return {
        gene: (family.key, entry.name)
        for family in document.antigens
        for entry in family.entries
        for gene in entry.genes
    }


def _candidate_antigens(
    forward: list[str], document: SerotypeDocumentV2
) -> frozenset[tuple[FamilyKey, str]]:
    """The antigens the candidates' formulas name, each with its similarity class
    (the lookup widens a token to its class, so the cut must keep the class)."""
    wanted = set(forward)
    variant = _variant_formula_labels(document)
    antigens: set[tuple[FamilyKey, str]] = set()

    def add(family: FamilyKey, token: str) -> None:
        if token == FALLBACK_PHASE:
            return
        antigens.add((family, token))
        for group in document.similarity_groups.get(family, ()):
            if token in group:
                antigens.update((family, member) for member in group)

    for row in document.formulas:
        if row.serovar not in wanted:
            continue
        add("o", row.o)
        add("h1", row.h1)
        add("h2", row.h2)
    for label in wanted & set(variant):
        rule = variant[label]
        add("o", rule.o)
        add("h1", rule.h1)
        add("h2", rule.h2)
    return frozenset(antigens)


def _cut(
    calls: Mapping[str, GeneCall],
    document: SerotypeDocumentV2,
    keep: frozenset[tuple[FamilyKey, str]],
) -> dict[str, GeneCall]:
    """The calls reduced to the candidate antigens; everything that is not an
    antigen reference (markers, the subspecies hit, the neighbour rows) stays."""
    antigen_of = _antigen_of(document)
    reduced: dict[str, GeneCall] = {}
    for gene, call in calls.items():
        antigen = antigen_of.get(gene)
        if antigen is None or antigen in keep:
            reduced[gene] = call
    return reduced


def _shares_a_formula(document: SerotypeDocumentV2, first: str, second: str) -> bool:
    """Whether two serovars have a formula row in common (twins, a phase-off alias)."""

    def keys(serovar: str) -> set[tuple[str, str, str]]:
        return {(row.o, row.h1, row.h2) for row in document.formulas if row.serovar == serovar}

    return bool(keys(first) & keys(second))


def _cut_decides(
    full: SchemeCall,
    cut: SchemeCall,
    forward: list[str],
    near: list[tuple[str, float]],
    rules: NeighbourRules,
    document: SerotypeDocumentV2,
) -> bool:
    """Whether the cut's call replaces the whole panel's.

    Only a call that names a forwarded serovar (or a twin of one) may; a cut
    that names anything else is a cross-reaction with fewer competitors. The
    whole panel's named call yields when it is unsettled, or when it names a
    serovar the candidates contradict and the nearest candidate is close —
    a distant neighbour does not overrule antigens that were read.
    """
    if not _names(cut):
        return False
    named = cut.phenotype or ""
    variant = _variant_formula_labels(document)

    def forwarded(label: str) -> bool:
        if named == label or _shares_a_formula(document, named, label):
            return True
        rule = variant.get(label)
        return rule is not None and named in (rule.positive, rule.negative)

    if not any(forwarded(label) for label in forward):
        return False
    if not _settled(full):
        return True
    if full.phenotype is not None and any(
        full.phenotype == label or _shares_a_formula(document, full.phenotype, label)
        for label in forward
    ):
        return False
    nearest = next((identity for label, identity in near if label == forward[0]), 0.0)
    return _distance(nearest) <= rules.strong_distance


def _phases(call: SchemeCall) -> list[str]:
    return (call.antigenic_formula or "").split(":")


def _o_unread(call: SchemeCall) -> bool:
    """The O family read nothing (``-:i:1,2``, or ``IIIb -:i:z`` outside enterica)."""
    parts = _phases(call)
    return bool(parts) and parts[0].rstrip().endswith(FALLBACK_PHASE)


def _h1_read(call: SchemeCall) -> bool:
    parts = _phases(call)
    return len(parts) == 3 and parts[1] != FALLBACK_PHASE


def _agreed_group(
    near: list[tuple[str, float]], rules: NeighbourRules, document: SerotypeDocumentV2
) -> tuple[str, list[tuple[str, float]]] | None:
    """The one O group every close neighbour carries, with those neighbours.

    A class token the panel declares under another name (``Y1`` is ``Y``) is
    resolved to that name, since it is a gene that has to be supplied.
    """
    close = [
        (label, identity) for label, identity in near if _distance(identity) <= rules.o_distance
    ]
    if not close:
        return None
    labels = {label for label, _ in close}
    variant = _variant_formula_labels(document)
    groups = {row.o for row in document.formulas if row.serovar in labels}
    groups.update(variant[label].o for label in labels & set(variant))
    if len(groups) != 1:
        return None
    group = next(iter(groups))
    declared = {
        entry.name for family in document.antigens if family.key == "o" for entry in family.entries
    }
    if group not in declared:
        members = sorted(
            {
                member
                for classes in document.similarity_groups.get("o", ())
                if group in classes
                for member in classes
                if member in declared
            }
        )
        if not members:
            return None
        group = members[0]
    return group, close


def _o_genes(document: SerotypeDocumentV2, group: str) -> tuple[str, ...]:
    """Every reference of one O group, both loci: the family reconciles ``wzx``
    with ``wzy``, and one locus alone would read as half the evidence."""
    return tuple(
        gene
        for family in document.antigens
        if family.key == "o"
        for entry in family.entries
        if entry.name == group
        for gene in entry.genes
    )


def _supplied(gene: str) -> GeneCall:
    return GeneCall(
        gene_id=gene,
        start=0,
        end=0,
        strand="+",
        coverage_pct=100.0,
        identity_pct=100.0,
        verdict="present",
    )


def _inferred(
    supplied_call: SchemeCall,
    genes: tuple[str, ...],
    group: str,
    close: list[tuple[str, float]],
) -> SchemeCall:
    """The call re-made with the supplied O group, saying so.

    The supplied genes are not evidence a lab can check, so they leave the
    components (and with them the GENES column); the O note names the
    neighbours instead. A formula completed this way is never ``high``.
    """
    evidence = ", ".join(f"{label} {identity:.2f}%" for label, identity in close)
    notes = tuple(
        f"O: {group} inferred from the nearest reference genomes ({evidence});"
        " the O-antigen genes were not read"
        if note.startswith("O: ")
        else note
        for note in supplied_call.notes
    )
    synthetic = {f"antigen:{gene}" for gene in genes}
    return supplied_call.model_copy(
        update={
            "notes": notes,
            "components": tuple(
                component
                for component in supplied_call.components
                if component.name not in synthetic
            ),
            "confidence": "medium"
            if supplied_call.confidence == "high"
            else supplied_call.confidence,
        }
    )


def evaluate_with_neighbours(
    calls: Mapping[str, GeneCall], document: SerotypeDocumentV2, core: Core
) -> SchemeCall:
    """The panel's call for one genome, steered by the mash neighbours its table carries.

    ``document.neighbours`` must be declared (the dispatcher checks); a genome
    without neighbour rows gets the plain evaluation. Whatever the neighbours
    change is said in the notes, and the neighbours themselves ride along as
    evidence (``<label> <identity%>``, nearest first).
    """
    full = core(calls, document)
    near = neighbour_labels(calls)
    rules = document.neighbours
    if not near or rules is None:
        return full

    call = full
    base = calls
    notes: list[str] = []
    forward = _forward(near, rules, document)
    cut_note: str | None = None
    if forward:
        cut_calls = _cut(calls, document, _candidate_antigens(forward, document))
        cut = core(cut_calls, document)
        cut_note = (
            "named from the antigens of the serovars the nearest reference genomes put"
            f" forward ({', '.join(forward)}); the whole panel gave {_describe(full)}"
        )
        if _cut_decides(full, cut, forward, near, rules, document):
            call, base = cut, cut_calls
            notes.append(cut_note)
        elif _o_unread(cut) and _h1_read(cut):
            # The cut names nothing, or names through the widening an unread O
            # group gets, for want of that O group: its antigens, not the whole
            # panel's, are the ones a supplied O group may complete.
            base = cut_calls
    if _o_unread(call) and _h1_read(call):
        agreed = _agreed_group(near, rules, document)
        genes = _o_genes(document, agreed[0]) if agreed is not None else ()
        if agreed is not None and genes:
            supplied = core({**base, **{gene: _supplied(gene) for gene in genes}}, document)
            named = supplied.phenotype or ""
            forwarded = base is calls or any(
                named == label or _shares_a_formula(document, named, label) for label in forward
            )
            if _names(supplied) and forwarded:
                call = _inferred(supplied, genes, agreed[0], agreed[1])
                if cut_note is not None and cut_note not in notes:
                    notes.append(cut_note)  # the cut did take, once the O group was there
                notes.append(
                    "O group read from no antigen gene: supplied from the reference genomes"
                    " and the formula looked up again"
                )
    confidence = "medium" if notes and call.confidence == "high" else call.confidence
    shown = tuple(f"{label} {identity:.2f}" for label, identity in near)
    return call.model_copy(
        update={
            "confidence": confidence,
            "notes": (*call.notes, *notes, f"nearest reference genomes: {', '.join(shown)}"),
            "neighbours": shown,
        }
    )
