"""The gspec.typing evaluation engine — the cluster path (stage 3).

Pure functions: one typing SCHEME (:class:`gspec.typing.models.TypingScheme`
from a gspec.typing/2 or /3 document) plus one file's cluster results
(ClusterReport)
become a phenotype call with an explainable score breakdown. The three rule
models score independently —
``weighted_genes`` normalizes gene-presence weights to [0, 1],
``cluster_match`` sums raw weighted locus components (per covered locus, best
locus wins, rank-order tie-break; a component below its floor zeroes the
locus's whole score), ``learned_linear`` squashes weighted named features
through a sigmoid — and the decision layer ranks rules by score desc
(declared order on ties): top >= cutoff AND (top - second) >=
ambiguity_margin calls the phenotype with ``high`` confidence; top >= cutoff
with a thinner separation is ``ambiguous`` (phenotype null, the top two
listed); otherwise the scheme's fallback with ``low`` confidence.

The gene-kind pathway (gspec.typing_result/1 calls) lives in
:mod:`gspec.typing.gene` and reuses this module's scorers verbatim. Reference
validation (TYPING_UNKNOWN_GENE) lives in :mod:`gspec.typing.models` beside
the schema; loading (typing.json beside sequences) lives in
:mod:`gspec.cluster.core` beside ``load_features``. Reports without a best
call pass through unannotated.
"""

import math
from collections.abc import Mapping, Sequence

from gspec.cluster.core import ClusterReport, GeneCall, LocusCall
from gspec.errors import DatabaseError
from gspec.typing.decide import decide_scheme
from gspec.typing.models import TypingScheme
from gspec.typing.results import LocusEvidence, ScoreComponent, ScoredRule
from gspec.typing.rules import (
    BestHitRule,
    ClusterMatchRule,
    ExactSetRule,
    KeyGenesComponent,
    LearnedLinearRule,
    WeightedGenesRule,
    parse_feature_name,
)

_DETAIL_PLACES = 4


def _clamp01(score: float) -> float:
    return min(1.0, max(0.0, score))


def _component(name: str, score: float) -> ScoreComponent:
    return ScoreComponent(name=name, score=round(score, _DETAIL_PLACES))


def score_weighted_genes(
    rule: WeightedGenesRule, genes: dict[str, GeneCall]
) -> tuple[float, tuple[ScoreComponent, ...]]:
    """Gene-presence score normalized to [0, 1] by the sum of positive
    weights (raw sum when that is 0). A gene counts when its verdict is
    present, identity clears the rule's identity floor, and — when the
    optional coverage_floor is set — coverage clears that too; an
    unsatisfied require_any zeroes the rule outright."""

    def present(gene_id: str) -> bool:
        call = genes.get(gene_id)
        return (
            call is not None
            and call.verdict == "present"
            and call.identity_pct >= rule.identity_floor
            and (rule.coverage_floor is None or call.coverage_pct >= rule.coverage_floor)
        )

    if rule.require_any and not any(present(gene_id) for gene_id in rule.require_any):
        return 0.0, ()
    denominator = sum(rule.weights.values())
    contributions = [
        (gene_id, weight if present(gene_id) else 0.0)
        for gene_id, weight in (*rule.weights.items(), *rule.negative.items())
    ]
    raw = sum(score for _, score in contributions)
    scaled = raw / denominator if denominator > 0 else raw
    return _clamp01(scaled), tuple(
        _component(gene_id, score / denominator if denominator > 0 else score)
        for gene_id, score in contributions
    )


def score_best_hit(
    rule: BestHitRule, calls: dict[str, GeneCall]
) -> tuple[float, tuple[ScoreComponent, ...], float | None]:
    """Evidence score of one gene's best call, gated by the rule's floors.

    0.0 when the gene is absent or either floor is missed; otherwise the
    declared metric in [0, 1]. This is the gene-path ranking primitive: the
    decision layer then ranks rules by score, so homologous references
    resolve on coverage/identity instead of declaration order.
    """
    call = calls.get(rule.gene)
    if call is None or call.identity_pct < rule.identity_floor:
        return 0.0, (), None
    if call.coverage_pct < rule.coverage_floor:
        return 0.0, (), None
    identity = call.identity_pct / 100.0
    coverage = call.coverage_pct / 100.0
    match rule.score:
        case "identity":
            value = identity
        case "coverage":
            value = coverage
        case _:
            value = identity * coverage
    value = _clamp01(value)
    rank: float | None = None
    if rule.rank is not None and call.subject_len:
        # Reference length in kb: GeneCall carries the subject length only when
        # the caller supplies it (the screen table's COVERAGE column does);
        # absent, the eligible-but-unrankable rule keeps a None rank.
        kb = call.subject_len / 1000.0
        if rule.rank == "identity_coverage_length":
            rank = identity * coverage * kb
        else:  # aligned_identity
            rank = identity * coverage * (call.coverage_pct / 100.0) * kb
    return value, (_component(rule.gene, value),), rank


def score_exact_set(
    rule: ExactSetRule, genes: dict[str, GeneCall]
) -> tuple[float, tuple[ScoreComponent, ...]]:
    """Deterministic boolean gene-set match (Doumith/Shigella-style tables):
    1.0 iff every ``requires`` gene is present, at least one
    ``requires_any`` gene is present (when that set is non-empty), AND
    every ``excludes`` gene is absent, else 0.0. Presence is the
    weighted_genes floor semantics with both floors defaulting to 90; each
    component carries that gene's constraint satisfaction (1.0 met / 0.0
    missed), required genes first, then the any-of set, then excludes."""

    referenced = (*rule.requires, *rule.requires_any, *rule.excludes)
    satisfied: dict[str, bool] = {}
    for gene_id in referenced:
        call = genes.get(gene_id)
        satisfied[gene_id] = (
            call is not None
            and call.verdict == "present"
            and call.identity_pct >= rule.identity_floor
            and call.coverage_pct >= rule.coverage_floor
        )
    ok = (
        all(satisfied[gene_id] for gene_id in rule.requires)
        and (not rule.requires_any or any(satisfied[gene_id] for gene_id in rule.requires_any))
        and all(not satisfied[gene_id] for gene_id in rule.excludes)
    )
    components = (
        tuple(_component(gene_id, 1.0 if satisfied[gene_id] else 0.0) for gene_id in rule.requires)
        + tuple(
            _component(gene_id, 1.0 if satisfied[gene_id] else 0.0) for gene_id in rule.requires_any
        )
        + tuple(
            _component(gene_id, 1.0 if not satisfied[gene_id] else 0.0) for gene_id in rule.excludes
        )
    )
    return (1.0 if ok else 0.0), components


def locus_evidence(locus: LocusCall) -> LocusEvidence:
    """One locus call distilled into the winner-evidence model: its own
    coverage/identity, verdict counts, and the not-fully-present ids."""
    return LocusEvidence(
        locus=locus.locus,
        coverage_pct=locus.coverage_pct,
        identity_pct=locus.identity_pct,
        genes_present=sum(1 for gene in locus.genes if gene.verdict == "present"),
        genes_partial=sum(1 for gene in locus.genes if gene.verdict == "partial"),
        missing=locus.missing,
    )


def _key_gene_fraction(calls: Mapping[str, GeneCall], key_genes: KeyGenesComponent) -> float:
    """Fraction of the best key-gene set present in this locus.

    ``groups`` models mutually exclusive alternative loci (O1 Inaba vs
    Ogawa): only the genes of the locus actually present can match, so the
    union fraction would permanently cap the component at 1/len(groups).
    Without groups the historical union fraction applies.
    """

    def fraction(ids: list[str]) -> float:
        if not ids:
            return 0.0
        present = sum(
            1
            for gene_id in ids
            if calls.get(gene_id) is not None and calls[gene_id].verdict == "present"
        )
        return present / len(ids)

    if key_genes.groups:
        return max(fraction(group) for group in key_genes.groups)
    return fraction(key_genes.genes)


def score_cluster_match(
    rule: ClusterMatchRule,
    report: ClusterReport,
    *,
    locus_calls: Sequence[Mapping[str, GeneCall]] | None = None,
) -> tuple[float, tuple[ScoreComponent, ...], LocusEvidence | None]:
    """Best covered locus's weighted component sum (raw, not normalized):
    below-floor coverage or identity zeroes THAT locus's score; key genes
    are the fraction of the listed ids present inside the locus (an empty
    list scores 0), or the best alternative set when groups are declared.
    Ties keep the earlier rank. The third element is the winning locus's
    evidence (None when no locus cleared the floors) — what the
    gspec.cluster/2 per-scheme columns surface."""
    winner: tuple[float, tuple[ScoreComponent, ...], LocusEvidence] | None = None
    for index, locus in enumerate(report.loci):
        if locus.coverage_pct < rule.coverage.floor or locus.identity_pct < rule.identity.floor:
            continue
        calls = (
            locus_calls[index]
            if locus_calls is not None
            else {call.gene_id: call for call in locus.genes}
        )
        key_fraction = _key_gene_fraction(calls, rule.key_genes)
        coverage = locus.coverage_pct / 100.0
        identity = locus.identity_pct / 100.0
        components = (
            _component("coverage", rule.coverage.weight * coverage),
            _component("identity", rule.identity.weight * identity),
            _component("key_genes", rule.key_genes.weight * key_fraction),
        )
        if rule.key_kmers is not None:
            kmer_fraction = locus.kmer_hits.get(rule.key_kmers.set, 0.0)
            components = (
                *components,
                _component("key_kmers", rule.key_kmers.weight * kmer_fraction),
            )
        if rule.alignment is not None:
            matched_bp = locus.length_bp * coverage * identity
            components = (
                *components,
                _component(
                    "alignment",
                    rule.alignment.weight * (matched_bp / rule.alignment.scale_bp) * key_fraction,
                ),
            )
        total = sum(component.score for component in components)
        if winner is None or total > winner[0]:
            winner = (total, components, locus_evidence(locus))
    return winner if winner is not None else (0.0, (), None)


def score_learned_linear(
    rule: LearnedLinearRule, report: ClusterReport, genes: dict[str, GeneCall]
) -> tuple[float, tuple[ScoreComponent, ...]]:
    """sigmoid(sum(weight_i * feature_i) + bias); every listed feature must
    have a weight (TYPING_MALFORMED otherwise) and reads fractions — gene
    cov/ident/present (present = verdict present), cluster coverage/identity
    (0 when the locus was never covered)."""

    def value(kind: str, name: str, metric: str) -> float:
        if kind == "gene":
            call = genes.get(name)
            if call is None:
                return 0.0
            match metric:
                case "cov":
                    return call.coverage_pct / 100.0
                case "ident":
                    return call.identity_pct / 100.0
                case "present":
                    return 1.0 if call.verdict == "present" else 0.0
                case _:
                    raise _malformed_metric(kind, name, metric)
        locus: LocusCall | None = next(
            (entry for entry in report.loci if entry.locus == name), None
        )
        if locus is None:
            return 0.0
        match metric:
            case "coverage":
                return locus.coverage_pct / 100.0
            case "identity":
                return locus.identity_pct / 100.0
            case _:
                raise _malformed_metric(kind, name, metric)

    total = rule.bias
    components = [_component("bias", rule.bias)]
    for feature in rule.features:
        kind, name, metric = parse_feature_name(feature)
        weight = rule.weights.get(feature)
        if weight is None:
            raise DatabaseError(
                f"learned_linear feature {feature!r} has no weight",
                code="TYPING_MALFORMED",
                context={"feature": feature},
            )
        contribution = weight * value(kind, name, metric)
        components.append(_component(feature, contribution))
        total += contribution
    if total >= 0:
        return 1.0 / (1.0 + math.exp(-total)), tuple(components)
    exp_total = math.exp(total)
    return exp_total / (1.0 + exp_total), tuple(components)


def _malformed_metric(kind: str, name: str, metric: str) -> DatabaseError:
    return DatabaseError(
        f"unknown learned_linear feature metric {metric!r} in {kind}:{name}:{metric}",
        code="TYPING_MALFORMED",
        context={"feature": f"{kind}:{name}:{metric}"},
    )


def locus_in_scope(locus: LocusCall, prefix: str) -> bool:
    """Whether a scheme's ``locus_prefix`` selects this locus: the prefix
    matches either the locus id (the historical O/K convention) or its
    source-note label (Kaptive panels whose record ids are accessions)."""
    return locus.locus.startswith(prefix) or locus.label.startswith(prefix)


def gene_calls(report: ClusterReport) -> dict[str, GeneCall]:
    """One call per gene id across all loci (the first locus wins — the
    fold score_rules scores against)."""
    genes: dict[str, GeneCall] = {}
    for locus in report.loci:
        for call in locus.genes:
            genes.setdefault(call.gene_id, call)
    return genes


def score_rules(
    report: ClusterReport,
    scheme: TypingScheme,
    genes: dict[str, GeneCall] | None = None,
) -> list[ScoredRule]:
    """Every rule of one scheme scored against one report (the shared
    dispatch behind evaluate_typing; the calibration harness consumes it to
    read the score of ANY phenotype's rule, not just the winner). ``genes``
    may be a precomputed gene index from :func:`gene_calls`. A scheme with
    ``locus_prefix`` scores only loci in that family — the merged O+K
    panels' family isolation."""
    scoped_report = report
    if scheme.locus_prefix is not None:
        prefix = scheme.locus_prefix
        scoped_report = report.model_copy(
            update={"loci": tuple(locus for locus in report.loci if locus_in_scope(locus, prefix))}
        )
        genes = gene_calls(scoped_report)
    elif genes is None:
        genes = gene_calls(report)
    locus_calls: tuple[dict[str, GeneCall], ...] | None = None
    scored: list[ScoredRule] = []
    for rule in scheme.rules:
        exact = False
        winner: LocusEvidence | None = None
        rank: float | None = None
        match rule:
            case WeightedGenesRule():
                score, components = score_weighted_genes(rule, genes)
            case ExactSetRule():
                score, components = score_exact_set(rule, genes)
                exact = True
            case ClusterMatchRule():
                if locus_calls is None:
                    locus_calls = tuple(
                        {call.gene_id: call for call in locus.genes} for locus in scoped_report.loci
                    )
                score, components, winner = score_cluster_match(
                    rule, scoped_report, locus_calls=locus_calls
                )
            case BestHitRule():
                score, components, rank = score_best_hit(rule, genes)
            case LearnedLinearRule():
                score, components = score_learned_linear(rule, scoped_report, genes)
        scored.append(
            ScoredRule(
                rule.phenotype,
                score,
                components,
                tuple(rule.notes),
                exact,
                winner,
                rank=rank,
            )
        )
    return scored


def evaluate_typing(report: ClusterReport, scheme: TypingScheme) -> ClusterReport:
    """Annotate a file's report: best gains phenotype + phenotype_detail
    (reports without a best call pass through untouched)."""
    if report.best is None:
        return report
    genes = gene_calls(report)
    phenotype, detail = decide_scheme(scheme, score_rules(report, scheme, genes), genes)
    return report.model_copy(
        update={
            "best": report.best.model_copy(
                update={"phenotype": phenotype, "phenotype_detail": detail}
            )
        }
    )
