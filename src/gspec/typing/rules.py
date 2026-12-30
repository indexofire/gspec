"""gspec.typing rule models — the per-phenotype scoring units.

Split from :mod:`gspec.typing.models` at the 250-LOC ceiling: this module
owns the RULE layer only — the model kinds, their optional floors and
``notes`` channels, the discriminated :data:`TypingRule` union, and the
rule-level reference checks. The document container, its parsing, and the
scheme-level fields stay in :mod:`gspec.typing.models`.

Rule kinds (discriminated by ``model``):

- ``weighted_genes`` — gene-presence score: positive/negative gene weight
  maps, an identity floor a gene must clear to count, an any-of gene set
  the locus must match at least once, and (stage 2) an optional
  ``coverage_floor`` that additionally gates a gene's coverage.
- ``exact_set`` (stage 2) — deterministic boolean gene-set match
  (Doumith/Shigella-style marker tables): 1.0 iff every ``requires`` gene
  is present AND at least one ``requires_any`` gene is present (when that
  set is non-empty) AND every ``excludes`` gene is absent, else 0.0. The
  three gene sets must be pairwise disjoint and not all empty. Presence
  uses the weighted_genes floor semantics with both floors defaulting to
  90. A satisfied exact_set at 1.0 tied with another rule at 1.0 does NOT
  become ambiguous-by-margin: declaration order decides (the decision
  layer's documented exception).
- ``cluster_match`` — locus-level component score (cluster dbs only).
- ``learned_linear`` — a trained linear model over named features.
- ``best_hit`` — gene-path evidence ranking among reference alleles.

Every rule also carries optional ``notes`` (stage 2): free-text strings
surfaced verbatim on the phenotype call when the rule wins
(pINV-ipaB/phase-OFF-style informational flags).
"""

from collections.abc import Iterator
from typing import Annotated, Literal

from pydantic import BaseModel, Field, model_validator

from gspec.errors import DatabaseError


class WeightedGenesRule(BaseModel, frozen=True):
    """``weighted_genes`` — gene-presence scoring. ``coverage_floor``
    (optional) additionally requires a gene's coverage to clear the floor
    before it counts; unset means no gene-coverage gate beyond the engine's
    verdict semantics."""

    model: Literal["weighted_genes"]
    phenotype: str = Field(min_length=1)
    weights: dict[str, float]
    negative: dict[str, float] = Field(default_factory=dict)
    identity_floor: float = Field(ge=0.0, le=100.0)
    require_any: list[str] = Field(default_factory=list)
    coverage_floor: float | None = Field(default=None, ge=0.0, le=100.0)
    notes: list[str] = Field(default_factory=list)


class ExactSetRule(BaseModel, frozen=True):
    """``exact_set`` — deterministic boolean gene-set match: score 1.0 iff
    every ``requires`` gene is present AND at least one ``requires_any``
    gene is present (when that set is non-empty) AND every ``excludes``
    gene is absent, else 0.0. Presence gates on both floors (90/90 by
    default, the engine's verdict defaults)."""

    model: Literal["exact_set"]
    phenotype: str = Field(min_length=1)
    requires: list[str] = Field(default_factory=list)
    requires_any: list[str] = Field(default_factory=list)
    excludes: list[str] = Field(default_factory=list)
    identity_floor: float = Field(default=90.0, ge=0.0, le=100.0)
    coverage_floor: float = Field(default=90.0, ge=0.0, le=100.0)
    notes: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def _disjoint(self) -> "ExactSetRule":
        if not (self.requires or self.requires_any or self.excludes):
            raise ValueError(
                "exact_set rule declares no genes (requires, requires_any, and excludes"
                " are all empty)"
            )
        overlaps = (
            ("required and in requires_any", set(self.requires) & set(self.requires_any)),
            ("required and excluded", set(self.requires) & set(self.excludes)),
            ("in requires_any and excluded", set(self.requires_any) & set(self.excludes)),
        )
        for description, overlap in overlaps:
            if overlap:
                raise ValueError(f"exact_set genes are both {description}: {sorted(overlap)}")
        return self


class BestHitRule(BaseModel, frozen=True):
    """``best_hit`` — gene-path *evidence ranking* (the abricate/Kaptive-style
    "best allele wins" step).

    ``exact_set``/``weighted_genes`` answer presence questions and always
    score 1.0 for a satisfied rule, so a gene database whose references are
    homologous loci (several references match the same assembly block, at
    different coverage/identity) cannot rank its candidates: every satisfied
    rule ties at 1.0 and declaration order decides. ``best_hit`` scores the
    gene's own evidence instead: the rule is satisfied when the gene's best
    call clears both floors, and its score is the declared metric in [0, 1]
    (``identity_coverage`` = ``pident/100 * coverage/100`` — the product
    Kaptive/CjejuniTyper rank by). Cross-rule ranking, the scheme's
    ``cutoff`` and ``ambiguity_margin`` then decide the phenotype, so
    competing references resolve on evidence rather than declaration order.

    Gene databases only (there is no per-gene call on the k-mer path).
    """

    model: Literal["best_hit"]
    phenotype: str = Field(min_length=1)
    gene: str = Field(min_length=1)
    identity_floor: float = Field(default=90.0, ge=0.0, le=100.0)
    coverage_floor: float = Field(default=60.0, ge=0.0, le=100.0)
    score: Literal["identity_coverage", "identity", "coverage"] = "identity_coverage"
    # Ordering metric, independent of ``score`` (which the scheme cutoff reads).
    # ``identity_coverage_length`` = pident/100 * coverage/100 * reference_kb —
    # the alignment-strength ranking Kaptive/CjejuniTyper use (their
    # ``pident * cov * bitscore``), so a longer reference at slightly lower
    # identity outranks a short one. None keeps ranking on ``score``.
    rank: Literal["identity_coverage_length", "aligned_identity"] | None = None
    notes: list[str] = Field(default_factory=list)


class CoverageComponent(BaseModel, frozen=True):
    weight: float
    floor: float = Field(ge=0.0, le=100.0)


class IdentityComponent(BaseModel, frozen=True):
    weight: float
    floor: float = Field(ge=0.0, le=100.0)


class KeyGenesComponent(BaseModel, frozen=True):
    """``key_genes`` — the fraction of the listed gene ids present in the
    scored locus. ``groups`` optionally lists mutually exclusive alternative
    sets (e.g. the near-identical O1 Inaba and O1 Ogawa LPS loci): the
    scorer takes the best group's fraction, so a strain carrying either
    locus reaches the full component weight. ``genes`` stays the union used
    for reference validation and as the fallback when ``groups`` is empty."""

    weight: float
    genes: list[str]
    groups: list[list[str]] = Field(default_factory=list)

    @model_validator(mode="after")
    def _groups_non_empty(self) -> "KeyGenesComponent":
        if any(not group for group in self.groups):
            raise ValueError("key_genes groups must not be empty")
        return self


class AlignmentComponent(BaseModel, frozen=True):
    """``alignment`` — Kaptive-style alignment-strength component: matched
    reference bases (reference length * coverage * identity) weighted by the
    key-gene fraction, normalized by ``scale_bp``. Combined with zero-weight
    coverage/identity floors it ranks loci by alignment strength (longer
    loci win, as Kaptive's AS ranking does) while keeping scores on a fixed
    per-panel scale."""

    weight: float
    scale_bp: float = Field(gt=0.0)


class KeyKmersComponent(BaseModel, frozen=True):
    """``key_kmers`` — the k-mer granularity analogue of ``key_genes``:
    the fraction of a declared k-mer set (``gspec.kmerdb/1``) present in
    the query. Differential sets (locus k-mers minus sibling-locus union)
    resolve reference pairs whose locus identity differs by less than the
    scheme's ambiguity margin (single-SNP serotypes)."""

    weight: float
    k: int = Field(ge=1, le=31)
    set: str = Field(min_length=1)


class ClusterMatchRule(BaseModel, frozen=True):
    """``cluster_match`` — locus-level component scoring."""

    model: Literal["cluster_match"]
    phenotype: str = Field(min_length=1)
    coverage: CoverageComponent
    identity: IdentityComponent
    key_genes: KeyGenesComponent
    key_kmers: KeyKmersComponent | None = None
    alignment: AlignmentComponent | None = None
    notes: list[str] = Field(default_factory=list)


class LearnedLinearRule(BaseModel, frozen=True):
    """``learned_linear`` — trained linear model over named features."""

    model: Literal["learned_linear"]
    phenotype: str = Field(min_length=1)
    features: list[str]
    weights: dict[str, float]
    bias: float
    trained_on: dict[str, str]
    notes: list[str] = Field(default_factory=list)


TypingRule = Annotated[
    WeightedGenesRule | ExactSetRule | BestHitRule | ClusterMatchRule | LearnedLinearRule,
    Field(discriminator="model"),
]


def parse_feature_name(feature: str) -> tuple[str, str, str]:
    """``gene:<id>:<cov|ident|present>`` / ``cluster:<locus>:<coverage|identity>``
    -> (kind, id, metric); anything else is TYPING_MALFORMED."""
    kind, separator, rest = feature.partition(":")
    name, last_separator, metric = rest.rpartition(":")
    if not separator or not last_separator or not kind or not name or not metric:
        raise _malformed_feature(feature)
    if kind == "gene":
        allowed = ("cov", "ident", "present")
    elif kind == "cluster":
        allowed = ("coverage", "identity")
    else:
        raise _malformed_feature(feature)
    if metric not in allowed:
        raise _malformed_feature(feature)
    return kind, name, metric


def _malformed_feature(feature: str) -> DatabaseError:
    return DatabaseError(
        f"malformed learned_linear feature {feature!r}"
        " (expected gene:<id>:<cov|ident|present> or cluster:<locus>:<coverage|identity>)",
        code="TYPING_MALFORMED",
        context={"feature": feature},
    )


def check_rule_references(
    rule: TypingRule, gene_ids: frozenset[str] | set[str], locus_ids: frozenset[str] | set[str]
) -> None:
    """Every gene/locus id a rule references must exist in the database's
    feature table (TYPING_UNKNOWN_GENE, one code for both kinds)."""
    referenced: Iterator[tuple[str, str]]
    match rule:
        case WeightedGenesRule():
            referenced = (
                ("gene", name) for name in (*rule.weights, *rule.negative, *rule.require_any)
            )
        case ExactSetRule():
            referenced = (
                ("gene", name) for name in (*rule.requires, *rule.requires_any, *rule.excludes)
            )
        case BestHitRule():
            referenced = iter((("gene", rule.gene),))
        case ClusterMatchRule():
            referenced = (
                ("gene", name)
                for name in (
                    *rule.key_genes.genes,
                    *(gene for group in rule.key_genes.groups for gene in group),
                )
            )
        case LearnedLinearRule():
            listed = list(rule.features)
            duplicates = sorted({feature for feature in listed if listed.count(feature) > 1})
            if duplicates:
                raise DatabaseError(
                    f"learned_linear rule {rule.phenotype!r} repeats feature(s):"
                    f" {', '.join(duplicates)}",
                    code="TYPING_MALFORMED",
                    context={"features": ", ".join(duplicates), "rule": rule.phenotype},
                )
            missing = sorted(set(listed) - set(rule.weights))
            unused = sorted(set(rule.weights) - set(listed))
            if missing or unused:
                raise DatabaseError(
                    f"learned_linear rule {rule.phenotype!r} features and weights must name"
                    " the same features"
                    + (f" (no weight: {', '.join(missing)})" if missing else "")
                    + (f" (unused weight: {', '.join(unused)})" if unused else ""),
                    code="TYPING_MALFORMED",
                    context={
                        "rule": rule.phenotype,
                        "missing_weights": ", ".join(missing),
                        "unused_weights": ", ".join(unused),
                    },
                )
            parsed = [parse_feature_name(feature) for feature in listed]
            referenced = ((kind, name) for kind, name, _metric in parsed)
    for kind, name in referenced:
        known = gene_ids if kind == "gene" else locus_ids
        if name not in known:
            key = "gene" if kind == "gene" else "locus"
            raise DatabaseError(
                f"typing rule {rule.phenotype!r} references unknown {kind} {name!r}"
                " (not in the database features)",
                code="TYPING_UNKNOWN_GENE",
                context={key: name, "rule": rule.phenotype, "kind": kind},
            )
