"""Shared fetch-time typing/profile builder for merged Kaptive O+K panels.

The three merged providers (``kpn_ok``, ``kox_ok``, ``aba_ok``) download the
two Kaptive locus GenBank files for one organism and expose them as one
kind-cluster database. Kaptive content is GPL-3.0, so the typing document is
generated from the fetched loci at fetch time rather than committed: each
family becomes a ``cluster_match`` scheme scoped by ``locus_prefix``, one
rule per Kaptive type (same-type sibling loci share a rule with alternative
key-gene groups; loci with the literal ``unknown`` source type have no
assigned serotype and render the family ``OUT``/``KUT`` fallback with
``locus_status = unknown_locus`` while their locus id carries the molecular
serotype), and two compose schemes render the predicted serotype (called
phenotypes) and molecular serotype (winning loci). Rules
rank candidates by the Kaptive-style alignment component (matched reference
bases weighted by the key-gene fraction, normalized to the family's longest
locus); the matching ``cluster.json`` profile enables Kaptive-style
coverage, fallback evidence, and typeability confidence, and raises the
minimap2 secondary-alignment cap/ratio so divergent loci keep their segments.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from gspec.cluster.gbfeatures import LocusSequence
from gspec.errors import DatabaseError
from gspec.typing.models import TypingDocument, TypingScheme
from gspec.typing.rules import (
    AlignmentComponent,
    ClusterMatchRule,
    CoverageComponent,
    IdentityComponent,
    KeyGenesComponent,
)

RULE_COVERAGE_FLOOR = 50.0
RULE_IDENTITY_FLOOR = 90.0
SCHEME_CUTOFF = 0.01
AMBIGUITY_MARGIN = 0.0
COMPOSE_CUTOFF = 0.9
COMPOSE_AMBIGUITY_MARGIN = 0.05
SECONDARY_ALIGNMENTS = 1000
SECONDARY_RATIO = 0.5


@dataclass(frozen=True, slots=True)
class KaptiveFamily:
    """One Kaptive locus family: scheme name, source-note label prefix, and
    untypeable fallback string."""

    scheme: str
    prefix: str
    fallback: str


def rename_loci_to_labels(loci: list[LocusSequence]) -> list[LocusSequence]:
    """Use each record's Kaptive source-note locus name as the locus id
    (upstream files range from bare locus ids to accession LOCUS names)."""
    renamed: list[LocusSequence] = []
    for locus in loci:
        features = locus.features.model_copy(update={"id": locus.features.label})
        renamed.append(locus.model_copy(update={"features": features}))
    return renamed


def _phenotype(locus: LocusSequence, family: KaptiveFamily) -> str:
    """The called phenotype: the assigned Kaptive type, or the family's
    ``OUT``/``KUT`` fallback when the source type note is literal ``unknown``
    (a detected locus with no assigned serotype — its id still carries the
    molecular serotype and ``locus_status`` reports ``unknown_locus``)."""
    locus_type = locus.features.type
    if locus_type in ("", "unknown"):
        return family.fallback
    return locus_type


def _match_rule(phenotype: str, loci: Sequence[LocusSequence], scale_bp: float) -> ClusterMatchRule:
    groups = [[gene.gene_id for gene in locus.features.genes] for locus in loci]
    if len(groups) == 1:
        key_genes = KeyGenesComponent(weight=0.0, genes=groups[0])
    else:
        union: list[str] = []
        for group in groups:
            for gene_id in group:
                if gene_id not in union:
                    union.append(gene_id)
        key_genes = KeyGenesComponent(weight=0.0, genes=union, groups=groups)
    return ClusterMatchRule(
        model="cluster_match",
        phenotype=phenotype,
        coverage=CoverageComponent(weight=0.0, floor=RULE_COVERAGE_FLOOR),
        identity=IdentityComponent(weight=0.0, floor=RULE_IDENTITY_FLOOR),
        key_genes=key_genes,
        alignment=AlignmentComponent(weight=1.0, scale_bp=scale_bp),
    )


def build_kaptive_typing(
    loci: Sequence[LocusSequence], families: Sequence[KaptiveFamily]
) -> TypingDocument:
    """Generate the two-scheme Kaptive typing document plus ``serotype`` and
    ``molecular_serotype`` compose schemes from the final resolved loci.

    Each family scheme scores only its own prefix, carries one rule per
    distinct Kaptive type (same-type sibling loci share a rule whose key-gene
    groups cover each locus), and uses the whole locus gene set as key genes.
    Rules rank candidates by the Kaptive-style alignment component (matched
    reference bases weighted by the key-gene fraction and normalized to the
    family's longest locus), with 50/90 coverage/identity floors keeping
    sub-typeable loci on the family fallback. Two compose schemes then render
    the phenotype pair (``serotype``) and winning-locus pair
    (``molecular_serotype``).
    """
    grouped: dict[str, dict[str, list[LocusSequence]]] = {family.scheme: {} for family in families}
    for locus in loci:
        label = locus.features.label
        family = next(
            (entry for entry in families if label.startswith(entry.prefix)),
            None,
        )
        if family is None:
            raise DatabaseError(
                f"locus {label!r} has no {'/'.join(f.prefix for f in families)} family prefix",
                code="TYPING_MALFORMED",
                context={"locus": label},
            )
        grouped[family.scheme].setdefault(_phenotype(locus, family), []).append(locus)
    schemes: list[TypingScheme] = []
    for family in families:
        phenotypes = grouped[family.scheme]
        if not phenotypes:
            raise DatabaseError(
                f"source files yielded no {family.prefix} loci",
                code="TYPING_MALFORMED",
                context={"scheme": family.scheme},
            )
        family_loci = [member for members in phenotypes.values() for member in members]
        scale_bp = float(max((len(locus.sequence) for locus in family_loci), default=1) or 1)
        rules = tuple(
            _match_rule(phenotype, members, scale_bp) for phenotype, members in phenotypes.items()
        )
        schemes.append(
            TypingScheme(
                name=family.scheme,
                rules=rules,
                cutoff=SCHEME_CUTOFF,
                ambiguity_margin=AMBIGUITY_MARGIN,
                fallback=family.fallback,
                locus_prefix=family.prefix,
            )
        )
    template = ":".join(f"{{{family.scheme}}}" for family in families)
    fallback = ":".join(family.fallback for family in families)
    schemes.append(
        TypingScheme(
            name="serotype",
            compose=template,
            cutoff=COMPOSE_CUTOFF,
            ambiguity_margin=COMPOSE_AMBIGUITY_MARGIN,
            fallback=fallback,
        )
    )
    schemes.append(
        TypingScheme(
            name="molecular_serotype",
            compose=template,
            compose_source="winner_locus",
            cutoff=COMPOSE_CUTOFF,
            ambiguity_margin=COMPOSE_AMBIGUITY_MARGIN,
            fallback=fallback,
        )
    )
    return TypingDocument(schemes=tuple(schemes))


def write_kaptive_profile(
    build_dir: Path,
    *,
    min_gene_cov: float = 50.0,
    min_gene_id: float = 85.0,
    typeable_coverage: float = 50.0,
    typeable_identity: float = 90.0,
) -> None:
    """Install the Kaptive-compatible cluster profile beside the typing."""
    profile = {
        "schema": "gspec.cluster_profile/1",
        "coverage_mode": "primary_secondary",
        "fallback_evidence": True,
        "min_gene_cov": min_gene_cov,
        "min_gene_id": min_gene_id,
        "secondary_alignments": SECONDARY_ALIGNMENTS,
        "secondary_ratio": SECONDARY_RATIO,
        "locus_typeable_coverage": typeable_coverage,
        "locus_typeable_identity": typeable_identity,
    }
    (build_dir / "cluster.json").write_text(json.dumps(profile, indent=2) + "\n", encoding="utf-8")
