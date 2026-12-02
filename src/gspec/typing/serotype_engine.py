"""Evaluate gspec.serotype/1 rules over one file's gene calls."""

from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import dataclass, replace
from typing import Literal, NamedTuple, Protocol

from gspec.align.sketch import SKETCH_MARGIN
from gspec.cluster.core import GeneCall
from gspec.typing.results import PhenotypeScore, SchemeCall, ScoreComponent
from gspec.typing.serotype_models import (
    FALLBACK_PHASE,
    AntigenEntry,
    AntigenFamily,
    AnySerotypeDocument,
    NamingPriority,
    ODiscriminator,
    SerotypeDocument,
    SerotypeDocumentV2,
    SerotypeRule,
    o_discriminator_specs,
)


def _present(call: GeneCall | None, coverage: float, identity: float) -> bool:
    return call is not None and call.coverage_pct >= coverage and call.identity_pct >= identity


def _partial_evidence(call: GeneCall, document: SerotypeDocumentV2) -> bool:
    """A near-identical but truncated hit: the assembly broke the locus.

    Only the second (weaker) acceptance rule qualifies, and only when the
    document enables it; such a hit still ranks below a full-length one because
    the score is identity x coverage, and it can never be perfect.
    """
    if document.partial_coverage_floor <= 0:
        return False
    return (
        call.coverage_pct >= document.partial_coverage_floor
        and call.identity_pct >= document.partial_identity_floor
    )


def _evidence(call: GeneCall) -> float:
    """The ranking score: identity x coverage, in [0, 1].

    The same metric the `best_hit` typing rule ranks by, so a serotype profile
    and a typing scheme order competing alleles identically.
    """
    return (call.identity_pct / 100.0) * (call.coverage_pct / 100.0)


#: A hit this identical that is not covered end to end is a locus the assembly
#: broke, not a weak match: rank it by the identity it shows, exactly like the
#: partial rule below. Measured on two published genomes whose fliC and fljB
#: genes sit across contig boundaries (Bovismorbificans 6,8,20:r:1,5): the true
#: `r` (99.8 % over 68.6 %) and `1,5` (99.3-100 % over 77-79 %) must not be
#: discounted by their missing middle, while a cross-reactive `i`/`e,n,z15`
#: reference stays below the identity bar and keeps identity x coverage.
#:
#: The line is full coverage because no smaller one holds: on 472 NCBI genomes
#: the true allele sat split across contigs at 90.2 %, 95.8 % and 98.2 %, and
#: with the line at 90 % a 95 %-identical full-length cross-reaction (another
#: flagellin gene) outranked all three by identity x coverage. Coverage still
#: gates presence through the document floors.
TRUNCATED_COVERAGE = 100.0
TRUNCATED_IDENTITY = 98.0

#: How much more identical a partial hit must be than the best full-length hit
#: in its family to keep the identity-only rank. A cross-reactive partial aligns
#: only the conserved ends of a sibling antigen, so it is *less* identical than
#: the true full-length allele even when its identity looks high (measured:
#: `i` 99.30 % vs `r` 99.82 %, `e,n,z15` 96.90 % vs `1,5` 99.25 %). A point, not
#: half of one: a search that trims at the divergence (`megablast`) hands the
#: same cross-reaction 99.49 % over 56 % against a true `r` at 98.92 % over
#: 100 % — 0.57 pp more identical, and 0.5 let it name the phase. On the blastn
#: corpus the two values type identically (472/472).
PARTIAL_IDENTITY_MARGIN = 1.0

#: ...and how much less of its reference a complete hit must explain before the
#: same question is put to it. A cross-reaction trimmed at the divergence
#: (`megablast`) keeps 99-100 % identity over the conserved part of a sibling:
#: `i` 100.00 % over 64.17 % on the true `r` locus, against `r` at 99.64 % over
#: 87.86 %. Under a search that extends through the mismatch (``blastn``) the
#: same cross-reaction reads 94.75 % over 82.3 % and loses on identity by
#: itself. The gap has to be real: assembly ends move coverage by hundredths
#: (measured: a true `1,2` at 97.90 % under a sibling's 97.96 %), and those
#: keep the identity rank.
PARTIAL_COVERAGE_GAP = 5.0

#: ...and, in a family where no hit is whole, the identity a hit below the coverage
#: floor must show to be ranked by identity alone at all. The partial rule exists for
#: the assembly's own break in the gene (a `wzx` at 99.85 % over 52 %); below this
#: line a half-covered hit is the conserved end of some other gene. Measured on the
#: 18,970-genome RefSeq corpus: of the antigens named on a hit below the coverage
#: floor, those at 95-99.5 % identity were wrong in 42 of 55 cases (ten `fljB` `1,7`
#: over 46 % on monophasic Typhimurium, `l,v` over 52 % inside `fliC`, a `wzx` F
#: over 48 % on Mbandaka), and those at 99.5 % or more were right or a class mate in
#: 90 of 94. A complete hit needs only ``TRUNCATED_IDENTITY``: at 98-99 % identity
#: complete hits are right in 90 % of cases, because a cross-reaction that covers
#: the whole reference has nowhere to hide its divergence. The bar is for a family
#: with nothing whole in it only; next to a whole hit the partial is measured
#: against that instead (``PARTIAL_IDENTITY_MARGIN``, ``PARTIAL_LEAD_IDENTITY``).
PARTIAL_RANK_IDENTITY = 99.5

#: ...or how far ahead of the whole hits in the family a partial hit BELOW that bar
#: must be to keep the identity rank. The one-point ``PARTIAL_IDENTITY_MARGIN`` asks
#: only whether the partial is the same allele as the whole hit; a whole hit far
#: below it is a cross-reaction itself (the conserved flagellin middle), and a
#: partial a few points ahead of one is a cross-reaction too. Measured on the same
#: corpus, for the partial hits under the bar that led a whole hit in their family:
#: leads of 1-3.5 points named the right antigen in none of 17 cases — ten `fljB`
#: `1,7` at 97.72 % over 46 % ahead of `1,2` at 94.63 % over 74 % on monophasic
#: Typhimurium — and leads of 5 points or more in 2 of 2. A near-perfect partial
#: keeps the one-point standard, and it holds there: beside a whole hit it named
#: the right antigen with leads of 1.3-2.3 points in 3 of 3 cases, and where a
#: lead under one point decided the antigen — a whole hit of another antigen
#: beside it — it was right in 1 of 5 (`i` over 49-59 % at 99.5-99.9 % beside `r`
#: covered 95-100 % turned a Heidelberg and two Infantis genomes into Typhimurium
#: and Oritamerin, and an E1 `wzx` over 46 % at 99.72 % beside C2-C3 covered end
#: to end at 99.70 % turned a Bovismorbificans into Ughelli). A plain bar for
#: every partial beside a whole hit is what did that.
PARTIAL_LEAD_IDENTITY = 5.0


def _antigen_score(call: GeneCall, document: SerotypeDocumentV2) -> float:
    """How strongly one allele supports its antigen.

    Usually identity x coverage. A hit that only qualifies through the partial
    rule — or falls short of ``TRUNCATED_COVERAGE`` at ``TRUNCATED_IDENTITY`` or
    better — is truncated by the assembly, not by nature, so it is ranked by
    the identity it does show; otherwise a 99.85 %-identical 52 %-covered `wzx`
    loses to a 95 %-identical full-length cross-reactive sibling and the
    serogroup flips (measured on a real D1 genome). Which partial hits deserve
    that rank is decided per family by ``_family_call``, where there is something
    to compare them with (``PARTIAL_IDENTITY_MARGIN``, ``PARTIAL_RANK_IDENTITY``).
    It still cannot be perfect: ``perfect`` asks for 100 % identity AND 100 %
    coverage whatever the rank.
    """
    identity = call.identity_pct / 100.0
    if _present(call, document.coverage_floor, document.identity_floor):
        if call.coverage_pct < TRUNCATED_COVERAGE and call.identity_pct >= TRUNCATED_IDENTITY:
            return identity
        return _evidence(call)
    if _partial_evidence(call, document):
        return identity
    return _evidence(call)


def _outranks(
    rule: SerotypeRule, calls: Mapping[str, GeneCall], *, coverage: float, identity: float
) -> bool:
    """Every ranked allele must beat each of its competitors outright.

    A tie fails the gate (strictly greater), so the tie-break belongs to rule
    order: the group the reference tools default to (SeqSero2 keeps O:9 on a
    tie) simply declares no competitor, and its rule wins the ordered pass.
    """
    for gene, competitors in rule.outranks.items():
        own = calls.get(gene)
        if not _present(own, coverage, identity):
            return False
        assert own is not None  # _present proved it
        own_score = _evidence(own)
        for competitor in competitors:
            other = calls.get(competitor)
            if _present(other, coverage, identity):
                assert other is not None
                if own_score <= _evidence(other):
                    return False
    return True


def _rule_matches(rule: SerotypeRule, calls: Mapping[str, GeneCall]) -> tuple[str, ...] | None:
    """The ordered positive markers when the rule matches, else None."""
    positives: list[str] = []
    for gene in rule.requires:
        if not _present(calls.get(gene), rule.coverage_floor, rule.identity_floor):
            return None
        positives.append(gene)
    if rule.requires_any:
        any_hit = next(
            (
                gene
                for gene in rule.requires_any
                if _present(calls.get(gene), rule.coverage_floor, rule.identity_floor)
            ),
            None,
        )
        if any_hit is None:
            return None
        positives.append(any_hit)
    for gene in rule.excludes:
        if _present(calls.get(gene), rule.coverage_floor, rule.identity_floor):
            return None
    if rule.outranks and not _outranks(
        rule, calls, coverage=rule.coverage_floor, identity=rule.identity_floor
    ):
        return None
    for gene, ceiling in rule.max_coverage.items():
        call = calls.get(gene)
        if call is not None and call.coverage_pct >= ceiling:
            return None
    for gene, minimum in rule.min_alignment_start_pct.items():
        call = calls.get(gene)
        if call is not None and (
            call.alignment_start_pct is None or call.alignment_start_pct < minimum
        ):
            return None
    for gene, maximum in rule.max_alignment_start_pct.items():
        call = calls.get(gene)
        if call is not None and (
            call.alignment_start_pct is None or call.alignment_start_pct > maximum
        ):
            return None
    return tuple(positives)


def _control_present(calls: Mapping[str, GeneCall], document: AnySerotypeDocument) -> bool:
    if document.control_gene is None:
        return True
    return _present(
        calls.get(document.control_gene),
        document.control_coverage_floor,
        document.control_identity_floor,
    )


def _most_specific(
    matched: list[tuple[SerotypeRule, tuple[str, ...]]],
) -> list[tuple[SerotypeRule, tuple[str, ...]]]:
    """Drop matches whose positive markers are a strict subset of another match.

    A serovar rule (O + H1 + H2) therefore outranks the generic group rule
    (O only) that must sit beneath it for partial formulas; matches that are
    not comparable — different markers, neither a subset — are kept, so real
    ambiguity is still reported.
    """
    positives = {id(rule): set(genes) for rule, genes in matched}
    kept: list[tuple[SerotypeRule, tuple[str, ...]]] = []
    for rule, genes in matched:
        own = positives[id(rule)]
        if any(own < other and other != own for key, other in positives.items() if key != id(rule)):
            continue
        kept.append((rule, genes))
    return kept


@dataclass(frozen=True)
class _Ranked:
    """One antigen's claim on a family: score, supporting alleles, sketch, length."""

    name: str
    score: float
    genes: tuple[str, ...]
    sketch: float | None
    #: True when the supporting hit cleared the strict floors (a partial hit is
    #: truncated by the assembly, and must not be trusted to the sketch).
    full: bool
    #: The winning allele's own evidence, surfaced in the call's notes so the
    #: alignment detail a lab audits is in the answer, not only in the screen
    #: table (identity of the best allele; coverage of the same call).
    identity_pct: float = 0.0
    coverage_pct: float = 0.0
    #: The winning allele's reference length (subject length), for the O
    #: family's length-aware tie-break between hits on one gene: there a longer
    #: full gene beats a shorter cross-reactor lying on the same stretch.
    length: float = 0.0
    #: The winning hit's genomic locus, so the O tie-breaks can tell two
    #: readings of one gene (length is evidence) from hits on two genes (the
    #: length is the locus's own, and identity decides).
    contig: str | None = None
    start: int = 0
    end: int = 0


@dataclass(frozen=True)
class _FamilyCall:
    """One family's decision — the mirror of SISTR's prediction record.

    ``perfect`` reproduces ``BlastReader.top_result()``: the call is perfect only
    when a 100 %-identity/100 %-coverage hit exists **and every hit for that gene
    names the same antigen**. ``ambiguous`` is the document's own ``margin`` rule —
    another antigen scored within it — which is what a cross-labelled reference
    looks like (`1,2` vs `1,2,7` are 99.54 % identical in the panel).
    """

    name: str | None
    score: float
    genes: tuple[str, ...]
    perfect: bool
    ambiguous: bool
    #: Every name within the document's ``margin`` of the winner, best first. The
    #: lookup widens all of them: a score gap inside the margin is the measured
    #: noise between sibling antigens (Newport's `e,h` scored 0.9103 against
    #: `e,n,x`'s 0.9152 on a real genome), so committing to one discards the name
    #: the upstream tool reports.
    ties: tuple[str, ...] = ()
    #: The names sitting at the winner's EXACT score that are not similarity
    #: class mates (a class mate is a cross-label of the same antigen): every
    #: measured channel tied, so no mechanism chose between them. A singleton
    #: means the family is decided; a longer tuple feeds the equal-tie lookup
    #: pass instead of letting declaration order pick a winner.
    equal_ties: tuple[str, ...] = ()
    #: Every name within the document's ``margin`` BEFORE the sketch/length
    #: tie-break narrows the field. The O family's SNP discriminators consult
    #: this set: an anchored sketch may collapse an A/D1 margin tie to one name,
    #: and the marker (rfbS/wbaV) is stronger evidence than a k-mer containment
    #: score, so it must still see the pair the sketch hid.
    margin_ties: tuple[str, ...] = ()
    #: The winning allele's alignment evidence (0.0 on an absent family), for
    #: the per-family note: which allele named the antigen, at what identity
    #: and coverage.
    identity_pct: float = 0.0
    coverage_pct: float = 0.0
    #: The winning allele's reference length, for the O-family wzx/wzy consensus
    #: (a longer gene is the stronger evidence, SISTR's bitscore ordering).
    length: float = 0.0
    #: The winning hit's locus (``contig``/``start``/``end``), so the O
    #: reconciliation can tell a cross-reacting paralog at another locus from a
    #: same-locus reference indel.
    contig: str | None = None
    start: int = 0
    end: int = 0
    #: The winning hit cleared the STRICT floors (not the truncated-assembly
    #: rule): a locus the assembly failed to close is real evidence but is not
    #: whole, so it caps confidence below ``high``.
    full: bool = True
    #: No antigen name holds the winner's EXACT score besides the winner itself
    #: (``equal_ties``): a labelling conflict resolved by declaration order, which
    #: is again not ``high``-grade evidence. Cross-reactions that merely *score*
    #: something are not a conflict — requiring "only one antigen scored at all"
    #: is what made the old ``perfect`` flag unreachable (measured: 8/100).
    single_name: bool = True


def _same_class(
    document: SerotypeDocumentV2, family: Literal["o", "h1", "h2"], first: str, second: str
) -> bool:
    """Do two antigen names of one family share a similarity class?

    A class mate is a spelling or cross-label variant of the same antigen
    (SISTR merges `g,m` with `g,m,q`; the reference audit merged `g,p` with
    `g,p,s`/`g,p,u`), so an exact score tie between class mates is a labelling
    artefact, not two antigens at identical evidence.
    """
    for group in document.similarity_groups.get(family, ()):
        if first in group and second in group:
            return True
    return False


def _family_call(
    family: AntigenFamily,
    calls: Mapping[str, GeneCall],
    document: SerotypeDocumentV2,
    *,
    exclude: frozenset[str] = frozenset(),
) -> _FamilyCall:
    """The winning antigen of one family: (name|None, score, winning gene ids).

    Every reference allele is scored by identity x coverage (the `best_hit`
    metric); alleles within the document's ``margin`` of the winner make the
    family ambiguous (None), which is how near-identical alleles are pinned
    down — SeqSero2 compares two such scores by hand, gspec by the margin.

    ``exclude`` removes whole antigens by name from the ranking. It exists for
    the phase guard's fallback: when a cross-reacting allele wins a phase family
    and the duplicate-phase rule drops it, the family is re-called without that
    antigen so the runner-up (the real allele) can be named.
    """
    # Every reference allele that clears a floor, per antigen. The guards below
    # judge a hit; the antigen is then the best of its hits that survive them —
    # not only the one that scored highest before the guards (measured on a
    # RefSeq Heidelberg genome: `1,2` was recorded by a cut hit at 100.00 % over
    # 93.29 %, demoted for explaining less than `1,2,7` covered end to end, and
    # its own two hits at 99.94 % over 100 %, each ahead of `1,2,7`, went with it).
    seen: list[tuple[AntigenEntry, list[tuple[str, GeneCall, bool]]]] = []
    for entry in family.entries:
        if entry.name in exclude:
            continue
        hits: list[tuple[str, GeneCall, bool]] = []
        for gene in entry.genes:
            call = calls.get(gene)
            if call is None:
                continue
            complete = _present(call, document.coverage_floor, document.identity_floor)
            if complete or _partial_evidence(call, document):
                hits.append((gene, call, complete))
        if hits:
            seen.append((entry, hits))
    if not seen:
        return _FamilyCall(name=None, score=0.0, genes=(), perfect=False, ambiguous=False)
    # The family's whole hits, and the candidate among them that explains most:
    # the widest coverage, and — among the hits within ``PARTIAL_COVERAGE_GAP``
    # of it — the most identical one (measured on a Bristol reference strain: a
    # `1,2` cross-reaction covered 98.25 % at 96.49 % identity, 0.03 points more
    # than the true `1,7` at 99.57 %; taking the widest single hit as the
    # candidate would let every truncated hit 97.49 % identical or more keep the
    # identity rank).
    whole = [call for _, hits in seen for _, call, complete in hits if complete]
    best_full_identity = max((call.identity_pct for call in whole), default=0.0)
    reference_coverage = max((call.coverage_pct for call in whole), default=0.0)
    reference_identity = max(
        (
            call.identity_pct
            for call in whole
            if call.coverage_pct >= reference_coverage - PARTIAL_COVERAGE_GAP
        ),
        default=0.0,
    )

    def judged(call: GeneCall, complete: bool) -> float:
        """One hit's score: the identity it shows only while the guards let it be
        ranked by that instead of by identity x coverage (``_antigen_score``)."""
        score = _antigen_score(call, document)
        by_identity = not complete or (
            call.coverage_pct < TRUNCATED_COVERAGE and call.identity_pct >= TRUNCATED_IDENTITY
        )
        if not by_identity:
            return score
        if not complete:
            # A cross-reactive partial aligns only a sibling antigen's conserved
            # ends, so its identity looks high while it covers half the locus
            # (measured: `i` 99.30 % over 51 % against a true `r` at 99.82 % over
            # 76.8 %). With nothing whole in the family to measure it against, it
            # keeps the identity-only rank only when it is near-perfect by itself
            # (`PARTIAL_RANK_IDENTITY`). Beside a whole hit it must lead it: by the
            # full point that separates a cut allele from the conserved middle when
            # it is near-perfect (`PARTIAL_IDENTITY_MARGIN`), by far more when it is
            # not (`PARTIAL_LEAD_IDENTITY`).
            if best_full_identity == 0.0:
                return score if call.identity_pct >= PARTIAL_RANK_IDENTITY else _evidence(call)
            lead = (
                PARTIAL_IDENTITY_MARGIN
                if call.identity_pct >= PARTIAL_RANK_IDENTITY
                else PARTIAL_LEAD_IDENTITY
            )
            return score if call.identity_pct >= best_full_identity + lead else _evidence(call)
        # The same cross-reaction under a search that trims at the divergence
        # (`megablast`: `i` 100.00 % over 64.17 % on the true `r` locus, against
        # `r` at 99.64 % over 87.86 %) clears the strict floors, so the partial
        # guard never sees it. A complete hit that explains less of its reference
        # than the candidate that explains most keeps the identity-only rank only
        # when it is meaningfully MORE identical.
        if (
            call.coverage_pct < reference_coverage - PARTIAL_COVERAGE_GAP
            and call.identity_pct < reference_identity + PARTIAL_IDENTITY_MARGIN
        ):
            return _evidence(call)
        return score

    scored: list[_Ranked] = []
    for entry, hits in seen:
        ranked = [(judged(call, complete), gene, call, complete) for gene, call, complete in hits]
        best = max(score for score, _, _, _ in ranked)
        # The identity rank scores a half-observed gene exactly like a whole one
        # (measured: `1,2` at 100.00 % over 77.98 % beside 100.00 % over 95.79 %),
        # and everything downstream — the coverage guards, the locus, the
        # confidence, the note — reads the one call recorded here. Among equal
        # scores the entry is best observed by the hit that shows the most of the
        # reference, and that hit leads the winners.
        top = [hit for hit in ranked if hit[0] == best]
        evidence, gene = max(
            ((call, gene) for _, gene, call, _ in top),
            key=lambda seen_hit: (seen_hit[0].coverage_pct, seen_hit[0].identity_pct),
        )
        sketch = max(
            (call.sketch_pct for _, call, _ in hits if call.sketch_pct is not None),
            default=None,
        )
        scored.append(
            _Ranked(
                name=entry.name,
                score=best,
                genes=(gene, *(other for _, other, _, _ in top if other != gene)),
                sketch=sketch,
                full=any(complete for _, _, _, complete in top),
                identity_pct=evidence.identity_pct,
                coverage_pct=evidence.coverage_pct,
                length=float(evidence.subject_len or 0.0),
                contig=evidence.contig,
                start=evidence.start,
                end=evidence.end,
            )
        )
    scored.sort(key=lambda item: item.score, reverse=True)
    if family.key in _PHASE_FAMILIES and scored[0].score < document.phase_floor:
        # Below the naming bar a phase is absent, not weak: monophasic genomes
        # carry cross-reactions that would otherwise invent a second phase.
        return _FamilyCall(
            name=None, score=scored[0].score, genes=(), perfect=False, ambiguous=False
        )
    names = {item.name for item in scored}
    cutoff = scored[0].score - document.margin
    margin = [item for item in scored if item.score >= cutoff]
    # The pre-tie-break candidates, kept for the O SNP discriminators: a marker
    # is stronger evidence than the sketch and must still see a pair the sketch
    # collapsed to one name (A/D1 on `rfbS`, measured on a real D1 genome).
    margin_ties = tuple(dict.fromkeys(item.name for item in margin))
    tied = _sketch_break(margin)
    if family.key == "o" and len(tied) > 1 and all(item.full for item in tied):
        # Length-aware tie-break for the O family: within the margin, a full
        # longer gene (the real wzx/wzy) beats a shorter cross-reacting paralog
        # (measured: a 1539 bp E1 wzx vs a 1293 bp B-like paralog at 99.93 %) —
        # but only between hits on ONE gene, where the longer reference shows
        # more of it. On two genes each hit is the whole of its own gene and the
        # length is the locus's (measured: an O:11 reference at 100 % over
        # 1080 bp lost to O:6,7 at 99.72 % over 1445 bp, 6 kb away).
        # Whole hits only: a truncated hit's reference length says nothing about
        # the gene on the contig (measured: a 99.50 %-identical, 52 %-covered F
        # reference led a 100 %-identical, 55 %-covered C1 one; Rissen read O:11).
        tied = _length_within_gene(tied)
    best = tied[0]
    ties = tuple(dict.fromkeys(item.name for item in tied))
    equal_ties = tuple(
        dict.fromkeys(
            item.name
            for item in tied
            if item.score == best.score
            and (
                item.name == best.name
                or not _same_class(document, family.key, best.name, item.name)
            )
        )
    )
    return _FamilyCall(
        name=best.name,
        score=best.score,
        genes=best.genes,
        perfect=(best.identity_pct >= 100.0 and best.coverage_pct >= 100.0 and len(names) == 1),
        ambiguous=len(ties) > 1,
        ties=ties,
        equal_ties=equal_ties,
        margin_ties=margin_ties,
        identity_pct=best.identity_pct,
        coverage_pct=best.coverage_pct,
        length=best.length,
        contig=best.contig,
        start=best.start,
        end=best.end,
        full=best.full,
        single_name=len(equal_ties) <= 1,
    )


def _length_within_gene(tied: list[_Ranked]) -> list[_Ranked]:
    """Order margin-tied O hits so that reference length counts only between
    hits on one physical gene.

    The hits are grouped by the gene they lie on. Inside a group the longer
    reference leads, as it shows more of that gene; the groups keep the order
    their best-placed member arrived with, which is the ranker's own verdict
    between one gene and another.
    """
    parent = list(range(len(tied)))

    def find(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    for i in range(len(tied)):
        for j in range(i):
            if _same_locus(tied[i], tied[j]):
                parent[find(i)] = find(j)
    # Insertion order follows each group's first member, i.e. its best-placed one.
    genes: dict[int, list[_Ranked]] = {}
    for i, item in enumerate(tied):
        genes.setdefault(find(i), []).append(item)
    for gene in genes.values():
        gene.sort(key=lambda item: (item.length, item.score), reverse=True)
    return [item for gene in genes.values() for item in gene]


class _Placed(Protocol):
    """A call or a ranked claim that knows where its hit lies on the contig."""

    @property
    def contig(self) -> str | None: ...

    @property
    def start(self) -> int: ...

    @property
    def end(self) -> int: ...


def _same_locus(a: _Placed, b: _Placed) -> bool:
    """Do two hits rest on the same physical gene?

    Same contig and overlapping intervals. That is what separates a
    cross-reacting paralog sitting elsewhere in the genome (length IS evidence:
    the real gene is the longer, fully-covered one) from two references of the
    same gene that differ by an indel (length is NOT evidence: a 1437 bp subset
    reference is covered perfectly by a 1539 bp superset allele).
    """
    if a.contig is None or b.contig is None or a.contig != b.contig:
        return False
    overlap = min(a.end, b.end) - max(a.start, b.start)
    if overlap <= 0:
        return False
    shorter = min(a.end - a.start or 1, b.end - b.start or 1)
    return overlap / shorter > SAME_LOCUS


#: Rank of the confidence ladder, so a step can be capped without repeating it.
_CONFIDENCE_ORDER = {"low": 0, "medium": 1, "high": 2}


def _cap_confidence(value: Confidence, ceiling: Confidence) -> Confidence:
    """Clamp a tier to a ceiling (a renamed twin is a resolved ambiguity)."""
    return value if _CONFIDENCE_ORDER[value] <= _CONFIDENCE_ORDER[ceiling] else ceiling


def _rule_in_scope(rule: NamingPriority, *, h2_absent: bool) -> bool:
    """Whether a naming rule speaks for this call.

    A rule scoped to ``h2_absent`` only speaks for a formula matched without a phase
    2; the default scope speaks for every call.
    """
    return rule.scope == "any" or h2_absent


def _apply_naming_merge(
    document: SerotypeDocumentV2, serovar: str | None, *, h2_absent: bool
) -> tuple[str | None, str | None]:
    """Fold a deprecated twin onto the name the convention reports.

    ``C2-C3:r:1,5`` and ``C2-C3:r,[i]:1,5`` are two *keys*, so the lookup usually
    resolves one row and never sees the twin — the tie exists in the H1 spelling,
    not in the formula. A rule that lists a name among its ``others`` therefore
    acts as a rename (SeqSero2's ``rename_dict``): ``Hindmarsh →
    Bovismorbificans``, ``Bardo → Newport``. Without this the declared preference
    would only ever fire when the formula table happened to carry both rows.
    A rule scoped to ``h2_absent`` does not rename a twin read on its own phase 2.
    """
    if serovar is None:
        return None, None
    for rule in document.naming_priority:
        if serovar in rule.others and _rule_in_scope(rule, h2_absent=h2_absent):
            note = (
                f"nomenclature priority: {serovar} reported as {rule.primary}"
                f" ({rule.formula or 'shared formula'}) — {serovar} is the twin"
                f" name of one antigenic formula"
            )
            return rule.primary, note
    return serovar, None


def _apply_naming_priority(
    document: SerotypeDocumentV2, serovars: tuple[str, ...], *, h2_absent: bool
) -> tuple[str | None, tuple[str, ...], str | None]:
    """Pick the declared primary when a formula leaves several names.

    ``(chosen, remaining, note)``. The rule only matches when *all* surviving
    names are the rule's primary plus its twins — a genuinely different third
    serovar keeps the ambiguity, because the preference was never evidence about
    it. Returns ``(None, serovars, None)`` when no declared rule covers the set,
    or when the rule that would is scoped to a kind of call this is not.
    """
    if len(serovars) < 2:
        return None, serovars, None
    survivors = set(serovars)
    for rule in document.naming_priority:
        if (
            rule.primary in survivors
            and survivors <= {rule.primary, *rule.others}
            and _rule_in_scope(rule, h2_absent=h2_absent)
        ):
            rest = tuple(name for name in serovars if name != rule.primary)
            note = (
                f"nomenclature priority: {rule.primary} over {', '.join(rest)}"
                f" ({rule.formula or 'shared formula'}) — the formula cannot"
                f" separate them, the convention does"
            )
            return rule.primary, rest, note
    return None, serovars, None


def _joint_report(
    document: SerotypeDocumentV2, serovars: tuple[str, ...], *, h2_absent: bool
) -> tuple[str, str] | None:
    """The ``A or B`` report of a naming rule that reports every name.

    ``(report, note)``, or None when the resolved serovars are not exactly the
    names of such a rule. The primary leads and the twins follow in their
    declared order: the report follows the rule, not the order of the rows.
    """
    survivors = set(serovars)
    for rule in document.naming_priority:
        if (
            rule.report == "all"
            and survivors == {rule.primary, *rule.others}
            and _rule_in_scope(rule, h2_absent=h2_absent)
        ):
            names = (rule.primary, *rule.others)
            note = f"formula shared by {', '.join(names)}: the antigens cannot separate them"
            if rule.note:
                note += f" — {rule.note}"
            return " or ".join(names), note
    return None


def _numeric_o(
    document: SerotypeDocumentV2, serogroup: str | None, subspecies: str = "enterica"
) -> str | None:
    """The numeric O antigen for a serogroup letter, when exactly one applies.

    The build maps a letter only when every row of that serogroup reduces to one O
    formula (38 of 48 do: ``P`` is O:38, ``D1`` is 9,12). The rest — ``C2-C3`` is
    6,8 *or* 8,20 *or* 8 *or* 6,8,20, ``G`` is 13,22 *or* 13,23 — stay letters,
    because picking one would be a guess.
    """
    if serogroup is None:
        return None
    per_subspecies = document.o_numeric.get(subspecies) or document.o_numeric.get("enterica", {})
    return per_subspecies.get(serogroup)


def _drop_duplicate_phase(
    h1: _FamilyCall, h2: _FamilyCall
) -> tuple[_FamilyCall, _FamilyCall, str | None, bool, tuple[str, str] | None]:
    """H1 and H2 cannot carry the same antigen — drop the weaker phase.

    The two phases are different flagellin genes (`fliC` / `fljB`), so an identical
    antigen name in both is a cross-reaction, not a serovar: **no WHO-2007 row has
    H1 == H2** (0 of 2541 rows, every subspecies). The panel used to report such a
    formula anyway — measured on a real genome, `P:k:k` came from an `h2 k` hit at
    only **87.15 %** identity while `h1 k` was 100 %.

    The weaker phase loses and the survivor is returned unchanged. A tie cannot
    say which one is the cross-reaction, so the drop is then by convention and the
    caller must cap confidence: the third element is the note to add, the fourth
    says "this needed a resolution", and the fifth names what was dropped
    (``(family, antigen)``) so the caller can re-call that phase from the alleles
    that remain instead of reporting a blank phase.
    """
    if h1.name is None or h2.name is None or h1.name != h2.name:
        return h1, h2, None, False, None
    h2_loses = h1.score >= h2.score
    dropped, kept = (h2, h1) if h2_loses else (h1, h2)
    label, other = ("H2", "H1") if h2_loses else ("H1", "H2")
    tie = h1.score == h2.score
    note = (
        f"{label} {dropped.name!r} repeats {other} (no WHO row has H1 == H2):"
        f" phase dropped as a cross-reaction ({dropped.score:.4f} vs {kept.score:.4f})"
    )
    blank = replace(
        dropped,
        name=None,
        score=0.0,
        genes=(),
        ties=(),
        equal_ties=(),
        margin_ties=(),
        ambiguous=False,
        identity_pct=0.0,
        coverage_pct=0.0,
    )
    dropped_info = ("h2", str(dropped.name)) if h2_loses else ("h1", str(dropped.name))
    if h2_loses:
        return kept, blank, note, tie, dropped_info
    return blank, kept, note, tie, dropped_info


def _reconcile_o(wzx: _FamilyCall, wzy: _FamilyCall, margin: float) -> _FamilyCall:
    """SISTR's wzx/wzy reconciliation: agreement wins, one missing defers, and
    a disagreement goes to the more identical hit.

    Between two genes the reference length is the locus's (wzx genes are ~1.1
    kb, wzy ~1.5 kb), not evidence: score x length let the longer reference win
    every such disagreement (measured on a Senftenberg reference strain: an E4
    hit at 100 % over 1191 bp lost to E1 at 99.87 % over 1539 bp). A lead within
    ``margin`` settles nothing either: both names then stay live, exactly as
    they do at one locus, so a discriminator (or the honest "ambiguous" answer)
    decides. At one locus the comparison is meaningless anyway (two references
    of the same gene, one a truncated subset of the other).
    """
    if wzx.name is None:
        return wzy
    if wzy.name is None:
        return wzx

    def both_names_live(leader: _FamilyCall, follower: _FamilyCall) -> _FamilyCall:
        """The leader's call carrying both names, the leader's own first:
        ``ties[1:]`` is what the near-tie note reports as the runner-up."""
        ties = tuple(dict.fromkeys((*leader.ties, *follower.ties)))
        margin_ties = tuple(dict.fromkeys((*leader.margin_ties, *follower.margin_ties)))
        return replace(leader, ties=ties, margin_ties=margin_ties, ambiguous=len(ties) > 1)

    if wzx.name == wzy.name:
        return both_names_live(wzx, wzy)
    leader, follower = (wzx, wzy) if wzx.score >= wzy.score else (wzy, wzx)
    if leader.score - follower.score > margin:
        # Different genes and a lead beyond the margin: the closer match settles it.
        return leader
    return both_names_live(leader, follower)


def _family_call_o(
    family: AntigenFamily, calls: Mapping[str, GeneCall], document: SerotypeDocumentV2
) -> _FamilyCall:
    """The O family, ranked per locus (wzx/wzy) and reconciled SISTR-style.

    wzx and wzy are independent O-antigen genes: a cross-reacting wzy must not
    override a clear wzx (and vice versa). Each locus ranks on its own; the two
    calls then reconcile (see :func:`_reconcile_o`). An O family without locus
    tags (a legacy panel) ranks as one mixed family, the pre-split behaviour.
    """
    by_locus: dict[str, list[AntigenEntry]] = {}
    for entry in family.entries:
        by_locus.setdefault(entry.locus or "", []).append(entry)
    if "wzx" not in by_locus or "wzy" not in by_locus:
        return _family_call(family, calls, document)
    wzx = _family_call(AntigenFamily(key="o", entries=tuple(by_locus["wzx"])), calls, document)
    wzy = _family_call(AntigenFamily(key="o", entries=tuple(by_locus["wzy"])), calls, document)
    return _reconcile_o(wzx, wzy, document.margin)


def _sketch_break(tied: list[_Ranked]) -> list[_Ranked]:
    """Narrow a margin tie with the anchored allele sketch, when it decides.

    Alignment cannot separate alleles that differ by a SNP under a gapped HSP
    (measured: `fliC` `e,h` vs `e,n,x` scored 0.9103 vs 0.9152), which is why the
    tie is normally widened and reported as candidates. When every tied antigen
    carries a sketch score, the sketch decides the order of magnitude that
    matters — whole-allele k-mer containment — so a clear sketch winner (a gap
    wider than ``SKETCH_MARGIN``) collapses the tie to that antigen. A tie the
    sketch cannot separate stays a tie: the candidates remain visible.
    """
    if len(tied) < 2:
        return tied
    if any(not item.full for item in tied):
        # A truncated hit's window covers only part of the allele, so its
        # containment tracks coverage, not allele identity: the sketch would
        # reward whichever antigen the assembly happened to leave intact. Real
        # case: `wzx` A and D1 both truncated at ~52 % of the same window, where
        # a sketch decided A on a 0.15-point identity difference.
        return tied
    sketches = [item.sketch for item in tied]
    if any(sketch is None for sketch in sketches):
        return tied
    top = max(sketch for sketch in sketches if sketch is not None)
    decided = [item for item in tied if (item.sketch or 0.0) >= top - 100.0 * SKETCH_MARGIN]
    if not decided:
        return tied
    # The sketch winner leads, so it names the family even when alignment ranked
    # it second: that is the whole point of the tiebreak.
    return sorted(decided, key=lambda item: (item.sketch or 0.0, item.score), reverse=True)


def _formula_keys(
    o: str, h1: str | None, h2: str | None, *, alias_h2_absent: bool = False
) -> list[tuple[str, str, str]]:
    """The one formula a call stands for.

    Monophasic serovars are tabulated with ``"-"``, and an unresolved phase is
    already passed in as ``"-"``, so the exact key covers both cases. Substituting
    ``"-"`` for a phase that WAS resolved is wrong and expensive: a monophasic
    `i:-` genome then also matched every `B:-:-` serovar (measured on the in-house
    corpus, `I 1,4,[5],12:i:-` arrived with 15 unrelated candidates).
    """
    keys = [(o, h1 or "-", h2 or "-")]
    if alias_h2_absent and h2 and h2 != "-":
        # A weak h2 may be cross-reaction rather than a real phase: monophasic
        # serovars are tabulated with `-`, so the h2-absent row is the fallback.
        keys.append((o, h1 or "-", "-"))
    return keys


def _lookup_formula(
    document: SerotypeDocumentV2,
    o: tuple[str, ...],
    h1: tuple[str, ...],
    h2: tuple[str, ...],
    *,
    o_names: tuple[str, ...] = (),
    alias_h2_absent: bool = False,
    subspecies: str = "enterica",
    o_exact: bool = False,
) -> tuple[str, ...]:
    """The serovar(s) for a formula: exact first, then similarity widening.

    A single serovar is a call; several are genuine ambiguity (the upstream tools
    pipe-join them, gspec reports candidates); none is a partial formula.
    """
    index: dict[tuple[str, str, str], list[str]] = {}
    for row in document.formulas:
        if row.subspecies != subspecies:
            continue
        index.setdefault((row.o, row.h1, row.h2), []).append(row.serovar)

    # An undecided O group widens to every serogroup the panel declares, which is
    # the upstream behaviour (SISTR replaces an unknown serogroup with the table's
    # whole column and reads the result as a pipe-joined candidate list). Without
    # it a genome whose O group is absent from the assembly cannot be named at all
    # — which is the common case on real data (`-:i:1,2` in SISTR's own output).
    # The H phases are NOT widened: their absence is a real monophasic signal and
    # the `"-"` alias rows already encode it.
    def tokens(
        family: Literal["o", "h1", "h2"], names: tuple[str, ...], *, missing_all: bool
    ) -> tuple[str, ...]:
        """The names a family's call stands for.

        A resolved name is widened to its similarity class *before* the lookup
        (SISTR replaces the predicted antigen with its `*_SIMILARITY_GROUPS` class
        and matches with `isin`), which is what reconciles cross-labelled
        references: `1,2` and `1,2,7` are 99.54 % identical. A missing O group
        widens to every serogroup instead; a missing H phase stays "-" because the
        `can_h2_be_missing` alias rows already encode that case.
        """
        if not names:
            if missing_all:
                return o_names or (FALLBACK_PHASE,)
            return (FALLBACK_PHASE,)
        members: list[str] = []
        for name in names:
            if name not in members:
                members.append(name)
            if family == "o" and o_exact:
                # A discriminator already settled this O group; widening it to
                # its similarity class would re-open the very ambiguity it
                # resolved (A/D1/D2 share one class, so a decided D2 would reach
                # every D1 row again).
                continue
            for group in document.similarity_groups.get(family, ()):
                if name in group:
                    members.extend(member for member in group if member not in members)
                    break
        return tuple(members)

    def search(keys_alias: bool) -> set[str]:
        found: set[str] = set()
        for o_token in tokens("o", o, missing_all=True):
            for h1_token in tokens("h1", h1, missing_all=False):
                for h2_token in tokens("h2", h2, missing_all=False):
                    keys = _formula_keys(o_token, h1_token, h2_token, alias_h2_absent=keys_alias)
                    for key in keys:
                        found.update(index.get(key, ()))
        return found

    found = search(keys_alias=False)
    if not found and alias_h2_absent:
        # The exact formula has no row: only then does a weak h2 fall back to the
        # h2-absent (monophasic) row. Merging both keys unconditionally made every
        # imperfect h2 double the candidate list.
        found = search(keys_alias=True)
    return tuple(sorted(found))


def _exact_serovars(
    document: SerotypeDocumentV2,
    observed: tuple[str | None, str, str],
    subspecies: str = "enterica",
) -> list[str]:
    """The serovars whose row IS the observed formula, declaration order first.

    The lookup's similarity widening exists for formulas the table does not
    carry; when the exact row exists, widening only adds sibling serovars the
    antigens did not name (measured: a Muenchen genome arrived as four
    candidates because the ``1,2`` class also reaches ``1,5`` rows) — the
    opposite of helpful. The first-declared name of a shared formula is the
    primary: the WHO table lists the common serovar first (``C2-C3:d:1,2`` is
    Muenchen, then Virginia), a convention the table itself carries.
    """
    o, h1, h2 = observed
    if o is None:
        return []
    return [
        row.serovar
        for row in document.formulas
        if (row.o, row.h1, row.h2) == (o, h1, h2) and row.subspecies == subspecies
    ]


def _formula_rows(
    document: SerotypeDocumentV2,
    o_tokens: tuple[str, ...],
    h1_tokens: tuple[str, ...],
    h2_tokens: tuple[str, ...],
    subspecies: str = "enterica",
) -> tuple[str, ...]:
    """Serovars whose (O, H1, H2) key sits in the three token sets, declaration
    order — a pure key lookup with no similarity widening."""
    found: list[str] = []
    for row in document.formulas:
        if (
            row.o in o_tokens
            and row.h1 in h1_tokens
            and row.h2 in h2_tokens
            and row.subspecies == subspecies
            and row.serovar not in found
        ):
            found.append(row.serovar)
    return tuple(found)


def _lookup_subspecies_serovar(
    document: SerotypeDocumentV2,
    subspecies: str,
    h1: str | None,
    h2: str | None,
    o_group: str | None = None,
) -> tuple[str, ...]:
    """The non-enterica serovar(s) whose row matches (subspecies, H1, H2), and
    optionally the O serogroup. The O-antigen references are enterica-specific
    and must not resolve a non-enterica O group on their own (a VI O:6,7 wzx is
    100 % identical to enterica O:11), so the subspecies' own formula rows —
    which carry the full ``NUMERAL O:H1:H2`` name — are the primary key; the O
    group only disambiguates when several rows share the H phases.
    """
    h1_key = h1 or FALLBACK_PHASE
    h2_key = h2 or FALLBACK_PHASE
    found: list[str] = []
    for row in document.formulas:
        if (
            row.subspecies == subspecies
            and row.h1 == h1_key
            and row.h2 == h2_key
            and (o_group is None or row.o == o_group)
            and row.serovar not in found
        ):
            found.append(row.serovar)
    return tuple(found)


#: Two hits on one contig whose intervals overlap by more than this fraction of
#: the shorter one are the same physical gene.
SAME_LOCUS = 0.5

#: A family's other locus counts as an alternative only when it scores at least
#: this fraction of the contested one. Alleles of one antigen within a phase sit
#: inside ~1 %, so 2 % is the band: a wider one lets a weaker stray hit stand in
#: for a real gene (measured: a 10 % band cost Braenderup its `e,h` call, whose
#: own locus scored 0.86 against a 0.913 contested one).
_PHASE_ALTERNATIVE = 0.98


_PHASE_FAMILIES = ("h1", "h2")


def _separate_phases(
    calls: Mapping[str, GeneCall], document: SerotypeDocumentV2
) -> tuple[dict[str, GeneCall], dict[str, tuple[str, ...]]]:
    """Keep one physical flagellin gene out of both phase families.

    SISTR's `fliC` and `fljB` pools both carry an `l,v` allele and the two are
    ~99 % identical, so a genome's phase-1 gene is scored by the phase-2 pool as
    well (measured: one contig hit `h1 l,v` and `h2 l,v` at the same coordinates).
    That spurious phase-2 hit can outrank the real fljB and the serotype flips —
    SISTR reports `l,v` for the same genome.

    A gene is one phase or the other, so each *locus* may support one family. The
    locus is scored by its best allele in each family, and a shared locus goes to
    the family that would lose more by losing it (score here minus the best it
    reaches anywhere else). Real case — a Mendoza genome scores `l,v` 0.997 on its
    phase-1 gene and `1,2` 0.968 on its real `fljB`: phase 1 keeps `l,v` (losing
    it costs 0.1) and phase 2 moves to its own locus (giving up the spurious hit
    costs 0.03).

    A locus the shared-antigen rules cannot settle (or one where the antigens
    differ) falls back to ownership (``_locus_loser``): when one family's own gene
    is near-identical there and the other family only cross-reacts, the
    cross-reaction yields. The conserved flagellin middle makes every `fljB` hit
    score in the `fliC` pool at 93-97 %, and a full-length cross-reaction there
    must not outrank the real `fliC` sitting split across two contigs.
    """
    if not any(family.key in _PHASE_FAMILIES for family in document.antigens):
        return dict(calls), {}
    loci, _spans = _loci(calls, document)
    kept = dict(calls)
    demoted: dict[str, list[str]] = {}
    decisions: dict[tuple[str, int], tuple[str, bool]] = {}
    for key, families in loci.items():
        if "h1" not in families or "h2" not in families:
            continue
        decision = _resolve_locus(calls, loci, key, families, document)
        if decision is not None:
            decisions[key] = decision
    where: dict[str, list[tuple[str, int]]] = {}
    for key, families in loci.items():
        for _score, genes, _phase in families.values():
            for gene in genes:
                where.setdefault(gene, []).append(key)
    for key, (loser, cross_reaction) in decisions.items():
        yielding = (loci[key]["h1"] if loser == "h1" else loci[key]["h2"])[1]
        popping = [
            gene
            for gene in yielding
            if not _kept_elsewhere(gene, key, loser, where, decisions, calls)
        ]
        if not popping:
            continue
        if cross_reaction:
            # The names came off one gene of the other phase; only the strongest
            # cross-reaction stays a lead for a family left with a weak locus.
            strongest = max(popping, key=lambda gene: _antigen_score(calls[gene], document))
            leads = [_antigen_name(strongest)]
        else:
            leads = [_antigen_name(gene) for gene in popping]
        for gene in popping:
            kept.pop(gene, None)
        # The locus may only be one phase, but the antigen it named is still a
        # lead: keep it as a low-confidence candidate instead of erasing it
        # (measured: Braenderup's `e,h` references fit the `fljB` locus better
        # than its own `fliC`, and deleting that name lost the serovar).
        demoted.setdefault(loser, []).extend(dict.fromkeys(leads))
    return kept, {family: tuple(dict.fromkeys(names)) for family, names in demoted.items()}


def _kept_elsewhere(
    gene: str,
    key: tuple[str, int],
    loser: str,
    where: Mapping[str, list[tuple[str, int]]],
    decisions: Mapping[tuple[str, int], tuple[str, bool]],
    calls: Mapping[str, GeneCall],
) -> bool:
    """Does the yielding family keep this hit at another of its loci?

    A hit unioned across contigs (``_locus_keys`` put it on every locus it has
    a block on) is one piece of evidence about ONE gene. The real `fljB` gene
    of a draft assembly picks up the conserved 5' piece of a split `fliC` as an
    extra block whenever that piece starts its own contig, so it sits on the
    `fliC` locus too — and must not be deleted with the cross-reactions when
    its family yields there (measured: a Newport genome lost `1,2` this way
    and read `6,8:e,h:-`). Its family keeps it wherever it did not yield.
    """
    call = calls[gene]
    if "," not in (call.contig or ""):
        return False
    return any(
        other != key and (other not in decisions or decisions[other][0] != loser)
        for other in where.get(gene, ())
    )


_Loci = Mapping[tuple[str, int], dict[str, tuple[float, list[str], float | None]]]


def _resolve_locus(
    calls: Mapping[str, GeneCall],
    loci: _Loci,
    key: tuple[str, int],
    families: Mapping[str, tuple[float, list[str], float | None]],
    document: SerotypeDocumentV2,
) -> tuple[str, bool] | None:
    """Which phase family yields one contested locus: ``(loser, by_ownership)``.

    The shared-antigen rules speak first (the ends signal, then who can best
    afford to move). When they cannot decide — or the antigens differ — a locus
    one family's own gene owns outright is settled by identity alone: the other
    family only cross-reacts there. ``None`` leaves the locus to the ranker.
    """
    family_a_score, family_a_genes, phase_a = families["h1"]
    family_b_score, family_b_genes, phase_b = families["h2"]
    if _same_antigen(family_a_genes, family_b_genes):
        loser = _phase_by_ends(phase_a, phase_b) or _phase_loser(
            loci, key, ("h1", family_a_score), ("h2", family_b_score)
        )
        if loser is not None:
            return loser, False
    loser = _locus_loser(calls, family_a_genes, family_b_genes, document)
    return None if loser is None else (loser, True)


#: A locus hit this identical is the family's own gene (the same bar a
#: truncated hit must clear to be ranked by identity). The other phase family's
#: hits BELOW the bar on that locus are the conserved flagellin middle
#: cross-reacting. Measured on 16 NCBI Newport genomes: `fljB` `1,2` at 99.9 %
#: with `h1` `z39` 96.4 % / `e,n,x` 94.9 % on the same interval, the true `fliC`
#: `e,h` split across two contigs at 99.9 % over 90.2 % (0.90 by identity x
#: coverage) lost to both, and the genomes typed `6,8:z39:1,2` / `6,8:e,n,x:1,2`.
LOCUS_OWNER_IDENTITY = TRUNCATED_IDENTITY


def _locus_loser(
    calls: Mapping[str, GeneCall],
    family_a_genes: list[str],
    family_b_genes: list[str],
    document: SerotypeDocumentV2,
) -> str | None:
    """The family that only cross-reacts at a locus the other family owns.

    Ownership is a tier test on each family's most identical hit at the locus:
    one family at ``LOCUS_OWNER_IDENTITY`` or better and the other below it.
    Both below (two divergent alleles) or both above (genuinely similar antigens)
    is not ownership by identity, and the ranker keeps the locus as it always has.

    Inside a tier, though, a whole gene owns the locus over a hit of the other
    family that covers only part of its reference. The conserved end of a
    flagellin gene cross-reacts with the other phase pool at 98 % and more, so
    identity alone cannot tell a second gene from the end of the first one — but
    a gene is never half-covered inside another gene. The partial hit keeps the
    locus only when it is meaningfully the more identical, the standard the ranker
    holds a partial hit to as well (``PARTIAL_IDENTITY_MARGIN``): that is the
    assembly's own break in the family's gene, not a cross-reaction.

    Measured on eight Paratyphi B var. Java genomes: `fljB` `l,v` hit 98.23 % over
    52.63 % entirely inside the intact `fliC` `b` gene, both owned the locus, and
    the genomes typed Wien (`1,4,12,[27]:b:l,v`); the antigen tools find no phase-2
    gene (`1,4,[5],12:b:-`).
    """

    def most_identical(genes: list[str]) -> GeneCall | None:
        return max(
            (calls[gene] for gene in genes), key=lambda call: call.identity_pct, default=None
        )

    first, second = most_identical(family_a_genes), most_identical(family_b_genes)
    if first is None or second is None:
        return None
    owns_first = first.identity_pct >= LOCUS_OWNER_IDENTITY
    owns_second = second.identity_pct >= LOCUS_OWNER_IDENTITY
    if owns_first != owns_second:
        return "h2" if owns_first else "h1"
    first_whole = _present(first, document.coverage_floor, document.identity_floor)
    second_whole = _present(second, document.coverage_floor, document.identity_floor)
    if first_whole == second_whole:
        return None
    whole, partial = (first, second) if first_whole else (second, first)
    if partial.identity_pct >= whole.identity_pct + PARTIAL_IDENTITY_MARGIN:
        return None
    return "h2" if first_whole else "h1"


def _loci(
    calls: Mapping[str, GeneCall], document: SerotypeDocumentV2
) -> tuple[
    dict[tuple[str, int], dict[str, tuple[float, list[str], float | None]]],
    dict[tuple[str, int], tuple[int, int]],
]:
    """Group each family's hits into loci.

    Returns ``(groups, spans)`` where a group is
    ``(contig, first_start) -> family -> (best score, gene ids, best phase)`` and
    ``spans``
    maps the same key to the locus' interval. Two intervals on one contig that
    share more than ``SAME_LOCUS`` of the shorter one are the same physical gene.
    Hits without a locus (a frozen table source) are ignored.
    """
    groups: dict[tuple[str, int], dict[str, tuple[float, list[str], float | None]]] = {}
    spans: dict[tuple[str, int], tuple[int, int]] = {}
    # Single-contig hits first, so a hit unioned across contigs finds the locus
    # of its anchor already in ``spans`` (see ``_locus_key``).
    for gene, call in sorted(
        calls.items(),
        key=lambda item: (
            "," in (item[1].contig or ""),
            item[1].contig or "",
            item[1].start,
            item[1].end,
        ),
    ):
        family = gene.partition("_")[0]
        if family not in _PHASE_FAMILIES or call.contig is None:
            continue
        joined = "," in call.contig
        score = _antigen_score(call, document)
        for key in _locus_keys(call, spans):
            if key not in spans:
                spans[key] = (call.start, call.end)
            elif not joined:
                # Only a single-contig hit's interval lies on this locus.
                start, end = spans[key]
                spans[key] = (min(start, call.start), max(end, call.end))
            bucket = groups.setdefault(key, {})
            best, genes, phase = bucket.get(family, (0.0, [], None))
            if call.phase_pct is not None and (phase is None or call.phase_pct > phase):
                phase = call.phase_pct
            bucket[family] = (max(best, score), [*genes, gene], phase)
    return groups, spans


def _locus_keys(
    call: GeneCall, spans: Mapping[tuple[str, int], tuple[int, int]]
) -> list[tuple[str, int]]:
    """Every locus this hit has a block on: the existing loci overlapping it on
    the contigs it lists, and a locus of its own on a contig that holds none.

    A hit unioned across contigs (``contig`` is a comma-joined list) has a block
    on each listed contig but carries the coordinates of its anchor block only.
    It joins EVERY overlapping locus rather than one of them: which contig holds
    the anchor cannot be known here (in a draft assembly every flagellin piece
    can sit at the start of its own contig), and the hit must answer for the
    contests on all of its blocks. A reference spliced from the ``fljB`` gene
    and the 5' piece of a split ``fliC`` reports 100 % coverage; keyed on the
    joined string it was a locus of its own, outside every contest on the
    ``fljB`` gene, and outranked the real allele after every honest
    cross-reaction had yielded (measured on NCBI Newport genomes).

    Where a listed contig holds no locus yet, the block on it is one all the
    same, and it becomes a locus of its own. Loci are created by single-contig
    hits, and a gene the assembly broke at every end leaves few of those: when
    the junction rule put a four-piece ``fljB`` back together, every ``1,2``
    hit was a four-contig union that found a locus only on the 288 bp piece a
    ``fliC`` reference also matched, lost that one contest, and — registered
    nowhere else — was deleted whole (measured on a Typhimurium genome, which
    then typed Tsevie on an ``e,n,z15`` cross-reaction).
    """
    assert call.contig is not None
    width = call.end - call.start or 1
    keys: list[tuple[str, int]] = []
    for contig in call.contig.split(","):
        for key, (start, end) in spans.items():
            if key[0] != contig or key in keys:
                continue
            overlap = min(end, call.end) - max(start, call.start)
            if overlap > 0 and overlap / min(end - start or 1, width) > SAME_LOCUS:
                keys.append(key)
                break
        else:
            keys.append((contig, call.start))
    return keys


#: Below this score a family's surviving locus is too weak to justify erasing a
#: phase-demoted antigen name (see `_evaluate_v2`).
DEMOTED_SCORE_FLOOR = 0.9

#: Confidence floors on the weakest PRESENT antigen's score (identity x coverage).
#: Calibrated on the 100-genome corpus: with ``HIGH_SCORE_FLOOR = 0.99`` the
#: resulting ``high`` tier holds 23/100 genomes and every one of them agrees with
#: both reference tools; ``MEDIUM_SCORE_FLOOR = 0.90`` is where the calls that
#: still name something stop being defensible (the `low` tier is 3/5 correct).
HIGH_SCORE_FLOOR = 0.99
MEDIUM_SCORE_FLOOR = 0.90

#: The six S. enterica subspecies' Kauffmann-White roman numerals. The
#: subspecies itself is a whole-genome property decided by the k-mer signature
#: (``gspec.subspecies``); the serotype engine only renders it.
Confidence = Literal["high", "medium", "ambiguous", "low"]

SUBSPECIES_NUMERAL = {
    "enterica": "I",
    "salamae": "II",
    "arizonae": "IIIa",
    "diarizonae": "IIIb",
    "houtenae": "IV",
    "indica": "VI",
}

#: The synthetic gene id prefix the screen pipeline uses to hand the subspecies
#: into the typing engine (``subspecies_indica``, ``subspecies_diarizonae``...).
SUBSPECIES_GENE_PREFIX = "subspecies_"


def _detect_subspecies(calls: Mapping[str, GeneCall]) -> str | None:
    """The subspecies name threaded through a synthetic gene call, if present."""
    for gene in calls:
        if gene.startswith(SUBSPECIES_GENE_PREFIX):
            name = gene[len(SUBSPECIES_GENE_PREFIX) :]
            if name in SUBSPECIES_NUMERAL:
                return name
    return None


#: The end-based phase call needs this much separation (percentage points) to
#: overrule the score ordering; below it the ends are as ambiguous as the middle.
PHASE_END_GAP = 5.0


def _phase_by_ends(phase_a: float | None, phase_b: float | None) -> str | None:
    """Which family a contested locus really is, from the ends of the window.

    `fliC` and `fljB` `l,v` alleles share ~99 % of their middle — which is why one
    gene scores in both families — but differ at the 5'/3' ends (the head/tail
    markers SeqSero2 uses). Each family's hits carry how well the locus' ends match
    that family's own alleles, so the comparison is direct evidence rather than the
    score ordering the marginal-gain rule has to infer from.
    """
    if phase_a is None or phase_b is None:
        return None
    if abs(phase_a - phase_b) < PHASE_END_GAP:
        return None
    return "h2" if phase_a > phase_b else "h1"


def _phase_loser(
    loci: Mapping[tuple[str, int], dict[str, tuple[float, list[str], float | None]]],
    key: tuple[str, int],
    mine: tuple[str, float],
    theirs: tuple[str, float],
) -> str | None:
    """Which family gives up a contested locus, or None to leave both alone.

    Only a family with a *competitive* locus elsewhere yields (``_PHASE_ALTERNATIVE``
    of the contested score): without that guard the correct family's evidence is
    deleted whenever its best other hit is junk — measured on the 304-genome
    corpus, an unguarded version cost 0.6 points. When both families have one, the
    higher score keeps the locus; when neither does, both keep it (a monophasic or
    fragmented genome, where the evidence cannot be separated).
    """
    my_family, my_score = mine
    their_family, their_score = theirs
    mine_covered = _best_elsewhere(loci, key, my_family) >= _PHASE_ALTERNATIVE * my_score
    theirs_covered = _best_elsewhere(loci, key, their_family) >= _PHASE_ALTERNATIVE * their_score
    if mine_covered == theirs_covered:
        if not mine_covered:
            return None
        return my_family if my_score < their_score else their_family
    return my_family if mine_covered else their_family


def _same_antigen(first: list[str], second: list[str]) -> bool:
    """Do both families name the SAME antigen at this locus?

    The guard exists for one duplication: SISTR's `fliC` and `fljB` pools both
    carry an `l,v` allele, so one physical gene is scored as `h1 l,v` and
    `h2 l,v`. Two *different* names at one locus (`h1 e,h` against
    `h2 e,n,z15`) are genuine cross-reactivity between flagellin alleles — the
    ranker handles that, and dropping either would lose the right name.
    """
    mine = {_antigen_name(gene) for gene in first}
    theirs = {_antigen_name(gene) for gene in second}
    return bool(mine & theirs)


def _antigen_name(gene: str) -> str:
    """``h1_l_v__3`` -> ``l,v``."""
    antigen = gene.rsplit("__", 1)[0]
    return antigen.partition("_")[2].replace("_", ",")


def _best_elsewhere(
    loci: Mapping[tuple[str, int], dict[str, tuple[float, list[str], float | None]]],
    key: tuple[str, int],
    family: str,
) -> float:
    """A family's best locus score other than the contested one."""
    return max(
        (
            families[family][0]
            for other, families in loci.items()
            if other != key and family in families
        ),
        default=0.0,
    )


class _DiscriminatorResult(NamedTuple):
    """The O call after (or without) the SNP-level tie-break."""

    family: _FamilyCall
    notes: list[str]


def _discriminate_o(
    family_call: _FamilyCall,
    calls: Mapping[str, GeneCall],
    document: SerotypeDocumentV2,
) -> _DiscriminatorResult | None:
    """Break an O-family tie with SNP-level markers, when a gap decides.

    Several pairs need a marker (A/D1 on `rfbS`, D1/D2 on `wbaV`), so the
    document carries a list; each is consulted in order and the first whose
    contested names are actually tied speaks. Returns None when no discriminator
    applies, or when the markers disagree too little to decide — the last case is
    common on short-read assemblies, where a partial locus shows a few tenths of
    a point and the honest answer stays "ambiguous".
    """
    specs = o_discriminator_specs(document)
    candidates = family_call.margin_ties or family_call.ties
    if not specs or len(candidates) < 2:
        return None
    result: _DiscriminatorResult | None = None
    for spec in specs:
        result = _apply_discriminator(family_call, calls, spec)
        if result is None:
            continue
        # A spec that actually decided ends the search; a "cannot decide" note
        # is kept so the next spec still gets a chance to speak.
        if result.family.name != family_call.name or result.family.ties != family_call.ties:
            return result
        family_call = result.family
    return result


def _apply_discriminator(
    family_call: _FamilyCall,
    calls: Mapping[str, GeneCall],
    spec: ODiscriminator,
) -> _DiscriminatorResult | None:
    """One discriminator's verdict, or None when the tie does not span its names."""
    candidates = family_call.margin_ties or family_call.ties
    contested = [name for name in candidates if name in spec.favours]
    if len(contested) < 2:
        return None
    scored: dict[str, float] = {}
    thin: list[str] = []
    for name in contested:
        # A group scores by the BEST of its alleles: a group's own diversity can
        # rival the between-group gap, so one reference per group would decide on
        # which strain happened to be curated.
        best: float | None = None
        for gene in spec.favours[name]:
            call = calls.get(gene)
            if call is None or call.coverage_pct < spec.min_coverage:
                continue
            if best is None or call.identity_pct > best:
                best = call.identity_pct
        if best is None:
            thin.append(name)
            continue
        scored[name] = best
    label = "/".join(contested)
    marker = spec.name or spec.note or "discriminator"
    if len(scored) < 2:
        reason = (
            f"{label} not separated: the discriminator is present for"
            f" {', '.join(sorted(scored)) or 'neither group'} only"
        )
        if thin:
            reason += f" ({', '.join(thin)} marker under {spec.min_coverage:.0f} % coverage)"
        return _DiscriminatorResult(family_call, [reason])
    ranked: list[tuple[str, float]] = sorted(scored.items(), key=lambda item: item[1], reverse=True)
    winner = ranked[0][0]
    loser = ranked[1][0]
    gap = ranked[0][1] - ranked[1][1]
    if gap < spec.min_gap_pct:
        return _DiscriminatorResult(
            family_call,
            [
                f"{winner}/{loser} not separated: {marker}"
                f" gap {gap:.2f} pp below {spec.min_gap_pct:.2f}"
            ],
        )
    return _DiscriminatorResult(
        # The marker settled the pair, so the family is decided again — the
        # exact-formula call may fire with the marker's name.
        replace(
            family_call,
            name=winner,
            ties=(winner,),
            equal_ties=(winner,),
            margin_ties=(winner,),
        ),
        [f"{winner} over {loser}: {marker} gap {gap:.2f} pp"],
    )


def _sum_gene_evidence(
    genes: tuple[str, ...], calls: Mapping[str, GeneCall], document: SerotypeDocumentV2
) -> float:
    """Sum of identity x coverage over the genes that clear the strict floors.

    The O:22/O:23 sub-factor is a three-gene verdict (SeqSero2 sums the scores
    of its O:22-gene1/2/3 and O:23-gene1/2/3), so a single weak hit cannot
    outweigh two strong ones the way a best-score maximum would.
    """
    total = 0.0
    for gene in genes:
        call = calls.get(gene)
        if call is not None and _present(call, document.coverage_floor, document.identity_floor):
            total += _evidence(call)
    return total


def _best_gene_evidence(
    genes: tuple[str, ...], calls: Mapping[str, GeneCall], document: SerotypeDocumentV2
) -> float:
    """Best identity x coverage among the genes that clear the strict floors."""
    return max(
        (
            _evidence(calls[gene])
            for gene in genes
            if gene in calls
            and _present(calls[gene], document.coverage_floor, document.identity_floor)
        ),
        default=0.0,
    )


def _break_o_subfactor(
    serovars: tuple[str, ...] | list[str],
    calls: Mapping[str, GeneCall],
    document: SerotypeDocumentV2,
) -> tuple[str | None, str] | None:
    """Break an O:22/O:23 serovar tie with the dedicated sub-factor genes.

    Returns ``(winner, note)`` when the pair is recognised and the genes decide,
    ``(None, note)`` when the pair is recognised but the evidence is too thin or
    too close to call, and ``None`` when the tie does not span a known pair.
    """
    spec = document.o_subfactor
    if spec is None or len(serovars) < 2:
        return None
    pair = next((p for p in spec.pairs if set(p) == set(serovars)), None)
    if pair is None:
        return None
    o22 = _sum_gene_evidence(spec.o22_genes, calls, document)
    o23 = _sum_gene_evidence(spec.o23_genes, calls, document)
    loser = pair[1] if o22 > o23 else pair[0]
    winner = pair[0] if o22 > o23 else pair[1]
    gap = abs(o22 - o23)
    if not spec.o22_genes:
        # One-sided: only the O:23 sub-factor genes are curated, so their
        # presence proves O:23 and their absence leaves O:22 (a documented
        # limitation until a curated 13,22 reference supplies the O:22 side).
        if o23 <= 0.0:
            return (
                pair[0],
                f"{pair[0]} over {pair[1]}: no O:23 sub-factor gene cleared the"
                f" floors (one-sided O:23 marker, absence assumed O:22)",
            )
        return (
            pair[1],
            f"{pair[1]} over {pair[0]}: O:23 sub-factor genes {o23:.3f}"
            f" ({spec.note or 'dedicated O:23 markers'})",
        )
    if o22 <= 0.0 and o23 <= 0.0:
        return (
            None,
            f"{pair[0]}/{pair[1]} not separated: no O:22/O:23 sub-factor gene cleared the floors",
        )
    if gap < spec.min_gap:
        return (
            None,
            f"{pair[0]}/{pair[1]} not separated: O:22/O:23 gene evidence"
            f" {o22:.3f} vs {o23:.3f}, gap {gap:.3f} below {spec.min_gap:.3f}",
        )
    return (
        winner,
        f"{winner} over {loser}: O:22/O:23 sub-factor genes {o22:.3f} vs {o23:.3f}"
        f" ({spec.note or 'dedicated O:22/O:23 markers'})",
    )


def _variant_call(
    observed: tuple[str | None, str | None, str | None],
    calls: Mapping[str, GeneCall],
    document: SerotypeDocumentV2,
) -> tuple[str | None, str, float, tuple[str, float] | None] | None:
    """Name a formula whose serovar is decided by a biotype marker.

    ``1,4,[5],12:b:-`` has no Kauffmann-White name: the WHO table gives the
    same formula to Paratyphi B (classical, dt-) and its L(+)-tartrate
    variant (dt+), and the H2 phase is absent in both. The engine therefore
    consults the ``variant_checks`` block with the same allele scoring as
    :class:`SpecialCheck` (strictly higher, on markers that clear the
    floors). Returns None when no rule keys on the observed formula; a rule
    that matched but has no allele evidence returns ``(None, note, 0.0,
    None)`` so the caller can keep the honest formula and say why.
    """
    o, h1, h2 = observed
    for rule in document.variant_checks:
        if (rule.o, rule.h1, rule.h2) != (o, h1, h2):
            continue
        mine = _best_gene_evidence(rule.markers, calls, document)
        theirs = _best_gene_evidence(rule.versus, calls, document)
        if mine > 0.0 and mine > theirs:
            return rule.positive, rule.note_positive, mine, (rule.negative, theirs)
        if theirs > 0.0 and theirs > mine:
            return rule.negative, rule.note_negative, theirs, (rule.positive, mine)
        return None, rule.note_undetermined, 0.0, None
    return None


def _special_notes(
    phenotype: str, calls: Mapping[str, GeneCall], document: SerotypeDocumentV2
) -> tuple[str, ...]:
    """Post-decision serovar refinements (oafA, gntR/STM3356, sdf...), and the
    notes a row carries unconditionally."""
    out: list[str] = []
    for check in document.special_checks:
        if check.serovar not in ("*", phenotype):
            continue
        if not check.markers:
            # Nothing to test: the note belongs to the decided row itself.
            out.append(check.note)
            continue
        mine = _best_gene_evidence(check.markers, calls, document)
        if check.when == "absent":
            # A deletion: the note fires only when the marker is entirely below
            # the floors (a truncated assembly of a present gene still scores).
            if mine <= 0.0:
                out.append(check.note)
            continue
        if mine <= 0.0:
            continue
        theirs = _best_gene_evidence(check.versus, calls, document) if check.versus else 0.0
        if mine > theirs:
            out.append(check.note)
    return tuple(out)


def _class_exact_serovars(
    document: SerotypeDocumentV2,
    o_tokens: tuple[str, ...],
    h1: _FamilyCall,
    h2: _FamilyCall,
    *,
    subspecies: str = "enterica",
) -> tuple[str, ...]:
    """Rows for the observed formula read through each antigen's own class.

    A bracket spelling is the same antigen (`g,[s],t` == `g,s,t`), so the exact
    row lookup must try every class mate of the H-phase winner before falling
    back to the wide pass. That is what separates two cases which both look like
    a margin tie:

    * Gateshead — the winner `g,[s],t` has the exact row `g,s,t`, so the answer
      is read off the table and the wide pass (which also reaches `g,t` and `i`,
      both in SISTR's large `g`-family class) never runs;
    * Newport — the winner `e,n,x` has no row at all, so the wide pass must run
      to reach the `e,h` row the upstream tool reports.

    The O tokens are the caller's whole tie set (a genuine E1/E4 margin tie must
    keep both groups reachable); a discriminator-decided O group arrives already
    narrowed to one name.
    """
    if not o_tokens:
        return ()

    def names(family: Literal["o", "h1", "h2"], call: _FamilyCall) -> tuple[str, ...]:
        if call.name is None:
            return (FALLBACK_PHASE,)
        members = [call.name]
        for group in document.similarity_groups.get(family, ()):
            if call.name in group:
                members.extend(member for member in group if member not in members)
                break
        return tuple(members)

    h1_tokens = names("h1", h1)
    h2_tokens = names("h2", h2)
    found: list[str] = []
    for row in document.formulas:
        if row.subspecies != subspecies:
            continue
        if (
            row.o in o_tokens
            and row.h1 in h1_tokens
            and row.h2 in h2_tokens
            and row.serovar not in found
        ):
            found.append(row.serovar)
    return tuple(found)


_PHASE_PIECE = re.compile(r"\[[^\]]*\]|[^,\[\]]+")


def _phase_factors(phase: str) -> tuple[frozenset[str], frozenset[str]] | None:
    """``(required, optional)`` factors of a phase spelling; None for one this
    pass does not read — an absent phase, or a spelling with parentheses, whose
    meaning the table does not fix."""
    if phase == FALLBACK_PHASE or "(" in phase or ")" in phase:
        return None
    required: set[str] = set()
    optional: set[str] = set()
    for piece in _PHASE_PIECE.findall(phase):
        target = optional if piece.startswith("[") else required
        target.update(factor.strip() for factor in piece.strip("[]").split(",") if factor.strip())
    if not required and not optional:
        return None
    return frozenset(required), frozenset(optional)


def _same_factors(
    detected: tuple[frozenset[str], frozenset[str]], spelled: tuple[frozenset[str], frozenset[str]]
) -> bool:
    """Whether two phase spellings name the same factors once the bracketed
    (optional) ones are allowed on either side: every factor one of them
    requires, the other carries."""
    return detected[0] <= spelled[0] | spelled[1] and spelled[0] <= detected[0] | detected[1]


def _factor_serovars(
    document: SerotypeDocumentV2,
    o_tokens: tuple[str, ...],
    h1: _FamilyCall,
    h2: _FamilyCall,
    *,
    subspecies: str = "enterica",
) -> tuple[str, ...]:
    """Rows for the detected factors, the optional ones apart — declaration
    order.

    The Kauffmann-White table brackets a factor that may be absent, so a phase
    detected without it is still that antigen: ``g,m,s`` is Montevideo's
    ``g,m,[p],s``. The exact lookup misses the row (the spelling differs) and
    the class pass reaches it only through the whole ``g,m`` class, which also
    carries Rissen (``f,g``), Oranienburg (``m,t``) and the rest as
    cross-reacting relatives. Between the two sits this pass, and a row is the
    same antigen only if it carries every detected factor. An absent phase is
    matched to the ``-`` row alone; its aliases stay with the class pass.
    """

    def detected_is(detected: str | None, spelled: str) -> bool:
        if detected is None:
            return spelled == FALLBACK_PHASE
        factors, row = _phase_factors(detected), _phase_factors(spelled)
        return factors is not None and row is not None and _same_factors(factors, row)

    if not o_tokens or h1.name is None or _phase_factors(h1.name) is None:
        return ()
    if h2.name is not None and _phase_factors(h2.name) is None:
        return ()
    found: list[str] = []
    for row in document.formulas:
        if row.subspecies != subspecies or row.o not in o_tokens or row.serovar in found:
            continue
        if detected_is(h1.name, row.h1) and detected_is(h2.name, row.h2):
            found.append(row.serovar)
    return tuple(found)


def _with_demoted(call: _FamilyCall, extra: tuple[str, ...]) -> _FamilyCall:
    """Keep a phase-demoted antigen visible as a candidate while the family's
    own locus is weak.

    The phase assignment is solid, but the family's own locus is weak: this is
    where erasing the demoted name loses the serovar (Braenderup's `e,h`
    references fit its fljB locus better than its own fliC, at 0.86). A family
    the phase floor already marked absent (a monophasic genome) is left alone:
    resurrecting the demoted name would invent a second phase.
    """
    if call.name is None or not extra or call.score >= DEMOTED_SCORE_FLOOR:
        return call
    merged = tuple(dict.fromkeys((*call.ties, *extra)))
    return replace(call, ties=merged, ambiguous=len(merged) > 1)


def _evaluate_v2(calls: Mapping[str, GeneCall], document: SerotypeDocumentV2) -> SchemeCall:
    """Ranked antigen families, then the formula table."""
    control = _control_present(calls, document)
    calls, demoted = _separate_phases(calls, document)
    families = {family.key: family for family in document.antigens}
    empty = _FamilyCall(name=None, score=0.0, genes=(), perfect=False, ambiguous=False)
    resolved: dict[str, _FamilyCall] = {
        family.key: (
            _family_call_o(family, calls, document)
            if family.key == "o"
            else _family_call(family, calls, document)
        )
        for family in document.antigens
    }
    for family_key, extra in demoted.items():
        call = resolved.get(family_key)
        if call is not None:
            resolved[family_key] = _with_demoted(call, extra)
    o = resolved.get("o", empty)
    o_before = o
    discriminator = _discriminate_o(o, calls, document)
    if discriminator is not None:
        # The marker's verdict replaces the family call everywhere downstream
        # (notes, lookup), not just the local binding — otherwise the per-family
        # note could still name the antigen the marker overruled.
        o = discriminator.family
        resolved["o"] = o
    # A discriminator that actually narrowed the tie makes the O group exact: the
    # lookup must not widen it back to its similarity class (A/D1/D2 share one).
    o_exact = o.ties != o_before.ties
    h1 = resolved.get("h1", empty)
    h2 = resolved.get("h2", empty)
    # An identical antigen in both phases is a cross-reaction, not a serovar.
    duplicate: _FamilyCall | None = None
    if h1.name is not None and h1.name == h2.name:
        duplicate = h2 if h1.score >= h2.score else h1
    h1, h2, phase_note, phase_tie, phase_drop = _drop_duplicate_phase(h1, h2)
    if phase_drop is not None:
        # The duplicate was the WINNER, not the only evidence: re-call that phase
        # without it so the runner-up — the phase's real antigen — is named. A
        # cross-reacting `l,v` on the `fliC` locus otherwise blanked a genuine
        # `fljB` 1,7 and turned `9,12:l,v:1,7` into `9,12:l,v:-` (real genome).
        dropped_key, dropped_name = phase_drop
        family = families.get(dropped_key)
        if family is not None:
            rec_call = _family_call(family, calls, document, exclude=frozenset({dropped_name}))
            # A runner-up on the cross-reaction's OWN physical gene is another
            # reading of that gene, not independent phase evidence (a monophasic
            # genome's `fliC` locus scores in the H2 pool too). Unknown loci
            # cannot be disproved and fall back to the phase floor alone.
            independent = duplicate is None or not _same_locus(duplicate, rec_call)
            if rec_call.name is not None and independent:
                extra = tuple(name for name in demoted.get(dropped_key, ()) if name != dropped_name)
                rec_call = _with_demoted(rec_call, extra)
                phase_note = (
                    f"{phase_note}; {dropped_key.upper()} re-called as"
                    f" {rec_call.name} ({rec_call.score:.4f}) from the remaining alleles"
                )
                if dropped_key == "h1":
                    h1 = rec_call
                else:
                    h2 = rec_call
    if phase_note is not None:
        resolved["h1"], resolved["h2"] = h1, h2
    components = tuple(
        ScoreComponent(name=f"antigen:{gene}", score=call.score)
        for _, call in sorted(resolved.items())
        for gene in call.genes
    )
    # --- The confidence ladder (calibrated on the 100-genome corpus) ---------
    # `perfect` above asks for a 100 %-identity/100 %-coverage hit on every
    # antigen, which real assemblies almost never produce (measured: 8/100
    # genomes), so a ladder keyed on it labelled everything `low` and told a lab
    # nothing. The three signals below are the ones that actually separate a
    # trustworthy call from a lucky one, and they were measured rather than
    # guessed: on the corpus the resulting `high` tier is 23/100 genomes and
    # **100 % of them agree with both reference tools**.
    present_scores = [call.score for call in (o, h1, h2) if call.name is not None]
    weakest = min(present_scores) if present_scores else 0.0
    any_ambiguous = o.ambiguous or h1.ambiguous or h2.ambiguous or phase_tie
    # Whole, unambiguous evidence on every antigen is what `high` means; a
    # truncated locus or two names at the same score is named but not certain.
    all_full = all(call.full for call in (o, h1, h2) if call.name is not None)
    all_single = all(call.single_name for call in (o, h1, h2) if call.name is not None)

    def _confidence(*, widened: bool, shared: bool, evidence_only: bool = False) -> Confidence:
        """How much the evidence supports the name that was produced.

        ``high`` = a single-row formula read off the table, every family decided
        on whole-length evidence with one name, no class widening, and the
        weakest antigen at or above ``HIGH_SCORE_FLOOR`` (≈99 % identity at full
        coverage). ``medium`` covers every case where the name is real but
        something had to be resolved for it: a family tie broken by a
        discriminator, a one-to-many formula row (the name is declaration order),
        a widened token, truncated coverage, or softer identity. ``low`` is
        reserved for evidence that barely names anything.
        """
        if weakest < MEDIUM_SCORE_FLOOR:
            return "low"
        if evidence_only:
            return "medium"
        if (
            not any_ambiguous
            and all_full
            and all_single
            and not widened
            and not shared
            and weakest >= HIGH_SCORE_FLOOR
        ):
            return "high"
        return "medium"

    if not control:
        return SchemeCall(
            phenotype=document.fallback,
            score=0.0,
            confidence="low",
            notes=("control gene absent",),
        )
    subspecies = _detect_subspecies(calls)
    numeric_map = document.o_numeric.get(subspecies or "enterica") or document.o_numeric.get(
        "enterica", {}
    )
    numeric_o = numeric_map.get(o.name, o.name) if o.name is not None else None
    fallback_o = numeric_o or FALLBACK_PHASE
    formula = f"{fallback_o}:{h1.name or FALLBACK_PHASE}:{h2.name or FALLBACK_PHASE}"
    notes = [
        f"formula {formula}",
        *(
            f"{family_key.upper()}: {call.name or '-'}"
            + (
                f" via {call.genes[0]} ({call.identity_pct:.2f}% id, {call.coverage_pct:.2f}% cov)"
                if call.name is not None and call.genes
                else ""
            )
            + ("" if call.perfect else " (not a perfect match)")
            for family_key, call in sorted(resolved.items())
        ),
        # A near-tie the ranker did not collapse: the runner-up names stay
        # visible next to the definitive call, so a lab can audit the margin
        # (measured: `g,m` at 0.9993 against `g,q` at 0.9987 on an Enteritidis
        # genome, one SNP of difference inside the 0.01 margin). Names the
        # evidence could not separate at all report through the candidate list.
        *(
            f"{family_key.upper()} near-tie within {document.margin}: {', '.join(call.ties[1:])}"
            for family_key, call in sorted(resolved.items())
            if call.name is not None and len(call.ties) > 1 and len(call.equal_ties) == 1
        ),
    ]
    if discriminator is not None:
        notes.extend(discriminator.notes)
    if phase_note is not None:
        notes.append(phase_note)
    # The numeric O for a serogroup the WHO table pins to one formula: the bridge
    # to SeqSero2's notation (`P` is what it prints as `38`). Ambiguous serogroups
    # get no note — there is no single answer to print.
    numeric_group = _numeric_o(document, o.name)
    if numeric_group is not None:
        notes.append(f"O group {o.name} = O:{numeric_group}")

    def final_formula(phenotype: str | None, *, confirmed: bool) -> str:
        """The ``O:H1:H2`` to report, using the serovar's WHO O whenever a
        serovar is named.

        Once the engine commits to a name — whether by an exact single match
        or by naming priority among twins — the formula should reflect THAT
        serovar's O expression, not a group-level fallback. A report that
        reads "Newport" with the formula "6,8" (group level) is confusing;
        Newport is 6,8,20 and the formula should say so. For an ambiguous
        call (``phenotype is None``) the group-level numeric mapping is the
        honest answer, since no single serovar's O can be picked. The WHO
        row's own O string is used verbatim, brackets included
        (``4,[5],12``); ``oafA`` presence is only a note, never a rewrite
        of the bracket (gene presence does not prove the O:5 epitope is
        expressed).
        """
        o_text = fallback_o
        if phenotype is not None:
            o_text = document.serovar_o.get(phenotype, o_text)
        result = f"{o_text}:{h1.name or FALLBACK_PHASE}:{h2.name or FALLBACK_PHASE}"
        notes[0] = f"formula {result}"
        if "[5]" in o_text:
            oafa = calls.get("special_oafA")
            detected = oafa is not None and _present(
                oafa, document.coverage_floor, document.identity_floor
            )
            notes.append(
                "oafA detected: O:5 may be positive"
                if detected
                else "oafA not detected: O:5 likely negative"
            )
        return result

    observed = (o.name, h1.name or FALLBACK_PHASE, h2.name or FALLBACK_PHASE)
    if subspecies in (None, "enterica"):
        variant = _variant_call(observed, calls, document)
        if variant is not None:
            variant_name, variant_note, variant_score, variant_other = variant
            notes.append(variant_note)
            if variant_name is not None:
                final = final_formula(variant_name, confirmed=False)
                return SchemeCall(
                    phenotype=variant_name,
                    antigenic_formula=final,
                    score=round(variant_score, 4),
                    # A name resolved by a biotype marker, not read off the
                    # table: real evidence, resolved ambiguity (never "high").
                    confidence="medium",
                    components=components,
                    runner_up=(
                        PhenotypeScore(phenotype=variant_other[0], score=round(variant_other[1], 4))
                        if variant_other is not None
                        else None
                    ),
                    notes=tuple(notes),
                )
    score = max(o.score, h1.score, h2.score)
    if subspecies is not None and subspecies != "enterica":
        # Non-enterica subspecies are reported by their own formula rows (the
        # Kauffmann-White ``NUMERAL O:H1:H2`` names), looked up by the H phases
        # ONLY: the O-antigen references are enterica-specific and must not
        # resolve a non-enterica O group (a VI O:6,7 wzx is 100 % identical to
        # enterica O:11, which would flip the group to F).
        numeral = SUBSPECIES_NUMERAL[subspecies]
        candidates = _lookup_subspecies_serovar(document, subspecies, h1.name, h2.name)
        if len(candidates) != 1:
            # Several rows share the H phases: disambiguate by the resolved O
            # serogroup, which maps consistently for most non-enterica rows.
            candidates = _lookup_subspecies_serovar(document, subspecies, h1.name, h2.name, o.name)
        designation = candidates[0] if candidates else f"{numeral} {formula}"
        note = (
            f"subspecies {subspecies} ({numeral}) outside the enterica panel;"
            f" reported as {designation}"
        )
        return SchemeCall(
            phenotype=designation,
            antigenic_formula=formula,
            score=round(score, 4),
            confidence=_confidence(widened=False, shared=len(candidates) > 1, evidence_only=True),
            components=components,
            notes=(*notes, note),
        )
    o_names = tuple(
        entry.name for family in document.antigens if family.key == "o" for entry in family.entries
    )
    decided = len(o.equal_ties) <= 1 and len(h1.equal_ties) <= 1 and len(h2.equal_ties) <= 1
    exact_serovars = _exact_serovars(document, observed) if decided else []
    class_exact = False
    by_factors = False
    if not exact_serovars and decided:
        # No row spells the formula the way the panel does. Read it by its
        # factors first — a bracketed factor may be absent (Montevideo is
        # ``g,m,[p],s``, so ``g,m,s`` is that formula) — then through each
        # antigen's own class (a cross-reacting spelling is the same antigen),
        # and only widen over every tied name when even that finds nothing.
        o_tokens: tuple[str, ...] = (o.name,) if o_exact and o.name else o.ties
        exact_serovars = list(_factor_serovars(document, o_tokens, h1, h2))
        if exact_serovars:
            by_factors = True
            class_exact = True
        else:
            exact_serovars = list(_class_exact_serovars(document, o_tokens, h1, h2))
            class_exact = bool(exact_serovars)
    if exact_serovars:
        joint = _joint_report(document, tuple(exact_serovars), h2_absent=h2.name is None)
        if joint is not None:
            # Every name is real and none is THE serovar: the report carries
            # them all, with nothing singled out as a runner-up.
            report, joint_note = joint
            notes.append(joint_note)
            final = final_formula(report, confirmed=False)
            return SchemeCall(
                phenotype=report,
                antigenic_formula=final,
                score=round(score, 4),
                confidence=_confidence(widened=class_exact, shared=True),
                components=components,
                notes=tuple(notes),
            )
        # The table carries the observed formula: that row IS the call. The
        # widening pass exists for formulas it does not carry, and running it
        # here only imports sibling serovars the antigens never named.
        if len(exact_serovars) > 1 and class_exact:
            # Two DIFFERENT rows matched through the class: genuine ambiguity, not
            # one formula with two names, so no primary may be picked.
            notes.append(
                "formula matched several serovars on their factors, the optional ones apart"
                if by_factors
                else "formula matched several serovars after widening"
            )
            final = final_formula(None, confirmed=False)
            return SchemeCall(
                phenotype=None,
                antigenic_formula=final,
                score=round(score, 4),
                confidence="ambiguous",
                components=components,
                ambiguous=tuple(
                    PhenotypeScore(phenotype=serovar, score=round(score, 4))
                    for serovar in exact_serovars
                ),
                notes=tuple(notes),
            )
        if len(exact_serovars) > 1:
            chosen, rest, priority_note = _apply_naming_priority(
                document, tuple(exact_serovars), h2_absent=h2.name is None
            )
            if chosen is not None:
                notes.append(priority_note or "")
                notes.append(f"formula shared with {', '.join(rest)}")
                notes.extend(_special_notes(chosen, calls, document))
                final = final_formula(chosen, confirmed=False)
                return SchemeCall(
                    phenotype=chosen,
                    antigenic_formula=final,
                    score=round(score, 4),
                    confidence=_confidence(widened=class_exact, shared=True),
                    components=components,
                    runner_up=(
                        PhenotypeScore(phenotype=rest[0], score=round(score, 4)) if rest else None
                    ),
                    notes=tuple(notes),
                )
            broken = _break_o_subfactor(exact_serovars, calls, document)
            if broken is not None:
                winner, discriminator_note = broken
                if winner is not None:
                    notes.append(discriminator_note)
                    notes.extend(_special_notes(winner, calls, document))
                    final = final_formula(winner, confirmed=True)
                    return SchemeCall(
                        phenotype=winner,
                        antigenic_formula=final,
                        score=round(score, 4),
                        # A serovar-level tie broken by dedicated markers: real
                        # evidence, but a resolved ambiguity rather than a
                        # formula read off the table.
                        confidence=_confidence(widened=class_exact, shared=True),
                        components=components,
                        notes=tuple(notes),
                    )
                notes.append(discriminator_note)
            notes.append(f"formula shared with {', '.join(exact_serovars[1:])}")
        if class_exact:
            notes.append(
                "matched on its factors, the bracketed (optional) ones apart"
                if by_factors
                else "matched after widening the antigen names to their class"
            )
        merged_name, merge_note = _apply_naming_merge(
            document, exact_serovars[0], h2_absent=h2.name is None
        )
        if merge_note is not None:
            notes.append(merge_note)
        notes.extend(_special_notes(merged_name or exact_serovars[0], calls, document))
        confirmed = len(exact_serovars) == 1 and merge_note is None
        final = final_formula(merged_name or exact_serovars[0], confirmed=confirmed)
        return SchemeCall(
            phenotype=merged_name or exact_serovars[0],
            antigenic_formula=final,
            score=round(score, 4),
            confidence=_cap_confidence(
                _confidence(widened=class_exact, shared=len(exact_serovars) > 1),
                "medium" if merge_note is not None else "high",
            ),
            components=components,
            runner_up=(
                PhenotypeScore(phenotype=exact_serovars[1], score=round(score, 4))
                if len(exact_serovars) > 1
                else None
            ),
            notes=tuple(notes),
        )
    if not decided:
        # Some family has two antigens at identical evidence (`g,m` against
        # `g,q` at 99.93 %/100 % on a real genome — every channel tied): no
        # mechanism chose, so the rows those names key are the candidates —
        # a tight set, never the margin siblings' rows or the class
        # cross-product the widening pass would import.
        tied_serovars = _formula_rows(
            document,
            o.equal_ties if o.name is not None else o_names,
            h1.equal_ties if h1.name is not None else (FALLBACK_PHASE,),
            h2.equal_ties if h2.name is not None else (FALLBACK_PHASE,),
        )
        if tied_serovars:
            notes.append(
                "antigens tied at identical evidence: "
                + "; ".join(
                    f"{family_key} {{{', '.join(call.equal_ties)}}}"
                    for family_key, call in sorted(resolved.items())
                    if len(call.equal_ties) > 1
                )
            )
            if len(tied_serovars) == 1:
                # Both tied names key the same row: the tie cannot change the
                # serovar, so the call stands (with the tie on record).
                final = final_formula(tied_serovars[0], confirmed=True)
                return SchemeCall(
                    phenotype=tied_serovars[0],
                    antigenic_formula=final,
                    score=round(score, 4),
                    confidence=_confidence(widened=False, shared=False),
                    components=components,
                    notes=tuple(notes),
                )
            final = final_formula(None, confirmed=False)
            return SchemeCall(
                phenotype=None,
                antigenic_formula=final,
                score=round(score, 4),
                confidence="ambiguous",
                components=components,
                ambiguous=tuple(
                    PhenotypeScore(phenotype=serovar, score=round(score, 4))
                    for serovar in tied_serovars
                ),
                notes=tuple(notes),
            )
    # Nothing to stand on: with neither the O antigen nor phase 1 read, the only
    # rows an absent phase 1 can reach are the non-motile ones (`-` in both phases,
    # Gallinarum), and a missing O group widens to every serogroup — so they would
    # match on what was *not* read. The widening is for genomes whose phases were
    # read (`-:i:1,2`); a genome with no antigen read stays unnamed.
    if o.name is None and h1.name is None:
        notes.append(
            "neither the O antigen nor phase 1 was read: no serovar is named on"
            " antigens that were not read"
        )
        final = final_formula(None, confirmed=False)
        return SchemeCall(
            phenotype=None,
            antigenic_formula=final,
            score=round(score, 4),
            confidence="low",
            components=components,
            notes=tuple(notes),
        )
    serovars = _lookup_formula(
        document,
        o.ties,
        h1.ties,
        h2.ties,
        o_names=o_names,
        alias_h2_absent=not h2.perfect,
        o_exact=o_exact,
    )
    if serovars:
        # The observed formula is not in the table: the name came from widening a
        # sibling's class (a cross-labelled reference) or from another reference
        # covering the phase, which is weaker evidence than reading the formula.
        notes.append("matched after widening the antigen names to their class")
    if len(serovars) == 1:
        # The widened pass found exactly one row: a name, but evidence weaker
        # than reading the formula off the table (hence never `high`).
        merged_name, merge_note = _apply_naming_merge(
            document, serovars[0], h2_absent=h2.name is None
        )
        if merge_note is not None:
            notes.append(merge_note)
        notes.extend(_special_notes(merged_name or serovars[0], calls, document))
        final = final_formula(merged_name or serovars[0], confirmed=merge_note is None)
        return SchemeCall(
            phenotype=merged_name or serovars[0],
            antigenic_formula=final,
            score=round(score, 4),
            confidence=_cap_confidence(
                _confidence(widened=True, shared=False),
                "medium" if merge_note is not None else "high",
            ),
            components=components,
            notes=tuple(notes),
        )
    if len(serovars) > 1:
        chosen, rest, priority_note = _apply_naming_priority(
            document, serovars, h2_absent=h2.name is None
        )
        if chosen is not None:
            notes.append(priority_note or "")
            notes.extend(_special_notes(chosen, calls, document))
            final = final_formula(chosen, confirmed=False)
            return SchemeCall(
                phenotype=chosen,
                antigenic_formula=final,
                score=round(score, 4),
                confidence=_confidence(widened=True, shared=True),
                components=components,
                runner_up=(
                    PhenotypeScore(phenotype=rest[0], score=round(score, 4)) if rest else None
                ),
                notes=tuple(notes),
            )
        broken = _break_o_subfactor(serovars, calls, document)
        if broken is not None:
            winner, discriminator_note = broken
            if winner is not None:
                notes.append(discriminator_note)
                notes.extend(_special_notes(winner, calls, document))
                final = final_formula(winner, confirmed=True)
                return SchemeCall(
                    phenotype=winner,
                    antigenic_formula=final,
                    score=round(score, 4),
                    confidence=_confidence(widened=True, shared=True),
                    components=components,
                    notes=tuple(notes),
                )
            notes.append(discriminator_note)
        final = final_formula(None, confirmed=False)
        return SchemeCall(
            phenotype=None,
            antigenic_formula=final,
            score=round(score, 4),
            confidence="ambiguous",
            components=components,
            ambiguous=tuple(
                PhenotypeScore(phenotype=serovar, score=round(score, 4)) for serovar in serovars
            ),
            notes=(*notes, "formula matched several serovars after widening"),
        )
    if o.name is None:
        final = final_formula(None, confirmed=False)
        return SchemeCall(
            phenotype=document.unresolved,
            antigenic_formula=final,
            score=0.0,
            confidence="low",
            components=components,
            notes=tuple(notes),
        )
    final = final_formula(None, confirmed=False)
    return SchemeCall(
        phenotype=document.partial.format(formula=final),
        antigenic_formula=final,
        score=round(max(o.score, h1.score, h2.score), 4),
        confidence="low",
        components=components,
        notes=tuple(notes),
    )


def evaluate_serotype(calls: Mapping[str, GeneCall], document: AnySerotypeDocument) -> SchemeCall:
    """One serotype profile decision, for either document shape.

    A ``gspec.serotype/2`` panel that declares ``neighbours`` rules is
    evaluated through :mod:`gspec.typing.neighbours`: the mash neighbours a
    screen recorded (``mash__<label>`` rows) may cut the antigen evidence and
    supply an unread O group. Without the rules, or for a table without such
    rows, the evaluation is the plain one.
    """
    if isinstance(document, SerotypeDocumentV2):
        if document.neighbours is not None:
            from gspec.typing.neighbours import evaluate_with_neighbours

            return evaluate_with_neighbours(calls, document, _evaluate_v2)
        return _evaluate_v2(calls, document)
    return _evaluate_v1(calls, document)


def _evaluate_v1(calls: Mapping[str, GeneCall], document: SerotypeDocument) -> SchemeCall:
    """One ordered marker-set decision, surfacing every matching rule.

    A rule whose ``control_exempt`` is set can still fire when the scheme
    control gene is absent (the ShigaTyper S. boydii 13 precedent). Multiple
    distinct phenotypes are an ambiguous call, never declaration-order luck.
    """
    control = _control_present(calls, document)
    matched: list[tuple[SerotypeRule, tuple[str, ...]]] = []
    for rule in document.rules:
        if not control and not rule.control_exempt:
            continue
        positive = _rule_matches(rule, calls)
        if positive is not None:
            matched.append((rule, positive))
    if matched and document.decision == "most_specific":
        matched = _most_specific(matched)
    if matched:
        phenotypes = {rule.phenotype for rule, _ in matched}
        positives = sorted({gene for _, genes in matched for gene in genes})
        components = tuple(ScoreComponent(name=f"marker:{gene}", score=1.0) for gene in positives)
        if len(phenotypes) == 1:
            rule, genes = matched[0]
            notes = list(rule.notes)
            notes.append("markers: " + ",".join(genes))
            if not control:
                notes.append("control gene absent; control_exempt rule used")
            return SchemeCall(
                phenotype=rule.phenotype,
                score=1.0,
                confidence="high",
                components=components,
                notes=tuple(notes),
            )
        candidates = tuple(
            PhenotypeScore(phenotype=phenotype, score=1.0) for phenotype in sorted(phenotypes)
        )
        return SchemeCall(
            phenotype=None,
            score=1.0,
            confidence="ambiguous",
            components=components,
            ambiguous=candidates,
            notes=(document.ambiguous, "candidates: " + ",".join(sorted(phenotypes))),
        )
    if not control:
        return SchemeCall(
            phenotype=document.fallback,
            score=0.0,
            confidence="low",
            notes=("control gene absent",),
        )
    return SchemeCall(
        phenotype=document.unresolved,
        score=0.0,
        confidence="low",
        notes=("no marker set matched",),
    )


__all__ = ["evaluate_serotype"]
