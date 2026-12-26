"""Serotype profile documents: the marker-set profile and the formula table.

Two shapes, one contract file (``serotype.json``):

- ``gspec.serotype/1`` — an ordered marker-set profile with per-marker floors
  and ambiguity policy (``shi_sero``, ``sen_sero``).
- ``gspec.serotype/2`` — ranked antigen families plus a formula table, the
  shape a full Salmonella panel needs (tens of O groups, hundreds of H alleles,
  thousands of O:H1:H2 rows). See the block below.

Deliberately separate from ``gspec.typing``: a serotype call combines several
antigen markers and needs its own fallback and ambiguity policy, while the
rule-scheme engine answers "which rule wins" over one gene table.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
from typing import Any, Literal, cast

from pydantic import BaseModel, ConfigDict, Field, model_validator

from gspec.errors import DatabaseError
from gspec.jsonio import read_json

SEROTYPE_FILENAME = "serotype.json"
#: The three antigen families of a ``gspec.serotype/2`` document.
FamilyKey = Literal["o", "h1", "h2"]
#: What an absent phase resolves to, and what a formula row writes for a phase
#: it does not carry; the lookup treats the two as the same token.
FALLBACK_PHASE = "-"


def _check_serovar_names_zh(names: dict[str, str]) -> None:
    """The optional Chinese display names must be non-empty table-safe strings.

    These names are rendered into TSV/Markdown cells and JSON strings, so a tab
    or line break would corrupt the nine-column designation table.
    """
    for name_en, name_zh in names.items():
        if not name_en or not name_zh:
            raise ValueError("serovar_names_zh entries need non-empty English and Chinese names")
        if any(char in name_en or char in name_zh for char in "\t\r\n"):
            raise ValueError(f"serovar_names_zh entry {name_en!r} contains a tab or line break")


class SerotypeRule(BaseModel, frozen=True):
    """One ordered marker-set rule; every matched rule is surfaced.

    ``max_coverage`` is a per-marker ceiling (strictly below the value); it
    expresses the S. boydii 6 IS629-interrupted ``wbaM`` case without turning
    the whole rule into a low-coverage call.  ``min_alignment_start_pct`` and
    ``max_alignment_start_pct`` gate a marker's alignment start (0 = the 5'
    end is covered), separating a 5'-interrupted allele from a 3'-truncated
    assembly.  A rule that declares a start gate requires alignment evidence;
    reads tables carry none, so such rules do not match there.
    """

    phenotype: str
    requires: tuple[str, ...] = ()
    requires_any: tuple[str, ...] = ()
    excludes: tuple[str, ...] = ()
    max_coverage: dict[str, float] = Field(
        default_factory=dict,
        description="Per-marker coverage ceiling; the rule fails at or above this percentage.",
    )
    outranks: dict[str, tuple[str, ...]] = Field(
        default_factory=dict,
        description=(
            "Ranked allele gate: each named marker must be present AND score"
            " strictly higher (identity x coverage) than every listed"
            " competitor. This is how near-identical alleles are separated"
            " (O:2 vs O:9: the two tyr copies are 98.5-99.2% identical, so a"
            " presence floor cannot decide them)."
        ),
    )
    min_alignment_start_pct: dict[str, float] = Field(
        default_factory=dict,
        description=(
            "Per-marker minimum alignment start as percent of marker length"
            " (0 = the 5' end is covered)."
        ),
    )
    max_alignment_start_pct: dict[str, float] = Field(
        default_factory=dict,
        description=(
            "Per-marker maximum alignment start as percent of marker length"
            " (0 = the 5' end is covered)."
        ),
    )
    coverage_floor: float = Field(default=50.0, ge=0.0, le=100.0)
    identity_floor: float = Field(default=80.0, ge=0.0, le=100.0)
    control_exempt: bool = False
    notes: tuple[str, ...] = ()

    @model_validator(mode="after")
    def _has_positive_marker(self) -> SerotypeRule:
        if not (self.requires or self.requires_any):
            raise ValueError("serotype rule needs requires or requires_any")
        if set(self.requires) & set(self.requires_any):
            raise ValueError("requires and requires_any overlap")
        if set(self.requires) & set(self.excludes):
            raise ValueError("requires and excludes overlap")
        if set(self.requires_any) & set(self.excludes):
            raise ValueError("requires_any and excludes overlap")
        positives = {*self.requires, *self.requires_any}
        for name, gates in (
            ("max_coverage", self.max_coverage),
            ("min_alignment_start_pct", self.min_alignment_start_pct),
            ("max_alignment_start_pct", self.max_alignment_start_pct),
        ):
            for gene, value in gates.items():
                if gene not in positives:
                    raise ValueError(f"{name} gene {gene!r} is not a positive marker")
                if not 0.0 <= value <= 100.0:
                    raise ValueError(f"{name}[{gene!r}] must be a percentage, got {value}")
        for gene, competitors in self.outranks.items():
            if gene not in positives:
                raise ValueError(f"outranks gene {gene!r} is not a positive marker")
            if gene in competitors:
                raise ValueError(f"outranks[{gene!r}] names itself as a competitor")
            if len(set(competitors)) != len(competitors):
                raise ValueError(f"outranks[{gene!r}] lists a competitor twice")
        return self


class SerotypeDocument(BaseModel, frozen=True):
    """gspec.serotype/1 — one database's ordered serotype rules."""

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.serotype/1"] = Field(default="gspec.serotype/1", alias="schema")
    name: str
    control_gene: str | None = None
    control_coverage_floor: float = Field(default=50.0, ge=0.0, le=100.0)
    control_identity_floor: float = Field(default=80.0, ge=0.0, le=100.0)
    fallback: str = "Not Shigella/EIEC"
    ambiguous: str = "No prediction (multiple marker sets)"
    unresolved: str = "Shigella spp. (unresolved)"
    #: How several matching rules are resolved. ``ambiguous`` (the default)
    #: reports the ambiguity — a marker set that matches two phenotypes is never
    #: decided by declaration order. ``most_specific`` drops any match whose
    #: positive markers are a strict subset of another match, so a full
    #: antigenic-formula rule beats the generic "O group only, H undetermined"
    #: rule beneath it; incomparable matches stay ambiguous.
    decision: Literal["ambiguous", "most_specific"] = "ambiguous"
    rules: tuple[SerotypeRule, ...]
    #: English serovar name -> Simplified Chinese display name (``--serovar-lang zh``).
    #: Additive and optional; names absent from the table stay in English.
    serovar_names_zh: dict[str, str] = Field(default_factory=dict)

    @model_validator(mode="after")
    def _serovar_names_zh_table_safe(self) -> SerotypeDocument:
        _check_serovar_names_zh(self.serovar_names_zh)
        return self


# ---------------------------------------------------------------------------
# gspec.serotype/2 — antigen families + the antigenic-formula table.
#
# The /1 marker-set profile scales to panels of tens of rules. A full
# Salmonella panel is a different shape: ~46 O groups, ~300 H alleles and a
# reference table of >2,000 O:H1:H2 formulas, which cannot be written as one
# rule per serovar. /2 models that shape directly: each antigen family is a
# RANKED list of allele references (the allele that scores highest wins — the
# SeqSero2/SISTR "top hit" step), and the resulting formula is looked up in a
# table. The control-gene gate and the floors are the same as /1.
# ---------------------------------------------------------------------------


class AntigenEntry(BaseModel, frozen=True):
    """One named antigen variant and the reference sequences that prove it.

    ``genes`` holds one or more marker ids; the entry's score is the best
    (identity x coverage) among them that clears the document floors, so a
    variant covered by several reference alleles needs one entry, not several.
    """

    name: str = Field(min_length=1)
    genes: tuple[str, ...] = Field(min_length=1)
    #: The physical locus this antigen's alleles come from (``wzx``/``wzy`` for
    #: the O family, ``fliC``/``fljB`` for the H families). The O family is the
    #: one place two loci share one serogroup name, so the engine ranks them
    #: separately and reconciles them the way SISTR does.
    locus: Literal["wzx", "wzy", "fliC", "fljB"] | None = None

    @model_validator(mode="after")
    def _no_duplicate_genes(self) -> AntigenEntry:
        if len(set(self.genes)) != len(self.genes):
            raise ValueError(f"antigen {self.name!r} lists a gene twice")
        return self


class AntigenFamily(BaseModel, frozen=True):
    """One ranked antigen family (``o``, ``h1``, ``h2``)."""

    key: Literal["o", "h1", "h2"]
    entries: tuple[AntigenEntry, ...] = Field(min_length=1)

    @model_validator(mode="after")
    def _unique_names(self) -> AntigenFamily:
        keys = [(entry.name, entry.locus) for entry in self.entries]
        if len(set(keys)) != len(keys):
            raise ValueError(f"family {self.key!r} declares an antigen name+locus twice")
        return self


class SerotypeFormula(BaseModel, frozen=True):
    """One row of the antigenic-formula table: O:H1:H2 -> serovar.

    ``"-"`` marks a phase the formula does not carry (monophasic serovars) and
    is also what a genome without that phase resolves to, so the lookup treats
    the two as the same token.
    """

    o: str
    h1: str
    h2: str
    serovar: str = Field(min_length=1)
    #: The subspecies this formula row belongs to. Enterica rows are the
    #: serotyping panel; the other five subspecies' rows key the non-enterica
    #: ``NUMERAL O:H1:H2`` lookup, which is by (subspecies, H1, H2) because the
    #: O-antigen references are enterica-specific and must not resolve a
    #: non-enterica O group.
    subspecies: str = "enterica"
    #: The families whose token in this row has no reference sequence in the
    #: panel, directly or through a similarity class, so that no genome can
    #: ever resolve it: the row can never be called. It is still kept — its
    #: name stays known to everything that reads the table (labels, aliases,
    #: the ``serovar_o`` backfill) and the gap stays visible instead of
    #: vanishing at conversion. Empty for a callable row. The document checks
    #: that the mark is true (see :func:`token_has_reference`); a lookup never
    #: reaches such a row because an unresolvable token is never read.
    unreachable: tuple[FamilyKey, ...] = ()

    @model_validator(mode="after")
    def _unreachable_in_family_order(self) -> SerotypeFormula:
        keys: tuple[FamilyKey, ...] = ("o", "h1", "h2")
        expected = tuple(family for family in keys if family in self.unreachable)
        if self.unreachable != expected:
            raise ValueError(
                f"formula {self.serovar!r}: unreachable must list o, h1, h2 in"
                " that order, each at most once"
            )
        return self


def token_has_reference(document: SerotypeDocumentV2, family: FamilyKey, token: str) -> bool:
    """Whether a genome can ever resolve ``token`` in ``family`` of ``document``.

    True when the token is a declared antigen of the family, or sits in a
    similarity class with a declared member (the lookup's widening can then
    reach it). ``"-"`` is always resolvable: it is what an absent phase reads
    as. False means no reference sequence exists for the token anywhere in the
    panel — the antigen cannot be read, and a formula row that needs it cannot
    be called.
    """
    if token == FALLBACK_PHASE:
        return True
    for antigen_family in document.antigens:
        if antigen_family.key != family:
            continue
        declared = {entry.name for entry in antigen_family.entries}
        if token in declared:
            return True
        for group in document.similarity_groups.get(family, ()):
            if token in group and any(member in declared for member in group):
                return True
    return False


def unreachable_families(
    document: SerotypeDocumentV2, row: SerotypeFormula
) -> tuple[FamilyKey, ...]:
    """The families of ``row`` whose token no genome can resolve, in family order."""
    keys: tuple[FamilyKey, ...] = ("o", "h1", "h2")
    return tuple(
        family for family in keys if not token_has_reference(document, family, getattr(row, family))
    )


class ODiscriminator(BaseModel, frozen=True):
    """A SNP-level tie-breaker between serogroups whose references cannot
    separate them (``gspec.serotype/2``).

    Some serogroups cannot be separated by their antigen references at all: A
    (O:2) and D1 (O:9) share the rfb cluster and differ only in `rfbS`, whose
    alleles are 99.3 % identical over the gene (a single SNP in the 5' 609 bp
    SeqSero2 uses). D1 (O:9) and D2 (O:9,46) are the same story on `wbaV`:
    seven SNPs over 1002 bp, and neither has a `wzy` reference to break it.
    Such a marker only speaks when the gap is decisive, so the document carries
    the floor and the engine stays with the ambiguity below it.
    """

    #: A short label for the notes (``A/D1 rfbS``, ``D1/D2 wbaV``).
    name: str = ""
    #: O-family antigen name -> the gene ids that support it. Several alleles per
    #: group are allowed (a group's own diversity can rival the between-group
    #: gap: Typhi's `wbaV` is 8 SNPs from Enteritidis' while D1 vs D2 is 7), and
    #: the group scores by the BEST of its alleles.
    favours: dict[str, tuple[str, ...]]
    #: Minimum identity gap, in percentage points, between the two markers.
    min_gap_pct: float = Field(default=0.5, ge=0.0, le=100.0)
    #: Both markers must be present at least this well for the gap to mean anything.
    min_coverage: float = Field(default=60.0, ge=0.0, le=100.0)
    note: str = ""

    @model_validator(mode="before")
    @classmethod
    def _one_gene_per_group_is_a_tuple(cls, data: Any) -> Any:
        """Accept the single-gene spelling (``{"D1": "o_disc_D1"}``) too: a
        one-allele group is the common case and hand-written panels use it."""
        if not isinstance(data, dict):
            return data
        payload: dict[str, Any] = dict(cast("dict[str, Any]", data))
        raw = payload.get("favours")
        if not isinstance(raw, dict):
            return payload
        raw_favours: dict[str, object] = dict(cast("dict[str, object]", raw))
        grouped: dict[str, tuple[str, ...]] = {}
        for group, genes in raw_favours.items():
            if isinstance(genes, str):
                alleles: tuple[str, ...] = (genes,)
            else:
                alleles = tuple(str(gene) for gene in cast("Iterable[object]", genes))
            grouped[str(group)] = alleles
        payload["favours"] = grouped
        return payload


class OSubfactor(BaseModel, frozen=True):
    """Serovar-level O:22 / O:23 tie-break (``gspec.serotype/2``).

    Serogroup G (O:13) references cannot separate factor 22 from factor 23 at
    all: the two wzx alleles differ by noise while the real sub-factor sits in
    dedicated genes, so a formula such as ``G:d:e,n,z15`` maps to two serovars
    (Diguel = O:22, Telelkebir = O:23). SeqSero2 resolves the pair by summing
    three O:22-specific and three O:23-specific gene scores; this block carries
    that comparison as data, so the engine only decides when one side wins.
    """

    #: Gene ids whose summed evidence proves the O:22 factor. May be empty
    #: when only the O:23 side has been curated; the engine then decides O:23
    #: by presence of the O:23 genes, O:22 by their absence.
    o22_genes: tuple[str, ...] = ()
    #: Gene ids whose summed evidence proves the O:23 factor.
    o23_genes: tuple[str, ...] = Field(min_length=1)
    #: ``(O:22 serovar, O:23 serovar)`` pairs sharing one formula row.
    pairs: tuple[tuple[str, str], ...] = Field(min_length=1)
    #: Minimum summed-score gap between the two sides for the pair to decide.
    min_gap: float = Field(default=0.5, ge=0.0)
    note: str = ""

    @model_validator(mode="after")
    def _no_overlap(self) -> OSubfactor:
        if set(self.o22_genes) & set(self.o23_genes):
            raise ValueError("o_subfactor: an O:22 gene also names an O:23 gene")
        return self


class SpecialCheck(BaseModel, frozen=True):
    """A post-decision marker that refines one already-decided serovar.

    The O5- (``oafA`` deletion) and d-tartrate (``gntR``/STM3356) variants of
    Typhimurium and Paratyphi B are not antigenic formulas — they are single
    genes a genome may carry or not. A check fires when its serovar was decided
    and, depending on ``when``, its marker either scores strictly higher than
    the competing marker or falls below the floors entirely (a deletion). It
    only annotates: it never changes the serovar.

    A check without markers has nothing to test: the note belongs to the row
    itself and rides with the call whenever that serovar is the answer. That is
    how an unnamed formula such as ``I 1,4,[5],12:r:-`` carries the name the
    literature uses for its strains.
    """

    #: Exact serovar name (or ``"*"`` for any) this check refines.
    serovar: str
    #: The marker(s) that trigger the note; the best score among them wins.
    #: Empty for a note that needs no evidence.
    markers: tuple[str, ...] = ()
    #: When declared, the note is suppressed if any of these outscore ``markers``
    #: (``when="present"`` only).
    versus: tuple[str, ...] = ()
    #: ``present`` fires when ``markers`` clear the floors and outscore ``versus``;
    #: ``absent`` fires when every marker falls below the floors (a deletion).
    when: Literal["present", "absent"] = "present"
    note: str = Field(min_length=1)

    @model_validator(mode="after")
    def _markers_back_the_condition(self) -> SpecialCheck:
        """``when`` and ``versus`` compare markers, and ``*`` needs one to speak."""
        if not self.markers and (self.when != "present" or self.versus or self.serovar == "*"):
            raise ValueError(
                "special check without markers must name its serovar and leave"
                " 'when' and 'versus' unset"
            )
        if self.when == "absent" and self.versus:
            raise ValueError("a special check with when='absent' cannot declare versus markers")
        return self


class VariantCheck(BaseModel, frozen=True):
    """A formula whose serovar is decided by a non-antigenic biotype marker.

    An antigenic formula is a chemical description, not always a name: the
    WHO table gives ``1,4,[5],12:b:-`` to two organisms that differ only in a
    biochemical reaction. The literature splits it on the ``gntR``/STM3356
    d-tartrate SNP: the dt+ allele is *Paratyphi B var. Java* (the
    L(+)-tartrate-fermenting variant), the dt- allele is the classical
    (typhoidal) *Paratyphi B*. No antigen test separates them — the H2 phase
    is simply absent in both — so a panel that answers from antigens alone
    can only report the formula.

    This block lets the engine name the call from the markers. It is applied
    BEFORE the formula lookup (the formula is the rule's key, not a row), so
    a panel can drop the unnamed placeholder row that would otherwise win by
    declaration order. ``versus`` holds the competing allele; the same
    "strictly higher" rule as :class:`SpecialCheck` applies, so equal or
    absent evidence leaves the call to the table (the formula string) rather
    than guessing.
    """

    #: The observed antigenic formula, keyed the way the panel spells it: a
    #: serogroup letter, the H1 antigen and the H2 antigen (``"-"`` for a
    #: phase the formula does not carry).
    o: str
    h1: str
    h2: str
    #: Serovar named when the ``markers`` allele wins, and when ``versus`` does.
    positive: str
    negative: str
    #: The allele markers (a per-allele probe or a SNP record), and the
    #: competing allele's markers.
    markers: tuple[str, ...] = Field(min_length=1)
    versus: tuple[str, ...] = Field(min_length=1)
    #: Notes appended when each side decides, and when neither does.
    note_positive: str = Field(min_length=1)
    note_negative: str = Field(min_length=1)
    note_undetermined: str = Field(min_length=1)


class NamingPriority(BaseModel, frozen=True):
    """Which of several serovars a one-to-many formula should report.

    Some antigenic formulas name 2-3 serovars and no antigen test in routine use
    splits them: `C2-C3:r:l,w` names Goldcoast and Brikama, and a reference
    laboratory's slide agglutination for exactly that formula returned
    "Goldcoast or Brikama". The choice between such twins is **nomenclature, not
    evidence** — WHO-2007 lists the common serovar first, and the reference tools
    hard-code the same preference (SeqSero2's ``rename_dict`` maps
    ``Hindmarsh → Bovismorbificans`` and ``Bardo → Newport``).

    Declaring the preference in the document, with its evidence, makes the
    behaviour auditable: the call no longer depends on which row happens to come
    first in the formula table.
    """

    #: The name to report.
    primary: str = Field(min_length=1)
    #: The twins it outranks; any of them may hold the tie.
    others: tuple[str, ...] = Field(min_length=1)
    #: ``primary`` reports the primary alone — the convention, as the WHO table
    #: lists the common serovar first. ``all`` reports every name of the
    #: formula, the primary first, joined with ``or``: for twins that no antigen
    #: separates and no convention should narrow (``9,12:l,v:1,5`` is Panama or
    #: Houston; ``6,7:c:1,5`` is Paratyphi C, Choleraesuis or Typhisuis until a
    #: biochemical test decides).
    report: Literal["primary", "all"] = "primary"
    #: Where the rule speaks. ``any``: the twins are one formula wherever they come
    #: up, so the twin's name is a rename and the primary is preferred in every tie
    #: (Hindmarsh → Bovismorbificans). ``h2_absent``: only for a formula matched
    #: without a phase 2 — a tie that comes from the table's "H2 may be missing" rows
    #: of serovars which a phase-2 read does separate (Corvallis `8,20:z4,z23:z6` and
    #: Chailey `6,8:z4,z23:e,n,z15`); a call that read the twin's own phase 2 is left
    #: alone.
    scope: Literal["any", "h2_absent"] = "any"
    #: The formula the rule is about, for the reader (not used for matching).
    formula: str = ""
    note: str = ""
    evidence: tuple[str, ...] = ()

    @model_validator(mode="after")
    def _primary_is_not_a_twin(self) -> NamingPriority:
        if self.primary in self.others:
            raise ValueError(f"naming rule names {self.primary!r} as its own twin")
        return self


class NeighbourRules(BaseModel, frozen=True):
    """How a genome's nearest reference genomes steer the call (``gspec.serotype/2``).

    A screen run with a sketch library writes the genome's mash neighbours into
    the table (``mash__<label>`` rows, :mod:`gspec.align.mash`). These rules say
    what the designation does with them — never name a serovar on its own: the
    antigens decide, the neighbours choose among what the antigens allow.
    Distances are mash distances. Every value was measured before it was
    chosen, on 12,530 RefSeq-labelled assemblies and the 4,169 fetched genomes
    whose label, SISTR and SeqSero2 agree (scripts/salmonella/README.md).

    Three uses, in the order they apply:

    - **a cut the neighbours forward.** The serovars of the ``candidates``
      nearest labels within ``max_distance`` name the antigens the panel is cut
      down to; the cut's call is taken when it names one of them and the whole
      panel did not settle on a name (unresolved, low, a bare formula), or when
      the whole panel named a serovar the neighbours did not forward and the
      nearest forwarded one is within ``strong_distance``. Measured: 43 calls
      wrong to right, 3 right to wrong;
    - **an O group the assembly lost.** When the O family read nothing, phase 1
      was read, and the neighbours within ``o_distance`` all carry one O group,
      that group is supplied and the formula looked up again; the call is
      capped at ``medium`` and says so. Measured: 222 genomes named, 219 with
      their label's O group; the three misses sat at distance 0.0065-0.0096;
    - **a tie the margin kept open.** An ambiguous whole-panel call is
      "unresolved" to the first rule, so the cut decides it when it names a
      forwarded serovar.
    """

    candidates: int = Field(default=5, ge=1)
    max_distance: float = Field(default=0.05, ge=0.0, le=1.0)
    strong_distance: float = Field(default=0.002, ge=0.0, le=1.0)
    o_distance: float = Field(default=0.005, ge=0.0, le=1.0)


class SerotypeDocumentV2(BaseModel, frozen=True):
    """gspec.serotype/2 — ranked antigen families plus the formula table."""

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.serotype/2"] = Field(default="gspec.serotype/2", alias="schema")
    name: str
    control_gene: str | None = None
    control_coverage_floor: float = Field(default=50.0, ge=0.0, le=100.0)
    control_identity_floor: float = Field(default=80.0, ge=0.0, le=100.0)
    #: A reference allele counts only when it clears both floors.
    identity_floor: float = Field(default=80.0, ge=0.0, le=100.0)
    coverage_floor: float = Field(default=60.0, ge=0.0, le=100.0)
    #: A SECOND, weaker acceptance rule for a locus the assembly failed to close.
    #: Antigen genes sit in repeat-rich regions (the rfb cluster especially), so
    #: short-read assemblies break them across contigs: a real D1 genome showed
    #: `wzx` at 99.85 % identity over only 52 % union coverage, which the
    #: coverage floor then discarded as absent. A near-identical partial hit is
    #: evidence of fragmentation, not of absence, so it is accepted here — it
    #: still scores below a full-length hit (the ranker multiplies identity by
    #: coverage) and can never be perfect. Set ``partial_coverage_floor`` to 0 to
    #: disable the second rule.
    partial_coverage_floor: float = Field(default=45.0, ge=0.0, le=100.0)
    partial_identity_floor: float = Field(default=95.0, ge=0.0, le=100.0)
    #: A phase family whose best hit scores below this (identity x coverage) is
    #: reported as absent rather than named. Monophasic serovars are common
    #: (`I 1,4,[5],12:i:-` is a fifth of the in-house corpus) and their genomes
    #: still carry weak `fljB` cross-reactions: on one of them a 0.69 `l,z13` hit
    #: turned a single-phase call into `B:i:l,z13`, and 11 unrelated serovars
    #: replaced the correct one. Presence floors are lower by design — this is the
    #: bar for NAMING a phase.
    phase_floor: float = Field(default=0.75, ge=0.0, le=1.0)
    #: Two antigen candidates closer than this (on identity x coverage) are
    #: ambiguous. It must sit below the measured gap between near-identical
    #: alleles (O:2 vs O:9 differ by 0.8-1.5 %): the calibration knob.
    margin: float = Field(default=0.01, ge=0.0, le=1.0)
    antigens: tuple[AntigenFamily, ...] = Field(min_length=1)
    formulas: tuple[SerotypeFormula, ...] = Field(min_length=1)
    #: Equivalent token classes per family, e.g. ``{"h1": [["z13,z28", "l,z13,[z28]"]]}``.
    #: The lookup is exact first; only when no row matches is a token widened to
    #: its class, which is how the upstream tools treat WKL bracket variants
    #: (SISTR's ``*_SIMILARITY_GROUPS``). Widening can match several serovars,
    #: which is reported as an ambiguous call, never a silent pick.
    similarity_groups: dict[Literal["o", "h1", "h2"], tuple[tuple[str, ...], ...]] = Field(
        default_factory=dict
    )
    #: SNP-level tie-breakers between serogroups whose references cannot
    #: separate them (see :class:`ODiscriminator`). Several pairs need one —
    #: A/D1 (`rfbS`) and D1/D2 (`wbaV`) — so this is a list, consulted in order.
    o_discriminator: ODiscriminator | None = None
    #: The same list shape as ``o_discriminator``, for panels with more than one
    #: discriminating pair. When both are present this one wins.
    o_discriminators: tuple[ODiscriminator, ...] = ()
    #: O:22/O:23 serovar-level tie-break (see :class:`OSubfactor`).
    o_subfactor: OSubfactor | None = None
    #: Post-decision serovar refinements (see :class:`SpecialCheck`).
    special_checks: tuple[SpecialCheck, ...] = ()
    #: Formulas whose serovar is decided by a biotype marker (see
    #: :class:`VariantCheck`), consulted before the formula-table lookup.
    variant_checks: tuple[VariantCheck, ...] = ()
    #: Nomenclature preferences for formulas that name several serovars (see
    #: :class:`NamingPriority`). Consulted only when the lookup leaves more than
    #: one name; it never overrides a single name.
    naming_priority: tuple[NamingPriority, ...] = ()
    #: How the mash neighbours a screen recorded steer the call (see
    #: :class:`NeighbourRules`). None: neighbour rows in a table are ignored.
    neighbours: NeighbourRules | None = None
    #: English serovar name -> Simplified Chinese display name (``--serovar-lang zh``).
    #: Additive and optional; names absent from the table stay in English.
    serovar_names_zh: dict[str, str] = Field(default_factory=dict)
    #: Subspecies -> serogroup letter -> numeric O antigen (for the
    #: non-enterica ``NUMERAL O:H1:H2`` rendering). A serogroup letter is not
    #: consistent across subspecies (enterica ``F`` is O:11, indica ``F`` is
    #: O:6,7), so the mapping is keyed by subspecies.
    o_numeric: dict[str, dict[str, str]] = Field(default_factory=dict)
    #: Serovar -> its Kauffmann-White O antigen formula, brackets included
    #: (``"4,[5],12"``, ``"1,4,[5],12,[27]"``). Read only when the evidence pins
    #: ONE serovar; an ambiguous call (or a naming-priority rename between twins
    #: whose O formulas differ) keeps the serogroup letter, because backfilling
    #: one twin's O would be a guess (Hindmarsh 8,20 vs Bovismorbificans 6,8,20).
    serovar_o: dict[str, str] = Field(default_factory=dict)
    fallback: str = "Not Salmonella"
    unresolved: str = "Salmonella subsp. enterica (no antigen set resolved)"
    partial: str = "Salmonella {formula} (serovar not in the formula table)"

    @model_validator(mode="after")
    def _families_are_unique(self) -> SerotypeDocumentV2:
        keys = [family.key for family in self.antigens]
        if len(set(keys)) != len(keys):
            raise ValueError("an antigen family is declared twice")
        return self

    @model_validator(mode="after")
    def _serovar_names_zh_table_safe(self) -> SerotypeDocumentV2:
        _check_serovar_names_zh(self.serovar_names_zh)
        return self

    @model_validator(mode="after")
    def _unreachable_marks_are_true(self) -> SerotypeDocumentV2:
        """A row marked ``unreachable`` must be exactly that.

        The mark says "this row can never be called"; if a reference for the
        token exists after all (one was added and the mark was left behind),
        the row would be called and the mark would be a lie. The reverse — an
        unresolvable row left unmarked — is not an error: a panel may simply
        not record it.
        """
        for index, row in enumerate(self.formulas):
            if not row.unreachable:
                continue
            actual = unreachable_families(self, row)
            if actual != row.unreachable:
                raise ValueError(
                    f"formula row {index} ({row.serovar!r}): marked unreachable"
                    f" {list(row.unreachable)}, but the families without a reference"
                    f" are {list(actual)}"
                )
        return self


class _SchemaTag(BaseModel, frozen=True):
    """The ``schema`` tag alone, for loader dispatch (extra keys ignored)."""

    model_config = ConfigDict(populate_by_name=True, extra="ignore")

    schema_name: str | None = Field(default=None, alias="schema")


AnySerotypeDocument = SerotypeDocument | SerotypeDocumentV2


def serotype_schema_of(path: Path) -> str:
    """The serotype document's schema tag (``/1`` or ``/2``); unknown tags are
    a typed SEROTYPE_MALFORMED error, matching :func:`read_serotype_document`."""
    tag = read_json(_SchemaTag, path, code="SEROTYPE_MALFORMED", noun="serotype profile")
    if tag.schema_name == "gspec.serotype/2":
        return "gspec.serotype/2"
    if tag.schema_name in (None, "gspec.serotype/1"):
        return "gspec.serotype/1"
    raise DatabaseError(
        f"unsupported serotype schema tag: {tag.schema_name!r}",
        code="SEROTYPE_MALFORMED",
        context={"file": str(path), "schema": str(tag.schema_name)},
    )


def read_serotype_document(path: Path) -> AnySerotypeDocument:
    """Read a serotype profile, dispatching on its schema tag.

    ``gspec.serotype/1`` is the marker-set profile; ``/2`` is the ranked-antigen
    + formula-table shape. An unknown tag is a typed database error, never a
    silent fallback to the older shape.
    """
    schema = serotype_schema_of(path)
    model = SerotypeDocumentV2 if schema == "gspec.serotype/2" else SerotypeDocument
    return read_json(model, path, code="SEROTYPE_MALFORMED", noun="serotype profile")


def load_serotype(db_dir: Path) -> AnySerotypeDocument | None:
    """The optional serotype profile next to a gene database."""
    path = db_dir / SEROTYPE_FILENAME
    return read_serotype_document(path) if path.is_file() else None


def o_discriminator_specs(document: SerotypeDocumentV2) -> tuple[ODiscriminator, ...]:
    """The document's O discriminators, new list shape first, legacy singleton
    second. A panel with both keeps the list (the legacy field is a compatibility
    alias for the single-pair case)."""
    if document.o_discriminators:
        return document.o_discriminators
    if document.o_discriminator is not None:
        return (document.o_discriminator,)
    return ()


def validate_serotype_references(document: AnySerotypeDocument, gene_ids: frozenset[str]) -> None:
    """Every marker a rule or antigen family references must exist."""
    if isinstance(document, SerotypeDocumentV2):
        serovar_names = {row.serovar for row in document.formulas}
        if document.control_gene is not None and document.control_gene not in gene_ids:
            raise DatabaseError(
                f"serotype document control gene {document.control_gene!r} is not a known gene",
                code="SEROTYPE_UNKNOWN_GENE",
                context={"gene": document.control_gene, "role": "control"},
            )
        for family in document.antigens:
            for entry in family.entries:
                for gene in entry.genes:
                    if gene not in gene_ids:
                        raise DatabaseError(
                            f"antigen {family.key}:{entry.name!r} references unknown marker"
                            f" {gene!r}",
                            code="SEROTYPE_UNKNOWN_GENE",
                            context={"family": family.key, "antigen": entry.name, "gene": gene},
                        )
        if document.o_subfactor is not None:
            for gene in (*document.o_subfactor.o22_genes, *document.o_subfactor.o23_genes):
                if gene not in gene_ids:
                    raise DatabaseError(
                        f"o_subfactor references unknown marker {gene!r}",
                        code="SEROTYPE_UNKNOWN_GENE",
                        context={"gene": gene},
                    )
        declared_o = {
            entry.name
            for family in document.antigens
            if family.key == "o"
            for entry in family.entries
        }
        if document.o_subfactor is not None:
            for pair in document.o_subfactor.pairs:
                for serovar in pair:
                    if serovar not in serovar_names:
                        raise DatabaseError(
                            f"o_subfactor pair names unknown serovar {serovar!r}",
                            code="SEROTYPE_UNKNOWN_SEROVAR",
                            context={"serovar": serovar},
                        )
        for spec in o_discriminator_specs(document):
            for group, genes in spec.favours.items():
                if group not in declared_o:
                    raise DatabaseError(
                        f"o_discriminator {spec.name or ''!r} favours unknown O antigen {group!r}",
                        code="SEROTYPE_MALFORMED",
                        context={"antigen": group, "discriminator": spec.name},
                    )
                for gene in genes:
                    if gene not in gene_ids:
                        raise DatabaseError(
                            f"o_discriminator {spec.name or ''!r} references unknown marker"
                            f" {gene!r}",
                            code="SEROTYPE_UNKNOWN_GENE",
                            context={"gene": gene},
                        )
        for rule in document.naming_priority:
            for name in (rule.primary, *rule.others):
                if name not in serovar_names:
                    raise DatabaseError(
                        f"naming priority names unknown serovar {name!r}",
                        code="SEROTYPE_UNKNOWN_SEROVAR",
                        context={"serovar": name, "primary": rule.primary},
                    )
        for check in document.special_checks:
            if check.serovar != "*" and check.serovar not in serovar_names:
                # A name that is not a row of the table would never fire, and the
                # note would vanish in silence (with or without marker genes).
                raise DatabaseError(
                    f"special check names unknown serovar {check.serovar!r}",
                    code="SEROTYPE_UNKNOWN_SEROVAR",
                    context={"serovar": check.serovar},
                )
            for gene in (*check.markers, *check.versus):
                if gene not in gene_ids:
                    raise DatabaseError(
                        f"special check {check.serovar!r} references unknown marker {gene!r}",
                        code="SEROTYPE_UNKNOWN_GENE",
                        context={"serovar": check.serovar, "gene": gene},
                    )
        for variant in document.variant_checks:
            for name in (variant.positive, variant.negative):
                if name not in serovar_names:
                    raise DatabaseError(
                        f"variant check names unknown serovar {name!r}",
                        code="SEROTYPE_UNKNOWN_SEROVAR",
                        context={"serovar": name},
                    )
            for gene in (*variant.markers, *variant.versus):
                if gene not in gene_ids:
                    raise DatabaseError(
                        f"variant check {variant.positive!r}/{variant.negative!r}"
                        f" references unknown marker {gene!r}",
                        code="SEROTYPE_UNKNOWN_GENE",
                        context={"serovar": variant.positive, "gene": gene},
                    )
        return
    if document.control_gene is not None and document.control_gene not in gene_ids:
        raise DatabaseError(
            f"serotype document control gene {document.control_gene!r} is not a known gene",
            code="SEROTYPE_UNKNOWN_GENE",
            context={"gene": document.control_gene, "role": "control"},
        )
    for rule in document.rules:
        for gene in (
            *rule.requires,
            *rule.requires_any,
            *rule.excludes,
            *rule.max_coverage,
            *rule.min_alignment_start_pct,
            *rule.max_alignment_start_pct,
            *rule.outranks,
            *(c for v in rule.outranks.values() for c in v),
        ):
            if gene not in gene_ids:
                raise DatabaseError(
                    f"serotype rule {rule.phenotype!r} references unknown marker {gene!r}",
                    code="SEROTYPE_UNKNOWN_GENE",
                    context={"phenotype": rule.phenotype, "gene": gene},
                )


__all__ = [
    "SEROTYPE_FILENAME",
    "ODiscriminator",
    "OSubfactor",
    "SerotypeDocument",
    "SerotypeRule",
    "SpecialCheck",
    "VariantCheck",
    "load_serotype",
    "o_discriminator_specs",
    "read_serotype_document",
    "serotype_schema_of",
    "validate_serotype_references",
]
