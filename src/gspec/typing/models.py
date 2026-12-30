"""gspec.typing — the declarative scoring schema of a typed database.

A typing document is a DATABASE-SIDE artifact (``typing.json`` inside a db
directory, installed via ``gspec db build --typing``): it declares how hits
against the database map to phenotype calls. This module owns the document
container and its validation (readers, reference checks, the cluster
contract discriminator); the RULE models live in gspec.typing.rules, the
evaluation RESULT models in gspec.typing.results, the arithmetic in
gspec.typing.engine (cluster path) and gspec.typing.gene (gene path).

Two document versions parse:

- ``gspec.typing/2`` — named multi-scheme: ``schemes`` is a list of
  :class:`TypingScheme` (``name``/``rules``/``cutoff``/``ambiguity_margin``/
  ``fallback``); the gene path evaluates EVERY scheme and keys the report's
  phenotype calls by name. Scheme names are ``[a-z0-9_]+`` and unique within
  the document.
- ``gspec.typing/3`` — the same container plus the optional gene-path
  extensions declared on :class:`TypingScheme`/rules.

Rule model kinds (discriminated by ``model``, defined in gspec.typing.rules):

- ``weighted_genes`` — gene-presence score: positive/negative gene weight
  maps, an identity floor a gene must clear to count, and an any-of gene set
  the locus must match at least once.
- ``exact_set`` — deterministic boolean gene-set match for marker tables.
- ``cluster_match`` — locus-level component score: weighted coverage,
  identity, and key-genes components, each with its own floor.
- ``learned_linear`` — a trained linear model over named features with a
  bias and free-text training provenance.
- ``best_hit`` — gene-path evidence ranking among reference alleles.

Validation failures raise typed DatabaseErrors (TYPING_MALFORMED) carrying
the file path; a missing file is the INPUT_NOT_FOUND input error (the --tsv
precedent).
"""

import re
from pathlib import Path
from string import Formatter
from typing import Literal

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    TypeAdapter,
    ValidationError,
    model_validator,
)

from gspec.cluster.gbfeatures import FeaturesDocument
from gspec.errors import DatabaseError, InputError
from gspec.jsonio import validation_reason
from gspec.typing.rules import TypingRule, check_rule_references

_SCHEME_NAME_PATTERN = r"^[a-z0-9_]+$"
_TABLE_CONTROL = re.compile(r"[\t\r\n]")


def _check_table_safe(label: str, value: str) -> None:
    """Typing text is rendered into TSV/Markdown; delimiters would break it."""
    if _TABLE_CONTROL.search(value):
        raise ValueError(f"{label} contains a table delimiter (tab/CR/LF)")


class TypingScheme(BaseModel, frozen=True):
    """One named scheme: rules plus the decision thresholds the evaluator
    applies to them (identical semantics for both db kinds).

    Stage-2 optional fields: ``control_gene`` (prs/ipaH-style gate — when
    set and that gene is absent by verdict semantics the whole scheme
    outputs its fallback with the note ``control gene absent``),
    ``unique_group`` + ``mixed_phenotype`` (when more than one gene of a
    group is present the scheme outputs ``mixed_phenotype`` with the pair
    in ``ambiguous`` and a mixed-infection note; both fields must be set
    together), ``locus_prefix`` (cluster schemes: restrict locus scoring
    and fallback evidence to loci whose id or label starts with this
    prefix, so merged O+K panels score their families independently),
    ``compose`` (``"{o_group}:{k_group}"`` — a rule-less scheme rendered
    from sibling schemes' calls after they evaluate), and ``compose_source``
    (render each placeholder from the sibling's called phenotype, the
    default, or from its winning locus id for molecular-serotype columns).
    """

    name: str = Field(pattern=_SCHEME_NAME_PATTERN)
    rules: tuple[TypingRule, ...] = ()
    cutoff: float = Field(ge=0.0, le=1.0)
    ambiguity_margin: float = Field(ge=0.0)
    fallback: str
    locus_prefix: str | None = Field(default=None, min_length=1)
    control_gene: str | None = None
    unique_group: dict[str, list[str]] = Field(default_factory=dict)
    mixed_phenotype: str | None = None
    compose: str | None = None
    compose_source: Literal["phenotype", "winner_locus"] = "phenotype"

    @model_validator(mode="after")
    def _rules_xor_compose(self) -> "TypingScheme":
        if self.compose is not None:
            if self.rules:
                raise ValueError(f"scheme {self.name!r}: a compose scheme declares no rules")
            if self.control_gene is not None or self.unique_group:
                raise ValueError(
                    f"scheme {self.name!r}: a compose scheme takes no control_gene/unique_group"
                )
        elif not self.rules:
            raise ValueError(f"scheme {self.name!r}: declare rules or compose")
        if self.compose is None and self.compose_source != "phenotype":
            raise ValueError(f"scheme {self.name!r}: compose_source requires compose")
        if bool(self.unique_group) != (self.mixed_phenotype is not None):
            raise ValueError(
                f"scheme {self.name!r}: unique_group and mixed_phenotype must be set together"
            )
        return self


class TypingDocument(BaseModel, frozen=True):
    """gspec.typing/2 or /3 — the typing spec document of a typed database:
    named schemes, each independently evaluated."""

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.typing/2", "gspec.typing/3"] = Field(
        default="gspec.typing/2", alias="schema"
    )
    schemes: tuple[TypingScheme, ...] = Field(min_length=1)

    @model_validator(mode="after")
    def _unique_scheme_names(self) -> "TypingDocument":
        names = [scheme.name for scheme in self.schemes]
        duplicates = sorted({name for name in names if names.count(name) > 1})
        if duplicates:
            raise ValueError(f"duplicate scheme names: {duplicates}")
        return self

    @model_validator(mode="after")
    def _table_safe_text(self) -> "TypingDocument":
        for scheme in self.schemes:
            for label, value in (
                ("fallback", scheme.fallback),
                ("mixed_phenotype", scheme.mixed_phenotype),
                ("compose", scheme.compose),
            ):
                if value is not None:
                    _check_table_safe(f"scheme {scheme.name!r} {label}", value)
            for rule in scheme.rules:
                _check_table_safe(f"rule phenotype {rule.phenotype!r}", rule.phenotype)
                for note in rule.notes:
                    _check_table_safe(f"rule {rule.phenotype!r} note", note)
        return self

    @model_validator(mode="after")
    def _compose_references_siblings(self) -> "TypingDocument":
        by_name = {scheme.name: scheme for scheme in self.schemes}
        for scheme in self.schemes:
            if scheme.compose is None:
                continue
            placeholders = template_placeholders(scheme.compose)
            if not placeholders:
                raise ValueError(
                    f"compose scheme {scheme.name!r} needs at least one {{name}} placeholder"
                )
            for placeholder in placeholders:
                sibling = by_name.get(placeholder)
                if sibling is None or sibling is scheme or sibling.compose is not None:
                    raise ValueError(
                        f"compose scheme {scheme.name!r} placeholder {placeholder!r}"
                        " must name a non-composing sibling scheme"
                    )
        return self


def template_placeholders(template: str) -> tuple[str, ...]:
    """The placeholder names of a ``{name}`` compose template in
    first-occurrence order (deduplicated); any other brace syntax — empty
    placeholders, format specs/conversions, unclosed braces — is a
    ValueError (surfaced as TYPING_MALFORMED by the readers)."""
    names: list[str] = []
    for _literal, field, spec, conversion in Formatter().parse(template):
        if field is None:
            continue
        if not field or spec or conversion:
            raise ValueError(f"compose template placeholders must be plain {{name}}: {template!r}")
        if field not in names:
            names.append(field)
    return tuple(names)


def scheme_genes(scheme: TypingScheme) -> tuple[str, ...]:
    """A scheme's scheme-level gene references: the control gene plus every
    unique-group member (rules' references are walked separately)."""
    controlled = () if scheme.control_gene is None else (scheme.control_gene,)
    return (
        *controlled,
        *(member for members in scheme.unique_group.values() for member in members),
    )


_document_adapter: TypeAdapter[TypingDocument] = TypeAdapter(TypingDocument)
_json_object_adapter: TypeAdapter[dict[str, object]] = TypeAdapter(dict[str, object])


def validate_references(document: TypingDocument, features: FeaturesDocument) -> None:
    """Every gene/locus id a rule references must exist in the database's
    feature table (TYPING_UNKNOWN_GENE, one code for both kinds) — enforced
    at ``db build --typing`` time and again at screen time. Checks every
    scheme's rules and its scheme-level genes (control gene, unique
    groups)."""
    gene_ids = {gene.gene_id for locus in features.loci for gene in locus.genes}
    locus_ids = {locus.id for locus in features.loci}
    for scheme in document.schemes:
        for gene_id in scheme_genes(scheme):
            if gene_id not in gene_ids:
                raise DatabaseError(
                    f"typing scheme {scheme.name!r} references unknown gene {gene_id!r}"
                    " (not in the database features)",
                    code="TYPING_UNKNOWN_GENE",
                    context={"gene": gene_id, "scheme": scheme.name},
                )
        for rule in scheme.rules:
            check_rule_references(rule, gene_ids, locus_ids)


def uses_cluster_v2(document: TypingDocument) -> bool:
    """Whether a cluster database carrying this document renders
    gspec.cluster/2 (every scheme called, one phenotypes map per file)
    instead of gspec.cluster/1 (one phenotype slot). Scheme count is the
    exact discriminator: a single compose-only scheme is already
    unparseable — ``_compose_references_siblings`` demands a non-composing
    sibling — so any document that parses with more than one scheme is
    multi-scheme, and one that parses with exactly one fills the /1 slot."""
    return len(document.schemes) > 1


def _read_text(path: Path) -> str:
    """The typing file's text; unreadable bytes are TYPING_MALFORMED."""
    try:
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise DatabaseError(
            f"could not read typing document {path}: {exc}",
            code="TYPING_MALFORMED",
            context={"file": str(path)},
        ) from exc


def _parse_json(text: str, path: Path) -> dict[str, object]:
    try:
        return _json_object_adapter.validate_json(text)
    except ValidationError as exc:
        raise DatabaseError(
            f"malformed typing document {path}: {validation_reason(exc)}",
            code="TYPING_MALFORMED",
            context={"file": str(path)},
        ) from exc


def read_typing_document(path: Path) -> TypingDocument:
    """Read and validate a gspec.typing/2 or /3 file. Legacy gspec.typing/1
    documents are rejected as TYPING_MALFORMED; a missing file is the typed
    INPUT_NOT_FOUND input error, malformed content the TYPING_MALFORMED
    DatabaseError — both carrying the file in context."""
    if not path.is_file():
        raise InputError(
            f"typing file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        )
    data = _parse_json(_read_text(path), path)
    tag = data.get("schema")
    if tag not in ("gspec.typing/2", "gspec.typing/3"):
        raise DatabaseError(
            f"malformed typing document {path}: unknown schema tag {tag!r}",
            code="TYPING_MALFORMED",
            context={"file": str(path)},
        )
    try:
        return _document_adapter.validate_python(data)
    except ValidationError as exc:
        raise DatabaseError(
            f"malformed typing document {path}: {validation_reason(exc)}",
            code="TYPING_MALFORMED",
            context={"file": str(path)},
        ) from exc


def typing_schema_of(path: Path) -> str:
    """The file's schema tag (``gspec.typing/2`` or ``/3``) — the value a build
    records in its manifest's ``typing_schema``. Assumes
    :func:`read_typing_document` accepted the file."""
    tag = _parse_json(_read_text(path), path).get("schema")
    known_tags = ("gspec.typing/2", "gspec.typing/3")
    if not isinstance(tag, str) or tag not in known_tags:
        raise DatabaseError(
            f"malformed typing document {path}: unknown schema tag {tag!r}",
            code="TYPING_MALFORMED",
            context={"file": str(path)},
        )
    return tag
