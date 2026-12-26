"""Single-position allele calls for a SNP sidecar (``snp.json``).

A panel that decides a biotype from one nucleotide cannot ask BLAST for an
identity over a whole probe: any other mismatch in the probe dilutes the one
base that carries the decision. The ``snp.json`` sidecar names, per marker
gene, the 1-based position on that reference record and the allele it stands
for; :func:`annotate_snp` reads the genome base aligned at that column and
rewrites the hit so the allele wins or loses outright.

The position is read from the hit's alignment geometry, not from an identity.
A hit whose alignment carries a gap, or whose reference span does not cover
the position, is marked absent (coverage 0) rather than scored: a partial
alignment cannot say which base sits there, and guessing from probe identity
is exactly what this sidecar exists to avoid.
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import lru_cache
from pathlib import Path
from typing import Literal, TypedDict

from pydantic import BaseModel, ConfigDict, Field

from gspec.fasta import iter_fasta
from gspec.filecache import path_stamp
from gspec.jsonio import read_json
from gspec.report import Hit

SIDECAR = "snp.json"

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


class SnpRule(TypedDict):
    """One marker's allele: 1-based position on its reference record."""

    position: int
    allele: str


class _SnpRuleDocument(BaseModel, frozen=True):
    position: int = Field(ge=1)
    allele: str = Field(pattern=r"^[ACGTacgt]$")


class _SnpDocument(BaseModel, frozen=True):
    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.snp/1"] = Field(default="gspec.snp/1", alias="schema")
    genes: dict[str, _SnpRuleDocument] = Field(default_factory=dict)


def load_snp_spec(db_dir: Path) -> dict[str, SnpRule] | None:
    """The sidecar's ``genes`` table, or None when the database ships none.
    Cached on the sidecar's freshness stamps; malformed JSON or fields are a
    typed ``SNP_MALFORMED`` database error, never a raw parser leak."""
    path = db_dir / SIDECAR
    stamp = path_stamp(path)
    if stamp is None:
        return None
    return _load_snp_spec_cached(*stamp)


@lru_cache(maxsize=16)
def _load_snp_spec_cached(
    path: str, _mtime_ns: int, _size: int, _ctime_ns: int
) -> dict[str, SnpRule] | None:
    document = read_json(_SnpDocument, Path(path), code="SNP_MALFORMED", noun="SNP sidecar")
    return {
        gene: {"position": rule.position, "allele": rule.allele}
        for gene, rule in document.genes.items()
    }


def _base_at(contigs: Mapping[str, str], contig: str, position: int) -> str | None:
    sequence = contigs.get(contig)
    if sequence is None or position < 1 or position > len(sequence):
        return None
    return sequence[position - 1].upper()


def annotate_snp(
    hits: list[Hit],
    query: Path,
    db_dir: Path,
    *,
    contigs: Mapping[str, str] | None = None,
) -> list[Hit]:
    """Rewrite a SNP marker's hit to a base call (100/100 match, 0/100 not).

    The alignment is colinear on the reference, so reference position ``p``
    sits at query offset ``p - s_start`` on the plus strand and ``s_end - p``
    on the minus strand. A gapped hit or an uncovered position becomes an
    absent call (coverage 0) instead of an identity score.
    """
    if not hits:
        return hits
    spec = load_snp_spec(db_dir)
    if not spec or not any(hit.gene in spec for hit in hits):
        return hits
    sequences = (
        contigs
        if contigs is not None
        else {record.id.split()[0]: record.sequence for record in iter_fasta(query)}
    )
    annotated: list[Hit] = []
    for hit in hits:
        rule = spec.get(hit.gene)
        if rule is None:
            annotated.append(hit)
            continue
        position = rule["position"]
        allele = rule["allele"].upper()
        low, high = sorted((hit.s_start, hit.s_end))
        if hit.gaps or not low <= position <= high:
            annotated.append(hit.model_copy(update={"identity_pct": 0.0, "coverage_pct": 0.0}))
            continue
        offset = high - position if hit.strand == "-" else position - low
        base = _base_at(sequences, hit.sequence, hit.start + offset)
        if base is None:
            annotated.append(hit.model_copy(update={"identity_pct": 0.0, "coverage_pct": 0.0}))
            continue
        observed = base if hit.strand == "+" else base.translate(_COMPLEMENT)
        match = observed == allele
        annotated.append(
            hit.model_copy(
                update={
                    "identity_pct": 100.0 if match else 0.0,
                    "coverage_pct": 100.0,
                }
            )
        )
    return annotated


__all__ = ["SIDECAR", "annotate_snp", "load_snp_spec"]
