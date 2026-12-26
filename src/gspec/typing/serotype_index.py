"""Per-document derived indexes for ``gspec.serotype/2`` evaluation.

A full Salmonella panel carries ~2,800 formula rows. Several engine helpers
filtered those rows per genome (exact lookup, class/factor lookups, neighbour
candidate cuts), rebuilding the same maps on every table/file. The indexes
below are derived once per frozen ``SerotypeDocumentV2`` object and reused by
``serotype_engine`` and ``neighbours``; the document is held weakly so an
unused panel can be collected normally.
"""

from __future__ import annotations

import threading
import weakref
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

from gspec.typing.serotype_models import (
    FamilyKey,
    SerotypeDocumentV2,
    SerotypeFormula,
    VariantCheck,
)


@dataclass(frozen=True, slots=True)
class SerotypeIndex:
    """Lookup tables derived from one immutable ``gspec.serotype/2`` document."""

    rows_by_serovar: Mapping[str, tuple[SerotypeFormula, ...]]
    exact_rows: Mapping[tuple[str, str, str, str], tuple[str, ...]]
    rows_by_subspecies: Mapping[str, tuple[SerotypeFormula, ...]]
    rows_by_subspecies_h: Mapping[tuple[str, str, str], tuple[SerotypeFormula, ...]]
    known_serovars: frozenset[str]
    antigen_of: Mapping[str, tuple[FamilyKey, str]]
    o_genes: Mapping[str, tuple[str, ...]]
    o_declared: frozenset[str]
    o_names: tuple[str, ...]
    variant_labels: Mapping[str, VariantCheck]
    widened: Mapping[tuple[FamilyKey, str], tuple[str, ...]]
    class_unions: Mapping[tuple[FamilyKey, str], tuple[str, ...]]

    def widen(self, family: FamilyKey, token: str) -> tuple[str, ...]:
        """The token followed by match-class mates (first class only)."""
        return self.widened.get((family, token), (token,))

    def class_members(self, family: FamilyKey, token: str) -> tuple[str, ...]:
        """Every token sharing any similarity group with ``token`` (may be empty)."""
        return self.class_unions.get((family, token), ())

    def same_class(self, family: FamilyKey, first: str, second: str) -> bool:
        """Whether two tokens share at least one similarity group."""
        return second in self.class_unions.get((family, first), ())


def build_serotype_index(document: SerotypeDocumentV2) -> SerotypeIndex:
    """Build all derived lookups for one document in a single pass."""
    rows_by_serovar_lists: dict[str, list[SerotypeFormula]] = {}
    exact_lists: dict[tuple[str, str, str, str], list[str]] = {}
    rows_by_subspecies_lists: dict[str, list[SerotypeFormula]] = {}
    rows_by_subspecies_h_lists: dict[tuple[str, str, str], list[SerotypeFormula]] = {}
    for row in document.formulas:
        rows_by_serovar_lists.setdefault(row.serovar, []).append(row)
        exact_lists.setdefault((row.subspecies, row.o, row.h1, row.h2), []).append(row.serovar)
        rows_by_subspecies_lists.setdefault(row.subspecies, []).append(row)
        rows_by_subspecies_h_lists.setdefault((row.subspecies, row.h1, row.h2), []).append(row)

    antigen_of: dict[str, tuple[FamilyKey, str]] = {}
    o_gene_lists: dict[str, list[str]] = {}
    o_declared: set[str] = set()
    o_names: list[str] = []
    for family in document.antigens:
        for entry in family.entries:
            for gene in entry.genes:
                antigen_of[gene] = (family.key, entry.name)
            if family.key == "o":
                if entry.name not in o_declared:
                    o_names.append(entry.name)
                o_declared.add(entry.name)
                o_gene_lists.setdefault(entry.name, []).extend(entry.genes)

    variant_labels: dict[str, VariantCheck] = {}
    numeric = document.o_numeric.get("enterica", {})
    for rule in document.variant_checks:
        o = numeric.get(rule.o)
        if o:
            variant_labels[f"I {o}:{rule.h1}:{rule.h2}"] = rule
            variant_labels[f"{o}:{rule.h1}:{rule.h2}"] = rule

    widened: dict[tuple[FamilyKey, str], tuple[str, ...]] = {}
    class_unions: dict[tuple[FamilyKey, str], list[str]] = {}
    for family in ("o", "h1", "h2"):
        for group in document.similarity_groups.get(family, ()):
            for member in group:
                key = (family, member)
                if key not in widened:
                    widened[key] = tuple(dict.fromkeys((member, *group)))
                bucket = class_unions.setdefault(key, [member])
                bucket.extend(other for other in group if other not in bucket)

    return SerotypeIndex(
        rows_by_serovar=MappingProxyType(
            {name: tuple(rows) for name, rows in rows_by_serovar_lists.items()}
        ),
        exact_rows=MappingProxyType({key: tuple(names) for key, names in exact_lists.items()}),
        rows_by_subspecies=MappingProxyType(
            {name: tuple(rows) for name, rows in rows_by_subspecies_lists.items()}
        ),
        rows_by_subspecies_h=MappingProxyType(
            {key: tuple(rows) for key, rows in rows_by_subspecies_h_lists.items()}
        ),
        known_serovars=frozenset(rows_by_serovar_lists),
        antigen_of=MappingProxyType(antigen_of),
        o_genes=MappingProxyType({name: tuple(genes) for name, genes in o_gene_lists.items()}),
        o_declared=frozenset(o_declared),
        o_names=tuple(o_names),
        variant_labels=MappingProxyType(variant_labels),
        widened=MappingProxyType(widened),
        class_unions=MappingProxyType(
            {key: tuple(members) for key, members in class_unions.items()}
        ),
    )


_CACHE: dict[int, tuple[weakref.ReferenceType[SerotypeDocumentV2], SerotypeIndex]] = {}
# Re-entrant: building under the lock and the weakref eviction callback can run
# on the same thread if GC fires while the document is still local.
_CACHE_LOCK = threading.RLock()


def _evict(key: int, reference: weakref.ReferenceType[SerotypeDocumentV2]) -> None:
    with _CACHE_LOCK:
        entry = _CACHE.get(key)
        if entry is not None and entry[0] is reference:
            del _CACHE[key]


def serotype_index(document: SerotypeDocumentV2) -> SerotypeIndex:
    """Cached :class:`SerotypeIndex` for one frozen document instance.

    Built under the cache lock (single-flight for concurrent first callers);
    all lookup tables are read-only mapping proxies so one evaluation cannot
    mutate the shared index for every later genome.
    """
    key = id(document)
    with _CACHE_LOCK:
        entry = _CACHE.get(key)
        if entry is not None and entry[0]() is document:
            return entry[1]
        index = build_serotype_index(document)
        reference = weakref.ref(document, lambda ref, key=key: _evict(key, ref))
        _CACHE[key] = (reference, index)
        return index


__all__ = ["SerotypeIndex", "build_serotype_index", "serotype_index"]
