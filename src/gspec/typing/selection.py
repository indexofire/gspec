"""Per-invocation typing-scheme selection.

A typed database may declare several schemes (the bundled ``eco_dec``
declares ``gb4789_6`` and ``risk_monitoring``). ``gspec typing --scheme NAME``
restricts the rendered TSV/JSON/Markdown result to the requested schemes;
all schemes are still evaluated internally so ``compose`` schemes can read
their sibling calls, and the output preserves declaration order.
"""

from collections.abc import Sequence

from gspec.errors import InputError
from gspec.formats.typing_result import TypingFileResult


def resolve_scheme_selection(
    requested: Sequence[str], available: Sequence[str], *, db: str
) -> frozenset[str] | None:
    """Validate requested names against ``available`` (None = render all)."""
    if not requested:
        return None
    available_names = list(dict.fromkeys(available))
    unknown = [name for name in dict.fromkeys(requested) if name not in available_names]
    if unknown:
        raise InputError(
            f"unknown typing scheme(s) for database {db!r}: {', '.join(unknown)}"
            f" (available: {', '.join(available_names)})",
            code="TYPING_UNKNOWN_SCHEME",
            context={
                "db": db,
                "schemes": ", ".join(unknown),
                "available": ", ".join(available_names),
            },
        )
    return frozenset(requested)


def result_scheme_names(results: Sequence[TypingFileResult]) -> tuple[str, ...]:
    """Scheme names present in cluster/result data, in first-seen order."""
    names: list[str] = []
    for result in results:
        for name in result.phenotypes:
            if name not in names:
                names.append(name)
    return tuple(names)


def restrict_result(result: TypingFileResult, selected: frozenset[str] | None) -> TypingFileResult:
    """One file's result limited to ``selected`` (all when None)."""
    if selected is None:
        return result
    return TypingFileResult(
        file=result.file,
        genes=result.genes,
        phenotypes={name: call for name, call in result.phenotypes.items() if name in selected},
    )


def restrict_results(
    results: Sequence[TypingFileResult], selected: frozenset[str] | None
) -> list[TypingFileResult]:
    """Every file's result limited to ``selected`` (all when None)."""
    return [restrict_result(result, selected) for result in results]


__all__ = [
    "resolve_scheme_selection",
    "restrict_result",
    "restrict_results",
    "result_scheme_names",
]
