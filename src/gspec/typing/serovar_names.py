"""Localize serotype calls with the panel's ``serovar_names_zh`` table.

``gspec.typing`` renders the phenotype values stored in a ``gspec.serotype/1``
or ``/2`` document. A panel may carry an optional ``serovar_names_zh`` mapping
(English serovar name -> Simplified Chinese display name) for
``gspec typing --serovar-lang zh``. The default ``en`` path never constructs
this table, so existing output stays byte-identical; unmapped names (and the
English analytical structure of ``notes``) stay as they are.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import Literal

from gspec.typing.results import SchemeCall

SerovarLanguage = Literal["en", "zh"]
SEROVAR_LANGUAGES: tuple[SerovarLanguage, ...] = ("en", "zh")

#: A neighbour entry is ``"<label> <identity-pct>"`` (``Typhimurium 99.88``).
_NEIGHBOUR_ENTRY = re.compile(r"^(?P<label>.*?)(?P<score> \d+(?:\.\d+)?)$")


@dataclass(frozen=True)
class SerovarNameTable:
    """A compiled English -> Chinese serovar-name table for one typing run."""

    names: Mapping[str, str]
    _pattern: re.Pattern[str] | None = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        clean = {en: zh for en, zh in self.names.items() if en and zh}
        object.__setattr__(self, "names", MappingProxyType(clean))
        keys = sorted(clean, key=lambda name: (-len(name), name))
        pattern: re.Pattern[str] | None = None
        if keys:
            alternatives = "|".join(re.escape(key) for key in keys)
            pattern = re.compile(rf"(?<![A-Za-z0-9])(?:{alternatives})(?![A-Za-z0-9])")
        object.__setattr__(self, "_pattern", pattern)

    def name(self, value: str) -> str:
        """Translate one phenotype value, including ``A or B`` report-all labels."""
        mapped = self.names.get(value)
        if mapped is not None:
            return mapped
        if " or " in value:
            parts = value.split(" or ")
            if all(part in self.names for part in parts):
                return "或".join(self.names[part] for part in parts)
        return value

    def text(self, value: str) -> str:
        """Translate serovar names embedded in one analytical note."""
        if self._pattern is None or not value:
            return value
        return self._pattern.sub(lambda match: self.names[match.group(0)], value)

    def _neighbour(self, entry: str) -> str:
        match = _NEIGHBOUR_ENTRY.fullmatch(entry)
        if match is None:
            return self.name(entry)
        return f"{self.name(match.group('label'))}{match.group('score')}"

    def call(self, call: SchemeCall) -> SchemeCall:
        """One call with its serovar-name fields and note tokens localized."""
        if not self.names:
            return call
        runner_up = call.runner_up
        if runner_up is not None:
            runner_up = runner_up.model_copy(update={"phenotype": self.name(runner_up.phenotype)})
        ambiguous = tuple(
            entry.model_copy(update={"phenotype": self.name(entry.phenotype)})
            for entry in call.ambiguous
        )
        neighbours: tuple[str, ...] | None = None
        if call.neighbours is not None:
            neighbours = tuple(self._neighbour(entry) for entry in call.neighbours)
        return call.model_copy(
            update={
                "phenotype": None if call.phenotype is None else self.name(call.phenotype),
                "runner_up": runner_up,
                "ambiguous": ambiguous,
                "neighbours": neighbours,
                "notes": tuple(self.text(note) for note in call.notes),
            }
        )


__all__ = ["SEROVAR_LANGUAGES", "SerovarLanguage", "SerovarNameTable"]
