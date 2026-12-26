#!/usr/bin/env python3
"""Bring a converted panel's formula table up to the importer's current rules, in place.

    complete_formulas.py --dest src/gspec/data/dbs/sen_sero --source <SISTR data directory> \\
        --supplement scripts/salmonella/wkl9_2007_supplement.tsv

`import_upstream.py` used to drop every formula row whose antigen had no reference sequence,
which made 220 serovar rows vanish from the bundled `sen_sero` panel; it now keeps them,
marked `unreachable`, and can append a curated supplement. The bundled panel cannot simply
be imported again to get that: it carries edits made after its conversion (the lysogenic O
factors underlined in `serovar_o`, the screen settings), which a fresh import would lose. So
this script applies the same three steps to the existing `serotype.json`:

  mark        every row whose token no genome can resolve gets `unreachable` with the
              families concerned (a stale mark is refused);
  restore     the upstream rows an earlier conversion dropped are appended, read from the
              upstream table (SISTR's WHO-2007 CSV);
  supplement  the curated rows follow them, with their O formulas in `serovar_o`.

Rows are only appended, so a formula shared with a restored or supplemented twin keeps its
earlier serovar as the call. The result is what a fresh import plus the panel's later edits
would give; the document is validated through the model the engine reads before it is
written, and `info.json` / `bundled.json` are updated to say what was done. Nothing else in
the panel is touched.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from import_upstream import (
    _apply_serovar_renames,
    _sistr_formulas,
    _supplement_rows,
)

from gspec.typing.serotype_models import (
    SerotypeDocumentV2,
    unreachable_families,
)

WHO_TABLE = "Salmonella-serotype_serogroup_antigen_table-WHO_2007.csv"
#: a formula row as it sits in the JSON document
Row = dict[str, Any]
#: the caveats this script owns; they are replaced, never duplicated
OWNED = (
    "serovar rows were dropped",
    "carry an antigen without a reference sequence",
    "are gspec-curated, not upstream",
)


def _key(row: Mapping[str, Any]) -> tuple[str, str, str, str, str]:
    """What makes a row the same row: its key, its name and its subspecies."""
    return (
        str(row["o"]),
        str(row["h1"]),
        str(row["h2"]),
        str(row["serovar"]),
        str(row.get("subspecies", "enterica")),
    )


def _with_mark(row: Mapping[str, Any], families: Sequence[str]) -> Row:
    clean: Row = {key: value for key, value in row.items() if key != "unreachable"}
    if families:
        clean["unreachable"] = list(families)
    return clean


def complete(
    dest: Path, source: Path, formulas: Path | None, supplement: Path | None
) -> dict[str, Any]:
    """Mark, restore and supplement ``dest/serotype.json``; returns what was done."""
    path = dest / "serotype.json"
    document: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    if document.get("schema") != "gspec.serotype/2":
        raise SystemExit(f"{path}: not a gspec.serotype/2 document")
    SerotypeDocumentV2.model_validate(document)  # the panel as it stands must be valid

    table = formulas or source / WHO_TABLE
    if not table.is_file():
        raise SystemExit(f"{table}: formula table not found (pass --formulas)")
    rows: list[Row] = [dict(row) for row in document["formulas"]]
    # The panel spells its curated renames (``I 1,4,[5],12:i:-`` is a row under
    # another name), so the candidates are renamed before they are compared with
    # it; compared raw, such a row looks missing and would be appended twice.
    candidates: list[Row] = [dict(row) for row in _sistr_formulas(table, subspecies=None)]
    _apply_serovar_renames({"formulas": candidates})
    present = {_key(row) for row in rows}
    restored = [row for row in candidates if _key(row) not in present]

    supplement_added: list[Row] = []
    supplemented: list[str] = []
    o_of: dict[str, str] = {}
    source_line = ""
    if supplement is not None:
        extra, o_of, source_line = _supplement_rows(supplement)
        named = {str(row["serovar"]) for row in rows} | {str(row["serovar"]) for row in restored}
        supplement_added = [dict(row) for row in extra if str(row["serovar"]) not in named]
        # what the panel carries from the supplement, whether this run or an earlier one
        # added it: the supplement's names minus those the upstream table has anyway
        upstream_names = {str(row["serovar"]) for row in candidates}
        supplemented = [
            str(row["serovar"]) for row in extra if str(row["serovar"]) not in upstream_names
        ]
    document["formulas"] = rows + restored + supplement_added
    renamed = _apply_serovar_renames(document)
    if o_of:
        serovar_o: dict[str, Any] = dict(document.get("serovar_o") or {})
        serovar_o.update({name: o for name, o in o_of.items() if o})
        document["serovar_o"] = serovar_o

    typed = SerotypeDocumentV2.model_validate(document)
    document["formulas"] = [
        _with_mark(row, unreachable_families(typed, formula))
        for row, formula in zip(document["formulas"], typed.formulas, strict=True)
    ]
    typed = SerotypeDocumentV2.model_validate(document)  # the marks must be true
    path.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")

    unreachable_rows = [row for row in typed.formulas if row.unreachable]
    unreachable = sorted({row.serovar for row in unreachable_rows})
    sentence = (
        f"Formula table completed on {datetime.now(UTC).strftime('%Y-%m-%d')} by"
        " scripts/salmonella/complete_formulas.py:"
        f" {len(unreachable_rows)} serovar rows ({len(unreachable)} serovars) carry an"
        " antigen without a reference sequence and are kept, marked unreachable, never"
        " called (they used to be dropped at"
        f" conversion); {len(supplemented)} curated row(s) from the White-Kauffmann-Le"
        " Minor scheme, 9th edition (2007), appended after the upstream rows."
        if supplemented
        else ""
    )
    _update_info(dest / "info.json", len(typed.formulas), sentence)
    _update_bundle(
        dest / "bundled.json",
        unreachable,
        supplemented,
        source_line,
        unreachable_rows=len(unreachable_rows),
    )
    return {
        "formulas": len(typed.formulas),
        "restored": len(restored),
        "supplement": [str(row["serovar"]) for row in supplement_added],
        "unreachable": unreachable,
        "renamed": renamed,
    }


def _update_info(path: Path, formulas: int, sentence: str) -> None:
    if not path.is_file():
        return
    info: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    info["description"] = re.sub(
        r"\d+ serovar formulas", f"{formulas} serovar formulas", str(info.get("description", ""))
    )
    # an earlier completion sentence is replaced, so that a rerun does not stack them
    note = str(info.get("note", "")).split(" Formula table completed on ")[0].rstrip()
    info["note"] = f"{note} {sentence}".strip() if sentence else note
    path.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")


def _update_bundle(
    path: Path,
    unreachable: list[str],
    added: list[str],
    source_line: str,
    *,
    unreachable_rows: int | None = None,
) -> None:
    """Replace the caveats this script owns with what the panel carries now; the dates stay."""
    if not path.is_file():
        return
    bundle: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    guidance: dict[str, Any] = dict(bundle.get("guidance") or {})
    caveats = [
        text
        for text in list(guidance.get("caveats") or [])
        if not any(mark in str(text) for mark in OWNED)
    ]
    if unreachable:
        rows = unreachable_rows if unreachable_rows is not None else len(unreachable)
        caveats.append(
            f"{rows} serovar rows ({len(unreachable)} serovars) carry an antigen without a"
            " reference sequence; they are kept, marked `unreachable`, and can never be"
            " called: " + ", ".join(unreachable[:10]) + ("…" if len(unreachable) > 10 else "")
        )
    if added:
        caveats.append(
            f"{len(added)} formula row(s) are gspec-curated, not upstream: {source_line}"
            f" ({', '.join(added)}). They follow the upstream rows, so a formula the two"
            " share keeps its upstream serovar as the call."
        )
    guidance["caveats"] = caveats
    bundle["guidance"] = guidance
    path.write_text(json.dumps(bundle, indent=2) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--dest",
        type=Path,
        required=True,
        help="the panel directory (its serotype.json is rewritten)",
    )
    parser.add_argument(
        "--source",
        type=Path,
        required=True,
        help="the upstream SISTR data directory (its WHO-2007 CSV is read)",
    )
    parser.add_argument(
        "--formulas", type=Path, help="the upstream table, when it is not beside the antigens"
    )
    parser.add_argument(
        "--supplement", type=Path, help="a curated TSV (see import_upstream.py --supplement)"
    )
    args = parser.parse_args(argv)
    result = complete(args.dest, args.source, args.formulas, args.supplement)
    unreachable = len(result["unreachable"])
    supplemented = ", ".join(result["supplement"]) or "-"
    print(
        f"{result['formulas']} formula rows: {unreachable} unreachable (kept, marked),"
        f" {result['restored']} restored, {len(result['supplement'])} supplemented"
        f" ({supplemented}); renames applied: {result['renamed']}"
    )
    print("unreachable serovars:", ", ".join(result["unreachable"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
