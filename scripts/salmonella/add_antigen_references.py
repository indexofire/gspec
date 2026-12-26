#!/usr/bin/env python3
"""Add gspec-curated antigen references and cross-labelled classes to a converted panel, in place.

    add_antigen_references.py --dest src/gspec/data/dbs/sen_sero \\
        --references scripts/salmonella/antigen_references.json \\
        --cross-labels scripts/salmonella/cross_labels.json

An antigen the upstream database carries no reference for leaves every formula row that
names it unreachable. Where a reference can be found — an INSDC gene record of the scheme's
reference strain, or a gene read off an INSDC assembly — gspec curates it
(`import_upstream.py --antigen-references`); where the antigen's reference turns out to be
identical to a declared antigen's, the two labels go into one widening class
(`--cross-labels`). `import_upstream.py` applies both, but the bundled panel cannot simply be
imported again to get that: it carries edits made after its conversion (the lysogenic O
factors underlined in `serovar_o`, the screen settings), which a fresh import would lose. So
this script applies the same steps to the existing bundle:

  references  every curated reference is appended to ``sequences`` (its record names the INSDC
              record it was taken from) and to its antigen's entry, which is created when the
              antigen is new;
  classes     the audited cross-labelled classes are merged into ``similarity_groups``;
  rules       the panel's ``neighbours`` rules (how the mash neighbours a screen recorded steer
              the call) are set from their JSON source;
  marks       every row's ``unreachable`` mark is recomputed and must be exactly true;
  k-mer       ``kmer.json`` gains a differential set for each new antigen, by the importer's
              rule (nothing changes when only classes are added);
  notes       ``info.json`` / ``bundled.json`` say what the panel carries.

The result is what a fresh import plus the panel's later edits would give; the document is
validated through the model the engine reads before anything is written, and a rerun adds
nothing (a reference already in the bundle is recognised by its sequence).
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
    _antigen_references,
    _gene_id,
    _merge_cross_labels,
    curated_reference_caveats,
    curated_reference_entries,
)

from gspec.dbcodec import decode_seqid, encode_seqid
from gspec.fasta import iter_fasta
from gspec.typing.serotype_models import (
    SerotypeDocumentV2,
    unreachable_families,
)

#: the caveats this script owns; they are replaced, never duplicated
OWNED = (
    "carry an antigen without a reference sequence",
    "antigen reference(s) are gspec-curated",
    "widening classes are gspec-curated",
)
#: the O family ranks its two loci separately, so a curated O reference must say which
O_LOCI = ("wzx", "wzy")
FAMILIES = ("o", "h1", "h2")


def _records(dest: Path, name: str) -> dict[str, str]:
    """Gene id -> sequence, as the bundle's ``sequences`` carries them."""
    return {
        decode_seqid(record.id, name).gene: str(record.sequence).upper()
        for record in iter_fasta(dest / "sequences")
    }


def _carried(
    typed: SerotypeDocumentV2, records: Mapping[str, str], reference: Mapping[str, str]
) -> bool:
    """Whether the panel already declares this reference under its antigen."""
    for family in typed.antigens:
        for entry in family.entries:
            if (family.key, entry.name) == (reference["family"], reference["antigen"]) and any(
                records.get(gene) == reference["sequence"] for gene in entry.genes
            ):
                return True
    return False


def _append_references(
    dest: Path,
    name: str,
    document: dict[str, Any],
    references: Sequence[Mapping[str, str]],
    records: Mapping[str, str],
) -> tuple[list[dict[str, str]], list[str]]:
    """Append the references the bundle lacks to ``sequences`` and to the antigen entries.

    ``records`` is the panel's sequences by gene id before anything is appended.
    Returns the references added and the genes they were given.
    """
    families = {family["key"]: family for family in document["antigens"]}
    known = {
        (entry["name"], records[gene])
        for family in families.values()
        for entry in family["entries"]
        for gene in entry["genes"]
        if gene in records
    }
    added: list[dict[str, str]] = []
    genes: list[str] = []
    lines: list[str] = []
    for reference in references:
        family, antigen = reference["family"], reference["antigen"]
        if family not in families:
            raise SystemExit(f"{dest}: the panel declares no {family!r} family")
        if (antigen, reference["sequence"]) in known:
            continue
        entries = families[family]["entries"]
        entry = next((item for item in entries if item["name"] == antigen), None)
        if entry is None:
            if family == "o" and reference.get("locus") not in O_LOCI:
                raise SystemExit(
                    f"{reference['accession']}: an O reference must name its locus"
                    f" ({' or '.join(O_LOCI)})"
                )
            # as the importer writes it: only the O family tags its entries by locus
            entry = {"name": antigen, "genes": []}
            if family == "o":
                entry["locus"] = reference.get("locus")
            entries.append(entry)
        base = _gene_id(f"{family}_{antigen}")
        taken = {gene for item in entries if item["name"] == antigen for gene in item["genes"]}
        taken.update(gene for gene in records if gene.rpartition("__")[0] == base)
        suffix = 2
        gene = base
        while gene in taken:
            gene = f"{base}__{suffix}"
            suffix += 1
        entry["genes"] = [*entry["genes"], gene]
        accession = reference["accession"]
        header = encode_seqid(name, gene, accession, ("antigen",))
        lines.append(f">{header} antigen {antigen}\n")
        lines.extend(
            reference["sequence"][offset : offset + 60] + "\n"
            for offset in range(0, len(reference["sequence"]), 60)
        )
        added.append(dict(reference))
        genes.append(gene)
    if lines:
        _insert_records(dest / "sequences", added, lines)
    return added, genes


def _insert_records(path: Path, added: Sequence[Mapping[str, str]], lines: Sequence[str]) -> None:
    """Write each new record after the last record of its family.

    Where the importer puts it (it numbers the references family by family),
    so that a panel updated in place and one imported afresh carry the same
    bytes. Every existing line is written back as it was.
    """
    text = path.read_text(encoding="utf-8")
    if text and not text.endswith("\n"):
        text += "\n"
    records: list[list[str]] = []  # one list of lines per FASTA record
    for line in text.splitlines(keepends=True):
        if line.startswith(">") or not records:
            records.append([line])
        else:
            records[-1].append(line)
    emitted: list[tuple[str, list[str]]] = []
    position = 0
    for reference in added:
        count = 1 + (len(reference["sequence"]) + 59) // 60  # header + wrapped sequence
        emitted.append((reference["family"], list(lines[position : position + count])))
        position += count
    for family, record in reversed(emitted):
        index = next(
            (i for i in range(len(records) - 1, -1, -1) if f"|gene={family}_" in records[i][0]),
            len(records) - 1,
        )
        records.insert(index + 1, record)
    path.write_text(
        "".join(line for record in records for line in record), encoding="utf-8", newline="\n"
    )


def _extend_kmerdb(
    dest: Path, name: str, added: Sequence[Mapping[str, str]], genes: Sequence[str]
) -> None:
    """Give the antigens the added references belong to a differential set, by the
    importer's rule (the antigen's reference minus one representative of every
    other antigen of its family), and subtract the new reference from theirs.

    The sets that exist are otherwise left as written: the committed ``kmer.json``
    predates the importer's current set order, and regenerating it would reorder
    it for nothing.
    """
    path = dest / "kmer.json"
    if not path.is_file() or not added:
        return
    document = json.loads(path.read_text(encoding="utf-8"))
    sets: dict[str, dict[str, Any]] = document["sets"]
    for reference, gene in zip(added, genes, strict=True):
        family, antigen = reference["family"], reference["antigen"]
        of = encode_seqid(name, gene, reference["accession"], ("antigen",))
        for key, spec in sets.items():
            if key.startswith(f"{family}_") and key != f"{family}_{antigen}":
                spec.setdefault("against", []).append(of)
        key = f"{family}_{antigen}"
        if key not in sets:
            sets[key] = {
                "of": of,
                "against": [
                    spec["of"] for other, spec in sets.items() if other.startswith(f"{family}_")
                ],
                "n": 0,
            }
    path.write_text(json.dumps(document, indent=1) + "\n", encoding="utf-8")


def _neighbour_rules(path: Path) -> dict[str, Any]:
    """The panel's ``neighbours`` rules from their JSON source, minus its ``note``."""
    from gspec.typing.serotype_models import NeighbourRules

    raw = json.loads(path.read_text(encoding="utf-8"))
    return dict(
        NeighbourRules.model_validate({k: v for k, v in raw.items() if k != "note"}).model_dump(
            mode="json"
        )
    )


def add(
    dest: Path,
    references: Path | None,
    cross_labels: Path | None,
    neighbour_rules: Path | None = None,
) -> dict[str, Any]:
    """Add the curated references, the cross-labelled classes and the neighbour
    rules; returns what was done."""
    path = dest / "serotype.json"
    document: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    if document.get("schema") != "gspec.serotype/2":
        raise SystemExit(f"{path}: not a gspec.serotype/2 document")
    typed = SerotypeDocumentV2.model_validate(document)  # the panel as it stands must be valid
    name = str(document["name"])
    curated = _antigen_references(references) if references is not None else []
    records = _records(dest, name)
    present = [_carried(typed, records, reference) for reference in curated]
    added, genes = _append_references(dest, name, document, curated, records)
    if neighbour_rules is not None:
        document["neighbours"] = _neighbour_rules(neighbour_rules)
    if cross_labels is not None:
        document["similarity_groups"] = _merge_cross_labels(
            document.get("similarity_groups") or {}, cross_labels
        )
    # The marks are recomputed from a copy without them: a row an added class just
    # made reachable still carries its stale mark here, and the model would refuse it.
    unmarked = {
        **document,
        "formulas": [
            {key: value for key, value in row.items() if key != "unreachable"}
            for row in document["formulas"]
        ],
    }
    typed = SerotypeDocumentV2.model_validate(unmarked)
    marked = []
    for clean, formula in zip(unmarked["formulas"], typed.formulas, strict=True):
        dead = unreachable_families(typed, formula)
        if dead:
            marked.append({**clean, "unreachable": list(dead)})
        else:
            marked.append(dict(clean))
    document["formulas"] = marked
    typed = SerotypeDocumentV2.model_validate(document)  # the marks must be true
    _extend_kmerdb(dest, name, added, genes)  # the classes change no antigen
    path.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")

    unreachable_rows = [row for row in typed.formulas if row.unreachable]
    unreachable = sorted({row.serovar for row in unreachable_rows})
    _update_info(dest / "info.json", typed, curated, cross_labels)
    _update_bundle(
        dest / "bundled.json",
        unreachable,
        curated,
        classes=_classes(document, cross_labels) if cross_labels is not None else (),
        unreachable_rows=len(unreachable_rows),
    )
    return {
        "references": [reference["accession"] for reference in added],
        "genes": genes,
        "carried": [
            reference["accession"] for reference, yes in zip(curated, present, strict=True) if yes
        ],
        "unreachable": unreachable,
        "unreachable_rows": len(unreachable_rows),
        "rows": len(typed.formulas),
    }


def _classes(document: Mapping[str, Any], cross_labels: Path) -> list[str]:
    """The widening classes the cross-label document contributed to, spelled
    ``h2: 1,6/1,6,7/1,6,[7]`` — a class that takes in several audited pairs is
    spelled once."""
    audited = json.loads(cross_labels.read_text(encoding="utf-8"))
    spelled: list[str] = []
    seen: set[tuple[str, frozenset[str]]] = set()
    for family, components in audited["groups"].items():
        groups = document.get("similarity_groups", {}).get(family, ())
        for component in components:
            members = [name for name in component if name]
            if len(members) < 2:
                continue
            group = next((g for g in groups if members[0] in g), None)
            if group is None or (family, frozenset(group)) in seen:
                continue
            seen.add((family, frozenset(group)))
            spelled.append(f"{family}: {'/'.join(group)}")
    return spelled


def _update_info(
    path: Path,
    typed: SerotypeDocumentV2,
    references: Sequence[Mapping[str, str]],
    cross_labels: Path | None,
) -> None:
    if not path.is_file():
        return
    info: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    unreachable_rows = [row for row in typed.formulas if row.unreachable]
    unreachable = len({row.serovar for row in unreachable_rows})
    note = str(info.get("note", ""))
    # an earlier count of the unreachable rows is brought up to date where it stands
    replacement = f"{len(unreachable_rows)} serovar rows ({unreachable} serovars) carry an antigen"
    note = re.sub(r"\d+ serovar rows(?: \(\d+ serovars\))? carry an antigen", replacement, note)
    # an earlier sentence of this script is replaced, so that a rerun does not stack them
    note = note.split(" Antigen references added on ")[0].rstrip()
    done = []
    if references:
        done.append(
            f"{len(references)} antigen reference(s) are gspec-curated INSDC records ("
            + "; ".join(f"{r['family']} {r['antigen']} ({r['accession']})" for r in references)
            + ")"
        )
    if cross_labels is not None:
        done.append(
            "the cross-labelled classes of scripts/salmonella/cross_labels.json are merged"
            " into the similarity groups"
        )
    sentence = (
        f"Antigen references added on {datetime.now(UTC).strftime('%Y-%m-%d')} by"
        " scripts/salmonella/add_antigen_references.py: "
        + "; ".join(done)
        + f"; {len(unreachable_rows)} serovar rows ({unreachable} serovars) carry an antigen"
        " without a reference sequence and are kept, marked unreachable, never called."
        if done
        else ""
    )
    info["note"] = f"{note} {sentence}".strip() if sentence else note
    path.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")


def _update_bundle(
    path: Path,
    unreachable: list[str],
    references: Sequence[Mapping[str, str]],
    *,
    classes: Sequence[str] = (),
    unreachable_rows: int | None = None,
) -> None:
    """Replace the caveats this script owns with what the panel carries now; the dates stay."""
    if not path.is_file():
        return
    bundle: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    guidance: dict[str, Any] = dict(bundle.get("guidance") or {})
    kept = list(guidance.get("caveats") or [])
    # the first caveat this script owns marks where its caveats stand; the others follow it
    position = next(
        (index for index, text in enumerate(kept) if any(mark in str(text) for mark in OWNED)),
        len(kept),
    )
    caveats = [str(text) for text in kept if not any(mark in str(text) for mark in OWNED)]
    own: list[str] = []
    if classes:
        own.append(
            f"{len(classes)} widening classes are gspec-curated, not upstream (an antigen"
            " reaches the rows of every name in its class when no row matches exactly);"
            " scripts/salmonella/cross_labels.json records the audited pairs and their"
            " evidence — " + "; ".join(classes) + "."
        )
    if unreachable:
        rows = unreachable_rows if unreachable_rows is not None else len(unreachable)
        own.append(
            f"{rows} serovar rows ({len(unreachable)} serovars) carry an antigen without a"
            " reference sequence; they are kept, marked `unreachable`, and can never be"
            " called: " + ", ".join(unreachable[:10]) + ("…" if len(unreachable) > 10 else "")
        )
    own.extend(curated_reference_caveats(references))
    guidance["caveats"] = caveats[:position] + own + caveats[position:]
    citations = {str(entry.get("citation")) for entry in list(guidance.get("references") or [])}
    guidance["references"] = [
        *list(guidance.get("references") or []),
        *(
            entry
            for entry in curated_reference_entries(references)
            if entry["citation"] not in citations
        ),
    ]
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
        help="the panel directory (its sequences and serotype.json are rewritten)",
    )
    parser.add_argument(
        "--references",
        type=Path,
        help="a gspec.antigen_references/1 document (see import_upstream.py --antigen-references)",
    )
    parser.add_argument(
        "--cross-labels",
        type=Path,
        help="a gspec.cross_labels/1 document (see import_upstream.py --cross-labels)",
    )
    parser.add_argument(
        "--neighbour-rules",
        type=Path,
        help="the panel's neighbour rules (import_upstream.py --neighbour-rules)",
    )
    args = parser.parse_args(argv)
    if args.references is None and args.cross_labels is None and args.neighbour_rules is None:
        parser.error("nothing to do: pass --references, --cross-labels and/or --neighbour-rules")
    result = add(args.dest, args.references, args.cross_labels, args.neighbour_rules)
    unreachable = len(result["unreachable"])
    print(
        f"{result['rows']} formula rows: {unreachable} serovar rows unreachable (kept, marked);"
        f" references added: {', '.join(result['references']) or '-'}"
        f" (genes {', '.join(result['genes']) or '-'}); already carried:"
        f" {', '.join(result['carried']) or '-'}"
    )
    print("unreachable serovars:", ", ".join(result["unreachable"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
