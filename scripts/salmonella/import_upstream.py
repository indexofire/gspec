#!/usr/bin/env python3
"""Import an upstream Salmonella antigen database into a gspec database.

Two upstream layouts are understood, and both are treated as *inputs to a
conversion*, never as content this repository ships:

- **SISTR** (Apache-2.0): ``data/antigens/{wzx,wzy,fliC,fljB}.fasta`` plus
  ``data/Salmonella-serotype_serogroup_antigen_table-WHO_2007.csv``. Record ids
  end in ``|<antigen name>`` — the convention SISTR's own
  ``get_antigen_name()`` splits on.
- **SeqSero2** (GPL-2.0): ``seqsero2_db/H_and_O_and_specific_genes.fasta``,
  whose ids are ``<gene>_<antigen>_<strain>_<epitope>__<len>`` (fliC/fljB) or
  ``O-<group>_<gene>_...__<len>`` (O antigen) plus ``tyr-O-2``/``tyr-O-9`` style
  special genes.

Licence reality (read before importing): SISTR's database is Apache-2.0 and may
be redistributed with attribution; SeqSero2's is GPL-2.0, so its content must
NOT travel with the MIT wheel — importing it produces a *local* database in a
datadir, which is the same relationship a user has with the upstream tool. The
generated ``info.json``/manifest carries the upstream licence, the source URL,
the conversion date and the objection clause.

Usage::

    # SISTR (dir or unpacked tarball root)
    python scripts/salmonella/import_upstream.py sistr \
        --source /path/to/SISTR_V_1.1.3_db --datadir ~/.local/share/gspec/db --name sal_sistr

    # SeqSero2 FASTA
    python scripts/salmonella/import_upstream.py seqsero2 \
        --source /path/to/H_and_O_and_specific_genes.fasta \\
        --formulas /path/to/serotype_table.csv \\
        --datadir ~/.local/share/gspec/db --name sal_seqsero

The formula table is required either way: SeqSero2 resolves serovar names in
code, gspec resolves them from data, so ``--formulas`` takes a CSV whose header
names a serovar column plus O/H1/H2 columns (case-insensitive; ``--formulas``
accepts SISTR's WHO-2007 CSV unchanged).
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections.abc import Iterator, Mapping, Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import cast

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from gspec.dbcodec import encode_seqid

HERE = Path(__file__).resolve().parent

FALLBACK_PHASE = "-"
#: Reference alleles of one antigen that are at least this identical are the same
#: evidence: keeping them all makes a reads table split its reads across several
#: references (each then misses the breadth floor) without adding resolution.
# Exact duplicates only. Collapsing at 99 % used to keep one representative per
# antigen, which silently deleted the allele a genome actually carries: the top
# hit then fell to a *sibling* antigen one SNP away (Enteritidis' fliC `g,m` lost
# to `g,q` at 99.93 %), and with `top_result()`-style scoring that sibling wins on
# bitscore noise. An exact allele must survive so the call can be perfect and the
# sibling cannot outrank it. The reads path is unaffected: the k-mer substrate
# already reduces each antigen to one representative.
REFERENCE_IDENTITY_FLOOR = 100.0
#: SISTR's ``{SEROGROUP,H1,H2}_*_SIMILARITY_GROUPS``, ported verbatim from
#: ``sistr/src/serovar_prediction/constants.py`` (SISTR is Apache-2.0; the
#: attribution in ``bundled.json`` names it). They are the upstream answer to
#: WKL bracket tokens: two tokens in a class are the same antigen, so a genome
#: whose allele matches one of them still resolves the row.
SIMILARITY_GROUPS = HERE / "sistr_similarity_groups.json"
#: Curated English -> Simplified Chinese serovar display names embedded into a
#: converted panel's ``serotype.json`` as ``serovar_names_zh`` (used by
#: ``gspec typing --serovar-lang zh``; names absent from the table stay English).
SEROVAR_NAMES_ZH = HERE / "serovar_names_zh.tsv"
#: SeqSero2 marks genes that only sharpen a call and must not become antigens
#: (e.g. the "not in 3,10" discriminator, or the O:1,3,19 short probe).
_SEQSERO2_SKIP = re.compile(r"not_in|partial$|_full$")


def _read_fasta(path: Path) -> Iterator[tuple[str, str]]:
    header: str | None = None
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header, chunks = line[1:].strip(), []
        else:
            chunks.append(line.strip().upper())
    if header is not None:
        yield header, "".join(chunks)


def _reference_ids(
    markers: dict[str, dict[str, list[str]]], sequences: dict[str, str]
) -> dict[str, dict[str, list[str]]]:
    """Assign deterministic gene ids: ``<family>_<antigen>``, then ``__2``, ``__3``.

    Numbering is per antigen in input order, so a rebuild produces the same ids
    (a global counter shifted them whenever an unrelated antigen changed). Two
    antigen names can sanitise to the same token; the later name (by sort order)
    gets a ``__g<n>`` prefix tag so both stay unique and stable.
    """
    bases: dict[str, list[str]] = {}
    for family, antigens in markers.items():
        for antigen in antigens:
            bases.setdefault(_gene_id(f"{family}_{antigen}"), []).append(antigen)
    tagged: dict[tuple[str, str], str] = {}
    for base, antigens in bases.items():
        for index, antigen in enumerate(sorted(antigens)):
            family = base.split("_", 1)[0]
            tagged[(family, antigen)] = base if index == 0 else f"{base}__g{index + 1}"
    out: dict[str, dict[str, list[str]]] = {}
    for family, antigens in markers.items():
        out[family] = {}
        for antigen, old_genes in antigens.items():
            prefix = tagged[(family, antigen)]
            ids = [prefix] + [f"{prefix}__{n}" for n in range(2, len(old_genes) + 1)]
            for new, old in zip(ids, old_genes, strict=True):
                sequences[new] = sequences.pop(old)
            out[family][antigen] = ids
    return out


def _gene_id(name: str) -> str:
    """A safe gspec gene id (no tabs/newlines, alias-free)."""
    cleaned = re.sub(r"[^A-Za-z0-9_.:-]+", "_", name.strip())
    return cleaned.strip("_") or "unnamed"


def _norm(text: str) -> str:
    """Collapse whitespace (upstream tokens carry trailing/double spaces)."""
    return " ".join(text.split())


def _sistr_antigen(record_id: str) -> str:
    return _norm(record_id.rsplit("|", 1)[-1])


def _seqsero2_antigen(record_id: str) -> tuple[str, str] | None:
    """(family, antigen) for one SeqSero2 record id, or None to skip it."""
    base = record_id.split("__")[0]
    if _SEQSERO2_SKIP.search(base):
        return None
    # SeqSero2 ids are ``<gene>_<antigen>_<strain>_<epitope>__<len>``; the
    # antigen is the one token right after the gene name (``fliC_g,m_...``).
    tokens = base.split("_")
    if tokens[0] == "fliC":
        return "h1", tokens[1]
    if tokens[0] == "fljB":
        return "h2", tokens[1]
    if base.startswith(("tyr-O-", "tyr_O-")):
        return "o", base.split("-", 2)[-1]
    reduced = re.sub(r"^O[-:]", "", base)
    reduced = re.sub(r"_(wzx|wzy|wzt|wba[A-Za-z]*|gene\d+).*$", "", reduced)
    if not reduced or not re.match(r"^[0-9]", reduced):
        return None
    return "o", reduced.replace("_", "")


def _detect_family(path: Path) -> str | None:
    stem = path.stem.lower()
    if stem.startswith("fljb"):
        return "h2"
    if stem.startswith("flic"):
        return "h1"
    if stem.startswith(("wzx", "wzy")):
        return "o"
    return None


def _detect_locus(path: Path) -> str | None:
    """The physical gene locus an upstream FASTQ file carries (``wzx``/``wzy``
    for the O family, ``fliC``/``fljB`` for the H families). The O family is the
    one place two loci share a serogroup name, and the engine ranks them
    separately before reconciling (SISTR's wzx/wzy consensus)."""
    stem = path.stem.lower()
    if stem.startswith("fljb"):
        return "fljB"
    if stem.startswith("flic"):
        return "fliC"
    if stem.startswith("wzx"):
        return "wzx"
    if stem.startswith("wzy"):
        return "wzy"
    return None


def _sistr_formulas(path: Path, *, subspecies: str | None) -> list[dict[str, str]]:
    """SISTR's WHO-2007 table as formula rows.

    Two SISTR semantics are preserved: ``subspecies`` narrows the rows (the
    antigen genes cannot decide the subspecies, so ``enterica`` is the default
    scope), and ``can_h2_be_missing`` adds a phase-off alias row so a genome
    caught in phase 2-off still resolves to the same serovar.
    """
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        rows: list[dict[str, str]] = []
        for row in reader:
            row_spp = (row.get("subspecies") or "").strip() or "enterica"
            if subspecies is not None and row_spp and row_spp != subspecies:
                # A table without the column (older exports, hand-made fixtures)
                # keeps every row rather than silently dropping all of them.
                continue
            serovar = (row.get("Serovar") or "").strip()
            if not serovar:
                continue
            o = (row.get("Serogroup") or FALLBACK_PHASE).strip() or FALLBACK_PHASE
            h1 = (row.get("H1") or FALLBACK_PHASE).strip() or FALLBACK_PHASE
            h2 = (row.get("H2") or FALLBACK_PHASE).strip() or FALLBACK_PHASE
            rows.append({"o": o, "h1": h1, "h2": h2, "serovar": serovar, "subspecies": row_spp})
            if (
                row.get("can_h2_be_missing") or ""
            ).strip().upper() == "TRUE" and h2 != FALLBACK_PHASE:
                rows.append(
                    {
                        "o": o,
                        "h1": h1,
                        "h2": FALLBACK_PHASE,
                        "serovar": serovar,
                        "subspecies": row_spp,
                    }
                )
    return rows


def _numeric_o(token: str) -> str:
    """One WHO O-antigen string reduced to the factors that identify the group.

    WKL bracket/parenthesis notation is optional sub-factor detail, the ``Vi``
    capsule antigen is not part of the O group, and the leading factor 1 is a
    separate antigen (O:1) that the table writes only on some rows — a group A
    row is sometimes ``1,2,12`` and sometimes ``2,12``. Stripping all three makes
    the remaining tokens comparable, which is what decides whether a serogroup
    letter has ONE numeric O or several.
    """
    stripped = re.sub(r"[\[\]{}()]", "", token.strip()).replace("Vi", "")
    parts = [part for part in stripped.split(",") if part]
    if len(parts) > 1 and parts[0] == "1":
        parts = parts[1:]
    return ",".join(parts)


def _serogroup_numeric_o(path: Path) -> dict[str, dict[str, str]]:
    """Subspecies -> serogroup letter -> numeric O antigen, **only when unambiguous**.

    The non-enterica subspecies are rendered as ``NUMERAL O:H1:H2`` (the
    Kauffmann-White convention) and a serogroup letter is NOT consistent across
    subspecies (enterica ``F`` is O:11, indica ``F`` is O:6,7), so the map is keyed
    by subspecies.

    A letter is mapped only when every one of its rows reduces to a single O
    formula (see :func:`_numeric_o`): **38 of 48 serogroups qualify** (``P`` is
    O:38, ``D1`` is 9,12, ``A`` is 2,12 …). The remaining 10 are genuinely
    multi-factor — ``C2-C3`` covers 6,8 / 8,20 / 8 / 6,8,20, ``G`` covers 13,22 and
    13,23 — and claiming one of them would be a guess, so they are left out and
    the engine keeps reporting the letter.
    """
    import csv as _csv

    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(_csv.DictReader(handle))
    by_subspecies: dict[str, dict[str, set[str]]] = {}
    for row in rows:
        group = (row.get("Serogroup") or "").strip()
        raw = (row.get("O_antigen") or "").strip()
        spp = (row.get("subspecies") or "enterica").strip() or "enterica"
        if not group or not raw:
            continue
        numeric = _numeric_o(raw)
        if numeric:
            by_subspecies.setdefault(spp, {}).setdefault(group, set()).add(numeric)
    return {
        spp: {group: next(iter(values)) for group, values in groups.items() if len(values) == 1}
        for spp, groups in by_subspecies.items()
    }


def _serovar_o(path: Path) -> dict[str, str]:
    """Serovar -> its Kauffmann-White O antigen formula (``"4,[5],12"``).

    The formula table keys only the serogroup letter, so an O formula that
    differs within a group (B is 4,12 / 4,5,12 / 4,12,27) cannot be read from
    it. This map carries the WHO row's own O string (brackets preserved) so the
    engine can report it **when the evidence pins one serovar**; an ambiguous
    call keeps the group letter (see `serotype_engine._final_formula`).
    Serovars whose rows disagree are omitted rather than guessed.
    """
    import csv as _csv

    by_serovar: dict[str, set[str]] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in _csv.DictReader(handle):
            serovar = (row.get("Serovar") or "").strip()
            raw = (row.get("O_antigen") or "").strip()
            if serovar and raw:
                by_serovar.setdefault(serovar, set()).add(raw)
    return {
        serovar: next(iter(values)) for serovar, values in by_serovar.items() if len(values) == 1
    }


def _formula_rows(path: Path) -> list[dict[str, str]]:
    """CSV rows normalized to ``{serovar, o, h1, h2}`` (header names guessed)."""
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise SystemExit(f"{path}: empty formula table")
        keys = {name.strip().lower(): name for name in reader.fieldnames}

        def pick(*candidates: str) -> str | None:
            for candidate in candidates:
                for lower, original in keys.items():
                    if candidate in lower:
                        return original
            return None

        serovar_col = pick("serovar")
        o_col = pick("serogroup", "o_antigen", "o antigen", "o group")
        h1_col = pick("h1", "phase 1", "antigen_h1")
        h2_col = pick("h2", "phase 2", "antigen_h2")
        if serovar_col is None or o_col is None or h1_col is None or h2_col is None:
            raise SystemExit(
                f"{path}: could not find serovar/O/H1/H2 columns in {reader.fieldnames}"
            )
        rows = []
        for row in reader:
            serovar = (row.get(serovar_col) or "").strip()
            if not serovar:
                continue
            rows.append(
                {
                    "serovar": serovar,
                    "o": (row.get(o_col) or FALLBACK_PHASE).strip() or FALLBACK_PHASE,
                    "h1": (row.get(h1_col) or FALLBACK_PHASE).strip() or FALLBACK_PHASE,
                    "h2": (row.get(h2_col) or FALLBACK_PHASE).strip() or FALLBACK_PHASE,
                }
            )
        return rows


def curated_reference_entries(
    references: Sequence[Mapping[str, str]],
) -> list[dict[str, str]]:
    """One ``references`` entry per distinct publication behind curated references."""
    entries: dict[str, dict[str, str]] = {}
    for reference in references:
        entry = entries.setdefault(
            str(reference["citation"]),
            {"citation": str(reference["citation"]), "note": "gspec-curated antigen"},
        )
        antigen = f"{reference['family']} {reference['antigen']}"
        if antigen not in entry["note"]:
            entry["note"] += ("" if entry["note"].endswith("antigen") else ",") + f" {antigen}"
    for entry in entries.values():
        entry["note"] += " reference(s) taken from INSDC records"
    return list(entries.values())


def curated_reference_caveats(references: Sequence[Mapping[str, str]]) -> list[str]:
    """The caveat that says which references are gspec's and how far each sits
    from the nearest antigen the upstream database declares."""
    if not references:
        return []
    described = []
    for reference in references:
        text = f"{reference['family']} {reference['antigen']} ({reference['accession']}"
        if reference.get("serovar"):
            text += f", {reference['serovar']}"
        if reference.get("note"):
            text += f"; {reference['note']}"
        described.append(text + ")")
    return [
        f"{len(references)} antigen reference(s) are gspec-curated, not upstream — INSDC"
        " records, no restrictions on use or redistribution: "
        + "; ".join(described)
        + ". Each note gives the measured distance to the nearest antigen declared"
        " upstream: a reference inside the 1 % ranking margin names its antigen only"
        " through the allele-sketch tie-break, at reduced confidence."
    ]


def _write_bundle_metadata(
    dest: Path,
    *,
    name: str,
    source_label: str,
    licence: str,
    source_url: str,
    attribution: str,
    unreachable_serovars: set[str] | None = None,
    unreachable_rows: int | None = None,
    supplement: tuple[int, list[str], str] | None = None,
    curated_references: Sequence[Mapping[str, str]] | None = None,
    dbtype: str = "nucl",
    sketch_library: str = "",
    has_serovar_names_zh: bool = False,
) -> None:
    """``bundled.json`` + ``screen.json``: make ``dest`` a wheel-eligible bundle.

    Only valid for an upstream dataset whose licence permits redistribution
    (AGENTS.md §6 gate 1/2); the attribution is kept verbatim because the
    Apache-2.0 NOTICE requirement travels with a conversion of the content.
    """
    existing_sketch = ""
    bundled_path = dest / "bundled.json"
    if bundled_path.is_file():
        try:
            existing = json.loads(bundled_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            existing = {}
        if isinstance(existing, dict):
            existing_sketch = str(existing.get("sketch_library") or "")
    payload: dict[str, object] = {
        "name": name,
        "description": f"{source_label}: O/H antigen panel with its formula table",
        "vendor": f"converted from {source_label}",
        "dbtype": dbtype,
        "kind": "gene",
        "snapshotted": datetime.now(UTC).strftime("%Y-%m-%d"),
        "license": licence,
        "attribution": attribution,
        "note": (
            f"Converted by gspec's scripts/salmonella/import_upstream.py from"
            f" {source_url} (retrieved "
            f"{datetime.now(UTC).strftime('%Y-%m-%d')}). The antigen references"
            " and the O:H1:H2 formula table are the upstream project's data,"
            " converted to gspec/v1 records and gspec.serotype/2; gspec claims"
            " no authorship of the content and does not imply upstream"
            " endorsement of this conversion."
        ),
        "guidance": {
            "references": [
                {
                    "citation": (
                        "Yoshida CE, Kruczkiewicz P, Laing CR, Lingohr EJ,"
                        " Gannon VPJ, Nash JHE, Taboada EN. The Salmonella In"
                        " Silico Typing Resource (SISTR): an open"
                        " web-accessible tool for rapidly typing and"
                        " subtyping draft microbial genomes. PLoS One."
                        " 2016;11(8):e0160528."
                    ),
                    "doi": "10.1371/journal.pone.0160528",
                    "note": (
                        "SISTR: the antigen references and the"
                        " O:H1:H2 formula table this database was"
                        " converted from."
                    ),
                },
                {
                    "citation": (
                        "Grimont PAD, Weill FX. Antigenic formulae of the"
                        " Salmonella serovars (Kauffmann-White-Le Minor"
                        " scheme), WHO Collaborating Centre for Reference and"
                        " Research on Salmonella, Institut Pasteur."
                    ),
                    "note": (
                        "The antigenic-formula scheme the table encodes"
                        " (9th edition, 2007); bracket and parenthesis"
                        " notation in the tokens is the scheme's."
                    ),
                },
                *curated_reference_entries(curated_references or ()),
            ],
            "caveats": [
                "Converted upstream data: see `attribution` for the upstream"
                " project, version and URL.",
                *(
                    [
                        "serovar_names_zh is a gspec-curated display-name table"
                        " (English -> Simplified Chinese) added for"
                        " `gspec typing --serovar-lang zh`; it is not upstream"
                        " content."
                    ]
                    if has_serovar_names_zh
                    else []
                ),
                "Antigen determination is a ranking step: a margin below the"
                " measured gap between near-identical alleles is required, so"
                " re-calibrate after an upstream refresh.",
                *(
                    [
                        str(
                            unreachable_rows
                            if unreachable_rows is not None
                            else len(unreachable_serovars)
                        )
                        + f" upstream serovar rows ({len(unreachable_serovars)} serovars)"
                        " carry"
                        " an antigen without a reference sequence; they are"
                        " kept, marked `unreachable`, and can never be called: "
                        + ", ".join(sorted(unreachable_serovars)[:10])
                        + ("…" if len(unreachable_serovars) > 10 else "")
                    ]
                    if unreachable_serovars
                    else []
                ),
                *(
                    [
                        f"{supplement[0]} formula row(s) are gspec-curated, not"
                        f" upstream: {supplement[2]} ({', '.join(supplement[1])})."
                        " They follow the upstream rows, so a formula the two"
                        " share keeps its upstream serovar as the call."
                    ]
                    if supplement
                    else []
                ),
                *curated_reference_caveats(curated_references or ()),
            ],
        },
    }
    sketch = sketch_library or existing_sketch
    if sketch:
        payload["sketch_library"] = sketch
    bundled_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    (dest / "screen.json").write_text(
        json.dumps(
            {
                # screen/2 is required for the evidence-model knobs: under the
                # /1 schema `dedup`/`coverage` are not part of the document and
                # were silently ignored, so the panel still deduped per query and
                # dropped sibling antigen references (measured: H2 vanished on
                # real genomes and group-B calls landed on monophasic rows).
                "schema": "gspec.screen/2",
                # An antigen panel is a set of near-identical references: the
                # default per-query dedup would keep only the best-matching
                # sibling and hide the rest, so the family candidates collapse to
                # one name (measured on real genomes: H2 vanished and group-B
                # calls landed on monophasic rows). Subject dedup keeps every
                # reference's own HSPs, which is what the ranking step needs.
                #
                # ``coverage: union`` is not optional either. The parity path
                # passes ``-culling_limit 1``, which keeps one HSP per *query
                # interval*; on a panel where dozens of references align to one
                # locus that silently reduced 1552 HSPs to 1 (measured on
                # Enteritidis: only ``h1_g_q`` survived and ``g,m`` -- the allele
                # the genome actually carries at 100 % identity -- was dropped).
                # Union coverage drops culling and aggregates per subject.
                "contigs": {
                    "minid": 80.0,
                    # Screen LOW and let the serotype document decide presence:
                    # antigen genes sit in repeat-rich regions, so short-read
                    # assemblies break them across contigs. A real D1 genome held
                    # wzx at 99.85 % identity over 52 % union coverage (split
                    # across contig00291/contig00348) and a 60 % screen floor
                    # silently erased the serogroup. `serotype.json` carries the
                    # strict floor plus a near-identity partial rule
                    # (partial_coverage_floor/partial_identity_floor).
                    "mincov": 45.0,
                    "coverage": "union",
                    "merge_fragments": False,
                    "dedup": "subject",
                    # Anchored allele sketches: the alignment-free evidence the
                    # serotype ranker uses to break near-ties. Measured on 60
                    # genomes: 78.7 % -> 94.7 % agreement with SISTR's H tokens.
                    "allele_sketch": True,
                },
                "reads": {"min_breadth": 60.0, "min_identity": 80.0},
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


#: Upstream similarity-group typos, corrected at import time and recorded here so
#: the deviation from SISTR's constants is deliberate and auditable. Each entry is
#: (family, token as upstream spells it, token it should be).
SIMILARITY_GROUP_FIXES: tuple[tuple[str, str, str], ...] = (
    # SISTR's H1 group spells the last member 'g,s,tg,t' (a concatenation slip), so
    # `g,[s],t` never reaches the rows keyed `g,s,t` — measured on an in-house
    # genome whose h1 is `g,[s],t`: the expected token had no reachable row.
    ("h1", "g,s,tg,t", "g,s,t"),
)


def _apply_group_fixes(groups: dict[str, list[list[str]]]) -> None:
    """Rewrite the known upstream typos in place."""
    fixed = 0
    for family, wrong, right in SIMILARITY_GROUP_FIXES:
        for group in groups.get(family, []):
            if wrong in group:
                group[group.index(wrong)] = right
                fixed += 1
    if fixed:
        print(f"  corrected {fixed} upstream similarity-group typo(s)")


#: Serovar labels the panel renames at import time, recorded here so the deviation
#: from the upstream table is deliberate and auditable: ``upstream label -> (name,
#: WHO O formula)``. SISTR's table carries ``1,4,[5],12:i:-`` — the monophasic
#: variant of Typhimurium — under its own formula as the serovar name, so the call
#: read as a bare formula while the literature, RefSeq's label and SISTR's own
#: output all say Typhimurium (measured on 18,970 RefSeq assemblies: 1,710 carry
#: this formula, the most common single call after the major serovars). The O is
#: the Typhimurium row's (factor 1 is lysogenic), so the rename leaves the
#: formula column as it was.
SEROVAR_RENAMES: dict[str, tuple[str, str]] = {
    "I 1,4,[5],12:i:-": ("Typhimurium monophasic variant", "_1_,4,[5],12"),
}

#: Serovar labels the panel drops instead of renaming. ``1,4,[5],12:b:-`` has no
#: Kauffmann-White name: the gntR/STM3356 d-tartrate allele decides between
#: *Paratyphi B var. Java* (dt+) and the classical *Paratyphi B* (dt-), and the
#: ``variant_checks`` block names the call before the table is read. Keeping the
#: placeholder row let it win by declaration order and tie with Schleissheim
#: (4,12,27:b:-), whose O:27 factor this panel's serogroup key cannot see.
SEROVAR_DROPS: frozenset[str] = frozenset({"I 1,4,[5],12:b:-", "Schleissheim"})


def _apply_serovar_renames(document: dict[str, object]) -> int:
    """Rename the curated serovar labels everywhere the document keys on them.

    The formula row is only the first place: ``special_checks`` and the
    ``naming_priority`` rules name serovars too, and a check left keyed on the
    old label would silently never fire. ``serovar_o`` gains the new name with
    the WHO O from the table above.
    """

    def named(label: str) -> str:
        target = SEROVAR_RENAMES.get(label)
        return target[0] if target is not None else label

    renamed = 0
    for row in document.get("formulas", []):
        if row["serovar"] in SEROVAR_RENAMES:
            row["serovar"] = named(row["serovar"])
            renamed += 1
    for check in document.get("special_checks", []):
        check["serovar"] = named(check["serovar"])
    for rule in document.get("naming_priority", []):
        if "primary" in rule:
            rule["primary"] = named(rule["primary"])
        if "others" in rule:
            rule["others"] = [named(other) for other in rule["others"]]
    serovar_o = document.get("serovar_o")
    if isinstance(serovar_o, dict):
        for old, (name, who_o) in SEROVAR_RENAMES.items():
            if old in serovar_o and old != name:
                # Keep the entry where the upstream label stood, so a rebuild
                # reorders nothing.
                serovar_o = {name if key == old else key: value for key, value in serovar_o.items()}
                document["serovar_o"] = serovar_o
            serovar_o[name] = who_o
    names_zh = document.get("serovar_names_zh")
    if isinstance(names_zh, dict):
        table = cast("dict[str, str]", names_zh)
        for old, (name, _who_o) in SEROVAR_RENAMES.items():
            if old in table:
                value = table.pop(old)
                table.setdefault(name, value)
    return renamed


def _merge_cross_labels(
    groups: dict[str, list[list[str]]], cross_labels: Path
) -> dict[str, list[list[str]]]:
    """Fold audited cross-labelled classes into the similarity groups.

    A pair of labels that cannot be told apart by k-mer containment (`g,q` versus
    `g,m,q`, `i` versus `g,t`) must land in one widening class, otherwise the
    top-scoring name's rows are the only ones reachable and a genome carrying the
    sibling name loses its serovar rows entirely.
    """
    audited = json.loads(cross_labels.read_text(encoding="utf-8"))
    added = 0
    for family, classes in audited["groups"].items():
        existing = [list(group) for group in groups.get(family, [])]
        for component in classes:
            members = [name for name in component if name]
            if len(members) < 2:
                continue
            overlapped = [group for group in existing if set(group) & set(members)]
            merged = set(members)
            for group in overlapped:
                merged.update(group)
                existing.remove(group)
            existing.append(sorted(merged))
            added += 1
        groups[family] = existing
    print(f"  cross-labelled classes merged: {added}")
    return groups


def _add_o_discriminators(
    document: Path,
    markers: dict[str, dict[str, list[str]]],
    pairs: list[tuple[str, str, str]],
) -> list[dict[str, object]]:
    """Add the SNP-level O discriminators and return their ``serotype/2`` blocks.

    Each pair (A/D1 on `rfbS`, D1/D2 on `wbaV`) is a set of standalone records,
    never antigen entries: they must not widen the O family's candidate list or
    be reported as an antigen. The engine only consults a pair when the O tie
    actually spans its names. A group may carry several alleles (a group's own
    diversity can rival the between-group gap), and the engine scores by the
    best of them.
    """
    spec = json.loads(document.read_text(encoding="utf-8"))
    # Accept both the list shape (``pairs``) and the legacy single-pair shape.
    raw_pairs = spec.get("pairs")
    if raw_pairs is None:
        raw_pairs = [
            {
                "name": spec.get("name", ""),
                "min_gap_pct": spec.get("min_gap", 0.5),
                "min_coverage": 60.0,
                "note": spec.get("description", ""),
                "favours": spec["favours"],
                "references": spec["references"],
            }
        ]
    blocks: list[dict[str, object]] = []
    for pair in raw_pairs:
        favours: dict[str, list[str]] = {}
        for reference in pair["references"]:
            gene = reference["gene_id"]
            pairs.append(
                (gene, f"discriminator:{reference.get('gene', '')}", reference["sequence"])
            )
            # ``favours`` in the source document is group -> gene ids; the engine
            # block wants antigen (= group) -> gene ids, so the group keys over.
            favours.setdefault(reference["group"], []).append(gene)
        blocks.append(
            {
                "name": pair.get("name", ""),
                "favours": favours,
                "min_gap_pct": pair["min_gap_pct"],
                "min_coverage": pair.get("min_coverage", 60.0),
                "note": pair.get("note", ""),
            }
        )
    return blocks


def _add_o_subfactor(
    document: Path,
    pairs: list[tuple[str, str, str]],
) -> tuple[
    dict[str, object],
    list[dict[str, object]],
    list[dict[str, object]],
    dict[str, object] | None,
]:
    """Add the O:22/O:23 sub-factor and special-gene markers to ``pairs``.

    Like the O9/O2 discriminator, these are standalone records, never antigen
    entries. The document carries the gene ids directly (``o22_genes``/
    ``o23_genes`` and ``special_checks`` reference them), so this only injects
    the sequences and returns the engine-facing blocks (``o_subfactor`` and
    ``special_checks`` separately, matching the serotype/2 shape).
    """
    spec = json.loads(document.read_text(encoding="utf-8"))
    for reference in spec["references"]:
        gene = reference["gene"]
        label = (
            f"discriminator:{gene}"
            if gene.startswith("o_disc_")
            else f"special:{gene.removeprefix('special_')}"
        )
        pairs.append((gene, label, reference["sequence"]))
    subfactor = {
        "o22_genes": spec["o22_genes"],
        "o23_genes": spec["o23_genes"],
        "pairs": spec["pairs"],
        "min_gap": spec["min_gap"],
        "note": spec["description"],
    }
    special_checks = spec["special_checks"]
    variant_checks = spec.get("variant_checks", [])
    snp = spec.get("snp")
    return subfactor, special_checks, variant_checks, snp


def _read_naming_priority(path: Path) -> list[dict[str, object]]:
    """The curated nomenclature preferences, as the ``serotype/2`` block."""
    spec = json.loads(path.read_text(encoding="utf-8"))
    rules: list[dict[str, object]] = []
    for rule in spec["rules"]:
        rules.append(
            {
                "primary": rule["primary"],
                "others": list(rule["others"]),
                "report": rule.get("report", "primary"),
                "scope": rule.get("scope", "any"),
                "formula": rule.get("formula", ""),
                "note": rule.get("note", ""),
                "evidence": list(rule.get("evidence", [])),
            }
        )
    return rules


def _read_serovar_names_zh(path: Path) -> dict[str, str]:
    """The curated two-column ``en<TAB>zh`` serovar display-name table."""
    lines = path.read_text(encoding="utf-8").splitlines()
    rows = [line for line in lines if line.strip() and not line.startswith("#")]
    reader = csv.DictReader(rows, delimiter="\t")
    missing = [column for column in ("en", "zh") if column not in (reader.fieldnames or ())]
    if missing:
        raise SystemExit(f"{path}: missing column(s) {missing}; expected ['en', 'zh']")
    table: dict[str, str] = {}
    for row in reader:
        en = (row.get("en") or "").strip()
        zh = (row.get("zh") or "").strip()
        if not en or not zh:
            raise SystemExit(f"{path}: every row needs both en and zh names")
        if en in table and table[en] != zh:
            raise SystemExit(f"{path}: duplicate conflicting entry for {en!r}")
        table[en] = zh
    if not table:
        raise SystemExit(f"{path}: no serovar names declared")
    return table


def _optional_serovar_names_zh(path: Path | None) -> dict[str, str]:
    """Explicit table (must exist) or the bundled curation table when present."""
    if path is not None:
        return _read_serovar_names_zh(path)
    return _read_serovar_names_zh(SEROVAR_NAMES_ZH) if SEROVAR_NAMES_ZH.is_file() else {}


def _named_serovars(document: Mapping[str, object]) -> set[str]:
    """Every serovar name a document can put in a call, for filtering the map."""
    names: set[str] = set()
    for row in cast("list[dict[str, object]]", document.get("formulas") or []):
        names.add(str(row["serovar"]))
    for check in cast("list[dict[str, object]]", document.get("special_checks") or []):
        names.add(str(check["serovar"]))
    for rule in cast("list[dict[str, object]]", document.get("naming_priority") or []):
        if "primary" in rule:
            names.add(str(rule["primary"]))
        names.update(str(other) for other in cast("list[object]", rule.get("others") or []))
    for check in cast("list[dict[str, object]]", document.get("variant_checks") or []):
        names.add(str(check["positive"]))
        names.add(str(check["negative"]))
    return names


def _write_database(
    *,
    name: str,
    source_label: str,
    licence: str,
    source_url: str,
    markers: dict[str, dict[str, list[str]]],
    formulas: Sequence[Mapping[str, object]],
    dest: Path,
    supplement_note: str | None = None,
    curated_note: str | None = None,
    emit_manifest: bool = True,
    neighbours: Mapping[str, object] | None = None,
    similarity_groups: dict[str, list[list[str]]] | None = None,
    o_discriminator: dict[str, object] | None = None,
    o_discriminators: list[dict[str, object]] | None = None,
    o_subfactor: dict[str, object] | None = None,
    special_checks: list[dict[str, object]] | None = None,
    variant_checks: list[dict[str, object]] | None = None,
    snp: dict[str, object] | None = None,
    o_numeric: dict[str, str] | None = None,
    serovar_o: dict[str, str] | None = None,
    gene_locus: dict[str, str] | None = None,
    naming_priority: list[dict[str, object]] | None = None,
    serovar_names_zh: Mapping[str, str] | None = None,
) -> None:
    """Write ``sequences`` + ``serotype.json`` + ``info.json`` for one database."""
    dest.mkdir(parents=True, exist_ok=True)
    families = [
        {
            "key": key,
            "entries": _family_entries(key, markers[key], gene_locus),
        }
        for key in ("o", "h1", "h2")
        if markers.get(key)
    ]
    document = {
        "schema": "gspec.serotype/2",
        "name": name,
        "control_gene": None,
        "identity_floor": 80.0,
        "coverage_floor": 60.0,
        "margin": 0.01,
        "antigens": families,
        "formulas": formulas,
        **({"neighbours": dict(neighbours)} if neighbours else {}),
        **({"similarity_groups": similarity_groups} if similarity_groups else {}),
        **({"o_discriminator": o_discriminator} if o_discriminator else {}),
        **({"o_discriminators": o_discriminators} if o_discriminators else {}),
        **({"o_subfactor": o_subfactor} if o_subfactor else {}),
        **({"special_checks": special_checks} if special_checks else {}),
        **({"variant_checks": variant_checks} if variant_checks else {}),
        **({"o_numeric": o_numeric} if o_numeric else {}),
        **({"serovar_o": serovar_o} if serovar_o else {}),
        **({"naming_priority": naming_priority} if naming_priority else {}),
        **({"serovar_names_zh": dict(serovar_names_zh)} if serovar_names_zh else {}),
        "fallback": "Not Salmonella",
        "unresolved": "Salmonella subsp. enterica (no antigen set resolved)",
        "partial": "Salmonella {formula} (serovar not in the formula table)",
    }
    renamed = _apply_serovar_renames(document)
    if renamed:
        labels = ", ".join(f"{old!r} -> {name!r}" for old, (name, _o) in SEROVAR_RENAMES.items())
        print(f"  renamed {renamed} curated serovar label(s): {labels}")
    names_zh = document.get("serovar_names_zh")
    if isinstance(names_zh, dict):
        named = _named_serovars(document)
        kept = {
            key: value for key, value in cast("dict[str, str]", names_zh).items() if key in named
        }
        if kept:
            document["serovar_names_zh"] = kept
        else:
            document.pop("serovar_names_zh", None)
    (dest / "serotype.json").write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    if snp is not None:
        (dest / "snp.json").write_text(json.dumps(snp, indent=2) + "\n", encoding="utf-8")
    note = (
        f"Converted by scripts/salmonella/import_upstream.py on"
        f" {datetime.now(UTC).strftime('%Y-%m-%d')} from {source_url}."
        f" Upstream licence: {licence}. This is a converted copy, not"
        " gspec-curated content: verify the upstream terms before"
        " redistributing it."
        + (f" {supplement_note}" if supplement_note else "")
        + (f" {curated_note}" if curated_note else "")
        + " Formula rows marked unreachable carry an antigen without a"
        " reference sequence: kept for their name, never called."
        " If any author or rights holder objects to"
        " the use or redistribution of this database, please contact"
        " indexofire@gmail.com and the content will be removed or"
        " adjusted promptly upon verification."
    )
    (dest / "info.json").write_text(
        json.dumps(
            {
                "schema": "gspec.dbinfo/1",
                "name": name,
                "description": (
                    f"{source_label}:"
                    f" {sum(len(genes) for fam in markers.values() for genes in fam.values())}"
                    f" antigen references for"
                    f" {sum(len(fam) for fam in markers.values())} antigens,"
                    f" {len(formulas)} serovar formulas"
                ),
                "vendor": f"converted from {source_label}",
                "note": note,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    if emit_manifest:
        from gspec.db.build import sha256_file
        from gspec.formats.json import utc_timestamp
        from gspec.records import Manifest, count_records, write_manifest

        manifest = Manifest(
            name=name,
            source_urls=(source_url,),
            fetched_at=utc_timestamp(datetime.now(UTC)),
            sha256=sha256_file(dest / "sequences"),
            n_records=count_records(dest / "records.jsonl"),
            dbtype="nucl",
            kind="gene",
            license=licence or None,
            note=note,
        )
        write_manifest(manifest, dest / "gspec-manifest.json")
    print(
        f"{name}:"
        f" {sum(len(genes) for fam in markers.values() for genes in fam.values())} refs,"
        f" {sum(len(fam) for fam in markers.values())} antigens,"
        f" {len(formulas)} formulas"
    )


def _collapse_references(
    markers: dict[str, dict[str, list[str]]],
    sequences: dict[str, str],
    *,
    floor: float = REFERENCE_IDENTITY_FLOOR,
) -> tuple[dict[str, dict[str, list[str]]], dict[str, str]]:
    """Drop near-identical references of the same antigen (keep the longest).

    The floor defaults to 100 %, i.e. only exact duplicates of one antigen are
    dropped. Anything looser deletes the allele a genome carries and hands the
    call to a sibling antigen that differs by a SNP (see the floor constant); the
    *reads* path is not a reason to collapse, because the k-mer substrate already
    keeps one representative per antigen.
    """
    import difflib

    # A 15-mer containment prefilter (0.99 ** 15 ~= 0.86) rejects the clearly
    # different pairs before the quadratic alignment, which took the whole panel
    # from minutes to seconds; the survivors are confirmed by alignment.
    prefilter_k = 15
    prefilter_floor = (floor / 100.0) ** prefilter_k

    def fingerprints(sequence: str) -> set[str]:
        return {
            sequence[i : i + prefilter_k]
            for i in range(len(sequence) - prefilter_k + 1)
            if set(sequence[i : i + prefilter_k]) <= set("ACGT")
        }

    kept_markers: dict[str, dict[str, list[str]]] = {key: {} for key in markers}
    kept_sequences: dict[str, str] = {}
    dropped = 0
    for family, antigens in markers.items():
        for antigen, genes in antigens.items():
            keep: list[str] = []
            prints: dict[str, set[str]] = {}
            for gene in sorted(genes, key=lambda name: len(sequences[name]), reverse=True):
                sequence = sequences[gene]
                print_set = fingerprints(sequence)
                near = [
                    other
                    for other in keep
                    if prints[other]
                    and len(print_set & prints[other]) / len(print_set | prints[other])
                    >= prefilter_floor
                ]
                if any(
                    difflib.SequenceMatcher(
                        None, sequence, sequences[other], autojunk=False
                    ).ratio()
                    * 100.0
                    >= floor
                    for other in near
                ):
                    dropped += 1
                    continue
                keep.append(gene)
                prints[gene] = print_set
                kept_sequences[gene] = sequence
            kept_markers[family][antigen] = keep
    print(
        f"  references: {sum(len(v) for fam in markers.values() for v in fam.values())}"
        f" -> {len(kept_sequences)} (collapsed {dropped} at >={floor:.0f}% identity)"
    )
    return kept_markers, kept_sequences


def _renumber(
    markers: dict[str, dict[str, list[str]]],
    sequences: dict[str, str],
    loci: dict[str, str] | None = None,
) -> (
    tuple[dict[str, dict[str, list[str]]], list[tuple[str, str, str]]]
    | tuple[dict[str, dict[str, list[str]]], list[tuple[str, str, str]], dict[str, str]]
):
    """Compact gene ids after collapsing: ``<family>_<antigen>``, ``__2``, ``__3``.

    The pre-collapse numbering left gaps (``h2_1_2__65``) because it counted the
    upstream records that were then dropped; renumbering the survivors keeps the
    ids short and stable for a given input. When ``loci`` is given it is
    re-keyed alongside (``new gene id -> locus``).
    """
    markers_out: dict[str, dict[str, list[str]]] = {}
    pairs: list[tuple[str, str, str]] = []
    loci_out: dict[str, str] = {}
    for family, antigens in markers.items():
        markers_out[family] = {}
        used: set[str] = set()
        bases = {_gene_id(f"{family}_{antigen}"): antigen for antigen in antigens}
        collisions = {
            base: sorted(name for name, other in bases.items() if other == antigen)
            for base, antigen in bases.items()
            if sum(1 for other in bases.values() if other == antigen) > 1
        }
        for antigen, genes in antigens.items():
            base = _gene_id(f"{family}_{antigen}")
            if base in collisions:
                position = collisions[base].index(antigen)
                base = base if position == 0 else f"{base}__g{position + 1}"
            ids = [base] + [f"{base}__{n}" for n in range(2, len(genes) + 1)]
            # Last line of defence: an antigen name can sanitise onto another
            # name's id even after the collision tag above.
            for position, gene_id in enumerate(ids):
                unique = gene_id
                suffix = 2
                while unique in used:
                    unique = f"{gene_id}__u{suffix}"
                    suffix += 1
                used.add(unique)
                ids[position] = unique
            markers_out[family][antigen] = ids
            for gene, new in zip(genes, ids, strict=True):
                sequences[new] = sequences[gene]
                pairs.append((new, antigen, sequences[new]))
                if loci is not None and gene in loci:
                    loci_out[new] = loci[gene]
    return (markers_out, pairs, loci_out) if loci is not None else (markers_out, pairs)


def _unreachable_families(
    markers: dict[str, dict[str, list[str]]],
    row: Mapping[str, object],
    groups: Mapping[str, list[list[str]]] | None = None,
) -> list[str]:
    """The families of a formula row whose token no genome can resolve.

    A token is resolvable when it is an antigen with a reference sequence or
    sits in a similarity class that has one (the lookup's widening can then
    reach it); ``-`` is what an absent phase reads as. Anything else is never
    read, so a row that needs it can never be called.
    """
    known = {key: set(family) | {FALLBACK_PHASE} for key, family in markers.items()}

    def reachable(family: str, token: str) -> bool:
        if token in known[family]:
            return True
        return any(
            token in group and any(member in known[family] for member in group)
            for group in (groups or {}).get(family, [])
        )

    return [
        family
        for family in ("o", "h1", "h2")
        if not reachable(family, str(row.get(family) or FALLBACK_PHASE))
    ]


def _mark_unreachable(
    markers: dict[str, dict[str, list[str]]],
    rows: Sequence[Mapping[str, object]],
    *,
    groups: Mapping[str, list[list[str]]] | None = None,
) -> tuple[list[dict[str, object]], set[str]]:
    """Mark, not drop: every formula row is kept, and one whose token has no
    reference sequence carries ``unreachable`` with the families concerned.

    Such a row can never fire, so shipping it used to be called dead weight and
    it was dropped. But dropping it made the serovar vanish from the panel and
    from everything that reads names from it: staged-library label rules, alias
    resolution, the ``serovar_o`` backfill. It is kept now — the name stays
    known and the gap stays visible — and the engine cannot reach it because an
    unresolvable token is never read. The serovars concerned are returned for
    the report.
    """
    marked: list[dict[str, object]] = []
    unreachable: set[str] = set()
    for row in rows:
        families = _unreachable_families(markers, row, groups)
        clean = {key: value for key, value in row.items() if key != "unreachable"}
        if families:
            unreachable.add(str(row["serovar"]))
            clean["unreachable"] = families
        marked.append(clean)
    return marked, unreachable


def _report_reachability(
    markers: dict[str, dict[str, list[str]]],
    rows: Sequence[Mapping[str, object]],
    *,
    groups: Mapping[str, list[list[str]]] | None = None,
) -> None:
    """How many formula rows a genome can actually reach, so that the rows
    which never fire are counted and shown, not carried in silence."""
    total = len(rows)
    if total == 0:
        print("  formula rows: 0 (the table produced no rows — check the input columns)")
        return
    dead = [row for row in rows if _unreachable_families(markers, row, groups)]
    callable_rows = total - len(dead)
    print(f"  formula rows: {total} callable: {callable_rows} ({100 * callable_rows / total:.1f}%)")
    if dead:
        sample = sorted(
            {(str(row["o"]), str(row["h1"]), str(row["h2"]), str(row["serovar"])) for row in dead}
        )
        print(f"  kept but unreachable (marked, never called), e.g. {sample[:5]}")


SUPPLEMENT_COLUMNS = ("serovar", "serogroup", "o_antigen", "h1", "h2")


def _supplement_rows(path: Path) -> tuple[list[dict[str, object]], dict[str, str], str]:
    """A curated supplement to the upstream table, as formula rows.

    A tab-separated table with the columns ``serovar``, ``serogroup`` (spelled
    the way the panel keys O groups: SISTR's letters), ``o_antigen`` (the
    scheme's own O formula, brackets preserved, for ``serovar_o``), ``h1`` and
    ``h2``. Lines starting with ``#`` are comments; a ``# source:`` line is
    required and travels into the bundle's note, because these rows are
    gspec-curated content and their provenance must be on record.
    """
    lines = path.read_text(encoding="utf-8").splitlines()
    source = next(
        (line[len("# source:") :].strip() for line in lines if line.startswith("# source:")), ""
    )
    if not source:
        raise SystemExit(f"{path}: no '# source:' line; the supplement's provenance must be stated")
    reader = csv.DictReader([line for line in lines if not line.startswith("#")], delimiter="\t")
    missing = [column for column in SUPPLEMENT_COLUMNS if column not in (reader.fieldnames or ())]
    if missing:
        raise SystemExit(f"{path}: missing column(s) {missing}; expected {SUPPLEMENT_COLUMNS}")
    rows: list[dict[str, object]] = []
    o_of: dict[str, str] = {}
    for line in reader:
        serovar = (line.get("serovar") or "").strip()
        if not serovar:
            continue
        serogroup = (line.get("serogroup") or "").strip()
        if not serogroup:
            raise SystemExit(f"{path}: {serovar}: empty serogroup")
        rows.append(
            {
                "o": serogroup,
                "h1": (line.get("h1") or FALLBACK_PHASE).strip() or FALLBACK_PHASE,
                "h2": (line.get("h2") or FALLBACK_PHASE).strip() or FALLBACK_PHASE,
                "serovar": serovar,
                "subspecies": "enterica",
            }
        )
        o_of[serovar] = (line.get("o_antigen") or "").strip()
    return rows, o_of, source


#: A curated antigen reference's required keys: the family and antigen it proves, the
#: sequence, the record it was taken from (``insdc:<accession>``), what that record is,
#: and the publication it comes from. ``serovar`` (the reference strain's) and ``note``
#: (the measured distance to the nearest declared antigen) are optional and travel
#: into the bundle's caveat.
ANTIGEN_REFERENCE_KEYS = ("family", "antigen", "sequence", "accession", "source", "citation")
ANTIGEN_REFERENCE_OPTIONAL = ("serovar", "note")


def _antigen_references(path: Path) -> list[dict[str, str]]:
    """Curated antigen references that may ride the wheel (``gspec.antigen_references/1``).

    A JSON document listing reference sequences gspec itself selected for an
    antigen the upstream databases carry no reference for, each with the INSDC
    record (or genome assembly) it was taken from, the serovar it characterises
    and the publication. INSDC records carry no restrictions on use or
    redistribution, so — unlike ``--extra-refs`` — these are allowed with
    ``--bundle``; ``source`` and ``citation`` travel into the bundle's note,
    because these records are gspec-curated content and their provenance must
    be on record. The gene id is not the document's to choose: it follows the
    family, the antigen and the antigen's existing references, like every other.
    """
    document = json.loads(path.read_text(encoding="utf-8"))
    if document.get("schema") != "gspec.antigen_references/1":
        raise SystemExit(f"{path}: schema must be gspec.antigen_references/1")
    references: list[dict[str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    for index, raw in enumerate(document.get("references", []), 1):
        missing = [key for key in ANTIGEN_REFERENCE_KEYS if not str(raw.get(key) or "").strip()]
        if missing:
            raise SystemExit(f"{path}: reference {index}: missing {missing}")
        reference = {key: str(raw[key]).strip() for key in ANTIGEN_REFERENCE_KEYS}
        reference.update(
            {key: str(raw.get(key) or "").strip() for key in ANTIGEN_REFERENCE_OPTIONAL}
        )
        reference["sequence"] = reference["sequence"].upper()
        if reference["family"] not in {"o", "h1", "h2"}:
            raise SystemExit(f"{path}: reference {index}: family {reference['family']!r}")
        if set(reference["sequence"]) - set("ACGT"):
            raise SystemExit(f"{path}: reference {index}: sequence must be ACGT only")
        if not 300 <= len(reference["sequence"]) <= 6000:
            raise SystemExit(f"{path}: reference {index}: {len(reference['sequence'])} bp")
        identity = (reference["family"], reference["antigen"], reference["sequence"])
        if identity in seen:
            raise SystemExit(
                f"{path}: reference {index} ({reference['accession']}) is listed twice"
            )
        seen.add(identity)
        references.append(reference)
    if not references:
        raise SystemExit(f"{path}: no references")
    return references


#: Keys of the neighbour-rules document that are documentation, not rules.
NEIGHBOUR_RULES_NOTE = ("note",)


def _neighbour_rules(path: Path) -> dict[str, object]:
    """The panel's ``neighbours`` rules (``NeighbourRules``) from their JSON source.

    ``note`` is provenance for the reader and is dropped; the rest must be what
    the model declares (typing/neighbours.py says what each rule does).
    """
    from gspec.typing.serotype_models import NeighbourRules

    raw = json.loads(path.read_text(encoding="utf-8"))
    rules = NeighbourRules.model_validate(
        {k: v for k, v in raw.items() if k not in NEIGHBOUR_RULES_NOTE}
    )
    return rules.model_dump(mode="json")


def _curated_accessions(
    references: Sequence[Mapping[str, str]], pairs: Sequence[tuple[str, str, str]]
) -> dict[str, str]:
    """Gene id -> accession for the curated references, after the renumber.

    The renumbering renames gene ids, so the curated records are followed by
    what cannot change — their antigen and their sequence.
    """
    by_sequence = {(str(r["antigen"]), str(r["sequence"])): str(r["accession"]) for r in references}
    return {
        gene: by_sequence[antigen, sequence]
        for gene, antigen, sequence in pairs
        if (antigen, sequence) in by_sequence
    }


def import_sistr(
    source: Path,
    dest: Path,
    *,
    name: str,
    formulas: Path | None,
    bundle: bool = False,
    subspecies: str | None = None,
    extra_h_from: Path | None = None,
    kmer_k: int = 0,
    collapse_floor: float = REFERENCE_IDENTITY_FLOOR,
    o_discriminators: Path | None = None,
    o_subfactor: Path | None = None,
    naming_priority: Path | None = None,
    cross_labels: Path | None = None,
    extra_refs: Path | None = None,
    supplement: Path | None = None,
    antigen_references: Path | None = None,
    neighbour_rules: Path | None = None,
    serovar_names_zh: Path | None = None,
) -> None:
    antigen_names_zh = _optional_serovar_names_zh(serovar_names_zh)
    antigen_dir = source / "antigens" if (source / "antigens").is_dir() else source
    files = sorted(antigen_dir.glob("*.fasta"))
    if not files:
        raise SystemExit(f"{source}: no antigens/*.fasta found")
    table = formulas or (source / "Salmonella-serotype_serogroup_antigen_table-WHO_2007.csv")
    if not table.is_file():
        raise SystemExit(f"{table}: formula table not found (pass --formulas)")
    pairs: list[tuple[str, str, str]] = []
    markers: dict[str, dict[str, list[str]]] = {"o": {}, "h1": {}, "h2": {}}
    gene_locus: dict[str, str] = {}
    for path in files:
        family = _detect_family(path)
        if family is None:
            continue
        locus = _detect_locus(path)
        for record_id, sequence in _read_fasta(path):
            antigen = _sistr_antigen(record_id)
            if not antigen:
                continue
            # Every upstream allele reference is kept: an antigen covered by
            # several sequences scores by the best of them, exactly as the
            # upstream top-hit step does.
            genes = markers[family].setdefault(antigen, [])
            gene = (
                _gene_id(f"{family}_{antigen}")
                if not genes
                else (f"{_gene_id(f'{family}_{antigen}')}__{len(genes) + 1}")
            )
            genes.append(gene)
            pairs.append((gene, antigen, sequence))
            if locus is not None:
                gene_locus[gene] = locus
    if extra_h_from is not None:
        # A hybrid: SISTR's O groups and formula table, plus a second project's
        # H alleles. Both projects name the H antigens in WKL notation, so the
        # extra references only widen each antigen's evidence; the O family must
        # stay SISTR's (its serogroup letters are what the table keys on).
        if bundle:
            raise SystemExit(
                "a hybrid using SeqSero2 H alleles carries GPL-2.0 content and"
                " cannot ride the MIT wheel (AGENTS.md §6 gate 2); drop --bundle"
            )
        added = 0
        for record_id, sequence in _read_fasta(extra_h_from):
            parsed = _seqsero2_antigen(record_id)
            if parsed is None:
                continue
            family, antigen = parsed
            if family not in {"h1", "h2"}:
                continue
            genes = markers[family].setdefault(antigen, [])
            gene = (
                _gene_id(f"{family}_{antigen}")
                if not genes
                else (f"{_gene_id(f'{family}_{antigen}')}__{len(genes) + 1}")
            )
            genes.append(gene)
            pairs.append((gene, antigen, sequence))
            added += 1
        print(f"  extra H references from {extra_h_from.name}: {added}")
    if extra_refs is not None:
        # Locally extracted alleles (build_h_diversity.py): they widen one
        # antigen's reference diversity when upstream lacks the variant a genome
        # carries. Never bundled — an extracted allele is neither gspec-curated
        # nor a redistributable dataset, so `--bundle` is refused with them.
        if bundle:
            raise SystemExit(
                "extracted alleles (--extra-refs) are local-only: they are neither"
                " gspec-curated nor a redistributable upstream dataset (AGENTS.md §6)"
            )
        document = json.loads(extra_refs.read_text(encoding="utf-8"))
        for reference in document["references"]:
            family = str(reference["family"])
            antigen = str(reference["antigen"])
            genes = markers[family].setdefault(antigen, [])
            gene = (
                _gene_id(f"{family}_{antigen}")
                if not genes
                else f"{_gene_id(f'{family}_{antigen}')}__{len(genes) + 1}"
            )
            genes.append(gene)
            pairs.append((gene, antigen, str(reference["sequence"])))
        print(f"  extra references from {extra_refs.name}: {len(document['references'])}")
    curated: list[dict[str, str]] = []
    if antigen_references is not None:
        # gspec's own references for antigens upstream has none (INSDC gene
        # records, or a gene read off an INSDC assembly): they close formula
        # rows that were unreachable for want of a reference. Redistributable,
        # so `--bundle` is allowed; their provenance is written into the bundle.
        curated = _antigen_references(antigen_references)
        for reference in curated:
            family, antigen = reference["family"], reference["antigen"]
            genes = markers[family].setdefault(antigen, [])
            gene = (
                _gene_id(f"{family}_{antigen}")
                if not genes
                else f"{_gene_id(f'{family}_{antigen}')}__{len(genes) + 1}"
            )
            genes.append(gene)
            pairs.append((gene, antigen, reference["sequence"]))
        print(
            f"  curated references from {antigen_references.name}: {len(curated)}"
            + (f" ({', '.join(sorted({r['antigen'] for r in curated}))})" if curated else "")
        )
    sequences = {gene: sequence for gene, _, sequence in pairs}
    markers, kept = _collapse_references(markers, sequences, floor=collapse_floor)
    renumbered = _renumber(markers, kept, gene_locus)
    if len(renumbered) == 3:
        markers, pairs, gene_locus = renumbered
    else:
        markers, pairs = renumbered
    accessions = _curated_accessions(curated, pairs)
    # After the renumber: the discriminators are standalone records, not antigen
    # alleles, so the collapse and the allele renumbering must not see them.
    discriminators = (
        _add_o_discriminators(o_discriminators, markers, pairs)
        if o_discriminators is not None
        else None
    )
    if discriminators:
        print(
            f"  O discriminators: {len(discriminators)} pair(s),"
            + ", ".join(
                f"{block['name'] or '?'}"
                f" ({len(cast(dict[str, list[str]], block['favours']))} groups)"
                for block in discriminators
            )
        )
    subfactor = None
    special_checks: list[dict[str, object]] = []
    variant_checks: list[dict[str, object]] = []
    snp: dict[str, object] | None = None
    if o_subfactor is not None:
        subfactor, special_checks, variant_checks, snp = _add_o_subfactor(o_subfactor, pairs)
        print(
            f"  O subfactor: {len(subfactor['o22_genes'])} O:22 genes,"
            f" {len(subfactor['o23_genes'])} O:23 genes,"
            f" {len(subfactor['pairs'])} pairs,"
            f" {len(special_checks)} special check(s),"
            f" {len(variant_checks)} variant check(s)"
        )
    rows: Sequence[Mapping[str, object]] = _sistr_formulas(table, subspecies=subspecies)
    if subfactor is not None:
        serovar_names = {row["serovar"] for row in rows}
        kept_pairs = [
            pair
            for pair in subfactor["pairs"]
            if pair[0] in serovar_names and pair[1] in serovar_names
        ]
        if len(kept_pairs) != len(subfactor["pairs"]):
            dropped = [
                f"{pair[0]}/{pair[1]}"
                for pair in subfactor["pairs"]
                if pair[0] not in serovar_names or pair[1] not in serovar_names
            ]
            print(
                f"  O subfactor: dropped {len(dropped)} pair(s) absent from the"
                f" formula table: {', '.join(dropped)}"
            )
        subfactor["pairs"] = kept_pairs
    groups = json.loads(SIMILARITY_GROUPS.read_text(encoding="utf-8"))
    _apply_group_fixes(groups)
    if cross_labels is not None:
        groups = _merge_cross_labels(groups, cross_labels)
    supplement_note = None
    extra_o: dict[str, str] = {}
    supplement_added: list[dict[str, object]] = []
    source_line = ""
    if supplement is not None:
        # gspec-curated rows the upstream table lacks. They follow the upstream
        # rows on purpose: a formula the two share keeps its upstream serovar as
        # the primary (the first-declared name) and the new one as the runner-up.
        extra, extra_o, source_line = _supplement_rows(supplement)
        present = {str(row["serovar"]) for row in rows}
        supplement_added = [row for row in extra if str(row["serovar"]) not in present]
        skipped = [str(row["serovar"]) for row in extra if str(row["serovar"]) in present]
        rows = [*rows, *supplement_added]
        print(
            f"  supplement {supplement.name}: {len(supplement_added)} row(s) added"
            + (f"; {len(skipped)} already upstream ({', '.join(skipped)})" if skipped else "")
        )
        names = ", ".join(str(row["serovar"]) for row in supplement_added)
        supplement_note = (
            f"{len(supplement_added)} formula row(s) were added by gspec curation, not"
            f" converted: {source_line} ({names})."
        )
    dropped = [row for row in rows if row["serovar"] in SEROVAR_DROPS]
    if dropped:
        # A formula the WHO table carries without a serovar name is not a row:
        # the variant rule (gntR dt+/-) owns the key, and the placeholder won by
        # declaration order (and tied with Schleissheim, whose O:27 this panel
        # cannot read).
        rows = [row for row in rows if row["serovar"] not in SEROVAR_DROPS]
        print(
            f"  dropped {len(dropped)} formula row(s) decided by a variant rule,"
            f" not by the table: {', '.join(str(row['serovar']) for row in dropped)}"
        )
    rows, unreachable_serovars = _mark_unreachable(markers, rows, groups=groups)
    unreachable_rows = sum(1 for row in rows if row.get("unreachable"))
    _report_reachability(markers, rows, groups=groups)
    if unreachable_serovars:
        print(
            f"  {len(unreachable_serovars)} serovar row(s) kept as unreachable"
            f" (no reference sequence for an antigen), e.g."
            f" {sorted(unreachable_serovars)[:5]}"
        )
    _write_fasta(dest, name, pairs, accessions=accessions, write_records_file=not bundle)
    _write_database(
        name=name,
        source_label="SISTR antigen database",
        licence="Apache-2.0",
        source_url="https://zenodo.org/records/15078586",
        emit_manifest=not bundle,
        markers=markers,
        formulas=rows,
        dest=dest,
        supplement_note=supplement_note,
        similarity_groups=groups,
        o_discriminators=discriminators,
        o_subfactor=subfactor,
        special_checks=special_checks,
        variant_checks=variant_checks,
        snp=snp,
        o_numeric=_serogroup_numeric_o(table),
        serovar_o={
            key: value
            for key, value in {**_serovar_o(table), **extra_o}.items()
            if key not in SEROVAR_DROPS
        },
        gene_locus=gene_locus,
        neighbours=_neighbour_rules(neighbour_rules) if neighbour_rules is not None else None,
        curated_note=(
            f" {len(curated)} antigen reference(s) are gspec-curated, not"
            f" upstream: {'; '.join(r['accession'] for r in curated)}."
            if curated
            else None
        ),
        naming_priority=(
            _read_naming_priority(naming_priority) if naming_priority is not None else None
        ),
        serovar_names_zh=antigen_names_zh,
    )
    if kmer_k:
        _write_kmerdb(
            dest,
            name=name,
            markers=markers,
            sequences={gene: sequence for gene, _, sequence in pairs},
            k=kmer_k,
            accessions=accessions,
        )
    if bundle:
        _write_bundle_metadata(
            dest,
            name=name,
            source_label="SISTR antigen database",
            licence="Apache-2.0",
            source_url="https://zenodo.org/records/15078586",
            unreachable_serovars=unreachable_serovars,
            unreachable_rows=unreachable_rows,
            supplement=(
                (
                    len(supplement_added),
                    [str(row["serovar"]) for row in supplement_added],
                    source_line,
                )
                if supplement is not None and supplement_added
                else None
            ),
            curated_references=curated or None,
            has_serovar_names_zh=bool(antigen_names_zh),
            attribution=(
                "SISTR (Salmonella In Silico Typing Resource), PHAC-NML"
                " (https://github.com/phac-nml/sistr_cmd), database"
                " SISTR_V_1.1.3_db (Zenodo record 15078586, Apache-2.0)."
                " Converted to gspec format."
            ),
        )


def import_seqsero2(
    source: Path,
    dest: Path,
    *,
    name: str,
    formulas: Path,
    bundle: bool = False,
    collapse_floor: float = REFERENCE_IDENTITY_FLOOR,
    serovar_names_zh: Path | None = None,
) -> None:
    serovar_names = _optional_serovar_names_zh(serovar_names_zh)
    if bundle:
        raise SystemExit(
            "SeqSero2 is GPL-2.0: its content cannot ride the MIT wheel"
            " (AGENTS.md §6 gate 2). Import into a datadir instead."
        )
    if not source.is_file():
        raise SystemExit(f"{source}: not a file")
    markers: dict[str, dict[str, list[str]]] = {"o": {}, "h1": {}, "h2": {}}
    pairs: list[tuple[str, str, str]] = []
    for record_id, sequence in _read_fasta(source):
        parsed = _seqsero2_antigen(record_id)
        if parsed is None:
            continue
        family, antigen = parsed
        genes = markers[family].setdefault(antigen, [])
        gene = (
            _gene_id(f"{family}_{antigen}")
            if not genes
            else (f"{_gene_id(f'{family}_{antigen}')}__{len(genes) + 1}")
        )
        genes.append(gene)
        pairs.append((gene, antigen, sequence))
    sequences = {gene: sequence for gene, _, sequence in pairs}
    markers, kept = _collapse_references(markers, sequences, floor=collapse_floor)
    markers, pairs = _renumber(markers, kept)
    _write_fasta(dest, name, pairs, write_records_file=not bundle)
    _write_database(
        name=name,
        source_label="SeqSero2 antigen database",
        licence="GPL-2.0 (code and database; do not redistribute with the MIT wheel)",
        source_url="https://github.com/denglab/SeqSero2/blob/main/seqsero2_db",
        markers=markers,
        formulas=_formula_rows(formulas),
        dest=dest,
        emit_manifest=not bundle,
        serovar_names_zh=serovar_names,
    )


def _write_kmerdb(
    dest: Path,
    *,
    name: str,
    markers: dict[str, dict[str, list[str]]],
    sequences: dict[str, str],
    k: int = 27,
    accessions: Mapping[str, str] | None = None,
) -> None:
    """One differential k-mer set per antigen (`gspec.kmerdb/1`).

    The set is the antigen's representative reference minus every other antigen of
    the same family, which is what makes reads callable by containment: reads are
    counted once and scored per antigen, so near-identical references of one
    antigen no longer split the evidence the way alignment does.
    """
    sets: dict[str, dict[str, object]] = {}
    for family, antigens in markers.items():
        reps = {
            antigen: max(genes, key=lambda gene: len(sequences[gene]))
            for antigen, genes in antigens.items()
        }
        for antigen, gene in reps.items():
            # One representative per other antigen keeps the sidecar small; the
            # subtraction is therefore approximate (documented in the caveats).
            against = [
                encode_seqid(
                    name, member, (accessions or {}).get(member, f"upstream:{other}"), ("antigen",)
                )
                for other, member in reps.items()
                if other != antigen
            ]
            # Set names carry the antigen verbatim (``h2_1,2``), so a caller can
            # report the antigen as the table spells it; ids stay sanitized.
            sets[f"{family}_{antigen}"] = {
                "of": encode_seqid(
                    name, gene, (accessions or {}).get(gene, f"upstream:{antigen}"), ("antigen",)
                ),
                "against": against,
                "n": 0,
            }
    (dest / "kmer.json").write_text(
        json.dumps({"schema": "gspec.kmerdb/1", "k": k, "sets": sets}, indent=1) + "\n",
        encoding="utf-8",
    )
    print(f"  kmer.json: {len(sets)} differential sets (k={k})")


def _family_entries(
    key: str, antigens: dict[str, list[str]], gene_locus: dict[str, str] | None
) -> list[dict[str, object]]:
    """Antigen entries for one family, splitting the O family by wzx/wzy locus.

    The O family is the one place two loci share a serogroup name; the engine
    ranks the two loci separately and reconciles them, so the entries carry a
    ``locus`` tag. H families are already one locus each (``fliC``/``fljB``).
    """
    entries: list[dict[str, object]] = []
    for antigen, genes in sorted(antigens.items()):
        if key != "o" or gene_locus is None:
            entries.append({"name": antigen, "genes": genes})
            continue
        by_locus: dict[str, list[str]] = {}
        for gene in genes:
            by_locus.setdefault(gene_locus.get(gene, ""), []).append(gene)
        for locus, locus_genes in sorted(by_locus.items()):
            entries.append({"name": antigen, "genes": locus_genes, "locus": locus or None})
    return entries


def _write_fasta(
    dest: Path,
    name: str,
    pairs: list[tuple[str, str, str]],
    *,
    accessions: Mapping[str, str] | None = None,
    write_records_file: bool = True,
) -> None:
    """gspec/v1 FASTA: id carries db/gene/accession/function, description the antigen.

    An upstream reference's accession is its antigen under ``upstream:``; a
    curated one's is the record it was taken from (``accessions`` by gene id).
    Local conversions also write ``records.jsonl`` — the truth store a database
    needs for discovery, rebuild and rename (bundled assets keep their shipped
    layout instead).
    """
    from gspec.records import Record, write_records

    dest.mkdir(parents=True, exist_ok=True)
    records: list[Record] = []
    with (dest / "sequences").open("w", encoding="utf-8", newline="\n") as handle:
        for gene, antigen, sequence in pairs:
            accession = (accessions or {}).get(gene, f"upstream:{antigen}")
            header = encode_seqid(name, gene, accession, ("antigen",))
            handle.write(f">{header} antigen {antigen}\n")
            for offset in range(0, len(sequence), 60):
                handle.write(sequence[offset : offset + 60] + "\n")
            records.append(
                Record(
                    db=name,
                    gene=gene,
                    sequence=sequence,
                    accession=accession,
                    function=("antigen",),
                    product=f"antigen {antigen}",
                    source_id=gene,
                )
            )
    if write_records_file:
        write_records(records, dest / "records.jsonl")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", choices=("sistr", "seqsero2"))
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--dest", type=Path, required=True, help="database directory to create")
    parser.add_argument("--name", required=True)
    parser.add_argument("--formulas", type=Path, help="serovar formula CSV (O, H1, H2, serovar)")
    parser.add_argument(
        "--extra-h-from",
        type=Path,
        help=(
            "SISTR only: add another project's fliC/fljB references (e.g. "
            "SeqSero2's H_and_O_and_specific_genes.fasta). The O family stays "
            "SISTR's because the formula table keys on its serogroup letters; a "
            "hybrid carries GPL-2.0 content, so --bundle is refused."
        ),
    )
    parser.add_argument(
        "--subspecies",
        default="any",
        help=(
            "SISTR only: restrict the formula table to one subspecies"
            " (antigen genes cannot decide the subspecies; the default 'any'"
            " keeps every row so the engine can name non-enterica subspecies"
            " by their own formula rows)"
        ),
    )
    parser.add_argument(
        "--kmerdb",
        type=int,
        default=0,
        metavar="K",
        help=(
            "also write kmer.json with one differential k-mer set per antigen at"
            " this k (<=31); the sets are materialized by `db build --kmerdb`"
        ),
    )
    parser.add_argument(
        "--extra-refs",
        type=Path,
        help=(
            "gspec.extra_refs/1 document from build_h_diversity.py: additional"
            " alleles for one antigen, extracted from local assemblies (local use"
            " only; --bundle is refused)"
        ),
    )
    parser.add_argument(
        "--cross-labels",
        type=Path,
        help=(
            "SISTR only: gspec.cross_labels/1 document from audit_cross_labels.py;"
            " its classes are merged into the document's similarity_groups"
        ),
    )
    parser.add_argument(
        "--o-discriminators",
        type=Path,
        help=(
            "SISTR only: gspec.o_discriminators/1 document (built by"
            " build_o_discriminators.py) whose marker pair separates serogroups the"
            " antigen references cannot, e.g. A (O:2) from D1 (O:9)"
        ),
    )
    parser.add_argument(
        "--o-subfactor",
        type=Path,
        help=(
            "SISTR only: gspec.o_subfactor/1 document (built by"
            " build_o_subfactor.py) whose O:22/O:23 markers break serovar-level"
            " formula ties and whose special_checks annotate a decided serovar"
        ),
    )
    parser.add_argument(
        "--naming-priority",
        type=Path,
        help=(
            "SISTR only: gspec.naming_priority/1 document (scripts/salmonella/"
            "naming_priority.json) recording which serovar to report when a formula"
            " names several — a nomenclature convention, not an antigen test"
        ),
    )
    parser.add_argument(
        "--collapse-identity",
        type=float,
        default=REFERENCE_IDENTITY_FLOOR,
        metavar="PCT",
        help=(
            "drop same-antigen references at or above this identity (default"
            " 100, i.e. exact duplicates only; a looser floor deletes the allele"
            " a genome carries and lets a sibling antigen win)"
        ),
    )
    parser.add_argument(
        "--supplement",
        type=Path,
        help=(
            "SISTR only: a gspec-curated TSV of formula rows the upstream table"
            " lacks (serovar, serogroup, o_antigen, h1, h2; a '# source:' line is"
            " required). Appended after the upstream rows, so a shared formula"
            " keeps its upstream serovar as the call"
        ),
    )
    parser.add_argument(
        "--antigen-references",
        type=Path,
        help=(
            "SISTR only: a gspec.antigen_references/1 document (scripts/salmonella/"
            "antigen_references.json) of reference sequences gspec curated for antigens"
            " upstream has no reference for, each with its INSDC record and citation;"
            " allowed with --bundle"
        ),
    )
    parser.add_argument(
        "--neighbour-rules",
        type=Path,
        help=(
            "SISTR only: the panel's neighbour rules (scripts/salmonella/"
            "neighbour_rules.json) — how the mash neighbours a screen records steer"
            " the call; without them the panel ignores such rows"
        ),
    )
    parser.add_argument(
        "--serovar-names-zh",
        type=Path,
        help=(
            "gspec-curated English-to-Chinese serovar display-name table"
            " (scripts/salmonella/serovar_names_zh.tsv; embedded as"
            " serovar_names_zh in serotype.json for `gspec typing --serovar-lang zh`)"
        ),
    )
    parser.add_argument(
        "--bundle",
        action="store_true",
        help=(
            "also write bundled.json/screen.json so the result can ride the wheel"
            " (permissive upstream licences only; SeqSero2 is refused)"
        ),
    )
    args = parser.parse_args(argv)
    if args.upstream == "seqsero2" and args.bundle:
        raise SystemExit(
            "SeqSero2 is GPL-2.0: its content cannot ride the MIT wheel"
            " (AGENTS.md §6 gate 2). Import into a datadir instead."
        )
    if args.upstream == "seqsero2" and args.formulas is None:
        raise SystemExit("seqsero2 import needs --formulas (SeqSero2 names serovars in code)")
    args.dest.mkdir(parents=True, exist_ok=True)
    if args.upstream == "sistr":
        import_sistr(
            args.source,
            args.dest,
            name=args.name,
            formulas=args.formulas,
            bundle=args.bundle,
            subspecies=None if args.subspecies == "any" else args.subspecies,
            extra_h_from=args.extra_h_from,
            kmer_k=args.kmerdb,
            collapse_floor=args.collapse_identity,
            o_discriminators=args.o_discriminators,
            o_subfactor=args.o_subfactor,
            naming_priority=args.naming_priority,
            supplement=args.supplement,
            cross_labels=args.cross_labels,
            extra_refs=args.extra_refs,
            antigen_references=args.antigen_references,
            neighbour_rules=args.neighbour_rules,
            serovar_names_zh=args.serovar_names_zh,
        )
    else:
        if args.formulas is None:
            raise SystemExit("seqsero2 import needs --formulas (SeqSero2 names serovars in code)")
        import_seqsero2(
            args.source,
            args.dest,
            name=args.name,
            formulas=args.formulas,
            bundle=args.bundle,
            collapse_floor=args.collapse_identity,
            serovar_names_zh=args.serovar_names_zh,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
