"""Human- and agent-readable Markdown reports (gspec.report/1, gspec.reads/1).

The report is pure gene detection (typed and untyped gene databases render
byte-identically; designation renders from formats/typing_result.py).
"""

import json
import re
from collections.abc import Iterable, Sequence
from datetime import datetime

from gspec import __version__
from gspec.formats.json import utc_timestamp
from gspec.report import Report, ScreeningParams
from gspec.screening.reads import ReadsParams, ReadsReport

_COLUMNS = (
    "Sequence",
    "Start",
    "End",
    "Strand",
    "Gene",
    "Coverage",
    "Map",
    "Gaps",
    "%Coverage",
    "%Identity",
    "Database",
    "Accession",
    "Product",
    "Resistance",
)


_YAML_PLAIN = re.compile(r"^[A-Za-z0-9_.-]+$")


def yaml_scalar(value: str) -> str:
    """Render a YAML scalar, quoting only values that would change meaning.

    Plain identifiers (db names such as ``eco_dec``) stay byte-identical;
    values containing spaces, colons, hashes, quotes, or newlines become a
    JSON-compatible double-quoted YAML scalar.
    """
    return value if _YAML_PLAIN.fullmatch(value) else json.dumps(value, ensure_ascii=False)


def md_cell(value: str) -> str:
    """Escape Markdown table metacharacters so cells cannot break the table
    (victors gene ids like ``gi|115534241:2616-3152`` contain pipes)."""
    return (
        value.replace("\\", "\\\\")
        .replace("|", "\\|")
        .replace("\r\n", "<br>")
        .replace("\n", "<br>")
        .replace("\r", "<br>")
    )


def md_table_head(columns: Sequence[str]) -> list[str]:
    """A Markdown table's header and separator lines (cells escaped)."""
    return [md_row(columns), "|" + "---|" * len(columns)]


def md_row(cells: Sequence[str]) -> str:
    """One escaped Markdown table row (the header line is a row, too)."""
    return "| " + " | ".join(md_cell(cell) for cell in cells) + " |"


def md_table(columns: Sequence[str], rows: Iterable[Sequence[str]]) -> list[str]:
    """A complete Markdown table: escaped header, separator, and body rows."""
    return [*md_table_head(columns), *(md_row(row) for row in rows)]


def frontmatter(schema: str, *, now: datetime, extra: Iterable[str] = ()) -> list[str]:
    """The YAML frontmatter block every Markdown document opens with: schema,
    tool and timestamp, then the caller's pre-rendered ``key: value`` lines,
    the closing fence and the blank line that precedes the title."""
    return [
        "---",
        f"schema: {schema}",
        f"tool: gspec {__version__}",
        f"created_at: {utc_timestamp(now)}",
        *extra,
        "---",
        "",
    ]


def md_report_preamble(params: ScreeningParams, *, now: datetime) -> str:
    """The frontmatter + title chunk: STATIC metadata only (schema, tool,
    timestamp, thresholds — everything knowable before file 1), so a
    streaming caller emits it first and then one section per file as it
    completes. Run totals (files/hits) live in the JSON document, not here."""
    lines = frontmatter(
        "gspec.report/1",
        now=now,
        extra=(
            f"db: {yaml_scalar(params.db)}",
            f"minid: {params.minid}",
            f"mincov: {params.mincov}",
            f"threads: {params.threads}",
        ),
    )
    lines += ["# gspec screening report", ""]
    return "\n".join(lines) + "\n"


def md_report_chunk(report: Report) -> str:
    """One file's section: hits table and merged-fragment lines — the unit a
    streaming caller computes as the file completes."""
    lines: list[str] = [f"## `{report.file}`", ""]
    if not report.hits:
        lines.append("_No hits._")
        lines.append("")
        return "\n".join(lines) + "\n"
    lines += md_table(
        _COLUMNS,
        (
            (
                hit.sequence,
                str(hit.start),
                str(hit.end),
                hit.strand,
                hit.gene,
                f"{hit.s_start}-{hit.s_end}/{hit.s_len}",
                hit.coverage_map,
                f"{hit.gap_openings}/{hit.gaps}",
                f"{hit.coverage_pct:.2f}",
                f"{hit.identity_pct:.2f}",
                hit.database,
                hit.accession,
                hit.product,
                hit.function,
            )
            for hit in report.hits
        ),
    )
    for hit in report.hits:
        if not hit.merged:
            continue
        spans = ", ".join(
            f"`{fragment.contig}:{fragment.start}-{fragment.end}({fragment.strand})`"
            for fragment in hit.fragments
        )
        lines.append(f"- `{hit.gene}` merged from {len(hit.fragments)} fragments: {spans}")
    lines.append("")
    return "\n".join(lines) + "\n"


def render_markdown(reports: Iterable[Report], params: ScreeningParams, *, now: datetime) -> str:
    """Render screening results as deterministic Markdown: static YAML
    frontmatter, then one section per file, stable table columns. The
    preamble + section chunks concatenate to exactly this document."""
    return md_report_preamble(params, now=now) + "".join(
        md_report_chunk(report) for report in reports
    )


_READS_COLUMNS = (
    "Gene",
    "Breadth%",
    "Depth",
    "Reads",
    "Present",
    "Database",
    "Accession",
    "Product",
    "Resistance",
)

_READS2_COLUMNS = (*_READS_COLUMNS, "Identity%")


def _reads_md_section(report: ReadsReport, columns: tuple[str, ...], with_identity: bool) -> str:
    """One sample's section: heading keyed by its reads, then the gene table
    (or the no-genes note) — the unit a streaming caller emits as the sample
    completes. Shared by the buffered --r1/--r2 render and the positional
    wildcard chunks, so both produce identical section bytes."""
    lines: list[str] = [f"## `{', '.join(report.reads)}`", ""]
    if not report.genes:
        lines.append("_No genes detected._")
        lines.append("")
        return "".join(f"{line}\n" for line in lines)
    lines += md_table(
        columns,
        (
            (
                gene.gene,
                f"{gene.breadth_pct:.2f}",
                f"{gene.mean_depth:.2f}",
                str(gene.reads_mapped),
                "yes" if gene.present else "no",
                gene.database,
                gene.accession,
                gene.product,
                gene.function,
                *((f"{gene.mean_identity_pct:.2f}",) if with_identity else ()),
            )
            for gene in report.genes
        ),
    )
    lines.append("")
    return "".join(f"{line}\n" for line in lines)


def _reads_frontmatter_extra(params: ReadsParams, *, reads2: bool) -> list[str]:
    """The static reads-run threshold lines shared by the buffered and
    streaming Markdown frontmatters; reads/2 lists only active gates."""
    extra = [
        f"db: {yaml_scalar(params.db)}",
        f"read_type: {params.read_type}",
        f"min_breadth: {params.min_breadth}",
        f"threads: {params.threads}",
    ]
    if reads2:
        extra += [f"min_identity: {params.min_identity}", f"min_mapq: {params.min_mapq}"]
        if params.min_depth > 0.0:
            extra.append(f"min_depth: {params.min_depth}")
        if params.min_relative_depth > 0.0:
            extra.append(f"min_relative_depth: {params.min_relative_depth}")
            extra.append(f"relative_to: {yaml_scalar(params.relative_to)}")
    return extra


def _render_reads_markdown(
    reports: Iterable[ReadsReport],
    params: ReadsParams,
    *,
    now: datetime,
    schema: str,
    columns: tuple[str, ...],
    with_identity: bool,
) -> str:
    """Shared reads-report Markdown core; gspec.reads/2 adds filter/depth
    lines to the frontmatter and an Identity% cell per gene."""
    files = list(reports)
    genes_found = sum(1 for report in files for gene in report.genes if gene.present)
    extra = _reads_frontmatter_extra(params, reads2=with_identity)
    extra += [f"files: {len(files)}", f"genes_found: {genes_found}"]
    lines = frontmatter(schema, now=now, extra=extra)
    lines += ["# gspec read screening report", ""]
    return (
        "\n".join(lines)
        + "\n"
        + "".join(_reads_md_section(report, columns, with_identity) for report in files)
    )


def render_reads_markdown(
    reports: Iterable[ReadsReport], params: ReadsParams, *, now: datetime
) -> str:
    """Render read-screening results as deterministic Markdown."""
    return _render_reads_markdown(
        reports,
        params,
        now=now,
        schema="gspec.reads/1",
        columns=_READS_COLUMNS,
        with_identity=False,
    )


def render_reads2_markdown(
    reports: Iterable[ReadsReport], params: ReadsParams, *, now: datetime
) -> str:
    """Render filtered read-screening results as deterministic Markdown
    (gspec.reads/2): the reads/1 shape plus the filter thresholds in
    frontmatter and an Identity% column per gene."""
    return _render_reads_markdown(
        reports,
        params,
        now=now,
        schema="gspec.reads/2",
        columns=_READS2_COLUMNS,
        with_identity=True,
    )


def reads_md_preamble(params: ReadsParams, *, now: datetime, reads2: bool = False) -> str:
    """The STATIC frontmatter + title chunk for the positional wildcard path
    (the md_report_preamble / cluster_md_head precedent): schema, tool,
    timestamp, thresholds — everything knowable before sample 1 — so a
    streaming caller emits it first and then one section per sample as it
    completes. Run totals (files/genes_found) live in the JSON document; the
    buffered single-sample --r1/--r2 render keeps its totals-bearing
    frontmatter unchanged."""
    extra = _reads_frontmatter_extra(params, reads2=reads2)
    lines = frontmatter("gspec.reads/2" if reads2 else "gspec.reads/1", now=now, extra=extra)
    lines += ["# gspec read screening report", ""]
    return "\n".join(lines) + "\n"


def reads_md_chunk(report: ReadsReport, *, reads2: bool = False) -> str:
    """One sample's section — the unit a streaming caller emits the moment
    that sample's screening completes (reads/2 adds the Identity% cell)."""
    return _reads_md_section(report, _READS2_COLUMNS if reads2 else _READS_COLUMNS, reads2)
