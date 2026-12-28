"""Screen result table parsing: contig and reads tables → :class:`ScreenRow`.

The `gspec typing` input boundary. Contig tables (gspec screen / abricate)
carry ``FILE``/``GENE``/``%IDENTITY``/``%COVERAGE``; reads tables
(``gspec screen --r1/--r2``) carry ``#SAMPLE``/``GENE``/``BREADTH%`` and,
only under reads/2's opt-in identity filter, ``IDENTITY%``. Both shapes fold
into the same row model: breadth is the coverage metric, and reads/1's
missing identity arrives as 100.0 because that format cannot gate identity —
the reads engine has already applied its own presence rule before rendering.
"""

import csv
import re
from collections.abc import Iterator
from itertools import chain
from typing import NamedTuple

from gspec.errors import InputError
from gspec.tables import STREAM_BOUNDARY, detect_separator, iter_rows, malformed

_FILE_COLUMNS = ("#FILE", "FILE")
_SAMPLE_COLUMNS = ("#SAMPLE", "SAMPLE")
_READS_MARKERS = (*_SAMPLE_COLUMNS, "BREADTH%")
_READS1_IDENTITY_PCT = 100.0
#: The abricate COVERAGE cell: ``sstart-send/slen`` in subject (marker)
#: coordinates, ascending.  The 5' fraction is typing evidence: a marker
#: interrupted near its start (``253-957/957``) is not the same allele as a
#: marker whose 3' end is missing (``1-831/957``).
_COVERAGE_RANGE = re.compile(r"(\d+)-(\d+)/(\d+)")


class ScreenRow(NamedTuple):
    """One data row of a screen result table, reduced to the typing keys.

    ``alignment_start_pct`` is the alignment's start as a percentage of the
    reference marker's length (0.0 = the 5' end is covered).  It is None for
    reads tables, which have no alignment range.
    """

    file: str
    gene: str
    database: str
    identity_pct: float
    coverage_pct: float
    alignment_start_pct: float | None
    subject_len: int | None = None
    # Anchored allele-sketch score when the source carries one (a screen JSON
    # document does; a table cannot, the 15 columns are frozen).
    sketch_pct: float | None = None
    # Wire the phase affinity alongside the sketch score (screen JSON only).
    phase_pct: float | None = None
    # The hit's locus. A screen JSON document always carries it; a contig table
    # carries it too (SEQUENCE/START/END are three of its frozen 15 columns), and
    # the antigen typing needs it to keep one physical flagellin gene out of both
    # phase families. Only a table without those columns leaves it None.
    contig: str | None = None
    start: int | None = None
    end: int | None = None
    strand: str | None = None


class _Columns(NamedTuple):
    """Header-name → column-index slots the row parser reads.

    ``identity`` is None only for reads/1 (no IDENTITY% column); ``present``
    is the reads table's presence gate (None on contig tables, whose rows are
    hits by definition)."""

    file: int
    gene: int
    database: int
    identity: int | None
    coverage: int
    coverage_range: int | None
    present: int | None
    reads: bool
    #: Locus columns (contig tables only; optional in a hand-written or
    #: third-party table, mandatory in the frozen 15-column abricate surface).
    sequence: int | None = None
    start: int | None = None
    end: int | None = None
    strand: int | None = None

    @property
    def last(self) -> int:
        indexes = [self.file, self.gene, self.database, self.coverage]
        indexes.extend(
            index
            for index in (
                self.identity,
                self.coverage_range,
                self.present,
                self.sequence,
                self.start,
                self.end,
                self.strand,
            )
            if index is not None
        )
        return max(indexes)


def _malformed(label: str, line_number: int, detail: str) -> InputError:
    return malformed("SCREEN_TABLE_MALFORMED", "screen result", label, line_number, detail)


def _column_at(indexes: dict[str, int], names: tuple[str, ...]) -> int | None:
    """The first matching header column (``#FILE`` or ``FILE``)."""
    return next((indexes[name] for name in names if name in indexes), None)


def _header(label: str, line_number: int, columns: list[str]) -> _Columns:
    """The first line parsed as the column map (missing slots are malformed)."""
    indexes = dict(zip(columns, range(len(columns)), strict=True))
    if any(marker in indexes for marker in _READS_MARKERS):
        sample_at = _column_at(indexes, _SAMPLE_COLUMNS)
        gene_at = indexes.get("GENE")
        database_at = indexes.get("DATABASE")
        breadth_at = indexes.get("BREADTH%")
        missing = [
            name
            for name, at in (
                ("#SAMPLE", sample_at),
                ("GENE", gene_at),
                ("DATABASE", database_at),
                ("BREADTH%", breadth_at),
            )
            if at is None
        ]
        if sample_at is None or gene_at is None or database_at is None or breadth_at is None:
            raise _malformed(label, line_number, f"header lacks {', '.join(missing)} column(s)")
        return _Columns(
            sample_at,
            gene_at,
            database_at,
            indexes.get("IDENTITY%"),
            breadth_at,
            None,
            indexes.get("PRESENT"),
            reads=True,
        )
    file_at = _column_at(indexes, _FILE_COLUMNS)
    gene_at = indexes.get("GENE")
    database_at = indexes.get("DATABASE")
    identity_at = indexes.get("%IDENTITY")
    coverage_at = indexes.get("%COVERAGE")
    missing = [
        name
        for name, at in (
            ("FILE", file_at),
            ("GENE", gene_at),
            ("DATABASE", database_at),
            ("%IDENTITY", identity_at),
            ("%COVERAGE", coverage_at),
        )
        if at is None
    ]
    if (
        file_at is None
        or gene_at is None
        or database_at is None
        or identity_at is None
        or coverage_at is None
    ):
        raise _malformed(label, line_number, f"header lacks {', '.join(missing)} column(s)")
    return _Columns(
        file_at,
        gene_at,
        database_at,
        identity_at,
        coverage_at,
        indexes.get("COVERAGE"),
        None,
        reads=False,
        sequence=indexes.get("SEQUENCE"),
        start=indexes.get("START"),
        end=indexes.get("END"),
        strand=indexes.get("STRAND"),
    )


def _reads_present(cell: str, label: str, line_number: int) -> bool:
    """The reads table's PRESENT cell (yes/no); anything else is malformed."""
    value = cell.strip().lower()
    if value == "yes":
        return True
    if value == "no":
        return False
    raise _malformed(label, line_number, f"PRESENT must be yes or no, got {cell!r}")


def parse_coverage_range(
    cell: str, label: str, line_number: int | None = None
) -> tuple[float, int]:
    """Parse ``s_start-s_end/s_len`` into ``(5' start percent, subject length)``.

    ``1-831/957`` → ``(0.0, 957)`` (3' truncation), ``253-957/957`` →
    ``(26.33, 957)`` (5' truncation). Anything that is not ascending,
    in-range marker coordinates is a typed ``SCREEN_TABLE_MALFORMED`` error,
    never a silent 0.0. Shared by the frozen TSV table parser and the
    ``gspec.report/1`` JSON input so both preserve alignment-start and
    reference-length evidence identically.
    """
    match = _COVERAGE_RANGE.fullmatch(cell.strip())
    if match is None:
        detail = f"COVERAGE must be START-END/LENGTH, got {cell!r}"
        if line_number is None:
            raise InputError(
                f"screen result {label}: {detail}",
                code="SCREEN_TABLE_MALFORMED",
                context={"file": label},
            )
        raise _malformed(label, line_number, detail)
    start, end, length = (int(value) for value in match.groups())
    if length <= 0 or not 1 <= start <= end <= length:
        detail = f"COVERAGE coordinates out of range: {cell!r}"
        if line_number is None:
            raise InputError(
                f"screen result {label}: {detail}",
                code="SCREEN_TABLE_MALFORMED",
                context={"file": label},
            )
        raise _malformed(label, line_number, detail)
    return 100.0 * (start - 1) / length, length


def _coverage_range(cell: str, label: str, line_number: int) -> tuple[float, int]:
    return parse_coverage_range(cell, label, line_number)


def _numeric_detail(header: _Columns) -> str:
    if header.reads:
        return (
            "non-numeric BREADTH%/%IDENTITY"
            if header.identity is not None
            else "non-numeric BREADTH%"
        )
    return "non-numeric %IDENTITY/%COVERAGE"


def _locus_columns(
    columns: list[str], header: _Columns, label: str, line_number: int
) -> tuple[str | None, int | None, int | None, str | None]:
    """A contig table row's ``(contig, start, end, strand)``, when it has them.

    The frozen 15-column surface carries SEQUENCE/START/END/STRAND, and typing
    needs them: without the locus a cross-reacting `fliC` allele is free to win
    the `fljB` family and the phase's real antigen is lost (this is what a screen
    JSON document has always provided). A table without those columns, or a row
    whose cells are blank, keeps the locus unknown rather than inventing one.
    """
    if header.sequence is None or header.start is None or header.end is None:
        return None, None, None, None
    contig = columns[header.sequence].strip()
    start_text = columns[header.start].strip()
    end_text = columns[header.end].strip()
    if not contig or not start_text or not end_text:
        return None, None, None, None
    try:
        start = int(start_text)
        end = int(end_text)
    except ValueError as exc:
        raise _malformed(label, line_number, "START/END must be integers") from exc
    if start <= 0 or end < start:
        raise _malformed(label, line_number, f"START/END out of range: {start}-{end}")
    strand = columns[header.strand].strip() if header.strand is not None else ""
    return contig, start, end, strand or None


def _row_from_columns(
    columns: list[str], header: _Columns, label: str, line_number: int
) -> ScreenRow | None:
    """One data row (None when a reads PRESENT=no row is skipped)."""
    if len(columns) <= header.last:
        raise _malformed(label, line_number, "expected more columns than present")
    if header.present is not None and not _reads_present(
        columns[header.present], label, line_number
    ):
        return None
    try:
        coverage = float(columns[header.coverage])
        identity = (
            _READS1_IDENTITY_PCT if header.identity is None else float(columns[header.identity])
        )
    except ValueError as exc:
        raise _malformed(label, line_number, _numeric_detail(header)) from exc
    alignment_start: float | None = None
    subject_len: int | None = None
    if header.coverage_range is not None:
        alignment_start, subject_len = _coverage_range(
            columns[header.coverage_range], label, line_number
        )
    contig, start, end, strand = _locus_columns(columns, header, label, line_number)
    return ScreenRow(
        columns[header.file],
        columns[header.gene],
        columns[header.database],
        identity,
        coverage,
        alignment_start,
        subject_len,
        contig=contig,
        start=start,
        end=end,
        strand=strand,
    )


def parse_table(label: str, text: str) -> list[ScreenRow]:
    """One table's data rows (``label`` names it in errors); the first line
    is the column map and later ``#``-prefixed lines are skipped headers
    (multi-run concatenations). Reads tables skip PRESENT=no rows, so
    ``--all-genes`` output types exactly its present calls."""
    separator = detect_separator(text)
    header: _Columns | None = None
    rows: list[ScreenRow] = []
    for line_number, columns in iter_rows(text, separator):
        if header is None:
            header = _header(label, line_number, columns)
            continue
        if columns[0].startswith("#"):
            continue
        row = _row_from_columns(columns, header, label, line_number)
        if row is not None:
            rows.append(row)
    return rows


def iter_table_stream(lines: Iterator[str], label: str) -> Iterator[ScreenRow | None]:
    """Incrementally parse TSV/CSV lines; ``None`` marks a stream boundary.

    The streaming twin of :func:`parse_table`: one line at a time (CSV via
    ``csv.reader`` over the line iterator), identical validation and line
    numbers. A standalone ``STREAM_BOUNDARY`` line (the comment screen writes
    between completed files) yields ``None`` so the caller can finalize the
    file it has collected; every other ``#`` line is skipped as before.
    """
    first = next(lines, None)
    if first is None:
        return
    separator = detect_separator(first)
    header: _Columns | None = None
    if separator == ",":
        reader = csv.reader(chain((first,), lines))
        pairs: Iterator[tuple[int, list[str]]] = (
            (reader.line_num, columns) for columns in reader if columns
        )
    else:

        def tsv_pairs() -> Iterator[tuple[int, list[str]]]:
            yield 1, first.rstrip("\r\n").split("\t")
            for number, line in enumerate(lines, 2):
                yield number, line.rstrip("\r\n").split("\t")

        pairs = tsv_pairs()
    for line_number, columns in pairs:
        if header is None:
            header = _header(label, line_number, columns)
            continue
        if columns[0].strip() == STREAM_BOUNDARY:
            yield None
            continue
        if columns[0].startswith("#"):
            continue
        row = _row_from_columns(columns, header, label, line_number)
        if row is not None:
            yield row
