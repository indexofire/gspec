"""Incremental table input for the ``screen | typing`` pipe.

``gspec screen`` flushes each file's rows and, for multi-file TSV/CSV runs,
writes a ``# gspec: file-end`` comment between file chunks. A piped
``gspec typing`` reads the table line by line instead of waiting for EOF and
evaluates/emits each file as its boundary arrives. Other piped tables without
boundaries still fold identically to the buffered reader at EOF.
"""

from __future__ import annotations

from collections.abc import Iterator
from typing import TextIO

from gspec.errors import InputError
from gspec.tables import STDIN_LABEL
from gspec.typing.table import ScreenRow, iter_table_stream


def _utf8_error() -> InputError:
    return InputError(
        "screen result piped to stdin is not valid UTF-8",
        code="SCREEN_TABLE_MALFORMED",
        context={"file": STDIN_LABEL},
    )


def read_stream_line(stream: TextIO) -> str | None:
    """One line from ``stream`` (``None`` at EOF); invalid UTF-8 is typed."""
    try:
        line = stream.readline()
    except UnicodeDecodeError as exc:
        raise _utf8_error() from exc
    return None if line == "" else line


def iter_stream_lines(stream: TextIO) -> Iterator[str]:
    """Yield text lines as they arrive, translating decode errors."""
    while True:
        line = read_stream_line(stream)
        if line is None:
            return
        yield line


def read_stream_text(stream: TextIO) -> str:
    """Read the rest of a JSON document from ``stream``."""
    try:
        return stream.read()
    except UnicodeDecodeError as exc:
        raise _utf8_error() from exc


def iter_row_chunks(
    lines: Iterator[str], *, label: str = STDIN_LABEL
) -> Iterator[tuple[ScreenRow, ...]]:
    """Screen rows grouped by stream boundaries (or one chunk at EOF)."""
    pending: list[ScreenRow] = []
    for event in iter_table_stream(lines, label):
        if event is None:
            if pending:
                yield tuple(pending)
                pending = []
        else:
            pending.append(event)
    if pending:
        yield tuple(pending)


__all__ = [
    "iter_row_chunks",
    "iter_stream_lines",
    "read_stream_line",
    "read_stream_text",
]
