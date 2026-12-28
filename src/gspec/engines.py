"""Engine and format plumbing shared by the screening use-cases.

A leaf module: the gene path (:mod:`gspec.screening.contigs`), the reads path
(:mod:`gspec.screening.reads_run`), and the cluster path
(:mod:`gspec.screening.cluster`) all branch on these enums.
"""

import enum
from collections.abc import Callable
from pathlib import Path

Emit = Callable[[str], None]
"""A rendered-chunk sink: the use-cases call it in document order as each
chunk exists (tsv/csv/md per completed file; json once at the end); chunk
concatenation always equals the buffered return value."""


class OutputFormat(enum.Enum):
    """Screen output formats."""

    tsv = "tsv"
    csv = "csv"
    json = "json"
    md = "md"


def resolve_output_format(requested: OutputFormat | None, output: Path | None) -> OutputFormat:
    """Default format by destination: an explicit choice wins; otherwise tsv
    on stdout and json when ``--output`` writes a file (MCP passes json
    explicitly)."""
    if requested is not None:
        return requested
    return OutputFormat.json if output is not None else OutputFormat.tsv


class AlignerEnum(enum.Enum):
    """Alignment engines for screen (AGENTS.md §5 / docs/screen.md)."""

    blastn = "blastn"
    minimap2 = "minimap2"


class CompatMode(enum.Enum):
    """Optional compatibility modes for `screen` (opt-in, never the default)."""

    abricate = "abricate"
