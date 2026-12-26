"""Shared validation for the opt-in ``--compat abricate`` mode.

The CLI, ``run_screen`` and the MCP screen tool all enter the same frozen
legacy contract; keeping the rejection rules here guarantees they cannot
drift apart (and catches newly added flags such as ``--no-mash``).
"""

from __future__ import annotations

from gspec.engines import OutputFormat
from gspec.errors import usage_fail


def validate_compat_abricate(
    *,
    database_kind: str | None = None,
    output_format: OutputFormat | None = None,
    merge_fragments: bool = False,
    mash_library: bool = False,
    mash_neighbours: bool = False,
    no_mash: bool = False,
    reads_mode: bool = False,
) -> None:
    """Reject every surface outside gene-database contig tsv/csv screening."""
    if reads_mode:
        usage_fail("--compat abricate applies to gene-database contig screening only")
    if database_kind is not None and database_kind != "gene":
        usage_fail("--compat abricate applies to gene databases only")
    if output_format is not None and output_format not in (
        OutputFormat.tsv,
        OutputFormat.csv,
    ):
        usage_fail("--compat abricate supports --format tsv or csv only")
    if merge_fragments:
        usage_fail("--merge-fragments is not available with --compat abricate")
    if mash_library or mash_neighbours:
        usage_fail("--mash-library/--mash-neighbours are not available with --compat abricate")
    if no_mash:
        usage_fail("--no-mash is not available with --compat abricate")


__all__ = ["validate_compat_abricate"]
