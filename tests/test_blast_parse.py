"""Unit tests for the BLAST+ version gate (the gseek bridge calls BLAST+)."""

from gspec.align.blast import ensure_blast


def test_ensure_blast_passes_version_gate() -> None:
    """Given the env's blastn (>= 2.2.30), When ensured, Then no exception."""
    assert ensure_blast() is None
