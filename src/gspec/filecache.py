"""Filesystem freshness stamps for small in-process sidecar caches.

Several sidecars (``kmer.json``, ``floors.json``, ``snp.json``, database
headers) are read once per input file/sample in batch runs. Cache entries are
keyed by path and freshness metadata so a rebuilt or edited file invalidates
the cache without a process restart.
"""

from __future__ import annotations

from pathlib import Path

Stamp = tuple[str, int, int, int]


def path_stamp(path: Path) -> Stamp | None:
    """``(path, mtime_ns, size, ctime_ns)`` or None when the path is missing."""
    try:
        stat = path.stat()
    except OSError:
        return None
    return str(path), stat.st_mtime_ns, stat.st_size, stat.st_ctime_ns


__all__ = ["Stamp", "path_stamp"]
