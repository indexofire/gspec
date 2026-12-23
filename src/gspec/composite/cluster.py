"""The `db` composite stage on a CLUSTER database: roster loci, then designation."""

import json
from pathlib import Path
from typing import Any

from gspec.composite.calls import Call
from gspec.composite.models import CompositeStage
from gspec.composite.stages import cache_path, inputs_digest
from gspec.db import core as db
from gspec.engines import OutputFormat
from gspec.screening.contigs import run_screen


def cluster_cache_key(db_name: str, stage: CompositeStage, paths: list[Path]) -> str:
    """The cluster stage's cache key: database, both gates, and the inputs."""
    cluster_cov = stage.min_cluster_cov if stage.min_cluster_cov is not None else 96.0
    gene_cov = stage.min_gene_cov if stage.min_gene_cov is not None else 90.0
    return f"{db_name}-C{cluster_cov:g}-G90-g{gene_cov:g}-{inputs_digest(paths)}"


def cluster_screen_text(
    database: db.Database,
    paths: list[Path],
    stage: CompositeStage,
    *,
    datadir: Path | None,
    threads: int,
    jobs: int,
    cache_dir: Path | None = None,
) -> str:
    """The (possibly disk-cached) cluster screen JSON for one gate pair."""
    key = cluster_cache_key(database.name, stage, paths)
    text: str | None = None
    if cache_dir is not None:
        cached = cache_path(cache_dir, key, "json")
        if cached.is_file():
            text = cached.read_text(encoding="utf-8")
    if text is None:
        text = run_screen(
            paths,
            database.name,
            datadir,
            80.0,
            80.0,  # the cluster engine's default gene-engine pair (guard default)
            threads,
            jobs,
            None,
            True,
            False,
            True,
            False,
            OutputFormat.json,
            database=database,
            min_gene_cov=stage.min_gene_cov if stage.min_gene_cov is not None else 90.0,
            min_gene_id=90.0,
            min_cluster_cov=(stage.min_cluster_cov if stage.min_cluster_cov is not None else 96.0),
        )
        if cache_dir is not None:
            cache_path(cache_dir, key, "json").write_text(text, encoding="utf-8")
    return text


def cluster_calls_from_text(text: str, scheme: str) -> dict[str, Call]:
    """Extract one scheme's per-file calls from a cluster screen JSON document.

    The cache holds the gspec.cluster/1 or /2 document run_screen rendered; it
    stays an untyped JSON object at this boundary and every field is narrowed
    before use. A /2 document serves every scheme from one screen run.
    """
    document: dict[str, Any] = json.loads(text)
    files: Any = document.get("files", [])
    calls: dict[str, Call] = {}
    for entry in files:
        row: Any = entry
        phenotypes: Any = row.get("phenotypes")
        if phenotypes is None:
            # gspec.cluster/1 (single-scheme document): the best-locus call.
            best: Any = row.get("best") or {}
            detail: Any = best.get("phenotype_detail") or {}
            calls[str(row["file"])] = Call(
                phenotype=best.get("phenotype"),
                score=detail.get("score", 0.0) or 0.0,
                confidence=detail.get("confidence", "low"),
                scheme=scheme,
            )
            continue
        call: Any = phenotypes.get(scheme)
        if call is None:
            continue
        calls[str(row["file"])] = Call(
            phenotype=call.get("phenotype"),
            score=call.get("score", 0.0) or 0.0,
            confidence=call.get("confidence", "low"),
            scheme=scheme,
        )
    return calls


def cluster_calls(
    database: db.Database,
    paths: list[Path],
    stage: CompositeStage,
    scheme: str,
    *,
    datadir: Path | None,
    threads: int,
    jobs: int,
    cache_dir: Path | None = None,
) -> dict[str, Call]:
    """Per-file designation of a cluster database (integrated typing)."""
    text = cluster_screen_text(
        database,
        paths,
        stage,
        datadir=datadir,
        threads=threads,
        jobs=jobs,
        cache_dir=cache_dir,
    )
    return cluster_calls_from_text(text, scheme)
