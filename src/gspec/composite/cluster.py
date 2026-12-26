"""The `db` composite stage on a CLUSTER database: roster loci, then designation."""

import json
from pathlib import Path
from typing import Any, cast

from gspec.composite.calls import Call
from gspec.composite.models import CompositeStage
from gspec.composite.stages import (
    cache_path,
    database_fingerprint,
    inputs_digest,
    write_cache_text,
)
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
    key = f"{cluster_cache_key(database.name, stage, paths)}-{database_fingerprint(database)}"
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
            write_cache_text(cache_path(cache_dir, key, "json"), text)
    return text


def cluster_all_calls_from_text(
    text: str,
) -> tuple[bool, dict[str, dict[str, Call]]]:
    """Parse one cluster screen JSON once into ``{file: {scheme: Call}}``.

    Returns ``(single_scheme, calls)``: a gspec.cluster/1 document carries its
    call under the empty-scheme key (the stage supplies the scheme name), while
    a gspec.cluster/2 document already has every scheme. The cache holds the
    gspec.cluster/1 or /2 document run_screen rendered; it stays an untyped
    JSON object at this boundary and every field is narrowed before use.
    """
    document: dict[str, Any] = json.loads(text)
    files: Any = document.get("files", [])
    calls: dict[str, dict[str, Call]] = {}
    single = True
    for entry in files:
        row: Any = entry
        phenotypes: Any = row.get("phenotypes")
        if phenotypes is None:
            # gspec.cluster/1 (single-scheme document): the best-locus call.
            best: Any = row.get("best") or {}
            detail: Any = best.get("phenotype_detail") or {}
            calls[str(row["file"])] = {
                "": Call(
                    phenotype=best.get("phenotype"),
                    score=detail.get("score", 0.0) or 0.0,
                    confidence=detail.get("confidence", "low"),
                    scheme="",
                )
            }
            continue
        single = False
        per_file: dict[str, Call] = {}
        for scheme, raw_call in phenotypes.items():
            if not isinstance(raw_call, dict):
                continue
            call_obj = cast(dict[str, Any], raw_call)
            per_file[str(scheme)] = Call(
                phenotype=call_obj.get("phenotype"),
                score=call_obj.get("score", 0.0) or 0.0,
                confidence=call_obj.get("confidence", "low"),
                scheme=str(scheme),
            )
        calls[str(row["file"])] = per_file
    return single, calls


def cluster_scheme_calls(
    parsed: tuple[bool, dict[str, dict[str, Call]]], scheme: str
) -> dict[str, Call]:
    """Extract one stage scheme's calls from a parsed cluster document."""
    single, by_file = parsed
    calls: dict[str, Call] = {}
    for file, schemes in by_file.items():
        call = schemes.get("") if single else schemes.get(scheme)
        if call is None:
            continue
        calls[file] = Call(
            phenotype=call.phenotype,
            score=call.score,
            confidence=call.confidence,
            scheme=scheme,
        )
    return calls


def cluster_calls_from_text(text: str, scheme: str) -> dict[str, Call]:
    """Extract one scheme's per-file calls from a cluster screen JSON document."""
    return cluster_scheme_calls(cluster_all_calls_from_text(text), scheme)
