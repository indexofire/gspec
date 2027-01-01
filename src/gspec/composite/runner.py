"""Prepared, per-file execution of a composite pipeline.

The composite runner screens one input genome at a time through every
declared stage, so its fused row can stream as soon as that genome finishes
while ``--jobs`` still runs independent genomes in parallel. Stage setup
(database lookup, typing documents, BLAST dbtype, sketch libraries, primer
pairs) happens once in :func:`prepare_plan`; the resulting :class:`CompositePlan`
is passed to workers and each worker reuses the process's existing database
caches for every genome it handles. The stage evaluators are the same ones
the buffered runner used, so output remains byte-identical.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from gspec.align.blast import ensure_blast, normalize_query, screen_file
from gspec.align.mash import DEFAULT_NEIGHBOURS, SketchLibrary
from gspec.cluster.core import load_features, require_typing
from gspec.composite.calls import Call, FileCall
from gspec.composite.cluster import (
    cluster_all_calls_from_text,
    cluster_scheme_calls,
    cluster_screen_text,
)
from gspec.composite.gene import evaluate_gene_table, screen_gene_table
from gspec.composite.kmer import kmer_calls, kmer_reference_sets
from gspec.composite.mash import mash_calls
from gspec.composite.models import CompositeDocument, CompositeStage
from gspec.composite.pcr import base_type, load_primers, primer_products, primer_refine
from gspec.composite.stages import (
    gene_params,
    stage_database,
    stage_library,
    stage_scheme,
)
from gspec.db import core as db
from gspec.errors import ensure_input_file
from gspec.formats.tsv import format_tsv
from gspec.progress import map_processes
from gspec.report import Report, ScreeningParams
from gspec.screening import whole_genome
from gspec.screening.cluster import resolve_cluster_params
from gspec.screening.contigs import find_sketch_library
from gspec.screening.defaults import screen_defaults
from gspec.typing.models import TypingDocument, validate_references


@dataclass(frozen=True)
class _GeneDbPlan:
    """One gene database screened by the pipeline, with its setup resolved."""

    database: db.Database
    params: ScreeningParams
    typing: TypingDocument
    dbtype: Literal["nucl", "prot"]
    library: SketchLibrary | None
    neighbours: int
    threads: int

    def screen_report(self, path: Path) -> Report:
        report = screen_file(
            path,
            self.database,
            self.params,
            dbtype=self.dbtype,
            merge_fragments=self.params.merge_fragments,
        )
        fasta_text = normalize_query(path)[0]
        return whole_genome.annotate(
            report,
            self.database,
            self.library,
            neighbours=self.neighbours,
            threads=self.threads,
            fasta_text=fasta_text,
        )


@dataclass(frozen=True)
class CompositePlan:
    """Everything a worker needs to evaluate one genome through a pipeline."""

    document: CompositeDocument
    datadir: Path | None
    threads: int
    cache_dir: Path | None
    gene_dbs: dict[str, _GeneDbPlan]
    cluster_dbs: dict[str, db.Database]
    kmer_dbs: dict[str, db.Database]
    mash_libraries: dict[str, SketchLibrary]
    pcr_primers: dict[str, tuple[Any, ...]]
    schemes: dict[str, str]


def prepare_plan(
    document: CompositeDocument,
    *,
    datadir: Path | None,
    threads: int,
    cache_dir: Path | None = None,
) -> CompositePlan:
    """Resolve every stage's databases, typing, libraries and primers once.

    Configuration errors (missing database, typing/features/scheme problem,
    malformed k-mer set, missing primer file) surface here before any input
    is screened or any row emitted.
    """
    db_stages = tuple(stage for stage in document.stages if stage.kind == "db")
    kmer_stages = tuple(stage for stage in document.stages if stage.kind == "kmer")
    mash_stages = tuple(stage for stage in document.stages if stage.kind == "mash")
    primer_stages = tuple(stage for stage in document.stages if stage.kind == "pcr")

    databases: dict[str, db.Database] = {}
    typing_docs: dict[str, TypingDocument] = {}
    schemes: dict[str, str] = {}

    for stage in db_stages:
        database = databases.get(stage.db)
        if database is None:
            database = stage_database(document, stage.db, datadir)
            databases[stage.db] = database
            typing_docs[stage.db] = require_typing(database)
        schemes[stage.name] = stage_scheme(typing_docs[stage.db], stage)
        if database.kind == "cluster":
            validate_references(typing_docs[stage.db], load_features(database))
            resolve_cluster_params(
                database,
                stage.min_gene_cov if stage.min_gene_cov is not None else 90.0,
                90.0,
                stage.min_cluster_cov if stage.min_cluster_cov is not None else 96.0,
                threads,
            )

    gene_dbs: dict[str, _GeneDbPlan] = {}
    cluster_dbs: dict[str, db.Database] = {}
    gene_stage_dbs = [stage for stage in db_stages if databases[stage.db].kind != "cluster"]
    if gene_stage_dbs:
        ensure_blast()
    for stage in db_stages:
        database = databases[stage.db]
        if database.kind == "cluster":
            cluster_dbs[stage.db] = database
            continue
        if stage.db in gene_dbs:
            continue
        defaults = screen_defaults(database)
        params = gene_params(database, defaults, threads)
        dbtype = db.blast_db_info(database.sequences_path).dbtype
        library = find_sketch_library(database)
        top = DEFAULT_NEIGHBOURS
        if defaults is not None and defaults.contigs.mash_neighbours is not None:
            top = defaults.contigs.mash_neighbours
        gene_dbs[stage.db] = _GeneDbPlan(
            database=database,
            params=params,
            typing=typing_docs[stage.db],
            dbtype=dbtype,
            library=library,
            neighbours=top,
            threads=threads,
        )

    kmer_dbs: dict[str, db.Database] = {}
    for stage in kmer_stages:
        database = databases.get(stage.db)
        if database is None:
            database = stage_database(document, stage.db, datadir)
            databases[stage.db] = database
        kmer_reference_sets(database.path, stage)
        kmer_dbs[stage.db] = database

    mash_libraries: dict[str, SketchLibrary] = {}
    for stage in mash_stages:
        mash_libraries[stage.name] = stage_library(document, stage, datadir)

    pcr_primers: dict[str, tuple[Any, ...]] = {}
    for stage in primer_stages:
        pcr_primers[stage.name] = load_primers(stage, document)

    return CompositePlan(
        document=document,
        datadir=datadir,
        threads=threads,
        cache_dir=cache_dir,
        gene_dbs=gene_dbs,
        cluster_dbs=cluster_dbs,
        kmer_dbs=kmer_dbs,
        mash_libraries=mash_libraries,
        pcr_primers=pcr_primers,
        schemes=schemes,
    )


def apply_conflicts(
    document: CompositeDocument,
    winner: tuple[CompositeStage, Call],
    calls: dict[str, Call | None],
    stages: dict[str, CompositeStage],
) -> tuple[CompositeStage, Call]:
    """Swap a winning call for a declared override stage's call.

    Published assays carry documented cross-reactivity exceptions ("the HS41
    marker also amplifies in HS55 strains: trust the locus there"). The pipeline
    applies them between the cascade and any PCR refinement, and only when both
    competing calls were accepted on their own gates.
    """
    stage, call = winner
    base = base_type(call.phenotype or "")
    for rule in document.conflicts:
        when_stage = rule.when.stage
        if when_stage is not None and when_stage != stage.name:
            continue
        if base_type(rule.when.phenotype) != base:
            continue
        target = base_type(rule.override.phenotype)
        candidates = [rule.override.stage] if rule.override.stage is not None else list(stages)
        for name in candidates:
            override_stage = stages.get(name)
            override_call = calls.get(name)
            if override_stage is None or not accept(override_call, override_stage):
                continue
            assert override_call is not None
            if base_type(override_call.phenotype or "") != target:
                continue
            return override_stage, override_call
    return winner


def accept(call: Call | None, stage: CompositeStage) -> bool:
    """Whether a stage's call is usable: designated, and clearing the stage gates."""
    if call is None or call.phenotype is None:
        return False
    if call.confidence == "low":
        return False
    if call.score < stage.min_score:
        return False
    return not (stage.require_confidence == "high" and call.confidence != "high")


def _gene_table(plan: CompositePlan, gene_plan: _GeneDbPlan, path: Path) -> str:
    if plan.cache_dir is not None:
        return screen_gene_table(
            gene_plan.database,
            [path],
            gene_plan.params,
            datadir=plan.datadir,
            jobs=1,
            cache_dir=plan.cache_dir,
        )
    report = gene_plan.screen_report(path)
    return format_tsv([report], csv=False, noheader=False, nopath=False)


def run_planned_file(plan: CompositePlan, path: Path) -> FileCall:
    """Evaluate one genome through every stage and fuse its call."""
    document = plan.document
    label = str(path)
    evidence_stages = tuple(
        stage for stage in document.stages if stage.kind in ("db", "kmer", "mash")
    )
    primer_stages = tuple(stage for stage in document.stages if stage.kind == "pcr")
    calls_by_stage: dict[str, Call | None] = {}

    gene_results: dict[str, dict[str, dict[str, Call]]] = {}
    cluster_results: dict[tuple[str, float | None, float | None], str] = {}
    for stage in evidence_stages:
        database = None
        if stage.kind == "db":
            database = plan.cluster_dbs.get(stage.db)
            if database is not None:
                key = (stage.db, stage.min_cluster_cov, stage.min_gene_cov)
                text = cluster_results.get(key)
                if text is None:
                    text = cluster_screen_text(
                        database,
                        [path],
                        stage,
                        datadir=plan.datadir,
                        threads=plan.threads,
                        jobs=1,
                        cache_dir=plan.cache_dir,
                    )
                    cluster_results[key] = text
                parsed = cluster_all_calls_from_text(text)
                call = cluster_scheme_calls(parsed, plan.schemes[stage.name]).get(label)
            else:
                evaluated = gene_results.get(stage.db)
                if evaluated is None:
                    gene_plan = plan.gene_dbs[stage.db]
                    evaluated = evaluate_gene_table(
                        _gene_table(plan, gene_plan, path), gene_plan.typing
                    )
                    gene_results[stage.db] = evaluated
                per_scheme = evaluated.get(label, {})
                call = per_scheme.get(plan.schemes[stage.name])
        elif stage.kind == "kmer":
            kernel = kmer_calls(plan.kmer_dbs[stage.db], stage, [path], jobs=1)
            call = kernel.get(label)
        else:
            library = plan.mash_libraries[stage.name]
            call = mash_calls(library, stage, [path], jobs=1, threads=plan.threads).get(label)
        calls_by_stage[stage.name] = call

    stage_by_name = {stage.name: stage for stage in evidence_stages}
    winner: tuple[CompositeStage, Call] | None = None
    for stage in evidence_stages:
        call = calls_by_stage[stage.name]
        if accept(call, stage):
            assert call is not None
            winner = apply_conflicts(document, (stage, call), calls_by_stage, stage_by_name)
            break

    if winner is None:
        phenotype, tier, stage_name, score = document.fallback, "-", "-", 0.0
    else:
        stage, call = winner
        phenotype = call.phenotype or document.fallback
        tier, stage_name, score = stage.tier, stage.name, call.score

    products_by_stage: dict[str, dict[str, list[int]]] = {}
    for pcr_stage in primer_stages:
        source_phenotype = winner[1].phenotype if winner is not None else None
        products = primer_products(
            pcr_stage,
            [path],
            plan.pcr_primers[pcr_stage.name],
            1,
            phenotypes={label: source_phenotype},
        )
        products_by_stage[pcr_stage.name] = products.get(label, {})

    for pcr_stage in primer_stages:
        refined = primer_refine(
            pcr_stage,
            (phenotype, stage_name, score),
            products_by_stage.get(pcr_stage.name, {}),
        )
        if refined is None:
            continue
        phenotype, stage_name, score = refined
        tier = pcr_stage.tier
        break

    evidence_items: tuple[tuple[str, Call | str | None], ...] = tuple(
        (name, calls_by_stage[name]) for name in calls_by_stage
    )
    for pcr_stage in primer_stages:
        products = tuple(
            (name, f"{sizes[0]}bp")
            for name, sizes in sorted(products_by_stage.get(pcr_stage.name, {}).items())
        )
        evidence_items += (
            (
                pcr_stage.name,
                "+".join(f"{name}({size})" for name, size in products) or None,
            ),
        )

    return FileCall(
        file=label,
        phenotype=phenotype,
        tier=tier,
        stage=stage_name,
        score=score,
        evidence=evidence_items,
    )


@dataclass(frozen=True)
class CompositeTask:
    """Picklable worker payload: the prepared plan plus one input."""

    plan: CompositePlan
    path: Path


def composite_task(task: CompositeTask) -> FileCall:
    return run_planned_file(task.plan, task.path)


def iter_composite(
    paths: list[Path],
    document: CompositeDocument,
    *,
    datadir: Path | None,
    threads: int = 1,
    jobs: int = 1,
    cache_dir: Path | None = None,
    on_start: Callable[[Path], None] | None = None,
    on_done: Callable[[], None] | None = None,
) -> Iterator[FileCall]:
    """Yield one fused :class:`FileCall` per input, in input order.

    Stage setup is validated before the first row; with ``jobs > 1`` genomes
    run in worker processes and results stay head-of-line in input order.
    """
    for path in paths:
        ensure_input_file(path)
    plan = prepare_plan(document, datadir=datadir, threads=threads, cache_dir=cache_dir)
    if jobs <= 1 or len(paths) <= 1:

        def sequential() -> Iterator[FileCall]:
            for path in paths:
                if on_start is not None:
                    on_start(path)
                result = run_planned_file(plan, path)
                if on_done is not None:
                    on_done()
                yield result

        return sequential()
    tasks = [CompositeTask(plan=plan, path=path) for path in paths]
    return map_processes(tasks, composite_task, jobs=jobs, on_done=on_done)
