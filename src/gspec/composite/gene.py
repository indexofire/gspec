"""The `db` composite stage on a GENE database: one screen table, then designation."""

from pathlib import Path

from gspec.align.mash import SKETCH_FILENAME
from gspec.composite.calls import Call
from gspec.composite.stages import (
    cache_path,
    database_fingerprint,
    inputs_digest,
    write_cache_text,
)
from gspec.db import core as db
from gspec.engines import OutputFormat
from gspec.errors import InputError
from gspec.report import ScreeningParams
from gspec.screening.contigs import run_screen
from gspec.typing.gene import evaluate_gene_calls
from gspec.typing.input import read_typing_input
from gspec.typing.models import TypingDocument


def screen_gene_table(
    database: db.Database,
    paths: list[Path],
    params: ScreeningParams,
    *,
    datadir: Path | None,
    jobs: int,
    cache_dir: Path | None = None,
) -> str:
    """The stage's gspec screen TSV (gene path), built in-process.

    With ``cache_dir`` the table is reused across runs: screening is the
    expensive half of a pipeline, and re-tuning only the typing layer (or the
    fusion) should not re-align thousands of genomes.
    """
    # A database that declares a sketch library screens with the mash
    # prescreen (extra `mash__` rows), so a table cached without it is stale.
    prescreen = "mash" if (database.path / SKETCH_FILENAME).is_file() else "plain"
    key = (
        f"{database.name}-{params.minid:g}-{params.mincov:g}"
        f"-{params.coverage}-{params.dedup}-{params.min_aligned_len}"
        f"-{'m' if params.merge_fragments else 'n'}-{'s' if params.allele_sketch else 'n'}"
        f"-{params.blast_task}-{params.blast_word_size}-{prescreen}"
        f"-{database_fingerprint(database)}-{inputs_digest(paths)}"
    )
    if cache_dir is not None:
        cached = cache_path(cache_dir, key, "tsv")
        if cached.is_file():
            return cached.read_text(encoding="utf-8")
    text = run_screen(
        paths,
        database.name,
        datadir,
        params.minid,
        params.mincov,
        params.threads,
        jobs,
        None,
        True,  # quiet: the pipeline owns progress reporting
        False,  # noheader
        False,  # nopath: FILE stays the caller's label so stages key by input
        False,
        OutputFormat.tsv,
        merge_fragments=params.merge_fragments,
        coverage=params.coverage,
        dedup=params.dedup,
        min_aligned_len=params.min_aligned_len,
        allele_sketch=params.allele_sketch,
        blast_task=params.blast_task,
        blast_word_size=params.blast_word_size,
        database=database,
    )
    if cache_dir is not None:
        write_cache_text(cache_path(cache_dir, key, "tsv"), text)
    return text


def evaluate_gene_table(
    table_text: str,
    document: TypingDocument,
) -> dict[str, dict[str, Call]]:
    """Every file's calls for every scheme: parse the table and evaluate the
    typing document once, shared by all stages that name the same database.

    A stage that found nothing is not an error: the composite must fall
    through to the next stage (amplicon fallback, or the document's fallback)
    instead of aborting the whole pipeline with TYPING_NO_DATA.
    """
    try:
        table = read_typing_input([], stdin_text=table_text)
    except InputError as exc:
        if exc.code == "TYPING_NO_DATA":
            return {}
        raise
    evaluated: dict[str, dict[str, Call]] = {}
    for entry in table.files:
        phenotypes = evaluate_gene_calls(entry.calls, document)
        evaluated[entry.file] = {
            scheme: Call(
                phenotype=call.phenotype,
                score=call.score if call.phenotype is not None else 0.0,
                confidence=call.confidence,
                scheme=scheme,
            )
            for scheme, call in phenotypes.items()
        }
    return evaluated


def gene_calls(
    table_text: str,
    document: TypingDocument,
    scheme: str,
) -> dict[str, Call]:
    """Per-file designation of the gene-path table under one scheme."""
    evaluated = evaluate_gene_table(table_text, document)
    return {file: calls[scheme] for file, calls in evaluated.items() if scheme in calls}
