"""The `gspec typing` use-case: designation from screen result tables.

Stage 2 of the two-stage pipeline (rightsholder design): ``gspec screen
-o result.tsv --db NAME`` detects genes (contig mode, or reads mode's
``#SAMPLE``/``BREADTH%`` table); this use-case reads the table(s), resolves
NAME from the DATABASE column under --datadir (the default resolution —
bundled databases still materialize on first use), loads the database's
typing.json, and runs the shared gene-path engine
(:func:`gspec.typing.gene.evaluate_gene_calls`) over each FILE's folded
gene calls. Cluster databases refuse with a typed error: their typing is
integrated into ``gspec screen``.  Cluster JSON results (``gspec.cluster/2``
or ``gspec.locus_map/1``) are accepted as a concise-formatting path: their
already-evaluated ``phenotypes`` map is rendered as the same
``gspec.typing_result/1`` document, without re-running the aligner.
"""

import sys
from datetime import UTC, datetime
from pathlib import Path

import click

from gspec.cluster.core import require_typing
from gspec.db.bundled import resolve_screen_datadir
from gspec.db.core import Database
from gspec.dbcodec import decode_seqid
from gspec.engines import Emit, OutputFormat
from gspec.errors import DatabaseError, usage_fail
from gspec.fasta import iter_fasta_headers
from gspec.formats.typing_result import (
    TypingFileResult,
    render_typing_md,
    render_typing_result_json,
    typing_file_chunk,
    typing_tsv_preamble,
)
from gspec.progress import ChunkSink
from gspec.screening.contigs import find_database
from gspec.typing.cluster_input import read_cluster_typing_input
from gspec.typing.gene import evaluate_gene_calls
from gspec.typing.input import STDIN_LABEL, FileGeneCalls, read_typing_input
from gspec.typing.phase import annotate_phase_calls
from gspec.typing.serotype_engine import evaluate_serotype
from gspec.typing.serotype_models import (
    AnySerotypeDocument,
    SerotypeDocumentV2,
    load_serotype,
    validate_serotype_references,
)
from gspec.typing.serovar_names import (
    SEROVAR_LANGUAGES,
    SerovarLanguage,
    SerovarNameTable,
)


def _resolve_database(table_database: str, datadir: Path | None, quiet: bool) -> Database:
    """The database every row screened against, refusing cluster databases."""
    database = find_database(
        resolve_screen_datadir(datadir, table_database), table_database, quiet=quiet
    )
    if database.kind == "cluster":
        raise DatabaseError(
            f"database {table_database!r} is a cluster database; cluster typing is integrated"
            f" into screening — `gspec screen --db {table_database}` already emits the phenotype",
            code="TYPING_CLUSTER_DB",
            context={"db": table_database},
        )
    return database


def _database_gene_ids(database: Database) -> frozenset[str]:
    return frozenset(
        decode_seqid(seqid, database.name).gene
        for seqid, _description in iter_fasta_headers(database.sequences_path)
    )


def _serotype_result(
    entry: FileGeneCalls,
    document: AnySerotypeDocument,
    names: SerovarNameTable | None = None,
) -> TypingFileResult:
    """One file's serotype call; ``genes`` carries the decisive evidence only.

    A ranked antigen panel (``gspec.serotype/2``) cross-hits dozens of
    near-identical sibling alleles at one locus (measured: 1,070 gene ids in
    one genome's table, three of which named the families), so its GENES column
    lists one representative winning allele per antigen family — the exact hit
    the call rests on (the same allele the per-family note names), auditable
    against the screen table. A marker-set profile (``/1``) keeps every present
    gene: its panels are small curated marker sets, so the full list already is
    the audit trail.
    """
    call = evaluate_serotype(entry.calls, document)
    if names is not None:
        call = names.call(call)
    if not isinstance(document, SerotypeDocumentV2):
        return TypingFileResult(
            file=entry.file, genes=tuple(sorted(entry.calls)), phenotypes={"serotype": call}
        )
    representative: dict[str, str] = {}
    for component in call.components:
        if not component.name.startswith("antigen:"):
            continue
        gene = component.name.split(":", 1)[1]
        representative.setdefault(gene.partition("_")[0], gene)
    return TypingFileResult(
        file=entry.file, genes=tuple(sorted(representative.values())), phenotypes={"serotype": call}
    )


def run_typing(
    paths: list[Path],
    datadir: Path | None,
    output_format: OutputFormat,
    quiet: bool,
    emit: Emit | None = None,
    stdin_text: str | None = None,
    tty: bool | None = None,
    serovar_lang: SerovarLanguage = "en",
) -> str:
    """Type every FILE of the screen result table(s) and render; returns the
    full output for the caller to echo and, when ``emit`` is given, hands
    each rendered chunk to it as soon as it exists (tsv streams per typed
    file; md/json are single documents). The table(s) arrive as ``paths``
    and/or as ``stdin_text`` — the already-read piped table, rendered under
    the ``-`` source label."""
    if serovar_lang not in SEROVAR_LANGUAGES:
        usage_fail(f"serovar language must be en or zh: got {serovar_lang!r}")
    source = [str(path) for path in paths]
    if stdin_text is not None:
        source.append(STDIN_LABEL)
    use_tty = sys.stdout.isatty() if tty is None else tty

    def render(db_name: str, results: list[TypingFileResult], *, now: datetime) -> str:
        sink = ChunkSink(emit)
        if output_format is OutputFormat.json:
            sink(render_typing_result_json(source, db_name, results, now=now))
        elif output_format is OutputFormat.md:
            sink(render_typing_md(source, db_name, results, now=now))
        else:
            sink(typing_tsv_preamble())
            for result in results:
                sink(typing_file_chunk(result, tty=use_tty))
        return sink.text()

    cluster_input = read_cluster_typing_input(paths, stdin_text)
    if cluster_input is not None:
        database, results = cluster_input
        if not quiet:
            click.echo(
                f"Typing {len(results)} file(s) against {database} (cluster result)",
                err=True,
            )
        return render(database, results, now=datetime.now(UTC))

    table = read_typing_input(paths, stdin_text)
    database = _resolve_database(table.database, datadir, quiet)
    serotype_document = load_serotype(database.path)
    if serotype_document is not None:
        validate_serotype_references(serotype_document, _database_gene_ids(database))
        if not quiet:
            click.echo(
                f"Typing {len(table.files)} file(s) against {table.database} (serotype)",
                err=True,
            )
        names = (
            SerovarNameTable(serotype_document.serovar_names_zh)
            if serovar_lang == "zh" and serotype_document.serovar_names_zh
            else None
        )
        results = [
            _serotype_result(
                annotate_phase_calls(entry, database)
                if isinstance(serotype_document, SerotypeDocumentV2)
                else entry,
                serotype_document,
                names,
            )
            for entry in table.files
        ]
    else:
        document = require_typing(database)
        if not quiet:
            click.echo(f"Typing {len(table.files)} file(s) against {table.database}", err=True)
        results = [
            TypingFileResult(
                file=entry.file,
                genes=tuple(sorted(entry.calls)),
                phenotypes=evaluate_gene_calls(entry.calls, document),
            )
            for entry in table.files
        ]
    return render(table.database, results, now=datetime.now(UTC))
