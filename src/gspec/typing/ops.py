"""The `gspec typing` use-case: designation from screen result tables.

Stage 2 of the two-stage pipeline (rightsholder design): ``gspec screen
-o result.json --db NAME`` detects genes (contig mode, or reads mode's
``#SAMPLE``/``BREADTH%`` table; stdout defaults to TSV and an ``--output``
file follows its suffix, unknown suffixes defaulting to JSON); this use-case
reads the report(s), resolves NAME from the DATABASE column under --datadir
(the default resolution —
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
from collections.abc import Sequence
from datetime import UTC, datetime
from itertools import chain
from pathlib import Path
from typing import TextIO

import click

from gspec.cluster.core import require_typing
from gspec.db.bundled import resolve_screen_datadir
from gspec.db.core import Database
from gspec.dbcodec import decode_seqid
from gspec.engines import Emit, OutputFormat
from gspec.errors import DatabaseError, InputError, usage_fail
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
from gspec.typing.input import (
    STDIN_LABEL,
    FileGeneCalls,
    fold_rows,
    read_typing_input,
    reject_cluster_table,
)
from gspec.typing.models import TypingDocument
from gspec.typing.phase import annotate_phase_calls
from gspec.typing.selection import (
    resolve_scheme_selection,
    restrict_result,
    restrict_results,
    result_scheme_names,
)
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
from gspec.typing.stream import (
    iter_row_chunks,
    iter_stream_lines,
    read_stream_line,
    read_stream_text,
)
from gspec.typing.table import ScreenRow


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


class _StreamTyping:
    """Incremental typing state for a piped TSV/CSV table.

    Database resolution and document loading happen on the first row (or
    first boundary chunk); each stream chunk is folded, evaluated and — for
    TSV — emitted immediately. JSON/Markdown outputs still need the whole
    result list (single documents), so they are rendered at finish.
    """

    def __init__(
        self,
        datadir: Path | None,
        output_format: OutputFormat,
        quiet: bool,
        emit: Emit | None,
        use_tty: bool,
        serovar_lang: SerovarLanguage,
        schemes: Sequence[str] = (),
    ) -> None:
        self.datadir = datadir
        self.output_format = output_format
        self.quiet = quiet
        self.use_tty = use_tty
        self.serovar_lang = serovar_lang
        self.schemes = schemes
        self.selected_schemes: frozenset[str] | None = None
        self.sink = ChunkSink(emit)
        self.database_name: str | None = None
        self.databases: list[str] = []
        self.database: Database | None = None
        self.serotype: AnySerotypeDocument | None = None
        self.document: TypingDocument | None = None
        self.names: SerovarNameTable | None = None
        self.results: list[TypingFileResult] = []
        self.header_written = False

    def _bind(self, table_database: str) -> None:
        self.database_name = table_database
        self.databases.append(table_database)
        database = _resolve_database(table_database, self.datadir, self.quiet)
        self.database = database
        serotype_document = load_serotype(database.path)
        if serotype_document is not None:
            validate_serotype_references(serotype_document, _database_gene_ids(database))
            self.serotype = serotype_document
            self.selected_schemes = resolve_scheme_selection(
                self.schemes, ("serotype",), db=table_database
            )
            self.names = (
                SerovarNameTable(serotype_document.serovar_names_zh)
                if self.serovar_lang == "zh" and serotype_document.serovar_names_zh
                else None
            )
        else:
            self.document = require_typing(database)
            self.selected_schemes = resolve_scheme_selection(
                self.schemes,
                tuple(scheme.name for scheme in self.document.schemes),
                db=table_database,
            )

    def _evaluate(self, entry: FileGeneCalls) -> TypingFileResult:
        if self.serotype is not None:
            assert self.database is not None
            return _serotype_result(
                annotate_phase_calls(entry, self.database)
                if isinstance(self.serotype, SerotypeDocumentV2)
                else entry,
                self.serotype,
                self.names,
            )
        assert self.document is not None
        return TypingFileResult(
            file=entry.file,
            genes=tuple(sorted(entry.calls)),
            phenotypes=evaluate_gene_calls(entry.calls, self.document),
        )

    def feed(self, rows: Sequence[ScreenRow]) -> None:
        folded = fold_rows(rows, labels=(STDIN_LABEL,))
        if self.database_name is None:
            self._bind(folded.database)
        elif folded.database != self.database_name:
            mixed = f"{self.database_name}, {folded.database}"
            raise InputError(
                f"screen results mix databases; type each database's results separately: {mixed}",
                code="DATABASE_MISMATCH",
                context={"databases": mixed},
            )
        for entry in folded.files:
            result = restrict_result(self._evaluate(entry), self.selected_schemes)
            self.results.append(result)
            if self.output_format in (OutputFormat.tsv, OutputFormat.csv):
                as_csv = self.output_format is OutputFormat.csv
                if not self.header_written:
                    self.sink(typing_tsv_preamble(as_csv=as_csv))
                    self.header_written = True
                self.sink(typing_file_chunk(result, tty=self.use_tty and not as_csv, as_csv=as_csv))

    def finish(self) -> str:
        if self.database_name is None:
            raise InputError(
                f"no screen result rows to type in: {STDIN_LABEL}",
                code="TYPING_NO_DATA",
                context={"files": STDIN_LABEL},
            )
        if not self.quiet:
            suffix = " (serotype)" if self.serotype is not None else ""
            click.echo(
                f"Typing {len(self.results)} file(s) against {self.database_name}{suffix}",
                err=True,
            )
        now = datetime.now(UTC)
        if self.output_format is OutputFormat.json:
            self.sink(
                render_typing_result_json([STDIN_LABEL], self.database_name, self.results, now=now)
            )
        elif self.output_format is OutputFormat.md:
            self.sink(render_typing_md([STDIN_LABEL], self.database_name, self.results, now=now))
        return self.sink.text()


def run_typing(
    paths: list[Path],
    datadir: Path | None,
    output_format: OutputFormat,
    quiet: bool,
    emit: Emit | None = None,
    stdin_text: str | None = None,
    tty: bool | None = None,
    serovar_lang: SerovarLanguage = "en",
    schemes: Sequence[str] = (),
    stdin_stream: TextIO | None = None,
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
    use_tty = sys.stdout.isatty() if tty is None else tty
    if stdin_stream is not None:
        first = read_stream_line(stdin_stream)
        if first is None:
            raise InputError(
                f"no screen result rows to type in: {STDIN_LABEL}",
                code="TYPING_NO_DATA",
                context={"files": STDIN_LABEL},
            )
        prefix: list[str] = []
        while first.strip() == "":
            prefix.append(first)
            next_line = read_stream_line(stdin_stream)
            if next_line is None:
                # Whitespace-only stdin is not a table; keep the buffered
                # parser's exact malformed-table error.
                stdin_text = "".join(prefix)
                break
            first = next_line
        if stdin_text is None:
            if first.lstrip().startswith("{"):
                stdin_text = "".join(prefix) + first + read_stream_text(stdin_stream)
            else:
                reject_cluster_table(STDIN_LABEL, "".join(prefix) + first)
                streamer = _StreamTyping(
                    datadir, output_format, quiet, emit, use_tty, serovar_lang, schemes
                )
                lines = chain(prefix, (first,), iter_stream_lines(stdin_stream))
                for chunk in iter_row_chunks(lines, label=STDIN_LABEL):
                    streamer.feed(chunk)
                return streamer.finish()
    if stdin_text is not None:
        source.append(STDIN_LABEL)

    def render(db_name: str, results: list[TypingFileResult], *, now: datetime) -> str:
        sink = ChunkSink(emit)
        if output_format is OutputFormat.json:
            sink(render_typing_result_json(source, db_name, results, now=now))
        elif output_format is OutputFormat.md:
            sink(render_typing_md(source, db_name, results, now=now))
        else:
            as_csv = output_format is OutputFormat.csv
            sink(typing_tsv_preamble(as_csv=as_csv))
            for result in results:
                sink(typing_file_chunk(result, tty=use_tty and not as_csv, as_csv=as_csv))
        return sink.text()

    cluster_input = read_cluster_typing_input(paths, stdin_text)
    if cluster_input is not None:
        database, results = cluster_input
        selected = resolve_scheme_selection(schemes, result_scheme_names(results), db=database)
        results = restrict_results(results, selected)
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
        selected = resolve_scheme_selection(schemes, ("serotype",), db=table.database)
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
        results = restrict_results(results, selected)
    else:
        document = require_typing(database)
        selected = resolve_scheme_selection(
            schemes, tuple(scheme.name for scheme in document.schemes), db=table.database
        )
        if not quiet:
            click.echo(f"Typing {len(table.files)} file(s) against {table.database}", err=True)
        results = restrict_results(
            [
                TypingFileResult(
                    file=entry.file,
                    genes=tuple(sorted(entry.calls)),
                    phenotypes=evaluate_gene_calls(entry.calls, document),
                )
                for entry in table.files
            ],
            selected,
        )
    return render(table.database, results, now=datetime.now(UTC))
