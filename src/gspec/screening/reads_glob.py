"""The positional-FASTQ wildcard screening use-case (docs/reads.md extension).

``gspec screen -d db *.fastq.gz``: when every positional file is FASTQ (by
extension, or content sniff for ambiguous names — the classification lives
in :func:`gspec.screening.cmd_reads_args.reads_positional`), the command enters reads mode
without ``--r1``/``--r2`` and gspec.readpairs infers samples from filename
conventions. The document carries ONE files[] entry per sample (the union
over that sample's lanes) keyed by the sample name; the single-sample
``--r1``/``--r2`` path in :mod:`gspec.screening.reads_run` is untouched.

Streaming/parallel contract (the run_screen mirror): ``--jobs N`` screens
samples concurrently — executor.map yields positionally, so results stay in
sample order and a failing sample raises at its position, like the
sequential loop. With ``emit`` the streaming formats lead with a static
preamble first and one chunk per completed sample, head-of-line in sample
order under ``--jobs``; json stays a single document emitted once at the
end. Chunk concatenation is always byte-identical to the buffered return
value.
"""

from collections.abc import Callable, Iterator
from datetime import UTC, datetime
from pathlib import Path

import click

from gspec.cluster.kmerdb import read_kmerdb
from gspec.db.bundled import resolve_screen_datadir
from gspec.engines import Emit
from gspec.errors import ensure_input_file, usage_fail
from gspec.formats.md import reads_md_chunk, reads_md_preamble
from gspec.formats.reads_json import render_reads2_json, render_reads_json
from gspec.formats.reads_tsv import reads_tsv_chunk, reads_tsv_preamble
from gspec.progress import (
    ChunkSink,
    map_inputs,
    screen_progress,
    terminal_rule,
    warn_oversubscription,
)
from gspec.screening.contigs import OutputFormat, find_database
from gspec.screening.readpairs import SampleLanes, pair_samples
from gspec.screening.reads import ReadsParams, ReadsReport, ReadTypeEnum, screen_reads
from gspec.screening.reads_run import (
    reject_blastn_thresholds,
    resolve_read_preset,
    screen_reads_kmer,
    validate_reads_usage,
)


def run_screen_reads_positional(
    files: list[Path],
    db_name: str,
    datadir: Path | None,
    read_type: ReadTypeEnum | None,
    min_breadth: float,
    min_identity: float,
    min_mapq: int,
    threads: int,
    output_format: OutputFormat | None,
    quiet: bool,
    warn: Callable[[str], None],
    debug: bool = False,
    minid: float = 80.0,
    mincov: float = 80.0,
    jobs: int = 1,
    emit: Emit | None = None,
    all_genes: bool = False,
    stdout_emit: bool = False,
    min_depth: float = 0.0,
    min_relative_depth: float = 0.0,
    relative_to: str = "lpxA",
) -> str:
    """Screen positional FASTQ file(s) as auto-paired samples: one minimap2
    run per lane, per-sample union, one files[] entry per sample (reads[]
    carries the sample key; the lane files parade on stderr). tsv is the
    default format (streaming: header, then one chunk per sample); json
    stays the opt-in single document (docs/reads.md); a nonzero
    --min-identity/--min-mapq turns on gspec.reads/2 alignment filtering.
    Returns the full output for the caller to echo (MCP contract), and when
    ``emit`` is given also hands each rendered chunk to it as soon as the
    chunk exists (module docstring)."""
    validate_reads_usage(
        min_breadth, min_identity, min_mapq, threads, min_depth, min_relative_depth
    )
    reject_blastn_thresholds(minid, mincov, "positional reads")
    if jobs < 1:
        usage_fail(f"--jobs must be >= 1: got {jobs}")
    for path in files:
        ensure_input_file(path, "reads file")
    database = find_database(resolve_screen_datadir(datadir, db_name), db_name, quiet=quiet)
    if database.kind == "cluster":
        usage_fail(
            "cluster databases are assembly-contig screening only;"
            " positional FASTQ reads are not available (use --r1/--r2 with a"
            " kmer.json cluster database for the k-mer containment path)"
        )
    if database.kind == "composite":
        usage_fail(
            "composite databases are assembly-contig screening only;"
            " positional FASTQ reads are not available"
            " (use gspec screen -d NAME with positional FASTA)"
        )
    samples = pair_samples(files, warn=warn)
    lanes = [lane for sample in samples for lane in sample.lanes]
    resolved = resolve_read_preset(lanes, read_type, quiet)
    gene_kmer = database.kind == "gene" and read_kmerdb(database.path) is not None
    warn_oversubscription(jobs, threads, quiet=quiet)

    def screen_sample(sample: SampleLanes) -> ReadsReport:
        if task_id is not None:
            # Bar active: its description carries the sample (notes suppressed).
            bar.describe(sample.sample)
        elif not quiet:
            read_list = ", ".join(
                str(path) for lane in sample.lanes for path in lane if path is not None
            )
            click.echo(f"Screening sample {sample.sample} reads: {read_list}", err=True)
        if gene_kmer:
            sample_files = [path for lane in sample.lanes for path in lane if path is not None]
            report = screen_reads_kmer(
                sample_files,
                db_name,
                min_breadth,
                min_identity,
                datadir,
                quiet=quiet,
                min_depth=min_depth,
                min_relative_depth=min_relative_depth,
            )
        else:
            report = screen_reads(
                list(sample.lanes),
                database,
                read_type=resolved.value,
                min_breadth=min_breadth,
                threads=threads,
                debug=debug,
                min_identity=min_identity,
                min_mapq=min_mapq,
                min_depth=min_depth,
                min_relative_depth=min_relative_depth,
                relative_to=relative_to,
            )
        present = sum(1 for gene in report.genes if gene.present)
        if task_id is None and not quiet:
            click.echo(f"Detected {present} present genes in sample {sample.sample}", err=True)
        return report.model_copy(update={"reads": (sample.sample,)})

    def iter_reports() -> Iterator[ReadsReport]:
        yield from map_inputs(samples, screen_sample, jobs=jobs, on_done=bar.advance)

    params = ReadsParams(
        db=db_name,
        read_type=resolved.value,
        min_breadth=min_breadth,
        threads=threads,
        min_identity=min_identity,
        min_mapq=min_mapq,
        min_depth=min_depth,
        min_relative_depth=min_relative_depth,
        relative_to=relative_to,
    )
    now = datetime.now(UTC)
    reads2 = min_identity > 0.0 or min_mapq > 0 or min_depth > 0.0 or min_relative_depth > 0.0
    relative = min_relative_depth > 0.0
    fmt = output_format if output_format is not None else OutputFormat.tsv
    with screen_progress(samples, quiet=quiet) as (bar, task_id):
        sink = ChunkSink(emit, stdout=stdout_emit, bar=bar)

        if fmt is OutputFormat.md:
            # Static frontmatter leads (knowable before sample 1), then one
            # section per sample the moment it completes — head-of-line in
            # sample order under --jobs (the cluster_md precedent; run totals
            # live in the JSON document only).
            sink(reads_md_preamble(params, now=now, reads2=reads2))
            for report in iter_reports():
                sink(reads_md_chunk(report, reads2=reads2))
        elif fmt is OutputFormat.tsv or fmt is OutputFormat.csv:
            # The default table format: the header is emitted LAZILY with the
            # first sample's chunk — per-sample stderr progress ("Screening
            # sample …", "Detected … genes") then precedes the table on the
            # terminal (rightsholder UX), instead of the header printing
            # before any sample has started.
            csv = fmt is OutputFormat.csv
            separator = terminal_rule() if stdout_emit and not csv else ""
            header_pending = True
            first = True
            for report in iter_reports():
                if header_pending:
                    sink(reads_tsv_preamble(reads2=reads2, relative=relative, csv=csv))
                    if separator:
                        sink(separator)
                    header_pending = False
                if not first and separator:
                    sink(separator)
                first = False
                sink(
                    reads_tsv_chunk(
                        report,
                        reads2=reads2,
                        relative=relative,
                        csv=csv,
                        all_genes=all_genes,
                    )
                )
            if separator:
                sink(separator)
            if header_pending and not sink.text():
                sink(reads_tsv_preamble(reads2=reads2, relative=relative, csv=csv))
        else:
            render = render_reads2_json if reads2 else render_reads_json
            sink(render(list(iter_reports()), params, now=now))
    return sink.text()
