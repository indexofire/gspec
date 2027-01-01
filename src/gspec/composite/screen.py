"""The ``gspec screen -d <composite>`` surface: stream the fused table."""

from pathlib import Path

from gspec.composite.models import read_composite
from gspec.composite.render import (
    composite_tsv_file_chunk,
    composite_tsv_preamble,
    render_composite_json,
)
from gspec.composite.run import iter_composite
from gspec.engines import Emit, OutputFormat
from gspec.errors import usage_fail
from gspec.progress import ChunkSink, screen_progress, terminal_rule


def run_composite_screen(
    inputs: list[Path],
    document_path: Path,
    *,
    datadir: Path | None,
    threads: int,
    jobs: int,
    quiet: bool,
    noheader: bool,
    output_format: OutputFormat,
    emit: Emit | None,
    stdout_emit: bool,
    nopath: bool = False,
) -> str:
    """Run a composite database and stream its fused typing result.

    A composite carries ``composite.json`` instead of a panel: `screen` runs its
    stages per genome and renders the fused call — TSV/CSV rows stream as each
    genome finishes all stages (head-of-line in input order), while JSON is one
    ``gspec.composite_result/1`` document emitted at the end.
    """
    if output_format is OutputFormat.md:
        usage_fail("--format md is not available for an analysis scheme (use tsv or json)")
    if jobs < 1:
        usage_fail(f"--jobs must be >= 1: got {jobs}")
    if threads < 1:
        usage_fail(f"--threads must be >= 1: got {threads}")
    document = read_composite(document_path)
    with screen_progress(inputs, quiet=quiet) as (bar, task_id):

        def describe(path: Path) -> None:
            if task_id is not None:
                bar.describe(path.name)

        sink = ChunkSink(emit, stdout=stdout_emit, bar=bar)
        results = iter_composite(
            inputs,
            document,
            datadir=datadir,
            threads=threads,
            jobs=jobs,
            on_start=describe,
            on_done=bar.advance,
        )
        if output_format is OutputFormat.json:
            sink(render_composite_json(list(results), document))
        else:
            as_csv = output_format is OutputFormat.csv
            sink(composite_tsv_preamble(noheader=noheader, as_csv=as_csv))
            separator = terminal_rule() if stdout_emit and not as_csv else ""
            if separator and not noheader:
                sink(separator)
            first = True
            for result in results:
                if not first and separator:
                    sink(separator)
                first = False
                sink(composite_tsv_file_chunk(result, document, nopath=nopath, as_csv=as_csv))
            if separator:
                sink(separator)
    return sink.text()


__all__ = ["run_composite_screen"]
