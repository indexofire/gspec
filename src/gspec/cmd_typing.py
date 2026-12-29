"""The `gspec typing` command: designation from screen result tables.

Lives outside cli.py to keep that module small; cli.py registers it via
``register_typing_command``. The second stage of the designation pipeline:
``gspec screen -o result.json --db NAME`` detects genes (contig or reads
mode; stdout defaults to TSV and an ``--output`` file follows its suffix,
unknown suffixes defaulting to JSON), then ``gspec typing result.json``
resolves NAME from the report and designates (the use-case lives in
gspec.typing.ops).
The table also arrives on stdin: ``gspec screen 1.fna --db NAME | gspec
typing`` types the piped output, and the explicit ``-`` marker reads stdin
even under a terminal (until EOF).
"""

import sys
from pathlib import Path

import click

from gspec.dispatch import (
    datadir_option,
    dispatch,
    output_target,
    quiet_option,
    stdin_is_tty,
    stdin_requested,
)
from gspec.engines import OutputFormat, resolve_output_format
from gspec.typing.ops import run_typing


def _stdin_is_tty() -> bool:
    """Whether stdin is a terminal — the injectable probe behind the
    bare-help guard (a CliRunner stdin is never a tty)."""
    return stdin_is_tty()


@click.argument(
    "files",
    nargs=-1,
    required=False,
    type=click.Path(path_type=Path),
    help=(
        "gspec/abricate screen result TSV/CSV file(s) to type — contig"
        " (FILE/%IDENTITY/%COVERAGE) and reads (#SAMPLE/BREADTH%) tables are"
        " accepted, plus cluster JSON (gspec.cluster/2 or gspec.locus_map/1);"
        " '-' = stdin."
    ),
)
@datadir_option()
@click.option(
    "--format",
    "-f",
    "output_format",
    type=click.Choice(
        [
            OutputFormat.tsv.value,
            OutputFormat.csv.value,
            OutputFormat.json.value,
            OutputFormat.md.value,
        ]
    ),
    default=None,
    help=(
        "Output format: tsv, csv, json, or md. Defaults to tsv on stdout;"
        " with --output the suffix selects .tsv/.csv/.md and unknown suffixes"
        " default to json."
    ),
)
@click.option(
    "--scheme",
    "-s",
    "schemes",
    multiple=True,
    metavar="NAME",
    help=(
        "Restrict typing to the named scheme (repeatable); defaults to every"
        " scheme in the database. Output preserves scheme declaration order."
    ),
)
@quiet_option()
@click.option(
    "--serovar-lang",
    "--lang",
    "-l",
    "serovar_lang",
    type=click.Choice(["en", "zh"], case_sensitive=False),
    default="en",
    help=(
        "Language for serovar names in serotype calls: en (default, unchanged"
        " English names) or zh (Simplified Chinese names from the database's"
        " serovar_names_zh table; names without an entry stay in English)."
    ),
)
@click.option(
    "--output",
    "-o",
    type=click.Path(path_type=Path),
    help=(
        "Write the typing results to PATH instead of stdout (truncates; the"
        " suffix selects .tsv/.csv/.md, otherwise json unless --format is"
        " given; stdout then carries no data)."
    ),
)
@click.pass_context
def typing_command(
    ctx: click.Context,
    files: tuple[Path, ...],
    datadir: Path | None,
    output_format: str | None,
    schemes: tuple[str, ...],
    quiet: bool,
    serovar_lang: str,
    output: Path | None,
) -> None:
    """Designate phenotypes from screen result tables or cluster JSON.

    Gene databases evaluate the table; cluster JSON is already designated by
    ``gspec screen`` and is rendered into the same concise typing result.
    """
    args = list(files or [])
    # Bare invocation at a terminal keeps the help-on-bare policy; with a
    # pipe attached the table arrives on stdin. Runs before dispatch so the
    # help path exits cleanly — never through the error-envelope handler.
    if not args and _stdin_is_tty():
        click.echo(ctx.get_help())
        ctx.exit(2)

    def run() -> None:
        use_stdin = stdin_requested(args, noun="screen result", verb="type")
        paths = [] if use_stdin else args
        resolved_format = resolve_output_format(
            OutputFormat(output_format) if output_format is not None else None, output
        )
        with output_target(output) as deliver:
            # run_typing emits its output through `deliver`; echoing the
            # return value here would duplicate every byte.
            run_typing(
                paths,
                datadir,
                resolved_format,
                quiet,
                emit=deliver,
                stdin_stream=sys.stdin if use_stdin else None,
                tty=output is None and sys.stdout.isatty(),
                serovar_lang="zh" if serovar_lang.lower() == "zh" else "en",
                schemes=schemes,
            )

    dispatch(run)


def register_typing_command(app: click.Group) -> None:
    """Attach the typing command to the CLI app (bare invocation at a
    terminal prints help; piped stdin types without arguments)."""
    app.command("typing")(typing_command)
