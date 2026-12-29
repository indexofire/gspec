"""MCP tool implementations (protocol: gspec.mcp; declarations: gspec.mcp.schemas).

Every tool mirrors its CLI twin by calling the SAME shared callables —
never a reimplementation. Failures raise typed errors; the protocol layer
renders them as isError envelopes.
"""

from collections.abc import Callable
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from gspec import paths
from gspec.db.build_ops import perform_build
from gspec.db.ops import datadir_json, db_list_json, perform_fetch
from gspec.db.query_ops import (
    DEFAULT_LIMIT,
    DEFAULT_STALE_DAYS,
    SearchField,
    outdated_tsv_lines,
    perform_outdated,
    perform_search,
)
from gspec.db.setup_ops import perform_setup
from gspec.errors import usage_fail
from gspec.formats.schemas import schema_json
from gspec.formats.summary import render_summary_json
from gspec.screening.cluster import reject_cluster_engine_flags
from gspec.screening.compat import validate_compat_abricate
from gspec.screening.contigs import (
    AlignerEnum,
    OutputFormat,
    run_screen,
)
from gspec.screening.reads import ReadTypeEnum
from gspec.screening.reads_run import run_screen_assemblies, run_screen_reads
from gspec.summary import SummaryParams, build_summary
from gspec.typing.ops import run_typing

# Parsed JSON-RPC argument containers stay dict[str, Any] until the
# per-field isinstance checks in the helpers below pin concrete types (the
# sanctioned Any boundary, card.py precedent).


def _strings(arguments: dict[str, Any], key: str, what: str) -> list[str]:
    """One JSON-RPC array-of-strings argument (``what`` names it in errors)."""
    value: Any = arguments.get(key, [])
    # items stays unnarrowed Any: iterating the isinstance-narrowed value
    # would leak Unknown into basedpyright strict; value proves list-ness.
    items: Any = arguments.get(key, [])
    if not isinstance(value, list) or not all(isinstance(item, str) for item in items):
        usage_fail(f"{key} must be an array of {what}")
    return list(items)


def _paths(arguments: dict[str, Any], key: str) -> list[Path]:
    return [Path(item) for item in _strings(arguments, key, "file path strings")]


def _string_list(arguments: dict[str, Any], key: str) -> list[str]:
    return _strings(arguments, key, "strings")


def _string(arguments: dict[str, Any], key: str, default: str) -> str:
    value = arguments.get(key, default)
    if not isinstance(value, str):
        usage_fail(f"{key} must be a string")
    return value


def _optional_string(arguments: dict[str, Any], key: str) -> str | None:
    value = arguments.get(key)
    if value is not None and not isinstance(value, str):
        usage_fail(f"{key} must be a string")
    return value


def _required_string(arguments: dict[str, Any], key: str) -> str:
    value = arguments.get(key)
    if not isinstance(value, str) or not value:
        usage_fail(f"{key} must be a non-empty string")
    return value


def _optional_path(arguments: dict[str, Any], key: str) -> Path | None:
    value = _optional_string(arguments, key)
    return None if value is None else Path(value)


def _integer(arguments: dict[str, Any], key: str, default: int) -> int:
    value = arguments.get(key, default)
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        usage_fail(f"{key} must be a non-negative integer")
    return value


def _number(arguments: dict[str, Any], key: str, default: float) -> float:
    value = arguments.get(key, default)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        usage_fail(f"{key} must be a number")
    return float(value)


def _flag(arguments: dict[str, Any], key: str) -> bool:
    value = arguments.get(key, False)
    if not isinstance(value, bool):
        usage_fail(f"{key} must be a boolean")
    return value


_ALIASED_SCREEN_KEYS = {
    "mergeFragments": "merge_fragments",
    "minGeneCov": "min_gene_cov",
    "minGeneId": "min_gene_id",
    "minClusterCov": "min_cluster_cov",
}


def _mash_neighbours(arguments: dict[str, Any]) -> int | None:
    """``mash_neighbours``: None when omitted, else an integer >= 1 (the cap on
    the neighbour labels a genome gains; 0 would mean none, which is ``no_mash``)."""
    value: Any = arguments.get("mash_neighbours")
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        usage_fail(f"mash_neighbours must be an integer >= 1: got {value}")
    return value


def _canonical_screen_arguments(arguments: dict[str, Any]) -> dict[str, Any]:
    """Accept the pre-0.6.3 camelCase names while exposing snake_case."""
    normalized = dict(arguments)
    for alias, canonical in _ALIASED_SCREEN_KEYS.items():
        if canonical not in normalized and alias in normalized:
            normalized[canonical] = normalized[alias]
    return normalized


def _tool_screen(arguments: dict[str, Any]) -> str:
    arguments = _canonical_screen_arguments(arguments)
    files = _paths(arguments, "files")
    if not files:
        usage_fail("no input files given (files is required)")
    db_name = _required_string(arguments, "db")
    datadir = _optional_path(arguments, "datadir")
    minid = _number(arguments, "minid", 80.0)
    mincov = _number(arguments, "mincov", 80.0)
    output_format = _string(arguments, "format", "json")
    if output_format not in ("json", "tsv", "csv", "md"):
        usage_fail(f"format must be one of json, tsv, csv, md: got {output_format}")
    aligner_name = _string(arguments, "aligner", "blastn")
    try:
        aligner = AlignerEnum(aligner_name)
    except ValueError:
        usage_fail(f"aligner must be blastn or minimap2: got {aligner_name}")
    min_breadth = _number(arguments, "min_breadth", 90.0)
    min_identity = _number(arguments, "min_identity", 0.0)
    min_mapq = _integer(arguments, "min_mapq", 0)
    all_genes = _flag(arguments, "all_genes")
    merge_fragments = _flag(arguments, "merge_fragments")
    compat = _optional_string(arguments, "compat")
    if compat is not None and compat != "abricate":
        usage_fail(f"compat must be 'abricate': got {compat!r}")
    compat_abricate = compat == "abricate"
    min_depth = _number(arguments, "min_depth", 0.0)
    min_relative_depth = _number(arguments, "min_relative_depth", 0.0)
    relative_to = _string(arguments, "relative_to", "lpxA")
    min_gene_cov = _number(arguments, "min_gene_cov", 90.0)
    min_gene_id = _number(arguments, "min_gene_id", 90.0)
    min_cluster_cov = _number(arguments, "min_cluster_cov", 96.0)
    # The mash prescreen (the screen's -L/-N/-K): the same contradictions the
    # CLI refuses are usage errors here, and it annotates the gene path only.
    mash_library = _optional_path(arguments, "mash_library")
    no_mash = _flag(arguments, "no_mash")
    mash_neighbours = _mash_neighbours(arguments)
    if no_mash and mash_library is not None:
        usage_fail("no_mash and mash_library contradict each other")
    if compat_abricate:
        validate_compat_abricate(
            reads_mode=aligner is AlignerEnum.minimap2,
            output_format=OutputFormat(output_format),
            merge_fragments=merge_fragments,
            mash_library=mash_library is not None,
            mash_neighbours=mash_neighbours is not None,
            no_mash=no_mash,
        )
    if aligner is AlignerEnum.minimap2:
        if merge_fragments:
            usage_fail("merge_fragments requires aligner blastn")
        if no_mash or mash_library is not None or mash_neighbours is not None:
            usage_fail("mash_library/no_mash/mash_neighbours require aligner blastn")
        # Non-default minid/mincov are rejected by the use-case too
        # (blastn-only thresholds), and the cluster thresholds are
        # cluster-db-only flags.
        reject_cluster_engine_flags(min_gene_cov, min_gene_id, min_cluster_cov)
        return run_screen_assemblies(
            files,
            None,
            db_name,
            datadir,
            None,
            min_breadth,
            min_identity,
            min_mapq,
            threads=1,
            jobs=1,
            noheader=False,
            nopath=False,
            output_format=OutputFormat(output_format),
            quiet=True,
            minid=minid,
            mincov=mincov,
            all_genes=all_genes,
            min_depth=min_depth,
            min_relative_depth=min_relative_depth,
            relative_to=relative_to,
        )
    if (
        min_breadth,
        min_identity,
        min_mapq,
        min_depth,
        min_relative_depth,
        relative_to,
    ) != (90.0, 0.0, 0, 0.0, 0.0, "lpxA"):
        usage_fail("reads-mode parameters require aligner minimap2")
    if all_genes:
        usage_fail("all_genes requires aligner minimap2")
    return run_screen(
        files=files,
        db_name=db_name,
        datadir=datadir,
        minid=minid,
        mincov=mincov,
        threads=1,
        jobs=1,
        fofn=None,
        quiet=True,
        noheader=False,
        nopath=False,
        debug=False,
        output_format=OutputFormat(output_format),
        merge_fragments=merge_fragments,
        min_gene_cov=min_gene_cov,
        min_gene_id=min_gene_id,
        min_cluster_cov=min_cluster_cov,
        mash_library=mash_library,
        no_mash=no_mash,
        mash_neighbours=mash_neighbours,
        compat_abricate=compat_abricate,
    )


def _reads_paths(arguments: dict[str, Any], key: str) -> list[Path]:
    """Reads path array -> the native list the use-case consumes (no
    join/split round trip, so commas in filenames survive). Empty elements
    are usage errors: an empty string would silently become the cwd."""
    _paths(arguments, key)
    # list[str] proven by the _paths isinstance checks above
    raw: list[str] = arguments.get(key, [])
    if any(item == "" for item in raw):
        usage_fail(f"{key} contains an empty element")
    return [Path(item) for item in raw]


def _tool_screen_reads(arguments: dict[str, Any]) -> str:
    r1 = _reads_paths(arguments, "r1")
    if not r1:
        usage_fail("no reads files given (r1 is required)")
    r2 = _reads_paths(arguments, "r2") or None
    read_type_name = _string(arguments, "read_type", ReadTypeEnum.sr.value)
    try:
        read_type = ReadTypeEnum(read_type_name)
    except ValueError:
        usage_fail(f"read_type must be one of {', '.join(t.value for t in ReadTypeEnum)}")
    output_format = _string(arguments, "format", "json")
    if output_format not in ("json", "tsv", "csv", "md"):
        usage_fail(f"format must be one of json, tsv, csv, md: got {output_format}")
    min_breadth = _number(arguments, "min_breadth", 90.0)
    if not 0.0 <= min_breadth <= 100.0:
        usage_fail(f"min_breadth must be in [0, 100]: got {min_breadth}")
    min_identity = _number(arguments, "min_identity", 0.0)
    if not 0.0 <= min_identity <= 100.0:
        usage_fail(f"min_identity must be in [0, 100]: got {min_identity}")
    min_mapq = _integer(arguments, "min_mapq", 0)
    min_depth = _number(arguments, "min_depth", 0.0)
    min_relative_depth = _number(arguments, "min_relative_depth", 0.0)
    relative_to = _string(arguments, "relative_to", "lpxA")
    all_genes = _flag(arguments, "all_genes")
    # lane pairing is validated by the use-case (frozen CLI message)
    return run_screen_reads(
        r1,
        r2,
        _required_string(arguments, "db"),
        _optional_path(arguments, "datadir"),
        read_type,
        min_breadth,
        min_identity,
        min_mapq,
        threads=1,
        output_format=OutputFormat(output_format),
        quiet=True,
        all_genes=all_genes,
        min_depth=min_depth,
        min_relative_depth=min_relative_depth,
        relative_to=relative_to,
    )


def _tool_summary(arguments: dict[str, Any]) -> str:
    files = _paths(arguments, "files")
    if not files:
        usage_fail("summary needs >= 1 report file(s)")
    params = SummaryParams(
        identity=_flag(arguments, "identity"),
        coverage=_flag(arguments, "coverage"),
        nopath=_flag(arguments, "nopath"),
    )
    # The CLI warns about duplicate inputs on stderr; MCP reserves stderr for
    # protocol-internal errors, so those warnings are dropped here.
    matrix = build_summary(files, params, warn=lambda message: None)
    return render_summary_json(matrix, now=datetime.now(UTC))


def _tool_typing(arguments: dict[str, Any]) -> str:
    table = _required_string(arguments, "table")
    output_format = _string(arguments, "format", "json")
    if output_format not in ("json", "tsv", "csv", "md"):
        usage_fail(f"format must be one of json, tsv, csv, md: got {output_format}")
    serovar_lang = _string(arguments, "serovar_lang", "en")
    if serovar_lang not in ("en", "zh"):
        usage_fail(f"serovar_lang must be en or zh: got {serovar_lang!r}")
    schemes = _string_list(arguments, "schemes")
    return run_typing(
        [],
        _optional_path(arguments, "datadir"),
        OutputFormat(output_format),
        True,
        stdin_text=table,
        tty=False,
        serovar_lang="zh" if serovar_lang == "zh" else "en",
        schemes=schemes,
    )


def _tool_schema(arguments: dict[str, Any]) -> str:
    name = _string(arguments, "name", "")
    return schema_json(name)


def _tool_db_list(arguments: dict[str, Any]) -> str:
    # Same fresh-install bootstrap as the CLI: db list must work before the
    # user has ever fetched a database. An explicit datadir is honored.
    return db_list_json(paths.ensure_datadir(_optional_path(arguments, "datadir")))


def _tool_db_path(arguments: dict[str, Any]) -> str:
    return datadir_json(_optional_path(arguments, "datadir"))


def _tool_db_setup(arguments: dict[str, Any]) -> str:
    names = _string_list(arguments, "names")
    document = perform_setup(
        _optional_path(arguments, "datadir"),
        quiet=True,
        bundles=not _flag(arguments, "no_bundles"),
        refresh=_flag(arguments, "force"),
        names=names or None,
    )
    return document.model_dump_json(by_alias=True)


def _tool_db_fetch(arguments: dict[str, Any]) -> str:
    receipts = perform_fetch(
        _required_string(arguments, "name"),
        _optional_path(arguments, "datadir"),
        force=_flag(arguments, "force"),
    )
    return "\n".join(receipt.model_dump_json() for receipt in receipts)


def _tool_db_build(arguments: dict[str, Any]) -> str:
    dbtype = _optional_string(arguments, "dbtype")
    if dbtype is not None and dbtype not in ("nucl", "prot"):
        usage_fail(f"dbtype must be nucl or prot: got {dbtype}")
    kind = _optional_string(arguments, "kind")
    if kind is not None and kind not in ("gene", "cluster"):
        usage_fail(f"kind must be gene or cluster: got {kind}")
    receipt = perform_build(
        _required_string(arguments, "name"),
        Path(_required_string(arguments, "fasta")),
        _optional_path(arguments, "tsv"),
        dbtype,
        _string(arguments, "description", ""),
        _optional_path(arguments, "datadir"),
        _flag(arguments, "force"),
        warn=lambda message: None,
        kind=kind,
        typing=_optional_path(arguments, "typing"),
        floors=_optional_path(arguments, "floors"),
    )
    return receipt.model_dump_json(exclude_none=True)


def _tool_db_search(arguments: dict[str, Any]) -> str:
    try:
        field = SearchField(_string(arguments, "field", "any"))
    except ValueError:
        usage_fail(f"field must be one of {', '.join(f.value for f in SearchField)}")
    hits, _total = perform_search(
        _required_string(arguments, "term"),
        _optional_path(arguments, "datadir"),
        db=_optional_string(arguments, "db"),
        field=field,
        exact=_flag(arguments, "exact"),
        limit=_integer(arguments, "limit", DEFAULT_LIMIT),
    )
    return "\n".join(hits)


def _tool_db_outdated(arguments: dict[str, Any]) -> str:
    days = _integer(arguments, "days", DEFAULT_STALE_DAYS)
    lines = outdated_tsv_lines(perform_outdated(_optional_path(arguments, "datadir"), days=days))
    return "\n".join(lines)


TOOL_HANDLERS: dict[str, Callable[[dict[str, Any]], str]] = {
    "screen": _tool_screen,
    "screen_reads": _tool_screen_reads,
    "summary": _tool_summary,
    "typing": _tool_typing,
    "schema": _tool_schema,
    "db_list": _tool_db_list,
    "db_path": _tool_db_path,
    "db_setup": _tool_db_setup,
    "db_fetch": _tool_db_fetch,
    "db_build": _tool_db_build,
    "db_search": _tool_db_search,
    "db_outdated": _tool_db_outdated,
}
