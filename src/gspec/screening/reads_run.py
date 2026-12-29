"""The minimap2 screening use-cases (docs/reads.md): ``--r1``/``--r2`` reads and
positional assemblies via ``--aligner minimap2``.

Split from contigs.py so each use-case module stays under the 250 pure-LOC
ceiling; contigs.py keeps the blastn contig pipeline and shared helpers.
"""

from datetime import UTC, datetime
from pathlib import Path

import click

from gspec.cluster.kmerdb import read_kmerdb
from gspec.db.bundled import resolve_screen_datadir
from gspec.dbcodec import decode_seqid
from gspec.errors import ensure_input_file, usage_fail
from gspec.formats.md import render_reads2_markdown, render_reads_markdown
from gspec.formats.reads_json import render_reads2_json, render_reads_json
from gspec.formats.reads_tsv import reads_tsv_chunk, reads_tsv_preamble
from gspec.screening.contigs import AlignerEnum, OutputFormat, find_database
from gspec.screening.reads import (
    GeneCoverage,
    ReadFileKind,
    ReadsParams,
    ReadsReport,
    ReadTypeEnum,
    detect_read_kind,
    screen_reads,
)


def _pair_read_lanes(r1: list[Path], r2: list[Path] | None) -> list[tuple[Path, Path | None]]:
    """Pair per-lane --r1/--r2 file lists (r2 None = single-end)."""
    if r2 is not None and len(r2) != len(r1):
        usage_fail(f"--r2 has {len(r2)} files but --r1 has {len(r1)} (lanes must pair up)")
    if r2 is None:
        return [(path, None) for path in r1]
    return list(zip(r1, r2, strict=True))


def resolve_read_preset(
    lanes: list[tuple[Path, Path | None]], read_type: ReadTypeEnum | None, quiet: bool
) -> ReadTypeEnum:
    """Detect every input's kind from content and resolve the minimap2 preset:
    assembly FASTA forces map-ont (one stderr note unless quiet/explicit),
    FASTQ keeps sr unless a preset was given. Mixed kinds and FASTA paired-end
    are usage errors."""
    r1_kinds = {detect_read_kind(r1_path) for r1_path, _ in lanes}
    if len(r1_kinds) > 1:
        usage_fail("mixed FASTA and FASTQ inputs")
    r2_kinds = {detect_read_kind(r2_path) for _, r2_path in lanes if r2_path is not None}
    if r2_kinds and ReadFileKind.fasta in r1_kinds | r2_kinds:
        usage_fail("paired-end requires FASTQ")
    if ReadFileKind.fasta not in r1_kinds:
        return read_type if read_type is not None else ReadTypeEnum.sr
    if read_type is not None and read_type is not ReadTypeEnum.map_ont:
        usage_fail("assembly FASTA requires map-ont")
    if read_type is None and not quiet:
        click.echo("assembly FASTA detected; using map-ont", err=True)
    return ReadTypeEnum.map_ont


def reject_blastn_thresholds(minid: float, mincov: float, mode: str) -> None:
    """--minid/--mincov are blastn-only; every minimap2 entry point rejects
    them instead of silently ignoring them (reads thresholds have their own
    flags). ``mode`` names the invocation in the frozen message."""
    if minid != 80.0 or mincov != 80.0:
        usage_fail(
            f"--minid/--mincov apply to blastn only; use --min-identity/--min-breadth with {mode}"
        )


def validate_reads_usage(
    min_breadth: float,
    min_identity: float,
    min_mapq: int,
    threads: int,
    min_depth: float = 0.0,
    min_relative_depth: float = 0.0,
) -> None:
    """Usage gates shared by the minimap2 entry points, in the frozen order
    (thresholds), before any file is touched. Every output format is legal in
    reads mode: tsv is the stdout default (the streaming table), json when
    --output writes a file, and md an explicit opt-in."""
    if not 0.0 <= min_breadth <= 100.0:
        usage_fail(f"--min-breadth must be in [0, 100]: got {min_breadth}")
    if not 0.0 <= min_identity <= 100.0:
        usage_fail(f"--min-identity must be in [0, 100]: got {min_identity}")
    if min_mapq < 0:
        usage_fail(f"--min-mapq must be >= 0: got {min_mapq}")
    if min_depth < 0.0:
        usage_fail(f"--min-depth must be >= 0: got {min_depth}")
    if not 0.0 <= min_relative_depth <= 1.0:
        usage_fail(f"--min-relative-depth must be in [0, 1]: got {min_relative_depth}")
    if threads < 1:
        usage_fail(f"--threads must be >= 1: got {threads}")


def _reads_params(
    db_name: str,
    resolved: ReadTypeEnum,
    min_breadth: float,
    min_identity: float,
    min_mapq: int,
    threads: int,
    min_depth: float,
    min_relative_depth: float,
    relative_to: str,
) -> ReadsParams:
    """The one ReadsParams builder shared by the alignment and k-mer paths."""
    return ReadsParams(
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


def _render_reads_output(
    report: ReadsReport,
    params: ReadsParams,
    output_format: OutputFormat | None,
    *,
    all_genes: bool = False,
) -> str:
    """Render one sample's reads report in the requested format (the shared
    alignment/k-mer renderer): tsv is the stdout default, reads/2 whenever
    any identity/MAPQ/depth/relative gate is active."""
    now = datetime.now(UTC)
    reads2 = (
        params.min_identity > 0.0
        or params.min_mapq > 0
        or params.min_depth > 0.0
        or params.min_relative_depth > 0.0
    )
    relative = params.min_relative_depth > 0.0
    fmt = output_format if output_format is not None else OutputFormat.tsv
    if fmt is OutputFormat.tsv or fmt is OutputFormat.csv:
        csv = fmt is OutputFormat.csv
        return reads_tsv_preamble(reads2=reads2, relative=relative, csv=csv) + reads_tsv_chunk(
            report,
            reads2=reads2,
            relative=relative,
            csv=csv,
            all_genes=all_genes,
        )
    if fmt is OutputFormat.md:
        return (
            render_reads2_markdown([report], params, now=now)
            if reads2
            else render_reads_markdown([report], params, now=now)
        )
    return (
        render_reads2_json([report], params, now=now)
        if reads2
        else render_reads_json([report], params, now=now)
    )


def _screen_lanes(
    lanes: list[tuple[Path, Path | None]],
    db_name: str,
    datadir: Path | None,
    read_type: ReadTypeEnum | None,
    min_breadth: float,
    min_identity: float,
    min_mapq: int,
    threads: int,
    output_format: OutputFormat | None,
    quiet: bool,
    debug: bool,
    all_genes: bool = False,
    min_depth: float = 0.0,
    min_relative_depth: float = 0.0,
    relative_to: str = "lpxA",
    *,
    resolved: ReadTypeEnum | None = None,
    reads_mode: bool = True,
) -> str:
    """Minimap2 engine core shared by both entry points: preset resolution,
    screening, rendering; tsv is the stdout default format (the streaming
    table; --output files select format by suffix, unknown suffixes
    defaulting to json, docs/reads.md).
    Either reads/2 threshold on selects the gspec.reads/2
    document; both off keep gspec.reads/1 byte-identical. Returns the
    rendered output for the caller to echo."""
    if resolved is None:
        resolved = resolve_read_preset(lanes, read_type, quiet)
    database = find_database(resolve_screen_datadir(datadir, db_name), db_name, quiet=quiet)
    read_files = [r1_path for r1_path, _ in lanes] + [
        r2_path for _, r2_path in lanes if r2_path is not None
    ]
    if database.kind == "composite":
        usage_fail(
            "composite databases are assembly-contig screening only;"
            " --r1/--r2 and --aligner minimap2 are not available"
            " (use gspec screen -d NAME with positional FASTA)"
        )
    if database.kind == "cluster":
        if not reads_mode:
            usage_fail(
                "cluster databases are assembly-contig screening only;"
                " --aligner minimap2 is not available"
                " (use gspec screen -d NAME with positional FASTA)"
            )
        if read_kmerdb(database.path) is None:
            usage_fail(
                "cluster databases are assembly-contig screening only;"
                " --r1/--r2 and --aligner minimap2 are not available"
                " (this database has no kmer.json sidecar — build with -K"
                " to enable the k-mer reads path)"
            )
        if any(detect_read_kind(path) is not ReadFileKind.fastq for path in read_files):
            usage_fail(
                "cluster k-mer reads screening requires FASTQ reads input;"
                " screen assembly FASTA positionally with gspec screen -d NAME"
            )
        from gspec.screening.kmer import screen_cluster_kmer

        return screen_cluster_kmer(
            [p for p, _ in lanes],
            [p for _, p in lanes if p is not None] or None,
            db_name,
            datadir,
            min_cluster_cov=None,
            output_format=output_format,
            quiet=quiet,
            min_breadth=min_breadth,
            min_identity=min_identity,
            min_mapq=min_mapq,
            threads=threads,
            min_depth=min_depth,
            min_relative_depth=min_relative_depth,
            relative_to=relative_to,
            all_genes=all_genes,
        )
    read_list = ", ".join(str(path) for path in read_files)
    if not quiet:
        click.echo(f"Screening reads: {read_list}", err=True)
    report = screen_reads(
        lanes,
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
    if not quiet:
        click.echo(f"Detected {present} present genes in {read_list}", err=True)
    params = _reads_params(
        db_name,
        resolved,
        min_breadth,
        min_identity,
        min_mapq,
        threads,
        min_depth,
        min_relative_depth,
        relative_to,
    )
    return _render_reads_output(report, params, output_format, all_genes=all_genes)


def screen_reads_kmer(
    lanes: list[Path],
    database: str,
    min_breadth: float,
    min_identity: float = 0.0,
    datadir: Path | None = None,
    *,
    quiet: bool = True,
    min_depth: float = 0.0,
    min_relative_depth: float = 0.0,
) -> ReadsReport:
    """Presence calls from k-mer containment — no alignment, no index.

    A gene database that ships a ``gspec.kmerdb/1`` substrate declares one
    differential k-mer set per antigen. Counting the reads once and scoring each
    set by containment avoids the alignment path's weakness (near-identical
    references split the reads), and the reported row is the set's representative
    gene, so the typing engine ranks it exactly as it ranks a mapped hit.

    ``min_identity`` is an **ANI floor** here, not an alignment filter: the ANI
    estimate is ``containment**(1/k)`` (mash-style), so 95 % ANI at k=27 is a
    containment of ~0.25. ``min_breadth`` remains the raw containment percentage.
    """
    from gspec.cluster.kmerdb import containment_to_identity, count_fastq_kmers, set_fractions

    db = find_database(resolve_screen_datadir(datadir, database), database, quiet=quiet)
    document = read_kmerdb(db.path)
    if document is None:
        raise usage_fail(f"database {database!r} carries no k-mer substrate")
    query = count_fastq_kmers(*lanes, k=document.k)
    fractions = set_fractions(query, db.path, sorted(document.sets))
    genes: list[GeneCoverage] = []
    for name, spec in sorted(document.sets.items()):
        fraction = fractions[name]
        if fraction <= 0.0:
            continue
        ani = containment_to_identity(fraction, document.k)
        header = decode_seqid(spec.of, database)
        genes.append(
            GeneCoverage(
                database=database,
                gene=header.gene,
                accession=header.accession,
                function="antigen",
                product=f"antigen {name.split('_', 1)[1] if '_' in name else name}",
                tlen=0,
                breadth_pct=round(100.0 * fraction, 2),
                mean_depth=0.0,
                reads_mapped=0,
                present=(
                    100.0 * fraction >= min_breadth
                    and ani >= min_identity
                    # Containment carries no depth/ratio evidence: a depth gate
                    # cannot be satisfied by the k-mer path.
                    and min_depth <= 0.0
                    and min_relative_depth <= 0.0
                ),
                mean_identity_pct=round(ani, 2),
            )
        )
    genes.sort(key=lambda coverage: coverage.gene)
    return ReadsReport(reads=tuple(str(path) for path in lanes), genes=tuple(genes))


def run_screen_reads(
    r1: list[Path],
    r2: list[Path] | None,
    db_name: str,
    datadir: Path | None,
    read_type: ReadTypeEnum | None,
    min_breadth: float,
    min_identity: float,
    min_mapq: int,
    threads: int,
    output_format: OutputFormat | None,
    quiet: bool,
    debug: bool = False,
    aligner: AlignerEnum | None = None,
    minid: float = 80.0,
    mincov: float = 80.0,
    all_genes: bool = False,
    min_depth: float = 0.0,
    min_relative_depth: float = 0.0,
    relative_to: str = "lpxA",
) -> str:
    """Screen FASTQ reads or assembly FASTA given as already-split per-lane
    --r1/--r2 file lists (the CLI owns the comma-splitting; MCP passes arrays
    natively, so commas in filenames survive). Per-lane minimap2, sample-level
    union; tsv is the stdout default format (the streaming table; --output
    files select format by suffix, unknown suffixes defaulting to json,
    docs/reads.md). A nonzero
    --min-identity/--min-mapq turns on gspec.reads/2 alignment filtering.
    Returns the rendered output."""
    if aligner is AlignerEnum.blastn:
        usage_fail("--aligner blastn is not available for --r1/--r2 reads input")
    validate_reads_usage(
        min_breadth, min_identity, min_mapq, threads, min_depth, min_relative_depth
    )
    reject_blastn_thresholds(minid, mincov, "--r1/--r2")
    lanes = _pair_read_lanes(r1, r2)
    read_files = [r1_path for r1_path, _ in lanes] + [
        r2_path for _, r2_path in lanes if r2_path is not None
    ]
    for path in read_files:
        ensure_input_file(path, "reads file")
    resolved = resolve_read_preset(lanes, read_type, quiet)
    database = find_database(resolve_screen_datadir(datadir, db_name), db_name, quiet=quiet)
    all_fastq = all(detect_read_kind(path) is ReadFileKind.fastq for path in read_files)
    if database.kind == "gene" and read_kmerdb(database.path) is not None and all_fastq:
        # A k-mer substrate answers "which antigen" from FASTQ reads directly;
        # assembly FASTA keeps the alignment path (map-ont).
        report = screen_reads_kmer(
            read_files,
            db_name,
            min_breadth,
            min_identity,
            datadir,
            quiet=quiet,
            min_depth=min_depth,
            min_relative_depth=min_relative_depth,
        )
        if not quiet:
            present = sum(1 for gene in report.genes if gene.present)
            click.echo(
                f"Detected {present} present genes in {', '.join(map(str, read_files))}",
                err=True,
            )
        params = _reads_params(
            db_name,
            resolved,
            min_breadth,
            min_identity,
            min_mapq,
            threads,
            min_depth,
            min_relative_depth,
            relative_to,
        )
        return _render_reads_output(report, params, output_format, all_genes=all_genes)
    return _screen_lanes(
        lanes,
        db_name,
        datadir,
        read_type,
        min_breadth,
        min_identity,
        min_mapq,
        threads,
        output_format,
        quiet,
        debug,
        all_genes=all_genes,
        min_depth=min_depth,
        min_relative_depth=min_relative_depth,
        relative_to=relative_to,
        resolved=resolved,
        reads_mode=True,
    )


def run_screen_assemblies(
    files: list[Path] | None,
    fofn: Path | None,
    db_name: str,
    datadir: Path | None,
    read_type: ReadTypeEnum | None,
    min_breadth: float,
    min_identity: float,
    min_mapq: int,
    threads: int,
    jobs: int,
    noheader: bool,
    nopath: bool,
    output_format: OutputFormat | None,
    quiet: bool,
    debug: bool = False,
    minid: float = 80.0,
    mincov: float = 80.0,
    all_genes: bool = False,
    min_depth: float = 0.0,
    min_relative_depth: float = 0.0,
    relative_to: str = "lpxA",
) -> str:
    """Screen positional assembly FASTA file(s) with the minimap2 engine
    (--aligner minimap2): every input must be FASTA(.gz) content — FASTQ
    content is a usage error, undetectable content keeps the typed input
    error. Preset resolution and output follow the reads contract (SPEC §10);
    the blastn-engine-only flags --fofn/--jobs/--noheader/--nopath and the
    blastn thresholds --minid/--mincov are rejected here instead of silently
    ignored. A nonzero --min-identity/--min-mapq turns on gspec.reads/2
    filtering.     Returns the rendered output."""
    validate_reads_usage(
        min_breadth, min_identity, min_mapq, threads, min_depth, min_relative_depth
    )
    if fofn is not None:
        usage_fail("--fofn is not available with --aligner minimap2")
    if jobs != 1:
        usage_fail("--jobs is not available with --aligner minimap2")
    if noheader:
        usage_fail("--noheader is not available with --aligner minimap2")
    if nopath:
        usage_fail("--nopath is not available with --aligner minimap2")
    reject_blastn_thresholds(minid, mincov, "--aligner minimap2")
    if not files:
        usage_fail("no input files given (positional FILEs)")
    for path in files:
        ensure_input_file(path)
        if detect_read_kind(path) is not ReadFileKind.fasta:
            usage_fail("minimap2 engine requires FASTA assemblies")
    return _screen_lanes(
        [(path, None) for path in files],
        db_name,
        datadir,
        read_type,
        min_breadth,
        min_identity,
        min_mapq,
        threads,
        output_format,
        quiet,
        debug,
        all_genes=all_genes,
        min_depth=min_depth,
        min_relative_depth=min_relative_depth,
        relative_to=relative_to,
        reads_mode=False,
    )
