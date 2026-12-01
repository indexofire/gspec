"""BLAST invocation, tabular parsing, and the screening pipeline (SPEC.md §3)."""

import re
import shlex
import sys
from collections.abc import Iterable
from pathlib import Path
from typing import Literal

from pydantic import BaseModel

from gspec.align.fragments import merge_fragment_hits, union_coverage_map, union_coverage_pct
from gspec.align.gseek import engine, run_blast_gseek
from gspec.align.loci import Assigner, phase_assigner
from gspec.align.sketch import (
    allele_sketches,
    end_kmers,
    window_kmers,
)
from gspec.db.core import Database
from gspec.errors import DependencyError, GspecError, InputError
from gspec.fasta import iter_fasta
from gspec.proctools import run_tool
from gspec.report import (
    Hit,
    Report,
    ScreeningParams,
    hit_from_row,
    process_rows,
    process_rows_with_partials,
    swap_dedup,
)
from gspec.screening.floors import apply_hit_floors, gene_floors
from gspec.seqconvert import SeqFormat, detect_format, to_fasta_lines

BLAST_FIELDS = [
    "qseqid",
    "qstart",
    "qend",
    "qlen",
    "sseqid",
    "sstart",
    "send",
    "slen",
    "sstrand",
    "evalue",
    "length",
    "pident",
    "gaps",
    "gapopen",
    "stitle",
]

_OUTFMT = "6 " + " ".join(BLAST_FIELDS)
_MIN_BLAST_VERSION = (2, 2, 30)


class BlastRow(BaseModel, frozen=True):
    """One outfmt-6 row, typed at the boundary (SPEC.md §3 field order)."""

    qseqid: str
    qstart: int
    qend: int
    qlen: int
    sseqid: str
    sstart: int
    send: int
    slen: int
    sstrand: str
    evalue: float
    length: int
    pident: float
    gaps: int
    gapopen: int
    stitle: str


def parse_blast_row(line: str) -> BlastRow:
    """Parse one tab-delimited outfmt-6 line; a row with != 15 columns is a
    hard error (upstream wording)."""
    fields = line.split("\t")
    if len(fields) != 15:
        raise GspecError("can not find sequence data", code="BLAST_PARSE_FAILED")
    try:
        return BlastRow(
            qseqid=fields[0],
            qstart=int(fields[1]),
            qend=int(fields[2]),
            qlen=int(fields[3]),
            sseqid=fields[4],
            sstart=int(fields[5]),
            send=int(fields[6]),
            slen=int(fields[7]),
            sstrand=fields[8],
            evalue=float(fields[9]),
            length=int(fields[10]),
            pident=float(fields[11]),
            gaps=int(fields[12]),
            gapopen=int(fields[13]),
            stitle=fields[14],
        )
    except (TypeError, ValueError) as exc:
        raise GspecError(
            f"can not parse BLAST row (numeric field): {line!r}",
            code="BLAST_PARSE_FAILED",
        ) from exc


def ensure_blast() -> None:
    """Require blastn >= 2.2.30 on PATH (SPEC.md §3 version gate)."""
    result = run_tool(["blastn", "-version"])
    if result.returncode != 0:
        raise DependencyError(
            f"blastn -version failed: {result.stderr.strip()}",
            code="BLAST_VERSION_CHECK_FAILED",
        )
    match = re.search(r"blastn:\s*(\d+)\.(\d+)\.(\d+)", result.stdout)
    if match is None:
        raise DependencyError(
            f"could not parse blastn version from: {result.stdout!r}",
            code="BLAST_VERSION_CHECK_FAILED",
        )
    major, minor, revision = (int(part) for part in match.groups())
    if (major, minor, revision) < _MIN_BLAST_VERSION:
        raise DependencyError(
            f"blastn {major}.{minor}.{revision} is older than 2.2.30",
            code="BLAST_VERSION_TOO_OLD",
        )


def _normalize(query: Path) -> tuple[str, SeqFormat]:
    """Convert one input file to FASTA text in-process (seqconvert), wrapping
    any parser failure in the blast-path error shape
    ``invalid input file {query}: <reason>``.

    The whole normalized FASTA is held in memory and fed to blast via
    ``input=`` — genome-scale inputs are a few MB, a deliberate trade-off:
    ``subprocess.run``'s communicate() owns stdin/stdout concurrency, so the
    retired ``any2fasta | blastn`` Popen chain needs no stderr-drain thread
    here anymore.
    """
    try:
        fmt = detect_format(query)
        text = "".join(to_fasta_lines(query, fmt))
    except InputError as exc:
        raise InputError(
            f"invalid input file {query}: {exc}",
            code="INVALID_INPUT",
            context={"file": str(query)},
        ) from exc
    return text, fmt


def _pipeline(fasta_text: str, argv: list[str]) -> str:
    """``<argv>`` reading the normalized FASTA on stdin; returns stdout as text."""
    result = run_tool(argv, stdin_text=fasta_text)
    if result.returncode != 0:
        raise GspecError(
            f"{argv[0]} failed: {result.stderr.strip()}",
            code="BLAST_FAILED",
            context={"binary": argv[0]},
        )
    return result.stdout


def _word_size(params: ScreeningParams) -> list[str]:
    """``-word_size`` only when the panel asks for one.

    SPEC.md §3 leaves it to BLAST's per-task default (11 for ``blastn``); a
    panel may raise it to shed random word hits — at 11 a query k-mer hits the
    ``sen_sero`` panel's lookup table by chance about half the time.
    """
    size = params.blast_word_size
    return ["-word_size", str(size)] if size is not None else []


def _hsps(params: ScreeningParams) -> list[str]:
    """HSP-selection flags: parity culling, or none for union coverage.

    ``-culling_limit 1`` keeps one HSP per subject (abricate parity), which is
    exactly what makes single-HSP coverage measure only the largest block of a
    split locus. ``coverage="union"`` needs every block, so culling is dropped
    there and BLAST's default (unlimited) HSP count applies.
    """
    return [] if params.coverage == "union" else ["-culling_limit", "1"]


def run_blastn(
    query: Path,
    database: Database,
    params: ScreeningParams,
    *,
    dbtype: Literal["nucl", "prot"],
    debug: bool = False,
) -> list[BlastRow]:
    """Run the normalize (native seqconvert) -> blastn/blastx pipeline for one
    query file.

    The database must already be indexed; protein databases switch to blastx
    without -perc_identity (upstream quirk, minid silently ignored). With
    ``debug``, echo the normalization step and the exact blast argv to stderr
    (abricate --debug parity). ``dbtype`` comes from the caller resolving it
    once per run, so dependency/index errors surface before any per-file work.
    """
    if dbtype == "prot":
        argv = [
            "blastx",
            "-task",
            "blastx-fast",
            "-seg",
            "no",
            "-db",
            str(database.sequences_path),
            "-outfmt",
            _OUTFMT,
            "-num_threads",
            str(params.threads),
            "-evalue",
            "1E-20",
            *_hsps(params),
            "-max_target_seqs",
            "10000",
        ]
        sys.stderr.write("--minid is not applied to protein databases (abricate parity)\n")
    else:
        argv = [
            "blastn",
            "-task",
            params.blast_task,
            *_word_size(params),
            "-dust",
            "no",
            "-perc_identity",
            str(params.minid),
            "-db",
            str(database.sequences_path),
            "-outfmt",
            _OUTFMT,
            "-num_threads",
            str(params.threads),
            "-evalue",
            "1E-20",
            *_hsps(params),
            "-max_target_seqs",
            "10000",
        ]
    fasta_text, fmt = _normalize(query)
    switch = engine()
    mode = switch.mode.value
    if debug:
        sys.stderr.write(f"gspec: normalize: {query} ({fmt.value})\n")
        if mode in {"legacy", "shadow"}:
            sys.stderr.write(f"gspec: run: {shlex.join(argv)}\n")

    def legacy_rows() -> list[BlastRow]:
        output = _pipeline(fasta_text, argv)
        return [parse_blast_row(line) for line in output.splitlines() if line.strip()]

    def gseek_rows() -> list[BlastRow]:
        return run_blast_gseek(fasta_text, database, params, dbtype=dbtype, debug=debug)

    return switch.run(legacy_rows, gseek_rows)


#: Two blocks of one reference whose reference spans overlap by more than this
#: fraction of the shorter span are alternate placements of the same locus, so
#: only the better one is kept. Disjoint spans (a locus split across contigs)
#: stay additive. A third (not a half): a paralogous remnant can overlap a true
#: block by ~36 % and still slip through a 50 % gate, extending the reference's
#: coverage with low-identity sequence (measured on a Bovismorbificans genome: an
#: fljB-locus block at 85.4 % coverage-over-identity inflated an fliC reference
#: to 78.7 % coverage / 91.7 % identity).
_SAME_LOCUS_OVERLAP = 0.3

#: How far apart two alternate placements' identities must be for identity to
#: decide outright. A paralogous placement cross-reacts far below the allele's
#: own site — measured on 20 NCBI Newport genomes: the ``fljB`` locus aligned
#: to an ``fliC`` ``e,h`` reference over all 1,510 bases at 82.1 %, the true
#: ``fliC`` site aligned 388-1510 at 99.9 %; a raw length x identity rank kept
#: the paralog (1,461 ungapped x 82.1 beat 1,121 x 99.9), the true block was
#: dropped, ``h1_z39`` was left as the best phase-1 antigen and the genomes
#: typed ``6,8:z39:1,2``, a serovar the formula table does not have. Inside the
#: margin both placements carry the same evidence, so the block with more
#: aligned bases wins (the better-observed fragment of one locus).
_ALTERNATE_IDENTITY_MARGIN = 5.0

#: How far short of a contig end a block may stop and still count as reaching it.
#: BLAST does not extend through the few terminal bases an assembler leaves
#: unresolved. Measured on the 94 genomes of a 1,124-genome corpus where the
#: junction rule changes a hit: 99.8 % of the pairs it decides on (282,764 of
#: 283,448) lie within 10 bases of both boundaries, and the 684 pairs 11-40 bases
#: away are all flagellin cross-reactions at <= 92 % identity with a block on a
#: contig of at most 600 bp.
_CONTIG_END_SLACK = 10

#: How far apart on one contig the blocks of one reference may lie and still be one
#: gene. An assembly leaves a run of Ns where it could not close the sequence, or
#: BLAST stops either side of a middle too divergent to align, and the pieces of
#: the gene come back some hundreds of bases apart (measured on a Mbandaka genome:
#: 710 bases between the two halves of its `fliC`). Two copies of a gene are not
#: that close — `fliC` and `fljB` sit about 200 kb apart on a finished chromosome.
_BROKEN_GENE_SPAN = 5000


def _ungapped(row: BlastRow) -> int:
    return row.length - row.gaps


def _disjoint(a: tuple[BlastRow, int, int], b: tuple[BlastRow, int, int]) -> bool:
    """Whether two blocks overlap too little to be judged one against the other.

    Blocks that share less than ``_SAME_LOCUS_OVERLAP`` of the shorter one are not
    junction partners or alternate placements; they are simply added.
    """
    overlap = min(a[2], b[2]) - max(a[1], b[1]) + 1
    return overlap < _SAME_LOCUS_OVERLAP * min(a[2] - a[1] + 1, b[2] - b[1] + 1)


def _at_contig_end(row: BlastRow, side: Literal["left", "right"]) -> bool:
    """Whether the block's end on that side of the CONTIG is within the slack of the boundary
    (1-based coordinates: ``qstart == slack + 1`` is ``slack`` bases from the contig's start)."""
    if side == "left":
        return row.qstart <= _CONTIG_END_SLACK + 1
    return row.qend >= row.qlen - _CONTIG_END_SLACK


def _across_contig_end(left: tuple[BlastRow, int, int], right: tuple[BlastRow, int, int]) -> bool:
    """Whether two overlapping blocks are the two sides of ONE locus broken at a contig end.

    ``left`` is the block on the reference's left, ``right`` the one reaching beyond
    it, both with ascending subject coordinates. They are two sides of one locus
    when the left block runs to its contig's end and the right block starts at its
    contig's beginning, each read in reference orientation — the shape a draft
    assembly leaves where two contigs overlap across a gene — and both carry the
    same allele (identities within ``_ALTERNATE_IDENTITY_MARGIN``). The contigs
    need not share an orientation: each block's own strand says which of its contig
    ends is which. A block nested in the other reaches nothing new, and a block
    that overlaps away from a contig end has sequence beside it that would have
    aligned too: both stay alternate placements.
    """
    (left_row, left_start, left_end), (right_row, right_start, right_end) = left, right
    if left_row.qseqid == right_row.qseqid or not left_start < right_start <= left_end < right_end:
        return False
    return (
        _at_contig_end(left_row, "right" if left_row.sstrand == "plus" else "left")
        and _at_contig_end(right_row, "left" if right_row.sstrand == "plus" else "right")
        and abs(left_row.pident - right_row.pident) < _ALTERNATE_IDENTITY_MARGIN
    )


def _distinct_loci(blocks: list[tuple["BlastRow", int, int]]) -> list[tuple["BlastRow", int, int]]:
    """Drop blocks that re-cover an already accepted block of the same reference.

    Placements are visited most-identical first. A block overlapping an
    accepted one replaces it only when their identities are within
    ``_ALTERNATE_IDENTITY_MARGIN`` and the newcomer has more aligned bases;
    beyond the margin the more identical placement is the allele's own site
    however short, and the other is a paralog. The two sides of a locus broken
    at a contig end (:func:`_across_contig_end`) are kept together instead.
    """
    ranked = sorted(
        blocks,
        key=lambda block: (block[0].pident, _ungapped(block[0])),
        reverse=True,
    )
    kept: list[tuple[BlastRow, int, int]] = []
    for block in ranked:
        row, start, end = block
        width = end - start + 1
        for index, (other, other_start, other_end) in enumerate(kept):
            overlap = min(end, other_end) - max(start, other_start) + 1
            if overlap <= 0:
                continue
            other_width = other_end - other_start + 1
            if overlap >= _SAME_LOCUS_OVERLAP * min(width, other_width):
                pair = (kept[index], block) if other_start < start else (block, kept[index])
                if _across_contig_end(*pair):
                    continue
                if other.pident - row.pident < _ALTERNATE_IDENTITY_MARGIN and _ungapped(
                    row
                ) > _ungapped(other):
                    kept[index] = block
                break
        else:
            kept.append(block)
    return _same_gene(kept)


def _same_gene(blocks: list[tuple[BlastRow, int, int]]) -> list[tuple[BlastRow, int, int]]:
    """Leave out a block of another locus that lies beside every other block.

    Blocks that overlap too little to be judged against another block are added as
    pieces of one gene split across contigs. Which of them are pieces is a question
    of place, not of identity. A gene the assembly broke reaches a contig end, or
    lies on one contig with a gap inside it, and the pieces of one gene do NOT
    agree in identity: a reference allele and the genome's allele can differ over
    one end of the gene only (measured on a Typhimurium genome: the 5' 289 bp of a
    split `fljB` was 96.19 % identical to one `1,2` reference and 99.50 % to the
    rest of the same gene; a rule that dropped blocks 3 points under the anchor
    dropped that piece and typed the genome Lagos). So a block that reaches a
    contig end, or continues the anchor on its own contig, is kept whatever its
    identity.

    A block that reaches no contig end and lies elsewhere is not a piece of a
    broken gene. It is kept only when it carries the anchor's own evidence — the
    identities within ``_ALTERNATE_IDENTITY_MARGIN`` — and otherwise it is the
    conserved part of a paralog (measured: `fljB` `1,2` pieces at 99.9-100 % on
    three contigs took a 428 bp block at 85.6 % from the middle of another contig
    into their union and read 95.7 % identical over 100 %). The anchor is the
    block with the most aligned bases, never the most identical one, so a conserved
    fragment can never make the gene's main block look foreign.
    """
    if len(blocks) < 2:
        return blocks
    anchor_row = max(blocks, key=lambda block: _ungapped(block[0]))[0]
    return [
        block
        for block in blocks
        if block[0] is anchor_row
        or any(other is not block and not _disjoint(block, other) for other in blocks)
        or _at_contig_end(block[0], "left")
        or _at_contig_end(block[0], "right")
        or _continues(block[0], anchor_row)
        or anchor_row.pident - block[0].pident < _ALTERNATE_IDENTITY_MARGIN
    ]


def _continues(row: BlastRow, anchor: BlastRow) -> bool:
    """Whether the block lies on the anchor's contig within one gene's reach of it."""
    if row.qseqid != anchor.qseqid:
        return False
    return max(row.qstart - anchor.qend, anchor.qstart - row.qend, 0) <= _BROKEN_GENE_SPAN


def union_hits(
    rows: Iterable[BlastRow],
    *,
    mincov: float,
    min_aligned_len: int | None,
    default_db: str,
    assign: Assigner | None = None,
) -> list[Hit]:
    """Fold every reference's HSPs into ONE union-breadth hit (``coverage="union"``).

    The evidence model this implements is the one a divergent or repeat-laden
    locus needs: a 97%-identity locus aligns as several blocks, so single-HSP
    coverage measures the largest block while the true breadth (the union of
    the subject intervals) is near 100%. Per subject:

    - coverage = union of the subject intervals / subject length (capped at 100)
    - identity = aligned-length weighted mean of the block identities
    - sequence = comma-joined contigs (a locus split across contigs counts once)
    - anchor = the longest block (query span, product, strand)

    Blocks are grouped across contigs on purpose: union breadth is additive,
    so a split assembly reaches the same figure as a finished one.
    ``min_aligned_len`` drops subjects whose total ungapped aligned length is
    too small to be a real locus (spurious short-HSP guard).

    ``assign`` decides, per reference, which of its blocks lie on the gene it
    may name (``gspec.align.loci``: every flagellin reference matches both
    flagellin genes over their conserved ends) before anything is summed; a
    reference left with no block yields no hit. Without it every block counts.

    Two blocks that cover the SAME part of the reference are alternative loci,
    not fragments of one locus: a subject that is a perfect full-length gene at
    one site and a paralogous remnant at another would otherwise average to a
    mediocre identity (measured: a 98.9 % fljB block merged with an 80.6 %
    remnant reported 90.6 % and lost the antigen). Such overlaps are resolved by
    keeping the better block, so the union sums disjoint spans — except for the
    two sides of a locus broken at a contig end, which overlap by the assembler's
    junction overlap and are kept together (``_distinct_loci``).
    """
    groups: dict[str, list[tuple[BlastRow, int, int]]] = {}
    for row, s_start, s_end in swap_dedup(rows, dedup="subject"):
        groups.setdefault(row.sseqid, []).append((row, s_start, s_end))
    if assign is not None:
        groups = dict(assign(groups))
    hits: list[Hit] = []
    for group in groups.values():
        if not group:
            continue
        blocks = _distinct_loci(group)
        slen = blocks[0][0].slen
        if slen <= 0:
            continue
        aligned = sum(row.length - row.gaps for row, _, _ in blocks)
        if min_aligned_len is not None and aligned < min_aligned_len:
            continue
        spans = [(s_start, s_end) for _, s_start, s_end in blocks]
        coverage_pct = min(100.0, union_coverage_pct(spans, slen))
        if coverage_pct < mincov:
            continue
        anchor = max(blocks, key=lambda block: block[0].length - block[0].gaps)[0]
        identity_pct = (
            sum((row.length - row.gaps) * row.pident for row, _, _ in blocks) / aligned
            if aligned
            else 0.0
        )
        gap_openings = sum(row.gapopen for row, _, _ in blocks)
        hit = hit_from_row(
            anchor,
            min(start for _, start, _ in blocks),
            max(end for _, _, end in blocks),
            coverage_pct,
            default_db,
        ).model_copy(
            update={
                "sequence": ",".join(sorted({row.qseqid for row, _, _ in blocks})),
                "coverage_map": union_coverage_map(spans, slen, broken=gap_openings > 0),
                "gap_openings": gap_openings,
                "gaps": sum(row.gaps for row, _, _ in blocks),
                "identity_pct": identity_pct,
                "aligned_len": aligned,
            }
        )
        hits.append(hit)
    return hits


def report_from_rows(
    rows: Iterable[BlastRow],
    query: Path,
    database: Database,
    params: ScreeningParams,
    *,
    merge_fragments: bool = False,
) -> Report:
    """Fold typed BLAST rows into one sorted Report.

    Shared by the per-file and batch gseek paths; the caller owns the BLAST
    run and the per-run ``ensure_blast``/dbtype gates.
    """
    floors = gene_floors(database)
    if params.coverage == "union":
        hits = union_hits(
            rows,
            mincov=params.mincov,
            min_aligned_len=params.min_aligned_len,
            default_db=params.db,
            assign=phase_assigner(database.path, params.db),
        )
        if floors is not None:
            hits = apply_hit_floors(hits, floors)
    elif merge_fragments:
        hits, partials = process_rows_with_partials(
            rows, mincov=params.mincov, default_db=params.db, dedup=params.dedup
        )
        if floors is not None:
            hits = apply_hit_floors(hits, floors)
            partials = apply_hit_floors(partials, floors)
        hits = merge_fragment_hits(hits, partials, mincov=params.mincov)
    else:
        hits = process_rows(rows, mincov=params.mincov, default_db=params.db, dedup=params.dedup)
        if floors is not None:
            hits = apply_hit_floors(hits, floors)
    if params.allele_sketch:
        hits = _annotate_sketch(hits, query, database)
    ordered = sorted(hits, key=lambda hit: (hit.sequence, hit.start))
    return Report(file=str(query), hits=tuple(ordered))


def _annotate_sketch(hits: list[Hit], query: Path, database: Database) -> list[Hit]:
    """Attach each hit's anchored allele-sketch score (``align/sketch.py``).

    A database without the k-mer substrate (every parity database) leaves the
    hits untouched, so the flag is a no-op unless the panel asked for it.

    The scores are a pure function of ``(window, family)``, and one physical
    locus produces hundreds of hit rows (every near-identical reference allele
    is its own hit): measured on a real genome, 1,070 hits shared 33 distinct
    windows, and recomputing per hit spent 62 s of a 68 s screen. Caching per
    window+family makes the work proportional to the loci, not the hits.
    """
    index = allele_sketches(database.path)
    if index is None:
        return hits
    contigs = {record.id.split()[0]: record.sequence for record in iter_fasta(query)}
    # (window, family) -> (antigen scores, phase affinity); the affinity is None
    # outside the phase families.
    cache: dict[tuple[str, int, int, str], tuple[dict[str, float], float | None]] = {}
    annotated: list[Hit] = []
    for hit in hits:
        family = hit.gene.partition("_")[0]
        sketches = index.of(family)
        if not sketches:
            annotated.append(hit)
            continue
        key = (hit.sequence, hit.start, hit.end, family)
        cached = cache.get(key)
        if cached is None:
            window = window_kmers(contigs, hit.sequence, hit.start, hit.end, index.k)
            phase: float | None = None
            if family in {"h1", "h2"}:
                # Only the phase families need the end signal: `l,v` exists in
                # both pools, and a locus's ends say which one it belongs to.
                ends = end_kmers(contigs, hit.sequence, hit.start, hit.end, index.k)
                phase = index.affinity(family, ends)
            cached = (index.scores(family, window), phase)
            cache[key] = cached
        scores, phase = cached
        antigen = hit.gene[len(family) + 1 :].replace("_", ",")
        update: dict[str, float] = {}
        score = scores.get(antigen)
        if score is not None:
            update["sketch_pct"] = 100 * score
        if phase is not None:
            update["phase_pct"] = 100 * phase
        annotated.append(hit.model_copy(update=update) if update else hit)
    return annotated


def screen_file(
    query: Path,
    database: Database,
    params: ScreeningParams,
    *,
    dbtype: Literal["nucl", "prot"],
    debug: bool = False,
    merge_fragments: bool = False,
) -> Report:
    """Screen one input file against one database into a sorted Report.

    The caller owns the per-run gates (``ensure_blast`` and the one-shot
    ``dbtype`` resolution) so a multi-file run pays each probe once. With
    ``merge_fragments`` (opt-in gspec extension), sub-mincov dedup survivors
    are folded into one hit per gene when their union coverage reaches mincov.
    """
    rows = run_blastn(query, database, params, dbtype=dbtype, debug=debug)
    return report_from_rows(rows, query, database, params, merge_fragments=merge_fragments)
