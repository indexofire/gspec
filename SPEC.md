# SPEC.md — gspec table and abricate-compatibility contract

> **Scope.** This document freezes the 15-column screen table gspec emits by
> default and the table shapes `gspec typing` / `gspec summary` accept. It is
> the compatibility reference for abricate pipelines. gspec databases use the
> native `gspec/v1` header format only; legacy `~~~` headers and manifest-less
> database directories are not supported. `gspec screen --compat abricate` opts
> into the frozen abricate behavior and quirks described below.
>
> Current gspec features — subcommands, reads, cluster screening, typing,
> database providers/bundles, gseek, JSON documents — are specified by the
> docs and schemas linked in §7. The abricate parity harness remains a
> regression reference for this table surface; from v0.5.0 it is not a design
> goal. New complex-database outputs (reads, cluster, composite, JSON,
> Markdown) are gspec-owned and are not abricate tables.

## 1. Scope and compatibility policy

| Surface | Status |
|---|---|
| `gspec/v1` database headers (docs/databases.md) | frozen read contract for gene DBs |
| Manifest-backed database discovery | required; manifest-less directories are ignored |
| 15-column screen table (§5) | frozen shape; default TSV/CSV uses it |
| Contig hit processing (§4) | frozen arithmetic; defaults are gspec-owned where noted |
| `gspec typing` / `gspec summary` table inputs (§6) | frozen shape |
| `gspec screen --compat abricate` (§3–§5) | frozen abricate byte-compatibility mode |
| Current CLI, subcommands, exit codes, schemas | gspec-owned; AGENTS.md §5 |
| Reads, clusters, composites, typing rules, gseek | gspec-owned; §7 links |

Where this file and a linked current-feature doc disagree about a gspec-only
feature, the linked doc wins. For §5–§6, this file wins for the frozen table
shape; for §3–§4, `--compat abricate` restores every legacy quirk explicitly
marked compat-only.

The parity harness (`pixi run -e parity parity` / `summary-parity`) checks
the compat table surface against real abricate. It converts abricate's
`~~~` databases to native `gspec/v1` snapshots for gspec and screens those
with `--compat abricate`. It is opt-in, regression-only, and does not
constrain new gspec features.

## 2. Database layout and headers

- A database is a directory `<datadir>/<name>/` carrying
  `gspec-manifest.json` and either `sequences` (gene/cluster databases) or
  `composite.json` (composite recipes). Directories without a manifest are
  ignored by discovery, `db list`, `db setup` and screening; there is no
  legacy manifest-less path.
- Gene database headers are the native `gspec/v1` codec:
  `>gspec|db=<v>|gene=<v>|acc=<v>|func=<v> PRODUCT` with lowercase-hex
  percent-escaped values. `decode_seqid` accepts only this form; a missing
  `gspec|` prefix, legacy `~~~` header, bad escape, missing/empty gene, or
  missing `db`/`acc` key is `HEADER_MALFORMED` (exit 4).
- Cluster database locus FASTA records carry plain locus ids and are decoded
  by the cluster engine, not by the gene-header codec.
- `gspec db build NAME FASTA` accepts per record either a native `gspec|`
  header or a plain gene id (gene name, empty accession/function). Legacy
  abricate `~~~` headers are rejected with `HEADER_MALFORMED`
  (`legacy_tilde_header`). The `db` field of every built record is always NAME.
- `dbtype` (`nucl` / `prot`) comes from the manifest. No BLAST suffix or
  letter-composition fallback is used for manifest-less directories.

## 3. Contig screening path

Defaults for the gene contig path: `--minid 80`, `--mincov 80`,
`--threads 1`. The alignment itself runs through gseek (`docs/gseek-engine.md`);
gspec no longer builds raw `blastn`/`blastx` argument lists.

- Nucleotide databases run `blastn` (`task blastn`, `dust no`,
  `culling_limit 1`, `-perc_identity <minid>`).
- Protein databases run `blastx` (`task blastx-fast`, `seg no`) with no
  `-perc_identity`. By default gspec enforces `--minid` as a post-filter on
  the returned rows; under `--compat abricate` the legacy quirk is restored:
  `--minid` is ignored, a stderr note
  `--minid is not applied to protein databases (abricate parity)` is printed,
  and rows are not filtered.
- Input normalization is native (`seqconvert.py`, any2fasta `-q -u`
  semantics): fa/fq/gbk/embl, gz/bz2 → FASTA. gspec re-wraps at 60 columns and
  reads universal newlines; these are blast-invisible. Current screening
  options (`--fofn`, `--jobs`, CSV/JSON/MD, progress) are in `docs/screen.md`.
- `ensure_blast` requires `blastn` ≥ 2.2.30 before running.

### `--compat abricate`

`gspec screen --compat abricate` is the strict abricate-compatibility mode:

- Applies to **gene-database contig screening** with `--format tsv` or `csv`
  only. Reads, `--aligner minimap2`, cluster databases, composite databases,
  `--format json|md`, `--merge-fragments`, and `--mash-library` /
  `--mash-neighbours` are usage errors (exit 2).
- Ignores database sidecars and gspec extensions that change hits or add
  rows: `screen.json`, `floors.json`, `snp.json`, mash kit/library prescreens,
  subspecies signatures, allele sketches, and evidence-model settings. It
  always uses the classic best-HSP/query-dedup `blastn` path.
- Restores abricate's product comma stripping and protein `--minid` ignore
  (§3, §4).
- The default gspec path keeps product punctuation (commas are not stripped),
  applies `--minid` to protein hits, honors screen/floors/snp/sketch/mash
  sidecars, and allows all formats and database kinds. Those gspec defaults
  must not be weakened to preserve abricate parity; parity lives behind this
  flag.

## 4. Hit processing and COVERAGE_MAP

For each BLAST row, in order:

1. **Minus-strand normalize**: if `sstrand == "minus"`, swap `sstart`/`send`
   (subject coords only; query coords are already ascending).
2. **Dedup (the only "merge")**: drop a row if `qseqid~qstart~qend` was
   already seen for this input file; first row wins; the key ignores strand.
   There is no interval-overlap merging and no best-gene choice in the default
   path. `--merge-fragments` is an explicit gspec extension (`docs/screen.md`),
   not part of this frozen path.
3. **Coverage filter**: `pct_cov = 100 * (length - gaps) / slen` (ungapped
   aligned columns over full subject length). Keep iff `pct_cov >= mincov`,
   compared on the unrounded float; display is `%.2f`. A 79.996% hit displays
   `80.00` but is discarded.
4. **Identity**: `%IDENTITY = pident` as printed by BLAST (`%.2f`), never
   post-filtered.
5. **Subject ID parse**: native `gspec/v1` headers decode through
   `dbcodec.decode_seqid`; `~~~` parsing is removed. A non-native seqid on a
   hit is `HEADER_MALFORMED` (exit 4).
6. **Product cleanup**: `stitle or "n/a"`; strip `\t`; strip the leading
   whitespace-delimited seqid token (makeblastdb/gseek prefixes stitle with
   the id). In `--compat abricate` mode also strip `,`; the default gspec
   path keeps commas.

### COVERAGE_MAP (minimap)

```
WIDTH = 15 - (1 if gapopen > 0 else 0)     # broken maps: 14 boxes + '/'
scale = slen / WIDTH                        # float division
x = int(sstart / scale); y = int(send / scale)
for i in 0 .. WIDTH-1:
    char = '=' if x <= i <= y else '.'
    if gapopen > 0 and i == int(WIDTH/2): append '/' after char
```

The result is always 15 chars. The `int()` truncation quirks are intentional
and must not be "fixed".

### Row assembly and ordering

| Column | Value |
|---|---|
| FILE | path as given (basename with `--nopath`) |
| SEQUENCE, START, END | `qseqid`, `qstart`, `qend` (query coords) |
| STRAND | `-` if `sstrand == "minus"`, else `+` (blastx: always `+`) |
| GENE / DATABASE / ACCESSION / RESISTANCE | decoded `gspec/v1` gene/db/accession/func fields (empty fields fall back to `--db` for database) |
| COVERAGE | `sstart-send/slen` (subject coords, ascending) |
| COVERAGE_MAP | the minimap above |
| GAPS | `gapopen/gaps` |
| %COVERAGE / %IDENTITY | `%.2f` |
| PRODUCT | cleaned stitle |

Rows sort by SEQUENCE lexicographically, then START numerically, with a
stable sort. Files are processed in argument order; `gspec screen --jobs N`
may screen concurrently but stdout stays in input order. The TSV header is
printed once, and completed files stream out as they finish; a later failure
leaves the already-emitted prefix plus the typed error envelope. In multi-file
non-compat TSV/CSV runs whose displayed FILE labels are distinct, each
completed non-empty file except the last is followed by the comment line
`# gspec: file-end`; single-file runs, `--compat abricate`, and runs with
colliding FILE labels (which fold into one typing result) never emit it.

## 5. 15-column table

- Header unless `--noheader`:
  `#FILE SEQUENCE START END STRAND GENE COVERAGE COVERAGE_MAP GAPS %COVERAGE %IDENTITY DATABASE ACCESSION PRODUCT RESISTANCE`
- Separator: tab, or comma via `--format csv`. The legacy abricate `--csv`
  flag is not a gspec CLI option; `--format csv` is the gspec spelling.
- One line per hit: `join(separator, fields) + "\n"`. stdout carries data
  only; diagnostics, progress and the `Found N genes` note go to stderr.
- `--nopath` applies to the FILE column. `RESISTANCE` is the display/resistance
  field; for native databases it carries the locked function vocabulary
  documented in `docs/databases.md`.
- `#`-prefixed lines after the header are skipped by table consumers; this
  allows concatenated screen tables. Multi-file non-compat TSV/CSV output
  writes a `# gspec: file-end` boundary comment after each completed file
  chunk (except the last); it is skipped by consumers and marks the streaming
  boundary for `gspec typing` (§4, §6).
- JSON and Markdown are gspec extensions, not this 15-column contract; their
  schemas and fields are in `docs/outputs.md` and `gspec schema report`.
- Complex database kinds (reads, cluster, composite) have their own gspec
  table/document shapes and are not required to match this 15-column table.

## 6. Consuming report tables `[frozen shape]`

### `gspec typing`

`gspec typing` reads TSV or CSV screen tables from files or stdin. The contig
shape needs `FILE`/`#FILE`, `GENE`, `DATABASE`, `%IDENTITY`, and `%COVERAGE`;
the reads shape needs `#SAMPLE`, `GENE`, `DATABASE`, and `BREADTH%`. A table
may contain rows for several FILE values but only one DATABASE value; mixed
DATABASE values are a typed error. `#`-prefixed continuation header rows are
skipped; in piped stdin input a `# gspec: file-end` boundary commits and emits
the completed file's chunk before reading the next file. Typing uses the values
as given; it does not re-run BLAST. Current
rule semantics, reads input details, and the output document are in
`docs/typing.md` and `gspec schema typing_result`.

### `gspec summary`

`gspec summary` accepts one or more abricate-format report tables (TSV or CSV,
auto-detected per file). The first line is the header map; later lines whose
first cell starts with `#` are skipped. Rows are keyed by FILE (dutch mode) or
input filename (multi-file); duplicate input filenames are warned and skipped.
The gene universe is the sorted union of GENE values; `NUM_FOUND` counts
distinct genes; cells are `;`-joined original metric strings in file order
(`.` when absent). Current modes, formats, JSON, and Markdown are in
`docs/summary.md`; the JSON document is `gspec schema summary`.

## 7. Current gspec contract map

| Surface | Current contract |
|---|---|
| CLI, exit codes, error envelope | `AGENTS.md` §5, `gspec --help`, `gspec schema error` |
| Contig screening, formats, fragments, `--compat abricate` | `docs/screen.md`, `docs/outputs.md` |
| Reads (FASTQ/FASTA, minimap2) | `docs/reads.md`, `gspec schema reads` / `reads2` |
| Cluster databases (`kind: cluster`) | `docs/screen.md#cluster-databases-kind-cluster` |
| Typing (`gspec typing`) | `docs/typing.md`, `gspec schema typing` / `typing_result` |
| Databases, providers, bundles, headers | `docs/databases.md`, `docs/datadir.md` |
| gseek engine | `docs/gseek-engine.md` |
| MCP | `docs/mcp.md` |
| Output schemas | `gspec schema <name>` (`gspec.schema` registry) |

## 8. Change policy

- A change to §5–§6 (table shape, typing/summary input) is a compatibility
  change: update this file, the relevant tests/goldens, and the parity harness.
- A change to a current gspec-only feature (new subcommand, reads/cluster
  behavior, typing rule, provider, bundle, gseek) updates its linked doc and
  tests; it does **not** require a SPEC.md rewrite.
- JSON field or schema changes follow AGENTS.md §5/§10: bump the schema
  version and record the change; never rename or retype a field in a minor
  bump.
- The parity harness is a regression reference for the frozen table surface,
  not a release gate for new features.

## 9. License and provenance

gspec is MIT-licensed; abricate is GPL-2.0. gspec is an independent behavioral
reimplementation and copies no Perl code. Database content retains its
upstream license. Bundled, provider, and native-database provenance rules live
in `AGENTS.md` §6 and `docs/databases.md`; this file is documentation, not
code.
