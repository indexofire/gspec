# Screening contigs

`gspec screen` aligns contig files against a gene database with BLAST and reports which genes
are present. Default contig TSV keeps the 15-column abricate table shape while gspec carries
its own behavior (full product punctuation, protein `--minid` enforcement, database sidecars,
and complex-database outputs). JSON and Markdown are first-class alternatives (see
[./outputs.md](./outputs.md)); use `--compat abricate` for strict legacy byte-compatibility
(see below).

Stdout defaults to the 15-column TSV; with `--output PATH`, the filename suffix selects the
format (`.tsv`/`.csv`/`.md`), and `.json` or an unrecognized suffix writes JSON. An explicit
`--format` always wins. Database setup is covered in [./databases.md](./databases.md); a full
walk-through lives in [./quickstart.md](./quickstart.md).

## Options

Transcribed from `gspec screen --help` (gspec 0.13.0). Flags marked *reads mode* apply only when
you pass `--r1`/`--r2`; they are documented in [./reads.md](./reads.md).

Every option also accepts the single-dash short form listed in the **Short** column (e.g.
`-d` for `--db`); long forms remain the canonical spelling, and boolean negative halves like
`--no-merge-fragments` stay long-only. `--db` alone carries a second, word-style short alias:
`-db ncbi` (space-separated; an attached `-dbncbi` still binds to `-d` plus a value). A
positional argument that names a known database but is missing on disk is rejected with a
targeted usage error pointing at `--db`.

| Flag | Short | Type | Default | Description |
|---|---|---|---|---|
| `FILE...` | — | path(s) | required* | Input contig file(s) to screen. An all-FASTQ wildcard enters reads mode with samples auto-paired from filenames (see [./reads.md](./reads.md)). |
| `--db` | `-d`, `-db` | str | required | Database to screen against (datadir subdir). No default database; naming a bundled database auto-materializes it on first use (stderr note unless `--quiet`), while other names must already be fetched/built (`gspec db list`). |
| `--datadir` | `-D` | path | `$GSPEC_DATADIR`, then `$XDG_DATA_HOME/gspec/db`, then `~/.local/share/gspec/db` | Database directory. |
| `--minid` | `-i` | float | `80.0` | Minimum %identity, `0 < x <= 100`. Enforced inside BLAST via `-perc_identity`. |
| `--mincov` | `-c` | float | `80.0` | Minimum %coverage, `0 <= x <= 100`. Post-filter on the unrounded float. |
| `--threads` | `-t` | int | `1` | Alignment worker threads (BLAST `-num_threads` / minimap2 `-t`). |
| `--jobs` | `-j` | int | `1` | Screen N input files concurrently (gene contigs, cluster assemblies, or wildcard reads samples). Output order is always input order. |
| `--merge-fragments` | `-m` | flag | off | Merge gene fragments split across contigs (gspec extension; see below). |
| `--compat` | `-P` | `abricate` | off | Gene-DB contig screens only: restore the frozen abricate 15-column output/quirks (ignores gspec sidecars/extensions; tsv/csv only; see below). |
| `--fofn` | `-F` | path | none | File of filenames; replaces the positional FILEs. |
| `--quiet` | `-q` | flag | off | Silence stderr diagnostics. |
| `--noheader` | `-n` | flag | off | Suppress the `#FILE ...` header row. |
| `--nopath` | `-p` | flag | off | Basename the FILE column. |
| `--debug` | `-v` | flag | off | Verbose stderr diagnostics; echoes the native normalization step and gseek BLAST parameters. |
| `--format` | `-f` | tsv\|csv\|json\|md | tsv on stdout, suffix with `--output` | Output format; an explicit choice always wins. Otherwise stdout/terminal defaults to tsv (streaming the table per completed file or sample); with `--output` the suffix selects `.tsv`/`.csv`/`.md` (unknown suffixes default to json; json is a single document); md is the Markdown report. |
| `--output` | `-o` | path | stdout | Write the report to PATH instead of stdout (truncates any existing file); without `--format` the suffix selects `.tsv`/`.csv`/`.md` and unknown suffixes default to json. Streaming formats flush per file; stdout then carries no data. |
| `--aligner` | `-a` | blastn\|minimap2 | input-based | Alignment engine (default: blastn for contig files, minimap2 for `--r1`/`--r2` reads). `--aligner minimap2` routes positional FASTA assemblies through the minimap2 engine (FASTA content required; see [./reads.md](./reads.md)). |
| `--r1` | `-1` | str | none | *Reads mode.* Reads or assembly FASTA file(s), comma-separated, one per lane. |
| `--r2` | `-2` | str | none | *Reads mode.* Comma-separated mate FASTQ file(s); must match `--r1` count. |
| `--read-type` | `-x` | sr\|map-ont\|map-hifi | `sr` for FASTQ, `map-ont` for FASTA | *Reads mode.* minimap2 preset; resolved from the detected input when omitted. |
| `--min-breadth` | `-b` | float | `90.0` | *Reads mode.* Minimum %breadth for presence. |
| `--min-identity` | `-I` | float | `0.0` | *Reads mode.* Minimum %identity per alignment, `0 <= x <= 100`; `0` = off. Any nonzero value emits `gspec.reads/2` ([./outputs.md](./outputs.md)). |
| `--min-mapq` | `-M` | int | `0` | *Reads mode.* Minimum MAPQ per alignment; `0` = off. Any nonzero value emits `gspec.reads/2`. |
| `--min-depth` | `-e` | float | `0.0` | *Reads mode.* Minimum mean depth for presence; `0` = off. |
| `--min-relative-depth` | `-R` | float | `0.0` | *Reads mode.* Minimum gene:control mean-depth ratio (`0 <= x <= 1`); `0` = off. |
| `--relative-to` | `-r` | str | `lpxA` | *Reads mode.* Control gene for `--min-relative-depth`. |
| `--min-gene-cov` | `-g` | float | `90.0` | *Cluster databases only.* Minimum %coverage for a gene `present` verdict. |
| `--min-gene-id` | `-G` | float | `90.0` | *Cluster databases only.* Minimum %identity for a gene `present` verdict. |
| `--min-cluster-cov` | `-C` | float | `96.0` | *Cluster databases only.* Minimum locus %coverage for a best-locus call. |

\* Positional FILEs or `--fofn`, or reads mode via `--r1`. Positional files and `--r1`/`--r2`
are mutually exclusive.

A database may ship `screen.json` (`gspec.screen/1`) with its own reads/contigs
defaults. Precedence is **CLI flag > `screen.json` > global CLI default**; options you
did not pass are filled from the database sidecar. See
[databases.md](./databases.md#screenjson).

## Input files

Normalization is native (no external `any2fasta`): plain FASTA, gzipped and bzip2-compressed
FASTA, FASTQ, GBK, and EMBL all work. The converted FASTA is buffered in memory (genome-scale
assemblies are a few MB) and fed to blastn on stdin. If normalization fails (not a sequence
file), gspec prints a `gspec.error/1` envelope on stderr and exits 5.

One exception predates normalization: when **every** positional file is FASTQ (`.fastq`/`.fq`
± `.gz`, or content-sniffed FASTQ under an ambiguous extension) and no `--aligner` is given,
the whole invocation routes to the reads engine — `gspec screen -d eco_dec *.gz` screens
the glob as auto-paired samples instead of contigs. Mixing FASTA and FASTQ positionals is a
usage error naming the reads files. See [./reads.md](./reads.md) for the pairing
conventions and the per-sample output.

A `--fofn` file lists one path per line and replaces positional arguments entirely.

## Worked example

The `tinyamr` fixture db ships in the repo test data (three short AMR genes). Copy it to a
temp datadir, index it, and point `$GSPEC_DATADIR` at it. Never write into
`~/.local/share/gspec/db` for experiments.

```console
$ mkdir -p /tmp/gspec-demo/datadir
$ cp -r tests/data/db/tinyamr /tmp/gspec-demo/datadir/
$ gspec db setup --datadir /tmp/gspec-demo/datadir
Indexed tinyamr (3 sequences, nucl)
$ export GSPEC_DATADIR=/tmp/gspec-demo/datadir
```

### Default TSV

```console
$ gspec screen tests/data/contigs/full.fa --db tinyamr
Processing: tests/data/contigs/full.fa
Found 1 genes in tests/data/contigs/full.fa
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
```

`Processing:` and `Found N genes` lines go to stderr; the header and hit rows are stdout. With
stderr discarded the output is pure data:

```console
$ gspec screen tests/data/contigs/full.fa --db tinyamr 2>/dev/null
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
```

### JSON

```console
$ gspec screen tests/data/contigs/full.fa --db tinyamr --format json
{
  "schema": "gspec.report/1",
  "tool": {
    "name": "gspec",
    "version": "0.13.0"
  },
  "created_at": "2026-09-19T01:12:04Z",
  "params": {
    "db": "tinyamr",
    "minid": 80.0,
    "mincov": 80.0,
    "threads": 1
  },
  "files": [
    {
      "file": "tests/data/contigs/full.fa",
      "hits": [
        {
          "sequence": "contig1",
          "start": 1,
          "end": 79,
          "strand": "+",
          "gene": "tetA",
          "coverage": "1-79/79",
          "coverage_map": "===============",
          "gaps": "0/0",
          "coverage_pct": 100.0,
          "identity_pct": 100.0,
          "database": "tinyamr",
          "accession": "NC_000913.3:100-900",
          "product": "tetracycline efflux pump TetA",
          "resistance": "TETRACYCLINE"
        }
      ]
    }
  ]
}
```

Field names are snake_case with units explicit (`identity_pct`, `coverage_pct`). The schema is
introspectable: `gspec schema report`. See [./outputs.md](./outputs.md).

### How `--mincov` filters

`tests/data/contigs/partial.fa` carries the first 44 bases of the 88 bp `blaTEM-1` reference,
so coverage is 50%. The default threshold drops it:

```console
$ gspec screen tests/data/contigs/partial.fa --db tinyamr --quiet
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
```

Lowering the threshold keeps it:

```console
$ gspec screen tests/data/contigs/partial.fa --db tinyamr --mincov 50 --quiet
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/partial.fa	contig1	1	44	+	blaTEM-1	1-44/88	========.......	0/0	50.00	100.00	tinyamr	J01749.1:1-861	class A beta-lactamase TEM-1	BETA-LACTAM
```

### Compressed input, CSV, path and header control

```console
$ gzip -c tests/data/contigs/gap.fa > /tmp/gspec-demo/gap.fa.gz
$ gspec screen /tmp/gspec-demo/gap.fa.gz --db tinyamr --quiet --nopath
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
gap.fa.gz	contig1	1	97	+	sul1	1-94/94	========/======	1/3	100.00	96.91	tinyamr	U12338.4:1-940	sulfonamide-resistant dihydropteroate synthase Sul1	SULFONAMIDE
$ gspec screen tests/data/contigs/full.fa --db tinyamr --format csv --quiet --nopath
#FILE,SEQUENCE,START,END,STRAND,GENE,COVERAGE,COVERAGE_MAP,GAPS,%COVERAGE,%IDENTITY,DATABASE,ACCESSION,PRODUCT,RESISTANCE
full.fa,contig1,1,79,+,tetA,1-79/79,===============,0/0,100.00,100.00,tinyamr,NC_000913.3:100-900,tetracycline efflux pump TetA,TETRACYCLINE
```

### Many files: `--fofn` and `--jobs`

```console
$ printf '%s\n' tests/data/contigs/full.fa tests/data/contigs/gap.fa > /tmp/gspec-demo/files.txt
$ gspec screen --fofn /tmp/gspec-demo/files.txt --db tinyamr --quiet
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
tests/data/contigs/gap.fa	contig1	1	97	+	sul1	1-94/94	========/======	1/3	100.00	96.91	tinyamr	U12338.4:1-940	sulfonamide-resistant dihydropteroate synthase Sul1	SULFONAMIDE
$ gspec screen tests/data/contigs/full.fa tests/data/contigs/gap.fa --db tinyamr --jobs 2 --quiet
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
tests/data/contigs/gap.fa	contig1	1	97	+	sul1	1-94/94	========/======	1/3	100.00	96.91	tinyamr	U12338.4:1-940	sulfonamide-resistant dihydropteroate synthase Sul1	SULFONAMIDE
```

With `--jobs 2` the two files are screened concurrently but stdout stays in input order, so the
output is identical to the sequential run. The workers are **processes**, one per job, each
with its own interpreter and its own copy of the panel (about 250–350 MB): the work is no
longer subprocess-bound — about 60 % of a genome's screen is pure Python (the union fold, the
locus assignment, the allele-sketch annotation, the subspecies scan), which threads would
serialize on the GIL. Measured on 48 genomes of `sen_sero` with megablast and the mash
prescreen: 42.5 s single-stream, 19.2 s with `-j 3`, 11.1 s with `-j 6` (threads gave 22.6 s
and 25.1 s). `GSPEC_JOBS_WORKERS=threads` keeps the workers in one process, for a box too
small for a copy of the panel per job or a caller that patches the screen in-process. With
`--jobs` greater than 1 and multiple all-FASTA inputs, each genome is one
`gseek.align_many` call in a worker process; the output is byte-identical to the per-file
path and still streams in input order.

### Progress bar on long batch runs

On an interactive terminal (stderr is a TTY, no `--quiet`) a multi-file batch shows a rich
progress bar on **stderr** — spinner, the current file's basename, bar, M/N count, percent,
elapsed time — replacing the per-file `Processing:`/`Found N genes` notes while it runs (the
`--jobs × --threads` oversubscription note still prints). Piped or redirected stderr and
`--quiet` keep the plain notes byte-identically — progress bars in logs are noise. The bar
lives entirely on stderr: stdout bytes are identical with it on or off. On a real terminal
it is pinned to the terminal's bottom row with an ANSI scroll region: result rows from this
process or a downstream `gspec typing` in a shell pipeline scroll above it while the bar
stays fixed, and writing a data chunk does not redraw or restart the bar. Frames update in
place only when progress state changes (there is no background spinner refresh). On an
interactive **stdout**, a TSV stream also uses full-width `─` rules as visual separators: one
directly below the header, one between sample blocks, and one after the last sample
(`--noheader` suppresses the header rule only). CSV, JSON, Markdown, piped output, and
`--output FILE` never contain a rule: machine-readable bytes stay unchanged. The
positional-FASTQ wildcard batch ([./reads.md](./reads.md)) and `gspec db fetch -d all` carry
the same bar.

### Typed gene databases: designation is a second command

When `--db` names a gene database built with a `typing.json` (the bundled `eco_dec`, or
any `gspec db build --typing` build), screening is pure gene detection: the output is the
frozen 15-column abricate table byte-identically in every format — typed and untyped gene
databases are indistinguishable on the screen surface. Designations come from the
two-stage pipeline's second stage: write the table with `--output dec.tsv` (the suffix selects
TSV; `--format tsv --output` is equivalent) or redirect stdout, which defaults to TSV, then
run [`gspec typing`](./typing.md#the-two-stage-designation-workflow) on it — or pipe it
straight in, the canonical one-liner:

```console
$ gspec screen dec_s3_stx2a_escV_aggR_uidA.fasta dec_s2_pic_astA_uidA.fasta --db eco_dec --format tsv --output dec.tsv --nopath --quiet
$ gspec typing dec.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
dec_s3_stx2a_escV_aggR_uidA.fasta	gb4789_6	EHEC	-	aggR;escV;stx2a;uidA	high	1.0000	EAEC (1.0000)	GB 4789.6-2016: EHEC = stx (any subunit) + escV (LEE); severity order EHEC>STEC/EPEC>ETEC>EIEC>EAEC: rules are declared in severity order so hybrids surface as runner_up
dec_s3_stx2a_escV_aggR_uidA.fasta	risk_monitoring	EHEC	-	aggR;escV;stx2a;uidA	high	1.0000	EAEC (1.0000)	GB 4789.6-2016: EHEC = stx (any subunit) + escV (LEE); severity order EHEC>STEC/EPEC>ETEC>EIEC>EAEC: rules are declared in severity order so hybrids surface as runner_up
dec_s2_pic_astA_uidA.fasta	gb4789_6	EAEC	-	astA;pic;uidA	high	1.0000	EHEC (0.0000)	GB 4789.6: any of aggR/pic/astA
dec_s2_pic_astA_uidA.fasta	risk_monitoring	non-DEC	-	astA;pic;uidA	low	0.0000	STEC (0.0000)	GB 4789.6-2016: EHEC = stx (any subunit) + escV (LEE); severity order EHEC>STEC/EPEC>ETEC>EIEC>EAEC: rules are declared in severity order so hybrids surface as runner_up
```

The piped form skips the intermediate file entirely — screen's stdout is typing's stdin
(stdout purity holds on both sides: data on the pipe, diagnostics on stderr):

```console
$ gspec screen dec_s3_stx2a_escV_aggR_uidA.fasta --db eco_dec --nopath --quiet | gspec typing --quiet
```

`gspec typing` reads stdin whenever it is not a terminal; `gspec typing -` is the explicit
stdin marker (valid with a terminal attached — it reads until EOF). The full input
contract lives in the [typing page](./typing.md#the-two-stage-designation-workflow).

The same pipe feeds the matrix view. Screening many assemblies in one call batched all
their rows into one table (every row carries the same `DATABASE`; the `FILE` column spans
the whole batch), so [`gspec summary`](./summary.md) summarizes it straight off the pipe
into the gene×file presence matrix:

```console
$ gspec screen -d eco_dec *.fna --quiet | gspec summary
```

Cluster databases are the exception: their typing is integrated into the screen itself
(the typed cluster TSV's `PHENOTYPE` column, [below](#cluster-databases-kind-cluster)).

## Streaming and `--output`

Long batch runs give feedback as they go, and the report can go to a file:

- **tsv/csv/md stream per file.** The header (or Markdown frontmatter) prints once screening
  starts, and each file's rows/section print the moment that file finishes — in input order,
  always. Under `--jobs N > 1` emission is head-of-line: file *i*'s output waits until files
  1..*i* are all done (the pool yields in input order), so bytes on stdout are identical to
  the sequential run. The positional-FASTQ wildcard path (`screen -d db *.fastq.gz`,
  [./reads.md](./reads.md)) has the same contract sample-wise: `--jobs` parallelizes
  samples, md streams the static frontmatter plus one `## <sample>` section per completed
  sample, and `--output` persists the streamed prefix on a mid-batch failure. Composite
  databases (`--db <composite>`) follow the table contract: each input's fused row streams
  after all its stages finish, with `--jobs` parallelizing genomes; `--format md` is not
  available for composites.
- **Per-file boundary in piped TSV/CSV.** In multi-file non-compat runs, each completed
  non-empty file's chunk is followed by the comment line `# gspec: file-end` (single-file
  runs, `--compat abricate`, and runs with colliding FILE labels never write it). Table
  consumers skip `#`-prefixed lines, and
  the boundary lets `gspec typing` flush that file's typed TSV result while the next file is
  still screening — so `gspec screen ... | gspec typing` streams per file.
- **md streams; json is written once, at the end.** The Markdown frontmatter is STATIC
  metadata (schema, tool, `created_at`, db, thresholds — no run totals), so it can lead the
  document and every file's section follows the moment the file completes, exactly like the
  tsv rows. On cluster databases each file's section carries its own summary row and gene
  table. Run totals (`files`, `hits`, ...) live in the JSON document, which is a single
  object written once at the end.
- **`--output PATH`** (all engines, including reads mode) writes the report to PATH instead of
  stdout: the file opens on the first output byte (truncating any existing file — v1 overwrite
  semantics, never append), every streamed chunk is flushed, and stdout then carries **no
  data** (stderr diagnostics are unchanged). Without `--format`, the suffix selects the
  format (`.tsv`/`.csv`/`.md`); unknown suffixes default to the json document.
- **Errors mid-batch.** If file *k* fails after files 1..*k-1* streamed, the already-emitted
  output persists — on stdout it is already printed; with `--output` the file keeps the
  header/frontmatter plus files 1..*k-1* — and then the typed `gspec.error/1` envelope prints
  on stderr with the documented exit code. A run that fails before any output (usage,
  dependency, db errors) creates no `--output` file at all.

### `--output`

```console
$ gspec screen tests/data/contigs/full.fa tests/data/contigs/gap.fa --db tinyamr --format tsv --output report.tsv
Processing: tests/data/contigs/full.fa
Found 1 genes in tests/data/contigs/full.fa
Processing: tests/data/contigs/gap.fa
Found 1 genes in tests/data/contigs/gap.fa
$ cat report.tsv
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
# gspec: file-end
tests/data/contigs/gap.fa	contig1	1	97	+	sul1	1-94/94	========/======	1/3	100.00	96.91	tinyamr	U12338.4:1-940	sulfonamide-resistant dihydropteroate synthase Sul1	SULFONAMIDE
```

The `.tsv` suffix selects the table (`--format tsv` is equivalent); a `.json` or unrecognized
suffix writes the single `gspec.report/1` JSON document (the fallback default). The
`Processing:`/`Found` lines are stderr; stdout is empty and `report.tsv` holds exactly the
bytes the same tsv run would print.

### `--debug`

Echoes the native normalization step and the gseek BLAST parameters to stderr:

```console
$ gspec screen tests/data/contigs/full.fa --db tinyamr --debug 2>&1 >/dev/null
Processing: tests/data/contigs/full.fa
gspec: normalize: tests/data/contigs/full.fa (fasta)
gspec: gseek blast: db=tinyamr dbtype=nucl task=blastn culling_limit=1 min_identity=80.0 dust=False
Found 1 genes in tests/data/contigs/full.fa
```

stdout is unchanged by `--debug`; it is a stderr-only flag.

## Fragment merging (`--merge-fragments`)

Draft assemblies often break one gene across a contig boundary: each contig then carries only
a partial fragment of the gene, every fragment fails `--mincov 80` on its own, and the gene
goes unreported. `--merge-fragments` (a gspec extension, off by default; blastn contig mode
only — it is a usage error in reads mode or with `--aligner minimap2`) rescues exactly those
genes:

- After the usual per-hit filtering, gspec groups the sub-`mincov` fragments of a gene that
  were deduped on `(contig, start, end)` and passed `--minid`.
- If the **union** of the fragments' subject intervals covers `>= mincov` of the gene
  (`100 * union_length / slen`, compared on the unrounded float, same boundary rule as the
  per-hit filter) **and** at least two fragments are involved, one merged hit is reported.
- Genes that already have one individually passing hit are never merged — their stray
  partials are ignored. Groups whose union stays below `mincov` still report nothing.

Merged-row semantics:

- `%COVERAGE` is the union coverage; `%IDENTITY` is the aligned-length-weighted mean of the
  fragment identities; `GAPS` and the `COVERAGE_MAP` '/' marker come from summed gap counts,
  with the map binned over the interval union (same 15-char arithmetic as normal rows).
- `SEQUENCE` is the comma-joined list of contig names carrying the fragments (sorted). TSV
  keeps the raw commas; CSV quotes the cell per RFC 4180, so both dialects round-trip.
- `START`/`END`/`STRAND` come from the **anchor**: the fragment with the largest aligned
  length (ties: first in `(contig, start)` order). `COVERAGE` is the union's bounding span.
- JSON (`gspec.report/1`) additionally carries `"merged": true` and a `fragments` array with
  each fragment's `{contig, start, end, strand, identity_pct, coverage_pct}` — additive
  optional fields, absent from every non-merged row. Markdown adds one detail line per
  merged gene under the table.

Without the flag none of this path runs; frozen abricate byte-parity is the separate
`--compat abricate` mode.

## Coverage model (`gspec.screen/2`)

Single-HSP coverage measures the largest aligned block of a reference, not the reference.
For a locus that is 97% identical to its reference — or that carries a repeat — blastn
reports several blocks, the abricate-parity fold keeps one of them, and a genuinely present
locus reads as 46% covered. A database can therefore declare its **evidence model** in its
own `screen.json` (`gspec.screen/2`):

```json
{"schema": "gspec.screen/2",
 "contigs": {"minid": 80.0, "mincov": 40.0, "merge_fragments": false,
             "coverage": "union", "dedup": "subject", "min_aligned_len": 500}}
```

| Key | Default | Meaning |
|---|---|---|
| `coverage` | `best_hsp` | `union` aggregates **all** of a reference's blocks into one hit: `%COVERAGE` is the union of the subject intervals (capped at 100), `%IDENTITY` is the aligned-length-weighted mean, `SEQUENCE` is the comma-joined contigs (a locus split across contigs counts once), `START`/`END`/`STRAND` come from the longest block |
| `dedup` | `query` | `subject` widens the dedup key to `(subject, contig, start, end)`. The parity key is the *query* interval, so when homologous references share a query block only the first subject keeps it — which is exactly what starves a locus of its blocks |
| `min_aligned_len` | off | Drop `union` hits whose total ungapped aligned length is below this many bases (spurious short-HSP guard). Keep it below your shortest reference — a 792 bp control gene cannot clear 3000 |
| `blast_task` | `blastn` | The BLAST search itself: `megablast` or `dc-megablast` instead of SPEC.md §3's `blastn`. `megablast` is about five times faster (0.45 s against 2.5 s for a 4.8 Mb genome on one thread) but returns a different alignment shape — a cross-reaction comes back trimmed to its conserved core at 99–100 % identity instead of extended through the mismatches at ~95 % — so every later threshold reads different numbers. Switch a panel to it only with a typing corpus behind the decision, and expect the *screen table* to change even when the serotype calls do not |
| `blast_word_size` | BLAST's per-task default | `-word_size`. With `blast_task: blastn`, 15 gave the same rows as the default 11 on every genome of a 472-genome corpus at 1.7× the speed; 20 still typed every genome the same but dropped divergent cross-reactive rows on 36 of them |

Defaults follow the SPEC.md §4 arithmetic and table shape (abricate byte-parity is
`--compat abricate`), and the JSON report carries the non-default keys under `params`. `coverage: "union"` also drops blastn's
`-culling_limit 1`, without which BLAST returns only one HSP per subject.

A union sums a reference's blocks, so first every block has to belong to the gene it is
summed into. For the flagellin families (`h1`, `h2`) of a panel whose typing document
declares both, that is decided **per stretch of DNA, before anything is summed**. Every
flagellin reference matches *both* flagellin genes over their conserved ends, so a
reference's union would otherwise splice a piece of `fliC` and a piece of `fljB` into one
100 %-covered hit — and in the frozen table a cross-reaction and a gene the assembly broke
then look alike. The screen, which still knows where each block lies, works on genomic
segments — the runs of overlapping blocks on a contig, whichever references produced them:

- each phase's best reference on a segment is the one that **explains the most of it**:
  the largest aligned length, then identity;
- the segment belongs to the phase that explains more. When both explain it equally (a
  piece made of a conserved end only), identity settles it when the two matches are three
  or more mismatches apart, then an antigen that occurs in that phase only, then any
  one-mismatch difference. A piece neither phase can separate belongs to neither.

Two rules read from the typing document's formula table — not chosen, counted — complete
the assignment. An antigen may only be **named in a phase it occurs in**: SISTR's `fljB`
pool holds 46 references labelled `l,v`, `l,z13` or `l,z28`, which no serovar has in phase
2, so they take no part at all. And **each phase has one gene**, so a phase left without
one takes the segment nobody could claim: a flagellin allele missing from the panel, which
matches both pools about equally well, or a locus both pools match at 100 %. Every phase
reference then keeps only the blocks on its own phase's segments. Measured on a
1,124-genome corpus: an `i` reference had read 100 % coverage at 99.29 % identity from two
pieces of each gene; with the assignment in place four calls change, all for the better —
two genomes whose `fliC` is not assembled lose the phase-1 antigen the `fljB` gene had been
made to vouch for, and two gain `high` confidence.

Under `union`, two blocks of one reference that overlap by more than a third of the shorter
span are **alternate placements** of the same locus — a paralogous remnant or a second copy —
and only the better one counts: the more identical when they differ by more than 5 identity
points, otherwise the longer. The exception is a locus **broken at a contig end**: the block
that reaches its contig's end (within 10 bases) and the block that starts the next contig
inside that overlap, on the same strand and within 5 identity points of each other, are the
two sides of one gene, and both count. Without the exception a Paratyphi A genome whose
`wzx` was split that way read 84.45 % coverage on the A references and 100 % on the
99 %-identical D2 references, and typed Detmold.

Blocks that overlap by less than that are **added** as pieces of one gene that the
assembly split. Which of them are pieces is a question of place, not of identity. A
gene the assembly broke reaches a contig end, or lies on one contig with a gap inside
it, and the pieces of one gene do *not* agree in identity: a reference allele can
differ from the genome's allele over one end of the gene. On a Typhimurium genome the
5′ 289 bp of a split `fljB` was 96.19 % identical to one `1,2` reference and 99.50 % to
the rest of the same gene; a rule that dropped such a piece typed the genome Lagos
(`1,4,[5],12:i:1,5`). So a block that reaches a contig end, or continues the anchor on
its own contig (within 5 kb of it), is kept whatever its identity. A block that reaches no
contig end lies in another locus and is kept only when it carries the anchor's own
evidence — the identities within 5 points; otherwise it is the conserved part of a paralog
and is dropped. Measured on a Typhimurium genome: `fljB` `1,2` pieces at 99.9–100 % on
three contigs took a 428 bp block at 85.6 % from the middle of a fourth into their
union and read 95.7 % identical over 100 % — low enough to lose their own phase to a
98 %-identical half-covered cross-reaction. The anchor is the block with the most
aligned bases, never the most identical one, so a conserved fragment can never make
the gene's main block look foreign.

This is the evidence model tiered locus schemes need: pair `coverage: "union"` with the
`best_hit` typing rule ([Typing schemes](./typing.md)) and a three-tier scheme set.

## Mash prescreen (`--mash-library`) {#mash-prescreen}

A database of antigen genes answers which factors a genome carries. A **sketch library**
of labelled reference genomes answers which of them the genome is. Given one, `screen`
runs `mash dist` of every genome against the library (a fraction of a second each, no
alignment) and appends the nearest labels to the table; the typing step uses them when
the panel declares `neighbours` rules — the bundled `sen_sero` panel does
([Databases](./databases.md#gene-panels-by-organism)).

```console
$ gspec screen -d sen_sero *.fna        # a database directory that holds a mash.json does the prescreen by itself
mash prescreen: sen_sero_candidates (3405 labelled sketches), up to 10 neighbour labels per genome
$ gspec screen -d sen_sero -L /path/to/sketch_library *.fna     # another library
$ gspec screen -d sen_sero -N *.fna                              # skip the prescreen
$ gspec screen -d sen_sero -K 3 *.fna                            # three neighbour labels per genome
```

A sketch library is a directory holding a `mash.json` document (`gspec.sketchdb/1`), the
mash sketch and the label table:

```json
{
  "schema": "gspec.sketchdb/1",
  "name": "sen_sero_candidates",
  "sketches": "sen_sero_candidates.msh",
  "labels": "labels.tsv",
  "label_column": "serovar",
  "k": 21,
  "hashes": 1000,
  "note": "…", "attribution": "…"
}
```

| Field | Meaning |
|---|---|
| `sketches` | the sketch file (`mash sketch` output), relative to the document's directory or absolute |
| `labels`, `label_column` | a tab-separated table with a `sketch` column and the column that names each sketch's label (a serovar, as the panel spells it) |
| `k`, `hashes` | the sketch's k-mer size and hash count. `mash dist` inherits the k-mer size from the sketch it is given and sketches the query with the library's hash count, so a library sketched with other settings still compares correctly |
| `note`, `license`, `attribution` | provenance, reported by `gspec db info` when the document sits beside the database |

The library is looked up in this order: the option, then a `mash.json` beside the database
(`<datadir>/<db>/mash.json`). The bundled `sen_sero` ships its library — 3,405 labelled
reference genomes over 480 serovars, gzipped in the wheel (2.7 MiB; a 27 MiB sketch unpacked)
and unpacked into `<datadir>/sen_sero/mash/` when the database first materializes, so a fresh
install prescreens with no library of your own; `gspec db info -d sen_sero` names it. `-N`
turns both off; the option and `-N` together are a usage error.

**What the table gains.** One row per genome and neighbour label after the gene rows —
the nearest representative of each label, at most ten a genome (`-K`, or the database's
`screen.json` key `contigs.mash_neighbours`):

```console
#FILE   SEQUENCE  START  END  STRAND  GENE                COVERAGE      COVERAGE_MAP  GAPS  %COVERAGE  %IDENTITY  DATABASE  ACCESSION                              PRODUCT         RESISTANCE
g.fna   *         1      1    +       mash__Typhimurium   1-990/1000    =             0/0   99.00      99.90      sen_sero  culture_GCA_007762235.2__SGSC_2187.fna  mash neighbour  mash
g.fna   *         1      1    +       mash__Enteritidis   1-700/1000    =             0/0   70.00      96.90      sen_sero  GCF_016028495.1_ASM1602849v1_genomic.fna  mash neighbour  mash
```

The row is not a gene, like the subspecies hit beside it: `%IDENTITY` is mash's identity
estimate `100 x (1 - distance)`, `COVERAGE` the shared hashes `1-<matching>/<total>`,
`ACCESSION` the representative's sketch name, and the label rides in the gene id after
`mash__` because the 15-column table has no other text the typing step reads. A genome
that is itself a library representative sees its own sketch at distance 0, which is
legitimate: it is its own nearest reference. `gspec typing` folds these rows into the
call's evidence ([Typing schemes](./typing.md)); a table typed against a panel without
`neighbours` rules ignores them.

`mash` is a dependency of gspec (missing: exit 3, `MISSING_DEPENDENCY`). A `mash dist`
that fails on a genome is `MASH_FAILED` (exit 5); a document or label table that does not
read, or names a file that is not there, is `SKETCHLIB_MALFORMED` or `SKETCHLIB_NOT_FOUND`
(exit 4).

## Composite databases (`gspec screen -d <composite>`)

A **composite** is a database whose `composite.json` plans an analysis — several databases and methods
(blastn panels, minimap2 loci, k-mer sets, in-silico PCR) fused into one typing
result. It is not screened panel by panel; `screen` sees `KIND=composite`, refuses
single-panel flags and runs the whole plan:

```console
$ gspec db build NAME -C scheme.json [--bundle]
$ gspec screen -d cje_penner -t 16 -j 8 *.fna
FILE                  PHENOTYPE  TIER  STAGE     SCORE    EVIDENCE
GCF_000009085.1.fna   HS2        A     marker_a  1.0000   marker_a=HS2(1.0000)|…
$ gspec screen -d cje_penner -f json *.fna       # gspec.composite_result/1
$ gspec screen -d cje_penner -i 95 *.fna
gspec.error/1 USAGE_ERROR  --minid apply to database screening; 'cje_penner'
is an analysis scheme — configure its stages in its own document
```

What changes versus a database: `-t/-j/-n/-o/--format` apply; `--minid`,
`--mincov`, `--min-gene-cov`, `--min-gene-id`, `--min-cluster-cov`,
`--merge-fragments`, `--aligner`, `--detail` and the `gspec.screen/2` evidence
knobs do **not** (each stage carries its own, in the scheme document). The
installed scheme list is `gspec db list`, and unknown names list it in the
error. Details of the document and its stage kinds: [Composite databases](./composites.md).

## Cluster databases (`kind: cluster`)

When `--db` names a cluster database — built from GBK/GFF via
[`gspec db build`](./databases.md#cluster-databases-gbkgff) or fetched from a kaptive
provider — `gspec screen` dispatches to the **cluster engine** instead of the blastn gene
pipeline. Nothing about the gene path changes: cluster-kind dispatch is additive and
gene-kind screening is byte-identical to the pre-cluster behavior.

How it works:

- One **minimap2 `asm20`** invocation per input file (query = the file's contigs, target =
  the database's locus FASTA, `--cs` short-form alignment trace).
- Per-**locus** union coverage and identity come from the cs walk across all primary
  alignments — records from multiple contigs **union**, so a locus fragmented across contig
  boundaries still screens as fully present.
- Every annotated **gene** gets a verdict: `present` (≥ `--min-gene-cov` coverage AND ≥
  `--min-gene-id` identity), `partial` (≥ 50% coverage but failing a present threshold), or
  `absent`.
- Loci rank by coverage, identity, covered bases, then id; the rank-1 locus becomes the
  file's **best call** when its coverage reaches `--min-cluster-cov` (default 96, a
  kaptive-style confidence floor). Below the floor no call is made.

### Input: assembly FASTA only (no FASTQ) {#cluster-input}

Cluster alignment takes **assembly FASTA** only. `--aligner minimap2` and `--r1/--r2`
are usage errors against a cluster database without the optional k-mer substrate; a
cluster database carrying `kmer.json` accepts `--r1/--r2` through the alignment-free
k-mer containment path (see [custom databases](./custom-db.md#fastq-reads-for-cluster-databases)).

The reason is the locus itself, not a missing flag. Cluster loci are often tens to hundreds
of kilobases and repeat-rich; the locus coverage/identity thresholds are calibrated on
contiguous assembly evidence, where a complete locus gives a stable breadth. Read mapping
needs a different minimap2 preset, depth/MAPQ filtering, multi-mapping handling, and
read-specific thresholds calibrated against known serotypes before a breadth call is
trustworthy. Assemble the reads first, then screen the assembly; gene databases keep their
reads mode (`--r1/--r2` against a gene database).

`--jobs N` screens N assemblies concurrently: each worker runs its own minimap2 `asm20`
against the shared locus FASTA (`--threads` applies per invocation), and stdout stays in
input order (head-of-line — file i waits for files 1..i). The usual `--jobs × --threads`
oversubscription note applies.

Cluster builds do not write a minimap2 index into the database directory: gseek manages
its own content-addressed index cache (`GSEEK_CACHE_DIR` relocates it).

Guards (usage errors, exit 2): `--minid`/`--mincov`/`--merge-fragments`/`--aligner`
are gene-engine options and are rejected on cluster databases; the three `--min-gene-*`/
`--min-cluster-cov` flags are cluster-only and rejected elsewhere, including reads mode
(cluster screening is assembly-FASTA only in v1 — see [Input](#cluster-input)).

### Phenotype calls (`typing.json`)

A cluster database may carry a `gspec.typing/2` or `/3` scoring spec (installed with
`gspec db build --typing FILE`). When it does, each file's best call is annotated with a
**phenotype**:

- Rules score independently — `weighted_genes` (gene presence with an identity floor and
  optional negative markers), `cluster_match` (weighted locus coverage/identity/key-genes
  components with per-component floors), or `learned_linear` (a trained sigmoid model over
  named features) — and the decision layer applies the document's `cutoff` and
  `ambiguity_margin`: a clear winner is called with `high` confidence, two rules inside the
  margin yield an `ambiguous` call (phenotype null, both candidates listed), and a
  sub-cutoff best falls back to the document's fallback string.
- JSON (`gspec.cluster/1`) carries `best.phenotype` plus an additive `best.phenotype_detail`
  block: `{score, confidence, components[], runner_up, ambiguous[]}` — the explainable
  per-rule/per-component breakdown.
- The TSV/CSV header gains a **PHENOTYPE** column after TYPE (`-` when ambiguous or
  uncalled); untyped cluster databases keep the untyped header byte-identically.
- A rule referencing a gene/locus the database lacks fails up front with the typed
  `TYPING_UNKNOWN_GENE` error (also enforced at `db build --typing` time).

Untyped cluster databases (the per-locus Kaptive `ecoli_kps` fetch) report locus calls
only — the kaptive-style output — with `phenotype` null. The fetched merged databases
(`kpn_ok`, `kox_ok`, `aba_ok`) carry generated two-family typing documents and render
`gspec.cluster/2` with separate family calls and leading `SEROTYPE` /
`MOLECULAR_SEROTYPE` compose columns (see
[databases.md](./databases.md#kaptive-providers-gpl-downloaded-on-fetch)).

<a id="compat-abricate"></a>

## abricate compatibility (`--compat abricate`)

`gspec screen --compat abricate ...` re-enables the frozen abricate output surface and its
quirks for migration and regression comparisons. It is opt-in and restricted to plain
gene-database contig screening with `--format tsv` or `csv`:

- It ignores database sidecars and gspec-only hit extensions (`screen.json`,
  `floors.json`, `snp.json`, mash prescreen/neighbours, subspecies signatures, allele
  sketches, evidence-model settings) and always runs the classic best-HSP/query-dedup
  `blastn` path.
- It strips commas from `PRODUCT` and ignores `--minid` on protein databases (printing
  the legacy note below), matching abricate byte-for-byte.
- `--merge-fragments`, `--mash-library`/`--mash-neighbours`, `--no-mash`, reads mode,
  `--aligner minimap2`, cluster/composite databases, and `--format json|md` are usage
  errors under this flag.

The default gspec path is not constrained to these quirks: it preserves product commas,
applies `--minid` to protein hits as a post-filter, and honors gspec sidecars and extensions.

## Notes

- **Coverage filter on the unrounded float.** `%COVERAGE = 100 * (length - gaps) / slen` is
  compared to `--mincov` before rounding, while display is `%.2f`. A hit at 79.996% prints as
  `80.00` but fails the default `--mincov 80` and is dropped. This is deliberate abricate
  parity, not a rounding bug.
- **Identity is never re-filtered.** `%IDENTITY` is the BLAST `pident`, printed as `%.2f`.
  `--minid` is enforced inside blastn via `-perc_identity` (and for protein `blastx` hits
  by a post-filter on `pident` in the default gspec path; `--compat abricate` restores the
  legacy ignore).
- **Dedup, no merging.** BLAST rows with an identical `(contig, start, end)` query span are
  collapsed and the first row wins. Overlapping hits at *different* spans are all reported;
  gspec does not merge overlapping intervals. This matches abricate exactly and is a feature.
  (The opt-in `--merge-fragments` mode above is the one sanctioned exception; the default
  path never merges.)
- **Protein databases.** Databases with `dbtype prot` (for example `bacmet2`) screen through
  `blastx`, which accepts no `-perc_identity`. By default gspec drops hits below `--minid`
  after alignment. Under `--compat abricate`, it prints
  `--minid is not applied to protein databases (abricate parity)` on stderr and keeps all
  hits instead, matching the old abricate quirk.
- **Ordering.** Within a file, rows sort by SEQUENCE then START, stable. Rows for one file are
  printed (or flushed to `--output`) once that file finishes; files emit in input order even
  with `--jobs > 1` (head-of-line: file i waits for files 1..i).
- **Exit codes.** 2 usage, 3 missing dependency, 4 database error, 5 input error, 1 unexpected.
  Failures print a `gspec.error/1` JSON envelope on stderr; see [./outputs.md](./outputs.md).
