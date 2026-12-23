# gseek alignment engine

gseek is gspec's sole alignment engine. Every BLAST, minimap2 and reads-mode alignment is
planned and parsed through [gseek](https://github.com/indexofire/gseek), a required runtime
dependency (`gseek>=0.10.6`) installed with `pip install gspec`. The `GSPEC_ENGINE` switch
and the former legacy/shadow paths have been removed; setting `GSPEC_ENGINE` no longer
selects an implementation.

External binaries — BLAST+ (`blastn`, `blastx`, `makeblastdb`, `blastdbcmd`), `minimap2`
and `mash` — are still required on `PATH`: gseek plans and invokes them for gspec. Database
building, typing, formats, MCP, and the CLI/output contracts remain gspec's own code.

## What runs through gseek

| Path | gseek call |
| --- | --- |
| Contig screening BLAST | `gseek.align(backend="blast")` |
| Protein screening | `gseek.align(backend="blast", task="blastx-fast")` |
| Reads screening | streaming `gseek.iter_align(backend="minimap2")`, else `gseek.align` |
| Reads screening, short-read aligner (`GSPEC_READS_ALIGNER`) | `gseek.align(backend="bwa-mem2"\|"bowtie2")` |
| Cluster screening | `gseek` minimap2 with `preset="asm20"` and `cs=True` |
| Multi-file FASTA screens with `--jobs > 1` | `gseek.align_many` per genome in worker processes |

For gene BLAST, gspec passes the search the panel asked for in `screen.json`:

- `blast_task` (`blastn`, `megablast`, `dc-megablast`) and `blast_word_size` when set;
- `min_identity` from `--minid`, `dust=False`, `evalue=1e-20`, `max_target_seqs=10000`;
- `culling_limit=1` only where the coverage model is `best_hsp` (not `coverage="union"`,
  which needs every block of a split locus);
- protein databases use `task="blastx-fast"`, `seg=False`, and omit `min_identity` (the
  historical abricate parity rule prints `--minid is not applied to protein databases`).

The bridge reuses one `ToolResolver`/`Executor`/`IndexStore` session per process and
content-identity refs for the target. When gseek exposes the external-BLAST-database hook
and the database already has a BLAST index prefix, gspec points gseek at that existing
index instead of building a second copy.

Coordinate and record mapping preserves gspec's boundary models: gseek's 0-based half-open
records become 1-based inclusive `BlastRow`s (minus/subject strand conventions, `N/A` for
protein `sstrand`) and PAF-compatible records (`NM` and `cs` tags). Duplicate target IDs
from VFDB are kept. CARD's over-255-character target names use a direct FASTA target
(`index="none"`) because minimap2's `.mmi` index replaces such names with numeric sequence
indices. gseek returns deterministic record ordering; gspec's folds sort and aggregate the
final reports.

The minimap2 cluster target is indexed by gseek in its own content-addressed cache
(`~/.cache/gseek` by default; `GSEEK_CACHE_DIR` relocates it). No `.mmi` is written into
the database directory.

## Short-read aligners for reads mode

Reads mode normally aligns with minimap2 through gseek. `GSPEC_READS_ALIGNER` selects a
short-read aligner instead:

```bash
GSPEC_READS_ALIGNER=minimap2   # default
GSPEC_READS_ALIGNER=bwa-mem2   # gseek SAM backend
GSPEC_READS_ALIGNER=bowtie2    # gseek SAM backend
```

`bwa-mem2` and `bowtie2` run their own defaults and ignore `--read-type`; an unknown value
raises typed `INVALID_READS_ALIGNER`. Each aligns primary records through gseek and maps
SAM rows onto gspec's PAF boundary model (`nmatch = alen - NM`), so aggregation, the
`gspec.reads/2` identity/MAPQ filters, and the output contract are shared with minimap2.
SAM aligners drop `/1` and `/2` mate suffixes, so `reads_mapped` counts read names (pairs
for paired input), matching minimap2's Illumina 1.8 behavior. Cluster screening always uses
minimap2 with `asm20` and the `cs` walk.

## Install

```bash
pip install gspec
```

`gseek>=0.10.6` is a required dependency; `pip install "gspec[gseek]"` remains accepted as
a compatibility alias. The pixi `default` environment and the conda recipe also include
gseek. A broken installation without gseek raises a typed `MISSING_DEPENDENCY` error when
alignment starts.

## Diagnostics

`--debug` echoes the native normalization step and a one-line summary of the gseek
parameters to stderr (for example `gspec: gseek blast: db=tinyamr dbtype=nucl task=blastn
culling_limit=1 min_identity=80.0 dust=False`, or `gspec: gseek minimap2: preset=sr cs=on
paired=False reads=...`). It never changes stdout.

## Performance and caching

The first gseek call builds any needed BLAST/minimap2 index in its content-addressed cache;
later calls reuse it. Index keys include target content, semantic parameters, adapter
version, and tool versions; deleting the cache is safe. For reads and cluster minimap2,
gseek's `iter_align` streams PAF records when available. With `--jobs > 1` and multiple
all-FASTA inputs, `gseek.align_many` runs one genome per worker process and streams reports
in input order.

## Verification

Unit tests cover gseek parameter mapping, coordinate/strand conversion, PAF/NM/cs tags,
dispatch, cache/session reuse, and typed dependency/input errors. Real-tool integration tests
in the CLI suites and `tests/test_short_reads_integration.py` exercise BLAST, minimap2 and the
short-read aligners end to end.
