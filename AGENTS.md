# AGENTS.md — gspec

> Python tool for mass screening of contigs and reads for known genes, with gene-cluster
> typing and phenotype designation. An independent reimplementation of
> [abricate](https://github.com/tseemann/abricate); **from v0.5.0 onward gspec pursues its
> own contract** — abricate parity is a regression reference for the frozen table surface
> (and `gspec screen --compat abricate`), not a design goal. **Agent-first**: outputs are
> machine-readable (JSON / Markdown) by design.

## 1. Mission

`gspec` answers one question: **which known genes are present in this assembly, and how confident
are we?** A modern, typed, testable Python tool that:

1. Ships the 15-column contig TSV as a frozen shape for existing pipelines (`SPEC.md` §5)
   and an opt-in `--compat abricate` mode for legacy quirks, while new development follows
   gspec's own design.
2. Adds first-class **JSON** and **Markdown** outputs so LLM agents and humans can consume
   results without parsing tab-delimited text.
3. Exposes stable, versioned output contracts (schemas, exit codes, error envelopes) that
   autonomous agents can rely on.

## 2. Environment & toolchain

- **Environment manager**: [pixi](https://pixi.sh) (conda-forge channel). Never use pip/conda
  directly; add dependencies to `pixi.toml` (`pixi add <pkg>` for conda, `pixi add --pypi <pkg>`
  for PyPI).
- **Python**: 3.12 in the pixi dev env; the package declares
  `requires-python = ">=3.12,<3.13"` and CI tests Python 3.12.
- **External binaries**: BLAST+ (`blastn`, `blastx`, `makeblastdb`, `blastdbcmd`), `minimap2` and
  `mash` (the sketch-library prescreen, `align/mash.py`: a panel that declares `neighbours`
  rules reads the genome's nearest labelled reference genomes beside its antigen genes), all
  from conda-forge/bioconda. Invoked only via `subprocess` with an argument list — never
  `shell=True`. Input normalization (fa/fq/gbk/embl, gz/bz2) is native (`seqconvert.py`);
  abricate's own `any2fasta` exists only inside the opt-in `parity` env, for the oracle.
- **Core libraries**: `click` (CLI), `pydantic` v2 (data models / JSON schema), `rich` (terminal
  output), `pyrodigal` (prokaryotic CDS prediction for the Seroba/protein-FASTA provider
  preprocessor). No biopython — FASTA I/O is a small streaming parser we own.
- **Alignment engine**: `gseek` (required Python dependency, `>=0.10.6`) plans and parses
  every BLAST/minimap2/read alignment. There is no `GSPEC_ENGINE` switch or legacy
  subprocess path. External binaries remain required and are invoked by gseek.
- **Quality gates**: `ruff` (lint + format), `basedpyright` (strict mode), `pytest`.

### Commands (pixi tasks)

```bash
pixi run lint        # ruff check
pixi run fmt         # ruff format
pixi run fmt-check   # ruff format --check
pixi run typecheck   # basedpyright --strict
pixi run test        # pytest (unit, offline)
pixi run gspec       # the CLI itself
pixi run -e docs mkdocs build --strict     # bilingual docs site
pixi run -e parity parity                  # byte-diff screening vs real abricate
pixi run -e parity summary-parity          # byte-diff summary vs real abricate
```

Every change must leave `lint`, `fmt-check`, `typecheck`, and `test` green; doc changes also need
the strict docs build. Parity is an opt-in regression check for the legacy surface only.

## 3. Repository layout

A grouped map, not an inventory — open a directory for its full file list.

```
gspec/
├── AGENTS.md, CONTRIBUTING.md, SECURITY.md, CITATION.cff
├── SPEC.md              # frozen table/compat contract (15 columns + --compat abricate)
├── PLAN.md              # historical development roadmap
├── docs/                # user docs (bilingual) + mkdocs nav
├── pixi.toml, pyproject.toml, recipe/meta.yaml
├── .github/workflows/ci.yml   # gates + scheduled clean-gates + parity job
├── src/gspec/
│   ├── cli.py, cmd_summary.py, cmd_typing.py   # top-level click entrypoints (schema lives in cli.py)
│   ├── errors.py, dispatch.py, engines.py, paths.py, proctools.py, progress.py
│   ├── jsonio.py, tables.py   # shared sidecar I/O and abricate-table plumbing
│   ├── fasta.py, records.py, dbcodec.py, seqconvert.py
│   ├── report.py, summary.py   # hit/report model, summary matrix
│   ├── align/                 # aligner invocation + row parsing: blast, minimap2_run, gseek,
│   │                          # mash (sketch libraries → neighbour rows); fragments, paf
│   │                          # (COVERAGE_MAP arithmetic lives in report.py)
│   ├── screening/             # use-cases: contigs (gene path+dispatcher), batch, cluster, kmer,
│   │                          # reads (engine), reads_run, reads_glob, readpairs;
│   │                          # defaults, floors; cmd, cmd_positionals, cmd_reads_args
│   ├── cluster/               # core (models), alignment, math, profile, build, locus_map,
│   │                          # locus_map_models, kmerdb, gbfeatures, gffparse, gene_families
│   ├── typing/                # engine, gene, decide, models, rules, results, table, ops, input,
│   │                          # cluster2, cluster_input; serotype_engine, serotype_models,
│   │                          # neighbours (how the mash prescreen steers a serotype call)
│   ├── db/                    # core (Database model), ops, build, build_ops, build_meta, txn,
│   │                          # info_ops/info_models/info_manual, query_ops, rename_ops,
│   │                          # setup_ops, bundled, bundled_cluster, sketch_library, cmd_* (the `db` group)
│   ├── composite/             # models, calls, stages, pcr, gene, cluster, kmer, mash, run, render
│   ├── mcp/                   # server (stdio JSON-RPC), tools, schemas
│   ├── formats/               # tsv/csv/json/md/summary/cluster/typing_result/schemas/locus_map
│   ├── providers/             # fetch-time upstream adapters (+ their data/assets)
│   └── data/dbs/              # curated bundled databases (see §6)
├── scripts/                   # reproducible asset builders (shigella/, vibrio/) + calibration
└── tests/                     # data/, golden/, parity/, test_*.py
```

A module's directory carries its domain, so filenames inside a subpackage stay short
(`typing/cluster2.py`, not `typing_cluster2.py`). Schema identifiers (`gspec.cluster/1`,
`gspec.reads/2`, …) are frozen strings and are unrelated to module paths: module paths are
internal and may move, the CLI / JSON schemas / MCP tool names / exit codes are the public
contract.

One module, one responsibility. Size is measured in **logical lines** (comments, docstrings
and blank lines excluded): aim for ≤ 250, allow up to ~400 for data/model-dense modules or
where splitting would force the parts to call back and forth. Above 400 either split by
responsibility or register the reason here: `align/gseek.py` (one version-bridge surface over
the gseek API) and `screening/cmd.py` (one click command whose option set is the
interface) are the current registered exceptions.

## 4. Coding conventions

- **Strict typing everywhere.** basedpyright strict; no `Any` unless isolated and justified in a
  comment. No `# type: ignore`, no `cast` to silence real errors.
- **Parse, don't validate.** BLAST rows, FASTA records, and db headers become typed models at the
  boundary; the core logic never touches raw strings.
- **No silent failures.** Errors are typed (`errors.py`), carry context, and map to documented
  exit codes. Empty `except` blocks are forbidden.
- **Deterministic output.** Stable sort orders, no wall-clock timestamps inside data payloads
  (metadata block only), LF line endings, UTF-8.
- **TDD for core logic.** hit filtering, merging, and coverage-map math are written test-first.
- **Bilingual docs.** A user-facing doc change updates both `docs/foo.md` and `docs/foo.zh.md`.
- Match the style of the file you are editing; when in doubt, `ruff format` decides.

## 5. The agent-facing output contract (design center)

Treat this as a public API. Formats are detailed in `docs/outputs.md`, agent usage in
`docs/agents.md`, and every JSON document is introspectable with `gspec schema`.

- **Formats**: `--format tsv|csv|json|md` (default `tsv` for existing pipelines).
- **JSON**: every document carries a top-level `"schema": "<name>/<version>"`; `gspec schema
  --help` lists every registered document. Keys are snake_case and units explicit
  (`identity_pct`, `coverage_pct`). Semver the schema; never rename or retype a field in a
  minor bump.
- **Markdown**: YAML frontmatter (tool version, db, params, ISO-8601 UTC timestamp) + tables a
  human can read and an agent can regex reliably.
- **Errors**: failures print a JSON envelope to stderr
  `{"schema": "gspec.error/1", "code": "...", "message": "...", "context": {...}}` and exit with a
  documented code (1 unexpected, 2 usage, 3 missing dependency, 4 db error, 5 input error).
- **Typing** `[gspec-extension]`: two-stage designation — `gspec screen -o result.tsv --db NAME`
  detects genes (screen output is phenotype-free; typed and untyped gene dbs screen
  byte-identically), then `gspec typing result.tsv [-D|-f|-o|-q]` designates from the screen
  table (`gspec.typing_result/1`; cluster dbs refuse — their typing rides the screen).
  The MCP `typing` tool accepts the screen table text and returns the same document.
- **Databases** `[gspec-extension]`: `gspec db fetch|path|list|info|search|outdated|build|install|rename|setup`.
  Providers download from upstream at fetch time; only the gspec-curated bundles under
  `src/gspec/data/dbs/` ship inside the wheel (policy in §6). `db build NAME` with no input
  re-projects an installed gene database from its edited `records.jsonl` (the curation path);
  `db rename OLD NEW` is the migration path for names that predate the convention. Anatomy,
  sharing, and Docker policy live in `docs/databases.md` and `docs/datadir.md`.
  **Naming**: species databases use the genus initial plus two species letters (`cje`, `eco`,
  `vch`); genus-level databases use the first three genus letters (`shi`, `cam`), followed by a
  content suffix (`cje_cps`, `shi_serotype`). Published names stay stable.
  **Datadir precedence**: `--datadir`, `$GSPEC_DATADIR`, `$XDG_DATA_HOME/gspec/db` (absolute XDG
  only), then `~/.local/share/gspec/db`; `gspec db path [--json]` introspects it without
  creating, while `db list`/`db setup` bootstrap a missing root.
- **MCP** `[gspec-extension]`: `gspec mcp` / `gspec-mcp` stdio server exposing twelve tools:
  read-only `screen` (incl. `aligner minimap2`), `screen_reads`, `summary`, `typing`, `schema`,
  `db_path`, `db_search`, `db_outdated`; `db_list` may create the empty datadir on first use;
  the datadir-mutating `db_setup`, `db_fetch`, and `db_build` complete the set. Failures carry
  the `gspec.error/1` envelope.
- **stdout purity**: data on stdout, diagnostics on stderr, always. `--quiet` only affects stderr.
- **Self-description**: `gspec --version --json`, `gspec db list --json`, `gspec schema --help` —
  an agent must be able to discover everything without reading docs.

## 6. Bundled-database policy (what may ride the wheel)

`src/gspec/data/dbs/` is the sanctioned home for license-clean content shipped inside the
wheel: a directory qualifies by carrying `bundled.json` plus either `sequences` (gene and
cluster bundles) or `composite.json` + its relative sidecars (a composite recipe over other
bundled panels; auto-discovered by `gspec.bundled`; `kind: cluster` in the metadata
additionally requires `features.json`).
Materialization is kind-aware: gene bundles replay the gene-build pipeline, cluster
bundles the cluster-build pipeline (`bundled_cluster.py` rebuilds from the committed
locus FASTA + resolved feature table — gene ids stay snapshot-resolved, the typing spec
re-validates against them), and composite bundles materialize the panels their stages name
before installing the document. A gene bundle may also ship the mash sketch library its panel
prescreens with: `sketch_library` in `bundled.json` names the directory holding the
library's `mash.json`, with the sketch and the label table beside it **gzipped**
(`<name>.gz` — min-hash sketches of near-identical genomes share their smallest hashes,
so `sen_sero`'s 27 MiB library is 2.7 MiB packed); `materialize_bundled` unpacks it into
`<db>/mash/` and writes a relative `mash.json` (`db/sketch_library.py`; `db build`/`db
rename` carry it along). The library is content like any other and passes the same gates:
its `mash.json` carries `license`, `note`, `attribution` (`scripts/salmonella/sketch_library.py`
packs it reproducibly).
Bundling stays the exception, not the pattern: every provider fetches from upstream at
`db fetch` time. A bundle is either gspec-curated or a **permissively licensed upstream
dataset** (see the attribution rule below) — never a copyleft or non-commercial one.
Every new bundle passes three gates, in order:

1. **Curation gate** (hard): the content must be gspec-owned, gspec-curated from
   public-domain sources, **or a converted copy of an upstream dataset whose licence
   permits redistribution** (public domain, Apache-2.0, BSD, MIT, CC BY 4.0 with attribution). A dataset that is
   merely downloadable is not enough: the licence must allow redistribution, and the
   conversion must be recorded. A bundle that is not gspec-curated carries
   `"license"`, `"note"` and `"attribution"` in `bundled.json` naming the upstream
   project, version, URL and the conversion date, and `gspec db info` surfaces them
   (CC BY 4.0 conversions such as `cje_cpsv2` are allowed only with that attribution).
2. **License gate** (hard, independent of location): only public-domain or permissive
   content (PD, Apache-2.0, BSD, MIT, CC BY 4.0 with attribution), provenance-audited. GPL (Kaptive, SeqSero2) and
   non-commercial terms (CARD, VFDB) never ride the MIT distribution — moving files
   cannot fix this. An Apache-2.0 dataset may be bundled only with its NOTICE/
   attribution preserved, and a *conversion* of it must not imply endorsement by the
   upstream project.
3. **Size gate** (budget): the bundled-root total stays ≤ 30 MiB, mechanically enforced by
   `tests/test_bundled.py` (every `pip install gspec` re-downloads all bundles; PyPI caps
   one file at 100 MiB).

Growth tiers past the budget — split rather than inflate the ceiling:

- **≤ 30 MiB**: keep adding to `src/gspec/data/dbs/`. Atomic data-with-code versioning and
  zero packaging machinery.
- **30–100 MiB**: split a separate `gspec-data` wheel with its own version (the
  `spacy[lookups]` → `spacy-lookups-data` pattern), pulled via a `gspec[datasets]` extra;
  `bundled_databases()` grows a second discovery root.
- **> 100 MiB, or fast-moving upstreams**: fetch-on-demand only. `db fetch` is the
  freshness path for every bundled name anyway — snapshots are point-in-time, and each
  bundled upstream refresh would otherwise force a wheel release.

## 7. Testing strategy

- **Unit**: pure functions (coverage %, merge rules, header parsing) — no I/O beyond `tests/data`.
- **Golden files**: fixed tiny db + fixed contigs → expected TSV/JSON/MD committed; update the
  committed files deliberately and review diffs like code.
- **Parity harness**: `pixi run -e parity parity` (and `summary-parity`) runs real abricate
  (conda) and gspec over a small genome corpus and diffs the gene calls byte-for-byte (file,
  gene, %identity, %coverage). Because gspec no longer reads abricate `~~~` databases, the
  harness converts the abricate snapshots to temp `gspec/v1` databases and screens them with
  `gspec screen --compat abricate`. **It is a regression reference for the frozen table
  surface (`SPEC.md` §3–§6), not a release gate for new work** — new features need not check
  abricate and may diverge deliberately.
- **Docs**: `pixi run -e docs mkdocs build --strict` must be warning-free; `docs/*.md` and
  `docs/*.zh.md` stay in sync.
- Full suite + CI on Python 3.12; parity is opt-in via the `parity` pixi env. Offline tests stay
  fast.

## 8. Domain knowledge (frozen arithmetic in SPEC.md; current contracts in docs/)

- **Databases** are directories `<datadir>/<dbname>/` holding `gspec-manifest.json` plus
  `sequences` (with its BLAST index) or `composite.json`. Gene headers use the native
  `gspec/v1` codec whose `func` key carries a locked per-provider vocabulary
  (`docs/databases.md`); legacy `~~~` headers and manifest-less directories are not supported.
  abricate cannot read gspec-native databases.
- **Contig screening** = native normalize (`seqconvert.py`) → gseek `blastn` against one db →
  15-column rows → identity/coverage filter → **dedup identical `(contig, qstart, qend)`**
  (first row wins) → one TSV row per hit. The default path does not merge overlapping intervals;
  `--merge-fragments` is the explicit opt-in extension in `fragments.py`. By default gspec
  preserves product commas and enforces `--minid` on protein `blastx` hits; the radical
  abricate quirks (product comma stripping, protein `--minid` ignored, sidecars ignored, frozen
  arithmetic) live behind `gspec screen --compat abricate`. Default row arithmetic and the
  15-column shape remain frozen in `SPEC.md` §3–§5 — do not change them silently.
- **Cluster databases** are GBK/GFF-built locus panels screened by `minimap2 -x asm20` on
  assembly FASTA only. `--r1/--r2` and `--aligner minimap2` are usage errors against a cluster
  database: locus thresholds are assembly-calibrated, and read mapping to repeat-rich
  multi-kilobase loci needs a read preset, depth/MAPQ filtering, and truth-set calibration.
  gseek indexes locus targets in its own content-addressed cache; no `.mmi` is written into
  the database directory. See `docs/screen.md`.
- **Reads** use streaming `minimap2` PAF with breadth/depth presence rules — `docs/reads.md`.
- **Typing** is a second stage for gene databases and rides the screen for cluster databases;
  rules, schemes, and output live in `docs/typing.md` and `gspec.typing/2|3`.

## 9. Git & workflow

- Conventional Commits (`feat:`, `fix:`, `test:`, `docs:`, `refactor:`).
- Never commit unless the user explicitly asks. Never force-push.
- `PLAN.md` is the historical roadmap; update it when scope changes, not retroactively.
  `CHANGELOG.md` records user-visible changes.

## 10. For agents working in this repo

1. Read `SPEC.md` before touching `align/blast.py`, `report.py`, or `align/minimap2_run.py`;
   read the linked doc
   before changing any other public surface.
2. Public contract changes (JSON schema, exit codes, CLI flags) require a schema version bump and
   a `CHANGELOG.md` entry (plus `PLAN.md` when scope changes).
3. Do not add dependencies without checking this file's §2 first — the list is intentionally short.
4. Verification is part of the task: `pixi run lint && pixi run fmt-check && pixi run typecheck
   && pixi run test` before declaring done; doc changes also run the strict docs build.
5. **Custom databases built with `gspec db build` are not done until provenance is written into
   the manifest** (`license`, `note`, `source_urls`, `upstream_version`): `note` must carry the
   literature citation + source software/version + accessions + build date; `license` must state
   the upstream license as declared (`unspecified` when the source states none); and whenever the
   content derives from a publication/third-party tool without explicit redistribution rights,
   `note` must append the objection clause ("if any author or rights holder objects to the use or
   redistribution of this database, please contact indexofire@gmail.com and the content will be
   removed or adjusted promptly upon verification"). Verify with `gspec db info -d NAME`.
   Also write the `info.json` sidecar with a one-line `description` (vendor/references/caveats/usage
   as applicable) so `db list` stays brief while `db info` carries the detail.
   Full rule: `docs/custom-db.md` § "Provenance and license metadata".
