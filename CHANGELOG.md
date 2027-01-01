# Changelog

## [0.13.0] - 2027-01-01

### Added

- **Composite databases stream per genome.** `gspec screen -d <composite>` now runs each
  input through all composite stages in parallel workers and emits its fused TSV/CSV row as
  soon as that genome finishes (input order, `--output` flushes per row) instead of buffering
  every genome until the end; JSON remains one document. Output is byte-identical and
  throughput is preserved.
- **Merged Kaptive O+K databases.** New fetch-on-demand cluster providers `aba_ok`
  (A. baumannii), `kpn_ok` (K. pneumoniae species complex), and `kox_ok` (K. oxytoca
  species complex) combine the two Kaptive GenBank files per organism into one
  `kind: cluster` database: one `gspec db fetch -d NAME` and one `gspec screen --db NAME`
  yield every covered O/K locus in the JSON `loci` array (the TSV best locus shows the
  overall best). The remaining official per-locus Kaptive keyword (`ecoli_kps`) stays
  available for compatibility, while the redundant per-locus providers (`ab_o`/`ab_k`,
  `kpsc_o`/`kpsc_k`, `kosc_o`/`kosc_k`) are removed in favor of the merged databases.
  GPL-3.0 content is still downloaded on fetch, never bundled.
- **Typed merged Kaptive O+K panels (`kpn_ok`, `kox_ok`, `aba_ok`).** Each merged
  provider now generates a two-scheme `gspec.typing/2` document plus a Kaptive-style
  `cluster.json` profile at fetch time from the downloaded GenBank files (`o_group` /
  `k_group` for `kpn_ok`/`kox_ok`, `oc_group` / `k_group` for `aba_ok`). Schemes are
  scoped by the new optional `locus_prefix` field (`OL`/`OC`/`KL`), use one
  `cluster_match` rule per Kaptive type (same-type sibling loci share one rule via
  alternative key-gene groups; loci with literal `unknown` source types call the family
  `OUT`/`KUT` fallback with `locus_status: unknown_locus` and keep their locus name in
  `molecular_serotype`), and rank candidates with the new `alignment` component (matched reference bases × key-gene
  fraction, normalized to the family's longest locus) under 50/90 coverage/identity floors.
  Profiles set `min_gene_cov: 50`, `min_gene_id: 85`, `primary_secondary` coverage,
  fallback evidence, 50/90 typeable thresholds, and the new `secondary_alignments: 1000` /
  `secondary_ratio: 0.5` minimap2 tuning. Two compose schemes lead the output like
  `vpa_ok`: `serotype` (predicted phenotype pair, e.g. `O2α:K24`) and
  `molecular_serotype` (winning locus pair, e.g. `OL2α.1:KL24`, via the new
  `compose_source: "winner_locus"` scheme field), followed by the family call and evidence
  columns. Locus ids use the Kaptive source-note locus names, and GenBank records marked
  `Extra genes:` are no longer treated as candidate loci. `gspec screen` against any of
  the three renders `gspec.cluster/2` with independent family calls, evidence, and
  `typeable`/`untypeable` confidence; `ecoli_kps` stays untyped.
- **Dedicated `cje_penner` protocol guide.** Added a bilingual tutorial page
  (`docs/cje_penner.md` / `docs/cje_penner.zh.md`, linked from the composite and
  database guides) explaining why *C. jejuni* molecular Penner typing is designed as a
  composite (full CPS locus base, Poly 2015 amplicon sensitivity fallback, PCR bracket
  refinement), the meaning of each stage and `TIER`/`STAGE`, the nine PCR bracket rules,
  database contents/provenance, output interpretation, usage and limitations.
- **Typing scheme selection.** `gspec typing --scheme NAME` (`-s NAME`, repeatable) renders
  only the named schemes from a multi-scheme database (for example `eco_dec`:
  `gspec typing result.tsv --scheme risk_monitoring`). Every scheme is still evaluated
  internally so `compose` schemes resolve; output preserves declaration order, and an
  undeclared name exits 5 with the new `TYPING_UNKNOWN_SCHEME` error listing the available
  schemes. The MCP `typing` tool exposes the same selection as `schemes` (array of strings).
  `gspec db info -d NAME` now lists a database's typing scheme names (`SCHEME` rows /
  `SCHEMES` man-page row; additive `schemes` field in `gspec.dbinfo/1`).

### Changed

- **`gspec db outdated` uses a framed table on interactive terminals.** TTY output now
  renders a `rich` table with the same `SQUARE` box styling as `gspec db list` (columns
  Name, Fetched at, Age (days), Status); piped/redirected output and the MCP `db_outdated`
  tool keep the byte-stable TSV.
- **Output-format defaults: terminal/stdout TSV, `--output` suffix selects format, MCP JSON.**
  `gspec screen`, `gspec typing`, and `gspec summary` resolve the default by destination: an
  explicit `--format` always wins; otherwise stdout/terminal renders TSV, and with
  `--output PATH` the filename suffix selects `.tsv`/`.csv`/`.md` (case-insensitive), with
  `.json` or any unrecognized suffix writing the JSON document (the fallback default).
  `gspec summary` gains `--output`/`-o`; `gspec typing` and the MCP `typing` tool gain CSV
  output (`--format csv` / `format: "csv"` renders the nine-column comma spelling); MCP
  tools continue to default to JSON.
- **Piped `gspec screen | gspec typing` streams per file.** Multi-file non-compat screen
  TSV/CSV output now writes the `# gspec: file-end` comment after each completed non-empty
  file (single-file runs and `--compat abricate` never write it; table consumers skip
  `#`-prefixed lines). `gspec typing` parses piped stdin incrementally and emits each
  file's TSV result as soon as its boundary arrives instead of waiting for EOF; JSON and
  Markdown outputs remain single documents rendered at the end.

### Removed

- **`gspec db install` is removed.** Deprecated since 0.11.2, the low-level
  checksum-verified local-file copy command, its implementation, and the
  `CHECKSUM_MISMATCH` error code are gone; Click now rejects `install` as an unknown
  `db` subcommand. Use `gspec db fetch -d NAME` for provider databases and
  `gspec db build` for local FASTA/GBK inputs.

### Fixed

- **Backup directories no longer appear as installed databases.** Database discovery and
  `db outdated`/`db search` now ignore hidden transaction siblings and backup-looking
  directory names (`sen_sero.bak-20261202`, `foo.backup`). `gspec db list` and
  `db outdated` report only canonical database directories.
- **Fallback downloads for `megares`, `bacmet2`, and `victors`.** Each provider keeps its
  default upstream URL as the primary source and only switches to a GitHub repository
  fallback when the primary download fails (`DOWNLOAD_FAILED`); the manifest records the
  URLs actually used. MEGARes falls back from the stalled megab.org zip to the official
  MEG Lab GitHub raw `megares_drugs_database_v3.00.fasta` (same v3.00 drugs subset);
  BacMet2 falls back from the HTTP-403 `bacmet.biomedicine.gu.se` host to the 753-record
  2018 v2 snapshot mirrored at `ZhihaoXie/BacMet`; VICTORS falls back from the offline
  phidias.us nucleotide endpoints to upstream abricate's protein snapshot
  `tseemann/abricate/db/victors/sequences` (4,063 records, `dbtype prot`, blastx, CC BY
  4.0). All three `gspec db fetch` commands download and build successfully.
- **`spy_emm` fetch failed typing validation on upstream sequence aliases.** The CDC
  `emm.fna` now lists several old/new allele names (for example `EMM3.50` and
  `EMM248.0`) with byte-identical sequences, and the generic provider pipeline dropped
  the later name while the committed typing rules still referenced it
  (`TYPING_UNKNOWN_GENE`). Providers can now opt into `gene_sequence` dedupe so distinct
  gene aliases sharing a sequence survive (only exact `(gene, sequence)` repeats drop);
  `spy_emm` uses it, so `gspec db fetch -d spy_emm` installs all 2,113 emm alleles plus
  the `tuf` control and validates both typing schemes.
- **GenBank record terminators appended to the last ORIGIN line.** The real Kaptive
  *K. oxytoca* O-locus file ends its records with ``...atga//`` rather than a standalone
  ``//`` line; the parser now splits there instead of swallowing following records into
  one locus. Fetching ``kox_ok`` now yields all 101 loci (13 O + 88 K) with full-length
  O-locus sequences.

## [0.12.0] - 2026-12-26

### Changed

- **gseek is now the only alignment engine; the legacy engine and `GSPEC_ENGINE`
  switch are removed.** gseek (`>=0.10.6`) is a required runtime dependency, not an
  optional extra (`gspec[gseek]` remains a compatibility alias). Contig BLAST/blastx,
  reads minimap2, cluster minimap2 and the short-read aligners all run through gseek;
  gspec no longer builds `blastn`/`blastx`/`minimap2` argument lists, streams or parses
  their raw BLAST/PAF output itself, or supports `GSPEC_ENGINE=legacy|shadow`. The
  legacy-only parsers (`parse_blast_row`, `parse_paf_row`) and prebuilt cluster
  `.mmi` artifacts are removed; gseek manages its own index cache. Multi-file all-FASTA
  screens use `gseek.align_many` only with `--jobs > 1` and stream reports in input
  order. `--debug` now echoes native normalization and gseek parameter summaries instead
  of raw legacy command lines. External BLAST+, minimap2 and mash binaries remain
  required.
- **Default screening keeps gspec behavior; abricate quirks are opt-in.** `gspec screen`
  now keeps commas in `PRODUCT` and enforces `--minid` as a post-filter on protein
  (`blastx`) hits instead of silently ignoring it. The frozen abricate behavior lives
  behind the new `--compat abricate` (`-P`) option on `screen` (CLI and MCP `screen`
  tool): it restores comma stripping, the protein `--minid` ignore with its stderr note,
  and ignores gspec sidecars/extensions (`screen.json`, `floors.json`, `snp.json`,
  mash/subspecies/sketch annotations); it applies only to gene-database contig screens
  with `tsv`/`csv` output and rejects reads, cluster/composite databases,
  `--merge-fragments`, and json/md. The complex database outputs (reads, cluster,
  composite, JSON, Markdown) remain gspec-owned and are not constrained by abricate
  parity.

### Added

- **Chinese serovar names for `sen_sero`.** The bundled panel now embeds a
  gspec-curated English → Simplified Chinese display-name table
  (`scripts/salmonella/serovar_names_zh.tsv`; complete for all 1,534 named serovars
  and variants, with common names following Chinese lab usage and uncommon names
  transliterated) as `serovar_names_zh` in `serotype.json`; `gspec typing
  --serovar-lang zh` (alias `-l zh` / `--lang zh`) renders Chinese serovar names in
  TSV/JSON/Markdown, including runner-up/ambiguous calls, neighbour labels, and
  serovar names inside notes. Default output is byte-identical, non-enterica
  antigenic-formula labels stay formulas, and the `gspec.typing_result/1` schema is
  unchanged. MCP `typing` gains `serovar_lang`.
- **MCP depth/relative-depth and summary coverage arguments.** The `screen` and
  `screen_reads` tools now accept `min_depth`, `min_relative_depth`, and `relative_to`;
  `summary` accepts `coverage` alongside `identity`, matching the CLI. `--compat abricate`
  validation is shared across CLI/MCP/use-case callers and rejects `--no-mash` explicitly.
- **`gspec screen --compat abricate` input/output compatibility flag.** See the default
  behavior change above; the parity harness now converts abricate snapshots to native
  `gspec/v1` databases and screens them with this mode.

### Removed

- **Legacy abricate database compatibility is removed.** `~~~` sequence headers are no
  longer decoded (`decode_seqid` requires the `gspec|` prefix and raises
  `HEADER_MALFORMED` otherwise; `db build` accepts plain ids or `gspec|` headers and
  rejects `~~~` ids with `legacy_tilde_header`), and manifest-less database directories
  are ignored by discovery, `db list`, `db setup` and screening (a manifest is required
  for every installed database). `gspec.typing/1` flat documents are rejected as
  `TYPING_MALFORMED`; use `gspec.typing/2` or `/3` (every bundled and provider-built
  database already uses `/2`/`/3`). The bundled `lmo_sero` sequence headers were migrated
  to `gspec/v1` with byte-identical screen output.
- **Dead legacy error codes are removed from `gspec.error/1`.** The never-raised
  `COMPOSITE_NOT_FOUND`, `BLAST_FAILED`, `BLAST_PARSE_FAILED`, `INVALID_ENGINE`,
  `MINIMAP2_FAILED`, `MINIMAP2_INDEX_FAILED` and `PAF_PARSE_FAILED` enum members were
  leftovers from the removed engines and parsers; the error-code test now enforces
  that every registered code has a raise site.

### Fixed

- **`sen_sero` documentation covers all six *S. enterica* subspecies.** The
  `scripts/salmonella/README.md` scope and `docs/databases.*` now describe the
  panel as spanning *S. enterica* enterica and non-enterica subspecies: antigen
  genes carry the O:H1:H2 formula, the differential k-mer signature sidecar
  distinguishes the subspecies, and typing reports non-enterica calls as
  `NUMERAL O:H1:H2` from their own formula rows.
- **Third audit cleanup: typed I/O, cache correctness, and output/fidelity fixes.**
  Screen JSON inputs keep alignment-start and strand evidence; clustering rule scores
  preserve `best_hit.rank`; learned-linear rules validate duplicate/missing/unused feature
  weights; serotype documents validate control genes, O-subfactor pairs, discriminator
  favour O antigens, unknown suvar references and absent/versus contradictions; feature
  names with colons parse from the right edge. `db rename` carries cluster `kmers/`;
  rebuilds validate typing/floors/screen sidecars against rebuilt records; cluster builds
  validate and stage k-mer substrates before the manifest; provider finalize happens
  before the manifest under a live workdir; `refresh_bundled` uses the transaction lock;
  k-mer `.u64`/`snp.json`/subspecies sidecars return typed errors; k-mer reads route
  FASTQ only and honor `--format`, profile thresholds, depth/relative flags; positional
  FASTQ wildcards use a gene database's k-mer substrate; `reads/tsv` header widths match
  relative-depth mode; composite stages reject `allele_sketch`, validate `threads`/
  `jobs`, honor `--nopath`, preserve nested sketch-library paths, cover every sidecar in
  cache fingerprints, and write caches atomically; non-FASTA queries normalize once for
  sketch/SNP/subspecies/mash annotations; and `report/1` JSON params include active
  `allele_sketch`/`blast_task`/`blast_word_size`.
- **Bundled metadata and docs sync.** Corrected `sen_sero` provenance counts, added
  attribution to the converted bundles, refreshed stale docs/counts and added the Chinese
  composites page; removed dead bundled `eco_dec/records.jsonl` and `sen_sero/info.json`.
- **Local upstream conversions now produce discoverable databases.** The
  `scripts/salmonella/import_upstream.py` non-bundle path writes `records.jsonl` and a
  complete `gspec-manifest.json` (sha256, record count, upstream license and note) as well
  as the existing serotype sequences/sidecars, so locally imported SISTR/SeqSero2 databases
  are visible to discovery, `db list`, screening, rebuild and rename again.
- **Batch screening matches per-file semantics.** gspec batch inputs are normalized
  through `seqconvert` before `gseek.align_many`, and the protein `--minid` post-filter is
  shared between per-file and batch paths (with the abricate-compat ignore note).
- **Composite/bundled builds publish atomically with full sidecars.** Composite relative
  sidecars/libraries are validated before the destination is touched, staged through
  `staged_database`, and copy nested relative paths; bundled gene sidecars, sketch
  libraries and k-mer materialization are staged inside the build transaction, and bundled
  provenance (`license`/`note`) is stamped into the gene manifest.
- **Gene providers expose declared typing schemas.** `Provider.typing` is validated against
  fetched records, copied into `typing.json`, and recorded in the manifest; `nme_sero` and
  `spy_emm` now report their typing capability in `db list` and schema tag in `db info`.
- **Dependencies and release metadata synced.** `pyrodigal` is declared in the wheel,
  conda environment, bioconda recipe and AGENTS dependency list; pixi version, environment
  gspec floor, CITATION and SECURITY now track the current release, with a version-sync
  test.
- **Optimization batch.** Added freshness-stamped caches for manifests, bundled metadata,
  features, sketch libraries and screen defaults; cached `schema_json`; skipped redundant
  reindexing of freshly built databases in `db setup`; reused generated record counts and
  cached tool version lines; shared k-mer `set_fractions`; cached `parse_cs_steps`, gated
  k-mer scoring on typed rules, hoisted serotype formula tokens and phase sorting, and
  precomputed locus/gene maps for rules and composite stages; summary cells now sort only
  each row's present genes. Also tightened result-row/CSV formatting and reads/2 JSON
  construction.
- **Standalone `--min-depth` now emits `gspec.reads/2`.** A reads screen with only
  `--min-depth` (no identity/MAPQ or relative-depth threshold) previously rendered a
  `gspec.reads/1` document that could not represent the absolute depth floor; any active
  filter now selects `gspec.reads/2`, serializes `params.min_depth` independently, and
  shows it in Markdown frontmatter.
- **Second audit cleanup and correctness fixes.** Allele-sketch annotation now
  strips `__N` allele suffixes via the shared `split_gene` helper, so suffixed
  references receive their `sketch_pct`; `lib.sketch.SketchIndex` and `phase_assigner`
  caches invalidate on full file freshness stamps; `best_hit.rank` stays `None`
  (score-order fallback) when a reference length is absent; `parse_feature_name`
  rejects wrong-kind metrics at validation; overlapping similarity classes keep
  their union in neighbour candidate cuts; `db info` reports the actual serotype
  schema tag and renders `ATTRIBUTION`; composite gene stages pass `allele_sketch`
  and BLAST task params/cache keys, CSV output is RFC 4180 quoted, and a k-mer call
  clearing a configured sub-0.5 floor is `medium` instead of rejected `low`; reads
  screens route cluster databases carrying `kmer.json` through the cluster k-mer
  path; ANSI underline applies only to numeric lysogenic tokens; and `db outdated`
  reports the manifest file path in malformed-timestamp errors.
- **Legacy-sweep fixes.** `--compat abricate` now ignores a malformed
  `screen.json` instead of failing before the compatibility branch; `db build`
  rejects `--kmerdb` on gene builds and in-place rebuilds rather than silently
  ignoring it; cluster `db rename` preserves the full manifest provenance and
  `snp.json` now survives rebuild/rename; composite discovery ignores
  transaction leftovers and manifest-less directories; and
  `scripts/vp_typing_support.py` parses PAF locally instead of importing the
  removed `parse_paf_row` helper.
- **`db fetch` follows upstream anti-bot and filename changes.** VFDB's
  download host now serves its `WAF安全助手` proof-of-work challenge page
  (HTTP 200 `text/html`) instead of `VFDB_setA_nt.fas.gz`, which surfaced as
  `UNEXPECTED BadGzipFile`; `db fetch -d vfdb` now solves the page's MD5
  proof-of-work and retries with the issued session cookie, and reports a
  typed `DOWNLOAD_FAILED` if the challenge cannot be cleared. `db fetch -d
  vch_oagc` now renames NCBI `efetch.fcgi`'s GenBank response to a parser-
  visible `.gbk` before the cluster build, restoring all 190 OL loci plus the
  `ompW` control instead of leaving only the control locus and failing
  `TYPING_UNKNOWN_GENE`.

## [0.11.2] - 2026-12-06

### Added

- **`cje_penner`: a bundled three-layer *C. jejuni* Penner recipe
  (`cje_cpsv2` locus + `cje_cps` amplicon fallback + Poly 2015 PCR).** Unlike
  the two panels it screens, `cje_penner` is a `kind: composite` database: the
  wheel ships its `composite.json` and Poly 2015 primer sidecar, and
  `gspec db setup -d cje_penner` (or a first `gspec screen -d cje_penner`)
  materializes it together with the bundled `cje_cpsv2`/`cje_cps` panels. Its
  `locus` stage gives the conservative CjejuniTyper category, its `amplicon`
  stage fills an untypeable locus call as `TIER=AMP`/`STAGE=amplicon`, and its
  `pcr` stage refines a successful locus call with the Poly 2015 primer table
  (`HS4c (HS16/64*)`, `HS45c (HS32*)`, `HS15c (HS58*)`, `HS1c (HS44*)`,
  `HS5_31c (HS31*)`). The fallback is a sensitivity layer for fragmented/partial
  assemblies, not a replacement for the full-locus call; species identification
  stays upstream (`gside`) and `lpxA` is the panel's QC control, not a species
  gate. The recipe is assembly-only by design; FASTQ keeps the amplicon-level
  `cje_cps` path. `gspec db info -d cje_penner` carries the provenance, primer
  windows, expected calls and caveats; synthetic end-to-end tests materialize
  the bundle from the wheel and pin both the bracket and fallback calls.
- **`gspec schema composite_result` introspects `gspec.composite_result/1`.**
  Composite results were already emitted by `gspec screen -d <composite> -f json`,
  but the document was not in the schema registry, so agents could not validate
  it with the same `gspec schema` contract as every other JSON output.

### Deprecated

- **`gspec db install` is deprecated.** The command is a low-level
  checksum-verified byte copy, not a database builder: it knows nothing about
  the provider catalog or sequence content. Use `gspec db fetch -d NAME` for
  provider databases and `gspec db build` for local FASTA/GBK inputs. The
  command still works for now but Click marks it deprecated and emits a
  deprecation warning; it will be removed in a future release. The docs and
  `db --help` carry the same migration note.

### Fixed

- **Composite screening handles empty stages and non-default engines.** A sample
  with no hits (negative control, non-target genome, or a stage table with no
  rows at all) now falls through to `untypeable` instead of failing with
  `TYPING_NO_DATA`; a composite screened through `--r1/--r2` or
  `--aligner minimap2` now raises a clear `USAGE_ERROR` instead of trying to read
  a nonexistent `<composite>/sequences`.
- **CLI validation and error classification.** `typing --format` now advertises
  only the implemented `tsv|json|md` choices; `screen -o`/`typing -o` path
  failures are `FILE_IO_ERROR` (exit 5), not `UNEXPECTED`; `db rename` now
  supports composite databases; `db search` skips composites quietly instead of
  calling them incomplete; `db build` rejects `--bundle` without `--composite`
  and gene/cluster-only options with `--composite`; `screen` rejects explicitly
  supplied reads-only defaults and mash-prescreen flags in the wrong modes; an
  empty `--fofn` is a usage error; and `db info` rejects `--json` plus `--tsv`.
- **`cje_cps` provenance/docs.** The `lpxA` reference note now calls it the
  amplification/QC gate (not a species gate), the Pike 2013 DOI is corrected to
  `10.1371/journal.pone.0067375`, and the stale `37 records / 2026-10-27` docs
  now match the bundle (`42 records / 2026-10-29`).

- **`cje_cps` now calls HS31 and accepts the HS8 cross-band in HS32.** Poly et al.
  2015 Table 4 defines HS31 as `Mu_HS15` (325 bp) plus `Mu_HS5/31` (857 bp), and
  HS32 as `Mu_HS8` (342 bp) plus `Mu_HS45` (129 bp) plus `Mu_HS32` (420 bp). The
  bundled `penner_cps` scheme had no HS31 rule (the `HS5/31` rule matched only the
  HS5 pattern, `HS45` + `HS5/31`), and the HS32 rule excluded `HS8`, so a real
  HS32 carrier with the documented cross-band fell to `untypeable`. Both patterns
  are now represented; the new tests pin HS31, HS32 with and without HS8, and the
  HS1/HS44 bands.

## [0.11.1] - 2026-12-04

### Added

- **`gspec db setup --force/-F` re-materializes installed bundled databases from the
  wheel.** A code update never touches the datadir, so a bundled panel installed from an
  older wheel keeps its old content for ever — the practical case: `~/.local/share/gspec`
  still held a `sen_sero` from before the panel was renamed (`sen_sero_sistr`), so
  `gspec screen -d sen_sero` screened with the old panel while the new one sat beside it
  under the old name. `--force` rebuilds the installed directory from the wheel's own
  copy, staged beside it and swapped in; a bare `db setup --force` refreshes every
  installed bundle; a non-bundled name with `--force` is a `USAGE_ERROR` (providers keep
  `db fetch --force`). The `gspec.dbsetup/1` receipt gains `refreshed` (additive), and
  `db info` already shows `SNAPSHOT` (the wheel's date) beside `FETCHED_AT` (when the
  installed copy was built), so staleness is visible.
- **Short-read aligners for reads mode.** `GSPEC_READS_ALIGNER=bwa-mem2` | `bowtie2`
  screens reads with gseek's short-read backends instead of minimap2 (the default). Both
  are gseek-only — there is no legacy recipe — so they need `GSPEC_ENGINE=gseek`;
  `legacy` raises a typed `MISSING_DEPENDENCY` and an unknown value the new
  `INVALID_READS_ALIGNER`. SAM rows map onto the PAF boundary model (`nmatch = alen -
  NM`), so aggregation, the gspec.reads/2 filter and the output contract are unchanged;
  the cluster engine keeps minimap2 (it consumes `cs`). The gseek floor moves to
  `>=0.10.6`, the first release with these backends.

- **`1,4,[5],12:b:-` is named from its d-tartrate allele, and the allele is one base.**
  The WHO table gives that formula no serovar name (the H2 phase is absent in both
  organisms it describes); the `gntR`/STM3356 SNP splits it into *Paratyphi B* var.
  *Java* (`dt+`) and the classical typhoidal *Paratyphi B* (`dt-`). A new
  `variant_checks` block in `gspec.serotype/2` lets a biotype marker name a formula
  the table does not carry, consulted before the lookup; the `sen_sero` placeholder
  row and the undecidable `Schleissheim` twin (`4,12,27:b:-`) are gone, and the
  neighbour policy recognises a formula label (`I 1,4,[5],12:b:-`) as a candidate
  so an unread O group is still supplied.
- **`snp.json`: per-marker base calls.** A gene bundle may ship a sidecar naming, per
  marker, the 1-based position on its reference and the allele it stands for. The
  contig screen reads the genome base aligned at that column and rewrites the hit
  (match 100/100, mismatch 0/100, gapped or uncovered 0/0), so a biotype decided by
  one nucleotide is never diluted by identity over the rest of the probe.

### Fixed

- **The `sen_sero` `gntR` `dt-` probe was the `dt+` allele.** `GNT_R_DT_SNP` was
  one base off (`251` for `252`), and the alternate-base logic assumed G/A while the
  probe carries T at that position, so the "dt-" probe kept the `dt+` base and every
  strain read `dt+` (measured on a `dt-` RefSeq genome: `dt+` 100/100, `dt-` 0/100
  after the fix). The builder now refuses to emit a probe pair whose base is not
  the documented SNP.

### Changed

- **`9,12:l,v:1,5` is reported as Panama, not "Panama or Houston".** The two names
  share the formula and differ only by the lysogenic O:1 factor; local isolates were
  serologically confirmed as Panama, SeqSero2 renames Houston to Panama, and MLST
  (ST 48 in 110/117 RefSeq Panama and the single Houston genome), cgMLST and mash
  place the Houston genome inside the Panama clade. The `naming_priority` rule now
  reports Panama with Houston in `RUNNER_UP` and a note recommending O:1
  agglutination when the distinction matters. `6,7:c:1,5` keeps `report: all`.
- **`--jobs` screens in worker processes, and the two engines are equally fast.** The work
  is no longer subprocess-bound — about 60 % of a genome's screen is pure Python (the union
  fold, the locus assignment, the allele-sketch annotation, the subspecies scan) — so the
  thread pool serialized it on the GIL: `-j 3` gave 1.9x and `-j 6` no more. Each job is now
  a `spawn`ed process with its own interpreter and panel copy (about 250–350 MB); a typed
  error raised in a worker comes back as itself (`GspecError` is picklable). Measured on 48
  `sen_sero` genomes (megablast, allele sketch, mash): 42.5 s single-stream, 19.2 s `-j 3`,
  11.1 s `-j 6` (threads: 22.6 s and 25.1 s); the tables are byte-identical.
  `GSPEC_JOBS_WORKERS=threads` keeps the workers in one process. The gseek batch
  path used to annotate every genome one after another in the main thread once the whole
  batch had aligned, in chunks of 16 genomes that kept one worker's fold from overlapping
  the next worker's BLAST wait; it now runs one `align_many` per genome in a worker process
  with the annotations inside: 33.1 → 19.5 s at `-j 3`, 31.4 → 11.3 s at `-j 6`, within 3 %
  of legacy and byte-identical to it.
- **The screen costs less: `mash` pinned to one core, the subspecies scan stops once one
  subspecies leads.** mash's own thread pool busy-waits while it loads the library — one
  `mash dist` burned 1.1 s of CPU for 0.09 s of work on a 16-core machine, and `-p 1` did
  not limit it — so the call is now prefixed with `taskset -c` and a core the process may
  run on (0.09 s of CPU, the same wall time; unpinned where `taskset` is absent). The
  subspecies scan kept scanning until 1,500 signature k-mers had matched although a genome
  of the subspecies hits its own set alone: it stops once 200 have matched and one
  subspecies holds 90 % of them, and runs to 1,500 only on a genome of mixed signal.
  Measured on the 472-genome Newport set with `-j 3`: wall 266 → 206 s, CPU 969 → 433 s
  (the prescreen now costs no CPU to speak of). Calls unchanged on every genome: typing
  identical on the 472, the subspecies call identical on the 93 non-enterica and 60
  enterica labelled RefSeq genomes.
- **`Pullorum` is reported as `Gallinarum`.** The White-Kauffmann-Le Minor scheme
  lists Pullorum as a biovar of Gallinarum, not as a serovar of its own; the two
  rows of the WHO table are one antigenic formula (`D1:-:-`). A `naming_priority`
  rule (`Gallinarum` over `Pullorum`) now makes Gallinarum the only name, as for
  `Hindmarsh → Bovismorbificans`. On the saved 18,970-assembly corpus no
  `PHENOTYPE` changes on its account: the Gallinarum and Pullorum assemblies still
  read as `Enteritidis` (`9,12:g,m:-`), the documented failure.
- **A strain with H1 `z4,z23` and no phase 2 is `Corvallis` (`8,[20]:z4,z23:-`),
  no longer `Chailey` (`6,8:z4,z23:-`).** `C2-C3:z4,z23:-` is reached through the
  H2-may-be-missing rows of Corvallis (`8,20:z4,z23:z6`) and of Chailey
  (`6,8:z4,z23:e,n,z15`) alike, and the O call stops at the group, so the call
  fell to row order and named Chailey on 56 of the 18,970 assemblies (the 28
  labelled ones are all labelled Corvallis; SeqSero2 reads their O as 8). A naming
  rule now prefers Corvallis, with Chailey as `RUNNER_UP`. Naming rules gain an
  additive `scope` field (`any`, the default, or `h2_absent`): the new rule is
  scoped to the read without a phase 2, because an unscoped rule takes its twin's
  name wherever it comes up and would have renamed the 8 Chailey whose phase 2
  was read.
- **A genome in which neither the O antigen nor phase 1 was read is unnamed.** The
  only formula rows an absent phase 1 can reach are the non-motile ones
  (`D1:-:-`, Gallinarum and Pullorum), and a missing O group widens to every
  serogroup, so such a genome matched them on what was *not* read; the tie between
  the two names hid it. 43 assemblies of the corpus were affected: 42 read
  `ambiguous` between Gallinarum and Pullorum and now read unnamed at `low`
  confidence, 1 was named `Abortusequi` on a phase-2 read alone and is now unnamed
  too. `PHENOTYPE` stays `-` where it was `-`; the notes say why.

### Added

- **`sen_sero` gains a mash prescreen: the genome's nearest labelled reference genomes steer
  the serotype call.** `gspec screen` with a **sketch library** — `--mash-library`/`-L`, or a
  `mash.json` beside the installed database — runs `mash dist` of every genome against the
  library (`gspec.sketchdb/1`: a sketch file, a label table, k and the hash count) and appends
  one `mash__<label>` row per neighbour label to the 15-column table (`%IDENTITY` is mash's
  identity estimate, `COVERAGE` the shared hashes, the label rides in the gene id); `-N`
  skips it, `-K` caps the labels, a database may default the cap in `screen.json`
  (`contigs.mash_neighbours`). The typing step uses the rows when the panel declares
  `neighbours` rules — a new additive block of `gspec.serotype/2` (`candidates`,
  `max_distance`, `strong_distance`, `o_distance`; `scripts/salmonella/neighbour_rules.json`,
  `import_upstream.py --neighbour-rules`), and the bundled panel declares them. The rules only
  choose between the panel's own answers: the five nearest labels within mash distance 0.05 are
  the candidates, the panel is evaluated again cut down to the antigens their formulas name,
  and that call is taken when it names a forwarded serovar (or its twin) and the whole panel
  did not settle on a name — or named one the candidates contradict with the nearest candidate
  within 0.002; an O group no antigen gene read is supplied from candidates within 0.005 that
  all carry one group, the formula is looked up again, the call is capped at medium and says
  so. A genome that reads no phase 1 is never named from the neighbours alone. `gspec
  typing --format json` carries the neighbours on a serotype call (`neighbours`, additive;
  `gspec.typing_result/1`), the TSV carries them and the decisions in `NOTES`. Measured on
  12,530 RefSeq-labelled assemblies and the 4,169 fetched genomes whose label, SISTR and
  SeqSero2 agree, with each genome's own assembly left out of its neighbours: 199 and 194 more
  calls match the label (85.9 → 87.5 %, 88.2 → 92.9 %), no call that matched before fails to
  now, the unresolved RefSeq calls fall from 326 to 72 (ambiguous 297 → 43); the screen costs
  9 % more, the typing 11 %. `mash` (>=2.3,<3) is a new dependency (it was already the
  sketching tool of the curated library) of the conda recipe and `environment.yml`;
  a pip install without it fails a screen of a database that ships a library with
  `MISSING_DEPENDENCY`, naming the library and `-N`. The MCP `screen` tool takes
  the same controls — `mash_library`, `no_mash`, `mash_neighbours` (blastn only;
  additive to the tool's input schema). New error codes
  `SKETCHLIB_MALFORMED`, `SKETCHLIB_NOT_FOUND` (exit 4), `MASH_MALFORMED`, `MASH_FAILED`
  (exit 5).
- **The `sen_sero` sketch library rides the wheel.** The bundle ships the 3,405-genome mash
  library the prescreen takes its neighbours from, gzipped beside the panel: min-hash sketches
  of near-identical genomes share their smallest hashes, so the 27 MiB sketch is 2.7 MiB
  packed and the bundled root stays at 26.4 MiB of the 30 MiB budget. `bundled.json` declares
  it (`sketch_library`), the library's own `mash.json` carries its provenance
  (`license`, `note`, `attribution`: INSDC assemblies and the laboratory's own reference
  cultures, hashes and no sequence), and `scripts/salmonella/sketch_library.py` packs it
  reproducibly from the selection pipeline's output. A fresh install needs no library of its
  own: materializing `sen_sero` (`db setup`, or the first `gspec screen -d sen_sero`) unpacks
  the sketch and the label table into `<datadir>/sen_sero/mash/` and writes a `mash.json`
  with paths relative to the database, so the datadir can be copied; `db build` (re-projection)
  and `db rename` carry the library along with the document. A `mash.json` of your own beside
  the database, or `--mash-library`, still replaces it.
- **Composite databases gain a `mash` stage: the sketch library as a pipeline stage.** A
  `kind: "mash"` stage reads a sketch library (`gspec.sketchdb/1`) instead of screening a
  database — one `mash dist` per genome, no alignment — and the nearest label joins the
  cascade like any other stage's call: within `max_distance` (default 0.05) it is the call,
  `high` within `strong_distance` (0.002) and `medium` beyond; a second label within `margin`
  (0.002) makes it a tie (`A or B`, confidence `low`, never accepted, so the next stage
  decides); beyond `max_distance`, or sharing fewer hashes than `min_shared` (0.5), the label
  is evidence only. The library is the stage's `library` (a path relative to the document,
  copied beside it on install, or absolute) or the one its `db` database declares beside
  itself. `EVIDENCE` renders `near=Typhimurium(0.9990)`. A gene stage's cached screen table
  now records whether its database prescreens, so a table cached before a `mash.json` was
  added is not reused. The stage fields are additive to `gspec.composite/1`
  (`library`, `max_distance`, `strong_distance`, `margin`, `min_shared`) and the result's
  stage block (`library`) — no schema bump, as for `antigenic_formula`.
- **`sen_sero` keeps the formula rows it could not call, and gains 13 serovars of the
  White-Kauffmann-Le Minor scheme (9th edition, 2007).** Two changes to the bundled panel's
  formula table (2,541 → 2,781 rows). *Kept rows:* the conversion used to drop every row
  whose antigen has no reference sequence in SISTR's antigen FASTAs — 227 rows, 220 serovars
  (Uccle, Buckeye, Dortmund, Oakland, Aarhus, …: the O:54 and O:48 groups, phase 1
  `z44`/`z60`/`z91`, phase 2 `1,2,5`/`1,6,7`/`z64`) — so the names vanished from the panel
  and from everything that reads names from it. They are kept now and marked `unreachable`,
  a new optional field of a formula row (the families concerned, in family order). No genome
  can resolve such a token, so the row is never a candidate; the document refuses a mark that
  is not true. `import_upstream.py` marks instead of dropping, and the new
  `scripts/salmonella/complete_formulas.py` brings an already-converted panel up to date in
  place (the bundled one carries edits made after its conversion, which a fresh import would
  lose). *Added rows:* SISTR's WHO-2007 table lacks 13 subsp. enterica serovars of the scheme
  — Amberg, Aminatu, Bahrenfeld, Chichiri, Lindern, Madelia, Martonos, Masembe, Midway,
  Moussoro, Oxford, Schleissheim, Soahanina — now added as gspec-curated rows
  (`scripts/salmonella/wkl9_2007_supplement.tsv`, `import_upstream.py --supplement`) after the
  upstream rows. Ten are twins of an upstream serovar (the same H phases, O factors differing
  within serogroup H or E1: Midway beside Florida, Bahrenfeld beside Onderstepoort), which
  the panel keys by serogroup letter and cannot tell apart: the upstream serovar stays the
  call and the twin rides in RUNNER_UP. Aminatu, Masembe and Oxford have a formula of their
  own. Measured on the saved screen tables (18,970 RefSeq assemblies and the 5,969 fetched
  for the rare serovars): `PHENOTYPE` changes on 2 RefSeq assemblies — `3,10:a:1,7` is
  Oxford (was "serovar not in the formula table"), and one assembly whose phase 1 ties
  between `a` and `l,v` at identical evidence is ambiguous (Give, Oxford) instead of Give;
  44 and 151 assemblies of the ten twin formulas go from `high` to `medium` confidence with
  the twin as RUNNER_UP, the shared-row rule as before; no other `PHENOTYPE` or `FORMULA`
  changes.
- **`sen_sero` reaches 69 more formula rows through four widening classes, for antigens
  whose reference is a declared antigen's sequence under another name.** The 227 rows marked
  `unreachable` named 16 antigens; every public source was searched for a reference of each
  and every candidate was measured on the 24,939-genome corpus before it was allowed in.
  Four antigens turned out to be labels of sequences the panel already carries, and are now
  similarity classes (`scripts/salmonella/cross_labels.json`, each pair with its evidence):
  the O:48 group, `Y` in SISTR's FASTAs and `Y1` on 66 of the 67 O:48 rows of its table
  (SISTR's own antigen-gene step cannot name an O:48 enterica serovar either); phase 2
  `1,6,7` of Oakland, whose `fljB` in eight Oakland assemblies is identical to the declared
  `1,6` reference HM142055.1; phase 2 `z67` of Franken and California, identical (GenBank
  AY353354) to the declared `z6` reference; and phase 2 `1,2,5` of Dortmund and Melaka, a
  `1,2` flagellin that three Dortmund assemblies and a Detmold assembly share. A genome that
  reads the declared antigen reaches these rows only when no row matches exactly. Measured on
  the corpus: 15 assemblies change, each from "serovar not in the formula table" to its label
  (Djakarta, 9 Oakland, Isaszeg, Toucra, 3 Dortmund); nothing else moves. 158 rows (152
  serovars) stay marked. Reference sequences *were* found for phase 1 `z44` and `z91` and
  phase 2 `1,2,5`, but as references they took calls from Paratyphi B, Poona, Texas, Memphis,
  Claibornei, Detmold, Okerara and the monophasic variant of Typhimurium — each sits inside the
  allelic diversity of `k`, `z`, `b` or `1,2` — so they are not in the panel; O:54 is not a
  `wzx`/`wzy` antigen (the scheme's reference strain carries a group-B `rfb` cluster; the
  factor is plasmid-determined in 8 of its 14 serovars). The findings, the measurements and
  the acceptance rule for a curated reference are in `scripts/salmonella/README.md`.
  `import_upstream.py --antigen-references` adds a curated reference with its provenance
  (`scripts/salmonella/antigen_references.json`, a `gspec.antigen_references/1` document), and
  the new `scripts/salmonella/add_antigen_references.py` applies references and classes to the
  bundled panel in place.
- **`1,4,[5],12:i:-` is named `Typhimurium monophasic variant`.** SISTR's
  WHO-2007 table carries the formula as its own serovar name, so the panel
  reported every such genome as a bare formula — on 18,970 RefSeq assemblies
  the single most common call after the major serovars (1,710 genomes, 9.0 %;
  RefSeq labels 418 of them `Typhimurium` and 450 by the formula itself, SISTR
  says `Typhimurium`, SeqSero2 prints the bare formula). `import_upstream.py`
  renames the label through `SEROVAR_RENAMES` everywhere the panel keys on it —
  the formula row, the `oafA` special check, `naming_priority`, `serovar_o` —
  and the bundled `serotype.json` carries the same rename. Re-typing the saved
  corpus tables changed exactly those calls and no `FORMULA` or `CONFIDENCE`.
  Downstream consumers that match on the literal `I 1,4,[5],12:i:-` must switch
  to the new name (the `FORMULA` column is unchanged).
- **`1,4,[5],12:r:-` stays a formula and carries its literature name as a note.**
  The WHO table lists the formula without a serovar name, so the call is the
  formula (`I 1,4,[5],12:r:-`); strains of this formula are described in the
  literature as the monophasic variant of Heidelberg — their `fljB`–`fljA`
  region is replaced by plasmid DNA (Li et al. 2021, *Front. Microbiol.*
  12:777817). `special_checks` may now omit `markers`: such a check annotates
  its serovar whenever that row is the call, with nothing to test. A marker-less
  check must name a formula row and leave `when`/`versus` unset. `PHENOTYPE`,
  `FORMULA` and `CONFIDENCE` do not change; only `NOTES` grows for this call.
- **A panel chooses its BLAST search: `blast_task` and `blast_word_size` in
  `screen.json`.** `contigs.blast_task` (`blastn`, the SPEC.md §3 default;
  `megablast`; `dc-megablast`) and `contigs.blast_word_size` reach the blastn
  argv; omitted keys leave the invocation byte-identical. The gseek engine
  issues the parity invocation only and refuses the pair with
  `BLAST_OPTION_UNSUPPORTED` (exit 2) instead of screening with another task.
  With `blastn`, word size 15 returned the same rows as the default 11 on all
  472 genomes of the `sen_sero` corpus at 1.7× the speed.
- **`gspec typing` carries the antigenic formula.** A serotype call gains an
  additive `antigenic_formula` field (e.g. `9,12:l,v:1,7`) and the TSV/MD
  projection a `FORMULA` column after `PHENOTYPE` (`-` on every other scheme).
  The O antigen is numeric where the Kauffmann-White table pins one — `D1` →
  `9,12`, `A` → `2,12` — and keeps the group letter where several numeric
  formulas share it (`B` is 4,5,12 / 4,12 / 4,27; `C2-C3` is 6,8 / 8,20 / 8 /
  6,8,20). `PHENOTYPE` keeps the bare serovar name for *S.* enterica subsp.
  enterica (the SISTR/SeqSero2 convention) and the Kauffmann-White
  formula/numeral for the other subspecies; the formal name is
  `Salmonella enterica subsp. enterica serovar <PHENOTYPE>`.
- **The `SCHEME` column is documented as the scheme name, not the database.**
  One row per (FILE, scheme) because a database may declare several (`eco_dec`
  declares `gb4789_6` and `risk_monitoring`); the database is the JSON `db`
  field and the screen table's `DATABASE` column.

### Fixed

- **The gseek engine screens with the panel's BLAST search and culls only where the
  coverage model says so.** The per-file bridge refused `blast_task: megablast` (and a word
  size) with `BLAST_OPTION_UNSUPPORTED`, and the batch bridge — the one `gspec screen`
  uses — silently ran plain `blastn` with `-culling_limit 1`: a panel calibrated on
  megablast was screened another way, every allele-level hit was culled to one per query
  range, and a `coverage: union` panel lost every block of a split locus (sen_sero: 18
  rows against 1,050; the same serovar at a different confidence). Both bridges now take
  `task`, `word_size` and the culling limit from one function the legacy argv reads too
  (`hsp_flags`), so `GSPEC_ENGINE=gseek` and `legacy` return byte-identical tables on
  sen_sero (megablast, union). The error code `BLAST_OPTION_UNSUPPORTED` has no raise site
  left and is gone from the registry.
- **`gspec db build NAME` and `gspec db rename` keep a gene database's k-mer substrate.**
  The in-place rebuild (`db build NAME` without an input, the curation path) carried a
  fixed list of sidecars across and `kmer.json`, the materialized `kmers/` sets and
  `subspecies_kmers.json` were not on it, so a database that ships a k-mer substrate — the
  bundled `sen_sero` does; the sets are what the allele-sketch tie-break reads — silently
  lost it on the first curation rebuild or rename. The rebuild now carries the document
  across, re-points its set ids at the new name on a rename, re-materializes the sets against
  the rebuilt `sequences` (so a record the curation added gets its full set), and fails with
  `KMERDB_UNKNOWN_LOCUS` instead of dropping a substrate whose document no longer matches
  the records.
- **A reference's union sums only the blocks on the gene it lies on.** Under
  `coverage: "union"` every flagellin reference matched *both* flagellin genes over
  their conserved ends, so a reference's union could splice a piece of `fliC` and a
  piece of `fljB` into one hit — measured on a Typhimurium genome, an `i` reference
  read 100 % coverage at 99.29 % identity from two pieces of each gene — and in the
  frozen table a cross-reaction and a gene the assembly broke then look alike. For a
  panel whose typing document declares both phase families the screen now assigns every
  block to the gene it lies on before anything is summed, per stretch of DNA
  (`gspec.align.loci`): each phase's best reference on a genomic segment is the one
  that explains the most of it, and the segment belongs to the phase that explains
  more; within a tie, identity (three or more mismatches apart), then an antigen that
  occurs in that phase only, then a one-mismatch difference. Two rules are read from
  the formula table rather than chosen: an antigen may only be named in a phase it
  occurs in — SISTR's `fljB` pool holds 46 references labelled `l,v`, `l,z13` or
  `l,z28`, which no serovar has in phase 2, so they take no part — and each phase has
  one gene, so a phase without one takes the segment nobody could claim. An end piece
  both phases match equally is kept for both. With the typing engine unchanged this
  moves four calls on a 1,124-genome corpus, all for the better: two genomes whose
  `fliC` is not assembled lose a phase-1 antigen the `fljB` gene had been made to vouch
  for (one of them now matches SISTR's antigen formula), and two gain `high`
  confidence.
- **A gene broken at a contig end is kept in one piece, and a paralog's conserved
  block is left out of a gene's union.** Two blocks of one reference that overlap by
  more than a third of the shorter span are alternate placements and only the better
  one counts — including, until now, the two sides of a gene split at a contig end,
  where the next contig begins inside the overlap. Which side survived depended on the
  visit order of near-identical references: on four Paratyphi A genomes the `wzx`
  blocks were 100 % identical to the A references and 99 % to D1/D2, so the A
  references stopped at 84.45 % coverage while D2 reached 100 %, and the strains typed
  `Detmold` (`9,46:a:1,5`). The two sides of a contig junction — the block that reaches
  its contig's end (within 10 bases) and the block that begins the next contig inside
  that overlap, within 5 identity points of each other, in either orientation — are now
  kept together. Blocks that overlap less are added as pieces of one gene, and a piece
  is recognised by its place, not its identity: the pieces of one gene do not agree
  (the 5′ 289 bp of a split `fljB` was 96.19 % identical to one `1,2` reference and
  99.50 % to the rest of the same gene; a rule that dropped such pieces typed twelve
  Typhimurium genomes Lagos). A block that reaches a contig end, or continues the
  anchor on its own contig, is kept whatever its identity; one that reaches no contig
  end is kept only within the 5-point identity margin the alternate placements already
  use, which leaves out the conserved part of a paralog (a 428 bp block at 85.6 % from
  the middle of another contig had turned `fljB` `1,2` pieces at 99.9–100 % into a
  95.7 %-identical union). The four Paratyphi A genomes type Paratyphi A; the other
  change the fold makes on the 1,124-genome corpus is an Enteritidis `low` → `medium`.
- **A partial hit is a cross-reaction until it leads the whole hits of its family by
  a real margin.** A hit below the coverage floor kept the identity-only rank
  whenever its family held no whole hit, and beside one when it led it by a single
  point — and `megablast` hands a cross-reaction exactly that shape: the conserved
  part of a sibling reference at 97–99 % identity over half of it. Of the antigens
  the engine named on a partial hit (18,970 RefSeq assemblies, scored by their
  labels), those at 95–99.5 % identity were wrong in 42 of 55 cases and those at
  99.5 % or more right or a class mate in 90 of 94; a partial under that bar which
  led a whole hit by 1–3.5 points was right in none of 17 cases, by 5 points or more
  in 2 of 2. The identity-only rank now asks 99.5 % identity of a partial with nothing
  whole beside it (`PARTIAL_RANK_IDENTITY`) and, beside a whole hit, a lead of the
  existing full point for a near-perfect partial or of five points otherwise
  (`PARTIAL_LEAD_IDENTITY`). A `fljB` `1,7` hit at 97.72 % over 46 % beside `1,2`
  cross-reactions at 94.63 % over 74 % no longer names a second phase on a monophasic
  genome. The bar is deliberately *not* applied beside a whole hit: tried there, `i`
  over 49–59 % at 99.5–99.9 % beside `r` covered 95–100 % turned a Heidelberg and two
  Infantis genomes into Typhimurium and Oritamerin, and an E1 `wzx` over 46 % at
  99.72 % beside C2-C3 covered end to end at 99.70 % turned a Bovismorbificans into
  Ughelli, while rescuing no call.
- **A whole gene owns its locus over a half-covered hit of the other phase family.**
  Ownership was a tier test on identity alone, and the conserved end of a flagellin
  gene cross-reacts with the other phase pool at 98 % and more: inside a tier both
  families owned the locus and the ranker kept the cross-reaction. On eight Paratyphi
  B var. Java genomes `fljB` `l,v` hit 98.23 % over 52.63 % entirely inside the
  intact `fliC` `b`, and the genomes typed Wien (`1,4,12,[27]:b:l,v`); the antigen
  tools find no phase-2 gene. Inside a tier a whole gene now wins the locus unless
  the partial hit is a full point more identical — the assembly's own break in its
  family's gene.
- **The O family's length tie-break ranks whole hits only.** Within a margin tie a
  longer `wzx`/`wzy` reference beat a shorter cross-reacting paralog — also when the
  longer one was a truncated hit, whose reference length says nothing about the gene
  on the contig. On two Rissen genomes the `wzx` gene ended its contig at 55.6 %:
  the C1 references were 100 % identical over 55.57 % and the F reference 99.50 %
  over 52.46 %, and the F reference being the longer named serogroup F (`11:f,g:-`
  for a `6,7:f,g:-` strain). Both now type Rissen.
- **An antigen is evidenced by its best-observed hit among equal scores.** With
  several references of one antigen scoring the same, the first in gene order became
  the antigen's recorded hit — and the identity rank scores a 78 %-covered gene
  exactly like a 96 %-covered one. On a Typhimurium genome a `1,2` reference at
  100 % over 78 % came first, the complete-hit guard read the antigen as a
  half-observed gene and demoted it to 0.78, and a `1,5` cross-reaction at 99.18 %
  over 95.92 % named the phase (`1,4,[5],12:i:1,5`, Lagos). The hit that shows the
  most of the reference now leads whatever order the references come in.
- **A hit unioned across contigs gets a locus of its own on a contig that holds
  none.** The typing engine keeps one physical flagellin gene out of both phase
  families by giving each hit a locus on every contig it lies on. Loci were created
  by single-contig hits only; when the fold puts a four-piece `fljB` back together
  every `1,2` hit is a four-contig union, and such a union found a locus only on a
  288 bp piece an `i` reference also matched — lost that one contest and, registered
  nowhere else, was deleted whole (measured on a Typhimurium genome, which typed
  Tsevie on an `e,n,z15` cross-reaction). A listed contig that holds no locus now
  becomes one; with the rules above, the eight local Java genomes type
  `I 1,4,[5],12:b:-` at `high` confidence.
- **An antigen is the best of the hits that survive the ranking guards, not only the hit
  that scored highest before them.** A near-identical cut hit is ranked by the identity it
  shows, so it is often its antigen's top-scoring reference; when the guards then demoted
  it — for explaining less of its reference than the candidate that explains most — the
  antigen's whole hits went with it. On a RefSeq Heidelberg genome `1,2` had a reference
  100.00 % identical over 93.29 % and two 99.94 % identical over 100 %: recorded by the
  first and demoted beside `1,2,7` covered end to end at 99.88 %, it scored 0.9329, the
  phase read `1,2,7`, which is no serovar's formula, and the genome was left unresolved.
  The guards now judge every hit and the antigen keeps its best survivor. The candidate
  they measure against is likewise the most identical of the family's widest hits rather
  than the single widest one: on the Bristol reference strain a `1,2` cross-reaction
  covered 98.25 % at 96.49 % identity, 0.03 points more than the true `1,7` at 99.57 %,
  which let a reference matching the conserved middle at 98.96 % over 74.70 % keep the
  identity rank and turned a `high` call into a near-tie. On 18,970 RefSeq assemblies 24
  calls move: 19 lose a near-tie that was the same artefact and rise from `medium` to
  `high`, two fall from `high` to `medium` on the identity × coverage of their widest hit
  (98.69 % over 86.54 %), and three change name — the Heidelberg genome resolves, a phase
  2 covered 99.54 % at 99.68 % is read `e,n,z15` over a `1,7` trimmed to 84.02 % at
  99.79 %, and a genome whose phase-1 gene is whole but 93.96 % identical to its nearest
  reference names that antigen at `medium` where seven serovars were listed. The 124
  reference-culture genomes and the 1,124-genome local corpus keep every call.
- Measured on `sen_sero`'s reference-culture set (124 genomes typed; ATCC, NCTC and
  SGSC strains, 55 serovars), scored antigen by antigen against the formula of the
  serovar each assembly is labelled with, none of the engine rules above changes a
  call: 95 genomes have every antigen right, 86 carry the labelled name and 3 a name
  sharing its formula. The labels are NCBI BioSample text and not every assembly is the
  culture it is filed under, so this is a stability check, not an accuracy. On a
  1,124-genome local corpus with lab records 13 genomes newly carry the recorded
  serovar and none loses it (eight Java genomes `Wien` → `I 1,4,[5],12:b:-`, two
  Rissen genomes resolve to Rissen, four `Detmold` → Paratyphi A, a Typhimurium
  `Farsta` → Typhimurium). RefSeq labels are submitter assertions, so the
  18,970-assembly corpus supplied the distributions the rules rest on, not a score.
- **A cross-reaction trimmed to the conserved core no longer outranks the true
  allele.** `megablast` returns a different alignment shape: a cross-reactive
  reference comes back at 99–100 % identity over the conserved 56–78 % of its
  sequence instead of ~95 % over 80 %+ after `blastn` extends it through the
  mismatches. Two guards make the ranker shape-independent. A *complete* hit
  that explains less of its reference keeps the identity-only rank only when it
  is meaningfully more identical than the most completely aligned candidate,
  and only when the coverage gap is real (`PARTIAL_COVERAGE_GAP`, 5 pp —
  assembly ends move coverage by hundredths, and a gap-less version promoted
  `1,2,7` over a true `1,2` on 0.06 pp). The partial-evidence margin becomes a
  full point (`PARTIAL_IDENTITY_MARGIN` 0.5 → 1.0: `i` 99.49 % over 56 %
  against a complete `r` at 98.92 % over 100 % is 0.57 pp more identical).
  On the 472 NCBI genomes of the `sen_sero` corpus the two guards leave
  `blastn` typing identical (472/472 formulas); under `megablast` they take
  agreement with `blastn` from 461 to 471 of 472 formulas (the one difference
  is `megablast` naming Newport where `blastn` says Djelfa), agreement with the
  NCBI label from 428 to 436 (`blastn`: 435), with SISTR from 448 to 457
  (`blastn`: 456) and with SeqSero2 from 397 to 406 (`blastn`: 405). On the 18,970
  RefSeq Salmonella assemblies of a second corpus (12,530 with a serovar label)
  `megablast` and `blastn` agree with the label on 10,475 and 10,481 genomes
  (83.6 % each), with identical formulas on 18,810 (99.2 %); of the 160 that
  differ, `megablast` is right on 27 labelled genomes and `blastn` on 33. The
  same batch took 37 min under `megablast` and 91 min under `blastn` (eight
  processes × two threads).
  The *screen table* is not equivalent — cross-reactive rows differ on most
  genomes — so a panel should switch task only for its typing, which is what
  `sen_sero` now does: its `screen.json` sets `blast_task: megablast`. A
  single-genome screen at `-t 1` halves (3.9 s → 1.8 s) and a serial batch
  drops from 2.4 to 0.75 s per genome; a `-j 16` batch gains little, being
  bound by the GIL-serialized Python. An installed `sen_sero` picks the new
  sidecar up when it is materialized again (remove the database directory,
  then `gspec db setup --db sen_sero`).
- **A flagellin locus that one phase matches near-identically is that phase's
  gene; the other phase's hits there are cross-reactions and yield.** The
  conserved flagellin middle makes every `fljB` gene score in the `fliC` pool
  at 93–97 %, and three separate leaks let those cross-reactions be named.
  (1) Union coverage ranked a reference's alternative placements by raw length ×
  identity, so a full-length 82 % paralog block (1,461 × 82.1) discarded the
  allele's own 74 %-covered 99.9 % site (1,121 × 99.9); placements are now
  identity-first beyond a 5 pp margin. (2) A hit unioned across contigs was
  keyed on the comma-joined contig names — a locus of its own outside every
  contest — so a reference spliced from the `fljB` gene and the 5' piece of a
  split `fliC` reported 100 % coverage and outranked the real allele; it now
  joins every locus it has a block on, and is kept wherever its family did not
  yield. (3) A locus settled by neither the ends signal nor the score rule is
  decided by ownership: one family at ≥ 98 % identity against the other below
  it. On 472 NCBI genomes 29 calls change and none regresses (406 → 435,
  86.0 % → 92.2 % agreement; `low` confidence 35 → 6): twenty Newport genomes
  typed `6,8:z39:1,2` or `6,8:e,n,x:1,2` — serovars the formula table does not
  have — and now type `Newport 6,8,_20_:e,h:1,2`.
- **Every near-identical hit short of end-to-end coverage ranks by the identity
  it shows.** The truncated-assembly rule applied only below 90 % coverage; on
  the same 472 genomes the true allele sat split across contigs at 90.2 %,
  95.8 % and 98.2 %, and a 95 %-identical full-length cross-reaction outranked
  all three by identity × coverage (the line is now full coverage — no smaller
  one holds). `perfect` is likewise decided by 100 % identity **and** 100 %
  coverage rather than by the rank. Three genomes regain their serovar
  (two Bovismorbificans from `-`, one Newport from `Ferruch`).
- **Performance: `--jobs` screens are parallel again, and the subspecies scan
  costs a fraction of a second.** A thread pool's first genome missed the
  allele-sketch cache in every worker and each built its own copy
  (GIL-serialized); the index is now built once under a lock and carries its
  scoring masks, so 20 genomes at `-j 16` take 36 s instead of 2 min 56 s with
  byte-identical output. The subspecies k-mer scan filters the genome's k-mers
  through the 60 K-signature union with longest contigs first and an early stop
  (6.5 s → 0.3 s per genome; a batch no longer re-parses the signature file per
  genome), and the anchored-sketch score is computed over per-family bitmasks
  (1.75 s → 0.14 s). The synthetic `subspecies_*` row's `%COVERAGE` now reports
  the match share — the fraction of matched signature k-mers owned by the
  called subspecies (94.73 on a typical *enterica* genome) — instead of the
  recovery fraction, which the early stop truncates to a lower bound; the call
  itself is unchanged.

- **H1/H2 phase assignment reaches table-only workflows.** `gspec typing`
  re-derives the `phase_pct` head/tail affinity from the genome and the panel's
  allele sketches when a 15-column screen table cannot carry it
  (`typing/phase.py`; the screen's JSON document already did), so the engine's
  phase guard has the same evidence on a table as on a screen document. Only a
  contested locus — hits of both phase families on one stretch of a contig — is
  worth the genome: a table gspec's own screen produced has none (every block is
  assigned to its gene before the table is written), so typing one stays as fast
  as before (300 genomes, 2.6 s; annotating every H hit instead took 80 s and
  changed no call). A genome that is not there, or a family without allele
  sketches, leaves the calls unannotated and the guard falls back as before. (The
  branch this comes from
  also tiered the block picker and settled different-antigen loci by the ends
  signal alone; by the time it was merged the engine ranked blocks by identity
  and settled such a locus by ownership — see "A reference's union sums only the
  blocks on the gene it lies on" and "A flagellin locus that one phase matches
  near-identically is that phase's gene" — so those two parts did not land.)
- **The antigenic formula uses the serovar's own WHO O when the evidence pins one
  serovar.** `B:l,v:e,n,z15` is Brandenburg alone → `4,[5],12:l,v:e,n,z15`;
  `B:d:1,2` is Stanley alone → `1,4,[5],12,[27]:d:1,2` (the table's brackets are
  kept). An ambiguous key (Litchfield/Pakistan: `6,8` vs `8`), or a name chosen by
  `naming_priority` between twins whose O rows differ (Hindmarsh `8,20` vs
  Bovismorbificans `6,8,20`; Goldcoast `6,8` vs Brikama `8,20`), keeps the
  serogroup letter — backfilling one twin's O would be a guess. `oafA` presence is
  a note (“O:5 may be positive”), never a rewrite of the `[5]` bracket. The panel
  gains a `serovar_o` map (2,659 WHO rows) written by the importer.
- **A truncated but near-perfect antigen is ranked by the identity it shows, and
  a cross-reactive partial can no longer outrank the true full-length allele.**
  Two published Bovismorbificans genomes whose `fliC` and `fljB` genes sit
  across contig boundaries (`GCF_001083855.1`, `GCF_001123425.1`) came back as
  `C2-C3:-:e,n,z15` and `Aba C2-C3:i:e,n,z15`. The true `r` and `1,5` alleles
  are 99.3–100 % identical over 68–79 % of the locus; cross-reactive `i` and
  `e,n,z15` references align only the conserved ends (51–58 % coverage) at
  97–99 % identity and won the old identity-only partial rank (0.97–0.99 against
  the true 0.77–0.79). Hits below 90 % coverage at 98 %+ identity now rank by
  identity (an assembly break, not a weak match), and a partial hit is demoted
  to identity × coverage unless it is at least 0.5 pp more identical than the
  best full-length hit. Both genomes now type `C2-C3:r:1,5`.
- **Union coverage drops a paralogous block that only partly overlaps a better
  placement.** The same-locus overlap gate moved from 50 % to 30 %: an
  fljB-locus block overlapping an fliC block by 36 % (85.4 % identity) extended
  that reference to 78.7 % coverage / 91.7 % identity. It is now discarded, so
  only disjoint blocks of a split locus add coverage.
- **A contig screen table now carries its locus, so a TSV types the H2 phase
  like the JSON document.** The frozen 15-column surface has always had
  `SEQUENCE`/`START`/`END`/`STRAND`, but the typing boundary dropped them, and
  the phase guard that keeps one physical flagellin gene out of both H families
  needs the locus. On a real genome whose `fliC` `l,v` locus also scores in the
  `fljB` family, `gspec typing results.tsv` reported `9,12:l,v:-` while
  `gspec typing results.json` named the correct `9,12:l,v:1,7` (Kapemba); the two
  inputs now agree.
- **The duplicate-phase guard re-calls the phase instead of blanking it.** When
  a cross-reacting allele wins a phase family and repeats the other phase's
  antigen, the weaker phase is dropped — but the runner-up was discarded with
  it, so a real `fljB` `1,7` became `-`. The family is now re-called without the
  duplicated antigen and the surviving allele is named.
- **The O SNP discriminators see the pre-sketch margin candidates.** An
  anchored allele sketch could collapse an A/D1 margin tie to one name before
  `rfbS`/`wbaV` were consulted, leaving O at A when the marker evidence (and the
  D1/D2 `wbaV` gap) said D1. A discriminator is stronger evidence than a k-mer
  containment score, so the family now keeps the pre-tie-break candidates for it.
- **The O family's reference length is evidence only between two hits on one gene.**
  The length-aware tie-break and the `wzx`/`wzy` reconciliation both let the longer
  reference win. Between two genes that is the locus's own length (`wzx` genes are
  ~1.1 kb, `wzy` ~1.5 kb), not evidence: measured on reference strains, an O:11
  reference matched at 100 % over 1,080 bp lost to O:6,7 at 99.72 % over 1,445 bp on
  a gene 6 kb away (Abaetetuba read Thompson), and an E4 hit at 100 % over 1,191 bp
  lost to E1 at 99.87 % over 1,539 bp (a Senftenberg strain stayed unnamed). Length
  now orders only hits that lie on one gene; two genes that disagree go to the more
  identical hit, and a lead inside the margin keeps both names live for a
  discriminator. On the 2,200 RefSeq-annotated complete genomes one call changes
  (an exact E4 match is now Llandoff, not Jedburgh) and eight E1 genomes whose second
  O gene leans E4 are decided by the `wbaP` marker instead of by reference length and
  read `medium`.
- **A phase is matched to the formula table by its factors, optional ones aside.**
  Between the verbatim lookup and the widening to the similarity class sits a pass
  that treats a row's bracketed factor as something the genome may lack: `6,7:g,m,s:-`
  is Montevideo's `g,m,[p],s`. It used to reach that row only through the whole `g,m`
  class, which also carries Rissen (`f,g`), Othmarschen (`g,m,[t]`), Plumaugat
  (`g,s,q`) and Oranienburg (`m,t`), none of which has every detected factor, so the
  Montevideo reference strains were unnamed behind five candidates. A candidate must
  now carry every detected factor; an absent phase is still matched to the `-` row
  alone. On the same 2,200 genomes 47 unnamed calls are named (24 Montevideo, 10
  Virchow, 5 Rubislaw, 5 Senftenberg, 2 Infantis, 1 Rissen) and none goes the other
  way.
- **`naming_priority` rules can report every serovar of a formula (`report: all`).**
  `9,12:l,v:1,5` was reported as Houston (the first-declared row) and `6,7:c:1,5` as
  Choleraesuis. No antigen separates Panama from Houston, and which of Choleraesuis,
  Paratyphi C and Typhisuis an isolate is takes a biochemical test (SISTR picks
  Panama by cgMLST and SeqSero2 by a curated rename — nomenclature, not evidence).
  The two formulas are now reported as `Panama or Houston` and
  `Paratyphi C or Choleraesuis or Typhisuis`, at `medium` and with nothing picked as
  a runner-up. The rules live in `scripts/salmonella/naming_priority.json`, which
  `import_upstream.py` now carries into the panel, and in the bundled
  `serotype.json`. The three changes together, on the 124 reference-culture genomes:
  ten assemblies are named where gspec reported Thompson or no name (three
  Abaetetuba, one Senftenberg, two Montevideo, two Virchow, two Rubislaw) and six
  report a shared formula in full (three Panama, three Choleraesuis); no other call
  moves.

## [0.11.0] - 2026-11-19

### Added

- **`sau_ent` — S. aureus enterotoxin gene panel rides the wheel.** The
  `indexofire/enterotoxin` abricate database (MIT, Copyright 2023 Mark
  Renton) converted to gspec/v1: 25 targets — SEA-SEE, SEG-SEY, the
  enterotoxin-like SEl26/SEl27/SElV/SElX/SElZ and TSST-1 — plus one species
  control, the S. aureus thermonuclease `nuc` cut from public-domain INSDC
  (`NC_007795.1:800034-800720`). Screen-only; `bundled.json` carries the
  upstream repo and commit (`30c022eeb712`), the MIT license, the per-gene
  INSDC accessions, the objection clause, and guidance on the
  presence-versus-production caveat (SE/SEl presence is toxigenic potential,
  not toxin production; several SEl types lack demonstrated emetic activity).
  Rebuild with `scripts/staphylococcus/build_sau_ent.py`; screen with
  `gspec screen isolate.fa -d sau_ent`.
- **`sau_ent` gains fourteen curated targets and a full nomenclature audit,
  closing the gaps a literature review exposed.** Sequence polymorphism is
  the SE-family norm (Lefebvre et al. 2022: six to ten variants per gene
  for sec, seg, sek, sem, sen, seu, sey and tsst1), and the upstream panel
  carried one reference per type and missed several genes entirely. Added
  from public-domain INSDC records (committed as build assets with
  citations): `seu` (AY205305; Letertre 2003 — egc toxin implicated in
  outbreaks without classical SEs), `selu2` (EF030428; Thomas 2006 — the
  gene widely called SElW; the audited label restores SElU2, because the
  2012 "true SElW" is a different, non-emetic protein the 2026
  nomenclature review excludes from the family), **`seo` (AF285760:370-1155
  — Jarraud 2001's original egc cluster deposit; the upstream panel never
  carried seo at all, and the gap only surfaced in the Fanelli 2022
  backtest below)**, the SEC3 allele (X51661; Hovde 1990), the SEC-bovine
  + TSST-1 bovine-SaPI alleles (SaPIbov AF217235; Fitzgerald 2001), the
  egc3 variant alleles for `sei`/`seu`/`sen` (AY158703, 96.7–97.7 % to
  the prototypes), `sel28` (MN450304:2472-3197 — the 726 bp SEl26-family
  variant; the record's own CDS label "sel27" follows an unpublished
  numbering the primary literature and the 2026 review supersede),
  `sel30` (PZ361155) and **`sel31`/`sel32`/`sel33` (Dicks 2021: the
  plasmid cluster sel31+sel32 from AFTU01000025.1 and the selw-sen egc
  recombinant sel33 from FGMI01000018.1, each verified 100 %
  aa-identical to the paper's Table S3 reference translations — the
  historic-collection genes the second pass deferred)**.
  `sel26`/`sel27` keep Zhang 2018's primary
  designation (MF370874, 744/753 bp), confirmed verbatim from the IJMM
  abstract ("designated SEl26 and 27") and the 2026 clarification table
  (SEl26-1/SEl27-1/SEl28 = SEl26-2). SEC2 is covered by the SEC1
  reference at 97.4 % protein identity (no complete standalone INSDC
  record exists — every candidate is a partial cds). Variant alleles share
  the parent gene id and are distinguished by accession; the panel is now
  40 records, still screen-only.
- **`sau_ent` backtested on a published phenotype dataset (Fanelli et al.
  2022, Toxins 14:731): recall 100 %, precision 94 % at gene level.** The
  12 Algerian food isolates (ENA BioProject PRJNA712985) carry complete
  se/sel gene profiles in the paper plus ELISA-quantified SEA/SEB/SED/
  SEH/SER production for five strains — the validation the panel lacked.
  All 63 expected gene calls were detected (including sel30 in SA51,
  selu2 in the three egc5 strains, tst in SA82, and the ELISA-validated
  sea/seb/sed/ser/seh producers); the four extra calls are the known
  nucleotide-level limit of presence screening, not panel errors: SA02/
  SA51's egc1 loci carry full-length selu2-homologous sequence the paper
  tables as psi-ent pseudogenes, and SA20's sed / SA46's seh are
  pseudogenes whose intact-length nucleotide still aligns (99.6 %/87.4 %
  identity). The backtest is scripted in
  `scripts/staphylococcus/README.md`.

### Changed

- **Salmonella serotyping reports a declared serovar name when a formula names
  several, instead of leaving it to row order.** Three pairs are indistinguishable
  by antigen testing — `C2-C3:r:l,w` names Goldcoast and Brikama,
  `C2-C3:r:1,5` names Hindmarsh and Bovismorbificans, `6,8,20:e,h:1,2` names
  Newport and Bardo — and for the first pair a reference laboratory's own slide
  agglutination result reads literally "Goldcoast or Brikama" (PMC9150820,
  isolates SAMN26764377 / SAMN26764405). The choice is **nomenclature, not
  evidence**, so it is now declared in the database: `naming_priority` in
  `gspec.serotype/2` (`scripts/salmonella/naming_priority.json`, with the papers
  as `evidence`). Two behaviours follow from it:

  * a name listed among a rule's `others` is **renamed** to the primary — the
    tie lives in the H1 spelling (`r` versus `r,[i]`), so the lookup resolves one
    row and never sees the twin, exactly the case SeqSero2's `rename_dict`
    handles (`Hindmarsh → Bovismorbificans`, `Bardo → Newport`);
  * when one row carries several names, the declared primary is reported and the
    twin goes to `RUNNER_UP`.

  A renamed call is capped at `medium` — it is a resolved ambiguity. Measured on
  the 100-genome corpus: three-way agreement **92 → 94**, and the four former
  misses now read Bovismorbificans ×2 and Goldcoast ×2, matching SISTR and
  SeqSero2. A rule that names a serovar the formula table does not carry is a
  `SEROTYPE_UNKNOWN_SEROVAR` error at load time.
- **Salmonella serotyping confidence is now a three-tier ladder instead of a
  binary flag, so `high` finally means something.** The old rule required a
  100 %-identity/100 %-coverage hit on every antigen *and* no other antigen
  scoring at all, which no real assembly satisfies: the 100-genome corpus came
  out **99 `low` + 1 `ambiguous` + 0 `high`**, a label that discriminated
  nothing. The new ladder keys on three signals that were measured rather than
  guessed — the weakest *present* antigen's score (`identity x coverage`), whether
  every family was decided on whole-length evidence with one name, and whether the
  serovar was read off a single-row formula entry without class widening:

  | tier | rule | corpus |
  | --- | --- | --- |
  | `high` | exact row, all families whole + single-named, weakest ≥ 0.99 | 22 genomes, **100 % agree with both reference tools** |
  | `medium` | named, but a tie/discriminator/one-to-many row/widening/truncation applied | 72 genomes, 93 % |
  | `low` | weakest ≥ 0.90 not met | 5 genomes, 60 % |
  | `ambiguous` | no single serovar | 1 genome |

  An absent H2 is a monophasic signal, not weak evidence, so it no longer caps
  confidence (the twelve `I 1,4,[5],12:i:-` genomes reach `high`). A truncated
  locus and a one-to-many formula row both cap at `medium`. `confidence` gains
  the additive value `medium` (`gspec.typing_result/1` field tables updated in
  both languages); consumers matching on `high` are unaffected.
- **Serogroup letters translate to their numeric O antigen where the WHO table
  allows one answer.** `P` is O:38 and nothing else, so an unnamed formula now
  reads `Salmonella 38:k:-` instead of `Salmonella P:k:-` — byte-comparable with
  SeqSero2's `I 38:k:-`. A letter is mapped only when **every** row of that
  serogroup reduces to one O formula after dropping WKL bracket notation, the
  `Vi` capsule and the leading factor 1 (a separate antigen the table writes on
  some rows only): **38 of 48 serogroups qualify** (`A`→2,12, `D1`→9,12,
  `D2`→9,46, `F`→11, `I`→16, `P`→38, `Q`→39, …). The 10 that stay letters are
  genuinely multi-factor — `C2-C3` is 6,8 *or* 8,20 *or* 8 *or* 6,8,20, `G` is
  13,22 *or* 13,23, and `B`/`C1`/`D3`/`E1`/`E4`/`H`/`K` likewise — and claiming
  one would be a guess. Named calls carry an `O group P = O:38` note when the
  mapping exists, so the letter and the number are always both on record.
- **H1 and H2 can no longer name the same antigen.** The two phases are different
  flagellin genes, so an identical name in both is a cross-reaction and **no
  WHO-2007 row carries one** (0 of 2541 rows, every subspecies). The panel used to
  report such a formula anyway: a corpus genome arrived as `P:k:k` because `h2 k`
  hit at 87.15 % identity while `h1 k` was perfect. The weaker phase is now dropped
  with a note on record, giving `P:k:-` — the same answer SISTR and SeqSero2 give —
  and an exact tie (which cannot say which phase is the cross-reaction) also caps
  confidence at `medium`.

- **Performance: the anchored allele-sketch annotation is cached per window,
  making `gspec screen` ~7× faster on an antigen panel.** One physical locus
  produces one hit row per near-identical reference allele, and the
  annotation recomputed the full family k-mer scoring for every row —
  measured on a 4.8 Mb genome: 1,070 hits shared 33 distinct windows, and the
  recomputation spent 62 s of a 68 s screen. Scoring is a pure function of
  `(window, family)`, so it now runs once per window (9 s total, 5.9 s of it
  blastn) with byte-identical annotations — a 20-genome batch screens in 41 s
  at four-way parallelism instead of ~10× that. The amplification only
  affected panels that ship the k-mer substrate (`sen_sero_sistr`); every
  other database behaves exactly as before.

- **`gspec.serotype/2` designation is exact-formula-first, so a resolved
  formula is named instead of widened into a candidate list.** The observed
  `O:H1:H2` formula is looked up verbatim before any similarity widening: a
  row the table carries is the call, and when several serovars share the
  formula (57 keys do) the first-declared name — the common serovar in the
  WHO table, e.g. Muenchen for `C2-C3:d:1,2` — is the phenotype with the
  twin in RUNNER_UP (`formula shared with ...` note). A family whose top two
  antigens tie at *identical* evidence contributes all tied names, and the
  rows those names key are the candidates (a tight set); the pre-existing
  widening (similarity classes, undecided-O, monophasic fallback) now applies
  only to formulas no row carries. Margin near-ties (strictly below the
  winner) ride the definitive call as notes (`H1 near-tie within 0.01: g,q`)
  — what SISTR and SeqSero2 effectively do by committing to the top antigen
  name. Motivation: a hand-confirmed Muenchen genome arrived as four
  ambiguous candidates (the `1,2` similarity class also reaches `1,5` rows),
  and ten D1:`g,m` genomes as thirteen each; measured on the 20-genome
  in-house batch, single-name calls went 2/20 → 16/20 and no call carries
  more than the 28 candidates of a documented rfb assembly gap.
- **`sen_sero_sistr`: the `g,m`/`g,q` cross-label is folded into the shipped
  similarity groups.** References `h1_g_m` and `h1_g_q` are 99.868 %
  identical (1 mismatch, 1 gap over 1519 bp — one allele under two labels);
  the k-mer audit missed the pair (containment 0.972 at k=21, under its 0.98
  floor) and ten D1:`g,m` genomes paired `{Enteritidis, Moscow}` until the
  merge. Hand-registered in `scripts/salmonella/cross_labels.json` with the
  measurement; `import_upstream.py --cross-labels` reproduces the merge on
  the next rebuild.
- **`gspec typing`'s GENES column carries the decisive evidence on ranked
  antigen panels.** For a `gspec.serotype/2` document the list is one
  representative winning allele per antigen family (`o_C2-C3;h1_d__31;
  h2_1_2__79`) instead of every cross-reactive sibling allele (measured:
  1,070 gene ids on one genome, three of which named the families). The
  per-family notes now also name that allele with its identity and
  coverage (`O: C2-C3 via o_C2-C3 (99.92% id, 100.00% cov)`), so a call is
  auditable without opening the screen table. Marker-set panels (`/1`,
  e.g. `shi_sero`) are unchanged.

## [0.10.6] - 2026-11-14

### Added

- **`cje_cpsv2` rides the wheel — the landed cje molecular serotyping
  database.** The CjejuniTyper capsule panel (38 full Penner CPS locus
  references 15.7-41.7 kb + the `lpxA` control; 31 conservative typing
  categories) ships as a CC BY 4.0 conversion with full attribution
  (v1.01, GitHub/Zenodo, Juric et al. 2026 Front Microbiol; underlying
  loci from Poly 2011/2015 GenBank submissions). It landed after a
  ten-database bake-off on 130 evaluation genomes (110 serotyped across
  18 HS types plus 20 Khemnu-2023 novel-CPS untypeable strains):
  95.5% accuracy (98.1% excluding three suspected label errors), 98%
  coverage. Known limitation — novel loci with >=85% blastn locus
  coverage to a known type may be falsely typed (4/20 on the negative
  set) — is recorded in the bundled caveats. The competing local
  candidates (cje_cps_kmer/_locus/_cpsv2c/hs_marker/hs_merged/penner/
  penner_quad/penner_single) are retired from evaluation and archived,
  not deleted.

## [0.10.5] - 2026-11-14

### Added

- **`cam_vf` and `cdi_vf` ride the wheel as bundled databases — the same
  license-hygiene rebuild as 0.10.4's `vpa_vf`.** Both existed only as
  locally-built panels whose annotations carried VFDB terms (CC BY-NC
  content must never ride the MIT distribution, AGENTS.md §6).
  `scripts/campylobacter/build_cam_vf.py` re-cuts the sixteen C. jejuni
  markers from NCTC 11168 (`NC_002163.1`), 81-176 pVir (`AF226280.2`,
  `CP000550.1`), NCTC 13255 (`LR134499.1`), the strain 108 T6SS locus
  (`JX436460.1`), `AF400048.1` and `AF130984.1`;
  `scripts/clostridioides/build_cdi_vf.py` re-cuts the four C. difficile
  toxin markers from strain 630 (`NC_009089.1`) and `AF271719.1`. Every
  CDS is verified to translate exactly as annotated. Sequences are
  byte-identical to the old panels except `cam_vf`'s `cgtB`, whose record
  is strand-corrected to the coding orientation of `complement(5054..5959)`
  (the old panel stored the plus-strand slice; blastn is strand-agnostic,
  so screening output is unchanged).

### Changed

- **License audit verdict: `spy_emm`, `nme_sero`, `spn_sero`, `sau_spa`
  stay fetch-only.** No byte-identical public-domain re-source could be
  verified for their records: `spy_emm`'s CDC alleles are only reachable
  through emmtyper's GPL packaging; `nme_sero`'s meningotype amplicons are
  engineered/consensus targets, not INSDC verbatim (tested against the
  reference genomes and the Tsang/Mothershed allele submissions);
  `spn_sero`'s SeroBA loci carry no per-record INSDC provenance; and
  `sau_spa`'s Ridom spaServer catalogue is academic-use restricted. Bundling
  any of them would require either GPL/NC terms on the MIT wheel or
  silently changing the shipped sequences — both unacceptable.

## [0.10.4] - 2026-11-14

### Added

- **`vpa_vf` rides the wheel as a bundled database — the license-hygiene
  rebuild.** The earlier `vpa_vf` (tlh species control + tdh + the two trh
  alleles) existed only as a locally-built panel whose annotations carried
  VFDB terms (CC BY-NC content must never ride the MIT distribution,
  AGENTS.md §6). Rebuilt by `scripts/vibrio/build_vpa_vf.py` from public
  INSDC records — RIMD 2210633 chromosome 2 (`NC_004605.1`: tdh VPA1314,
  tlh VPA0226), strain 10329 (`CP045795.1`: TRH1), strain GTVSS-031
  (`CP176647.1`: TRH2) — with each CDS verified to translate exactly as
  annotated. Sequences are byte-identical to the old panel (screening
  behavior unchanged); headers now carry INSDC protein accessions
  (WP_005463268.1, QGG36210.1, XLX46591.1, WP_005481504.1) and the
  vendor/license gates pass (`gspec-curated (INSDC)`, public domain).

## [0.10.3] - 2026-11-13

### Added

- **`sen_sero` — Salmonella enterica subsp. enterica O/H antigen panel.** Nine
  curated markers (the `invA` control, group-B `rfbJ`, the group-D1 `rfbE`, the
  group-A `rfbS`, the four phase-1 flagellin alleles H:i/H:g,m/H:a/H:d and the
  phase-2 `fljB` H:1,2) extracted from annotated RefSeq CDS, plus four serovar
  rules (Typhimurium, Heidelberg, Paratyphi B, Saintpaul, Enteritidis, Typhi,
  Paratyphi A) with measured floors
  (`identity_floor 98`, `coverage_floor 80`). Scope is **subsp. enterica only**:
  the other subspecies' antigenic formula is readable but which subspecies a
  genome is cannot be decided by antigen genes — that needs biochemical tests,
  so the panel does not pretend to. `gspec screen -d sen_sero` reports the
  markers and `gspec typing` designates, like every gene database.
  Known limits, carried as caveats in `db info`: O:2 vs O:9 is not separable by
  gene presence (`rfc` 98.5–99.9 % and `rfbS` 98.5–99.3 % identical across
  groups; Paratyphi A keeps an `rfbE` pseudogene), so Paratyphi A is
  provisional until an `rfb`-locus cluster stage lands; Vi (`tviB`/`tviC`) is
  not screened; `hin` phase state is not read. Two curation gates keep the
  panel honest: the builder refuses a flagellin marker that is not
  synteny-verified (phase 1 beside `fliD`/`fliB`, phase 2 beside `hin`/`fljA`),
  and the test suite fails when any two markers are ≥95 % identical — the
  measured reason Enteritidis-family serovars (Dublin, Gallinarum) that differ
  by 3 nt in `fliC` are deliberately absent. Curation workflow, the measured
  identity matrix and the regeneration commands live in
  `scripts/salmonella/README.md`.

- **`gspec.serotype/1` gains an `outranks` gate, and `sen_sero` uses it to
  resolve O:2 vs O:9.** Research on both reference tools settled the mechanism:
  SeqSero2 compares the best-hit scores of two near-identical `tyr` references
  (`tyr-O-2` vs `tyr-O-9`, strict `>`, O:9 on a tie) and SISTR takes the top
  `wzx`/`wzy` allele hit before a WHO-2007 formula lookup — neither uses gene
  presence. Measured here, the pair is 98.5–99.2 % identical and the whole `rfb`
  cluster is ~99 % identical (group A differs by five duplicated
  glycosyltransferase ORFs, i.e. copy number, not sequence), so gene presence,
  k-mer sets and cluster identity all fail for the same reason. A rule's
  `outranks` gate now demands that its allele score strictly higher (identity ×
  coverage) than each named competitor; `sen_sero` declares it in both
  directions for the group A/D1 rows, and a tie reports the unresolved string
  instead of inheriting SeqSero2's tie-break. Paratyphi A is therefore no longer
  a provisional presence call. The panel's separability gate now governs only
  presence-gated markers, since a ranked pair is exempt by construction.
- **`sen_sero` adds Paratyphi B and Saintpaul**, both group B: `fliC_b` (H:b) and
  `fliC_eh` (H:e,h) join the panel from RefSeq complete genomes
  (`NZ_CP171405.1`, `NZ_CP075134.1`, synteny-verified) and share the existing
  `fljB_12` — the group-B 1,2 copies are 99.9 % identical. The two new H1
  alleles sit at ≤77.6 % to every other panel allele, so the presence floor
  separates them; Paratyphi B var. Java (monophasic `b:-`) reports the group-B
  partial instead of a wrong diphasic name.
- **A converted permissive dataset may now ride the wheel.** AGENTS.md §6 gate 1
  admits a bundle that is a *conversion* of an upstream dataset whose licence
  permits redistribution (public domain, Apache-2.0, BSD, MIT), provided
  `bundled.json` carries `license`, `note` and a verbatim `attribution` (upstream
  project, version, URL, conversion date) which `gspec db info` surfaces.
  Copyleft and non-commercial content stays out: `import_upstream.py ... --bundle`
  refuses SeqSero2 (GPL-2.0) outright.
- **One flagellin gene can no longer serve both phases.** SISTR's `fliC` and
  `fljB` pools both carry an `l,v` allele and the two are ~99 % identical, so a
  genome's phase-1 gene scored in the phase-2 family too and its spurious hit
  outranked the real `fljB` (measured: `h1 l,v` 97.14 % against `h2 l,v` 99.53 %
  on the same contig, while the true `fljB` matched `1,2` elsewhere). Antigen
  panels now group hits into loci and let each locus support one phase: a
  contested locus goes to the family that owns a competitive locus elsewhere, and
  when neither does, both keep it (monophasic or fragmented genomes keep the old
  behaviour). Requires a source with coordinates — `gspec screen --format json`
  has them, the frozen 15-column table does not.
- **A truncated antigen hit is evidence, not absence.** Antigen genes sit in
  repeat-rich regions, so short-read assemblies break them across contigs — a
  real D1 genome carried `wzx` at 99.85 % identity over 52 % union coverage (split
  over two contigs) and the panel's coverage floor erased the serogroup. Antigen
  panels now screen at `mincov 45` and `gspec.serotype/2` carries a second,
  near-identity acceptance rule (`partial_coverage_floor` 45,
  `partial_identity_floor` 95) that ranks a truncated hit by the identity it
  shows. A partial hit can never be perfect and never outranks a full-length
  perfect one; set `partial_coverage_floor: 0` to disable the rule.
- **Antigen panels break near-ties with an anchored allele sketch.** Antigen
  references are near-identical by design, so a family's alignment scores can sit
  inside the document's `margin` with the right allele second (measured: `fliC`
  `e,h` 0.9103 against `e,n,x` 0.9152). Panels whose `screen.json` sets
  `contigs.allele_sketch: true` now anchor an alignment-free score on every hit —
  the k-mers of the hit's genomic window against each reference *allele* — carried
  as `sketch_pct` in the `gspec.report/1` document; `gspec typing` accepts that
  JSON and uses the sketch to decide a margin tie instead of widening it into a
  candidate list. A tie the sketch cannot separate stays a tie, and a database
  without k-mer sketches keeps the previous behaviour exactly. Measured against
  `sistr_cmd` on 60 genomes: agreement with SISTR's H1/H2 antigen tokens 78.7 %
  (alignment only) -> 94.7 %.
- **`gspec typing` reads `gspec screen --format json` documents.** A screen report
  is accepted wherever a screen table is (paths, stdin, `-`); the 15-column table
  cannot carry per-hit evidence, so JSON input is the way to type a panel with
  its sketch scores. Cluster documents (`cluster/2`, `locus_map/1`) keep their own
  path, and a JSON file with an unknown schema is still a typed error.
- **Antigen panels can tell a paralogue from a fragment.** With
  `coverage: "union"` a subject that hit perfectly at one site and weakly at a
  second (paralogous remnant, common in short-read assemblies) had its blocks
  averaged: a 98.9 % `fljB` block merged with an 80.6 % remnant reported 90.6 %
  and the antigen was lost. Blocks whose reference spans overlap by more than half
  of the shorter one are now one locus, best block wins; disjoint blocks (a locus
  split across contigs) still add up.
- **A near-tie no longer commits to one antigen name.** Antigens within the
  document's `margin` (0.01) are all widened and looked up, and a serovar matched
  only after widening now says so and reports `confidence: low`. Measured on 304
  in-house Salmonella assemblies against `sistr_cmd` 1.1.3, the right serovar is
  delivered — exactly or among the reported candidates — for 99.3 % of them, up
  from 90.5 % before these two changes (SISTR itself names a single serovar for
  only ~27 %; the rest are `|`-joined sets).
- **The Salmonella panel now sees every antigen reference.** Two defaults had
  been discarding the allele a genome carries, and together they cost most of the
  real-genome accuracy:
  - the panel's `screen.json` sets `coverage: "union"`; the parity path's
    `-culling_limit 1` keeps one HSP per *query interval*, which on an antigen
    locus (dozens of ~1.5 kb references over the same coordinates) reduced 1552
    HSPs to 1;
  - `import_upstream.py` collapses only exact duplicates (was 99 % same-antigen),
    so the carried allele survives and a sibling antigen one SNP away can no
    longer win on bitscore noise: 621 → 1435 references.

  Measured against `sistr_cmd` 1.1.3 on 16 genomes (8 RefSeq + 8 local
  assemblies), the right serovar is now delivered — exact or among the reported
  candidates — for 14/16 (was 4/16).
- **The bundled Salmonella panel is 7 MiB smaller.** The packed k-mer sets are
  computed by `db setup` as documented, but `scripts/salmonella/kmers_call_reads.py`
  materialized them into the source bundle, so 8.2 MiB of arrays were committed
  and counted against the wheel budget. The script now uses a scratch directory;
  `sen_sero_sistr` ships 2.9 MiB and the bundled root sits at 20.6 of 30 MiB.
- **Salmonella serotype lookup follows SISTR's order.** A family call is marked
  `perfect` only when a full-score hit exists and every hit names one antigen
  (`BlastReader.top_result()`); otherwise the serovar is still named but with
  `confidence: low` and a `(not a perfect match)` note. The predicted names are
  widened to their `similarity_groups` class **before** the table lookup (SISTR's
  `isin` over the class), so a cross-labelled reference (`1,2` vs `1,2,7` at
  99.54 %) no longer forces the monophasic row. A missing O group still widens to
  every serogroup; a missing H phase stays `"-"`. Measured on eight assemblies
  against `sistr_cmd`: the right serovar is now among the candidates for 4/8
  (was 2/8 exact), reported as `contains-truth: 50 %` alongside `exact: 12.5 %`
  by the regression harness, which now prints both.

- **The k-mer reads path gates on ANI.** `--min-identity` now means an ANI floor
  on that path (`containment**(1/k)`, mash-style), not an alignment filter: reads
  from a 1 %-diverged reference (~98.8 % ANI at k=27) stay in the table at
  `--min-identity 0` and drop out at `--min-identity 99.5`. `--min-breadth` stays
  the raw containment percentage, and both must pass for `PRESENT`.
- **`sen_sero_sistr`'s `screen.json` is `gspec.screen/2`.** Under the `/1` schema
  the `dedup`/`coverage` keys are not part of the document, so the panel's
  `dedup: subject` was silently ignored and sibling antigen references were
  dropped per query — the cause of the H2 losses on real genomes.
- The real-genome diagnosis and the SISTR cross-check are recorded in
  `scripts/salmonella/README.md` (upstream cross-labels `1,2`/`1,2,7` at 99.54 %;
  SISTR widens an unknown family to the whole column and accepts several
  predicted antigens; both behaviours are the next work item).

- **Salmonella accuracy harness now resolves the database's evidence model, and
  a real-data run is recorded.** `regress_serovar.py` reads the database's own
  `screen.json` (minid/mincov/dedup/coverage) instead of passing the CLI defaults,
  which had silently overridden the panel's `dedup: subject` and hidden sibling
  references. Measured on eight RefSeq complete genomes the ported panel scores
  2/8 (25 %): group-B genomes land on monophasic rows (H2 not detected on real
  data), Enteritidis/Dublin are H1 near-allele confusions (g,m vs g,q), Paratyphi B
  and Newport return no call. The diagnosis and the intended fix (identity-based
  antigen representatives plus ordered-candidate lookup with "several serovars ⇒
  ambiguous") are recorded in `scripts/salmonella/README.md`.

- **Salmonella data cleaning and a k-mer reads path.** The ported panel is now
  internally consistent: 621 records / 621 unique ids / 621 referenced, and every
  shipped formula row is reachable (1,536 rows; the 41 upstream serovars no
  reference can reach are dropped at conversion and named in the bundle
  caveats). Token whitespace is normalized (SISTR carries trailing spaces such as
  `"R "`), gene ids are renumbered deterministically after reference collapsing,
  and collision-proof (two antigen names can sanitise to one token).
  `--kmerdb 27` additionally writes 133 differential k-mer sets
  (`gspec.kmerdb/1`), one per antigen; `scripts/salmonella/kmers_call_reads.py`
  calls the O/H1/H2 antigens from FASTQ by containment, and on synthetic reads the
  true antigen scores 1.00 against a ≤0.11 runner-up — where mapping split the
  same reads 80 %/75 % across near-identical references. **The CLI now uses it**:
  a bundle ships `kmer.json`, `db setup`/first use materializes the sets, and
  `gspec screen --r1/--r2` against a database with a k-mer substrate answers from
  containment (one row per representative antigen; `BREADTH%` is the containment
  fraction, `IDENTITY%` the mash-style ANI estimate) instead of invoking
  minimap2, so `gspec typing` designates from those rows unchanged.

- **Hybrid import and an accuracy harness for the Salmonella panel.** Two
  measured facts shaped the hybrid: SeqSero2 names O antigens by number while the
  WHO-2007 table keys on serogroup letters (0/35 overlap), but the H alleles use
  the same WKL notation (H1 44/55, H2 13/17) and cover both phases for 1,467 of
  1,525 enterica rows. `import_upstream.py sistr --extra-h-from <SeqSero2 fasta>`
  keeps SISTR's O family and adds SeqSero2's flagellin references (46 O + 66 H1 +
  25 H2 antigens, reachability 97.5 %); it refuses `--bundle` because the result
  carries GPL-2.0 content. `scripts/salmonella/regress_serovar.py` scores a
  database against SISTR's `genomes-to-serovar.txt` (accuracy, confusion table,
  no-call list, `--min-accuracy` exit code).

- **`sen_sero_sistr` — the SISTR antigen panel ported as a bundle.** Converted
  from a local SISTR 1.1.3 install (`data/antigens/{wzx,wzy,fliC,fljB}.fasta` +
  the WHO-2007 formula table): 46 O serogroups, 62 H1 and 25 H2 antigens
  (1,549 reference sequences, every upstream allele kept so an antigen scores by
  its best reference) and 1,577 subsp. *enterica* formula rows including 52
  phase-off aliases from `can_h2_be_missing`; references at ≥99 % identity are
  collapsed (1,549 → 621) because the reads path aggregates per gene and
  near-identical references split the reads. **SISTR's similarity groups are
  ported** and `gspec.serotype/2` widens a token to its class only after an exact
  lookup misses (several matches become an ambiguous call, never a pipe-joined
  string), taking reachability from 95.4 % to **97.4 %** (1,536/1,577); the
  remaining 41 rows name alleles SISTR's own FASTAs do not contain. Ships with
  `license: Apache-2.0` and the verbatim PHAC-NML/Zenodo attribution that
  AGENTS.md §6 gate 1 requires of a converted dataset, surfaced by `db info`.

- **`gspec.serotype/2` — ranked antigen families + an antigenic-formula table.**
  A full Salmonella panel is not a rule list: ~46 O groups, ~300 H alleles and
  thousands of `O:H1:H2 -> serovar` rows. `/2` models that directly: each antigen
  family is a ranked list of allele references (the reference allele with the
  highest identity x coverage wins, alleles inside the document's `margin` leave
  the family undecided — the SeqSero2/SISTR top-hit step), and the resulting
  formula is looked up in a table that treats a missing phase and `"-"` as the
  same token, so monophasic serovars resolve. `read_serotype_document` dispatches
  on the schema tag; `/1` profiles are untouched.
- **`scripts/salmonella/import_upstream.py` converts an upstream antigen
  database** (SISTR's `antigens/*.fasta` + WHO-2007 CSV, Apache-2.0; or
  SeqSero2's `H_and_O_and_specific_genes.fasta`, GPL-2.0) into a `serotype/2`
  database. The conversion is run by a curator and writes into a datadir — the
  wheel still carries no third-party snapshot (§6), and SeqSero2's GPL-2.0
  content must stay local. `info.json` records the upstream licence, URL and
  conversion date.

- **`gspec.serotype/1` gains a `decision` policy.** `ambiguous` (the default)
  keeps reporting every matching rule's phenotype as an ambiguity, so `shi_sero`
  is byte-identical. `most_specific` drops matches whose positive markers are a
  strict subset of another match, which lets a full antigenic formula outrank
  the generic "O group known, H undetermined" rule beneath it — the mechanism
  `sen_sero` now uses for its two partial rows (group B / group D1 with an
  undetermined H phase). Incomparable matches stay ambiguous either way.
- `sen_sero` reports those partials instead of a bare fallback: an assembly with
  only the group-B O marker now answers `Salmonella group B (O:4), H not
  determined`, and a monophasic D1 strain whose H2 allele is present answers the
  group-D1 partial rather than "serovar not in panel".

## [0.10.2] - 2026-11-09

### Added

- **Composite databases (`gspec.composite/1`)** — a database directory whose
  `composite.json` plans an analysis: ordered stages over several panels and methods
  (blastn gene panels, minimap2 cluster loci, `kmer` sets, `pcr` primers), fused into one
  typing result. Built with `gspec db build NAME -C composite.json [--bundle]`, listed by
  `gspec db list` (`KIND=composite`), inspected with `gspec db info`, and run by
  `gspec screen -d NAME` — one verb, one artifact, no separate command.
  Stages sharing a panel share one screen run (a locus database carrying
  `tier_a`/`tier_b`/`tier_c` schemes is aligned and typed once); the first accepted
  call wins and every stage's raw call stays in the result as evidence.
- **`best_hit` typing rule — evidence ranking on the gene path.** A rule's
  floors gate the call and the declared metric (`identity`, `coverage`,
  `identity_coverage`) scores it, so homologous references resolve on evidence
  instead of declaration order. Optional `rank` (`identity_coverage_length`,
  `aligned_identity`) separates eligibility from ordering for reference sets
  whose members differ in length; the ambiguity margin then compares the
  ordering value. `GeneCall`/`ScreenRow` now carry `subject_len`.
- **`kind: "kmer"` composite stages** — an alignment-free evidence source inside a composite:
  the stage reads a database's `gspec.kmerdb/1` sidecar, counts the query's canonical
  k-mers once (process-parallel) and maps differential sets to phenotypes with a
  `min_fraction` floor. Together with `db` (blastn gene panels, minimap2 cluster loci) and
  `pcr` (gseek.ispcr) a single composite can mix four method families.
- **`kind: "pcr"` composite stages — in-silico PCR refinement** through
  `gseek.ispcr` (pure stdlib): a primer set plus ordered rules that override a
  call or bracket a complex type by product size, with `when` gating on the
  base type, `max_mismatches` per run, and only the rule-named pairs scanned.
  Relative primer paths resolve next to the composite document.
- **`--bundle`** — with `db build -C`, copies every panel the composite names into
  `<composite>/dbs` and pins `db_root`; the directory then runs on a machine where none of
  those databases is installed (resolution: bundle first, datadir second).
- **`gspec.screen/2` evidence model** for the blastn path: `coverage`
  (`best_hsp` | `union`), `dedup` (`query` | `subject`) and `min_aligned_len`.
  `union` aggregates every block of a reference into union breadth (capped at
  100, aligned-length-weighted identity, contigs joined) and drops blastn's
  `-culling_limit 1`; defaults reproduce SPEC.md §4 byte for byte.

### Changed

- The ambiguity margin compares the *ordering* value, so a `best_hit.rank`
  scheme never turns a call ambiguous because the longer winner scores lower.
- **The typed error base class is `GspecError`** (was `GapitError`, a pre-0.9
  name): every gspec error derives from it, and the click group is
  `GspecGroup`. Nothing else in the error contract moved (codes, exit codes
  and envelopes are unchanged).
- Sidecar failures share one reader, so the wording is now uniform
  (`<noun> not found or unreadable`, `could not read <noun>`, `malformed
  <noun>`); error codes and the `file` context are unchanged.
- **In-silico PCR runs on a released gseek.** The `gspec[gseek]` extra and the
  pixi `gseek` environment now require `gseek>=0.10.5`, the first release that
  ships `gseek.ispcr` (`read_primers`), so composite `pcr` stages work from
  PyPI rather than an unreleased build. The runtime gate is a capability probe:
  an older gseek still fails with a typed `MISSING_DEPENDENCY` naming 0.10.5,
  not with a broken install.
- **The package is organized by domain.** The flat `src/gspec` module set is now
  grouped into `align/` (aligner invocation + row parsing), `screening/`
  (use-cases and their CLI guards), `cluster/`, `typing/`, `db/`, `composite/`
  and `mcp/`, with the shared leaf modules (`errors`, `jsonio`, `tables`,
  `layout`, `config`, `proctools`, `progress`, `fasta`, `records`) staying at the
  top level. The directory carries the domain, so the filenames inside a
  subpackage dropped their prefix (`typing_cluster2.py` → `typing/cluster2.py`).
  Nothing was merged and no behavior changed: module paths are internal, while
  the CLI, JSON schemas, MCP tool names and exit codes are the public contract.
  The `gspec-mcp` entry point moved to `gspec.mcp.server:main`.
- **Three over-splits are folded back, and `composite/ops.py` is split by
  responsibility.** `report.py` now owns the whole screening result model (its
  parameters, `Report`, the `Hit`/`Fragment` records, the SPEC.md §4 row
  processing and the COVERAGE_MAP arithmetic) — `align/hits.py` and
  `align/minimap.py` are gone; `config.py` + `layout.py` merged into
  `paths.py` (datadir resolution and database-directory layout); and the
  656-logical-line `composite/ops.py` became `calls`, `stages`, `pcr`, `gene`,
  `cluster`, `kmer`, `run` and `render` (largest now 179). Two helpers crossed a
  module boundary and lost their private underscore: `hit_from_row`,
  `swap_dedup`.

### Fixed

- **`db rename` keeps every cluster sidecar.** The cluster-only documents are
  copied explicitly, and `kmer.json` — previously dropped, silently disabling a
  renamed database's k-mer substrate — now rides along.
- **`score_rules` covers every rule kind.** The shared scoring dispatch skipped
  `best_hit` rules, leaving the score/component locals unbound (a crash if that
  kind ever reached the cluster scoring path, which the calibration harness
  walks for any phenotype). It now scores them like the other four kinds.
- **The `typecheck` gate is green again.** `basedpyright --strict` reported 88
  errors since the 0.10.0 work (JSON-shaped test fixtures, `Literal` parameter
  types, a manifest kind missing `composite`, and the unbound-locals case
  above); all are fixed properly rather than silenced, so `pixi run typecheck`
  exits 0 again — which the release workflow requires before publishing.

## [0.10.1] - 2026-11-08

### Fixed

- **Publishing declares the `pypi` deployment environment.** The trusted
  publisher is registered with an environment, so the release job must claim
  the same value; without it the upload is refused with
  `invalid-publisher` (`environment: MISSING`).

## [0.10.0] - 2026-11-08

### Changed

- **gspec-only.** The pre-0.9 compatibility surface is gone: schema ids,
  the manifest filename, the FASTA header prefix, the pre-0.9 environment
  variables and the pre-0.9 home-directory fallback are no longer read. A
  datadir written by an older release must be migrated once
  (`gspec-manifest.json`, `gspec|` headers, `gspec.*` sidecar ids); the
  bundled databases install clean and need nothing.
- The pre-0.9 PyPI project is retired: no further releases, and its
  compatibility package is no longer built or shipped.

## [0.7.3] - 2026-11-06

### Added

- **`vch_oagc` bundled** — V. cholerae O-antigen gene clusters (190 OL
  loci + `ompW` species control; Murase 2022, INSDC PRJDB8600). The
  snapshot includes the Inaba/Ogawa O1 rule merge and reports a
  locus-level O group, not a serologically confirmed serogroup.
  `gspec db setup` now materializes thirteen bundled databases
  (17.8 MiB), still fetch-free install-time ready. GPL-3.0 content
  (`spn_sero`, `spy_emm`) remains fetch-on-demand.
- **`staphscope` provider for `sau_spa`** — `gspec db fetch -d sau_spa`
  rebuilds all 22,842 Ridom spa types from StaphScope's MIT-licensed
  repeat table (`sparepeats.fasta` + `spatypes.txt`) plus the `tuf`
  control. Nothing is bundled: the 19 MB Ridom reference set stays
  download-on-demand under its academic-use terms.

### Fixed

- **Provider builds use digit-aware natural ordering** (`natural_key`):
  `t214` now sorts before `t10303`. Nested spa types tie on BLAST
  bitscore and `-culling_limit 1` keeps the first subject, so subject
  order decides the call; fetched `sau_spa` now reproduces the validated
  local build (N315 → t214, NCTC 8325 → t9139).
- **Alternative `key_genes.groups` in `cluster_match` rules** —
  mutually exclusive loci (O1 Inaba vs Ogawa) can declare alternative
  key-gene sets; the best set present scores the component. `vch_oagc`
  uses one O1 rule with two groups: both reference loci and N16961 now
  call O1 confidently (previously the union-key merge scored 0.8998,
  just under the 0.9 cutoff, and reported `OUT`).
- `vch_oagc` caveats updated for the bundled snapshot (INSDC
  provenance; the panel is not a serologically validated scheme).
- `gspec --version` (and every result header) now reports the release
  version: `gspec.__version__` was stuck at 0.6.8. A new test ties it to
  `pyproject.toml` so the next release bump cannot drift again.

## [0.7.2] - 2026-11-06

### Added

- **Five more bundled databases** (license-clean, install-time ready):
  `lpn_sero` (L. pneumophila LPS serogroup 1-15, cluster), `lpn_vf`
  (LegionProfiler proteins, prot gene), `str_lancefield` (Streptococcus
  Lancefield A/B/C/G + tuf), `sag_sero` (GBS serotypes + III subtypes,
  GBS-SBG MIT), `pau_sero` (P. aeruginosa OSA serogroups + wzyB, pasty
  Apache-2.0). Bundled root grows to 10.5 MiB (30 MiB budget).
  GPL-3.0 content (`spn_sero`, `spy_emm`) stays fetch-on-demand.

### Fixed

- **Cluster builds auto-deduplicate gene and locus IDs** (Kaptive
  upstream compatibility): paralogous gene names within a locus get an
  `@start` suffix (`wzy@1234`); a reused locus accession gets `_2`.
  All four previously-failing Kaptive databases (`ecoli_kps`, `kosc_k`,
  `kpsc_k`, `kpsc_o`) now fetch successfully; the upstream defect is
  documented in their `db info` caveats.
- Bundled-header red-flag regex tightened with word boundaries
  (`\bVF\d+\b`) so UniProt accessions like `Q5ZVF1` no longer trip it.

## [0.7.1] - 2026-11-06

### Added

- **Test coverage for screening_kmer, emmtyper and seroba providers.**
  16 new tests covering the k-mer containment screening path (locus calls,
  phenotype evaluation, FASTQ end-to-end) and the GPL provider modules
  (registration, transform, preprocess GFF3, NT-reference exclusion).
  `screening_kmer.py` public API renamed (private→public). 1487 total
  tests passing.

## [0.7.0] - 2026-11-06

### Added

- **`gspec.typing/3` `key_kmers` component + `gspec.kmerdb/1` k-mer substrate.**
  Cluster databases may now carry a `kmer.json` sidecar declaring
  differential k-mer sets (a locus's canonical k-mers minus its family
  siblings'), materialized at build time via `gspec db build -K`. The
  `key_kmers` rule component scores the fraction of the declared set
  present in the query — SNP-level reference pairs that locus
  coverage/identity cannot separate (a single SNP moves identity by
  ~0.001) resolve as 1.0-vs-0.0 by the differential set. Validated on
  S. pneumoniae: 100 serotype references now resolve as 100 individual
  serotypes (previously 20 SNP-level complexes). 12 unit tests in
  `test_kmer_typing.py`.

- **FASTQ reads-mode for cluster databases (k-mer containment path).**
  `gspec screen --r1 reads.fastq -d <cluster_db>` now works when the
  database carries a `gspec.kmerdb/1` sidecar: query canonical k-mers
  are counted directly from reads (no assembly, no minimap2), per-locus
  containment provides the coverage/identity evidence (mash-style ANI
  estimate), and `key_kmers` differential sets deliver SNP-level calls.
  Validated on S. pneumoniae: 8 simulated FASTQ serotype panels all
  resolve correctly — including the SNP pairs (6A/6B, 9A/9V, 15B/15C).
  New `screening_kmer.py` module; `kmerdb.py` gains `count_fastq_kmers`,
  `locus_containment`, `containment_to_identity`.

- **Provider modules for GPL-3.0 databases (`spy_emm` + `spn_sero`).**
  `gspec db fetch -d spy_emm` downloads the CDC emm database via emmtyper
  (MDU-PHL, GPLv3) and builds a gene database with dual typing schemes;
  `gspec db fetch -d spn_sero` downloads the SeroBA reference (Sanger,
  GPLv3), pyrodigal-annotates it into a GFF3 via the new `ClusterProvider
  preprocess` hook, and builds a cluster database with `gspec.typing/3`
  key_kmers (k=31) — both FASTA and FASTQ paths validated. New
  `preprocess` and `finalize` hooks on `ClusterProvider`; `_merged_loci`
  scans the entire workdir for cluster-input files. pyrodigal added to
  dependencies.

- **Multi-backend typing architecture guide (`docs/backends.md` + `.zh.md`).**
  A bilingual guide covering gene vs cluster database kinds, FASTA vs
  FASTQ input paths, BLAST/minimap2/k-mer algorithm backends, combination
  patterns (key_kmers, containment), weight design, and real-world examples
  from seven validated serotyping databases.

- **Custom-database provenance rules (docs).** `docs/custom-db.md`/`.zh.md`
  mandate a provenance and license metadata section for every
  `gspec db build`: source citation + software version + accessions +
  build date in the manifest `note`, the upstream `license` as declared,
  origin `source_urls`, an author-objection contact clause, and a one-line
  `info.json` sidecar description. `AGENTS.md` enforces the same for agents.

## [0.6.8] - 2026-11-03

### Added

- **Experimental bundled `shi_sero` marker panel + `gspec.serotype/1`.**
  The first Shigella slice ships 95 ShigaTyper 2.0.5 public-domain markers
  (`ipaH_c` split into two control fragments for divergent alleles),
  marker metadata, and a conservative 63-rule marker-set resolver consumed by
  `gspec typing`. It resolves S. boydii 6 vs 10 from the wbaM 5' alignment
  start (IS629 interruption vs intact type 10); reads tables carry no
  alignment geometry and stay unresolved for that pair. ShigaPass GPL
  content is not bundled.

- **Bundled `vch_vf` V. cholerae CTX/tcpA panel.**
  A 13-record, screen-only gene database: CTX core (`ctxA`, `ctxB`, `zot`,
  `ace`, `cep`, `orfU`), RS2 (`rstR`, `rstA`, `rstB`), allele-specific
  `ctxB_classical`/`ctxB_eltor`, and `tcpA_classical`/`tcpA_eltor`/
  `tcpA_o139`. Public-domain INSDC sequences; no typing scheme.

- **Bundled `vpa_pai` V. parahaemolyticus pathogenicity-island cluster database.**
  Ten screen-only loci, one per VPaI-1..VPaI-10; VPaI-1..7 plus the T6SS
  VPaI-10 come from RIMD 2210633, VPaI-8/9 from AQ3810. The bundle ships the
  locus FASTA and `gspec.features/1` table; TSV reports the best locus and
  JSON carries every locus with per-gene evidence.

- **Experimental rich cluster evidence (`gspec screen --detail --format json`).**
  Opt-in `gspec.locus_map/1` output adds per-locus alignment pieces,
  insertions/deletions with flanking genes, per-gene query spans, panel gene
  families, containment diagnostics, and an annotate-only locus quality
  verdict. `gene_families.json` is a build-time homology/containment sidecar
  (the bundled vpa_ok snapshot ships one). Compact TSV/CSV/MD and the default
  JSON remain unchanged. Rendering is intentionally out of scope: the JSON
  carries the geometry/evidence for agents or external tools to draw. `gspec typing` now also
  reads cluster `gspec.cluster/2` / `gspec.locus_map/1` JSON and renders the
  already-evaluated phenotypes as the concise `gspec.typing_result/1` document
  (cluster TSV still requires `screen --format json`, since it lacks scheme
  metadata).

### Changed

- **gseek requirement raised to `gseek>=0.10.4`.** The `gspec[gseek]` extra and
  the pixi dev environment now share the same floor.

- **READMEs trimmed to install, quick start, and documentation links.** The
  database catalog, output-contract, MCP, gseek, and development sections were
  removed from the README; each topic already has a dedicated docs page, so the
  README is now a short entry point (241 -> 89 lines).

- **`AGENTS.md` refreshed and trimmed.** The repository guide now matches the
  current tree (provider layout, `typing`/`schema` CLI surface,
  `scripts/shigella` + `scripts/vibrio`), replaces the per-file inventory with a
  grouped module map, and compresses the database/domain sections into pointers
  to `docs/`. Verification now lists `fmt-check` and the strict docs build.

- **`gspec schema --help` lists documents from the registry.** The argument help
  is generated from `SCHEMA_MODELS`, so it can no longer omit `locus_map`,
  `serotype`, or `dbinfo`.

- **`SPEC.md` refocused as a legacy-table interop contract.**
  The abricate CLI/provider catalog and historical quirks were removed from the
  normative surface; §2–§6 now freeze only the `~~~` headers, legacy BLAST
  values, 15-column table, and the `gspec typing`/`gspec summary` input shapes.
  Current gspec features link to their own docs/schemas, and the parity harness
  is documented as a regression reference rather than a design goal.

- **Bundled `ecoli_dec` renamed to `eco_dec`.** The bundle directory, `bundled.json`
  name, `sequences` headers, and `records.jsonl` db fields all use `eco_dec` now.
  Installed legacy copies can be migrated with
  `gspec db rename ecoli_dec eco_dec`.

- **`gspec db list` gains a KIND column.** The TSV/rich table now distinguishes
  `gene` from `cluster` databases explicitly; the `gspec.dblist/1` JSON already
  carried `kind`. TYPING remains the designation-mode column
  (`command` / `integrated` / `-`).

- **Cluster databases can opt into a per-database `cluster.json` profile.**
  `coverage_mode: primary_secondary` makes cluster coverage use the union of
  minimap2 primary and secondary rows, and optional `min_gene_cov` /
  `min_gene_id` / `min_cluster_cov` values supply database defaults while an
  explicit non-default CLI threshold still wins. Databases without the profile
  keep the historical primary-only behavior byte-for-byte. `fallback_evidence: true`
  keeps the best same-family locus/coverage on an `OUT`/`KUT` call instead of
  collapsing it to `-`. The bundled `vpa_ok` snapshot enables these options
  and sets the gene-presence floor to 50% (Kaptive's gene-scoring default), so
  its O-locus coverage is no longer underestimated by discarded secondary
  alignments and KUT still reports the detected KL locus. The vpa_ok K scheme
  now also carries locus-only `KUT` rules for `KLU61`–`KLU100` (new KLU loci
  present in the updated snapshot), and cluster/2 calls expose `locus_status`
  (`known` / `unknown_locus` / `none`) and `locus_confidence`
  (`typeable` / `untypeable`, profile thresholds) so an unknown KLU locus is not
  confused with no locus. Other cluster databases are unchanged until they opt in.

## [0.6.7] - 2026-10-31

### Changed

- **The optional gseek engine now requires `gseek>=0.10.3`.** It gains
  streaming `iter_align`, multi-query `align_many`, precomputed refs, and the
  batch options. In batch mode gspec skips query-input hashing and gseek's
  canonical sort because it folds and orders hits itself.

- **`gspec db fetch` now requires `-d/--db` and accepts multiple names.**
  The old positional form (`gspec db fetch NAME`) is a usage error; use
  `gspec db fetch -d NAME [NAME ...]` to fetch one or more databases in one
  command (for example `gspec db fetch -d card vfdb`). `all` still expands to
  the default set, and duplicate names collapse.

### Removed

- **Bundled provider snapshots are gone.** `ecoh`, `ncbi`, and `resfinder` no
  longer ship inside the wheel. Their upstream licenses permit redistribution,
  but provider snapshots carry provenance risk that a gspec release should not
  own — so every provider is fetch-on-demand only. The bundled set is now the
  four gspec-curated databases `cje_cps`, `eco_dec`, `lmo_sero`, and
  `vpa_ok`; `db setup` materializes those four, and `db list` shows the removed
  names as `available` until `gspec db fetch -d NAME` installs them.

## [0.6.6] - 2026-10-30

### Added

- **`nme_sero` provider.** Non-MLST *Neisseria meningitidis* gene-presence
  panel fetched from MDU-PHL/meningotype (GPL-3.0 + PubMLST terms,
  fetch-on-demand): serogroup A/B/C/W/X/Y amplicons, `ctrA` capsule marker
  and a single-copy `sodC` depth control. `gspec screen -d nme_sero` +
  `gspec typing` call the serogroup; `screen.json` gates FASTQ presence on
  the gene:sodC depth ratio; a W/Y call carries a `NEXT STEP` note telling an
  agent to resolve W vs Y with the synG EX7E motif. MLST/cc and allele-level
  PorA/FetA/PorB/BAST typing stay outside gspec (gMLST database / external
  finetyping pipeline).
- **MCP `typing` and `db_setup` tools.** The stdio server can now consume the
  screen table text directly (`typing`) and bootstrap/index a datadir
  (`db_setup`), so an agent can go from screening to a designation without
  shelling out. The typing result carries the same `NEXT STEP` notes as the
  CLI, including the W/Y → synG EX7E follow-up.
- **`vch_oagc` provider (V. cholerae O-antigen).** A fetch-on-demand cluster
  database: 190 OL reference loci from Murase et al. 2022 (Microb Genom
  mgen000860; NCBI BioProject PRJDB8600), fetched from NCBI efetch, plus a
  committed `ompW` species-control locus. The committed typing asset installs
  `o_group` (189 O phenotypes; O1-Inaba/O1-Ogawa fold to O1) and `species`
  (`ompW` -> V. cholerae). Many OL clusters are not serologically verified;
  `OUT` is not non-O1/non-O139, OLU loci are not yet included, and
  `ctxA/ctxB` are deliberately left to a future `vch_vf`.
- **Local `info.json` listing metadata.** A database's `info.json` may now
  declare `description` and `vendor`; `db list` and `db info` use them for
  local/curated databases instead of an empty description and the `local`
  vendor. Malformed sidecars stay typed `DBINFO_MALFORMED` errors.
- **`gspec.screen/1` per-database screening defaults (`screen.json`).** A
  database can declare its own reads/contigs thresholds; CLI flags still win,
  and a database without the sidecar behaves exactly as before. Install with
  `db build --screen`, or drop the file into an installed database directory.
- **Relative-depth presence gate for reads.** `--min-relative-depth R` and
  `--relative-to GENE` gate presence on `gene_depth / control_depth >= R`
  (default control `lpxA`); `--min-depth` adds an absolute floor. The reads TSV
  appends a `DEPTH_RATIO` column when the gate is active.
- **Curated HS45 alleles in `cje_cps`.** `HS45_2`–`HS45_5` cover the four
  distinct 89.06–93.75% alleles found in the 2026 panel, so `-I 90` detects
  them at ~100%. The panel now also ships `floors.json` (default 90%;
  `lpxA`/`HS12` 80%) and `screen.json` (MAPQ 20, depth 5, 10% lpxA ratio,
  contig merge-fragments). The 80.47% C. coli repeat remains excluded; the
  83% HS37 oxidoreductase cross-reaction is dropped by the 90% floor.

### Changed

- **`gspec setupdb` is replaced by `gspec db setup`.** Database bootstrap and
  index rebuilding sit with the other datadir operations, and the old
  top-level spelling is removed (an unknown command now). The redesigned
  command takes `--all/-a` (every installed/bundled database, never fetches
  providers), `--db/-d NAME` (repeatable; a missing provider is fetched, a
  missing bundle materialized), `--quiet/-q`, `--debug/-v`,
  `--no-bundles/-B` (skip bundle materialization), and `--json/-J` (emit the
  new `gspec.dbsetup/1` receipt on stdout with progress suppressed).
  `DATABASE_NOT_INDEXED` hints, completion, and all docs point at
  `gspec db setup`.
- **Bundled database renames: `lm_doumith` → `lmo_sero`, `vp_ok` → `vpa_ok`.**
  The old names are gone from the catalog, docs, and tests; `lmo_sero` keeps
  the Doumith serogrouping panel and `vpa_ok` keeps the V. parahaemolyticus
  O:K cluster/typing asset.
- **`gspec db list` is NAME-sorted; `-n/--name` prints names only.** The TSV,
  rich table, JSON, and MCP listing now share one global NAME order (registry,
  bundled, and local rows interleave). `gspec db list -n` emits one
  space-separated line for shell loops such as
  `for name in $(gspec db list -n); do gspec db setup -d "$name"; done`.

### Removed

- **Bundled `vc_serogroup`.** The legacy V. cholerae O1/O139 + ctxA gene
  panel is removed from the wheel and catalog; use `vch_oagc` for O-antigen
  locus typing and a future `vch_vf` for ctxA/ctxB.

All notable changes to gspec are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.6.5] - 2026-10-27

### Added

- **`cje_cps` bundled database.** The *C. jejuni* Penner capsule panel: the 36
  amplicons of the updated multiplex PCR (Poly et al. 2015, PLoS ONE
  e0144349, CC0) plus an `lpxA` species control, screenable as a gene database
  and designated by the `penner_cps` scheme (`gspec.typing/2`) covering the 35
  capsule types the paper resolves — complexes called as complexes, shared
  amplicon profiles declared as rules, every caveat carried as a note. Real
  public-domain content, so it ships in the wheel like `lmo_sero`.
- **`gspec db build NAME` with no input re-projects the installed database.**
  The curation path the databases guide promised but had no command for: edit
  `records.jsonl` (rename a gene, merge two alleles under one name, drop a
  mislabelled record), run `db build NAME`, and `sequences`/self-check/index/
  manifest follow — provenance and the typing/floors/info sidecars preserved,
  staged so a broken edit leaves the database untouched. The input-shaping flags
  are rejected in this mode (they describe a NEW database) and cluster databases
  refuse with `DB_REBUILD_CLUSTER`.
- **`gspec db info -d NAME`.** One database's provenance in one place: identity,
  install status, licence, snapshot date, build provenance, the literature its
  content came from, the intended usage recipe, and the caveats its
  interpretation depends on. It merges the provider catalog, the wheel's
  `bundled.json`, the installed manifest, and an optional `info.json` sidecar
  (so a `db build` product can carry its own references), and emits
  `gspec.dbinfo/1` under `--json`. Every catalog provider declares its own
  references and caveats in its module and every bundled panel carries them in
  `bundled.json` (24 databases in total), with the usage recipe synthesized
  from the database kind, so no database reports an empty page. On a terminal it
  prints a man-style page
  (NAME / SYNOPSIS / DESCRIPTION / STATUS / PROVENANCE / REFERENCES / CAVEATS /
  USAGE / SEE ALSO, plain text wrapped to the terminal width); piped output or
  `--tsv` keeps the stable `FIELD<TAB>VALUE` table. `cje_cps` ships its full
  record: four
  references (Poly 2015, Klena 2004, Penner 1980, Pike 2013) and seven
  interpretation caveats.
- **`gspec db rename OLD NEW`.** Re-home an installed database under a new
  name: gene databases are rebuilt from their records with `db` re-pointed
  (headers, sequences, index, manifest), cluster databases keep their locus
  artifacts byte-identical and only re-stamp the manifest. Staged like every
  other database write, so a failure leaves the source intact.
- **Interactive TSV sample rules.** Terminal TSV screening draws a full-width
  `─` rule below the header, between sample blocks, and after the final sample.
  `--noheader` suppresses only the header rule. CSV/JSON/Markdown, piped output,
  and `--output FILE` stay unchanged; rules are emitted through the progress
  bar hand-off so they never corrupt the live bar.

### Changed

- **Database naming convention.** New species databases are named with the
  genus initial plus the first two species letters (`cje_cps`, `eco_vf`), and
  genus-level databases with the first three genus letters (`shi_serotype`).
  Published names stay stable; `db rename` is the migration path.

### Fixed

- **Piped `screen | typing` progress bar stays pinned at the terminal bottom.** On a real
  terminal the batch progress bar now reserves the bottom row with an ANSI scroll region
  and draws frames there with save/restore cursor; streamed result rows from the downstream
  `gspec typing` scroll above it instead of colliding with or redrawing the bar per sample.
  Data chunks no longer stop/restart the bar, and frames update in place only on progress
  changes (no background refresh); non-TTY/recording consoles keep the existing path.
- **Database literature corrected against Crossref.** Every DOI shipped by
  `db info` now resolves to the paper it claims: the Sozhamannan 1999 citation
  said `Infect Immun 67:6215` (actually 67(10):5033-5040), and the
  Acinetobacter K/OC and E. coli K-locus providers cited the Klebsiella Kaptive
  paper as if it were their locus source — they now cite the A. baumannii CPS
  locus database update (Cahill 2022) and the EC-K-typing repository, with
  Kaptive kept only as the method.

## [0.6.4] - 2026-10-27

### Fixed

- **Batch progress vs stdout data.** The progress bar now uses the gside/gmlst
  hand-off: `transient=True`, stdout chunks go through `BatchProgress.write`
  (stop -> `sys.stdout.write` + flush -> start), and stderr notices have a
  `notice()` hand-off. The bar is inactive for a single input. On a shared TTY
  data rows no longer start inside the bar line; stdout bytes are unchanged when
  output is piped. Applies to contig batches and positional FASTQ samples;
  `db fetch` receipts use the same suspend/restore path.

## [0.6.3] - 2026-10-26

### Added

- **Complete agent JSON surface.** `gspec.report/1` params now record
  `merge_fragments`; `gspec.dblist/1`, `gspec.dboutdated/1`, and
  `gspec.datadir/1` are registered in `gspec schema`; `gspec.error/1` exposes the
  full machine-readable error-code enum.
- **MCP `db_path`.** The stdio server exposes the resolved datadir document, and
  `screen` now uses canonical snake_case parameters (`merge_fragments`,
  `min_gene_cov`, `min_gene_id`, `min_cluster_cov`). Legacy camelCase names remain
  accepted as aliases.

### Changed

- **0.6.3 is the provenance-clean republish.** 0.6.2 was uploaded manually and
  therefore has no PyPI provenance attestation; 0.6.3 is published by the GitHub
  Actions release workflow through PyPI Trusted Publishing. The historical 0.6.2
  release should be yanked/deleted in the PyPI UI.

## [0.6.2] - 2026-10-26

### Changed

- **Version-only release.** No functional changes since 0.6.1; this release aligns
  the package, pixi lock, docs examples, goldens, CITATION, and conda recipe on the
  requested 0.6.2 version and republishes the 0.6.1 hardening set.

## [0.6.1] - 2026-10-26

### Fixed

- **Fresh-install datadir bootstrap.** `gspec db list` (CLI, `--json`, and the MCP
  `db_list` tool) no longer fails with `DATADIR_NOT_FOUND` when the datadir has never
  been created: it bootstraps the resolved root and lists the catalog/bundled rows, so
  a fresh `pip install gspec` can be inspected before any database is installed.
  `gspec setupdb` likewise creates a missing datadir before materializing bundles.
  Commands that consume installed databases keep the strict `DATADIR_NOT_FOUND`
  semantics (bundled-name `screen`/`typing` still bootstrap on first use).
- **Shared-datadir writes are serialized and published atomically.** Database builds now
  write into a hidden staging directory and swap it into place only after success; a
  per-database `flock` prevents concurrent `db fetch`/`db build` writers from interleaving.
  Hidden staging/backup/lock entries are ignored by database discovery. New datadirs and
  staging directories are private (`0700`). Readers see the old database for the whole
  build, then the new one after the swap (a short rename window remains).
- **CLI flag routing.** `--all-genes` is now forwarded to the minimap2 assembly
  path, and reads-only flags (`--read-type`, `--min-breadth`, `--all-genes`) are
  usage errors on blastn/cluster modes instead of being silently ignored.
- **Fragment merging is record-aware.** The merge key now includes database,
  accession, and subject length; zero aligned lengths no longer divide by zero.
- **Cluster build rejects duplicate IDs.** Duplicate locus IDs and duplicate
  gene IDs within a locus fail `BUILD_INVALID` before any artifact is written.
- **Typing configuration is table-safe and compose-safe.** Compose schemes need
  at least one placeholder; phenotype/fallback/notes reject tab/CR/LF; malformed
  documents fail as `TYPING_MALFORMED` instead of crashing at screen time.
- **Table output is delimiter-safe.** TSV cells neutralize embedded tab/CR/LF
  (screen, reads, cluster, summary, typing, db list/search/outdated); product
  tabs and cluster DB names are rejected at build time.
- **Gene/cluster builds no longer require minimap2.** Its manifest version is
  optional; `makeblastdb_version` now records the actual makeblastdb version.
  BLAST indexes build under a temporary prefix and replace the old index only on
  success.
- **gseek parity fixes.** Missing gseek binaries map back to
  `MISSING_DEPENDENCY`/exit 3, and the minimap2 index policy cache invalidates
  when the target content changes.
- **Reads suffix consistency.** `.fastq.gzip`/`.fq.gzip` now pair correctly.
- **cluster/2 column collisions.** Schemes such as `o_group` and `o` fall back
  to full evidence prefixes, keeping every column unique.
- **Summary params completeness.** `gspec.summary/1` records `metrics`, so `-ic`
  can be reproduced from the JSON document.
- **Schema accuracy.** The never-serialized `PhenotypeDetail.winner` is omitted
  from the public cluster schema.
- **Read/metadata errors are typed.** OSError/UnicodeDecodeError in manifests,
  records, floors, features, bundled metadata, fofn, summary/typing tables is
  wrapped as the documented input/database error.
- **Archive safety.** ZIP extraction rejects escaping members and caps expanded
  size; plain-HTTP provider warnings survive `--quiet`.
- **MCP parity.** Protocol version negotiation, CSV formats, and
  `db_build` `kind`/`typing`/`floors` now match the CLI.
- **Release safety.** The release workflow now runs the full gates, `twine check`,
  and a wheel install smoke test before publishing.
- **Documentation:** new `docs/datadir.md` (+zh), complete database catalog rows,
  fixed anchors/links, historical `PLAN.md`, synced AGENTS tree, and new
  `CONTRIBUTING.md`/`SECURITY.md`/`CITATION.cff`.
- **Provider transport.** VFDB and Victors moved to HTTPS after verifying their
  endpoints; BacMet2 remains HTTP-only and keeps the always-on warning.
- **Shared setupdb locking.** `setupdb` index rebuilds now take the same per-database
  writer lock as fetch/build; gseek's index-policy cache is lock-protected and drops
  stale keys for a replaced target.
- **GFF coordinate validation.** `end < 1` and `start > end` now raise typed
  `GENE_OUT_OF_BOUNDS` instead of a pydantic `ValidationError`.
- **`db list` index visibility.** `gspec.dblist/1` entries carry `indexed`, so an
  installed-but-unindexed database is distinguishable from a ready one.
- **MCP `all_genes`.** The screen/screen_reads tools expose the reads-table flag.
- **Typing Markdown safety.** Source paths in YAML frontmatter are quoted.
- **Fuzz/CI hardening.** Added deterministic parser fuzz smoke tests and a weekly
  cache-free CI canary in addition to the release gates.

### Added

- **`gspec db path [--json]`.** Prints the effective datadir without creating it;
  `--json` emits `gspec.datadir/1` (`datadir`, `exists`, `source` = `cli|env|xdg|default`).
- **XDG Base Directory support.** Datadir precedence is now `--datadir`,
  `$GSPEC_DATADIR`, `$XDG_DATA_HOME/gspec/db` (absolute XDG only), then
  `~/.local/share/gspec/db`.

### Changed

- **gspec now uses `gseek.compat` for the engine switch.** The shared switch
  replaces gspec's duplicate mode parser and shadow fallback; legacy remains
  the default and gspec still owns its result mapping.

- **Python 3.12 is now the supported version.** Drop the 3.11/3.13/3.14
  environments from pixi/CI and align the package metadata, recipe, and docs
  with gside/gmlst (`>=3.12,<3.13`).

## [0.6.0] - 2026-10-25

### Added

- **Optional gseek engine for BLAST and minimap2.** `GSPEC_ENGINE=legacy|gseek|shadow`
  routes contig/protein screening, reads, and cluster minimap2 through
  [gseek](https://github.com/indexofire/gseek). `legacy` remains the default and is
  retained on every path; `shadow` logs coarse differences and returns the legacy
  result. gseek requires Python >= 3.12 and is available through `gspec[gseek]` or
  the pixi `default` environment.
- **FASTQ reads parity:** vfdb/card reads/1 and reads/2 are byte-identical to
  legacy on a 3.07M-pair sample. gseek 0.8.1 allows duplicate minimap2 targets
  (VFDB); the bridge uses `index="none"` for CARD's >255-character target names;
  gseek 0.9.0 skips manifest-only query record counts.

## [0.5.6] - 2026-10-20

### Added

- **Bundled `vc_serogroup`: V. cholerae O1/O139 serogrouping + ctxA toxigenicity.** A
  gene-kind bundle handed over from gside: `wbeN` (O1 wbe cluster) and `wbfR` (O139 wbf
  cluster) as an exact-set `serogroup` scheme, plus the ctxA toxigenicity marker; O1 and
  O139 exclude each other by construction, so a double call flags a mixed sample. Ships
  from the wheel with zero network (the seventh bundled database), with floors and a
  `gspec.typing/2` document.

### Changed

- **`gspec.cluster/2` TSV/CSV reshaped: per-scheme winner evidence replaces the packed
  PHENOTYPES cell and the global-best columns.** The header now derives from the typing
  document: each compose scheme's value column renders first (`SEROTYPE` — the headline
  answer leads), then every non-compose scheme carries its call plus the winning locus's
  own evidence (`O_GROUP, O_LOCUS, O_COVERAGE, O_IDENTITY, O_PRESENT, O_PARTIAL,
  O_MISSING` — the `o_group` evidence prefix shortens to `O`); `-` cells where no winner
  exists. The misleading `BEST_LOCUS`/global-evidence columns are gone (they described
  whichever locus of either family ranked first), and the JSON `phenotypes` map gains
  additive `winner_*` fields (`winner_locus`, `winner_coverage_pct`, `winner_identity_pct`,
  `winner_present`, `winner_partial`, `winner_missing`). Amendment of a contract shipped
  in 0.5.5 days earlier with no downstream adoption; `/1` and `gspec.typing_result/1`
  outputs are byte-frozen.

## [0.5.5] - 2026-10-13

### Added

- **`gspec.cluster/2` — multi-scheme cluster output.** A cluster database whose typing
  document holds more than one scheme now renders `gspec.cluster/2`: same body as /1,
  `best` drops its phenotype fields, and each file gains `phenotypes: {scheme: SchemeCall}`
  in document order — compose schemes (e.g. `"{o_group}:{k_group}"`) render from sibling
  calls, and schemes evaluate even without a best call. TSV/CSV swap PHENOTYPE for a packed
  PHENOTYPES column (`o_group=O3;k_group=K6;serotype=O3:K6`); MD mirrors it plus per-scheme
  lines. Untyped and single-scheme databases keep byte-identical `gspec.cluster/1`.
  /2 builds guarantee globally-unique gene ids (collision-aware
  /gene→locus_tag→`locus:id@start` resolution at build time). Registered as
  `gspec schema cluster2`.

- **Bundled `vpa_ok`: V. parahaemolyticus O:K serotyping, one scan.** The wheel now ships a
  typed cluster bundle (six bundles total; ~7.9 MiB committed artifacts) built from the
  vpasero OAgc/CPSgc reference loci (195 loci, MIT): `pip install gspec` →
  `gspec screen genome.fna --db vpa_ok` auto-materializes with zero network and renders
  `gspec.cluster/2` with `o_group`, `k_group`, and the composed `O:K` serotype
  (RIMD 2210633 → O3:K6). Kind-aware cluster-bundle materialization replays the same
  cluster build entry `db build` uses — bundle ≡ build, byte-identical `sequences` +
  `features.json` (regression-locked). Coverage floors calibrated over a 14,801-genome
  corpus against Kaptive-style references: 90% coverage / 95% identity (O agreement
  89.08%, K 82.91%, true cross-calls 29/29,602 calls); the HARD-locus matrix is committed
  (`scripts/vp_rules_matrix.tsv`) and `scripts/generate_vp_typing.py` regenerates the
  typing asset reproducibly.

- **Bundled-database policy (AGENTS.md §6) with a mechanical 30 MiB budget guard** —
  license gate (PD/Apache/BSD/MIT only) + size gate enforced by `tests/test_bundled.py`;
  growth tiers documented (split a `gspec-data` wheel past the budget rather than inflate).

### Changed

- **CLI migrated from typer to click 8.5.** Same flags, exit codes, envelopes, and stdout
  bytes on every gspec-owned surface; a net dependency diet (typer/shellingham/annotated-doc
  out, click in). Framework-rendered help is now plain click, and shell completion moved
  from typer's `--install-completion`/`--show-completion` flags to the
  `_GSPEC_COMPLETE=bash_source` env-var activation model (bash/zsh/fish; docs updated).

- **`gspec db list`: DESCRIPTION now precedes PROVIDER** (TSV and the rich table), and the
  rich table renders with uniformly thin rule lines (was a heavy header separator).

- **`upec_expec_vf` no longer rides the wheel** — it returns to pure fetch-on-demand in
  the provider catalog; the sanctioned bundled set is `ecoh`, `eco_dec`, `lmo_sero`,
  `ncbi`, `resfinder`, `vpa_ok`.

## [0.5.4] - 2026-10-03

### Added

- **Rich progress bar on long batch runs** (stderr only; modeled on the gmlst UX).
  Multi-file contig screening, the positional-FASTQ wildcard batch, and
  `gspec db fetch all` now show a spinner + bar + M/N + percent + elapsed bar on an
  interactive stderr, with the description tracking the current file/sample/database and
  replacing the per-file stderr notes while it runs. Under `--quiet` or a non-TTY stderr
  (pipes, CI) the bar is disabled and today's plain notes print byte-identically; stdout
  data streams are untouched in every case (the bar never captures stdout — rich's Live
  redirection is pinned off), so output bytes are identical with the bar on or off.

## [0.5.3] - 2026-10-03

### Added

- **Build-time exact-duplicate dedup for gene databases.** `gspec db build` (CLI and MCP)
  and bundled materialization now drop records whose `(gene, sequence)` pair repeats an
  earlier one — the FIRST copy is kept, a stderr note counts the drops when not
  `--quiet`, and the build receipt gains an additive `duplicates_dropped` field (omitted
  when 0, so no-duplicate receipts stay byte-identical). Records with identical sequences
  under DIFFERENT gene names are kept (possible aliases); the provider fetch pipeline is
  untouched (it already deduplicates upstream).

### Fixed

- **Bundled `eco_dec` regenerated 17 → 16 records (the 26ECO0094 `sth` divergence).**
  The panel carried `estA3` (M18346.1) and `estA4` (J03311.1) as byte-identical 219 bp
  `sth` sequences, so reads mode — which aggregates per record — reported two `sth` rows
  while the blastn contig path's `-culling_limit 1` kept one. Build-time dedup drops the
  `estA4` copy; both surfaces now agree on the single `estA3` `sth` row (verified on
  26ECO0094 reads and assembly; `astA`/`uidA` unchanged).

### Docs

- Audited docs refresh (no behavior change): README and FAQ now state the shipped
  stance — the abricate-compatible contig surface is a frozen baseline and the parity
  harness is a regression reference, not a release gate; the false "nothing is bundled"
  claims in FAQ/installation are replaced with the six in-wheel audited bundles
  (materialized on first use). The `gspec typing` TSV column order in every example is
  corrected to `FILE SCHEME PHENOTYPE GENES CONFIDENCE SCORE RUNNER_UP NOTES`; summary
  examples now paste the real default `+`/`-` cells; schema rosters add `floors`
  (eleven documents) and the `gspec.dblist/1` field table gains `kind`; the database
  catalog is described as its real 21-row self (12 gene + 7 kaptive cluster + the
  `eco_dec`/`lmo_sero` bundles); the quickstart gains a "Type your samples"
  tutorial (two-stage designation, the screen|typing pipe, wildcard-FASTQ auto-pairing)
  and uses `gspec setupdb` as the bootstrap path; `gspec screen` docs list
  `--min-identity`/`-I` and `--min-mapq`/`-M`; the `gspec db build` reference lists
  `--kind`/`-k`, `--typing`/`-T`, and `--floors`/`-F`. New FAQ entries: two-stage
  typing designation, per-gene identity floors (the `pic` case), wildcard-FASTQ
  auto-pairing. All fixes applied to the English pages and their `.zh.md` mirrors; all
  replacement examples re-run against the real CLI.

## [0.5.2] - 2026-10-03

### Added

- **Per-gene identity floors for reads-mode presence (`gspec.floors/1`) — the db-driven
  fix for the 26ECO0084 `pic` SPATE false positive.** A gene database may carry an
  optional `floors.json` sidecar declaring a minimum alignment identity (%) per gene:
  in reads mode, alignments to a floored gene below its floor are dropped BEFORE
  aggregation, so breadth is recomputed from the surviving rows (a ~86.6%-identity,
  97.59%-breadth SPATE homolog collapses below the presence threshold instead of
  over-calling `pic`, matching the blastn contig verdict). **Strictly opt-in via
  DATABASE metadata, not a CLI change**: a database without the sidecar screens
  byte-identically to before, existing databases need nothing, and the blastn contig
  path never reads floors (`--minid` already gates it). Floors compose conjunctively
  with `gspec.reads/2` `--min-identity` (a row must clear both); `gspec.reads/1`
  output shape is untouched (presence/breadth changes only for floored genes). New
  module `gspec.gene_floors` (model registered as `gspec schema floors`), `gspec db
  build NAME.fa --floors FILE` (gene builds only; cluster inputs reject it) installs a
  validated copy — every listed gene must exist in the FASTA (`FLOORS_UNKNOWN_GENE`),
  values in [0, 100] and structure per the schema (`FLOORS_MALFORMED`); dropping the
  file into an existing db directory works too. The bundled `eco_dec` now ships
  `{"genes": {"pic": 90.0}}` (true `pic` ≥95%; `astA` deliberately unfloored — true
  alleles at 90.4–91% leave no margin), materialized with the bundle; MCP `screen_reads`
  inherits the gate through the shared use-case.

- **Bundled `lmo_sero`: Listeria monocytogenes serogrouping (Doumith 2004) — the sixth
  bundled database.** Five markers extracted from public-domain INSDC records (`prs`,
  `lmo0737`, `lmo1118`, `ORF2819`, `ORF2110`; strand-corrected, `lmo0737` verified against
  EGD-e) behind the `gspec.typing/2` scheme `doumith_serogroup` (95/95 floors, `prs`
  control gene, cutoff 1.0 / margin 0.0). Rules follow Doumith's multiplex-PCR table
  (IIa = 1/2a·3a, IIc = 1/2c·3c, IIb = 1/2b·3b·7, IVb = 4b·4d·4e) extended with Huang
  2011's 4b variant (`IVb-v`, declared before `IVb` so an lmo0737-carrying 4b profile
  resolves to the variant); fallback `untypeable (4a/4c, atypical profile, or non-Lm
  Listeria)`. Materializes on first screen like every bundle (zero network);
  `tests/test_lmo_sero.py` pins the synthetic marker-subset matrix, the control gate,
  the two-stage golden, and the bundled integration — the bundled roster grows to six
  (discovery, red-flag scan, `db list`, and `setupdb` pins updated). Uppercase gene ids
  (`ORF2819`/`ORF2110`) now ride a shipped database, locking that build/screen/typing
   carry them verbatim.

## [0.5.1] - 2026-10-03

### Added

- **Illumina FASTQ wildcard support: `gspec screen -d eco_dec *.gz` screens a shell glob
  of reads without `--r1`/`--r2`** (rightsholder batch workflow). When every positional file
  is FASTQ — a `.fastq`/`.fq` (± `.gz`) extension, or content sniffed as FASTQ when the
  extension is ambiguous (via the existing `detect_read_kind`; known contig extensions and
  garbage content keep today's contig pipeline untouched) — the command enters reads mode
  and auto-pairs samples from filenames (`gspec.readpairs`, new): mate markers `_R1_001`/
  `_R2_001` (bcl2fastq; an `_L00x` lane tag stays in the sample key), `_R1`/`_R2`, `_1`/`_2`,
  `.1`/`.2`, all case-insensitive, longest suffix first, extensions `.fastq`/`.fq` ×
  `.gz`/`.bz2` stripped before matching. The document carries one `files[]` entry per sample
  (`reads[]` holds the sample key; per-gene metrics union over the sample's lanes; samples
  sorted lexicographically). A file whose mate is missing, or with no detectable marker,
  screens single-end with a quiet-respecting stderr `WARNING: no mate found for X —
  screening single-end` — a warning, never an error. Duplicate identical basenames merge as
  extra lanes of one sample. Mixing FASTA and FASTQ positionals is a usage error naming the
  reads files; the reads-mode guards fire as on `--r1`/`--r2` (`--minid`/`--mincov`,
  `--merge-fragments`, ... rejected), while `--min-identity`/`--min-mapq` now work on this
  path (gspec.reads/2). `--read-type` keeps
  the content-based preset resolution (`sr` for FASTQ). **`--jobs` is legal on this path
  only** (the `--r1`/`--r2` single-sample invocation keeps the frozen rejection): samples
  screen concurrently through a ThreadPoolExecutor whose positional yields keep output in
  sample order byte-identical to `-j 1` (a failing sample raises at its position; the
  `--jobs × --threads` oversubscription stderr note and the `--jobs >= 1` validation mirror
   the contig path). **Output defaults to streaming tsv on this path**: the `#SAMPLE` header
   leads, then each sample's gene rows land the moment its screening completes (`--format
   csv` is the comma spelling), so a terminal shows per-sample results as they arrive; json
   stays the opt-in single document written at the end (`--format json`; since the same
   cycle's format-unification it is the opt-in on the `--r1`/`--r2` path too — see Changed).
   md emits
  a static frontmatter first (no run totals on this path — totals live in the JSON
  document; the `--r1`/`--r2` render keeps its `files:`/`genes_found:` frontmatter
  unchanged) then one `## <sample>` section per completed sample, head-of-line in sample
  order under `--jobs`; `--output` writes the streamed chunks incrementally, so a
  mid-batch failure persists samples 1..k-1 (tsv/md) and nothing at all (json). The
  single-sample `--r1`/`--r2` path, the blastn contig path, and
  the explicit `--aligner` routings are unchanged.
- **`gspec typing` closes every TSV/MD row with a `GENES` column and `gspec.typing_result/1`
  gains the additive per-file `genes` list** (schema stays `/1`; additive field, the
  0.5.0 shape unchanged otherwise): the FILE's present gene names — the folded best hits the
  designation ran on — sorted alphabetically and `;`-joined, repeated on each of the FILE's
  scheme rows so each call is auditable against the hits that drove it. JSON carries the same
  list as `files[].genes`.
- **`gspec summary` reads its report table from stdin** — the pipe twin of `gspec typing`:
  `gspec screen -d eco_dec *.fna --quiet | gspec summary` summarizes the batched screen
  output straight off the pipe (a piped table is one input, so dutch mode applies — one row
  per FILE value, byte-identical to summarizing the `-o`-written table). Stdin is read
  whenever stdin is not a terminal; a bare invocation at a terminal keeps printing help;
  `gspec summary -` is the explicit stdin marker (reads until EOF even under a terminal);
  mixing `-` with file arguments is a usage error; non-UTF-8 stdin is the `SUMMARY_MALFORMED`
  envelope naming `-`. The flag-but-no-file invocation (`summary --quiet` with a pipe) now
  reads stdin instead of the former USAGE_ERROR.

- **`--db` now also answers to the word-style alias `-db`** (on `gspec screen` and
  `gspec db search`): `-db eco_dec` parses exactly like `--db eco_dec`, matching the
  tar-style single-dash habit that previously misparsed as `-d b` + a positional. The
  space-separated form is the supported one — click binds an attached `-dbeco_dec` to
  `-d` with value `beco_dec` (the original failure), which the new guard below catches.

### Fixed

- **A positional argument that names a known database but is missing on disk now fails with
  a targeted usage error (exit 2)** instead of the generic INPUT_NOT_FOUND (exit 5) plus a
  starved downstream pipe: `gspec screen -d b eco_dec X.fna` (the stripped `-db` misparse
  shape) reports `input file not found: 'eco_dec' — it is a database NAME; screen takes
  databases via --db/-d/-db (e.g. --db eco_dec), positional arguments are genome files`.
  Database names are matched against the provider catalog, bundled wheel content, and
  installed datadir databases; ordinary missing files keep today's INPUT_NOT_FOUND.

### Changed

- **Breaking: `gspec screen` reads mode now defaults to streaming tsv on EVERY path** —
  `--r1`/`--r2` and `--aligner minimap2` join the positional wildcard (and the blastn contig
  path) with tsv as the human default; json/md are the explicit agent opt-ins. tsv is the
  human default on every surface; json (`gspec.reads/1`/`2`) and md are the opt-ins for
  agents. The default output is the same streaming `#SAMPLE` table the wildcard emits (one
  chunk for the single sample; preamble + chunk compose exactly the buffered render);
  `--format csv` is the comma spelling, `--format json`/`--format md` unchanged. The former
  reads json default shipped ≤0.5.0 — invocations that relied on it must now pass
  `--format json` (the tsv/csv reads-mode usage rejection is gone with it). The MCP
  `screen`/`screen_reads` tools are unchanged: they pass `format` explicitly and still
  return json by default (the agents' surface).

### Added

- `gspec summary --coverage` / `-c`: cells show %COVERAGE values (`;`-joined), reproducing the
  classic abricate `--summary` cell shape byte-for-byte (the parity harness now runs in this
  mode). `-ic` combines both metrics: each hit renders `identity/coverage`. `gspec typing` TSV/MD: the `GENES` column moved to follow `PHENOTYPE`
  (was last; additive JSON `files[].genes` unchanged).

### Changed

- **Breaking**: `gspec summary` default cells are now the presence call (`+` / `-`) instead of
  %COVERAGE values — pass `--coverage` to restore the previous cell shape.

### Changed

- **Project stance**: from v0.5.0 onward gspec pursues its own contract — abricate parity is no
  longer a design goal. The contig TSV stays a frozen historical baseline (kept for existing
  pipelines); the parity harness is a regression reference, not a release gate. New surfaces may
  diverge from abricate by design. (AGENTS.md updated accordingly.)
- Reads tables: the default lists present genes only (`--all-genes` / `-A` adds absent
  calls) and the last column is `PRODUCT` (the `RESISTANCE` column is dropped from reads
  tables; the contig table keeps it).

### Fixed

- **Reads-mode breadth accuracy (26ECO0071 astA)**: minimap2 now always runs with `--cs`
  and the `sr` preset carries `-k11 -w6 -B2`. Two stacked defects silently dropped
  diverged-allele genes from FASTQ screening (the assembly/BLAST path found astA, reads did
  not): (1) the stock `sr` seed (k=21) finds no exact run on a ~90%-identity 117 bp gene —
  zero alignments regardless of scoring; (2) minimap2's no-CIGAR mode emits clipped
  alignment coordinates (57% vs 100% breadth on the same data). Presence calls and typing
  inputs derived from reads screening change accordingly; the reads goldens were regenerated
  deliberately.

## [0.5.0] - 2026-10-02

### Breaking

- **`--format md` now streams per file, and the Markdown layout lost its run totals (MD goldens
  and docs regenerated).** The Markdown frontmatter was dynamic — `files:`/`hits:` counts (and
  the cluster report's all-files summary table) only exist once every file has screened, which
  forced the renderer to buffer the whole document until the end. The frontmatter is now STATIC
  metadata only (`schema`, `tool`, `created_at`, `db`, thresholds — everything knowable before
  file 1): it prints first and each file's section (heading, table, merge-fragment lines; on
  cluster databases the file's own summary row plus its gene table, replacing the global summary
  table) prints the moment that file completes — head-of-line in input order under `--jobs`,
  exactly like the tsv rows, with `--output` flushing per chunk. Run totals now live only in the
  JSON document (`gspec.report/1` `files[]`/`hits`, `gspec.cluster/1`), which stays a single
  buffered document by design. Update any parser that read `files:`/`hits:` from Markdown
  frontmatter or expected the cluster summary table above the sections; per-file content is
  unchanged byte-for-byte. Reads-mode Markdown (one document per run by construction) and
  `gspec typing`'s Markdown are unchanged.

- **`gspec screen --db` is now required (no default).** The silent `ncbi` default could
  auto-materialize a bundled 8.4k-record database as a hidden side effect of a bare
  `gspec screen contigs.fa`; a screen now refuses to run (typer usage error, exit 2) until
  `--db NAME` is given explicitly. The MCP `screen`/`screen_reads` tools mirror the change:
  `db` moved into each inputSchema's `required` array (default removed), and an absent
  `db` returns the `gspec.error/1` USAGE_ERROR envelope. Update any invocation that relied
  on the default.
- **`gspec screen` no longer embeds phenotypes — designation moved to the new `gspec typing`
  command (one-cycle revert; the embedded surfaces never released).** Screening a typed gene
  database is now pure gene detection, byte-identical to screening an untyped one in every
  format: the earlier-this-cycle `PHENOTYPE` column on the report TSV/CSV, the
  `files[].phenotypes` object of `gspec.report/1`, and the Markdown phenotype lines are all
  gone (the typing engine itself — rules, schemes, gates, compose — is unchanged, and
  `typing.json` still ships with databases). The reads-mode guard that rejected typed gene
  dbs (`gene-path typing is contig-mode only`) is gone with it: `--r1/--r2` and
  `--aligner minimap2` screen typed gene databases like any other. The cluster path is
  untouched — typed cluster databases keep their integrated designation (the
  `gspec.cluster/1` phenotype block and the typed-only TSV `PHENOTYPE` column). The MCP
  `screen` tool returns the pure report on typed gene dbs (a typing MCP tool is future
  work). If you consumed `files[].phenotypes` from pre-release builds, switch to
  `gspec typing` (below).

### Added

- **`gspec typing RESULT.tsv [RESULT2.tsv ...]` — designation from screen results (the
  rightsholder's two-stage CLI design).** Stage 1: `gspec screen -o result.tsv --db NAME`
  detects genes; stage 2: `gspec typing result.tsv` reads the gspec/abricate screen table
  (TSV or auto-detected CSV, several tables merge by their FILE column), resolves NAME from
  the rows' shared `DATABASE` column under `--datadir` (bundled databases still materialize
  on first use), folds every `(FILE, GENE)` to its best row by `(%IDENTITY, %COVERAGE)`
  (first row wins ties — the same per-gene fold the report hits received), and runs the
  existing typing engine over each FILE's genes. Output: default TSV with columns `FILE`,
  `SCHEME`, `PHENOTYPE`, `CONFIDENCE`, `SCORE`, `RUNNER_UP`, `NOTES` (ambiguous calls
  render `-` and carry the candidate pair in NOTES; streamed per input file), `--format
  json` as the new versioned **`gspec.typing_result/1`** document (`{schema, tool,
  created_at, source, db, files[].phenotypes}` — full score breakdowns, introspectable via
  `gspec schema typing_result`, also registered in the MCP `schema` tool), and
  `--format md` (frontmatter + the same seven-column table); `-o FILE`/`-q` behave as
  everywhere. Typed errors: mixed `DATABASE` values `DATABASE_MISMATCH`, a table with no
  data rows `TYPING_NO_DATA` (a screened-no-hits file has no rows — the database is only
  knowable from them), a database without a `typing.json` `TYPING_NO_SCHEME`, and a cluster
  database `TYPING_CLUSTER_DB` (its typing is integrated in `gspec screen`). Equivalence is
  locked end to end: the DEC matrix, serotyping fixtures, and the bundled `eco_dec`
  assert the command's calls equal the calls the inline engine produced before the move,
  with new goldens (`typing_markers.*`, `typing_serotyping.tsv`, `eco_dec_typing.tsv`).
  The table also arrives on stdin: `gspec screen 1.fna --db NAME | gspec typing` types the
  piped output with no file arguments (stdin must not be a terminal — a bare invocation at
  a terminal still prints help), the explicit `gspec typing -` marker reads stdin even
  under a terminal (until EOF), mixing `-` with file arguments is a usage error (v1:
  either stdin or files), a piped table's JSON `source` renders as `["-"]`, and an empty
  pipe is the usual `TYPING_NO_DATA` naming `-`. The three delivery forms (file, `-`,
  pipe) are locked byte-identical.
- **Short single-dash aliases for every CLI option (rightsholder UX directive).** Each option
  on every command now pairs a short form with its long form — `--help`/`-h` style, e.g.
  `gspec screen contigs.fa -d ncbi -f json` for `--db ncbi --format json`. Letters follow the
  first-letter convention with uppercase on collision (`--db`/`-d` vs `--datadir`/`-D`;
  `--minid`/`-i` vs `--min-identity`/`-I`), mnemonics where the first letter is taken
  (`--min-gene-cov`/`-g`, `--read-type`/`-x`, `--r1`/`-1`), and `-v` for `--debug` (verbose).
  Deliberate exceptions: boolean negative halves stay long-only (`--no-merge-fragments`) and
  the typer-managed completion flags are untouched. Long forms are unchanged and remain the
  documented canonical spelling; a regression test walks the built command tree proving every
  option has a unique per-command short and byte-compares short vs long invocations.
- **`gspec screen --output PATH` writes the report to a file (all engines, including
  reads mode).** The file opens on the first output byte — truncating any existing file
  (v1 overwrite semantics, never append) — every streamed chunk is flushed, and stdout
  then carries no data (stderr diagnostics unchanged). An in-batch failure on file *k*
  leaves files 1..*k-1*'s already-streamed output persisted in the file (or printed, on
  stdout) before the typed error envelope and documented exit code; a run failing before
  any output (usage/dependency/db errors) creates no file.
- **Per-file streaming emission for tsv/csv.** `gspec screen` (blastn gene path and
  cluster path) now emits results in input order as each file completes instead of
  buffering everything until the end: the TSV/CSV header prints once screening starts and
  each file's rows print the moment its file finishes — head-of-line under `--jobs N > 1`
  (file *i* waits for 1..*i*, so output bytes stay identical to sequential runs).
  Markdown sections are computed per file but the document (frontmatter totals) is emitted
  once at the end; JSON stays a single buffered document. Chunk concatenation is
  byte-identical to the former buffered render — goldens and abricate parity are
  untouched. The use-cases gained an optional `emit: Callable[[str], None]` sink (default
  `None` = buffered return exactly as before, so MCP and library callers are unchanged).

- **Bundled databases — four audited provider snapshots join `eco_dec` in the wheel
  (five bundles total).** `ncbi` (8373 records, public domain), `resfinder` (3206,
  Apache-2.0), `ecoh` (597, BSD-3-Clause), and `upec_expec_vf` (77, MIT) now ship under
  `src/gspec/data/dbs/<name>/` as point-in-time snapshots produced by the `db fetch`
  provider pipeline itself (gspec/v1 headers; snapshot date recorded in `bundled.json`
  as `snapshotted`, the metadata model's new field). `db fetch <name>` remains the
  fresh-upstream update path for all four: it re-downloads the latest upstream content
  and (with `--force`) overwrites the materialized datadir copy, whose manifest then
  drops the `bundled` source stamp; a regression test pins the snapshot↔fetch
  byte-identity for `resfinder` against a committed copy of the exact upstream archive,
  and the provenance guard now scans ALL five bundles' headers for `VF*`/`VFDB`/`ARO:`
  markers. `db list` merges registry-and-bundled names into ONE bundled-section row
  (STATUS `bundled` → `installed (N)`; JSON `source: "bundled"`); registry rows for
  non-bundled providers stay byte-identical. Wheel size 170 KiB → 1.5 MiB (+1.3 MiB for
  the four snapshots; their `sequences` are ~13 MiB uncompressed). `db outdated` stays
  manifest-based (bundled-vs-upstream staleness comparison is future work).
- **Bundled databases — `eco_dec` ships install-time ready (zero-network first use).**
  A new mechanism (`gspec.bundled`) lets license-clean, public-domain databases ride the
  wheel under `src/gspec/data/dbs/<name>/` (`sequences` + optional `typing.json` +
  `bundled.json` metadata: name, description, vendor, dbtype). The first database to use
  it is `eco_dec`: the 17-record diarrheagenic E. coli marker panel with the dual-scheme
  `gspec.typing/2` designation (gb4789_6 + risk_monitoring) — after the 2026-10 provenance
  audit re-sourced all records to NCBI/DDBJ primary submissions. When `--db` names a
  bundled database that is absent from the datadir, the screen path materializes it first
  (one quiet-respecting stderr note, then the standard gene-build pipeline: records.jsonl,
  gspec/v1 sequences, BLAST index, typing copy, manifest stamped with the additive
  `source: "bundled"` field); a completely missing datadir is bootstrapped on this path
  only. `gspec setupdb` materializes every bundled database alongside indexing; both paths
  are idempotent (no-op once the manifest exists). `db list` gains a bundled section
  between the registry rows and local extras on all four surfaces (TSV, rich table,
  `--json`, MCP `db_list`): STATUS `bundled` before materialization, `installed (N)`
  after, JSON `source: "bundled"` — registry and local rows stay byte-identical. Wheel
  size 159 KiB → 170 KiB (+11 KiB for the panel).
- **DEC dual-scheme designation + the `requires_any` exact_set primitive.** The
  diarrheagenic E. coli placeholder is replaced by the real designation as TWO schemes over
  one gene database (`tests/data/typing/schemes/dec.json`, the typing/2 multi-scheme
  showcase): `gb4789_6` (GB 4789.6-2016 panel semantics — EAEC is any-of aggR/pic/astA)
  and `risk_monitoring` (最新食品安全风险监测方案 — aggR mandatory), both exact
  semantics (cutoff 1.0, margin 0.0) with the `uidA` control gene, the `non-DEC` fallback,
  and one severity-ordered rule ladder (EHEC > STEC/EPEC > ETEC > EIEC > EAEC; hybrids
  surface as the runner_up; `EPEC_atypical` declared after EHEC/STEC so stx+ isolates never
  land there). To encode it, `exact_set` rules gained an optional `requires_any` any-of
  gate (satisfied iff all `requires` present AND, when the set is non-empty, at least one
  `requires_any` present AND no `excludes` present; `requires` is now optional when
  `requires_any` carries the constraint; the three sets must be pairwise disjoint and not
  all empty — `TYPING_MALFORMED` otherwise; additive within typing/2, no schema bump).
  The synthetic fixture `dec.fa` carries all 14 gene names plus duplicate pic/sth records
  mirroring the rightsholder db (duplicate records collapse by gene name:
  `-culling_limit 1` keeps the best subject, the engine folds one call per name). The
  definitional matrix is locked end to end — including the headline divergence
  (pic+astA+uidA → EAEC under gb4789_6, non-DEC under risk_monitoring, golden
  `gene_dec_pic_astA`) — and hybrid severity ties (stx2a+escV+aggR → EHEC with EAEC at
  1.0 as runner_up). No output-schema, TSV, or parity changes.
-   **typing/2 cycle complete — the scheme cookbook (stage 3)**, consolidating the typing/2
  story: stage 1 promoted the typing document to `gspec.typing/2` named multi-scheme
  documents (a `/1` document degrades to one anonymous `default` scheme; gene-kind builds
  gained `--typing`, one call per scheme — first keyed into gspec.report/1's phenotypes
  object, later moved to the `gspec typing` command), stage 2 added the six rule/scheme
  primitives (entry below), and stage 3 proves the framework encodes real designation
  schemes: six researched schemes as validated example documents with synthetic marker
  fixtures in `tests/data/typing/schemes/`, each self-checked end to end by the new
  `test_typing_schemes*.py` suites (build fixture db → screen → asserted phenotype calls)
  with goldens for one representative call per scheme (doumith 4b, shigella mixed, the
  vp O:K compose, cholerae inaba). The cookbook: the complete Doumith Listeria table
  (Doumith et al. 2004, incl. the 4b*/IVb-v1 HGT caveat falling back to NT), a
  ShigaTyper-semantics Shigella/EIEC skeleton (Wu et al. 2019: ipaH_c control, wzx
  unique-group mixed calls, sonnei form I/II with the exact-tie ordering, the lacY EIEC
  approximation with the S. boydii 9/15 exemptions), the meningotype serogroup panel
  (Mothershed et al. 2004 + the synG EX7E allele-probe trick at identity_floor 99.5),
  the Vibrio parahaemolyticus O/K Kaptive pattern (van der Graaf-van Bloois et al. 2023:
  cluster_match bands, the O3/O13 combined label, OUT/KUT fallbacks, per-scheme databases
  — a cluster db carries exactly one scheme), V. cholerae O1/O139 + Ogawa/Inaba (wbeT
  single-SNP allele floor, the negative-wbeT Inaba rule, Hikojima not determinable, the
  wbfZ junction-gene trap note), and a documented DEC placeholder awaiting the
  rightsholder's curated panel. New bilingual docs page `docs/typing.md` / `typing.zh.md`
  (framework reference, primitive tables, the cookbook with citations, the allele
  probe-trick section and its future allele_match successor, calibration pointer), wired
  into mkdocs nav (EN + zh), the doc indexes, and the databases pages. No schema, output,
  or TSV parity changes; parity 15/15 + summary 6/6 unchanged.
- typing/2 stage-2 rule primitives for declarative phenotype scoring (additive; existing
  rule semantics, outputs, and goldens untouched): the `exact_set` rule (deterministic
  boolean gene-set match with `requires`/`excludes` and 90/90-default identity/coverage
  floors — a 1.0 tie involving a satisfied exact_set resolves by declaration order
  instead of the ambiguity margin), optional `coverage_floor` on `weighted_genes` and
  `exact_set`, scheme-level `control_gene` (absent control gene zeroes the scheme to its
  fallback with a "control gene absent" note), scheme-level `unique_group` +
  `mixed_phenotype` (multiple present group genes call the mixed phenotype with the pair
  in `ambiguous`), `compose` schemes rendering `"{o_group}:{k_group}"` from sibling
  schemes' calls (fallback strings flow through; an ambiguous ingredient yields a null
  composition carrying that ingredient's variants), and rule-level `notes` surfaced
  verbatim on winning phenotype calls. All new fields validate (`TYPING_MALFORMED`,
  unknown gene references `TYPING_UNKNOWN_GENE`); rule models split into
  `gspec.typing_rules` and the decision layer into `gspec.typing_decide` at the 250-LOC
  ceiling.
- `gspec db list` renders a styled rich table (title "Databases"; cyan Provider, status-tinted
  Status, yellow DBTYPE columns) when stdout is an interactive terminal. Piped or redirected
  output keeps the byte-identical TSV, and `--json` is unchanged.
- Provider license metadata surfaced in `gspec db list --json` (`license` per provider when
  pinned) and stamped into the build manifest (card, vfdb, ecoli_vf, kaptive).
- `vendor` field in `gspec.dblist/1` entries: the upstream maintainer organisation behind
  every provider (NCBI, DTU CGE, Kaptive (klebgenomics), ...). Additive; `name` still
  carries the database name passed to `--db`.

### Changed

- Uniform help-on-bare: commands that require input now print their full help when
  invoked with no arguments at all — `gspec screen`, `summary`, `schema`, `db`,
  `db fetch`, `db install`, `db build`, `db search` (typer `no_args_is_help`). The
  help exits 2, the same code the bare root app has always used under click's
  no-args-is-help semantics (recorded reality; the pre-change bare `screen`/`summary`
  also exited 2, but with a `gspec.error/1` envelope instead of help, and bare
  `schema`/`db install`/`db build`/`db search` raised click missing-argument errors).
  Invocations with flags present but input missing keep their typed usage-error
  envelopes (exit 2). Commands valid with no arguments (`mcp`, `setupdb`, `db list`,
  `db outdated`) are unchanged. Breaking for `db fetch`: an omitted NAME no longer
  installs the default set — the default-set download is now explicit
  (`gspec db fetch all`, same DEFAULT_DBS order and receipts; bare fetch prints help,
  and `db fetch --flags` without a NAME is a typed usage error), because a bare
  invocation silently starting a multi-database download was a footgun. The MCP
  `db_fetch` tool aligns: `name` is required and accepts the literal `all`. Docs
  updated in step (EN + zh); no output schemas or goldens changed.

- Terminology sweep after the NAME/PROVIDER column split: user-facing text now reserves
  PROVIDER for the upstream maintainer organisation and consistently calls the `--db`
  value the database NAME. `gspec db fetch` help reads "Fetch and build database(s)"
  with a "Database name" `[NAME]` argument help, `gspec db list` help reads "List known
  databases (NAME, upstream PROVIDER) and their installed state", the `db` group help
  says "database fetch" (was "provider fetch"), `db install` help says "no database
  names" (was "no provider IDs"), and the MCP `db_fetch`/`db_list` tool descriptions use
  database-name phrasing. The unknown-name error from `gspec db fetch` / the `db_fetch`
  tool now reads `unknown database: NAME (available: ...)` with context key `db` (was
  `unknown provider: ...` with context key `provider`); the error CODE stays `USAGE_ERROR`.
  Docs updated in step (EN + zh). No flags, output schemas, exit codes, or internal
  identifiers changed; the `gspec.dblist/1` `providers` array key is untouched.

- `gspec db list` TSV header is now `NAME PROVIDER STATUS DBTYPE DESCRIPTION`: the old
  PROVIDER column actually held the database name users pass to `--db`, so it is renamed
  NAME, and a new PROVIDER column names the upstream maintainer organisation (the `vendor`
  above). Breaking for TSV consumers (header change, 4 → 5 columns); the rich table gained
  the same NAME/PROVIDER split and `gspec.dblist/1` `name` is unchanged.

- card and vfdb unbundled to download-on-fetch providers (license compliance: their
  non-commercial upstream terms — McMaster's for CARD, CC BY-NC for VFDB — are incompatible
  with redistribution inside the MIT-licensed wheel). `ecoli_vf` pins its true license
  (`CC BY-NC 4.0 (VFDB-derived content)` — the repo is labeled Apache but its README states
  the content is taken from the VFDB). The bundled-snapshot archives, the snapshot-first
  install path, the monthly snapshot-refresh CI workflow, and the `snapshot-update` /
  `stale+snapshot-update` `db outdated` statuses are gone; `db outdated` now reports `ok`
  or `stale` only.
- Kaptive cluster providers renamed/expanded to the seven official Kaptive v3 install
  keywords — `kpsc_k`, `kpsc_o`, `kosc_k`, `kosc_o`, `ab_k`, `ab_o`, `ecoli_kps`
  (K. pneumoniae species complex K/O, K. oxytoca species complex K/O, A. baumannii K/OC,
  E. coli group 2+3 capsular polysaccharide loci) — each sourcing its raw GenBank file
  from `main` of the actively curated per-species upstream repos
  (klebgenomics.github.io/Kaptive/db/overview.html#available-databases), so fetches track
  current curation instead of the frozen v2.0.9 archives the four old providers pinned.
  Still GPL-3.0 download-on-fetch, never bundled; manifests record the new source URL,
  license, and citation note (Kaptive/Wyres et al. 2020). The upstream `.toml`
  identity-threshold metadata is not fetched in v1 (a future `typing.json` source).

### Removed

- `gspec db fetch --from-source` flag (meaningless now that no bundled snapshots exist:
  every fetch downloads from upstream).

### Fixed

- **DEC panel provenance cleaning.** The original 17-record DEC panel carried two
  VFDB-derived records (spotted past header inspection) plus VF-flavored metadata; all
  records were re-sourced from NCBI/DDBJ primary submissions (100% same-allele, 5
  replacements: bfpB, pic ×2, astA, stx2b, and the sth/stp/lt accessions re-verified),
  and a regression test now mechanically asserts no `VF*` tags ride the bundled headers.

## [0.4.0] - 2026-09-30

### Added

- **Gene-cluster databases and cluster screening** (stages 1–3; the blastn gene path and
  all existing outputs are untouched — parity stays byte-identical):
  - `gspec db build NAME input.gbk|input.gff3` detects the input kind by suffix and builds
    a `kind: cluster` database — locus FASTA `sequences`, `gspec.features/1` feature table
    (`features.json`), makeblastdb index, manifest `kind: cluster` — with `--kind
    gene|cluster` to override (usage error on contradiction). New parsers (no Biopython):
    GenBank FEATURES/ORIGIN (Bakta/modern and kaptive-style source-note labels) and GFF3
    (embedded `##FASTA` or sidecar); compound `join()` CDS locations are rejected with a
    typed error.
  - `gspec screen --db <cluster db>` dispatches to the minimap2 `asm20` cluster engine:
    per-gene present/partial/absent verdicts (`--min-gene-cov`/`--min-gene-id`, default
    90/90), cs-based union coverage/identity, cross-contig fragmentation resilience, and a
    best-locus call above `--min-cluster-cov` (default 96). Output is the new
    `gspec.cluster/1` document (json), the cluster TSV/CSV (one row per file), or
    Markdown; kind-mismatched flags are usage errors; reads mode rejects cluster
    databases. The MCP `screen` tool gains `minGeneCov`/`minGeneId`/`minClusterCov`.
  - `--typing FILE` installs a validated `gspec.typing/1` declarative scoring spec into a
    cluster db (`typing.json`). Screening a typed database annotates every best call with
    a `phenotype` and an additive `phenotype_detail` breakdown (score, confidence,
    per-rule components, runner-up, ambiguity pair); the TSV gains a PHENOTYPE column
    (typed runs only — untyped output stays byte-identical). Three rule kinds —
    `weighted_genes`, `cluster_match`, `learned_linear` (schema only; no training code) —
    behind a `cutoff` + `ambiguity_margin` + `fallback` decision layer. Unknown gene/locus
    references fail with `TYPING_UNKNOWN_GENE` at build AND screen time.
  - Four kaptive cluster providers, `kaptive_k`, `kaptive_o`, `kaptive_ak`, `kaptive_oc`
    (Klebsiella K/O and A. baumannii K/OC antigen loci; Wyres et al. 2020 — cite Kaptive).
    The database content is GPL-3.0, so nothing is bundled: fetch downloads the pinned
    Kaptive v2.0.9 GenBank files and builds cluster databases; manifests record the
    source URL, `license`, and citation `note`. No typing model ships with them yet
    (locus calls only, phenotype null).
  - `scripts/cluster_calibration.py`: developer harness that screens a typed cluster db
    against a labels TSV and prints the per-expected-phenotype score distribution, the
    called×expected agreement matrix, and the divergence list (the v1 loop for future
    learned_linear training).
- `gspec screen --merge-fragments` (blastn contig mode only; off by default): merge gene
  fragments split across contig boundaries into one reported hit when their union subject
  coverage reaches `--mincov`. Merged rows carry additive optional `merged` and `fragments`
  fields in `gspec.report/1` JSON plus a Markdown detail line; the default path (and all
  existing output) is untouched. The MCP `screen` tool gains the matching `mergeFragments`
  boolean parameter.

## [0.3.1] - 2026-09-28

### Added

- `-h` now works as an alias for `--help` on every command (root, subcommands,
  and nested `db` sub-app).

## [0.3.0] - 2026-09-28

### Removed

- `gspec list` command and the `gspec.list/1` schema (breaking; rightsholder decision to
  drop abricate `--list` strict parity for this surface). `gspec db list` / `gspec.dblist/1`
  is the single listing surface; `gspec schema` now introspects six documents.

## [0.2.2] - 2026-09-24

### Security

- minimap2 input paths are passed as absolute paths, so a file named like an option
  (e.g. `-d`) can no longer inject minimap2 flags; the child process no longer inherits
  stdin (the MCP protocol stream).

### Changed

- `--minid`/`--mincov` with `--aligner minimap2` or `--r1/--r2` are now a usage error
  (exit 2) instead of being silently ignored.
- MCP `screen` (blastn) reuses the CLI use-case; its validation messages now match the CLI.
- MCP `screen_reads` passes read arrays natively, so filenames containing commas work.

### Fixed

- `gspec db list` now also lists databases installed into the datadir outside the provider
  catalog: `db build` products (gene and cluster kinds) and manifest-less directories
  (abricate-style or `db install` bytes) render after the registry entries, sorted by name,
  with PROVIDER `local`, the record count from the manifest (FASTA count when absent), and
  DBTYPE from the manifest / BLAST index suffix / letter heuristic. The gspec.dblist/1 JSON
  gains them inside `providers` behind the additive `source: "local"` field — registry
  entries simply lack the field, so pre-existing output is byte-identical; TSV, rich table,
  and the MCP `db_list` tool share the same rows.
- MCP server replies `-32600`/`-32602` to malformed requests that carry an `id` instead of
  silently dropping them.
- A truncated gzip reads file raises a typed `INVALID_READS_FORMAT` error (exit 5) instead
  of `UNEXPECTED` (exit 1).

## [0.2.1] - 2026-09-22

### Changed

- License changed from GPL-2.0-only to MIT (rightsholder decision; behavioral
  reimplementation status unchanged).

## [0.2.0] - 2026-09-22

Development window: 2026-09-15 to 2026-09-22 (PLAN.md Phases 1 through 8 and post-phase
hardening).

### Added

- Screening core: `any2fasta` to `blastn` pipeline with SPEC-exact hit processing, and
  byte-compatible TSV against abricate 1.4.0 (PLAN Phases 1-3, 2026-09-15). Parity is
  checked on a genome corpus with `pixi run -e parity parity` (6/6 byte-identical).
- Agent-facing outputs: `--format json|md` with versioned schemas (`gspec.report/1`,
  `gspec.reads/1`, `gspec.summary/1`, `gspec.list/1`, `gspec.version/1`), the
  `gspec.error/1` stderr envelope with documented exit codes, and introspection via
  `gspec schema report|reads|summary|list|error|version` (2026-09-16).
- FASTQ reads mode via minimap2: `gspec screen --r1/--r2 --read-type sr|map-ont|map-hifi`;
  presence is called on alignment breadth (2026-09-16).
- Summary matrix mode: `gspec summary` emits TSV/CSV/JSON/MD; byte parity with
  `abricate --summary` via `pixi run -e parity summary-parity` (2026-09-17).
- `gspec db install`: checksum-verified (SHA256), atomic local-file installation
  (2026-09-17).
- Native `gspec/v1` database format: tagged-header codec, `records.jsonl` truth store
  with `gspec.manifest/1` provenance, deterministic build pipeline with self-check, and
  `.mmi` BLAST index build with version-gated reuse (2026-09-18).
- 12 database providers (ncbi, card, resfinder, argannot, plasmidfinder, megares, ecoh,
  vfdb, ecoli_vf, bacmet2, victors, upec_expec_vf) with offline-tested transforms
  (2026-09-18).
- Bundled card and vfdb snapshots: a bare `gspec db fetch` installs the default set with
  zero network; `--from-source` forces upstream download (2026-09-18).
- CLI hardening: shell completions, `--debug` argv echo on stderr, and `--jobs` parallel
  screening across inputs with input-order stdout (2026-09-18).
- CI: gates matrix (lint, fmt, typecheck, test on Python 3.11 / 3.13 / 3.14) plus a
  parity job that byte-diffs against real abricate (2026-09-18).
- MCP stdio server: `gspec mcp` subcommand and `gspec-mcp` console script, hand-rolled
  JSON-RPC 2.0 with zero new dependencies; read-only tools `screen`, `summary`,
  `schema`, `db_list` (2026-09-18).
- Conda recipe (`recipe/meta.yaml`) for PyPI/bioconda packaging (2026-09-18).
- Custom database construction: `gspec db build NAME FASTA` builds a screening-ready native
  database from plain, abricate `~~~`, or `gspec|` FASTA (auto-detected), with optional
  `--tsv` metadata (accession, function classes) and `--dbtype` override; guide with worked
  examples in `docs/custom-db.md` (2026-09-19).
- `--aligner blastn|minimap2` engine selector on `gspec screen`: defaults follow the input
  (blastn for contig files, minimap2 for `--r1`/`--r2` reads); `--aligner minimap2` screens
  positional assembly FASTA through the minimap2 engine, `--aligner blastn` with `--r1`/`--r2`
  is a usage error (2026-09-19).
- `gspec db outdated`: staleness report over installed databases (age vs `--days`, newer
  bundled snapshot) as a TSV table or `gspec.dboutdated/1` JSON document (2026-09-20).
- `gspec db search TERM`: case-insensitive gene/accession/function/product lookup across
  installed databases' `records.jsonl`, with `--field`, `--exact`, `--db`, `--limit` and
  JSONL output (2026-09-20).
- MCP database tools `db_fetch`, `db_build`, `db_search`, `db_outdated`: the MCP server now
  exposes the `db` commands alongside the analysis tools, so agents can self-provision and
  inspect databases mid-session; `mcp.py` split into protocol (`mcp.py`) and tool
  implementations (`mcp_tools.py`) with zero wire change for the existing tools (2026-09-20).
- CI snapshot refresh: monthly scheduled workflow (`.github/workflows/snapshot-refresh.yml`)
  re-fetching card and vfdb from upstream, regenerating the bundled tars only when the
  records changed, and opening a review PR (2026-09-20).
- Reads-mode opt-in alignment filtering: `gspec screen --min-identity/--min-mapq` (reads
  engine only) drops PAF alignments below the thresholds before aggregation and emits the new
  `gspec.reads/2` document (params gain both thresholds; gene entries gain
  `mean_identity_pct`, the alignment-length-weighted mean identity; introspectable via
  `gspec schema reads2`). Both flags off keeps `gspec.reads/1` byte-identical, and the
  identity floor fixes the documented family-splitting over-calls on homologous genes
  (2026-09-20).
- MCP reads tools: new `screen_reads` tool (FASTQ lanes via minimap2 → `gspec.reads/1`,
  `min_identity`/`min_mapq` > 0 → `gspec.reads/2`) and new `screen` arguments
  `aligner`/`min_breadth`/`min_identity`/`min_mapq` (`aligner minimap2` = fast assembly
  survey). Both delegate to the shared reads use-cases with `quiet` stderr; additive
  `gspec.mcp` contract — nine tools, the other eight wire-identical, no output-schema
  version bump (2026-09-22).

### Changed

- `any2fasta` is no longer a runtime dependency: input normalization (FASTA/FASTQ/GenBank/EMBL,
  plain/gz/bz2 → FASTA) is native (`seqconvert.py`, perl-extracted semantics) and blastn reads the
  converted FASTA on stdin. Parsed-record equivalence with the binary is differentially tested
  with the parity env on PATH (abricate provides any2fasta transitively), and `.fa` parity
  remains byte-identical (2026-09-21).
- Screening and reads paths route `gspec/v1` tagged headers to the native codec; legacy
  abricate `~~~` headers keep the frozen parser, so abricate-built datadirs screen
  identically. The reverse does not hold: gspec-built databases are unreadable by
  abricate (accepted trade-off).
- A bare `gspec db fetch` installs the bundled default set (card, vfdb) instead of
  downloading; `--from-source` restores the upstream fetch path.
- `gspec setupdb` honors the `gspec.manifest/1` dbtype on reindex (manifest-less abricate
  dirs keep the mol_type heuristic), and reads/minimap2-assembly screening now rejects the
  blastn-only flags `--fofn`, `--noheader`, `--nopath`, `--jobs N>1` with usage errors
  (exit 2) instead of silently ignoring them (2026-09-22).

### Removed

- `--csv` flag on `gspec screen`; use `--format csv` instead (breaking: the flag is now
  rejected as an unknown option, exit 2) (2026-09-19).

### Fixed

- Summary mode auto-detects TSV vs CSV per input file, avoiding the upstream quirk where
  a global `--csv` flag mangles mixed-format input sets.
