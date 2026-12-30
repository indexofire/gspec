# Typing schemes

A typing document is the DATABASE-SIDE scoring spec that turns screening hits into phenotype
calls — serotypes, serogroups, pathotypes. Install one with `gspec db build --typing FILE`
and the database can designate any sample you screen against it. This page is the full
`gspec.typing/2` reference plus a cookbook: six researched designation schemes encoded as
validated, self-tested example documents.

- For the database-side mechanics (`--typing`, validation, manifests), see
  [Databases](./databases.md#typingjson-declarative-phenotype-scoring).
- For the designation output document (`gspec.typing_result/1`), see [Outputs](./outputs.md).
- The JSON Schema of a typing document prints with `gspec schema typing`.

## The two-stage designation workflow

Gene-kind designation is a two-stage pipeline (the rightsholder design): **`gspec screen`
detects genes, `gspec typing` designates from the results.**

```console
$ gspec screen contigs.fa --db eco_dec --format tsv --output result.tsv --quiet
$ gspec typing result.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
contigs.fa	gb4789_6	EHEC	-	escV;stx2a;uidA	high	1.0000	EAEC (1.0000)	...
contigs.fa	risk_monitoring	EHEC	-	escV;stx2a;uidA	high	1.0000	EAEC (1.0000)	...
```

Stage 1 is pure gene detection: a typed gene database screens byte-identically to an
untyped one — the frozen 15-column abricate table, in every format. Stage 2 reads one or
more gspec/abricate screen result tables (TSV or CSV), resolves the database from the
rows' shared `DATABASE` column, folds every `(FILE, GENE)` to its best row by
`(%IDENTITY, %COVERAGE)` (first row wins ties — the same per-gene fold the report hits
got), and evaluates the database's `typing.json` over each FILE's genes.

A `gspec screen --format json` document (also what `--output FILE` writes when FILE ends in
`.json` or an unrecognized suffix) is accepted as input as well, and it is the input to use
for **antigen panels**. Antigen references are near-identical by design
(`fliC` `e,h` against `e,n,x`, `fljB` `1,2` against `1,2,7`), so a family's alignment
scores can sit inside the document's `margin` with the right allele second. The panel's
screen defaults set `allele_sketch: true`, which anchors an alignment-free score on every
hit — the k-mers of the hit's genomic window against each reference *allele* — and the
JSON report carries it as `sketch_pct`. Typing a screen table cannot see that score (its
15 columns are frozen), so `gspec typing results.json` decides a margin tie with the
sketch while `gspec typing results.tsv` still widens it into a candidate list. A tie the
sketch cannot separate stays a tie: the candidates remain visible. The table does carry
the hit's locus (`SEQUENCE`/`START`/`END`/`STRAND`), so the guard that keeps one physical
flagellin gene out of both H families works for a table and a JSON document alike. Four
rules settle what the scores alone could not.

1. **A locus one family matches near-identically (≥ 98 % identity) is that family's gene.**
   The other family's hits there are the conserved flagellin middle cross-reacting, and
   yield whatever antigen they name. When both families clear that bar at one locus, the
   whole gene owns it over a hit of the other family that covers only part of its
   reference — a gene is never half-covered inside another gene — unless that partial hit
   is a full point more identical, which is the assembly's own break in its family's gene.
   On eight Paratyphi B var. Java genomes `fljB` `l,v` at 98.23 % over 52.63 % lay inside
   the intact `fliC` `b`, took the second phase and typed the strains Wien
   (`1,4,12,[27]:b:l,v`); the antigen tools find no phase-2 gene (`1,4,[5],12:b:-`).
2. **A near-identical hit that is not covered end to end — a gene the assembly split across
   contigs — is ranked by the identity it shows**, so a 95 %-identical full-length
   cross-reaction cannot outrank it.
3. **A hit that explains less of its reference keeps that identity rank only when it is
   meaningfully more identical — a full point — than the most completely aligned candidate,
   and only when the coverage gap is real (5 points).** That candidate is the widest
   coverage in the family and, among the hits within the coverage gap of it, the most
   identical one — not the single widest hit: on the Bristol reference strain a `1,2`
   cross-reaction covered 98.25 % at 96.49 % identity, 0.03 points more than the true
   `1,7` at 99.57 %, and measured against it an `e,n,z15` reference matching the conserved
   middle at 98.96 % over 74.70 % passed as more identical. A search that trims at the
   divergence hands a cross-reaction 100 % identity over the conserved 64 % of its
   reference, on the true allele's own locus.
4. **A hit below the coverage floor altogether (the document's partial rule) keeps the
   identity rank only on its own numbers.** In a family where nothing is whole, it
   must be near-perfect: 99.5 % identical or more. Beside a whole hit it must lead
   that hit — by a full point when it is near-perfect, by five points when it is
   not. Below that it is a cross-reaction wearing a high identity over half a
   locus: on monophasic Typhimurium a `fljB` `1,7` over 46 % at 97.72 % led `1,2`
   cross-reactions at 94.63 % by three points and named a second phase the genome
   does not have. On 18,970 RefSeq assemblies, a partial hit at 95–99.5 % identity
   named the right antigen in 13 of 55 cases and one at 99.5 % or more in 90 of
   94; a partial under the bar ahead of a whole hit by 1–3.5 points was right in
   none of 17 cases, by 5 points or more in 2 of 2. Near-perfect is no exception
   beside a whole hit: with a lead under one point it decided the right antigen in
   1 of 5 cases (`i` over 49–59 % beside `r` turned a Heidelberg and two Infantis
   into Typhimurium and Oritamerin).

An antigen with several references that score the same — the identity rank scores a
78 %-covered gene exactly like a 96 %-covered one — is evidenced by the hit that shows
the most of the reference, whatever order the references come in. Recorded by gene
order, a `1,2` reference at 100 % over 78 % became the antigen's evidence on a
Typhimurium genome (measured), the complete-hit guard read the antigen as a
half-observed gene, and a `1,5` cross-reaction at 99.18 % over 95.92 % named the
phase (`1,4,[5],12:i:1,5`, Lagos).

Rules 3 and 4 judge a hit, and an antigen is then the best of its hits that survive
them — not only the hit that scored highest before the guards. A cut hit takes the
identity rank and so is often its antigen's top-scoring reference; demoting the antigen
for it used to take the antigen's whole hits along. On a RefSeq Heidelberg genome `1,2`
had a reference 100 % identical over 93.29 % and two 99.94 % identical over 100 %:
recorded by the first and demoted beside `1,2,7` covered end to end at 99.88 %, it
scored 0.9329, the phase read `1,2,7`, and the genome was left unresolved. With both
changes, on 18,970 RefSeq assemblies 24 calls move — 19 lose a near-tie that was the
same artefact and rise from `medium` to `high`, two fall from `high` to `medium` on the
identity × coverage of their widest hit, three change name — while the 124
reference-culture genomes and a 1,124-genome local corpus keep every call.

The O family has one further tie-break for a table: among the candidates still tied after
the sketch, a whole longer gene (the real `wzx`/`wzy`) beats a shorter cross-reacting
paralog — but only where both hits lie on **one** gene, since there the longer reference
shows more of that gene. On two different genes each hit is the whole of its own gene and
the length is the locus's own (`wzx` genes are ~1.1 kb, `wzy` ~1.5 kb): measured on an
O:11 reference strain, an O:11 reference matched at 100 % over 1,080 bp lost to O:6,7 at
99.72 % over 1,445 bp on a gene 6 kb away. The two genes are reconciled the same way: when
they name different groups, the more identical hit settles it, and a lead inside the margin
keeps both names live for a discriminator (a Senftenberg reference strain: E4 at 100 % over
1,191 bp against E1 at 99.87 % over 1,539 bp). Truncated hits do not take part — a truncated
reference's length says nothing about the gene on the contig (a 99.50 %-identical,
52 %-covered F reference led a 100 %-identical, 55 %-covered C1 one, and a Rissen read
O:11).

The formula table is also the authority on **which phase an antigen belongs to**. Of the
antigens `sen_sero`'s table lists, 46 occur in phase 1 only, 8 in phase 2 only (`1,2`, `1,5`,
`1,6`, `1,7` and their variants, `z53`, `z57`) and 13 in either (`e,n,x`, `e,n,z15`, `k`,
`l,w`, `z10`, `z35`, `z39`, …); no row has one antigen in both phases. A `coverage: "union"`
screen reads the table the same way before it sums a reference's blocks (see
[Screening](./screen.md)): a reference whose antigen never occurs in the phase of the family
it was filed under names nothing there — SISTR's `fljB` pool holds 46 such references,
labelled `l,v`, `l,z13` and `l,z28`.

Reads-mode tables are accepted too: `gspec screen --r1/--r2 ... | gspec typing` folds the
`#SAMPLE`/`BREADTH%` table with `#SAMPLE` as the FILE key and breadth as coverage, skipping
the `PRESENT=no` rows `--all-genes` adds. Reads/1 does not carry identity, so its identity
floors cannot be checked and gspec types from breadth alone; when a scheme depends on
identity (allele probes, for example), pass a nonzero `--min-identity` so the table gains
reads/2's `IDENTITY%` column and each rule's `identity_floor` is enforced.

The two stages also compose straight through a pipe — the canonical one-liner:

```console
$ gspec screen 1.fna --db eco_dec --quiet | gspec typing --quiet
```

`gspec typing` reads its table from stdin whenever stdin is not a terminal (piped or
redirected); a bare invocation at a terminal keeps printing help. The explicit `-` marker
— `gspec typing -` — reads stdin even with a terminal attached, until EOF; mixing `-`
with file arguments is a usage error (v1 takes either stdin or files, never both). A
piped table's JSON `source` renders as `["-"]`.

A multi-file `gspec screen` TSV/CSV run marks each completed non-empty file (except the last)
with a `# gspec: file-end` boundary comment; single-file runs and `--compat abricate` never
write it. Typing parses stdin line by line, so each file's TSV result is emitted as soon as
its boundary arrives instead of waiting for EOF (a stream without boundaries still folds at
EOF, identically to a file). TSV and CSV outputs stream per file; JSON and Markdown are
single documents rendered at the end.

Usage: `gspec typing RESULT.tsv [RESULT2.tsv ...] [-D datadir] [-f tsv|csv|json|md] [-o FILE]
[-l en|zh] [-s NAME ...] [-q]`, or piped as above (`-` for explicit stdin). Explicit
`--format` always wins; otherwise stdout defaults to tsv and an `--output` file selects its
format by suffix (`.tsv`, `.csv`, `.md`; `.json` or an unrecognized suffix writes json).
A multi-scheme database evaluates every scheme unless
`--scheme NAME` (`-s NAME`, repeatable) selects the one(s) to render: for example
`gspec typing result.tsv --scheme risk_monitoring` emits only `eco_dec`'s food-safety
scheme, while `--scheme gb4789_6 --scheme risk_monitoring` emits both in the database's
declaration order (all schemes still evaluate internally, so compose schemes resolve; an
unknown name exits 5 with `TYPING_UNKNOWN_SCHEME` naming the available schemes). List a
database's scheme names with `gspec db info -d eco_dec` (`SCHEME` rows; JSON `schemes`). The default TSV carries one row per (FILE, scheme) with the columns `FILE`,
`SCHEME`,
`PHENOTYPE`, `FORMULA`, `GENES`, `CONFIDENCE`, `SCORE`, `RUNNER_UP`, `NOTES` — ambiguous
calls render `-` for the phenotype (and runner-up) and carry the candidate pair in NOTES;
`FORMULA` carries the antigenic formula on a serotype call and `-` on every other scheme;
`GENES` follows it with the FILE's present gene names (sorted, `;`-joined), the same
list on each of the FILE's scheme rows — the hits that drove the call, in the open. For a
ranked antigen panel (`gspec.serotype/2`, e.g. `sen_sero`) that means one
representative winning allele per antigen family (`o_C2-C3;h1_d__31;h2_1_2__79`), the
same allele the per-family note names — not the hundred-plus sibling alleles a locus
cross-hits. `tsv` (the stdout default) and `csv` (its comma spelling) emit the same
nine-column table; `json` emits `gspec.typing_result/1` (full score breakdowns plus the
same per-file `genes` list; `gspec schema typing_result`); `md` renders the same nine
columns under a frontmatter naming the db and source tables. Typed errors:
mixed `DATABASE` values are `DATABASE_MISMATCH`, a table with no data rows `TYPING_NO_DATA`
(the database is only knowable from rows), a database without a `typing.json`
`TYPING_NO_SCHEME`, an undeclared `--scheme` name `TYPING_UNKNOWN_SCHEME`, and a cluster
database `TYPING_CLUSTER_DB` — cluster typing never goes through the command.

`SCHEME` is the scheme declared by the typing document, **not** the database: there is one
row per (FILE, scheme) because a database may declare several (`eco_dec` declares
`gb4789_6` and `risk_monitoring`; `sen_sero` declares the single `serotype` scheme). The
database is the JSON document's `db` field and the screen table's `DATABASE` column, and it
is constant for one invocation.

A serotype call's `PHENOTYPE` is the serovar name for *S.* enterica subsp. enterica
(`Kapemba` — the same bare name SISTR and SeqSero2 print) and the Kauffmann-White
formula/numeral for the other subspecies (`IIIb 47:l,v:-`, whose rows mostly carry no
bare serovar name). The screen's differential k-mer signature identifies the subspecies
as a synthetic `subspecies_<name>` row; typing combines it with the antigen formula so
non-enterica subspecies use their own formula rows. `FORMULA` carries the observed `O:H1:H2`: the numeric O when the WHO
table pins one (`D1` → `9,12`), the serovar's own Kauffmann-White O string when the
joint key confirms ONE serovar (`B:l,v:e,n,z15` → `4,[5],12`; brackets kept), and the
serogroup letter when the formula names several serovars whose O rows differ
(Litchfield/Pakistan, Hindmarsh/Bovismorbificans) — backfilling one twin's O would be
a guess. `oafA` presence is reported as a note (`O:5 may be positive`), never folded
into the table's `[5]`. The formal name is `Salmonella enterica subsp. enterica
serovar <PHENOTYPE>` for the enterica subspecies, and the numeral plus the formula
(`Salmonella enterica subsp. diarizonae 47:l,v:1,7`) for the rest.

Serovar names are English by default. `--serovar-lang zh` (alias `--lang zh`) renders
them in Simplified Chinese from the panel's optional `serovar_names_zh` table — the
bundled `sen_sero` embeds a gspec-curated table
(`scripts/salmonella/serovar_names_zh.tsv`; complete for all 1,534 named
serovars and variants, with `Typhimurium` → `鼠伤寒`, `Enteritidis` → `肠炎`,
`Heidelberg` → `海德堡`). The
localization covers `phenotype`, `runner_up`, `ambiguous`, `neighbours` labels, and
serovar names embedded in `notes` across TSV, JSON, and Markdown; the surrounding
note prose and unmapped names stay English. The default `en` is byte-identical to
the output without the option, and `gspec.typing_result/1` keeps the same schema.
`--serovar-lang` has no effect on non-serotype schemes or on cluster JSON, whose
already-evaluated calls carry no panel name table.

One enterica formula the table carries without a serovar name is named by the panel:
`1,4,[5],12:i:-`, the monophasic variant of Typhimurium, is reported as
`Typhimurium monophasic variant` (SeqSero2 prints the bare formula; RefSeq's label and
SISTR say `Typhimurium`). The rename lives in `import_upstream.py` (`SEROVAR_RENAMES`)
and reaches every place the panel keys on the name, so the oafA check written for the
row still fires; `FORMULA` is the same with or without the name.

**The cluster exception.** A cluster database's designation stays integrated in
`gspec screen`: its unit of typing is the best *locus* call, which only the minimap2
cluster engine can compute. The compact cluster TSV is not a gene table and does not
carry the per-scheme metadata needed for re-typing; use cluster JSON instead:
`gspec typing result.json` reads `gspec.cluster/2` or `gspec.locus_map/1` and renders
the already-evaluated phenotypes as `gspec.typing_result/1` without re-running the
aligner. Screening a typed cluster database annotates the cluster document directly — a single-scheme db
annotates `gspec.cluster/1` (the typed-only `PHENOTYPE` TSV column, `best.phenotype` +
`best.phenotype_detail` in JSON/MD), and a multi-scheme db renders `gspec.cluster/2`
(one call per scheme in a `phenotypes` map, per-scheme winner-evidence TSV columns).
A database profile may additionally preserve same-family fallback evidence and emit
`locus_status` (`known` / `unknown_locus` / `none`) plus `locus_confidence`
(`typeable` / `untypeable`) in the cluster/2 phenotypes map, so a Kaptive-style
`Typeable unknown (KLUxx)` is not confused with no locus.

## One document, two engines

A `gspec.typing/2` document is a list of named **schemes**; each scheme is a list of
**rules** plus the decision thresholds applied to them:

```json
{
  "schema": "gspec.typing/2",
  "schemes": [
    {
      "name": "serogroup",
      "rules": [ /* one rule per candidate phenotype */ ],
      "cutoff": 0.9,
      "ambiguity_margin": 0.05,
      "fallback": "NG"
    }
  ]
}
```

Which engine evaluates the document depends on the database kind:

| Database kind | Input | Engine | Where the calls appear |
|---|---|---|---|
| **gene** | marker FASTA | blastn gene path | `gspec typing` over the screen results: `gspec.typing_result/1` (JSON) and the nine-column TSV/MD table |
| **cluster** (one scheme) | GBK/GFF loci | minimap2 locus path | integrated in `gspec screen`: `best.phenotype` + `best.phenotype_detail` of `gspec.cluster/1`, plus the typed-only `PHENOTYPE` TSV column |
| **cluster** (multi-scheme) | GBK/GFF loci | minimap2 locus path | integrated in `gspec screen`: `files[].phenotypes` of `gspec.cluster/2` (one call per scheme, compose rendered from its ingredients), plus per-scheme winner-evidence TSV columns |

Two hard constraints by kind:

- A **gene database** evaluates `weighted_genes`, `exact_set` and `best_hit` rules only (no
  loci exist to feed `cluster_match`/`learned_linear`).
- A **cluster database** renders one of two contracts, picked by scheme count: a document
  with exactly **one** scheme (a single-scheme `gspec.typing/2` or `/3` document) renders the
  byte-frozen `gspec.cluster/1` — one phenotype slot per file, `best.phenotype` — while a
  document with **more than one** scheme renders `gspec.cluster/2`: every scheme is called
  (schemes evaluate even without a best-locus call, so fallbacks always render), each file
  carries a `phenotypes` map keyed by scheme name in document order, `best` drops its
  phenotype fields, and the TSV/CSV columns derive from the document: each compose scheme's
  value column renders first (`SEROTYPE`), then every non-compose scheme carries its call
  column plus its winning locus's evidence (`<SCHEME>_LOCUS/_COVERAGE/_IDENTITY/_PRESENT/
  _PARTIAL/_MISSING`; the `o_group` evidence prefix shortens to `O`) — `-` cells where no
  winner exists. `/2` builds guarantee globally-unique
  gene ids: a `/gene` name shared across loci is resolved at build time to its
  `/locus_tag`, or to `locus:id@start` when no free locus_tag exists. A single
  compose-only scheme is unparseable (its placeholders must reference a non-composing
  sibling), so scheme count alone picks the contract.

## Rule and scheme primitives

Every rule is discriminated by its `model`. Full details live in `gspec schema typing`;
this is the working reference.

### Rule models

| Model | Scores | Key fields |
|---|---|---|
| `weighted_genes` | gene-presence sum, normalized to [0, 1] by the positive-weight total | `weights`, `negative` (count against the score when present), `identity_floor` (required), `coverage_floor` (optional), `require_any` (any-of gate that zeroes the rule when unsatisfied) |
| `exact_set` | 1.0 iff every `requires` gene is present AND at least one `requires_any` gene is present (when that set is non-empty) AND every `excludes` gene is absent, else 0.0 | `requires`, `requires_any` (any-of gate), `excludes`, floors defaulting to 90/90 |
| `best_hit` | the gene's own evidence: `coverage_floor`/`identity_floor` gate the call, then the declared metric (`identity_coverage` = `pident/100 * coverage/100`, or `identity`/`coverage`) scores it in [0, 1] | `gene`, `identity_floor`, `coverage_floor`, `score`, `rank` |
| `cluster_match` | weighted coverage + identity + key-genes components over the best covered locus, each component floored; optional `alignment` ranks by matched reference bases × key-gene fraction / `scale_bp` (Kaptive-style, longer loci win) | `coverage{weight,floor}`, `identity{weight,floor}`, `key_genes{weight,genes}`, `alignment{weight,scale_bp}` |
| `learned_linear` | sigmoid over weighted named features + bias | `features` (`gene:<id>:<cov\|ident\|present>`, `cluster:<locus>:<coverage\|identity>`), `weights`, `bias`, `trained_on` |

A gene "counts" as present for `weighted_genes`/`exact_set` when its best surviving hit (or
gene call, on the cluster path) clears the rule's floors.

`best_hit.rank` separates *eligibility* from *ordering*. Floors decide whether a reference is
a candidate at all; the scheme `cutoff` reads `score`; but the winner among candidates is
chosen by `rank` when declared:

| `rank` | Ordering value | Use when |
|---|---|---|
| absent | `score` | every candidate is the same size (alleles, amplicons) |
| `identity_coverage_length` | `pident/100 * coverage/100 * reference_kb` | references differ in length (full loci): this is the `pident * cov * bitscore` strength ordering Kaptive and CjejuniTyper use, so a 41 kb locus at 95% outranks a 16 kb one at 99% |
| `aligned_identity` | as above weighted by aligned fraction | alignments that only partially cover |

The ambiguity margin compares the ordering value, so a rank-ordered scheme never turns a call
ambiguous just because the longer winner has a slightly lower `score`. Set the scheme `cutoff`
to the floor product (e.g. `0.895` for 99.5/90 floors): eligibility is already the floors' job,
and the cutoff only has to reject "no rule matched".

`best_hit` exists because presence models cannot *rank*. A reference set whose members are
homologous (38 Penner CPS loci, Kaptive K-loci, allele panels) gives several references the
same query block, and `exact_set` scores every satisfied rule 1.0, so the call falls back to
declaration order. `best_hit` scores the gene's evidence instead, and the scheme's
`cutoff`/`ambiguity_margin` then pick the winner — which is what makes tiered locus layers
(`tier_a` 99.5/90, `tier_b` 90/60, `tier_c` 80/40) expressible in configuration. Pair it
with the `gspec.screen/2` union-coverage evidence model (`screen.json`) when a divergent
locus aligns as several blocks: single-HSP coverage measures the largest block, union
breadth measures the locus. Keep `coverage + identity` weights
of a `cluster_match` rule below the cutoff: key genes should decide, so a fully covered but
key-gene-less locus cannot steal the call.

### Scheme fields

| Field | Meaning |
|---|---|
| `name` | `[a-z0-9_]+`, unique in the document; the designation output keys on it |
| `cutoff` | top rule must reach it to call at all, else the fallback |
| `ambiguity_margin` | top − second must reach it, else the call is `ambiguous` (null phenotype, top two listed) |
| `fallback` | low-confidence output string (`NT`, `NG`, `OUT`, `KUT`, …) |
| `locus_prefix` | cluster schemes: score and fall-back only on loci whose id or source-note label starts with this prefix (`OL`/`KL` keep merged O+K panels in separate families) |
| `control_gene` | gate: when this gene is absent, the scheme outputs its fallback with the note `control gene absent` |
| `unique_group` + `mixed_phenotype` | when more than one gene of a group is present, call `mixed_phenotype` with the pair in `ambiguous` (mixed-infection signal) |
| `compose` | `"{o_group}:{k_group}"`: a rule-less scheme rendered from sibling schemes' calls after they evaluate — fallback strings flow through, an ambiguous ingredient yields a null composition carrying that ingredient's variants |
| `compose_source` | `"phenotype"` (default) or `"winner_locus"`: render compose placeholders from each sibling's called phenotype or, for a molecular-serotype column, its winning locus id (`-` when none) |
| `notes` (rules) | free-text strings surfaced verbatim on the winning call — caveats, citations, flags |

One tie exception: a 1.0 tie that involves a satisfied `exact_set` resolves by **declaration
order**, not the margin (marker tables are mutually exclusive by construction, so a tie means
two rows matched and the earlier-declared one wins). Non-exact ties stay ambiguous.

## The cookbook

Six example documents live in
[`tests/data/typing/schemes/`](https://github.com/indexofire/gspec/tree/main/tests/data/typing/schemes),
one marker FASTA or GBK loci file each. Every document validates against the current schema,
and `tests/test_typing_schemes.py` / `tests/test_typing_schemes_cluster.py` build each fixture
database and assert the phenotype calls below. **All sequences are synthetic** — they encode
the scheme logic, not curated content; real curation is future work per provider licensing.
Two curated exceptions sit beside them: the bundled `lmo_sero` panel (real public-domain
INSDC sequences) and the bundled `cje_cps` capsule panel (amplicons extracted from public-domain
INSDC accessions), each with its own test module and described first below.

### C. jejuni penner capsule types — the bundled cje_cps panel (gene db)

`cje_cps` (42 records) is the capsule half of the updated Penner multiplex PCR, Poly et al.
2015 (PLoS ONE 10(12):e0144349, CC0): 36 amplicons — the exact PCR product of each published
primer pair, sliced from the accession the paper names — plus `lpxA` as the positive-control
(QC) `control_gene`. 47 Penner serotypes collapse into 35 capsule types, so the scheme calls types
and complexes:

| Call | requires | notes |
|---|---|---|
| `HS4 complex (HS4/13/43/50/62/65)` | `HS4A` | the six serotypes share the locus; individual serotype needs antisera |
| `HS4/13/64 (CG8486)` | `HS4B` | CG8486 reference; `HS4B` also appears inside HS16/HS64 |
| `HS16` / `HS64` | `HS4A`+`HS4B`+`HS52` / `HS4A`+`HS4B` | the HS52 band is the only separator |
| `HS5/31` | `HS5/31`+`HS45` | shared CPS locus; HS45 band is an unexpected PCR product |
| `HS58` | `HS15`+`HS58` | HS15 band is shared with HS15 |
| `HS32` / `HS60` | `HS32`+`HS45` / `HS45`+`HS60` | HS45 band plus the locus-specific amplicon |
| `HS6/7`, `HS8/17`, `HS23/36`, `HS33/35` | one amplicon each | complex calls by design |
| every other type | its own amplicon | e.g. `HS2`, `HS3`, `HS10`, `HS41`, `HS45` |

Rules are `exact_set` (score 1.0 iff exactly the listed amplicons are present, with the rest
excluded), identity floor 95 / coverage floor 90 — the HS5/31 rule sits at 90 because its HS45
band is divergent. `lpxA` gates the scheme: without it the call is the fallback with the note
`control gene absent`. Fallback `untypeable (atypical CPS profile or non-jejuni)`.

Every caveat the paper documents lives in the winning rule's `notes` (the declared
unexpected amplicons, the HS1 607-vs-610 bp length difference, the complex groupings), so a
call carries its own qualification instead of requiring the paper to interpret it.

### Listeria serogroups — the bundled lmo_sero panel (gene db)

`lmo_sero` is a bundled database: the Doumith markers extracted from public-domain
INSDC records and the `doumith_serogroup` scheme (`gspec.typing/2`) — the same five-marker
multiplex-PCR semantics as LisSero, with `prs` as the genus-level `control_gene` and 95/95
floors on every rule (Doumith et al. 2004, J Clin Microbiol 42:3819):

| Call | requires | excludes |
|---|---|---|
| `IVb-v` | `ORF2819`, `ORF2110`, `lmo0737` | `lmo1118` |
| `IVb` (4b, 4d or 4e) | `ORF2819`, `ORF2110` | `lmo0737`, `lmo1118` |
| `IIb` (1/2b, 3b or 7) | `ORF2819` | `lmo0737`, `lmo1118`, `ORF2110` |
| `IIc` (1/2c or 3c) | `lmo0737`, `lmo1118` | `ORF2819`, `ORF2110` |
| `IIa` (1/2a or 3a) | `lmo0737` | `lmo1118`, `ORF2819`, `ORF2110` |

`IVb-v` — the 4b variant carrying the lineage-II `lmo0737` cassette (Huang 2011 "unusual
4b"; FDA 4bV; ST382/ST554 emergent clones) — is declared **before** `IVb` so a shared
ORF2819+ORF2110 profile carrying `lmo0737` resolves to the variant. Uppercase gene ids
(`ORF2819`, `ORF2110`) travel verbatim through build, screen, and typing. Two-stage use,
zero network (the bundle materializes on first screen):

```console
$ gspec screen isolates.fa --db lmo_sero --format tsv --output lm.tsv --quiet
$ gspec typing lm.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
lmo_sero_iia.fa	doumith_serogroup	IIa	-	lmo0737;prs	high	1.0000	IVb-v (0.0000)	...
lmo_sero_ivb.fa	doumith_serogroup	IVb	-	ORF2110;ORF2819;prs	high	1.0000	IVb-v (0.0000)	...
```

Fallback `untypeable (4a/4c, atypical profile, or non-Lm Listeria)`; without `prs` the
control gate fires (`control gene absent`). Known limits ride the calls as notes: 4b/4d/4e
share every marker, EGD-e types as IIc (documented in Doumith 2004), and HGT of the ORF
markers can fake a IIb profile — see the [lmo_sero section](databases.md) in the
databases guide.

### Listeria serogroups — the Doumith table (gene db)

`doumith.json` + `doumith.fa`: the complete five-marker multiplex-PCR table from Doumith et
al. 2004 (J Clin Microbiol 42:3819) — `prs` as the scheme `control_gene`, and one `exact_set`
rule per serogroup over `lmo0737`, `lmo1118`, `orf2819`, `orf2110`:

| Serogroup | requires | excludes |
|---|---|---|
| `1/2a-3a` | `lmo0737` | `lmo1118`, `orf2819`, `orf2110` |
| `1/2c-3c` | `lmo0737`, `lmo1118` | `orf2819`, `orf2110` |
| `1/2b-3b-7` | `orf2819` | `lmo0737`, `lmo1118`, `orf2110` |
| `4b-4d-4e` | `orf2819`, `orf2110` | `lmo0737`, `lmo1118` |

Fallback `NT` (4a/4c and atypical profiles). The 4b rule carries the caveat notes, including
the 4b* (IVb-v1) horizontal-gene-transfer trap: 4b* strains acquired the lineage-II
`lmo0737` cassette, match no plain pattern, and fall back to `NT` — the test suite pins
exactly that call (J Clin Microbiol 2022, PMID 36472431).

### Shigella / EIEC — ShigaTyper semantics (gene db)

`shigella.json` + `shigella.fa`: a skeleton of ShigaTyper (Wu et al. 2019, Appl Environ
Microbiol 85:e00165-19) with `ipaH_c` as the control gene and the wzx variants wired as one
`unique_group` (`mixed_phenotype: "mixed Shigella serotypes"` — ShigaTyper's "multiple wzx"
checkpoint becomes a mixed call). Highlights:

- **S. sonnei form I** (`exact_set` over `Ss_wzx`/`Ss_wzy`) is declared **before** the
  **form II** rule (`weighted_genes` on `Ss_methylase`): a form I sample whose antigen is
  phase-variable satisfies both at 1.0, and the exact-tie exception resolves to form I.
- **S. dysenteriae 1** requires `Sd1_wzx` + `Sd1_rfp`, with a note on the rfp-negative
  variant needing its own rule in a full panel.
- **S. flexneri** serotype conversions as exact sets over `gtr`/`Oac` (`2a`, `2b`, `3a`)
  plus a `Y/novel` catch-all (`requires` the Sf base, `excludes` the listed conversion
  genes) — with a full panel that rule splits into Y and ShigaTyper's "novel serotype".
- **EIEC** approximates ShigaTyper's checkpoint 3: `exact_set` requires `EclacY` and
  `excludes` the exemption genes `Sb9_wzx`/`Sb15_wzx`; `cadA` and ipaB plasmid-coverage
  nuances are documented as unmodelled in the note.

### N. meningitidis serogroups — meningotype panel (gene db)

`meningotype.json` + `meningotype.fa`: `ctrA` control gene, one `weighted_genes` rule per
serogroup over the Mothershed et al. 2004 (J Clin Microbiol 42:320–328) real-time panel
(`sacB`/A, `synD`/B, `synE`/C, `xcbB`/X, `synF`/Y, as named by the meningotype tool) — and
W/Y through the **EX7E allele probes** `synG_EX7E_P` / `synG_EX7E_G` at `identity_floor`
99.5 (see below). Fallback `NG`.

This is a cookbook fixture demonstrating the allele-probe trick. The production
serogroup database is `nme_sero`; it deliberately does not carry these probes
and instead emits a `NEXT STEP` note for the EX7E follow-up (see
[nme_sero.md](./nme_sero.md)).

### V. parahaemolyticus O and K — the Kaptive pattern (cluster db)

`vpa_ok.json` + `vpa_ok.gbk`: OAgc/CPSgc-like loci after the Kaptive databases of
van der Graaf-van Bloois et al. 2023 (Microb Genom 9:mgen001007; 16 O and 71 K serotypes).
Three schemes:

- `o_group` — `cluster_match` rules (coverage 0.55 / identity 0.25 / key genes 0.2, floors
  95/95) with fallback `OUT` (O untypeable). The `O3/O13` rule encodes the combined label:
  the O3 and O13 loci contain the same genes and cannot be distinguished by gene content.
- `k_group` — the same shape over the K loci, fallback `KUT` (K untypeable).
- `serotype` — the `"{o_group}:{k_group}"` compose scheme documenting the panel output.

The vpa_ok cookbook document installs as **one merged database** rendering
`gspec.cluster/2`: every scheme is called per file (`o_group`, `k_group`, then the
`serotype` compose rendered from its ingredients — `O3/O13:K6` in one scan), and its
TSV row puts the composed serotype FIRST and then gives each scheme its call plus the
winning locus's own evidence (coverage, identity, gene counts, missing ids):
`FILE SEROTYPE O_GROUP O_LOCUS O_COVERAGE ... K_GROUP K_LOCUS K_COVERAGE ...`. The
historical `/1` install —
**two databases** (`vp_o`, `vp_k`) built from the same GBK with one scheme each,
exactly how Kaptive ships separate O and K databases — remains fully valid: a
single-scheme document keeps rendering byte-frozen `gspec.cluster/1`, and the split
is still what you want when the O and K calls belong to different pipelines. The
test suite asserts the merged /2 goldens (`cluster2_vp_o3k6`, `cluster2_vp_none`)
and the split /1 calls (`O3/O13`, `K6`) side by side.

### Merged Kaptive O+K panels — `kpn_ok`, `kox_ok`, `aba_ok` (fetch-on-demand cluster dbs)

`gspec db fetch -d kpn_ok` (and `kox_ok` / `aba_ok`) generates its two-scheme
`typing.json` at fetch time from the downloaded Kaptive O/K GenBank files (no GPL-derived
asset is committed). Family schemes are scoped by `locus_prefix`: `o_group` on `OL` and
`k_group` on `KL` for Klebsiella, `oc_group` on `OC` and `k_group` on `KL` for
`aba_ok`. Rules use the Kaptive-style `alignment` component (weight 1, `scale_bp` = the
family's longest locus) over `cluster_match` with 50/90 coverage/identity floors and
key-genes weight 0: every rule lists its locus's whole gene set (or alternative
`groups` for same-type sibling loci such as O2α/K2/K3), so matched reference bases
weighted by key-gene presence rank longer, better-aligned loci first and partial
assemblies still resolve their best candidate; a 0.01 cutoff keeps no-evidence loci on
the `OUT` / `KUT` fallback. Loci whose source type is literal `unknown` (no assigned
Kaptive serotype, e.g. `KL106`) call the family fallback `KUT` / `OUT` with
`locus_status: unknown_locus` and `locus_confidence: typeable` when the locus itself is
fully detected; the molecular serotype still names the locus (`OL2α.2:KL106`). The
`cluster.json` profile supplies `primary_secondary` coverage,
`fallback_evidence`, `min_gene_cov: 50`, `min_gene_id: 85`,
`secondary_alignments: 1000`, `secondary_ratio: 0.5`, and typeable 50/90 confidence.
Locus ids are the Kaptive source-note locus names (`OL2α.2`, `KL24`, `OCL1`) and
`Extra genes:` fragments are not loci, so one scan renders `gspec.cluster/2` with two
leading compose columns like `vpa_ok`: `SEROTYPE` (`O2α:K24` / `OC1:K1`, from the called
phenotypes) and `MOLECULAR_SEROTYPE` (`OL2α.1:KL24` / `OCL1:KL22`, from the winning locus
ids via `compose_source: "winner_locus"`), followed by the family call and evidence
columns.

### V. cholerae O1/O139 and Ogawa/Inaba (cluster db)

`cholerae.json` + `cholerae.gbk`: loci `wbe` (O1: `wbeV`, `wbeW`, `wbeT`) and `wbm` (O139:
`wbmV`, `wbmW`, `wbfZ`) plus a non-typeable `wbc` locus, with two schemes:

- `serogroup` — `cluster_match` O1 / O139 with fallback `non-O1/non-O139`. The O139 rule's
  note records the **wbfZ trap**: the `wb*` cassette is exchanged through the conserved
  `gmhD`/`rjg` junctions, so environmental serogroups can carry O139-like cassettes and trip
  single-gene `wbfZ` assays (Sozhamannan et al. 1999, Infect Immun 67(10):5033-5040) — the rule keys
  on the whole `wbm` locus instead.
- `subserotype` — Ogawa/Inaba through the wbeT allele probe: **ogawa** = `weighted_genes`
  on `wbeT` at `identity_floor` 99.9 (the determinant is single mutations in the wbeT
  methyltransferase; Stroeher et al. 1992, PNAS 89:2566; BMC Microbiol 2013, 13:173);
  **inaba** = `wbeV` positive with `wbeT: -2.0` in `negative` (the Inaba definition:
  wbeT not clearing the allele floor), with the Hikojima note — rare, unstable, no stable
  reference, not determinable. A mutated-wbeT sample calls `O1` on the serogroup database
  and `inaba` on the subserotype database at the same time (the `cluster_vc_inaba` golden).

### Diarrheagenic E. coli — the dual-scheme designation (gene db)

`dec.json` + `dec.fa`: the DEC designation as **two schemes over one gene database** — the
typing/2 multi-scheme showcase. Both schemes use exact semantics (cutoff 1.0, margin 0.0),
`uidA` as the `control_gene`, fallback `non-DEC`, and one severity-ordered rule ladder
(EHEC > STEC/EPEC > ETEC > EIEC > EAEC — hybrids surface as the runner_up, decided by
declaration order):

| Pathotype | requires | requires_any | excludes |
|---|---|---|---|
| `EHEC` | `escV` | `stx1a`/`stx1b`/`stx2a`/`stx2b` | |
| `STEC` | | `stx1a`/`stx1b`/`stx2a`/`stx2b` | `escV` |
| `EPEC` | `escV`, `bfpB` | | |
| `EPEC_atypical` | `escV` | | `bfpB`, every stx subunit |
| `ETEC` | | `lt`/`sth`/`stp` | |
| `EIEC` | `invE` | | |
| `EAEC` (`gb4789_6`) | | `aggR`/`pic`/`astA` | |
| `EAEC` (`risk_monitoring`) | `aggR` | | |

- **`gb4789_6`** encodes the GB 4789.6-2016 panel semantics: EAEC is *any of* aggR/pic/astA.
- **`risk_monitoring`** encodes the current food-safety risk-monitoring variant
  (最新食品安全风险监测方案): aggR is mandatory — pic/astA alone are insufficient. A
  pic+astA isolate without aggR is `EAEC` under gb4789_6 and `non-DEC` under
  risk_monitoring — the headline divergence between the two schemes, locked by the
  `eco_dec_typing` golden (both calls in one `gspec.typing_result/1` document; the
  bundled database carries the same document).
- `EPEC_atypical` is declared *after* EHEC/STEC so stx-positive isolates never land there;
  escV+/bfpB−/stx− isolates fall through the typical-EPEC rule onto it.
- The fixture mirrors the rightsholder database's duplicated records (pic ×2, sth ×3 there;
  one duplicate each in the fixture): duplicate records collapse by gene name — blastn's
  `-culling_limit 1` keeps the best subject per query span and the engine folds one gene
  call per name.

## Neighbours from the mash prescreen (`neighbours`)

A ranked antigen panel may also read the screen's mash neighbours — the `mash__<label>`
rows a screen with a sketch library writes
([Mash prescreen](./screen.md#mash-prescreen)) — when its document declares
`neighbours` rules (the bundled `sen_sero` panel does; the rule values and what each
does are in [Databases](./databases.md#gene-panels-by-organism)). The rules only choose
between the panel's own answers:

- the panel is evaluated as before, then again cut down to the antigens of the nearest
  labels' serovars (the **candidates**); the cut's call is taken when it names a forwarded
  serovar, or its twin, and the whole panel did not settle on a name — or named a serovar
  the candidates contradict while the nearest candidate is within `strong_distance`;
- an O group no antigen gene read is supplied from candidates within `o_distance` that
  all carry one group, and the formula is looked up again — only when phase 1 was read.

Whatever the neighbours changed is in `NOTES` (`named from the antigens of the serovars
the nearest reference genomes put forward (Thompson, Singapore, Isangi); the whole panel
gave an ambiguous call (…)`, `O: C1 inferred from the nearest reference genomes (Thompson
99.95%); the O-antigen genes were not read`), a call the neighbours completed is never
`high`, the supplied gene stays out of `GENES`, and the call carries the neighbours as
evidence: `neighbours` in the JSON document (`["Thompson 99.95", "Singapore 99.11"]`,
nearest first) and `nearest reference genomes: …` in `NOTES`. Without rules, or for a
table without such rows, nothing changes.

```json
{"phenotype": "Thompson", "antigenic_formula": "6,7,_14_:k:1,5", "score": 1.0,
 "confidence": "medium", "components": [{"name": "antigen:h1_k__14", "score": 1.0}, …],
 "neighbours": ["Thompson 99.95", "Singapore 99.11"],
 "notes": ["formula 6,7,_14_:k:1,5", "H1: k via h1_k__14 (100.00% id, 100.00% cov)", …,
           "O: C1 inferred from the nearest reference genomes (Thompson 99.95%); the O-antigen genes were not read", …]}
```

## The allele probe trick (and its successor)

Two cookbook schemes discriminate alleles — not genes — using presence/absence primitives:

- **EX7E (meningotype)**: the synG EX7E motif peptide reads P in serogroup W, G in Y, S in
  dual W/Y (meningotype's `menwy` check). The fixture carries the two allele sequences as
  separate probe records at `identity_floor` 99.5: only the exact allele clears the floor,
  because a single SNP in a ~120 bp probe already drops below 99.5% identity.
- **wbeT (cholerae)**: Ogawa vs Inaba is single mutations in wbeT, so ogawa requires wbeT
  at 99.9 and inaba is the negative rule — an inactivating mutation (98% identity) still
  maps, still counts as a present gene for the locus rules, but fails the allele floor.

Two practical constraints:

- The probe records must **stand alone** in the database. gspec runs blastn with abricate's
  `-culling_limit 1` (parity is a feature), and a long record containing the probe region
  would shadow the probe's alignment — so the meningotype fixture has no full-length synG
  record next to the probes.
- An allele *between* the probes (the dual W/Y S motif, or a novel wbeT missense) clears
  neither floor and lands on the fallback — allele-level ambiguity, surfaced as a low
  confidence call.

When a future `allele_match` primitive lands (pattern + allele table, judged on the aligned
query sequence the way meningotype translates its EX7E window), both tricks supersede to a
single rule with explicit alleles.

## Calibration and the learned_linear outlook

Tuning thresholds against labeled assemblies is what
[`scripts/cluster_calibration.py`](https://github.com/indexofire/gspec/blob/main/scripts/cluster_calibration.py)
is for (developer tool): point it at a typed cluster database and a label TSV and it prints
the per-expected-phenotype score distribution, the called×expected agreement matrix, and the
divergence list:

```console
$ python scripts/cluster_calibration.py mycps --datadir ./db labels.tsv
```

That report is the loop a future `learned_linear` training flow consumes: the feature
vectors (`gene:<id>:cov|ident|present`, `cluster:<locus>:coverage|identity`) are exactly the
calibration columns, so a trained model drops into the same scheme as one more rule.

## Building and typing a cookbook scheme

```console
$ gspec db build doumith doumith.fa --typing doumith.json
{"db":"doumith","records":5,"dbtype":"nucl","destination":".../doumith"}

$ gspec screen lm_4b.fa --db doumith --format tsv --output lm_4b.tsv --quiet
$ gspec typing lm_4b.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
lm_4b.fa	doumith	4b-4d-4e	-	orf2110;orf2819;prs	high	1.0000	1/2a-3a (0.0000)	...

$ gspec screen vc_inaba.fa --db vc_subserotype --quiet
FILE      BEST_LOCUS  TYPE  PHENOTYPE  COVERAGE  IDENTITY  PRESENT  PARTIAL  MISSING_IDS
vc_inaba.fa  wbe      O1    inaba      100.00    99.44     3        0        -
```

The second block is the cluster exception: a typed cluster database designates inside
`gspec screen` (no second stage — there is no screen table to re-read).

The cluster O/K pattern: the merged /2 install (one scan, every scheme) and the
historical /1 split (one database per scheme):

```console
$ gspec db build vpa_ok vpa_ok.gbk --typing vpa_ok.json   # ONE merged db → gspec.cluster/2
$ gspec screen sample.fa --db vpa_ok --quiet
FILE      SEROTYPE   O_GROUP  O_LOCUS     O_COVERAGE  ...  K_GROUP  K_LOCUS  K_COVERAGE  ...
sample.fa O3/O13:K6  O3/O13   OL3_or_O13  100.00      ...  K6       KL6     100.00      ...

$ gspec db build vp_o vpa_ok.gbk --typing vp_o_group.json   # /1 split (one scheme each)
$ gspec db build vp_k vpa_ok.gbk --typing vp_k_group.json
$ gspec screen sample.fa --db vp_o --quiet   # → O3/O13
$ gspec screen sample.fa --db vp_k --quiet   # → K6
```
