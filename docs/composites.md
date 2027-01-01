# Composite databases: several panels and methods in one database

A composite database is a database directory whose `composite.json` plans an
analysis instead of describing one panel: several databases, several methods,
fused into one typing result. It is discovered by `gspec db list` (`KIND=composite`),
addressed by `gspec screen -d NAME`, and built with `gspec db build NAME -C
composite.json --bundle`. Real serotyping workflows need several
evidence layers whose tools, thresholds and databases differ: a marker panel (blastn, strict
identity, tiny references), a full-locus alignment (blastn with union coverage, or
minimap2), an optional PCR/SNP layer, a sketch library of labelled reference genomes
(mash). Until now those layers were stitched together by
scripts, which put the *fusion policy* — not just its parameters — outside configuration.

A **composite document** (`gspec.composite/1`) makes the fusion declarative: an ordered list of
stages, each naming a database (and optionally one of its schemes) plus the acceptance rule
for that stage's call. Stages evaluate in order and the **first accepted call wins**; every
stage's raw call is kept as evidence, so a two-layer call carries its audit trail.

```json
{
  "schema": "gspec.composite/1",
  "name": "cje_penner",
  "fallback": "untypeable (atypical/novel CPS locus or non-jejuni)",
  "stages": [
    {"name": "marker",  "db": "cje_hs_marker", "scheme": "hs_marker_vote",
     "tier": "B", "min_score": 0.30},
    {"name": "locus_a", "db": "cje_cps_locus",  "scheme": "tier_a",
     "tier": "A", "min_score": 0.85},
    {"name": "locus_b", "db": "cje_cps_locus",  "scheme": "tier_b",
     "tier": "B", "min_score": 0.50},
    {"name": "locus_c", "db": "cje_cps_locus",  "scheme": "tier_c",
     "tier": "C", "min_score": 0.30}
  ]
}
```

```console
$ gspec db build cje_penner -C composite.json --bundle
$ gspec screen -d cje_penner -t 16 -j 8 *.fna
FILE                  COMPOSITE    PHENOTYPE  TIER  STAGE     SCORE   EVIDENCE
GCF_000009085.1.fna   cje_penner   HS2        B     marker    1.0000  marker=HS2(1.0000)|locus_a=HS4c (HS4/13/43/50/62/65 complex)(0.9957)|…
GCF_000163975.1.fna   cje_penner   HS37       B     locus_b   0.7042  marker=-|locus_a=-|locus_b=HS37(0.7042)|locus_c=HS37(0.7042)
```

`--format json` emits `gspec.composite_result/1`: the fused call plus a per-stage
`evidence` map (`phenotype`, `score`, `confidence`, `scheme`), so downstream consumers can
audit or re-fuse without re-aligning.

`--format tsv` (the default) and `--format csv` stream one fused row per input as soon as
that genome finishes all its stages — the header prints once, rows arrive in input order, and
`--output FILE` persists the streamed rows. `--format json` stays one document written at the
end. With `--jobs N` independent genomes run in parallel workers; every genome still goes
through all stages, so the final rows are byte-identical to a sequential run.

## Stage fields

| Field | Meaning |
|---|---|
| `name` | Evidence label; must be unique across the composite |
| `db` | Installed database to screen and type (a `pcr` stage's `db` is a label, and so is a `mash` stage's when it names its own `library`) |
| `scheme` | Scheme name inside that database; omit when the document declares exactly one |
| `tier` | Label that flows to the result's `TIER` column (`A`, `B`, `C`, …) |
| `min_score` | Reject a stage's call below this score (0..1) |
| `require_confidence` | `any` (default) or `high` (accept only high-confidence calls) |
| `min_cluster_cov` / `min_gene_cov` | Cluster databases only: the `-C` / `-g` gate for this stage, so one locus database can serve several tiers |
| `library` | `mash` stages only: the sketch library (`mash.json` or its directory), relative to the document or absolute; omit to use the one `db` declares beside itself |
| `max_distance` / `strong_distance` / `margin` / `min_shared` | `mash` stages only: the acceptance rule — see [Mash stages](#mash-stages-the-genomes-nearest-labelled-reference) |

## Building a composite (installed under `<datadir>/<name>`)

A composite **is** a database — one whose document plans several panels — so it is
created, listed and addressed like any other:

```console
$ gspec db build NAME -C cje_penner.json          # validate + copy (+ primer sidecars)
~/.local/share/gspec/db/<composite>/cje_penner/composite.json
$ gspec db list
cje_penner	marker_a(db:cje_hs_marker), …, pcr(pcr:primers)
$ gspec screen -d cje_penner -t 16 -j 8 *.fna
```

Layout (one directory per composite, so relative primer files travel with it):

```text
<datadir>/<composite>/<name>/composite.json
<datadir>/<composite>/<name>/<primer files>
<datadir>/<composite>/<name>/<sketch library>/   # mash stages: mash.json, the sketch, the label table
```

`gspec db build NAME -C composite.json` validates the document, copies it as
`composite.json` plus every relative primer file and relative sketch library it
references, and checks that every `kind: "db"` stage's database is installed (a PCR
stage's `db` is a label, not a database; a `mash` stage's is a database only when it
names no `library` of its own). `--force` replaces an existing database; rename one
with `gspec db rename OLD NEW`; address one with `-C`/`--composite` or by name with
`gspec screen -d NAME`.

### Self-contained bundle (`--bundle`)

A composite is often handed to someone else, and the panels it names are the
bulk of what has to travel with it. `--bundle` copies them in and pins `db_root`, so
the installed directory runs on a machine that has none of those databases:

```console
$ gspec db build NAME -C cje_penner.json --bundle
$ find ~/.local/share/gspec/db/<composite>/cje_penner -maxdepth 2 -type d
…/<composite>/cje_penner
…/<composite>/cje_penner/dbs
…/<composite>/cje_penner/dbs/cje_hs_marker
…/<composite>/cje_penner/dbs/cje_cps_locus
```

```json
{"schema": "gspec.composite/1", "name": "cje_penner", "db_root": "dbs", "stages": [ … ]}
```

A composite database directory therefore holds `composite.json`, its primer
sidecars, its manifest and (with `--bundle`) `dbs/`. Copying the directory into a
datadir — or pointing `-D` at a directory that contains it — is all a colleague
needs.

Resolution order for a stage's `db`: the bundle's `dbs/<name>` first, then the
datadir. Copy the directory anywhere and run it with an empty datadir — the result
is identical (verified byte for byte against the installed databases). `db_root`
must be relative to the document and may not traverse upwards.

A relative `library` of a `mash` stage travels the same way as a primer file: its
`mash.json`, sketch and label table are copied into `<name>/<library>/`, so the
document's relative path keeps resolving. A `mash` stage without `library` reads the
library its `db` database declares; `--bundle` copies that database's directory but
not the sketch files its `mash.json` names elsewhere — give such a document absolute
paths, or copy the library and name it relatively.

Bundling is **not** the same as merging the databases into one: the layers
(tier schemes, PCR stage, conflict rules, per-stage evidence) are preserved, only
the distribution unit becomes a single directory.

## How a run executes

1. **Group by database.** Stages naming the same database share one screen run, so a locus
   database carrying `tier_a`/`tier_b`/`tier_c` schemes is aligned once and typed once
   (three stages, one alignment). Cluster stages re-screen only when their gate overrides
   differ. A `mash` stage screens nothing — it reads a sketch library — so a composite
   made only of mash stages runs no alignment at all.
2. **Screen.** Each stage's database is screened through the same path `gspec screen` uses,
   so its own `screen.json` defaults apply — including the `gspec.screen/2` evidence model
   (`coverage: "union"`, `dedup: "subject"`, `min_aligned_len`), which is what makes a
   divergent or repeat-laden locus measurable at all, and the mash prescreen when the
   database declares a `mash.json` beside itself (its neighbour rows ride the table into
   the typing stage; see [Typing](typing.md)).
3. **Type.** Gene databases designate per file through their typing document; cluster
   databases are already designated by their screen (`gspec.cluster/1` or `/2`), and the
   composite reads the scheme's call from it.
4. **Fuse.** Stages are visited in document order; the first accepted call wins. Nothing
   about thresholds or phenotype logic lives in the composite — it only decides which stage's
   call wins and keeps every stage's evidence.

## Why not one database?

Three reasons, all of them structural rather than stylistic:

- **A database is one engine, one input kind.** A gene database is blastn over a FASTA
  panel; a cluster database is minimap2 over annotated loci. Fusing them inside one database
  would mean one engine or two incompatible evidence models.
- **Cluster rules have no locus scope.** `cluster_match` scores *the best locus* of the
  report for every rule, so a rule cannot say "only evaluate the HS4c reference". Per-tier
  specificity belongs to a gene database plus `best_hit`, not to a cluster rule set.
- **Fallback needs an order.** The primitives (`cutoff`, `ambiguity_margin`, `compose`) rank
  *inside* one scheme. "Marker first, then tiers, else untypeable" is an ordering across
  schemes and databases — that is what a composite declares.

## PCR stages: refine a call with an assay

### Stage kinds: the methods a scheme can mix

A composite document is an **analysis scheme**: ordered evidence stages, each one
method, fused into one call. Five method families are available today, and a
document may combine them freely:

| `kind` | Method | Engine | Evidence it contributes |
|---|---|---|---|
| `db` (gene) | marker / allele panel | blastn (+ `gspec.screen/2` coverage model) | per-gene coverage/identity → `weighted_genes` / `exact_set` / `best_hit` |
| `db` (cluster) | whole-locus typing | minimap2 (asm20) | locus coverage/identity + key genes/k-mers → `cluster_match` |
| `kmer` | alignment-free k-mer substrate | none (pure Python, process-parallel) | differential k-mer set hit fraction → phenotype |
| `pcr` | in-silico PCR | `gseek.ispcr` (pure stdlib) | product size per pair → override / subtype bracket |
| `mash` | sketch library of labelled reference genomes | `mash dist` (MinHash, no alignment) | nearest label + mash distance → phenotype, or a tie that defers |

A `kmer` stage reads the database's `gspec.kmerdb/1` sidecar (the same substrate
`spn_sero` uses for SNP-level pairs) and maps sets to phenotypes declaratively:

```json
{"name": "snps", "kind": "kmer", "db": "cje_cps_kmer", "tier": "K",
 "sets": [{"set": "HS4.diff", "phenotype": "HS4c (HS4/13/43/50/62/65 complex)",
           "min_fraction": 0.5}]}
```

The same scheme can therefore read blastn markers, blastn loci, minimap2 loci,
k-mer sets, PCR products and whole-genome sketches, in the order that matches the
assay it implements. Mixing is measured, not assumed: on the *C. jejuni* Penner set
those four alignment, k-mer and PCR families agree with the CjejuniTyper reference at
100% (marker tier A), 94.2% (minimap2 locus db) and 94.8% (k-mer sets)
independently, and the fused answer is 98.6% on the 600-genome check set.

A `kind: "pcr"` stage is the refinement half of a composite. It does not designate
from scratch: it runs an in-silico PCR (`gseek.ispcr`, pure stdlib — no exonerate
or ipcress) and either overrides the call the cascade made (the assay is
authoritative) or brackets a complex type into a subtype. Everything is declared:
the primer set, the mismatch budget, and the ordered rules.

```json
{"name": "pcr", "kind": "pcr", "db": "primers", "tier": "PCR",
 "primers": "cje_penner_primers.json", "max_mismatches": 2,
 "rules": [
   {"products": [{"name": "HS55_target", "min_size": 300, "max_size": 400}],
    "set": "HS55"},
   {"when": ["HS4c"],
    "products": [{"name": "HS4B_target", "min_size": 625, "max_size": 680}],
    "set": "HS4c (HS16/64)"}
 ]}
```

| Field | Meaning |
|---|---|
| `primers` | `gseek.primers/1` JSON or a TSV table (`name`, `forward`, `reverse`, optional `min_size`, `max_size`, `max_mismatches`); a relative path resolves next to the composite document |
| `max_mismatches` | Substitution budget per primer (a pair may override it in the table) |
| `rules` | Ordered rules; the first applicable one wins, mirroring a published if/elif cascade |
| `rules[].products` | Every listed product must amplify inside its own size window |
| `rules[].when` | Restrict the rule to calls whose base type matches (`HS4c (HS4 … complex)` matches `"HS4c"`) — the bracket case |
| `rules[].set` | The literal new phenotype, brackets included |
| `report_all_products` | Scan the whole primer set for evidence instead of only the pairs the rules name (default off: fewer genome scans) |

Semantics worth knowing:

- **Only the rule-named primer pairs are scanned** by default, so a 30-pair
  reference panel costs the runtime of the 7 pairs the rules actually use.
- **A PCR stage never invents a call**: without a matching product the cascade's
  call, tier and stage stay untouched, and `EVIDENCE` shows `pcr=-`.
- **The call's evidence is auditable**: `EVIDENCE` renders `pcr=HS55_target(334bp)`.
- **`when` gates on the base type**, so a bracket rule cannot fire on an
  unrelated call, and a bracketed call keeps the assay's stage/tier (`PCR`).
- **Substitutions only**: primer matching allows `max_mismatches` substitutions
  per primer; indel-bearing primer sites (which ipcress aligns) are not modelled.

## Worked recipe: *C. jejuni* Penner (`cje_penner`) {#cje-penner}

> **Dedicated protocol guide:** [*C. jejuni* Penner typing — `cje_penner`](./cje_penner.md)
> covers the rationale for the composite design, each stage and its acceptance rule, the
> Poly 2015 PCR bracket table, result-column interpretation, usage and limitations.

The wheel ships a ready-made recipe as the bundled composite database
`cje_penner` (`src/gspec/data/dbs/cje_penner/`): `cje_cpsv2` supplies the
conservative full-locus category, `cje_cps` is a fallback for assemblies where
the locus is untypeable, and the Poly 2015 multiplex primers (the same primer
table CjejuniTyper uses in its step 4) bracket a successful locus call. The
recipe implements the complex brackets only; CjejuniTyper's HS29/HS55
overrides and the HS8/17 BLASTX / HS23/36 poly-G/C brackets are separate
methods and are not part of this document. There is nothing to download: the
composite and its two panels materialize from the wheel on first use.

```console
$ gspec db setup -d cje_penner        # optional: install the recipe + panels now
$ gspec screen -d cje_penner assembly.fna -f json
```

The document is three layers:

```json
{"schema": "gspec.composite/1", "name": "cje_penner",
 "fallback": "untypeable (atypical/novel CPS locus or non-jejuni)",
 "stages": [
   {"name": "locus", "db": "cje_cpsv2", "scheme": "penner_cps_v2", "tier": "A"},
   {"name": "amplicon", "db": "cje_cps", "scheme": "penner_cps", "tier": "AMP",
    "require_confidence": "high"},
   {"name": "pcr", "kind": "pcr", "db": "primers", "tier": "PCR",
    "primers": "cje_penner_primers.tsv", "max_mismatches": 2,
    "rules": [
      {"when": ["HS4c"], "products": [{"name": "Mu_HS4B", "min_size": 625, "max_size": 680}],
       "set": "HS4c (HS16/64*)"},
      {"when": ["HS45c"], "products": [{"name": "Mu_HS32", "min_size": 400, "max_size": 440}],
       "set": "HS45c (HS32*)"}
    ]}]}
```

The `amplicon` stage is a **fallback, not a second base call**: it is accepted
only when the locus stage returns no call, and the result is reported with
`TIER=AMP`, `STAGE=amplicon`. It is the sensitivity layer for draft assemblies
where a 15–42 kb CPS locus is fragmented or only partially covered; it does
not override a successful locus call and does not add resolution inside a
complex. Species identification stays upstream (`gside`): `lpxA` is the
panel's amplification/quality control, not a species gate.

Representative calls:

```text
HS4c (HS16/64*)     HS4B PCR positive on an HS4c locus
HS45c (HS32*)      HS32 band
HS45c (HS60*)      HS60 band
HS15c (HS58*)      HS58 band
HS1c (HS1/44*)     Poly 2015 HS1/HS44 bands (gspec extension)
HS5_31c (HS31*)    HS5/31 + HS15 bands
HS4c (…)           no bracket band; keep the conservative locus category
HS15               amplicon-only fallback (locus untypeable)
HS64               amplicon-only fallback (fragmented HS4 locus)
```

`HS4c (HS16/64*)` is deliberately joint: Poly 2015 can separate HS16 from
HS64 with the HS52 band, but the paper marks that band as an unexpected
product, so the recipe keeps the conservative bracket and leaves the raw
product in `EVIDENCE`. A PCR conflict never overrides the locus call.

**FASTA vs FASTQ.** `cje_penner` is assembly-only: `gseek.ispcr` needs a
sequence, and the base call needs a 15–42 kb locus. Short reads use the
amplicon panel directly, at amplicon level:

```console
$ gspec screen -d cje_cps -1 R1.fq.gz -2 R2.fq.gz -f json
```

To obtain `HS4c (HS16/64*)` from FASTQ, assemble first and run the FASTA
path. `gspec db info -d cje_penner` carries the provenance, the primer table
and the caveats; the document and primer sidecar ship under
`src/gspec/data/dbs/cje_penner/` and are installed beside the composite.

## Mash stages: the genome's nearest labelled reference

A `kind: "mash"` stage asks a different question from an alignment: not *which gene
is there* but *which labelled reference genome is this genome*. `mash dist` compares
a MinHash sketch of the whole genome against a sketch library (`gspec.sketchdb/1`:
one sketch per reference genome, and a label table saying what each one is — a
serovar, a sequence type, a species), with no alignment and a run time that does not
depend on how many references the library holds. That makes it the natural
**fallback** of an antigen cascade — the stage that names the genomes whose antigen
genes were not read — and a cheap **evidence column** on every call.

```json
{"name": "near", "kind": "mash", "db": "sen_sero", "tier": "N",
 "max_distance": 0.05, "strong_distance": 0.002, "margin": 0.002, "min_shared": 0.5}
```

| Field | Meaning |
|---|---|
| `library` | The sketch library: a `mash.json`, or the directory holding it, read relative to the document (and copied beside it on install) or absolute. Omitted: the library the stage's `db` database declares beside itself (`<db>/mash.json`) — the one a plain `gspec screen` of that database takes its neighbour rows from |
| `max_distance` | The nearest label is the call when its mash distance is at most this (default `0.05`); farther, it is evidence only |
| `strong_distance` | Within this distance (default `0.002`) the call's confidence is `high`; between it and `max_distance`, `medium`. It may not exceed `max_distance` |
| `margin` | Another label within this distance of the nearest's distance (default `0.002`) makes the call a tie |
| `min_shared` | A neighbour sharing a smaller fraction of its hashes than this (default `0.5`) is no evidence: a small distance on few shared hashes means little |

The stage's call follows one rule with three outcomes:

- **A close, unique neighbour** — within `max_distance`, no tie, enough shared
  hashes — is the call: the label, confidence `high` within `strong_distance` and
  `medium` beyond it, `score` mash's identity estimate (`1 − distance`). It enters
  the cascade like any other stage's call, so `min_score` and `require_confidence`
  apply to it as usual.
- **A tie** — a second label within `margin` — reads `A or B` at confidence `low`,
  which the cascade never accepts, so the next stage decides. Twins and phase
  variants share a genome; a sketch cannot tell them apart, and the stage says so
  instead of guessing.
- **A distant or poorly shared neighbour** reads as its label at confidence `low`:
  evidence only. A genome far from every reference in the library (another species,
  a contaminated assembly) names nothing.

The label still shows in `EVIDENCE` in every case (`near=Typhimurium(0.9990)`,
`near=Typhimurium or Typhimurium monophasic variant(0.9990)`), so a call made by a
later stage carries what the neighbours said beside it.

Semantics worth knowing:

- **One `mash dist` per genome per stage**, whatever the library's size. `-t` is
  passed to it and `-j` genomes run at once, as for a BLAST stage; nothing is
  cached, because the run takes seconds rather than the minutes an alignment does.
- **`scheme` is `mash`** in the evidence map. The stage's `db` names the database
  whose library is read, or is a label when `library` is given.
- **The library is a sidecar, not a panel**: `db fetch` never downloads one. It lives
  beside the database it belongs to (the bundled `sen_sero` ships its own, unpacked into
  the installed database on first use) or next to the composite document, and its labels
  are the vocabulary the stage can call — a library labelled by serovar calls serovars,
  one labelled by species calls species.
- **It is not the same as a `db` stage's neighbour rows.** A gene database that
  declares a `mash.json` gets `mash__<label>` rows in its screen table, and its
  typing document's `neighbours` rules use them to *complete* the panel's own call
  ([Typing](typing.md)); there the neighbours never name a serovar on their own. A
  `mash` stage names one on its own — within the rule above — which is exactly
  what a fallback stage must do.

## Running a scheme through `screen`

An installed scheme is also addressable as a database name, because that is how
most people look for one:

```console
$ gspec screen -d cje_penner -t 16 -j 8 *.fna     # fused typing result
```

`screen` refuses database-only flags for a scheme (each stage carries its own
thresholds in the document) and emits the same table as `gspec screen`
(`gspec.composite_result/1` under `--format json`). Build or replace a scheme with
`gspec db build NAME -C FILE`, list it with `gspec db list`, and rename it with
`gspec db rename`.

## Relation to `gspec typing`

`gspec typing` designates one database's screen table and renders one row per (file, scheme).
`gspec screen` orchestrates several of those and renders one row per file. Use `typing`
when one panel answers your question, and a composite when a call needs several layers.

A composite names a *plan*, not a panel: `screen -d <composite>` runs it end to end.
For a single-panel alternative with the same content, build the panels into one database
instead (see the `cje_penner_single` example) — that trades the layering for a plain
`screen`/`typing` pair.
