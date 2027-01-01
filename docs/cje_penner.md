# *Campylobacter jejuni* Penner typing — `cje_penner` protocol guide {#cje-penner-guide}

`cje_penner` is the bundled **composite** database for molecular Penner (heat-stable
capsular polysaccharide, CPS) typing of *Campylobacter jejuni*. It combines three
evidence layers in one `gspec screen -d cje_penner` command:

1. **`locus` (TIER=A)** — conservative full CPS-locus category from `cje_cpsv2`
   (CjejuniTyper conversion, 31 categories).
2. **`amplicon` (TIER=AMP)** — Poly 2015 multiplex-PCR amplicon profile from
   `cje_cps`, used only as a sensitivity fallback when the full-locus call is
   untypeable/absent.
3. **`pcr` (TIER=PCR)** — Poly 2015 primer product-size brackets that resolve some
   species-level complexes when the base call matches the complex.

The result is a fused call plus every stage's raw evidence, so the winning layer and
the reason for it remain auditable. `cje_penner` is assembly-only and is not a full
CjejuniTyper port: species identification stays upstream, `lpxA` is an amplification/QC
control rather than a species gate, and the specifically described limitations are listed
below.

## Why molecular Penner typing needs a composite

The Penner scheme is a serological classification of heat-stable CPS antigens: 47
Penner serotypes collapse into roughly 35 capsule types/complexes because several
serotypes share the same CPS locus. The CPS locus is 15–42 kb, rich in phase-variable
homopolymeric tracts and recombination, and draft genomes may contain it only partially or
on several contigs.

A single genomic method leaves one of three gaps:

- **Full-locus comparison (`cje_cpsv2`) is the most specific base layer**, and gives the
  conservative CjejuniTyper category at 90% identity / 60% reference coverage with
  cross-type exclusions. It requires enough intact CPS locus sequence; fragmented draft
  assemblies, atypical or novel loci fall through as untypeable.
- **Amplicon PCR (`cje_cps`) is the sensitivity layer**: it detects short CPS targets
  from Poly 2015 and still works when a 15–42 kb locus is fragmented or only partially
  assembled. It is broader and less specific than a full-locus call (cross-reacting
  bands and shared amplicons exist), so it must not override a successful full-locus call
  or be promoted to a serological result.
- **Primer product brackets (`pcr`) resolve inside complexes**: the conservative
  full-locus categories deliberately merge members whose CPS loci are too similar to
  separate (for example HS4c = HS4/13/43/50/62/65). Poly 2015 Table 3/4 primer banding
  patterns add genomic subtype brackets (for example `HS4c (HS16/64*)` from an HS4B band)
  without inventing a base call when no base call exists.

A composite expresses exactly that policy declaratively: ordered stages, first accepted
call wins, per-stage evidence retained, and a separate refinement layer for PCR products.
It is not one database with one rule set because the layers use different references,
different thresholds, different failure modes and different acceptance rules.

```text
assembly.fna
  │
  ├─ locus (A, cje_cpsv2) ── accepted (high-confidence exact locus match) ──► base call
  │        │ not accepted / untypeable
  │        ▼
  ├─ amplicon (AMP, cje_cps) ── accepted (high-confidence amplicon profile) ─► base call
  │        │ no accepted base call
  │        ▼
  │   fallback: untypeable (atypical/novel CPS locus or non-jejuni)
  │
  └─ pcr (PCR) on the base call: only if the winning base type matches a `when`
           rule and the required product size(s) fit → refine to the bracket,
           set TIER=PCR / STAGE=pcr; otherwise keep the base call unchanged.
```

## Database contents and provenance

The whole recipe ships in the wheel under `src/gspec/data/dbs/cje_penner/` and
materializes without network access on first use (`gspec db setup -d cje_penner` is
optional):

| Component | What it is | Role in the recipe | Provenance / license |
|---|---|---|---|
| `cje_penner/composite.json` | The `gspec.composite/1` recipe | Declares the three stages, fallback and PCR `when`/product-size rules | gspec-authored; shipped with the wheel |
| `cje_penner_primers.tsv` | 36 Poly 2015 Table 3 primer pairs (36 data rows) | In-silico PCR (`gseek.ispcr`, substitutions up to `max_mismatches: 2`) | Poly et al. 2015, CC0 |
| `cje_cpsv2` | 39 records: 38 full CPS locus references (15.7–41.7 kb) + `lpxA` QC control; `penner_cps_v2` scheme has 31 `exact_set` rules | `locus` stage, TIER=A | CjejuniTyper v1.01 conversion, CC BY 4.0; underlying loci from public INSDC/PubMLST accessions; converted 2026-11-07, evaluated/bundled 2026-11-14 |
| `cje_cps` | 42 records: 36 CPS amplicon targets + `lpxA` control + curated `HS45_2`–`HS45_5` alleles + `lpxA_2`; `penner_cps` scheme has 39 `exact_set` rules | `amplicon` stage, TIER=AMP | Poly et al. 2015 CC0 + NCBI public-domain accessions; gspec-curated additions noted above |

Both panels are ordinary stand-alone databases too (`gspec screen -d cje_cpsv2 ...` or
`gspec screen -d cje_cps ...`); `cje_penner` composes them and adds the PCR refinement.

### `locus` stage — full CPS locus base (TIER=A)

- Stage config: `{"name": "locus", "db": "cje_cpsv2", "scheme": "penner_cps_v2",
  "tier": "A"}` (accepts calls above score 0 with any non-low confidence; the scheme's
  exact-set rules produce 1.0 only when a single category matches).
- `penner_cps_v2` requires the `lpxA` control gene, then matches a full CPS reference
  at **≥90% identity and ≥60% reference coverage** with cross-type exclusions
  (`exact_set` cutoff 1.0). It reports one of 31 conservative categories, including
  complexes such as `HS4c (HS4/13/43/50/62/65 complex)`, `HS1c (HS1/44 complex)`,
  `HS5_31c (HS5/31 complex)`, `HS6_7c`, `HS8_17c`, `HS15c`, `HS23_36c`, `HS33_35`,
  `HS45c (HS45/32/60 complex)`.
- The panel's defaults (`screen.json`) use contig `minid: 90`, `mincov: 60`,
  `merge_fragments: true`; `lpxA` has an 80% identity floor. A missing `lpxA` or no
  matching/exclusive rule makes the scheme output its low-confidence fallback (not
  accepted by the composite), so the cascade continues.
- Why this is first: it has the highest specificity of the three layers when the locus is
  intact; a successful full-locus call is never overridden by an amplicon or PCR conflict.

### `amplicon` stage — Poly 2015 fallback (TIER=AMP)

- Stage config: `{"name": "amplicon", "db": "cje_cps", "scheme": "penner_cps",
  "tier": "AMP", "require_confidence": "high"}`.
- Only reached when the `locus` stage is not accepted (no full-locus call). It requires
  the `lpxA` control and a matching Poly 2015 Table 4 amplicon presence/absence pattern
  (`exact_set`, **≥95% identity and ≥90% coverage** for the rule; panel defaults
  `minid: 80`, `mincov: 80`, `merge_fragments: true`; `lpxA`/`HS12` have an 80% identity
  floor). `require_confidence: "high"` rejects ambiguous or fallback amplicon profiles.
- It is a **sensitivity fallback for fragmented/partial loci**, not a second full-locus
  call: a result with `TIER=AMP`, `STAGE=amplicon` means amplicon-only and must not be
  described as a full-locus or serologically validated type. The Poly 2015 caveats apply:
  the HS45 band also appears in HS5/31, HS32 and HS60 loci; `HS4/13/64`, `HS4 complex`,
  `HS6/7`, `HS8/17`, `HS23/36`, `HS33/35`, `HS5/31` are complex patterns; and a lone HS45
  amplicon is "HS45-like", not proof of the HS45 serotype.

### `pcr` stage — bracket refinement (TIER=PCR)

- Stage config: `{"name": "pcr", "kind": "pcr", "db": "primers", "tier": "PCR",
  "primers": "cje_penner_primers.tsv", "max_mismatches": 2, ...}`.
- It does **not** designate from scratch. After the cascade chooses a base call, it
  scans only primer pairs named by matching `when` rules (all cje_penner rules are
  `when`-gated to a base type) and checks the product-size windows. A negative/out-of-range
  product leaves the base phenotype, tier and stage untouched; the raw positive product
  still appears in `EVIDENCE` if amplified. A matching rule refines the phenotype, sets
  `TIER=PCR` and `STAGE=pcr`, and `SCORE` is the amplicon size in bp (for example
  `652.0000` for `Mu_HS4B`), not a score in [0, 1]. Rules are evaluated in declaration
  order, first match wins.

The nine bracket rules in `composite.json`:

| Base call (`when`) | Required PCR product(s) and size window | Refined phenotype (`set`) | Note |
|---|---|---|---|
| `HS4c` | `Mu_HS4B` 625–680 bp | `HS4c (HS16/64*)` | Deliberately joint: HS52 is an unexpected band in Poly 2015 and is not used |
| `HS45c` | `Mu_HS32` 400–440 bp | `HS45c (HS32*)` | HS8 is a documented cross-band |
| `HS45c` | `Mu_HS60` 220–260 bp | `HS45c (HS60*)` | |
| `HS45c` | `Mu_HS45` 110–150 bp | `HS45c (HS45*)` | Alone means HS45-like band |
| `HS15c` | `Mu_HS58` 70–120 bp | `HS15c (HS58*)` | |
| `HS1c` | `Mu_HS1` 590–630 bp | `HS1c (HS1*)` | gspec extension over separate Poly bands |
| `HS1c` | `Mu_HS44` 140–160 bp | `HS1c (HS44*)` | |
| `HS5_31c` | `Mu_HS31` 830–890 bp **and** `Mu_HS15` 300–400 bp | `HS5_31c (HS31*)` | HS15 band marks HS31 |
| `HS5_31c` | `Mu_HS31` 830–890 bp alone | `HS5_31c (HS5*)` | |

All brackets are **predicted genomic subtypes**, not serologically validated Penner
types. `HS4c (HS16/64*)` is intentionally kept joint; `HS1c (HS1/HS44*)` is a gspec
extension over Poly 2015's separate bands.

### Fallback (`TIER=-`, `STAGE=-`)

If neither `locus` nor `amplicon` produces an accepted call, the result is:

```text
untypeable (atypical/novel CPS locus or non-jejuni)
```

with `TIER=-`, `STAGE=-`, `SCORE=0.0000`. This is an expected outcome for novel/atypical
CPS loci, non-*C. jejuni* templates, a missing `lpxA` control, or profiles outside the
published panel — not necessarily a pipeline error. For `cje_penner`, the composite also
keeps the raw per-stage evidence, so you can see whether the locus was absent, the
amplicon pattern was non-high-confidence, or the PCR products did not match.

## Reading the output

`gspec screen -d cje_penner ...` emits the `gspec.composite_result/1` table (or JSON with
`--format json`). With multiple inputs, each assembly's row is streamed as soon as all three
stages finish for it (input order under `--jobs`); JSON is written once at the end:

| Column | Meaning |
|---|---|
| `FILE` | Input assembly path (basename with `-p`/`--nopath`) |
| `PIPELINE` | Composite name (`cje_penner`) |
| `PHENOTYPE` | Final fused call (locus/amplicon call, PCR-bracketed subtype, or fallback) |
| `TIER` | Label of the winning stage (`A`, `AMP`, `PCR`, or `-`); a static stage label, not an automatic threshold |
| `STAGE` | Winning stage name from `composite.json` (`locus`, `amplicon`, `pcr`, or `-`) |
| `SCORE` | Winning stage score: rule score for locus/amplicon (1.0 for exact-set match), amplicon size in bp for `STAGE=pcr`, 0.0 for fallback |
| `EVIDENCE` | Every stage's raw outcome joined by `\|`: `locus=...\|amplicon=...\|pcr=...`; `-` means none |

Representative real outputs from a 100-genome *C. jejuni* run:

```tsv
FILE                  PIPELINE    PHENOTYPE                                  TIER  STAGE      SCORE     EVIDENCE
GCF_001223745.1.fna   cje_penner  HS2                                        A     locus      1.0000    locus=HS2(1.0000)|amplicon=HS2(1.0000)|pcr=-
GCF_001224345.1.fna   cje_penner  HS64                                       AMP   amplicon   1.0000    locus=untypeable (...)(0.0000)|amplicon=HS64(1.0000)|pcr=-
GCF_001225185.1.fna   cje_penner  HS4c (HS16/64*)                            PCR   pcr        652.0000  locus=HS4c (HS4/13/43/50/62/65 complex)(1.0000)|amplicon=HS64(1.0000)|pcr=Mu_HS4B(652bp)
GCF_001762995.1.fna   cje_penner  untypeable (atypical/novel CPS locus...)  -     -          0.0000    locus=untypeable (...)(0.0000)|amplicon=untypeable (...)(0.0000)|pcr=-
```

In that run the layer distribution was 58 `A/locus`, 19 `AMP/amplicon`, 15 `PCR/pcr`,
and 8 `-/ -`. The JSON form (`gspec.composite_result/1`) carries the same fields plus each
stage's structured `evidence` (`phenotype`, `score`, `confidence`, `scheme` for database
stages; `products` for PCR) and the declared stage metadata.

Read the call as:

- `TIER=A, STAGE=locus`: a full CPS locus match — strongest base call in this recipe.
- `TIER=AMP, STAGE=amplicon`: locus untypeable/absent; Poly 2015 amplicon fallback only.
- `TIER=PCR, STAGE=pcr`: the base call was refined by a Poly 2015 primer bracket;
  treat the parenthetical subtype as a predicted genomic subtype.
- `TIER=-, STAGE=-`: no accepted call; inspect `EVIDENCE` for raw failures.

## Usage

```bash
# first use materializes cje_penner + cje_cpsv2 + cje_cps from the wheel
gspec db setup -d cje_penner

# describe provenance, primer table and caveats
gspec db info -d cje_penner

# one assembly
gspec screen -d cje_penner isolate.fna
gspec screen -d cje_penner isolate.fna --format json

# batches (composite stages are expensive; parallelize across genomes)
gspec screen -d cje_penner -j 8 -t 1 *.fna > cje_penner.tsv
```

`cje_penner` is **assembly FASTA only**. Short reads cannot provide the full 15–42 kb
locus and `gseek.ispcr` needs sequence; FASTQ positional/`-1/-2` input is rejected for the
composite. Use the amplicon panel directly for reads (results stay amplicon-level):

```bash
gspec screen -d cje_cps -1 R1.fastq.gz -2 R2.fastq.gz --format json
```

For a FASTQ sample that needs `HS4c (HS16/64*)`, assemble first and run the FASTA recipe.

The standalone full-locus panel is also available when you do not want fallback/composite
semantics:

```bash
gspec screen -d cje_cpsv2 isolate.fna --format json
```

## Limitations and caveats

- **Not a full CjejuniTyper port.** The recipe implements the conservative full-locus
  categories plus Poly 2015 complex brackets. CjejuniTyper's HS29/HS55 overrides, the
  HS8/17 BLASTX bracket, the HS23/36 poly-G/C bracket and other methods are not
  implemented here.
- **Complex-level reporting.** The 31 full-locus categories deliberately collapse some
  serotypes (HS4c, HS6/7c, HS8/17c, HS23/36c, HS33/35, HS45c, HS5/31c). Bracket subtypes
  are predicted genomic subtypes, not proven serological Penner types.
- **HS4c is kept joint (`HS16/64*`).** Poly 2015's HS52 band is an unexpected product and
  is not used to separate HS16 from HS64; `HS1c (HS1/HS44*)` is a gspec extension.
- **Species identification is upstream.** `lpxA` is an amplification/quality-control gate,
  not a *C. jejuni*-specific marker; *C. coli* can open it and even produce an
  amplicon-only HS call. Restrict use to *C. jejuni* subsp. *jejuni* and validate species
  separately.
- **Amplicon fallback is sensitivity, not specificity.** A lone HS45 band means
  "HS45-like amplicon", not HS45 serotype; HS32 and HS8 cross-band; `TIER=AMP` results
  should not be promoted to full-locus/serological results.
- **Full-locus sensitivity and novel loci.** `cje_cpsv2` requires ≥60% reference coverage;
  fragmented loci fall through to amplicon/fallback. Novel CPS loci sharing ≥85% coverage
  with a known type may be falsely typed (4/20 in the Khemnu novel-locus evaluation);
  review low-coverage matches manually.
- **Phase variation / assembly quality.** CPS loci vary in length and gene content; draft
  assemblies may fragment them. The composite only reads FASTA; assemble reads first.
- **Untypeable results are informative.** The Poly 2015 evaluation found 12.5–12.8%
  untypeable isolates; `untypeable` is the designed fallback for atypical/novel profiles
  and out-of-scope templates, not a crash.

## Provenance and references

The bundled content is redistributable under its component licenses (CC0 primer table and
CC BY 4.0 CjejuniTyper conversion; CC0/public-domain amplicon targets). Citations:

- Poly F, Serichantalergs O, Kuroiwa J, Pootong P, Mason C, Guerry P, Parker CT.
  *Updated Campylobacter jejuni Capsule PCR Multiplex Typing System and Its Application to
  Clinical Isolates from South and Southeast Asia.* PLoS ONE 2015;10(12):e0144349.
  doi:10.1371/journal.pone.0144349 (CC0).
- Poly F, Serichantalergs O, Schulman M, Ju J, Cates CN, Kanipes M, Mason C, Guerry P.
  *Discrimination of major capsular types of Campylobacter jejuni by multiplex PCR.*
  J Clin Microbiol 2011;49(5):1750–1757. doi:10.1128/JCM.01676-10.
- Juric D, Ferencak I, Gveric Grginic A, Zmak L, Tabain I. *CjejuniTyper: integrated
  in silico typing of Campylobacter jejuni capsule and lipooligosaccharide loci with
  GBS-associated genomic profiling.* Front Microbiol 2026;17:1943123.
  doi:10.3389/fmicb.2026.1943123 (database conversion, CC BY 4.0; CjejuniTyper v1.01).
- Klena JD, Parker CT, Knibb K, Ibbitt JC, Devane PM, Horn ST, et al. *Differentiation of
  Campylobacter coli, Campylobacter jejuni, Campylobacter lari, and Campylobacter
  upsaliensis by a multiplex PCR developed from the nucleotide sequence of the lipid A gene
  lpxA.* J Clin Microbiol 2004;42(12):5549–5557. doi:10.1128/JCM.42.12.5549-5557.2004.
- Penner JL, Hennessy JN. *Passive hemagglutination technique for serotyping Campylobacter
  fetus subsp. jejuni on the basis of soluble heat-stable antigens.* J Clin Microbiol
  1980;12(6):732–737. doi:10.1128/jcm.12.6.732-737.1980.
- Pike BL, Guerry P, Poly F. *Global Distribution of Penner Serotypes: A Systematic
  Review.* PLoS ONE 2013;8(6):e67375. doi:10.1371/journal.pone.0067375.

For the general composite schema and execution engine see
[Composite databases](./composites.md); the standalone panels are documented in
[Databases](./databases.md).
