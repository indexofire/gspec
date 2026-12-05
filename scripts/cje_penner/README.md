# `cje_penner`: *C. jejuni* Penner CPS typing (locus + PCR)

`cje_penner` is a **local composite database** that reproduces the two-stage
Penner CPS logic used by CjejuniTyper:

```text
locus  : cje_cpsv2 / penner_cps_v2   → conservative category (HS4c, HS45c, …)
pcr    : Poly 2015 primers            → bracket inside that category
```

It is not a new panel: `cje_cpsv2` supplies the full-locus base call, and the
Poly 2015 multiplex primers (the same primer table CjejuniTyper uses in its
step 4) refine it. A PCR bracket is only applied when the base type matches
the rule's `when`; conflicts keep the conservative locus call.

**Scope.** This recipe implements the *complex brackets* (HS4c, HS45c, HS15c,
HS1c, HS5_31c). It does not implement CjejuniTyper's HS29/HS55 overrides, the
HS8/17 BLASTX bracket, or the HS23/36 poly-G/C bracket — those are separate
methods, not PCR-product rules.

## Build

From the repository checkout, with the pixi environment:

```bash
.pixi/envs/default/bin/python scripts/cje_penner/build.py
```

The script:

1. materializes `cje_cpsv2` (and `cje_cps`, for the reads path) from the wheel
   if they are not installed;
2. builds `cje_penner` with `--bundle`, so the installed composite carries its
   own `cje_cpsv2` copy and primer table.

Options:

```text
--datadir PATH     gspec datadir (default: $GSPEC_DATADIR / XDG / ~/.local/share/gspec/db)
--name NAME        installed composite name (default: cje_penner)
--force            replace an existing composite of the same name
--no-bundle        reference the installed cje_cpsv2 instead of copying it
--quiet            suppress progress messages
```

To refresh a stale datadir first:

```bash
gspec db setup -d cje_cpsv2 --force
gspec db setup -d cje_cps --force
```

## FASTA (assembly)

```bash
gspec screen -d cje_penner assembly.fna -f json -o result.json
```

Example calls:

```text
HS4c (HS16/64*)     HS4B PCR positive, HS4c locus
HS45c (HS32*)      HS32 band
HS45c (HS60*)      HS60 band
HS45c (HS45*)      HS45 band alone
HS15c (HS58*)      HS58 band
HS1c (HS1*)        HS1 band
HS1c (HS44*)       HS44 band
HS5_31c (HS5*)     HS5/31 band alone
HS5_31c (HS31*)    HS5/31 + HS15 bands
HS4c (…)           no bracket band; conservative locus category
```

`HS4c (HS16/64*)` is deliberately joint. Poly 2015 separates HS16 from HS64
with the HS52 band, but the paper marks that band as an unexpected product;
the recipe therefore keeps the literature's conservative `16/64*` bracket.
The raw HS52 product still appears in `EVIDENCE` if present.

## FASTQ (reads)

`cje_penner` is assembly-only: its PCR stage scans a FASTA with
`gseek.ispcr`, and the full-locus base call needs a 15–42 kb locus. Short reads
use the amplicon panel directly:

```bash
gspec screen -d cje_cps -1 R1.fq.gz -2 R2.fq.gz -f json
```

or the two-stage form:

```bash
gspec screen -d cje_cps -1 R1.fq.gz -2 R2.fq.gz -o reads.tsv
gspec typing reads.tsv -f json
```

A reads call is **amplicon-level** (`HS16`, `HS31`, `HS32`, …), not a
`HS4c(HS16/64*)` full-locus result. To get the full-locus call from FASTQ,
assemble first and run the FASTA path.

## Files

| File | Purpose |
|---|---|
| `composite.json` | `gspec.composite/1` document: `locus` + `pcr` stages and ordered rules |
| `cje_penner_primers.tsv` | Poly 2015 Table 3 primer pairs with product-size windows |
| `build.py` | materializes dependencies and installs the composite |

## Provenance and licences

- **Poly 2015**: Poly F, et al. *PLoS ONE* 2015;10(12):e0144349.
  DOI [10.1371/journal.pone.0144349](https://doi.org/10.1371/journal.pone.0144349).
  The article and its tables are **CC0**. The primer table here is transcribed
  from Table 3; size windows are ±15% around the reported product.
- **CjejuniTyper / cje_cpsv2**: Jurić D, et al. *Front Microbiol*
  2026;17:1943123. DOI
  [10.3389/fmicb.2026.1943123](https://doi.org/10.3389/fmicb.2026.1943123).
  Database **CC BY 4.0**; the `cje_cpsv2` bundle already carries the full
  attribution.
- **cje_cps**: gspec-curated from Poly 2015 plus public-domain INSDC
  accessions; see `gspec db info -d cje_cps`.

## Caveats

- `*` means **predicted genomic subtype**, not a serologically validated
  Penner type.
- `HS4c (HS16/64*)` is joint by design; do not report HS16 or HS64 as a
  serotype from this bracket alone.
- `HS1c (HS1*)` / `HS1c (HS44*)` is a gspec extension: Poly 2015 has distinct
  bands, but CjejuniTyper does not list HS1/44 as a bracket.
- The composite keeps the locus call on a PCR conflict and records the PCR
  products in `EVIDENCE`.
- `cje_cpsv2` is a gene-database port, not the full CjejuniTyper four-step
  pipeline; its 95.5% bake-off is not the paper's 96.9%.

## Test

```bash
.pixi/envs/default/bin/pytest -q tests/test_cje_penner_recipe.py
```

The test builds the composite into a temporary datadir from the bundled
`cje_cpsv2`, then screens synthetic carriers for HS4c/HS16, HS45c/HS32,
HS15c/HS58, HS5/31/HS31 and HS1c/HS44.
