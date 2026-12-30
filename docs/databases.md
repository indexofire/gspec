# Databases

A gspec database is a directory of reference genes you screen contigs and reads against.
This page covers where databases live, how to get them, what gspec writes on disk, and how
to bring your own. For the full datadir layout, sharing, conda/Docker guidance, and the
database anatomy, see [Data directory](./datadir.md). For how screening uses them, see
[screen.md](./screen.md).

## Database naming

New database names describe the organism with a short code followed by a content suffix:

| Scope | Rule | Examples |
|---|---|---|
| Species | genus initial + first two species letters | `cje_cps` (*C. jejuni* capsule), `eco_vf` (*E. coli* virulence), `vch_oagc` (*V. cholerae* O-antigen), `vpa_ok` (*V. parahaemolyticus* O:K) |
| Genus | first three genus letters | `shi_serotype` (*Shigella*), `cam_cps` (*Campylobacter* genus-level capsule) |

Use lowercase ASCII, underscores, and a content suffix (`_cps`, `_vf`, `_serogroup`,
`_ok`, `_dec`). The former `ecoli_dec` bundle is now `eco_dec` under this
convention. Existing published names (`cam`, `ecoh`, `lmo_sero`, `vpa_ok`, ...)
are legacy identifiers: they stay stable for compatibility and are not renamed
by this convention.

## Where databases live

Every database sits in a **datadir**, one subdirectory per database. gspec resolves the
datadir in this order:

1. `--datadir` on the individual call
2. `$GSPEC_DATADIR`
3. `$XDG_DATA_HOME/gspec/db` (absolute `XDG_DATA_HOME` only)
4. `~/.local/share/gspec/db`

The location is resolved even before it exists. `gspec db list` and `gspec db setup`
bootstrap the missing root automatically (so a fresh `pip install gspec` can be inspected
and set up immediately); `db fetch`/`db build` create it as part of their write path.
Commands that consume installed databases require it — except that `screen`/`typing`
against a **bundled** name materialize that bundle and create the root on first use. A
missing root on a strict read path is a typed error and exit 4:

```console
$ gspec db outdated --datadir /no/such/dir
{"schema":"gspec.error/1","code":"DATADIR_NOT_FOUND","message":"datadir does not exist: /no/such/dir","context":{"datadir":"/no/such/dir"}}
```

To keep databases inside an activated conda environment instead of your home directory,
opt in explicitly (recommended only when you need env-local data — the home default
survives environment rebuilds and is shared by every env):

```bash
export GSPEC_DATADIR="${CONDA_PREFIX}/db/gspec"
```

## Listing what's installed

`gspec db list` shows every known database and whether it is installed:

```console
$ gspec db list
NAME	DESCRIPTION	STATUS	DBTYPE	KIND	TYPING	PROVIDER
aba_ok	A. baumannii O and K loci (Kaptive merged)	available	nucl	cluster	-	Kaptive (Kenyon lab)
argannot	ARG-ANNOT acquired resistance genes	available	nucl	gene	-	IHU Méditerranée-Infection
bacmet2	BacMet2 experimentally confirmed biocide/resistance genes (protein)	available	prot	gene	-	University of Gothenburg
card	CARD protein homolog resistance models	available	nucl	gene	-	McMaster University
cje_cps	Campylobacter jejuni Penner capsule (CPS) multiplex PCR panel	bundled	nucl	gene	command	gspec-curated (Poly 2015; CC0 + NCBI public domain)
cje_cpsv2	C. jejuni Penner typing - 31 full CPS locus categories (CjejuniTyper)	bundled	nucl	gene	command	CjejuniTyper 2026 (CC BY 4.0)
ecoh	E. coli O and H antigens (srst2 EcOH)	available	nucl	gene	-	Holt lab (srst2)
eco_dec	Diarrheagenic E. coli marker panel (GB 4789.6 + risk-monitoring designation)	bundled	nucl	gene	command	gspec-curated (public-domain sources)
ecoli_kps	E. coli group 2+3 capsular polysaccharide loci (Kaptive)	available	nucl	cluster	-	Kaptive (Gladstone lab)
ecoli_vf	E. coli virulence factors (phac-nml)	available	nucl	gene	-	PHAC-NML
kox_ok	K. oxytoca species complex O and K loci (Kaptive merged)	available	nucl	cluster	-	Kaptive (klebgenomics)
kpn_ok	K. pneumoniae species complex O and K loci (Kaptive merged)	available	nucl	cluster	-	Kaptive (klebgenomics)
lmo_sero	Listeria monocytogenes serogrouping (Doumith 2004)	bundled	nucl	gene	command	gspec-curated (public-domain INSDC sources)
megares	MEGARes antimicrobial resistance genes	available	nucl	gene	-	MEG Lab
ncbi	NCBI AMRFinderPlus (reference finder) curated AMR	available	nucl	gene	-	NCBI
nme_sero	Neisseria meningitidis serogroup + ctrA + sodC control (non-MLST)	available	nucl	gene	command	MDU-PHL
plasmidfinder	CGE PlasmidFinder replicons	available	nucl	gene	-	DTU CGE
resfinder	CGE ResFinder acquired resistance genes	available	nucl	gene	-	DTU CGE
upec_expec_vf	UPEC/ExPEC virulence genes (FordeGenomics)	available	nucl	gene	-	FordeGenomics
vch_oagc	Vibrio cholerae O-antigen gene clusters (OAGC; 190 OL loci) + ompW species control	bundled	nucl	cluster	integrated	gspec(Hangzhou CDC)
vfdb	VFDB virulence factors (set A, nucleotide)	available	nucl	gene	-	USTC (VFDB)
victors	Victors virulence factors	available	nucl	gene	-	University of Chicago
vpa_ok	V. parahaemolyticus O and K antigen loci (OAgc/CPSgc, vpasero)	bundled	nucl	cluster	integrated	gspec-curated (vpasero)
vpa_vf	V. parahaemolyticus haemolysin panel: tlh species marker + tdh/trh virulence markers	bundled	nucl	gene	-	gspec-curated (INSDC)
```

Rows are sorted globally by NAME, so the TSV and JSON listings can be consumed without
a second sort. NAME is the database name you pass to `--db`; PROVIDER names the upstream
maintainer organisation.

For shell loops, `gspec db list -n` prints one space-separated line of names (no
header, no fields):

```console
$ gspec db list -n
aba_ok argannot ... vpa_ok vpa_vf
$ for name in $(gspec db list -n); do gspec db setup -d "$name"; done
```

The loop is the explicit "acquire and index everything" pattern: a named provider is
fetched when missing, a named bundled database is materialized, and installed databases
are reindexed. For a repair-only pass that never fetches, use `gspec db setup --all`. Every row is a screening database (`gspec screen`); KIND distinguishes gene from
cluster databases, and TYPING says how the optional designation works, if the
database carries a `typing.json`:

- `command` — a gene database: screen to a report file (`-o result.json` for JSON,
  `-o result.tsv` for a table; unknown suffixes default to JSON), then run
  `gspec typing RESULT.json`.
- `integrated` — a cluster database: the phenotype is evaluated by `gspec screen`
  itself. `gspec typing` can reformat cluster JSON (`cluster/2` or `locus_map/1`)
  but does not re-evaluate it; cluster TSV is not re-typable.
- `-` — no typing scheme; screen-only.

STATUS reads `installed (N)` when `<datadir>/<name>/gspec-manifest.json`
exists, with N the record count, otherwise `available`. The twenty-four
wheel-shipped [bundled](#bundled-databases-install-time-ready) databases
(`cam_vf` through `vpa_vf`; `gspec db list` prints the current set) are
gspec-curated, with no provider and no fetch path:
they read `bundled` before materialization and `installed (N)` after. Every provider,
including `ecoh`, `ncbi`, and `resfinder`, is fetch-on-demand and reads `available` until
`gspec db fetch -d <name>` installs it. Databases installed
into the datadir outside the catalog also appear, after the bundled section and sorted by
name: manifest-backed `db build` products (gene, cluster and composite kinds) render with
PROVIDER `local`, the record count and DBTYPE from the manifest. Manifest-less directories
(legacy abricate-style or raw installed bytes) are ignored by discovery and listing.
On an interactive terminal the same rows render as a styled rich table; piped or
redirected output always stays the plain TSV above. For agents, `--json` emits a
`gspec.dblist/1` document (first three entries shown, output trimmed):

```console
$ gspec db list --json
{
  "schema": "gspec.dblist/1",
  "providers": [
    {
      "name": "argannot",
      "vendor": "IHU Méditerranée-Infection",
      "description": "ARG-ANNOT acquired resistance genes",
      "dbtype": "nucl",
      "installed": true,
      "kind": "gene",
      "typing": false,
      "records": 2224
    },
    {
      "name": "bacmet2",
      "vendor": "University of Gothenburg",
      "description": "BacMet2 experimentally confirmed biocide/resistance genes (protein)",
      "dbtype": "prot",
      "installed": true,
      "kind": "gene",
      "typing": false,
      "records": 746
    },
    {
      "name": "card",
      "vendor": "McMaster University",
      "description": "CARD protein homolog resistance models",
      "dbtype": "nucl",
      "installed": true,
      "kind": "gene",
      "typing": false,
      "records": 6059
    }
  ]
}
```

| Field | Type | Meaning |
|---|---|---|
| `schema` | string | Always `gspec.dblist/1` |
| `providers` | array | One entry per known database |
| `providers[].name` | string | Database name, as passed to `--db` / `gspec db fetch` |
| `providers[].vendor` | string | Upstream maintainer organisation (NCBI, DTU CGE, Kaptive (klebgenomics), ...) |
| `providers[].description` | string | Short content summary |
| `providers[].dbtype` | string | `nucl` (screened with blastn) or `prot` (screened with blastx) |
| `providers[].kind` | string | `gene` (per-gene BLAST screening) or `cluster` (minimap2 locus screening, [screen.md](./screen.md#cluster-databases-kind-cluster)) |
| `providers[].typing` | boolean | True when the database carries a `typing.json`; gene databases designate via `gspec typing`, cluster databases inside `gspec screen` |
| `providers[].installed` | boolean | True when a manifest and readable `sequences` exist in the datadir |
| `providers[].indexed` | boolean | True when a BLAST index (`.nin` or `.pin`) exists; `db setup` rebuilds the indices |
| `providers[].records` | integer | Record count, omitted when the database isn't installed |
| `providers[].license` | string | Upstream content license, omitted unless the provider or bundled snapshot pins one (card, vfdb, ecoli_vf, kaptive, bundled content) |
| `providers[].source` | string | `local` for a manifest-backed datadir database outside the catalog (`db build` / composite), `bundled` for a wheel-shipped database (see below); absent for registry entries |

`gspec db list` is the single listing surface: the database catalog above, with `--json`
returning the `gspec.dblist/1` document. (The former standalone listing command and its
schema were removed; abricate `--list` byte-parity is intentionally dropped for this
surface.) See [outputs.md](./outputs.md).

## Inspecting one database

`gspec db list` answers "which databases exist, and are they installed";
`gspec db info -d NAME` answers "what is this database, where does its content come from,
how is it meant to be used, and where does it mislead". It is a pure read over four
existing sources — the provider catalog, the wheel's `bundled.json`, the installed
manifest, and an optional `info.json` sidecar in the database directory — so nothing
has to be re-declared.

On a terminal it prints a man-style page (plain text, no colour, wrapped to the terminal
width; `less` can page it):

```console
$ gspec db info -d cje_cps | head -20
CJE_CPS(1)                   gspec database manual                    CJE_CPS(1)

NAME
       cje_cps — Campylobacter jejuni Penner capsule (CPS) multiplex PCR panel

SYNOPSIS
       $ gspec screen -d cje_cps [FILE]... -o RESULT.json
       $ gspec typing RESULT.json
       $ gspec db info -d cje_cps

DESCRIPTION
       36 CPS amplicon targets + lpxA control; extracted from the GenBank
       accessions listed in Poly et al. 2015, PLoS ONE 10(12):e0144349 (Table
       3). The cje_cps typing asset follows the paper's Table 4 patterns, with
       HS4/HS16/HS64 complex rules and actual amplicon-presence floors; see
       docs/databases.md.

STATUS
       installed · 42 records · gene database · nucl
```

The sections are `NAME`, `SYNOPSIS`, `DESCRIPTION`, `STATUS`, `PROVENANCE` (vendor,
licence, snapshot, typing schema, build provenance, source URLs, location),
`REFERENCES` (numbered, with `doi:`/`url:` and the reason each source matters),
`CAVEATS` (bulleted interpretation limits), `USAGE` (the commands that constitute the
intended workflow, never wrapped mid-flag), and `SEE ALSO`. Sections a database has
nothing to say in are omitted rather than printed empty, so an uninstalled catalog
provider shows no `PROVENANCE` build rows and no `REFERENCES`.

**Piped output stays machine-readable.** When stdout is not a terminal — or when
`--tsv` is passed — the same facts render as a stable two-column `FIELD<TAB>VALUE`
stream: list-valued fields (`REFERENCE`, `CAVEAT`, `USAGE`, `SOURCE_URL`) repeat their
key, and a reference's `REFERENCE_DOI`/`REFERENCE_URL`/`REFERENCE_NOTE` rows follow its
own `REFERENCE` row.

```console
$ gspec db info -d cje_cps --tsv | head -4
NAME	cje_cps
DESCRIPTION	Campylobacter jejuni Penner capsule (CPS) multiplex PCR panel
VENDOR	gspec-curated (Poly 2015; CC0 + NCBI public domain)
KIND	gene
```

`--json` emits the `gspec.dbinfo/1` document (`gspec schema dbinfo`) for agents;
typing-capable databases list their declared scheme names as repeated `SCHEME` rows (JSON
`schemes`), matching the values accepted by `gspec typing --scheme`:

```console
$ gspec db info -d vpa_ok --json | head -1
{"schema":"gspec.dbinfo/1","name":"vpa_ok","description":"V. parahaemolyticus O and K ...
```

`STATUS` mirrors `db list` — `installed`, `bundled` (ships in the wheel, materializes on
first use), or `available` (fetch-time download). An unknown name is exit 4
`DATABASE_NOT_FOUND`; a broken sidecar is exit 4 `DBINFO_MALFORMED`.

**Every catalog database is documented.** The `db info` page is not limited to the
bundled panels: each of the twenty-one providers declares its own literature reference and
interpretation caveats in its provider module, and the bundled panels carry theirs in
`bundled.json`, so `gspec db info -d card`, `-d resfinder`, `-d kpn_ok` and friends all
answer with a citation and the limits you must respect (CARD model cutoffs vs gspec's
80/80 screen, ResFinder's acquired-gene-only scope, Kaptive's locus-vs-serotype
distinction, VFDB's CC BY-NC terms). `tests/test_db_info.py` enforces the gate: a
database added without at least one reference, one caveat, and a usage recipe fails CI.

**Bringing your own literature.** A `db build` product can carry its own
`<datadir>/<NAME>/info.json` with optional `description`/`vendor` plus the three guidance lists:

```json
{
  "description": "In-house AMR panel",
  "vendor": "gspec(Hangzhou CDC)",
  "references": [{"citation": "Smith 2026, in-house panel (unpublished)"}],
  "caveats": ["unpublished markers: confirm before reporting"],
  "usage": ["gspec screen x.fa --db labgenes"]
}
```

The optional `description` and `vendor` fields feed `db list` and `db info`, so a
curated local database is not an anonymous `local` row. The sidecar wins over a
bundled panel's declared guidance, so a datadir copy can tighten or replace the
wheel's notes without rebuilding anything.

## Bundled databases (install-time ready)

Most databases download from upstream at `db fetch` time because their licenses forbid
redistribution (see [Providers](#providers)). A small set of **bundled** databases ships
inside the gspec wheel instead — twenty gspec-curated databases whose content provenance
was audited record-by-record (public-domain sources, the MIT `vpa_ok` panel, the MIT
`indexofire/enterotoxin` conversion behind `sau_ent`, the CC BY 4.0 `cje_cpsv2`
conversion with attribution, and the `cje_penner` composite recipe over the two
*C. jejuni* panels). The
policy is stricter than "the license permits it": third-party provider snapshots
(`ncbi`, `card`, `ecoh`, `resfinder`, ...) never ride the wheel, because their
redistribution terms and provenance carry risk that the MIT package should not shoulder.
Nothing to download, nothing to accept: a bundled database works out of the box.

| Name | Content | Snapshot | Typed |
|---|---|---|---|
| `cam_vf` | C. jejuni virulence panel: T4SS virB4/8/9/10/11, CDT (cdtA/B/C), CiaB, GGT, T6SS Hcp and LOS-modification markers (16 records, INSDC) | 2026-11-13 | - (screen-only) |
| `cdi_vf` | C. difficile toxin panel: PaLoc TcdA/TcdB + binary toxin CDT subunits (4 records, INSDC) | 2026-11-13 | - (screen-only) |
| `cje_cps` | C. jejuni Penner capsule multiplex PCR panel (42 records: 36 CPS amplicons + `lpxA` + 4 HS45 alleles + `lpxA_2`) | 2026-10-29 | `gspec.typing/2` (scheme `penner_cps`) |
| `cje_cpsv2` | C. jejuni Penner typing, 31 full CPS locus categories (CjejuniTyper conversion, CC BY 4.0; the landed production panel after a 10-database evaluation) | 2026-11-14 | `gspec.typing/2` (scheme `penner_cps_v2`) |
| `cje_penner` | C. jejuni Penner composite: `cje_cpsv2` full-locus base + `cje_cps` amplicon fallback (`TIER=AMP`) + Poly 2015 PCR brackets (composite kind; three stages, assembly-only) | 2026-12-06 | integrated (locus + amplicon + PCR) |
| `eco_dec` | Diarrheagenic E. coli marker panel (16 records, GB 4789.6 + risk-monitoring designation) | 2026-10-02 | `gspec.typing/2` (schemes `gb4789_6`, `risk_monitoring`) |
| `lmo_sero` | Listeria monocytogenes serogrouping (5 records, Doumith 2004 markers) | 2026-10-03 | `gspec.typing/2` (scheme `doumith_serogroup`) |
| `shi_sero` | Shigella molecular serotype marker panel (95 ShigaTyper public-domain markers, `ipaH_c` split into two control fragments; first conservative rules) | 2026-11-02 | `gspec.serotype/1` (ShigaTyper marker rules) |
| `vch_vf` | V. cholerae CTX core/RS2 genes + ctxB classical/El Tor + tcpA classical/El Tor/O139 markers (13 records) | 2026-11-02 | - (screen-only) |
| `vpa_pai` | V. parahaemolyticus VPaI-1..VPaI-10 pathogenicity islands (10 loci, cluster kind; RIMD 2210633 + AQ3810) | 2026-11-02 | - (screen-only) |
| `vch_oagc` | V. cholerae O-antigen gene clusters (190 OL loci + ompW control; cluster kind; Murase 2022 PRJDB8600) | 2026-11-06 | `gspec.typing/2` (schemes `o_group`, `species`) |
| `vpa_ok` | V. parahaemolyticus O and K antigen loci (195 loci, vpautils OAgc+CPSgc; cluster kind) | 2026-10-12 | `gspec.typing/2` (schemes `o_group`, `k_group`, `serotype`) |
| `lpn_sero` | L. pneumophila serogroup 1-15 LPS loci (16 loci, Nakaue 2021; cluster kind) | 2026-11-06 | `gspec.typing/2` (scheme `lps_serogroup`) |
| `lpn_vf` | L. pneumophila virulence-factor proteins (275, LegionProfiler; protein kind) | 2026-11-06 | - (screen-only) |
| `str_lancefield` | Streptococcus Lancefield A/B/C/G markers + `tuf` control (29 records) | 2026-11-06 | `gspec.typing/2` (scheme `lancefield`) |
| `sag_sero` | GBS capsular serotyping, 10 serotypes + III subtypes (14 records, GBS-SBG) | 2026-11-06 | `gspec.typing/2` (schemes `serotype`, `serotype_iii`) |
| `sau_ent` | S. aureus enterotoxin panel: SEA-SEE, SEG-SEY, SEl26-28, SEl30-33, SElV/X/Z, SE02, SEU, SEO, SElU2, TSST-1 + `nuc` species control + SEC/SEI/SEN/SEU/TSST-1 variant alleles (41 records; MIT conversion of `indexofire/enterotoxin` + curated INSDC additions incl. the audited sel26/27/28 and SElU2/SElW nomenclature) | 2026-11-17 | - (screen-only) |
| `pau_sero` | P. aeruginosa OSA serogroups O1-O17 + wzyB (14 loci, pasty; cluster kind) | 2026-11-06 | `gspec.typing/2` (schemes `osa_serogroup`, `wzyb`) |
| `sen_sero` | S. enterica (all six subspecies) SISTR O/H antigen alleles + formula table (1,456 records; `g,m`/`g,q` cross-label folded into the similarity groups 2026-11-16; rows whose antigen no reference resolves kept and marked `unreachable` — 158, after four curated widening classes reached 69 more — and 12 rows added from the White-Kauffmann-Le Minor scheme, 9th edition — 2026-11-30; ships the mash sketch library of 3,405 labelled reference genomes, gzipped and unpacked on first use, plus the six-subspecies differential k-mer signature sidecar — 2026-12-01) | 2026-11-30 | `gspec.serotype/2` |
| `vpa_vf` | V. parahaemolyticus haemolysin markers: `tlh` species control + `tdh` + `trh` TRH1/TRH2 alleles (4 records, INSDC) | 2026-11-13 | - (screen-only) |

**License provenance.** Every `eco_dec` record was re-sourced from primary
public-domain submissions (NCBI RefSeq/GenBank/DDBJ accessions, same alleles as the
rightsholder panel); two VFDB-derived records found in the original panel were removed
and replaced during the 2026-10 audit, and the byte-identical `estA4` (J03311.1) copy of
`estA3` (M18346.1) — one `sth` gene, one sequence — was dropped by the build pipeline's
exact-duplicate dedup in the 2026-10 rebuild, leaving 16 records. The `lmo_sero` panel was extracted the same
way from public-domain INSDC records (accessions in each header; reverse-complement
markers strand-corrected, `lmo0737` verified 100% against EGD-e). The `vpa_ok` cluster snapshot is
MIT-licensed vpautils content (lab-curated loci, Bakta-annotated, via
[indexofire/vpautils](https://github.com/indexofire/vpautils)); it ships as the
resolved `sequences` + `features.json` pair a completed gspec.typing/2 build
produces. The `cje_cps` panel is assembled from the GenBank accessions the source paper
lists (public-domain INSDC records; the paper itself is CC0), so it clears the same gate.
`cje_penner` is a gspec-authored composite document plus the CC0 Poly 2015 primer
table; the two panels it screens remain separately installed and carry their own
provenance.
The `shi_sero` panel is reformatted from ShigaTyper 2.0.5's Public Domain
marker FASTA (no ShigaPass GPL content); its `serotype.json` is the first
conservative marker-set resolver and is not a byte-for-byte ShigaTyper port.
Its `ipaH_c` control is split into two non-overlapping presence fragments
(1-640 and 641-780) so divergent ipaH alleles remain detectable.
The `vpa_vf` haemolysin panel was rebuilt from public INSDC records (RIMD
2210633 chromosome 2 `NC_004605.1`, strain 10329 `CP045795.1`, strain
GTVSS-031 `CP176647.1`) with sequences byte-identical to the earlier
locally-built panel — annotations re-derived from INSDC, so no third-party
database terms ride the distribution. The `cam_vf` and `cdi_vf` panels were
rebuilt the same way (NCTC 11168 `NC_002163.1`, 81-176 pVir `AF226280.2` /
`CP000550.1`, `LR134499.1`, `JX436460.1`, `AF400048.1`, `AF130984.1`;
630 `NC_009089.1`, `AF271719.1`) — `cam_vf` byte-identical except `cgtB`,
strand-corrected to the coding orientation, and `cdi_vf` byte-identical.
A companion audit kept `spy_emm`, `nme_sero`, `spn_sero` and `sau_spa`
fetch-only: their upstream content is GPL-packaged (spy_emm, nme_sero,
spn_sero) or academic-use restricted (sau_spa), and no byte-identical
public-domain re-source could be verified for their records.

The `cje_cpsv2` conversion joins the other permissively-licensed upstream
conversions (`sen_sero`, `lpn_vf`, `pau_sero`, `sag_sero`): the
CjejuniTyper capsule database (CC BY 4.0, v1.01, GitHub + Zenodo) ships
with full attribution, and it landed as the production cje serotyping
panel on 2026-11-14 after a ten-database evaluation on 130 labeled
genomes (95.5% accuracy, 98.1% excluding three suspected label errors;
the novel-locus limitation is recorded in its caveats).
A regression test pins that no `VF*` / `VFDB` / `ARO:` tags appear in any
bundle's headers.

A `gspec.serotype/1` profile resolves its ordered marker-set rules with one
policy knob, `decision`. The default, `ambiguous`, reports every matching rule's
phenotype as an ambiguity — a marker set that fits two serovars is never decided
by declaration order. `most_specific` instead drops any match whose positive
markers are a strict subset of another match, which is what lets a full
antigenic formula (`O + H1 + H2` → serovar) sit above the generic "O group
known, H undetermined" row it implies; matches that are not comparable stay
ambiguous. `sen_sero` is the first profile to use it, and `shi_sero` keeps the
default so its committed output does not move.

A `gspec.serotype/2` document (the ranked-antigen shape a full panel needs,
e.g. `sen_sero`) designates in a fixed order: the observed
`O:H1:H2` formula is looked up **verbatim first** — a row the table carries is
the call, and the serovar's first-declared name is the phenotype when several
names share the formula (the WHO table lists the common serovar first:
`C2-C3:d:1,2` is Muenchen, then Virginia as RUNNER_UP) — or, under a
`naming_priority` rule with `report: all`, every one of them (`Paratyphi C or
Choleraesuis or Typhisuis`). A spelling the table does not carry is then read **by its factors**:
a row whose phases differ from the detected ones by nothing but bracketed
(optional) factors is the same antigen, so `6,7:g,m,s:-` is Montevideo's
`g,m,[p],s`, while Rissen (`f,g`) and Oranienburg (`m,t`) are not candidates.
A family whose top two
antigens tie at *identical* evidence contributes all its tied names and their
rows become the candidate list — a tight set, never a guess. Only a formula
with no row widens: names expand to their similarity class, an undecided O
group reaches every serogroup, and a weak phase-2 falls back to the monophasic
`-` row — several widened matches stay an ambiguous candidate list. A row may
carry `unreachable`, the families whose antigen has no reference sequence in
the panel: no genome can resolve that token, so the row is never a candidate.
It stays in the table for its name — labels, aliases and the `serovar_o`
backfill read it — and the document refuses a mark that is not true (a token a
reference can reach). Near-ties
the margin kept alive ride the definitive call as notes (`H1 near-tie within
0.01: g,q`), and every family note names the winning allele with its identity
and coverage, so the call is auditable without opening the screen table.

A rule may also gate on *ranking* instead of presence: `outranks` names one
competitor list per positive marker, and the rule matches only when that marker
scores strictly higher (`identity × coverage`, the `best_hit` metric) than every
listed competitor. This is how near-identical alleles are separated — O:2 and
O:9 differ in 1–2 % of their `tyr` gene, so a presence floor cannot decide them
between, and `sen_sero` declares the gate in both directions. A tie matches
neither rule, so the profile reports its `unresolved` string instead of
defaulting to a group.

`vch_vf` is a screen-only gene panel: CTX core (`ctxA`, `ctxB`, `zot`, `ace`,
`cep`, `orfU`), RS2 (`rstR`, `rstA`, `rstB`), allele-specific `ctxB_classical` /
`ctxB_eltor`, and `tcpA_classical` / `tcpA_eltor` / `tcpA_o139`. O139 uses the
El Tor `ctxB` allele; the O139 tcpA marker is the FC1225-associated variant and
is ~99.7% identical to canonical El Tor tcpA, so read identity/coverage.

`vpa_pai` is a screen-only cluster database with one locus per VPaI-1..VPaI-10
pathogenicity island (RIMD 2210633 for VPaI-1..7 and the T6SS VPaI-10; AQ3810
for VPaI-8/9). TSV output reports the best locus; `--format json` carries every
locus with its coverage, identity, present/partial/missing gene evidence.

**Snapshots are point-in-time.** Each snapshot's `sequences` file is byte-for-byte what
the curated build produces on the snapshot date (a regression test proves the
byte-identity for `vpa_ok` against a `gspec db build` over the real vpautils GenBank files
when local copies exist — `features.json` included, gene-id resolution included).
Bundled databases have no provider and no `db fetch` path: a refresh means a new snapshot
riding a wheel release. `bundled.json` records the snapshot date for reference.

(`db outdated` stays manifest-based in v1: it reports the materialization/fetch time of
what is installed, not bundled-vs-upstream drift.)

**Cluster profiles.** A cluster database may carry a small `cluster.json`
(`gspec.cluster_profile/1`) that opts into a different cluster-engine contract.
`coverage_mode: "primary_secondary"` computes locus coverage from the union of minimap2
primary and secondary rows instead of the historical primary-only set, and
`fallback_evidence: true` keeps the best same-family locus and coverage on an `OUT`/`KUT`
call, so "no phenotype" is distinguishable from "no locus"; the cluster/2 `phenotypes`
entries then carry `locus_status` = `known`, `unknown_locus`, or `none`. Optional
`min_gene_cov` / `min_gene_id` / `min_cluster_cov` fields supply database defaults when the
corresponding CLI flag is left at its historical default; `locus_typeable_coverage` /
`locus_typeable_identity` add the Kaptive-style `locus_confidence` =
`typeable` / `untypeable`; and `secondary_alignments` / `secondary_ratio` (optional
minimap2 `-N` / `-p`) raise the secondary-alignment cap and lower the score ratio where
divergent K/O loci otherwise lose their segments. `vpa_ok` ships this profile (Kaptive-style
coverage, a 50% gene-coverage floor, 50/90 typeable floors, and fallback evidence), so its
O-locus calls use the same alignment evidence as Kaptive and KUT still names the detected
KL locus. The fetched merged Kaptive databases (`kpn_ok`, `kox_ok`, `aba_ok`) write the
profile (with an 85% gene-identity floor, typeable 50/90, and
`secondary_alignments: 1000` / `secondary_ratio: 0.5`) at fetch time. Other cluster
databases have no profile and keep the historical primary-only behavior byte-for-byte.

**How materialization works.** The first `gspec screen ... --db <bundled-name>` against
a datadir that does not hold the database builds it there automatically — one stderr note
(`gspec: materializing bundled database eco_dec (16 records) into <datadir>`,
silenced by `--quiet`), then the standard gene-build pipeline: `records.jsonl`, the
`sequences` FASTA with gspec/v1 headers, the BLAST index, the `typing.json` copy when the
bundle ships one, and a manifest stamped `source: "bundled"`. That pipeline — shared with
`gspec db build` — drops exact `(gene, sequence)` duplicate records at build time (first
kept; a stderr note and the receipt's `duplicates_dropped` count the drops). Cluster
bundles (`vpa_ok`) run the cluster pipeline instead: materialization rebuilds the locus
FASTA and `features.json` from the committed artifacts through the same cluster build
entry a `db build` uses — gene ids stay snapshot-resolved, the typing spec re-validates
against them, no re-resolution. Deterministic, zero
network. A missing datadir is bootstrapped by `gspec db list`, `gspec db setup`,
`db fetch`/`db build`, and the first screen against a bundled name; `gspec db setup`
materializes every bundled database alongside indexing; re-running either is a no-op
once the manifest exists. `db list` shows the database as `bundled` before that and
`installed (16)` after — on all four listing surfaces (TSV, rich table, `--json`, MCP
`db_list`).

### C. jejuni Penner capsule typing (`cje_cps`)

`cje_cps` is the *Campylobacter jejuni* capsule (Penner) panel: the 36 capsule-locus
amplicons of the updated multiplex PCR in Poly et al. 2015 (PLoS ONE 10(12):e0144349,
Table 3) plus an `lpxA` positive-control (QC) gate. Each record is the **amplicon** the published
primer pair produces — the exact sequence the PCR would amplify — extracted from the
GenBank accession the paper names for that primer set (the `acc` field carries the
accession and slice). 47 Penner serotypes collapse into 35 capsule types, so the panel
targets types and complexes rather than individual serotypes.

Designation is two-stage over a gene database (`gspec.typing/2`, scheme `penner_cps`,
`lpxA` as `control_gene`):

```console
$ gspec screen isolate.fa --db cje_cps --format tsv --output cj.tsv --quiet
$ gspec typing cj.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
isolate.fa	penner_cps	HS4 complex (HS4/13/43/50/62/65)	-	HS4A;lpxA	high	1.0000	HS16 (0.0000)	...
```

What the panel can and cannot resolve is encoded in the rules, not hidden:

- **Complexes are single calls, except where the paper's extra band resolves them** —
  `HS4 complex` (4/13/43/50/62/65), `HS6/7`, `HS8/17`, `HS23/36`, `HS33/35` share their
  CPS locus at the nucleotide level, so the call names the complex. `HS5/31` remains the
  complex call for the HS5 pattern (`HS5/31+HS45`); the HS31 pattern (`HS15+HS5/31`) is a
  separate rule because the paper's HS15 band distinguishes it. An individual serotype
  inside a complex needs antisera or cgMLST.
- **Shared amplicons are profiles, not noise** — HS5/31 also amplifies the HS45 band,
  HS58 shares the HS15 band, HS32/HS60 produce an HS45 band, and HS16/HS64 are separated
  only by the HS52 band. Those multi-band profiles are declared as complete `exact_set`
  rules (HS16 = `HS4A+HS4B+HS52`, HS64 = `HS4A+HS4B`, HS5/31 = `HS5/31+HS45`,
  HS31 = `HS15+HS5/31`, HS58 = `HS15+HS58`, HS32 = `HS32+HS45` with the paper's HS8
  cross-band allowed, HS60 = `HS45+HS60`), each carrying the paper's caveat in its notes.
- **`lpxA` gates everything** — without a positive `lpxA` call the scheme reports the
  fallback with the note `control gene absent`, because the multiplex only means anything
  on a *C. jejuni* template.
- **One documented length deviation** — the HS1 primer pair amplifies 607 bp in the
  reference locus (BX545859.1) where the paper reports 610 bp; the record keeps the actual
  reference slice and its bundled note states the difference.

Fallback `untypeable (atypical CPS profile or non-jejuni)`. Coverage floor 90, identity
floor 95 (the HS5/31 and HS31 rules sit at 90 because the HS45/HS15 bands in that locus
are divergent amplicons).

`gspec db info -d cje_cps` carries the panel's four literature references (Poly 2015 for the
panel, Klena 2004 for the `lpxA` control, Penner 1980 for the scheme, Pike 2013 for the
serotype distribution) and the seven interpretation caveats — the complex collapse, the
shared-amplicon profiles, the `lpxA`-is-not-speciation warning, the 62 bp HS2 E-value
bound, the HS1 607-vs-610 bp difference, the HGT caveat, and the paper's own
untypeable-rate observation.

### Listeria serogrouping (`lmo_sero`)

The typed bundle behind Listeria monocytogenes serogroup prediction: five markers —
`prs`, `lmo0737`, `lmo1118`, `ORF2819`, `ORF2110` — screened with 95/95 identity and
coverage floors and folded by the `doumith_serogroup` scheme into Doumith's multiplex-PCR
groups (Doumith et al. 2004, J Clin Microbiol 42:3819), extended with the Huang 2011
4b variant: `prs` gates the scheme as a genus-level control gene, `IIa` (1/2a or 3a),
`IIc` (1/2c or 3c), `IIb` (1/2b, 3b or 7), `IVb` (4b, 4d or 4e), and `IVb-v` (the
lmo0737-carrying 4b variant) — the same in-silico semantics as tools like LisSero.
Designation runs through the two-stage pipeline: `gspec screen --format tsv -o table.tsv
--db lmo_sero`, then `gspec typing table.tsv`.

Known limitations, carried on the calls as notes where relevant:

- **4b/4d/4e are unresolvable at gene level** — the three serovars share every published
  molecular marker; resolve by cgMLST or antisera.
- **IVb-v is an emergent concern** — lmo0737 in an otherwise-4b profile (Huang 2011
  "unusual 4b"; ST382/ST554 clones) is declared before IVb so the variant wins.
- **EGD-e types as IIc** — the 1/2a reference genome carries lmo1118 and lands in IIc;
  documented in Doumith 2004, not a tool artifact.
- **Horizontal gene transfer cuts both ways** — the lineage-II lmo0737 cassette moves
  between lineages, and rare HGT of the ORF markers can produce false IIb-looking
  profiles; treat single-marker IIb calls in epidemiologically unlikely contexts with
  care.
- **`prs` is genus-level, not Lm-specific** — other Listeria species carry it; a prs+
  isolate with no serogroup markers falls back rather than being called non-Listeria.

The fallback call — `untypeable (4a/4c, atypical profile, or non-Lm Listeria)` — is the
honest answer for everything the five markers cannot resolve.

### vpa_ok (V. parahaemolyticus O:K, MIT, typed on install)

`vpa_ok` wraps the two *Vibrio parahaemolyticus* serotype references of
[indexofire/vpautils](https://github.com/indexofire/vpautils) — `OAgc.gbk` (32
O-antigen gene cluster loci) and `CPSgc.gbk` (163 capsular polysaccharide loci) —
into ONE merged `kind: cluster` database. It is a PURE built-in bundled database in
the `eco_dec`/`lmo_sero` pattern: no provider, no source URLs, no
`gspec db fetch -d vpa_ok`. The committed three-scheme typing asset
(`src/gspec/data/dbs/vpa_ok/typing.json`, generated reproducibly by
`scripts/generate_vp_typing.py`) installs with it, so screening renders
`gspec.cluster/2` with per-file phenotypes `o_group`, `k_group`, and the composed
`serotype` `"{o_group}:{k_group}"` (fallbacks `OUT`/`KUT`) — the O:K serotype from a
single scan:

```console
$ gspec screen RIMD.fna --db vpa_ok --format json
{"schema": "gspec.cluster/2", ..., "phenotypes": {"o_group": {"phenotype": "O3"},
 "k_group": {"phenotype": "K6"}, "serotype": {"phenotype": "O3:K6"}}}
```

The database content is **MIT** (Bakta-annotated, via vpautils), so unlike the
kaptive providers it is license-clean for redistribution — a resolved snapshot ships
inside the wheel as one of the bundled databases (8.3 MiB committed artifacts, within
the 30 MiB budget), and first use materializes it with zero network. The
typing rules recompute sequence-unique key genes per locus (variants fold: OL4V1 →
O4, KL20V1 → K20; untyped OLU* loci get no rule, while KLU61–KLU100 carry locus-only
KUT rules so the detected locus survives the fallback), and the asset validates against
the loci at build and materialization time — a drifted upstream GBK fails
`TYPING_UNKNOWN_GENE` instead of installing silently. Calibrated
against real genomes with RIMD 2210633 locked to O3:K6 (see the rule notes for the
documented per-locus tuning).

## Gene panels by organism: selection and interpretation {#gene-panels-by-organism}

The table above says what each bundled database *contains*. This section says why those
genes were chosen and what a result means for each organism. The pathogenesis notes are
background for reading a report; the binding limits of every panel remain the caveats
`gspec db info -d NAME` prints.

The bundled panels answer three different questions, and the question decides how a hit
reads:

| Question | Panels | A positive result means |
|---|---|---|
| **Which serotype or serogroup is it?** | `sen_sero`, `shi_sero`, `vch_oagc`, `vpa_ok`, `cje_cps`, `cje_cpsv2`, `lmo_sero`, `lpn_sero`, `str_lancefield`, `sag_sero`, `pau_sero` | The isolate carries the antigen-biosynthesis genes of that type. A serotype is an **epidemiological label** — host range, reservoir, outbreak tracing, vaccine serotype coverage — not a virulence grade. |
| **Which toxins and virulence genes does it carry?** | `eco_dec`, `vch_vf`, `vpa_vf`, `vpa_pai`, `cam_vf`, `sau_ent`, `cdi_vf`, `lpn_vf` | **Genetic potential.** Gene presence is not expression, and a gene can be partial, silenced or out of context. |
| **Which resistance genes?** | provider databases only (`card`, `resfinder`, `ncbi`, …) | Upstream-defined content that gspec does not curate, so gene choice there is the provider's. |

Two conventions run through every panel:

- **The control gene says the assay ran.** `uidA`, `ipaH_c`, `ompW`, `tuf`, `lpxA`, `nuc`
  and `tlh` are housekeeping or species markers, not typing or virulence markers: they gate
  the scheme, so a missing control reads `control gene absent` rather than a negative call.
  Several are not species-absolute (a *C. coli* template opens the `lpxA` gate; `prs` is
  genus-level in *Listeria*), which each panel's caveats state.
- **Serology is read from genes, not serum.** The panels detect the genes that make an
  antigen. Antigenically identical twins (two serovars with one formula), unexpressed phase
  variation and lysogenic conversion are all invisible to this kind of typing; where it
  matters the panel says so in its caveats, and the resolution is antisera or cgMLST.

### *Salmonella enterica* — `sen_sero`

*Salmonella enterica* spans two clinical pictures. Nontyphoidal serovars (Typhimurium,
Enteritidis, Heidelberg, Newport) cause inflammatory gastroenteritis, usually food-borne and
self-limiting; typhoidal serovars (Typhi, Paratyphi A/B/C) cross the intestinal wall and
survive in macrophages, causing enteric fever. The **serovar** is the unit of surveillance:
host range and reservoir follow it (Typhi is human-restricted; Enteritidis — poultry and
eggs; Dublin — cattle; Choleraesuis — pigs; Gallinarum, its biovar Pullorum included —
poultry), and most
reference laboratories and public-health systems report it by name. The panel covers all six
subspecies of *S. enterica*: the antigen panel and formula table carry enterica and
non-enterica rows, and the differential k-mer signature sidecar identifies the subspecies
for typing.

A serovar is an antigenic **formula, `O:H1:H2`**, and the panel holds one reference set per
antigen (SISTR's alleles; 2,779 formula rows naming 2,670 serovars; 2,621 rows callable).
Three kinds of row: 2,767 converted from SISTR's WHO-2007 table — 2,609 callable from the
references as converted, 69 reached through four **widening classes** gspec curated for
antigens whose reference is a declared antigen's sequence under another name (the O:48
group, `Y` in SISTR's FASTAs and `Y1` in its table; phase 2 `1,6,7` of Oakland and `z67`
of Franken and California, which are the declared `1,6` and `z6` flagellins; `1,2,5` of
Dortmund and Melaka, a `1,2` flagellin — a genome that reads the declared antigen reaches
these rows only when no row matches exactly), and 158 rows (152 serovars: the O:54 group,
phase 1 `z44`, `z60`, `z91`, phase 2 `z64`, `1,(2),5`, …) kept and marked `unreachable`,
because no public sequence tells their antigen from a sibling's — Uccle, Bulovka, Mygdal
or Aesch are still names the panel knows but can never call; and 12 serovars of the
**White-Kauffmann-Le Minor scheme, 9th edition (2007)** that
SISTR's table lacks (Amberg, Aminatu, Bahrenfeld, Chichiri, Lindern, Madelia, Martonos,
Masembe, Midway, Moussoro, Oxford, Soahanina), gspec-curated. They follow
the upstream rows because ten of them are twins of an upstream serovar — the same H
phases, O factors that differ inside serogroup H or E1 (Midway `6,14,24:d:1,7` beside
Florida `[1],6,14,[25]:d:1,7`), which the panel keys by serogroup letter and so cannot
tell apart: the upstream serovar stays the call, the twin is RUNNER_UP. Only Aminatu,
Masembe and Oxford have a formula of their own (`scripts/salmonella/wkl9_2007_supplement.tsv`).

Why the remaining 158 rows stay unreachable is measured, not assumed (`scripts/salmonella/README.md`,
2026-11-30). Reference sequences *were* found for phase 1 `z44` (GenBank AY353512, AY353513)
and `z91` (GQ280905) and for phase 2 `1,2,5` (the `fljB` of three Dortmund assemblies), but each
sits inside the allelic diversity of a common antigen: added as references they took calls from
Paratyphi B (23 assemblies read `z91` instead of `b`), Poona, Texas, Memphis, Claibornei, Detmold
and the monophasic variant of Typhimurium on a 24,939-genome corpus, so the panel does not carry
them. For O:54 the scheme's own reference strain (Borreze, NML's closed genome GCF_001975345.1)
carries a group-B `rfb` cluster — factor O:54 is plasmid-determined in eight of its fourteen
serovars and is not in `wzx`/`wzy` at all. A curated reference that passes the corpus check goes
in through `import_upstream.py --antigen-references` or `scripts/salmonella/add_antigen_references.py`.

| Family | Records | What the antigen is | How it reads |
|---|---|---|---|
| **O** — somatic antigen | 331 references over 46 serogroups (the `wzx`/`wzy` genes of each serogroup's `rfb` cluster) | The lipopolysaccharide O-polysaccharide. Heat-stable, the most conserved of the three, so it defines the serogroup: A is O:2, B is O:1,4,[5],12, C1 O:6,7, C2-C3 O:6,8, D1 O:9,12. | The first axis of the formula. Lysogenic conversion can add a factor (O:1, O:14, O:15, O:20, O:34 and the O:6 of group H are printed `_n_`), and a factor in brackets is optional. |
| **H1** — phase-1 flagellin | 651 `fliC` references, 62 antigens | The flagellin expressed in phase 1 (`i`, `g,m`, `d`, `z10`, `r`). | The second axis. Phase-1 flagellin is the TLR5 ligand that drives intestinal inflammation. |
| **H2** — phase-2 flagellin | 470 `fljB` references, 25 antigens | A second flagellin, `fljB`, expressed when the invertible `hin` promoter is in the "on" orientation (`1,2`, `1,5`, `e,n,x`, `z6`). | The third axis. A serovar without a functional `fljB` is **monophasic** and its formula ends `-` (Enteritidis `g,m:-`, the monophasic variant of Typhimurium `i:-`). |
| **Subspecies signature** | 60,000 differential 31-mers, not a gene | Which of the six subspecies (*enterica*, *salamae*, *arizonae*, *diarizonae*, *houtenae*, *indica*) the genome belongs to. | Antigen genes alone cannot decide this; the panel's bundled k-mer signature distinguishes the six subspecies and screening records the winner as a synthetic `subspecies_<name>` row. Typing combines it with the formula: *enterica* calls report serovar names, while non-enterica subspecies report `NUMERAL O:H1:H2` using their own formula rows. |

A few serogroup pairs share their whole antigen cluster and differ in one enzyme, so the
panel carries those enzymes as tie-breakers:

| Marker | What it is | Separates |
|---|---|---|
| `o_disc_rfbS_A` / `o_disc_rfbS_D1` | RfbS, the paratose/tyvelose biosynthesis enzyme of the O-repeat | A (O:2) from D1 (O:9) |
| `o_disc_wbaV_D1__*` / `o_disc_wbaV_D2__*` | WbaV, an O-repeat glycosyltransferase seven SNPs apart between the groups | D1 (O:9,12) from D2 (O:9,46) |
| `o_disc_wbaP_E1__1` / `o_disc_wbaP_E4__1` | WbaP, the O-antigen initiating transferase | E1 (O:3,10) from E4 (O:1,3,19) |
| `o_disc_O22_*`, `o_disc_O23_*` | The O:22- and O:23-specific `galE` + glycosyltransferase blocks installed by lysogenic conversion | Serovar pairs that differ only in O:22/O:23 (Ibadan/Mississippi, Friedenau/Wichita, …) |

Four markers annotate a call without changing it; the `gntR` allele pair is the exception and names `1,4,[5],12:b:-` through variant_checks:

| Marker | What it is | Note it adds |
|---|---|---|
| `special_sdf` | The Sdf I marker sequence of Enteritidis-specific PCR | `Sdf I detected: characteristic of commonly circulating Enteritidis` |
| `special_oafA` | OafA, the O-acetyltransferase that creates the O:5 factor on the O-repeat | Present: `O:5 may be positive`. Absent or truncated on a Typhimurium call: the **O5-negative variant** (O:5 is not made, as in Copenhagen). Presence is only a note because gene presence does not prove the epitope is expressed. |
| `special_gntR_dtplus` / `special_gntR_dtminus` | The two alleles of STM3356 (`gntR`), one SNP apart, that decide D-tartrate fermentation | **This one names the call.** `1,4,[5],12:b:-` has no WHO serovar name; a variant_checks rule reads the allele and reports *Paratyphi B* var. *Java* (`dt+`, SeqSero2's `var. L(+) tartrate+`) or the classical typhoidal *Paratyphi B* (`dt-`). The base is read at the single SNP (`snp.json`, position 252), so mutations elsewhere in the 291 bp probe cannot change the allele. |
| — (`I 1,4,[5],12:r:-`, no marker) | The formula row itself: the WHO table lists it without a serovar name | The call stays the formula, and the note says that strains of this formula are described in the literature as the **monophasic variant of Heidelberg** (`4,[5],12:r:1,2`; their `fljB`–`fljA` region is replaced by plasmid DNA — Li et al. 2021, *Front. Microbiol.* 12:777817). |

Reading a call:

- `PHENOTYPE` is the serovar when the formula matches one row, or the formula itself when
  the WHO table has no name for it. `1,4,[5],12:i:-` is named **`Typhimurium monophasic
  variant`**. `1,4,[5],12:r:-` is not a named serovar: it stays a formula, and the
  literature name of its strains rides along as a note.
- **Twins are named by convention — or all named.** When several serovars share one
  formula the panel reports the common one and lists the twin as `RUNNER_UP`
  (`naming_priority`: Goldcoast over Brikama, Bovismorbificans over Hindmarsh, Newport
  over Bardo, Gallinarum over Pullorum — the White-Kauffmann-Le Minor scheme lists Pullorum
  as a biovar of Gallinarum, not as a serovar of its own). One formula has no convention
  that should prefer a name, and its rule with `report: all` names every one of them:
  `6,7:c:1,5` is **`Paratyphi C or Choleraesuis or Typhisuis`** (which one an isolate is
  takes a biochemical test). `9,12:l,v:1,5` is **Panama**: Houston shares the formula and
  differs only by the lysogenic O:1 factor, so Houston rides in `RUNNER_UP` and the note
  recommends O:1 agglutination when the distinction matters (local isolates were
  serologically confirmed as Panama; SeqSero2 renames Houston to Panama). One rule is scoped to the read without a phase 2 (`scope: h2_absent`):
  `C2-C3:z4,z23:-` is reached through the H2-may-be-missing rows of Corvallis
  (`8,20:z4,z23:z6`) and of Chailey (`6,8:z4,z23:e,n,z15`) alike, and the O call stops at
  the group, so the panel reports **Corvallis** with the formula `8,[20]:z4,z23:-` and
  Chailey as `RUNNER_UP`; a Chailey whose phase 2 was read stays Chailey.
- **gspec reads the genes, not the expressed flagellin.** A culture in phase 1 only still
  carries `fljB` and types by both phases; slide agglutination of that isolate would miss
  H2.
- **Chinese serovar names are opt-in.** The bundled panel's `serotype.json` carries
  `serovar_names_zh` (all 1,534 named serovars and variants, curated in
  `scripts/salmonella/serovar_names_zh.tsv`; non-enterica antigenic-formula labels
  stay formulas); `gspec typing --serovar-lang zh` renders them in Simplified Chinese
  (see [Typing schemes](./typing.md)). The default output is unchanged.
- **A serovar is not a virulence grade**, and biovars invisible to antigens exist:
  Gallinarum (with its biovar Pullorum) and Berta read as Enteritidis (`9,12:g,m:-`), and
  `6,7:c:1,5` is
  reported as `Paratyphi C or Choleraesuis or Typhisuis`. Separate them by cgMLST or
  biochemical tests.
- On 12,530 labelled RefSeq assemblies the calls matched the RefSeq serovar on 85.9 %, and
  on 87.5 % once the mash prescreen supplies the O groups the antigen genes did not read
  (below); most of the remainder are naming conventions (monophasic Typhimurium, antigenic
  twins, `var.` labels) rather than wrong formulas (5.4 %).
- **The mash prescreen completes calls the antigen genes cannot make.** The O-antigen genes
  sit in a repeat-rich cluster, and a short-read assembly that breaks it reads no O group:
  `-:i:1,2`, an ambiguous call over every serogroup — 2.6 % of the RefSeq corpus before
  the prescreen, 0.6 % after. A sketch library of labelled reference genomes answers a
  different question, which of them the genome is, and the panel uses it only where the
  antigens left a gap (the `neighbours` rules, `scripts/salmonella/neighbour_rules.json`;
  how a screen records the neighbours: [Mash prescreen](./screen.md#mash-prescreen)):
    - the five nearest labels within mash distance 0.05 are the **candidates**: the panel
      is evaluated again, cut down to the antigens their formulas name, and that call is
      taken when it names one of them and the whole panel did not settle on a name — or
      named a serovar the candidates contradict while the nearest candidate is within
      0.002;
    - when no O group was read and phase 1 was, the candidates within distance 0.005 that
      all carry one O group supply it and the formula is looked up again; the call is
      capped at medium confidence and its note says so (`O: C1 inferred from the nearest
      reference genomes (Thompson 99.95%); the O-antigen genes were not read`). A genome
      that reads no phase 1 is never named from the neighbours alone.

  Measured on the 12,530 RefSeq-labelled assemblies and the 4,169 fetched genomes whose
  label, SISTR and SeqSero2 agree, with each genome's own assembly left out of its
  neighbours: 199 and 194 more calls match the label (85.9 → 87.5 % and 88.2 → 92.9 %), no
  call that matched before fails to now, and the unresolved RefSeq calls fall from 326 to
  72. The result is not sensitive to the candidate count (5 and 10 give the same calls).
  The prescreen costs the screen 9 % more time (0.11 s per genome) and the typing 11 %;
  the table gains one `mash__<label>` row per neighbour label, at most ten a genome. The
  neighbours never name a serovar on their own — twins and O variants share a genome — so
  a settled call stands unless a very close neighbour contradicts it, and a cut may only
  name a serovar the neighbours forwarded (or its twin). The library rides the wheel
  with the panel: 3,405 sketches (203 of them the laboratory's own reference cultures,
  the rest INSDC assemblies) are gzipped to 2.7 MiB beside the panel and unpacked into
  the installed database on first use, so the prescreen needs no library of your own;
  a `mash.json` beside the installed database or the screen's `--mash-library` option
  still replace it, and without any the screen is the plain one.

### *Shigella* — `shi_sero`

*Shigella* causes bacillary dysentery: a very low infectious dose, invasion of the colonic
epithelium through M cells, macrophage apoptosis and intense inflammation, with bloody,
mucoid stools and tenesmus. *S. dysenteriae* 1 adds Shiga toxin, the cause of haemolytic
uraemic syndrome and of the highest mortality. The **serotype** drives epidemiology and
vaccine development (*S. sonnei* and *S. flexneri* 2a lead the candidates), and it is the
antigen that changes; the invasion machinery is shared by all four species.

| Marker(s) | What it is | Why it is in the panel |
|---|---|---|
| `ipaH_c` (control, two fragments) | IpaH, an effector of the invasion plasmid. The gene occurs in several copies on the virulence plasmid **and** the chromosome, which is why it is the standard *Shigella*/EIEC diagnostic target. | Control gene: `ipaH_c` absent → `Not Shigella/EIEC`. Two non-overlapping fragments keep divergent `ipaH` alleles detectable. |
| `ipaB` | IpaB, the translocator of the mxi-spa type III secretion system. It forms the pore in the host membrane and, once inside macrophages, triggers caspase-1 activation and IL-1β release. | Confirms the invasion locus; present in *Shigella* and EIEC alike. |
| `Sd1_rfp` | An *S. dysenteriae* 1 O-antigen gene (`rfp`), absent from the other *S. dysenteriae* types | With `Sd1_wzx` it is *S. dysenteriae* 1 — the Shiga-bacillus serotype; `Sd1_wzx` without it reads `S. dysenteriae 1 (rfp-)`. |
| `Sd*_wzx`/`wzy`, `Sb*_wzx`/`wzy`, `Sf6_wzx`/`wzy`, `Ss_wzx`/`wzy` | The O-antigen flippase (`wzx`) and polymerase (`wzy`) of each serotype's `rfb` region | The serotype itself. O-antigen genes are serotype-specific and sit in one cluster, so one pair per serotype reads directly from an assembly. |
| `wbaM` | An O-antigen biosynthesis gene that is intact in *S. boydii* 10 and interrupted by IS629 in *S. boydii* 6 | Tells *S. boydii* 6 from 10 by where the alignment starts. |
| `heparinase` | A heparinase gene carried with the *S. boydii* 20 O-antigen region | `Sb1_wzx` + `heparinase` is *S. boydii* 20; `Sb1_wzx` alone is *S. boydii* 1. |
| `Ss_methylase` | An O-antigen modification methyltransferase of *S. sonnei* | `Ss_wzx` + methylase: *S. sonnei* **form I** (smooth, O-antigen positive, the virulent form). Methylase + `cadA` without `Ss_wzx`: **form II**, which lost the O-antigen and is avirulent. |
| `cadA` | Cadmium resistance (a cation-translocating ATPase) | The biochemical marker of *S. sonnei* form II. |
| `gtrI`, `gtrIC`, `gtrII`, `gtrIV`, `gtrV`, `gtrX`, `Oac`, `Oac1b`, `Xv` | **Plasmid-mediated O-antigen modifications**: phage-derived glucosyltransferases (`gtr`) and O-acetyltransferases (`oac`) that decorate the shared *S. flexneri* O-antigen | *S. flexneri* serotypes 1–5, X and Y all share one base O-antigen; the glucosylation and acetylation pattern is what separates 1a from 1b, 2a from 2b, 3a from 3b, and the variants (`Xv`, `Yv`, `2av`). |
| `EclacY` | Lactose permease | *Shigella* is classically lactose-negative; `lacY` argues for the lactose-fermenting EIEC. |

The 63 rules cover *S. dysenteriae* 1–15, *S. boydii* 1–20, *S. flexneri* 1a–5b, X, Y and
their variants, and *S. sonnei* forms I/II. A marker set that fits two serotypes stays
`No prediction (multiple marker sets)` — nothing is decided by declaration order.

### Diarrheagenic *Escherichia coli* — `eco_dec`

*E. coli* is mostly a commensal. The diarrheagenic pathotypes cause disease by different
mechanisms, and the panel is the Kaper–Nataro–Mobley pathotype framework as markers:

| Pathotype | Disease | Markers | What the markers do |
|---|---|---|---|
| **EHEC / STEC** | Bloody diarrhoea; haemolytic uraemic syndrome (O157:H7) | `stx1a`, `stx1b`, `stx2a`, `stx2b`; EHEC adds `escV` | The Shiga toxins: the **A subunit** is an N-glycosidase that disables 28S rRNA and stops protein synthesis in endothelial cells (the basis of HUS); the **B subunit** is the homopentamer that binds the Gb3 receptor. `stx` plus the LEE marker is EHEC; `stx` without it is STEC. |
| **EPEC** | Watery diarrhoea of infants | `escV` + `bfpB` (typical); `escV` alone (atypical) | `escV` is a core component of the LEE type III secretion injectisome (the locus of enterocyte effacement), which builds the attaching-and-effacing lesion. `bfpB` is the outer-membrane lipoprotein of the bundle-forming pilus, the adhesin of typical EPEC. |
| **ETEC** | Travellers' diarrhoea; a leading cause of childhood diarrhoea in low-income settings | `lt`, `sth`, `stp` | **LT** is a heat-labile enterotoxin of the cholera-toxin family: it ADP-ribosylates Gs and raises cAMP. **STh and STp** are heat-stable enterotoxins that activate guanylyl cyclase C and raise cGMP. Both open CFTR and flood the gut with chloride and water. |
| **EIEC** | Dysentery, indistinguishable from *Shigella* | `invE` | The gatekeeper of the invasion plasmid's type III secretion system; without it the bacterium is non-invasive. |
| **EAEC** | Persistent diarrhoea | `aggR` (required by `risk_monitoring`); `pic`, `astA` | `aggR` is the AraC-family master regulator that switches on the aggregative-adherence machinery (the "stacked-brick" adhesion and biofilm). `pic` is a mucin-degrading serine-protease autotransporter; `astA` is EAST-1, a heat-stable toxin. |
| control | — | `uidA` | β-D-glucuronidase, the classic *E. coli* marker (the MUG test gene). |

Two schemes share the markers and differ in one rule: `gb4789_6` (the Chinese national
standard) calls EAEC on any of `aggR`/`pic`/`astA`, while `risk_monitoring` requires
`aggR`, because `pic` and `astA` have close homologs outside EAEC.

Reading a call:

- **Rules are declared in severity order** (EHEC > STEC/EPEC > ETEC > EIEC > EAEC). A
  hybrid pathotype reports the higher-severity call and carries the other in `RUNNER_UP`.
- **Pathotypes are marker profiles, not phenotypes.** No marker proves toxin expression,
  and all of these genes move on mobile elements.
- `stx` typing stops at the subfamily (`stx1a/b`, `stx2a/b`); `stx2c`, `stx2d` and other
  variants read as their nearest recorded subfamily.

### *Vibrio cholerae* — `vch_vf`, `vch_oagc`

Cholera is secretory diarrhoea of catastrophic volume — "rice-water" stools, dehydration
that can kill within hours — spread by contaminated water and food. Only the O1 and O139
serogroups cause epidemic cholera, and only when they carry cholera toxin: **O serogroup and
toxigenicity are two independent questions**, so gspec keeps them in two panels.

`vch_oagc` answers the serogroup:

| Marker(s) | What it is | Why it is in the panel |
|---|---|---|
| 190 OL loci | The O-antigen gene clusters (`wzx`, `wzy`, sugar-modification genes) of the global reference strains, Murase 2022 | LPS O-polysaccharide is the serogroup antigen and the target of protective, serogroup-specific immunity — the reason vaccines are formulated for O1 and O139. |
| `VCH_OMPW_CONTROL` (control) | The `ompW` CDS — outer-membrane protein W, the *V. cholerae* species marker of the Nandi PCR | Species gate. |

`vch_vf` answers toxigenicity and biotype. Cholera toxin and its pilus are carried by the
CTXφ filamentous phage, which infects only bacteria displaying the toxin-coregulated pilus:

| Marker(s) | What it is | Why it is in the panel |
|---|---|---|
| `ctxA` | Cholera toxin **A subunit**: ADP-ribosylates Gsα and locks adenylate cyclase on | The active toxin; cAMP rise opens CFTR and drives the chloride and water loss. `ctxA` plus a `ctxB_*` record in an O1 or O139 isolate is the cholera definition. |
| `ctxB_classical`, `ctxB_eltor` | Cholera toxin **B subunit** (the GM1-binding pentamer), as two alleles | The allele marks the biotype lineage — classical (sixth pandemic) or El Tor (seventh pandemic, and O139). |
| `tcpA_classical`, `tcpA_eltor`, `tcpA_o139` | **Toxin-coregulated pilus** major pilin, by allele | TCP is the intestinal colonization factor and the receptor for CTXφ; the allele independently confirms the biotype. |
| `zot`, `ace` | Zonula occludens toxin and accessory cholera enterotoxin, two more CTXφ-encoded toxins | CTXφ carriage beyond `ctxAB`: `zot` loosens tight junctions, `ace` alters ion transport. |
| `cep`, `orfU` | Core-encoded pilin and a minor coat protein of CTXφ | Phage structure and assembly; present whenever the prophage is there, toxin genes or not. |
| `rstR`, `rstA`, `rstB` | The RS2 region: the repressor, the replication-initiation protein and a replication protein of CTXφ | A second, independent CTXφ signature; a partial or defective prophage may lose `ctx` but keep RS2. |

Reading a call:

- **Toxigenic O1/O139** (`VCH_OMPW_CONTROL` + an O1 or O139 call from `vch_oagc` +
  `ctxA` and a `ctxB_*` record) is
  cholera and reportable. A non-toxigenic O1 carries the serogroup but not the disease.
- Marker presence is potential, not expression; CTXφ can be partial, defective or lost.
- An OL call is a **locus match, not a serologically verified serogroup**. Inaba vs Ogawa
  (a phase-variable `wbeT` methyltransferase) is not resolved, and `OUT` means no reference
  locus matched.

### *Vibrio parahaemolyticus* — `vpa_vf`, `vpa_ok`, `vpa_pai`

*V. parahaemolyticus* is the leading cause of seafood-borne gastroenteritis (raw or
undercooked shellfish, warm months): watery diarrhoea with abdominal cramps. Three panels
cover its three axes.

`vpa_vf` — haemolysins, the virulence question:

| Marker | What it is | Why it is in the panel |
|---|---|---|
| `tlh` (control) | Thermolabile "haemolysin", in fact a secreted lipase/lecithinase | Carried by essentially all *V. parahaemolyticus* and by no other species — the FDA-BAM species target. Says nothing about virulence. |
| `tdh` | Thermostable direct haemolysin, a pore-forming cytotoxin | The gene behind the **Kanagawa phenomenon** (β-haemolysis on Wagatsuma agar) and the principal virulence factor of gastroenteritis; the marker of clinical isolates. |
| `trh` (TRH1, TRH2 alleles) | TDH-related haemolysin, a `tdh` homologue | Marks `tdh`-negative but still pathogenic strains (often urease-positive). One gene name; the allele is in the accession. |

`vpa_ok` — the **O:K serotype**: the O-antigen (LPS) gene cluster (`OL*` loci) and the
capsular polysaccharide gene cluster (`KL*` loci). The capsule is the antiphagocytic surface
antigen and the K antigen of agglutination. O:K is the epidemiological label — the pandemic
clone that emerged in 1995 is **O3:K6**, with its serovariants (O4:K68, O1:K25, O1:KUT) —
and `OUT`/`KUT` means the locus did not match this panel's references.

`vpa_pai` — ten pathogenicity islands as whole loci:

| Locus | What it carries | Why it is in the panel |
|---|---|---|
| VPaI-7 (109 genes) | `tdh` and a type III secretion system (T3SS2β) | The island that makes a strain haemolytic and cytotoxic; a marker of the pandemic lineage. |
| VPaI-10 | Type VI secretion system 1 (T6SS1) | Interbacterial competition and persistence in the environment; the other effector island of clinical strains. |
| VPaI-1…6, 8, 9 | Mostly hypothetical proteins, phage integrases/transposases, restriction–modification systems | The "post-1995" islands that mark the pandemic clone; several also occur in environmental strains. Presence is lineage evidence, not a virulence verdict on its own. |

Reading a call: `tlh` alone is a non-toxigenic *V. parahaemolyticus* (the common
environmental isolate); `tdh` or `trh` makes it a potential pathogen — genetically the
Kanagawa-positive equivalent. Neither panel includes the type III secretion systems other
than through the island loci.

### *Campylobacter jejuni* — `cam_vf`, `cje_cps`, `cje_cpsv2`, `cje_penner`

*Campylobacter jejuni* is the most common bacterial cause of gastroenteritis worldwide
(poultry, cross-contamination, raw milk): usually self-limiting, often bloody diarrhoea. Its
importance is in the sequelae — **Guillain–Barré syndrome** and reactive arthritis — which
arise from molecular mimicry between the lipooligosaccharide (LOS) and human gangliosides.

`cam_vf` — virulence and LOS-mimicry markers (screen-only):

| Marker(s) | What it is | Why it is in the panel |
|---|---|---|
| `cdtA`, `cdtB`, `cdtC` | **Cytolethal distending toxin**: CdtB is a DNase that cuts host DNA and arrests the cell cycle; CdtA and CdtC deliver it | Damages epithelial and immune cells; contributes to the inflammatory picture. |
| `ciaB` | Campylobacter invasion antigen B, exported through the flagellum | Required for full invasion of epithelial cells. |
| `virB4`, `virB8`, `virB9`, `virB10`, `virB11` | The pVir plasmid type IV secretion system | Associated with invasion in several models; marks pVir carriage. |
| `hcp` | Haemolysin-coregulated protein (TssD), a structural component of a type VI secretion system | T6SS marker. |
| `cstII`, `cgtA`, `cgtB`, `wlaN` | LOS biosynthesis: a sialyltransferase, two galactosyltransferases and an LOS biosynthesis gene | Together they build LOS that mimics GM1 and GD1a gangliosides — the structures that raise the Guillain–Barré risk. |
| `ggt` | γ-glutamyl transpeptidase | Lets the bacterium take glutamine from host glutathione; aids colonization and damages epithelial cells. |

`cje_cps` / `cje_cpsv2` — the **Penner serotype**. Penner types are heat-stable
capsular antigens: the capsule is the organism's outermost layer, mediating serum
resistance and epithelial adhesion, and it is extraordinarily variable because its genes
contain phase-variable homopolymeric tracts. `cje_cps` screens the 36 amplicons of the
Poly multiplex PCR; `cje_cpsv2` matches the full capsule loci (31 categories) and is the
production panel. Penner typing is the epidemiological tool and the basis of the
serotype–GBS association studies. `cje_penner` composes the two: the full-locus
call is the base, the amplicon panel is an assembly fallback (`TIER=AMP`), and
the Poly 2015 primers bracket the complex types. It is assembly-only. See the
dedicated [`cje_penner` protocol guide](./cje_penner.md) for the stage rules,
PCR brackets and output interpretation.

Reading a call: `cam_vf` genes are **phase-variable or partially carried** — a negative LOS
gene does not exclude a mimicking LOS made by other alleles, and the panel neither
identifies the species (use `lpxA` or `cpn60`) nor types the capsule.

### *Staphylococcus aureus* — `sau_ent`

Staphylococcal food poisoning is intoxication, not infection: enterotoxins preformed in the
food (ham, dairy, cream-filled pastries handled by a human carrier) are eaten and act within
1–6 hours — abrupt vomiting, nausea, diarrhoea, resolving in a day. Toxic shock syndrome
toxin 1 causes the systemic toxic shock syndrome. Both are **superantigens**: they
cross-link MHC class II with T-cell receptors regardless of antigen specificity, releasing
massive cytokines, and they also stimulate the vagal nerve endings that trigger vomiting.
They are heat-stable and protease-resistant, so cooking does not remove them. The genes sit
on mobile elements — prophages (`sea`, `see`), pathogenicity islands (`seb`, `sec`, `tsst1`,
the `egc` cluster), plasmids (`sed`, `sej`, `ser`…) — and move between strains.

| Group | Genes | What it is | How it reads |
|---|---|---|---|
| Classical enterotoxins | `sea`, `seb`, `sec`, `sed`, `see` | SEA–SEE, the original serological types | The established causes of staphylococcal food poisoning (SEA and SED most often). `sec` carries the SEC3 and bovine alleles. |
| New-generation (`egc` cluster) | `seg`, `sei`, `sem`, `sen`, `seo`, `seu`, `sey` | The enterotoxin gene cluster widespread in clinical and commensal strains | Emetic activity is shown for some, inferred for others; on their own they are not evidence of food poisoning. Variant alleles are carried for `sei`, `sen` and `seu`. |
| Enterotoxin-like (SEl) | `sel26`, `sel27`, `sel28`, `sel30`, `sel31`, `sel32`, `sel33`, `selV`, `selX`, `selZ`, `selu2` | Grouped by sequence homology with the enterotoxins | **Emetic activity is not demonstrated for all of them**; reporting them as enterotoxins overstates the risk. `selu2` is the gene widely called SElW; SEl30 and SE01 are one gene discovered twice. |
| Validated novel | `se02` | A novel enterotoxin from a 2004 Tokyo outbreak, with demonstrated emetic and superantigenic activity | The later type with both activities validated. |
| Toxic shock | `tsst1` | TSST-1 (a bovine-SaPI allele is carried too) | Toxic shock syndrome (tampon-associated, wound). |
| Control | `nuc` | Thermonuclease | Species gate; its absence argues against *S. aureus*. |

Gene presence is **toxigenic potential, not toxin production**: expression depends on
strain, niche and growth, and a food or isolate positive here still needs an immunological
assay (ELISA) or expression evidence.

### *Listeria monocytogenes* — `lmo_sero`

Listeriosis is an invasive disease — meningitis and encephalitis, septicaemia, miscarriage
and stillbirth, neonatal meningitis — with a fatality rate around 20–30 %. It is food-borne
from ready-to-eat foods (deli meats, unpasteurised dairy), and the risk groups are pregnant
women, newborns, the elderly and the immunosuppressed. *L. monocytogenes* is a facultative
intracellular pathogen; serovars **1/2a, 1/2b, 1/2c and 4b** cause the great majority of human
cases, and 4b is over-represented in epidemics.

The five markers are Doumith's multiplex PCR, which sorts serovars into serogroups by which
lineage-specific genes they carry:

| Marker | What it is | Role in the scheme |
|---|---|---|
| `prs` (control) | Phosphoribosyl pyrophosphokinase | The *Listeria* genus, not the species — it gates the scheme. |
| `lmo0737` | A hypothetical protein of the lineage-II cassette | Required for IIa and IIc (1/2a, 3a, 1/2c, 3c); horizontally acquired in a 4b strain it makes IVb-v. |
| `lmo1118` | A methylase-like protein | Splits IIc (1/2c, 3c) from IIa (1/2a, 3a). |
| `ORF2819` | A TetR-family transcriptional regulator | The marker of the other side of the scheme: required for IIb, IVb and IVb-v. |
| `ORF2110` | A putative serine protease | Splits the 4b group (IVb) from IIb. |

| Call | Serovars | Marker profile | Clinical reading |
|---|---|---|---|
| `IIa` | 1/2a, 3a | `lmo0737` | 1/2a is the serovar of most sporadic cases. |
| `IIc` | 1/2c, 3c | `lmo0737` + `lmo1118` | |
| `IIb` | 1/2b, 3b, 7 | `ORF2819` | |
| `IVb` | 4b, 4d, 4e | `ORF2819` + `ORF2110` | The epidemic serovars; 4b, 4d and 4e share every molecular marker. |
| `IVb-v` | the 4b variant | `ORF2819` + `ORF2110` + `lmo0737` | An emergent concern (ST382/ST554 clones). |

Serogroup is not lineage, and neither is a virulence verdict: hypovirulent,
non-cytotoxic strains carry the same profiles.

### *Legionella pneumophila* — `lpn_sero`, `lpn_vf`

Legionnaires' disease is an atypical pneumonia with a case-fatality rate of roughly 5–10 %, caught by
inhaling aerosols from water systems (cooling towers, hot-water pipes), never
person-to-person. Pontiac fever is the mild, self-limiting form. *L. pneumophila* is a
facultative intracellular parasite of amoebae and macrophages: the **Dot/Icm type IV
secretion system** injects several hundred effectors that rewire the host cell to let the
bacterium replicate.

| Panel | Content | What it answers |
|---|---|---|
| `lpn_sero` | 16 lipopolysaccharide O-antigen biosynthesis loci of serogroups 1–15 (`lpg0745`–`lpg0779`), Nakaue 2021 | The **serogroup**. Serogroup 1 causes most disease; the LPS locus is also the basis of the mAb subgrouping used in outbreak investigation. SG3/15 and SG6/12 are sequence-identical complexes. |
| `lpn_vf` | The 275 virulence-factor proteins LegionProfiler lists for strain Philadelphia-1 — the Dot/Icm apparatus and its translocated effectors, motility and attachment systems, nutrient acquisition | Which virulence factors an isolate carries. Screen-only; the Huber VF-count risk classifier is not included. |

Both are SG1-derived in content; non-SG1 isolates undercount. Serogroup typing needs an
assembly (contigs only).

### *Streptococcus* — `str_lancefield`, `sag_sero`

The **Lancefield antigen** is the rhamnose–GlcNAc cell-wall polysaccharide, synthesized by
the `gac`/`gcc` locus. It is the classical grouping of β-haemolytic streptococci, and the
group is a first clinical clue:

| Group | Species | Disease |
|---|---|---|
| A | *S. pyogenes* (GAS) | Pharyngitis, scarlet fever, impetigo, invasive necrotising fasciitis; post-streptococcal rheumatic fever and glomerulonephritis. |
| B | *S. agalactiae* (GBS) | Neonatal sepsis and meningitis (hence maternal screening and intrapartum prophylaxis); bovine mastitis. |
| C | *S. dysgalactiae* subsp. *equisimilis*; *S. equi* (animals) | Pharyngitis and invasive infections in humans; strangles in horses. |
| G | *S. dysgalactiae* subsp. *equisimilis*, *S. canis* | Skin and soft-tissue infection, bacteraemia in the elderly. |

`str_lancefield` holds the group-unique key genes of the antigen locus windows
(`gA1`–`gA4`, `gB1`–`gB4`, `gC1`–`gC8` for the two C-locus variants, `gG1`–`gG4`) with the
`tuf` (elongation factor Tu) control. A group is not always a species: groups C and G each
contain more than one, and GAS, GBS and pneumococcal emm/serotype typing are separate
panels.

`sag_sero` types GBS by its **capsular polysaccharide**, the basis of the serotypes Ia, Ib,
II–IX. The capsule is the antiphagocytic virulence factor and the vaccine target: the
serotype distribution decides vaccine coverage, and **serotype III** — carried by the CC17
hypervirulent lineage — is the one most often isolated from neonatal invasive disease. The
records are the variable region of the `cps` locus; a second scheme splits III into
subtypes I–IV at the SNP level (99.3 % identity). Non-encapsulated strains are `non-typeable`.

### *Pseudomonas aeruginosa* — `pau_sero`

*P. aeruginosa* is the opportunistic pathogen of hospitals and of cystic fibrosis:
ventilator-associated pneumonia, burn wounds, urinary and bloodstream infections, with
intrinsic resistance (low permeability, efflux, AmpC) and high-risk resistant clones. Its
**O-specific antigen** — the B-band lipopolysaccharide, distinct from the common A-band
antigen — is the International Antigenic Typing Scheme serogroup (O1–O20). Serogrouping
serves epidemiology and vaccine development (several LPS–conjugate vaccine candidates), and
some high-risk clones are serogroup-typed (ST235 is O11).

| Marker | What it is | Why it is in the panel |
|---|---|---|
| `O1`–`O17` (13 loci; O5, O14, O16 absent) | The O-specific-antigen gene cluster reference of each serogroup (pasty / PAst 2.0) | The serogroup itself. |
| `wzyB` | The B-band O-antigen polymerase | Reported separately: its presence says a B-band antigen is made, not which one. |

O5 is **not** in the reference set, and O5 strains (PAO1) cross-react with O2 at 99.8 %
identity — an O2 call on a suspected O5 needs another method.

### *Clostridioides difficile* — `cdi_vf`

*C. difficile* is the healthcare-associated diarrhoea and colitis that follows antibiotic
disruption of the gut flora: spores acquired in hospital germinate when the normal flora is
suppressed. The toxins glucosylate the small GTPases (Rho, Rac, Cdc42) of epithelial cells,
collapsing the actin cytoskeleton and the tight junctions — diarrhoea and, in severe cases,
pseudomembranous colitis. Hypervirulent lineages (ribotypes 027/BI/NAP1, 078) also carry
the binary toxin and cause more severe disease and more recurrences.

| Marker | What it is | Why it is in the panel |
|---|---|---|
| `tcdA` | **Toxin A**, a glucosylating enterotoxin from the pathogenicity locus (PaLoc) | The classic enterotoxin; absent in A−/B+ strains, which are still pathogenic. |
| `tcdB` | **Toxin B**, the glucosylating cytotoxin of PaLoc | Essential for disease; its presence defines a toxigenic strain. |
| `cdtA`, `cdtB` | The **binary toxin CDT**: the ADP-ribosyltransferase subunit and the binding/translocation subunit | ADP-ribosylates actin; carried by the hypervirulent ribotypes and a marker of more severe disease. |

Reading a call: `tcdA`/`tcdB` positive means a **toxigenic** *C. difficile*; whether it is
causing disease is a clinical question — asymptomatic carriage is common. Binary toxin
genes occur in a minority of strains and independently of PaLoc. Gene presence is not toxin
production (the `tcdC` deletions of NAP1 are not assessed), and this panel does not
ribotype.

## Checking database freshness

`gspec db outdated` reports every installed database's age against the staleness
threshold. On an interactive terminal it renders a framed table like `gspec db list`;
piped or redirected output stays the byte-stable TSV below (also what MCP returns).
Against a fully installed datadir (output trimmed to three of forty-six rows):

```console
$ gspec db outdated --days 30
NAME	FETCHED_AT	AGE_DAYS	STATUS
argannot	2026-09-17T23:22:06Z	2.58	ok
bacmet2	2026-09-17T23:13:51Z	2.58	ok
card	2026-09-17T23:14:25Z	2.58	ok
...
```

A database installed long ago simply reports `stale`:

```console
$ gspec db outdated --datadir /tmp/opencode/gspec-outdated-demo
NAME	FETCHED_AT	AGE_DAYS	STATUS
card	2020-01-01T00:00:00Z	2454.55	stale
```

| Status | Meaning |
|---|---|
| `ok` | Within the threshold |
| `stale` | `age_days` past `--days` (default 90; `--days 0` marks everything stale) |

Staleness is a report, never an error state: the command exits 0 however stale things are.
Exit 4 (`DATADIR_NOT_FOUND`, `DATADIR_EMPTY`) covers a missing datadir or one with no installed
databases; an unparseable `fetched_at` is `MANIFEST_MALFORMED` (exit 5). For bundled
databases the report is manifest-based as everywhere else: a materialized bundle ages
from its materialization time, and no bundled-vs-upstream comparison happens in v1
(see [Bundled databases](#bundled-databases-install-time-ready) — future work). For
agents, `--json` emits a `gspec.dboutdated/1` document (introspectable via
`gspec schema dboutdated`):

```console
$ gspec db outdated --days 3 --json
{
  "schema": "gspec.dboutdated/1",
  "databases": [
    {
      "db": "argannot",
      "fetched_at": "2026-09-17T23:22:06Z",
      "age_days": 2.58,
      "status": "ok",
      "upstream_version": ""
    },
    {
      "db": "card",
      "fetched_at": "2026-09-17T23:14:25Z",
      "age_days": 2.58,
      "status": "ok",
      "upstream_version": ""
    }
  ]
}
```

## Searching records across databases

`gspec db search TERM` looks up genes in the `records.jsonl` truth store of every installed
database — no BLAST, just a fast scan. Matching is case-insensitive substring by default;
`--exact` switches to full-field equality:

```console
$ gspec db search ctx-m --limit 3
argannot	(Bla)blaCTX-M-1	X92506:63-938		(Bla)blaCTX-M-1	876
argannot	(Bla)blaCTX-M-10	AF255298:1-873		(Bla)blaCTX-M-10	873
argannot	(Bla)blaCTX-M-100	FR682582:1-876		(Bla)blaCTX-M-100	876
$ gspec db search "blaCTX-M-1" --field gene --exact
ncbi	blaCTX-M-1	NG_048897.1	CEPHALOSPORIN	extended-spectrum class A beta-lactamase CTX-M-1	876
$ gspec db search virulence --db vfdb --field function --limit 2
vfdb	AAA92657	AAA92657	virulence	(AAA92657) unknown protein [TraJ (VF0241) - Invasion (VFC0083)] [Escherichia coli]	606
vfdb	AAC38364	AAC38364	virulence	(AAC38364) Orf1 [Ler (VF0189) - Regulation (VFC0301)] [Escherichia coli O127:H6 str. E2348/69]	390
```

Rows are `DB\tGENE\tACCESSION\tFUNCTION\tPRODUCT\tLENGTH`, streamed in database-then-file
order; `FUNCTION` joins the record's function classes with `;`. `--field` picks
`gene|accession|function|product|any` (default `any` searches all of them, one function class
at a time). `--limit N` caps the output (default 100; `0` = unlimited) and stderr notes a
truncation (`--quiet` silences it); zero hits exit 0 with empty stdout. `--json` prints one
JSON object per hit with the same fields as snake_case (`function` as an array):

```console
$ gspec db search "tet(M)" --field gene --exact --json | head -1
{"db":"card","gene":"tet(M)","accession":"AB039845.1:25-1945","function":["tetracycline"],"product":"Tet(M) is a ribosomal protection protein that confers tetracycline resistance. It is found on transposable DNA elements and its horizontal transfer between bacterial species has been documented.","length":1920}
```

An installed database whose `records.jsonl` is missing is skipped with a stderr warning during
a full scan, but targeting it explicitly (`--db NAME`) fails with exit 4 `DB_INCOMPLETE`; an
unknown `--db NAME` is a usage error (exit 2) listing what is installed.

## Providers

Twenty-one providers ship with gspec. Every one of them — `card`, `ncbi`, and `vfdb`
included — downloads from its upstream source at fetch time. No provider snapshot is
bundled: only the seven gspec-curated, permissively licensed bundles above ride the
package. Several upstream licenses (CARD's McMaster terms, VFDB's CC BY-NC, Kaptive's
GPL-3.0) forbid redistribution inside an MIT-licensed distribution, and even
permissively licensed provider snapshots carry provenance risk, so they stay
fetch-on-demand. Six providers are **cluster** databases (built through the cluster
pipeline at fetch time): the four Kaptive providers
([Kaptive providers](#kaptive-providers-gpl-downloaded-on-fetch); one official
per-locus keyword plus the three merged O+K databases `aba_ok`, `kpn_ok`, `kox_ok`),
`vch_oagc`, and `spn_sero`; the typed `vpa_ok` and untyped `vpa_pai` are bundled-only
([vpa_ok](#vpa_ok-v-parahaemolyticus-ok-mit-typed-on-install)).

| Name | Maintainer | Content | dbtype |
|---|---|---|---|
| `ncbi` | NCBI | NCBI AMRFinderPlus (reference finder) curated AMR | nucl |
| `card` | McMaster University | CARD protein homolog resistance models | nucl |
| `resfinder` | DTU CGE | CGE ResFinder acquired resistance genes | nucl |
| `argannot` | IHU Méditerranée-Infection | ARG-ANNOT acquired resistance genes | nucl |
| `nme_sero` | MDU-PHL | N. meningitidis serogroup + ctrA + sodC control (non-MLST); see [nme_sero.md](./nme_sero.md) | nucl |
| `vch_oagc` | gspec(Hangzhou CDC) | V. cholerae O-antigen gene clusters (190 OL loci + ompW control; cluster, NCBI efetch) | nucl |
| `plasmidfinder` | DTU CGE | CGE PlasmidFinder replicons | nucl |
| `megares` | MEG Lab | MEGARes antimicrobial resistance genes | nucl |
| `ecoh` | Holt lab (srst2) | E. coli O and H antigens (srst2 EcOH) | nucl |
| `vfdb` | USTC (VFDB) | VFDB virulence factors (set A, nucleotide) | nucl |
| `ecoli_vf` | PHAC-NML | E. coli virulence factors (phac-nml) | nucl |
| `bacmet2` | University of Gothenburg | BacMet2 experimentally confirmed biocide/resistance genes (protein) | prot |
| `victors` | University of Chicago | Victors virulence factors (nucleotide primary; protein GitHub fallback) | nucl |
| `upec_expec_vf` | FordeGenomics | UPEC/ExPEC virulence genes (FordeGenomics) | nucl |
| `aba_ok` | Kaptive (Kenyon lab) | A. baumannii OC + K loci merged from the two Kaptive GenBank files (cluster, GPL-3.0, downloaded on fetch) | nucl |
| `kpn_ok` | Kaptive (klebgenomics) | K. pneumoniae species complex O+K loci merged from the two KpSC Kaptive GenBank files (cluster, GPL-3.0, downloaded on fetch) | nucl |
| `kox_ok` | Kaptive (klebgenomics) | K. oxytoca species complex O+K loci merged from the two KoSC Kaptive GenBank files (cluster, GPL-3.0, downloaded on fetch) | nucl |
| `ecoli_kps` | Kaptive (Gladstone lab) | E. coli group 2+3 capsular polysaccharide loci (Kaptive; cluster, GPL-3.0, downloaded on fetch) | nucl |

Default provider URLs are always tried first. `megares`, `bacmet2`, and `victors` declare a
GitHub fallback source that is used only when the primary download fails; the manifest
records whichever URLs were actually used (and the `victors` fallback builds a protein
`dbtype prot` database instead of the official nucleotide one). Protein databases
(`bacmet2`, and `victors` when its fallback is used) screen through `blastx`; nucleotide
ones through `blastn`.
Cluster databases screen through the minimap2 cluster engine
([screen.md](./screen.md#cluster-databases-kind-cluster)).

`vch_oagc` fetches the 190 O-antigen locus records of Murase et al. 2022 from NCBI
(LC594800–LC594991 subset) as one efetch batch, appends a committed `ompW` control
locus, and installs a committed `gspec.typing/2` asset (`o_group` + `species`). The
same audited panel also ships as a bundled snapshot (`db setup`); `db fetch`
rebuilds it from NCBI. Many OL
clusters are not serologically verified; `OUT` means no reference locus matched, not
non-O1/non-O139, and OLU loci are not in this build yet. `ctxA/ctxB` and the
CTX/RS2/tcpA markers are in the separate bundled `vch_vf` panel, not this O-antigen
database.

### Kaptive providers (GPL, downloaded on fetch)

The four Kaptive providers wrap the reference databases of
[Kaptive](https://github.com/klebgenomics/Kaptive) (Wyres et al., J Clin Microbiol 2020 —
please cite Kaptive when you use results from these databases). The one per-locus
database NAME is the **official install keyword** from the Kaptive v3 database docs
([Available databases](https://klebgenomics.github.io/Kaptive/db/overview.html#available-databases)),
and fetches its raw GenBank file from the head (`main`) of the actively curated
per-species upstream repository — `rgladstone/EC-K-typing` (`ecoli_kps`) — so a fetched
database tracks current upstream curation rather than a frozen release. Those repos also
ship `.toml` metadata with upstream identity thresholds; gspec does not fetch it in v1 (a
future `typing.json` source).

Three **merged O+K** providers combine both Kaptive locus families for one organism into a
single `kind: cluster` database, so one `gspec db fetch` and one `gspec screen` cover both
surfaces: `aba_ok` (A. baumannii:
`johannajkenyon/Abaumannii_surface_polysaccharide_loci`: `Acinetobacter_baumannii_OC.gbk`
+ `Acinetobacter_baumannii_K.gbk`), `kpn_ok` (K. pneumoniae species complex:
`klebgenomics/KpSC_surface_antigen_loci`: `Klebsiella_pneumoniae_Species_Complex_O.gbk`
+ `Klebsiella_pneumoniae_Species_Complex_K.gbk`), and `kox_ok` (K. oxytoca species complex:
`klebgenomics/KoSC-surface-antigen-loci`: `Klebsiella_oxytoca_Species_Complex_O_locus_database.gbk`
+ `Klebsiella_oxytoca_Species_Complex_K_locus_database.gbk`). The remaining per-locus
official keyword (`ecoli_kps`) stays available for compatibility. A merged database's
single screen reports every covered O/K locus in the JSON `loci` array (use `--format json`
when both calls are needed; the TSV's `BEST_LOCUS` shows only the overall best-ranked
locus).

All three merged providers (`kpn_ok`, `kox_ok`, `aba_ok`) additionally carry **generated
Kaptive-style typing** built at fetch time from the downloaded GenBank content (nothing
Kaptive-derived is committed to the wheel): family schemes scoped by `locus_prefix` —
`o_group` for `OL` loci (`kpn_ok`, `kox_ok`), `oc_group` for `OC` loci (`aba_ok`), and
`k_group` for `KL` in every panel — one rule per Kaptive type (same-type sibling loci
share one rule with alternative key-gene groups; literal `unknown` types call the family
fallback `OUT`/`KUT` with `locus_status: unknown_locus`, leaving the locus name in
`molecular_serotype`), two compose schemes (`serotype` = called phenotypes and
`molecular_serotype` = winning loci), plus the `cluster.json` profile
(`primary_secondary` coverage, `fallback_evidence`, gene floor 50, gene identity 85,
`secondary_alignments: 1000`, `secondary_ratio: 0.5`, typeable 50/90). Rules rank
candidates by the Kaptive-style `alignment` component (matched reference bases weighted by
key-gene fraction, normalized to the family's longest locus). Locus ids are the source-note
Kaptive locus names (`OL2α.2`, `KL24`, `OCL1`), and upstream `Extra genes:` fragments are
not candidate loci. One `gspec screen --db kpn_ok` (or `kox_ok` / `aba_ok`) therefore
renders `gspec.cluster/2` with a leading predicted `SEROTYPE` column, a molecular
`MOLECULAR_SEROTYPE` locus column, then independent O/OC and K calls/evidence, and
`typeable`/`untypeable` confidence matching Kaptive's best-match semantics:

```console
$ gspec screen genome.fna --db kpn_ok
FILE    SEROTYPE  MOLECULAR_SEROTYPE  O_GROUP  O_LOCUS  O_COVERAGE  O_IDENTITY  O_PRESENT  O_PARTIAL  O_MISSING  K_GROUP  K_LOCUS  K_COVERAGE  K_IDENTITY  K_PRESENT  K_PARTIAL  K_MISSING
genome  O2α:K24   OL2α.1:KL24         O2α      OL2α.1   91.39       98.45       7          0          -          K24      KL24     63.91       100.00      12         0          KL24_05_wzb;...
```

For `aba_ok` the O-family columns are `OC_GROUP` / `OC_LOCUS` / ... with e.g.
`OC1:K3` and `OCL1:KL22`. The remaining per-locus `ecoli_kps` fetch stays untyped (one
global `best` call; phenotype null) until a typing model is installed.

The database content is **GPL-3.0**, while gspec is MIT — so nothing kaptive is ever
bundled: `gspec db fetch -d aba_ok` (or any of the four Kaptive provider names) downloads
the GenBank file(s) at fetch time and builds a `kind: cluster` database through the cluster
pipeline. The manifest records the upstream URL(s), the `GPL-3.0 (database content)`
license, and the citation note. For the untyped providers you get kaptive-style best-locus
plus all-loci calls, and you can later install your own `typing.json` semantics by
rebuilding with `gspec db build --typing`.

## Fetching databases

### The default set

`gspec db fetch -d all` installs the default set, `card` then `vfdb`. Like every
provider it downloads from upstream, transforms the records, and builds `sequences` plus
the BLAST index locally — so the index always matches the BLAST version actually
installed on your machine. Network access is required. A bare `gspec db fetch` prints the
command help: a multi-database download is always named explicitly (`all` or one or
more NAMEs), never implied by an omitted `-s`.

### Fetching a named database

`gspec db fetch -d NAME [NAME ...]` runs the full pipeline for one or more databases. Here is `card`
(stderr progress lines, then a one-line JSON receipt on stdout):

```console
$ gspec db fetch -d card --datadir /tmp/opencode/gspec-dbs-demo
gspec: downloaded 1 source file(s)
gspec: read 6059 records from card
gspec: generated /tmp/opencode/gspec-dbs-demo/card/sequences
gspec: self-check passed for card
gspec: BLAST index built (nucl)
{"db":"card","records":6059,"dbtype":"nucl","destination":"/tmp/opencode/gspec-dbs-demo/card"}
```

| Receipt field | Type | Meaning |
|---|---|---|
| `db` | string | Database name (NAME) |
| `records` | integer | Records written to `records.jsonl` |
| `dbtype` | string | `nucl` or `prot` |
| `destination` | string | Installed database directory |

Every database downloads from its upstream source at fetch time, so fetches need network
access. Unknown names are rejected before the datadir is even resolved:

```console
$ gspec db fetch -d nosuchdb
{"schema":"gspec.error/1","code":"USAGE_ERROR","message":"unknown database: nosuchdb (available: argannot, bacmet2, card, ecoh, ecoli_vf, megares, ncbi, plasmidfinder, resfinder, upec_expec_vf, vfdb, victors)","context":{"db":"nosuchdb"}}
```

### Refetching

An existing database directory is never overwritten silently. Refetching without flags
fails with exit 4:

```console
$ gspec db fetch -d card --datadir /tmp/opencode/gspec-dbs-demo
{"schema":"gspec.error/1","code":"DB_ALREADY_EXISTS","message":"won't overwrite existing database card (use --force)","context":{"db":"card"}}
```

`--force` deletes and rebuilds in place:

```console
$ gspec db fetch -d card --datadir /tmp/opencode/gspec-dbs-demo --force
{"db":"card","records":6059,"dbtype":"nucl","destination":"/tmp/opencode/gspec-dbs-demo/card"}
```

## What's inside a gspec-built database

```
<datadir>/<name>/
  records.jsonl         truth source: one Record JSON object per line
  sequences             generated FASTA projection (gspec/v1 tagged headers)
  sequences.n*|p*       BLAST index built from sequences
  gspec-manifest.json   provenance sidecar, written last
  typing.json           optional gspec.typing/2 or /3 scoring spec (typed dbs)
  floors.json           optional gspec.floors/1 per-gene identity floors (reads + contigs)
  screen.json           optional gspec.screen/1 per-database reads/contigs defaults
```

### records.jsonl

This is the editable truth. Every screening artifact is generated from it, so editing
records and refetching with `--force` regenerates everything downstream. One JSON object
per line; the first card record, verbatim:

```json
{"db":"card","gene":"23S_rRNA_(adenine(2058)-N(6))-methyltransferase_Erm(A)","sequence":"ATGAAACAGAAAAACCCGAAAAATACGCAAAATTTCATTACATCTAAAAAGCATGTAAAGGAAATATTAAAATATACGAATATCAATAAACAAGATAAAATAATAGAAATTGGGTCAGGAAAAGGACATTTTACCAAGGAACTTGTGGAAATGAGTCAACGGGTGAATGCTATAGAGATTGATGAAGGTTTATGTCATGCCACGAAAAAAGCAGTTGAACCTTTTCAGAATATAAAAGTTATTCATGAGGATATTTTGAAGTTTAGCTTTCCTAAAAATACAGACTATAAAATATTTGGTAATATTCCCTACAATATTAGTACTGATATTGTAAAAAAGATTGCTTTTGATAGTCAAGCGAAATATAGCTACCTTATTGTAGAGAGGGGATTTGCTAAAAGGTTGCAAAATACCCAACGAGCTTTAGGTTTGCTGTTAATGGTGGAAATGGATATAAAAATTCTTAAAAAAGTGCCACGAGCATATTTTCACCCTAAGCCTAATGTAGATTCTGTATTGATTGTACTTGAAAGGCATAAACCATTTATTTTAAAGAAGGACTACAAAAAGTATAGATTTTTCGTTTATAAATGGGTAAACAGGGAATATCATGTTCTTTTTACTAAAAATCAATTAAGACAGGTGCTGAAGCATGCGAATGTTACTGATCTTGATAAATTATCCAATGAACAATTTTTGTCTGTTTTCAATAGTTACAAATTATTTCAATAA","accession":"AF002716.1:210-942","function":["lincosamide","macrolide","streptogramin"],"product":"Variant of ErmA (ARO:3000347) found in Streptococcus pyogenes. Confers the MLSb phenotype.","source_id":"3005099"}
```

| Field | Type | Meaning |
|---|---|---|
| `db` | string | Source database name |
| `gene` | string | Gene name, the identity gspec reports on |
| `sequence` | string | Normalized sequence (uppercase; `N`/`X` for ambiguous bases) |
| `accession` | string | Accession or coordinate span, empty when unpublished |
| `function` | array of string | Functional categories, sorted (see the vocabulary below) |
| `product` | string | Product description, `n/a` when absent |
| `source_id` | string | Provider-native record identifier |

### gspec-manifest.json

The manifest certifies the build: what was fetched, when, from where, and with which tool
versions. A real one, from the plasmidfinder database:

```json
{
  "schema": "gspec.manifest/1",
  "name": "plasmidfinder",
  "source_urls": [
    "https://bitbucket.org/genomicepidemiology/plasmidfinder_db/get/HEAD.zip"
  ],
  "fetched_at": "2026-09-17T23:11:36Z",
  "sha256": "a18dc9dab762fe1e23a90c11314ee179c37c59dad833a5f465a78dc245970c2a",
  "n_records": 488,
  "dbtype": "nucl",
  "header_format": "gspec/v1",
  "upstream_version": "",
  "tool": {
    "name": "gspec",
    "version": "0.12.0"
  },
  "makeblastdb_version": "blastn: 2.17.0+",
  "minimap2_version": "2.31-r1302"
}
```

| Field | Type | Meaning |
|---|---|---|
| `schema` | string | Always `gspec.manifest/1` |
| `name` | string | Database name |
| `source_urls` | array of string | Upstream URLs the content came from |
| `fetched_at` | string | ISO-8601 UTC timestamp, second precision |
| `sha256` | string | Digest of the built `sequences` file, 64 lowercase hex chars |
| `n_records` | integer | Record count, matches `records.jsonl` |
| `dbtype` | string | `nucl` or `prot`, chosen explicitly at build time |
| `header_format` | string | Always `gspec/v1` for gspec-built databases |
| `upstream_version` | string | Upstream release label when the source has one |
| `license` | string | Database-content license, present only when the provider declares one (kaptive: `GPL-3.0 (database content)`; card: McMaster non-commercial terms; vfdb: `CC BY-NC 4.0`) |
| `note` | string | Free-text provenance note (kaptive: source file + citation), present only when set |
| `tool` | object | `{name, version}` of the gspec that built the database |
| `makeblastdb_version` | string | BLAST+ version that built the index |
| `minimap2_version` | string | minimap2 version in the build environment (reads/cluster indexing is managed by gseek; no `.mmi` is built in the database directory) |

`records.jsonl` and the manifest are file contracts. They never appear on stdout and are
not registered with `gspec schema` (the stdio/listing documents `dblist`, `dbsetup`, `dboutdated`,
`datadir`, and `dbinfo` are).

### floors.json — per-gene identity floors

An optional sidecar declaring a MINIMUM alignment identity (%) per gene for reads-mode
and contig-mode presence (schema `gspec.floors/1`, introspect with `gspec schema floors`; see
[reads.md](./reads.md#per-gene-identity-floors-gspecfloors1-database-side) for the
screening semantics and the `pic` worked example):

```json
{"schema": "gspec.floors/1", "default": null, "genes": {"pic": 90.0}}
```

| Field | Type | Meaning |
|---|---|---|
| `schema` | string | Always `gspec.floors/1` |
| `default` | number or null | Floor for genes not listed in `genes` (`null` = no floor) |
| `genes` | object | `{gene: minimum identity %}`, values in [0, 100] |

The file's presence IS the flag — no manifest field, no CLI switch. A database without
the sidecar screens byte-identically to before (the floors are a db-driven opt-in, not a
CLI contract change). Both engines read them: reads mode drops sub-floor alignments
before aggregation; contig mode post-filters BLAST hits, so set `--minid` to the lowest
floor in the document and let the floor enforce the higher per-gene threshold.
Built-in via
`db build --floors` (next sections), or drop the file into an existing db directory; it
is validated at screening time too (malformed content fails with `FLOORS_MALFORMED`,
exit 4). The bundled `eco_dec` ships `{"genes": {"pic": 90.0}}` — the SPATE-homolog
false-positive fix.

## Header formats and compatibility

Gene database headers use the native `gspec/v1` format:

- **`gspec/v1`**: `>gspec|db=<v>|gene=<v>|acc=<v>|func=<v> PRODUCT` with
  percent-encoded values, so gene names and products survive BLAST and minimap2 byte for
  byte, spaces and pipes included. `dbcodec.decode_seqid` accepts only this form;
  malformed or non-native ids raise `HEADER_MALFORMED`.
- Legacy abricate `~~~` headers are **not** read. `gspec db build` still accepts plain
  gene ids as input (`>gene description`) and rejects `~~~` ids with
  `HEADER_MALFORMED` (`legacy_tilde_header`).
- A database directory must carry `gspec-manifest.json`; manifest-less directories are
  ignored by discovery, `db list`, `db setup` and screening.

> **Warning:** abricate cannot read gspec-built databases. The `gspec/v1` header format is
> not the `~~~` convention. For an existing abricate pipeline that needs the old output
> quirks, convert the FASTA ids to plain/`gspec|` headers, rebuild with `gspec db build`,
> and screen the native database with `gspec screen --compat abricate`
> ([screen.md](./screen.md#compat-abricate)).

### The `func` vocabulary

Each native provider fills `function` from a fixed vocabulary, and these values flow
through to the TSV `RESISTANCE` column and the JSON `resistance` field:

| Provider(s) | `func` value(s) |
|---|---|
| `ncbi`, `resfinder`, `argannot`, `card` | The source's antibiotic classes |
| `megares` | The MEGARes class field |
| `ecoh` | `H-antigen`, `O-antigen`, or an antigen fallback derived from the allele |
| `vfdb`, `ecoli_vf`, `victors`, `upec_expec_vf` | `virulence` |
| `plasmidfinder` | `replicon` |
| `bacmet2` | `biocide` |

## Bringing your own database

`gspec db build NAME FASTA` turns any FASTA of reference genes into a fully built
gspec-native database — `records.jsonl`, the `sequences` projection with `gspec/v1`
headers, the BLAST index, and the manifest — in one command.
Here is a two-gene synthetic FASTA plus a metadata TSV (fields below), run against a
scratch datadir:

```console
$ gspec db build tinyamr my_genes.fa --datadir ./db --tsv my_meta.tsv
gspec: generated /tmp/opencode/gspec-build-demo/db/tinyamr/sequences
gspec: self-check passed for tinyamr
gspec: BLAST index built (nucl)
{"db":"tinyamr","records":2,"dbtype":"nucl","destination":"/tmp/opencode/gspec-build-demo/db/tinyamr"}
```

stderr carries the per-step progress, stdout the one-line JSON receipt (same fields
as `db fetch`, see the table above). The database screens immediately:

```console
$ gspec screen --datadir ./db --db tinyamr contig.fa
Processing: contig.fa
Found 1 genes in contig.fa
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
contig.fa	contig1	1	240	+	syn_betalac	1-240/240	===============	0/0	100.00	100.00	tinyamr	SYN-0001	synthetic class A beta-lactamase	ampicillin;cephalosporin
```

The `ACCESSION` and `RESISTANCE` values came from the TSV merge; the `PRODUCT` from
the FASTA description. `--dbtype nucl|prot` forces the molecule type; by default the
abricate mol-type heuristic decides from the sequences themselves. Input may be plain,
`.gz`, or `.bz2`.

### Header detection

The header kind is detected per record, so mixed files work (two formats):

| FASTA header | Gene | Accession | Function | Product |
|---|---|---|---|---|
| `>syn_betalac synthetic class A beta-lactamase` | `syn_betalac` | — | — | `synthetic class A beta-lactamase` |
| `>gspec\|db=old\|gene=sul2\|acc=X\|func=streptomycin aminoglycoside` | `sul2` | `X` | `streptomycin` | `aminoglycoside` |

Plain headers without any description text fall back to `--description TEXT`, then
to the gene name. The `db` field of every record is always NAME (the database being
built), and `source_id` keeps the original id token verbatim. Malformed `gspec|`
headers and legacy `~~~` ids fail the build with `HEADER_MALFORMED` (exit 4);
structurally invalid FASTA fails with `INVALID_FASTA` (exit 5).

### Merging metadata from a TSV

`--tsv FILE` adds or overrides accession and function classes per gene. The rules:

- The header row is mandatory and must contain a `gene` column; `accession` and
  `function` are optional per file (absent columns are simply not merged), and extra
  columns are ignored. A missing `gene` column fails with exit 5
  `METADATA_MALFORMED`.
- Rows are keyed by gene: the **first row wins** on duplicates, with a warning on
  stderr (`--quiet` silences it).
- The `function` column is `;`-separated for multiple classes, e.g.
  `ampicillin;cephalosporin`.
- Genes present only in the TSV produce a stderr warning and are skipped — the FASTA
  is the truth for what exists.

The example TSV used above, in full:

```console
$ cat my_meta.tsv
gene	accession	function
syn_betalac	SYN-0001	ampicillin;cephalosporin
```

### Per-gene identity floors (`--floors`)

`--floors FILE` installs a `gspec.floors/1` document as the database's `floors.json`
sidecar — the per-gene minimum alignment identity for reads-mode and contig-mode
presence (see [reads.md](./reads.md#per-gene-identity-floors-gspecfloors1-database-side)). The
document is validated before any artifact is written: every gene in `genes` must exist
in the FASTA (`FLOORS_UNKNOWN_GENE`, exit 4 — a floor for a missing gene is silently
dead safety config), values must lie in [0, 100] and the structure parse
(`FLOORS_MALFORMED`, exit 4). The file is then copied in byte-identical; the file's
presence is the flag (no manifest field changes). Gene builds only — a GBK/GFF cluster
input rejects `--floors` as a usage error.

```console
$ cat my_floors.json
{"schema": "gspec.floors/1", "default": null, "genes": {"syn_betalac": 95.0}}
$ gspec db build tinyamr my_genes.fa --datadir ./db --tsv my_meta.tsv --floors my_floors.json
{"db":"tinyamr","records":2,"dbtype":"nucl","destination":"/tmp/opencode/gspec-build-demo/db/tinyamr"}
$ cat ./db/tinyamr/floors.json
{"schema": "gspec.floors/1", "default": null, "genes": {"syn_betalac": 95.0}}
```

### Per-database screening defaults (`--screen`)

`--screen FILE` installs a `gspec.screen/1` document as the database's `screen.json`
sidecar — the reads/contigs defaults (breadth, identity prefilter, MAPQ, depth,
relative-depth control, contig identity/coverage, merge-fragments). The document is
parsed before any artifact is written (`SCREEN_DEFAULTS_MALFORMED`, exit 4); a relative
control gene must exist in the FASTA (`SCREEN_DEFAULTS_UNKNOWN_GENE`, exit 4). CLI flags
still win per run. See [screen.json](#screenjson).

```console
$ cat my_screen.json
{"schema": "gspec.screen/1",
 "reads": {"min_identity": 80.0, "min_mapq": 20, "min_depth": 5.0,
           "min_relative_depth": 0.10, "relative_to": "lpxA"},
 "contigs": {"minid": 80.0, "mincov": 80.0, "merge_fragments": true}}
$ gspec db build tinyamr my_genes.fa --datadir ./db --screen my_screen.json
$ cat ./db/tinyamr/screen.json
```

### Rebuilding

Like `db fetch`, an existing database is never overwritten silently:

```console
$ gspec db build tinyamr my_genes.fa --datadir ./db
{"schema":"gspec.error/1","code":"DB_ALREADY_EXISTS","message":"won't overwrite existing database tinyamr (use --force)","context":{"db":"tinyamr"}}
$ gspec db build tinyamr my_genes.fa --datadir ./db --tsv my_meta.tsv --force
gspec: generated /tmp/opencode/gspec-build-demo/db/tinyamr/sequences
gspec: self-check passed for tinyamr
gspec: BLAST index built (nucl)
{"db":"tinyamr","records":2,"dbtype":"nucl","destination":"/tmp/opencode/gspec-build-demo/db/tinyamr"}
```

Because `records.jsonl` is the editable truth, editing it and rebuilding regenerates every
downstream artifact. Omitting the input does exactly that — no source FASTA needed:

```console
$ vim ~/.local/share/gspec/db/mypanel/records.jsonl   # curate: rename, merge, drop, fix
$ gspec db build mypanel
gspec: rebuilding mypanel from records.jsonl
gspec: generated .../mypanel/sequences
gspec: self-check passed for mypanel
gspec: BLAST index built (nucl)
{"db":"mypanel","records":4,"dbtype":"nucl","destination":".../mypanel"}
```

The in-place mode re-projects `sequences`, re-runs the self-check, rebuilds the BLAST index,
and re-stamps the manifest — preserving its provenance (`fetched_at`, source URLs, licence,
`typing_schema`, `source`) and carrying the `typing.json`/`floors.json`/`info.json`
sidecars across verbatim. Records are republished **as written**: `records.jsonl` is the
truth, and the build-time duplicate dropper cleans provider input, not a curator's file
(delete the duplicate line to drop it).

Two guard rails keep the two modes from being confused:

- the input-shaping options (`--tsv`, `--dbtype`, `--description`, `--kind`, `--typing`,
  `--floors`) describe a **new** database and are rejected without an input — a usage
  error names the offending flags instead of ignoring them;
- the rebuild is staged, so a malformed record or a typing rule that no longer resolves
  leaves the installed database untouched.

Cluster databases cannot be re-projected this way: their locus FASTA and `features.json`
are generated from a source GBK/GFF (and their typing rules key on resolved gene ids), so
the call fails with `DB_REBUILD_CLUSTER` — rebuild them with `gspec db build NAME FILE`.

### Renaming an installed database

`gspec db rename OLD NEW` re-homes a database under a new name without a re-download:

```console
$ gspec db rename cam cam_vf
gspec: renaming cam -> cam_vf (gene database)
gspec: BLAST index built (nucl)
{"db":"cam_vf","renamed_from":"cam","records":17,"kind":"gene","destination":".../cam_vf"}
```

Gene databases carry the name inside every `records.jsonl` record and every `gspec/v1`
header, so the directory is rebuilt through the standard build pipeline with `db`
re-pointed (records, `sequences`, self-check, BLAST index, manifest). Cluster databases
carry the name only in the manifest — locus headers are bare ids — so their content is
copied verbatim and the manifest re-stamped. Typing/floors/feature sidecars travel along,
and both paths are staged: a failure leaves OLD untouched, and OLD is removed only after
NEW is published (the manifest provenance, including `fetched_at`, is preserved).

Use it when a name predates the [naming convention](#database-naming); it is also the
generic escape hatch for a lab's own naming choices. `--force` replaces an existing
target. Directories without a manifest are not discovered as databases — rebuild old
content with `db build` instead.

### The manual datadir path

`db build` is the route for custom databases. A hand-assembled directory is recognized
only when it carries a valid `gspec-manifest.json` plus a native `gspec/v1` `sequences`
(or `composite.json` for a composite); manifest-less or `~~~`-header directories are not
discovered, and `gspec db setup` indexes only manifest-backed databases. Use
`gspec db build NAME FASTA` (plain or `gspec|` headers), `db fetch` for providers, or the
bundled databases instead of copying raw sequences into the datadir.

### Reads-mode indexing

For reads and cluster screening (see [reads.md](./reads.md)), minimap2 target indexing is
managed by gseek in its own content-addressed cache; no `.mmi` is built in the datadir, and
one left there by an older gspec is never consulted. Persisted indexes in the datadir were
tried and rejected: a default-built `.mmi` overrides the `-x sr` preset's indexing
parameters (minimap2 warns "-k, -w or -H overridden by prebuilt index"), which misassigns
close homologs (CTX-M/SHV allele divergence in the deciding benchmark) and ran slower than
in-memory indexing at current database scale.

A complete `db build` walkthrough with worked examples for both header formats, protein
databases, metadata TSVs, and a troubleshooting table lives in
[Custom databases](./custom-db.md).

## Cluster databases (GBK/GFF)

`gspec db build NAME input.gbk` (or `.gbff`, `.gb`, `.gff`, `.gff3`, each plain or
`.gz`/`.bz2`) builds a different kind of database: one record = one gene locus. The input
kind is detected by suffix (`--kind gene|cluster` must agree or the build is a usage
error); the FASTA gene pipeline of the previous section is untouched.

```console
$ gspec db build mycps cps_loci.gbk --datadir ./db
gspec: generated ./db/mycps/sequences
gspec: self-check passed for mycps
gspec: BLAST index built (nucl)
{"db":"mycps","records":2,"dbtype":"nucl","destination":"./db/mycps"}
```

Parsing (no Biopython): GenBank records become loci (`LOCUS` name = locus id) with their
`CDS` features as genes; the source-feature notes carry the label and type (kaptive
`K locus:`/`K type:` style, with Bakta-style fallbacks to the locus id). GFF3 inputs take
the sequences from an embedded `##FASTA` block or a `<stem>.fa/.fna/.fasta` sidecar.
Compound `join()` CDS locations are rejected with a typed error — split the record or use
simple CDS annotations.

The artifacts differ from a gene database: `sequences` holds one bare-locus-id record per
locus (plain headers — abricate cannot read these), `features.json` is the
`gspec.features/1` feature table (introspect with `gspec schema features`), the manifest
declares `kind: cluster`, and there is no `records.jsonl`. Screening dispatches to the
minimap2 cluster engine ([screen.md](./screen.md#cluster-databases-kind-cluster)).

Cluster screening takes **assembly FASTA only**: `--r1/--r2` and `--aligner minimap2` are
rejected for a cluster database, and FASTQ must be assembled first. The reads-mode
gene-presence path remains available for gene databases. Rationale and thresholds:
[screen.md](./screen.md#cluster-input).

Cluster builds do not write a minimap2 target index into the database directory; gseek
indexes the locus FASTA in its own content-addressed cache when needed.

### typing.json — declarative phenotype scoring

`--typing FILE` installs a validated `gspec.typing/2` or `gspec.typing/3` document into
the database as `typing.json`; screening then annotates every best call with a phenotype
and an explainable score breakdown (the PHENOTYPE TSV column and `phenotype_detail` in
gspec.cluster/1 —
[outputs.md](./outputs.md#gspeccluster1-cluster-database-screening)). Legacy
`gspec.typing/1` flat documents are rejected with `TYPING_MALFORMED`. A minimal
`weighted_genes` example:

```json
{
  "schema": "gspec.typing/2",
  "schemes": [
    {
      "name": "default",
      "rules": [
        {
          "model": "weighted_genes",
          "phenotype": "K1",
          "weights": {"wzx": 1.0, "wzy": 3.0},
          "negative": {"rfaD": -1.0},
          "identity_floor": 95.0,
          "require_any": ["wzx", "wzy"]
        }
      ],
      "cutoff": 0.9,
      "ambiguity_margin": 0.05,
      "fallback": "unknown"
    }
  ]
}
```

Three rule kinds exist — `weighted_genes` (gene presence with an identity floor, negative
markers, and an any-of gate), `cluster_match` (weighted locus coverage/identity/key-genes
components with per-component floors), and `learned_linear` (a trained sigmoid over named
features `gene:<id>:<cov|ident|present>` / `cluster:<locus>:<coverage|identity>`) — plus
the document-level `cutoff`, `ambiguity_margin`, and `fallback` the decision layer applies.
The full schema prints with `gspec schema typing`. Validation is strict at build time: a
malformed document fails with `TYPING_MALFORMED`, and a rule referencing a gene or locus
the input does not carry fails with `TYPING_UNKNOWN_GENE` before any artifact is written
(the same check reruns at screen time, so hand-edited databases cannot smuggle dead
references).

Each document carries NAMED schemes (`schemes: [{"name": "pathotype", "rules": [...],
"cutoff": ..., "ambiguity_margin": ..., "fallback": ...}]`, names `[a-z0-9_]` and
unique); `gspec.typing/3` adds the optional k-mer/resolved-set extensions. `--typing`
also works on GENE (FASTA) builds; gene references are checked against the FASTA
records. A typed gene db screens exactly like an untyped one (pure gene detection); its
designations come from the two-stage pipeline — `gspec screen -o result.json` writes the
report (`.json` or unknown suffixes write JSON; `-o result.tsv` selects a table), and
`gspec typing result.json` renders one call per scheme as
`gspec.typing_result/1` ([typing.md](./typing.md#the-two-stage-designation-workflow)).

Stage-2 primitives (all optional and additive; full detail in `gspec schema typing`)
add six rule/scheme primitives (all optional and additive; full
detail in `gspec schema typing`): the `exact_set` rule (Doumith/Shigella-style marker
tables — score 1.0 iff every `requires` gene is present AND every `excludes` gene is
absent, floors defaulting to 90/90; a 1.0 tie involving a satisfied exact_set resolves
by declaration order instead of the ambiguity margin), an optional `coverage_floor` on
`weighted_genes`/`exact_set`, scheme-level `control_gene` (prs/ipaH-style gate: when
absent the whole scheme outputs its fallback with a "control gene absent" note),
`unique_group` + `mixed_phenotype` (when more than one gene of a group is present, the
scheme calls the mixed phenotype with the pair in `ambiguous`), `compose` schemes
(`"{o_group}:{k_group}"` rendered from sibling schemes' calls — fallback strings flow
through, an ambiguous ingredient yields a null composition carrying that ingredient's
variants; `compose_source: "winner_locus"` renders winning locus ids instead, for a
molecular-serotype column), and rule-level `notes` surfaced verbatim on winning calls.

Six researched designation schemes — the complete Doumith Listeria table, ShigaTyper-semantics
Shigella/EIEC, the meningotype serogroup panel with allele probes, the Vibrio parahaemolyticus
O/K Kaptive pattern, V. cholerae O1/O139 + Ogawa/Inaba, and a documented DEC placeholder — are
encoded as validated example documents (synthetic marker fixtures, self-checked by the test
suite) and walked through in [Typing schemes](./typing.md).

Tuning a typing document against labeled assemblies is what
`scripts/cluster_calibration.py` is for (developer tool): it screens every labeled sample,
prints the per-expected-phenotype score distribution, the called×expected agreement
matrix, and the divergence list — the loop a future `learned_linear` training flow will
consume:

```console
$ python scripts/cluster_calibration.py mycps --datadir ./db labels.tsv
```

### screen.json — per-database screening defaults {#screenjson}

Sequence length, allele diversity, and a control gene change what a good hit
means: a 62 bp amplicon needs a higher identity floor than an 857 bp one, and
a panel with `lpxA` can gate presence on relative depth. A database may ship a
`screen.json` sidecar (schema `gspec.screen/1`) declaring its own defaults:

```json
{
  "schema": "gspec.screen/1",
  "reads": {
    "min_breadth": 90.0,
    "min_identity": 80.0,
    "min_mapq": 20,
    "min_depth": 5.0,
    "min_relative_depth": 0.10,
    "relative_to": "lpxA"
  },
  "contigs": {
    "minid": 80.0,
    "mincov": 80.0,
    "merge_fragments": true
  }
}
```

Precedence: **CLI flag > `screen.json` > global CLI default**. Only options the
user did not pass are filled from the sidecar, so `gspec screen -d cje_cps ...`
works with no flags while `--min-mapq 30` still wins for one run.

Install it with `gspec db build NAME INPUT --screen FILE` or drop `screen.json`
into an installed database directory (then `gspec db build NAME` re-projects
the gene database and carries the sidecar verbatim). `gspec schema screen`
prints the JSON Schema.

The bundled `cje_cps` panel ships one: MAPQ 20, 10% `lpxA` relative-depth,
depth 5, and contig `--merge-fragments`. Per-gene identity remains in
`floors.json` (default 90%, `lpxA`/`HS12` 80% in the curated panel).

Upgrading an existing `cje_cps` directory: the wheel's bundle is only
materialized when the database is absent, so an already-installed copy keeps
its old records/sidecars. Copy the new `records.jsonl`/`floors.json`/
`screen.json` into the directory and run `gspec db build cje_cps`, or remove
the directory and let the next screen re-materialize the bundle.
