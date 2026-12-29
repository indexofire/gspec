"""Kaptive K. pneumoniae species complex O+K merged provider (cluster kind,
download-on-fetch).

Merges the two Kaptive v3 KpSC locus GenBank files — the O locus
(``kpsc_o``) and the K locus (``kpsc_k``) — from
``klebgenomics/KpSC_surface_antigen_loci`` into one kind-cluster database.
A single ``gspec screen --db kpn_ok`` reports every covered O/K locus in
the JSON ``loci`` array (the TSV's ``BEST_LOCUS`` is the overall best-ranked
locus). The database content is GPL-3.0, so nothing is bundled with gspec
(MIT). Cite Kaptive when you use results.
"""

from gspec.db.info_models import DbGuidance, DbReference
from gspec.providers.cluster_common import ClusterProvider

NAME = "kpn_ok"

_REPO = "klebgenomics/KpSC_surface_antigen_loci"

PROVIDER = ClusterProvider(
    name=NAME,
    description="K. pneumoniae species complex O and K loci (Kaptive merged)",
    vendor="Kaptive (klebgenomics)",
    source_urls=(
        "https://raw.githubusercontent.com/klebgenomics/"
        "KpSC_surface_antigen_loci/main/"
        "Klebsiella_pneumoniae_Species_Complex_O.gbk",
        "https://raw.githubusercontent.com/klebgenomics/"
        "KpSC_surface_antigen_loci/main/"
        "Klebsiella_pneumoniae_Species_Complex_K.gbk",
    ),
    license="GPL-3.0 (database content)",
    note=(
        f"{_REPO} Klebsiella_pneumoniae_Species_Complex_O.gbk +"
        " Klebsiella_pneumoniae_Species_Complex_K.gbk (Kaptive v3 keywords"
        " kpsc_o + kpsc_k merged into one cluster database);"
        " cite Wyres et al., J Clin Microbiol 2020 (Kaptive)"
    ),
    guidance=DbGuidance(
        references=(
            DbReference(
                citation=(
                    "Lam MMC, Wick RR, Judd LM, Holt KE, Wyres KL. Kaptive 2.0: updated"
                    " capsule and lipopolysaccharide locus typing for the Klebsiella"
                    " pneumoniae species complex. Microb Genom 2022;8(3):000800."
                ),
                doi="10.1099/mgen.0.000800",
            ),
            DbReference(
                citation=_REPO,
                url=f"https://github.com/{_REPO}",
                note="The O and K GenBank files actually fetched (concatenated in"
                " source_urls order).",
            ),
        ),
        caveats=(
            "One screen covers both locus sets: the JSON `loci` array lists every covered"
            " O/K locus, while the TSV `BEST_LOCUS` reports only the overall best-ranked"
            " locus (use --format json when both O and K calls are needed).",
            "Upstream GenBank files carry duplicate gene names within single loci"
            " (paralogous wzy/wza/wzb/wzc, repeated manC/gnd, generic"
            " 'hypothetical'); gspec auto-deduplicates them with an @start suffix"
            " (e.g. wzy@1234) at build time — the original names remain searchable"
            " as prefixes. The O file also reuses accession LT174602 for two different"
            " loci; the second builds as LT174602_2.",
            "K locus types describe the capsule locus, and Kaptive deliberately merges"
            " some serotypes that share locus content; O locus types (lipopolysaccharide)"
            " are independent of K types — a complete serotype needs both.",
            "Hypervirulence is not implied by a K type, even for K1/K2: capsular serotype"
            " and virulence plasmid carriage are separate questions.",
            "Recombination between O loci is common in K. pneumoniae, so a partial or"
            " novel locus can score ambiguously rather than falling back cleanly.",
        ),
    ),
)
