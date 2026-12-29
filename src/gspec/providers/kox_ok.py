"""Kaptive K. oxytoca species complex O+K merged provider (cluster kind,
download-on-fetch).

Merges the two Kaptive v3 KoSC locus GenBank files — the O locus
(``kosc_o``) and the K locus (``kosc_k``) — from
``klebgenomics/KoSC-surface-antigen-loci`` into one kind-cluster database.
A single ``gspec screen --db kox_ok`` reports every covered O/K locus in
the JSON ``loci`` array (the TSV's ``BEST_LOCUS`` is the overall best-ranked
locus). The database content is GPL-3.0, so nothing is bundled with gspec
(MIT). Cite Kaptive when you use results.
"""

from gspec.db.info_models import DbGuidance, DbReference
from gspec.providers.cluster_common import ClusterProvider

NAME = "kox_ok"

_REPO = "klebgenomics/KoSC-surface-antigen-loci"

PROVIDER = ClusterProvider(
    name=NAME,
    description="K. oxytoca species complex O and K loci (Kaptive merged)",
    vendor="Kaptive (klebgenomics)",
    source_urls=(
        "https://raw.githubusercontent.com/klebgenomics/"
        "KoSC-surface-antigen-loci/main/"
        "Klebsiella_oxytoca_Species_Complex_O_locus_database.gbk",
        "https://raw.githubusercontent.com/klebgenomics/"
        "KoSC-surface-antigen-loci/main/"
        "Klebsiella_oxytoca_Species_Complex_K_locus_database.gbk",
    ),
    license="GPL-3.0 (database content)",
    note=(
        f"{_REPO} Klebsiella_oxytoca_Species_Complex_O_locus_database.gbk +"
        " Klebsiella_oxytoca_Species_Complex_K_locus_database.gbk (Kaptive v3"
        " keywords kosc_o + kosc_k merged into one cluster database);"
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
                note="The method and database scheme; the K. oxytoca complex loci ship"
                " with the Kaptive v3 database set.",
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
            " as prefixes.",
            "The panel covers the K. oxytoca species complex specifically; screening other"
            " Klebsiella species against it produces misleading best-locus calls.",
            "Locus calls are not serotype calls until calibrated against antisera for the"
            " same population.",
        ),
    ),
)
