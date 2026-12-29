"""Kaptive A. baumannii O+K merged provider (cluster kind, download-on-fetch).

One gspec database for the two Kaptive A. baumannii surfaces: the OC
(oligosaccharide cluster, Kaptive keyword ``ab_o``) and K capsule locus
(keyword ``ab_k``) GenBank files from the same curated repository are
downloaded and built into one kind-cluster database. A single
``gspec screen --db aba_ok`` reports every covered locus in the JSON
``loci`` array (the TSV's ``BEST_LOCUS`` is the overall best-ranked locus).
The database content is GPL-3.0, so nothing is bundled with gspec (MIT).
Cite Kaptive when you use results.
"""

from gspec.db.info_models import DbGuidance, DbReference
from gspec.providers.cluster_common import ClusterProvider

NAME = "aba_ok"

_REPO = "johannajkenyon/Abaumannii_surface_polysaccharide_loci"

PROVIDER = ClusterProvider(
    name=NAME,
    description="A. baumannii O and K loci (Kaptive merged)",
    vendor="Kaptive (Kenyon lab)",
    source_urls=(
        "https://raw.githubusercontent.com/johannajkenyon/"
        "Abaumannii_surface_polysaccharide_loci/main/Acinetobacter_baumannii_OC.gbk",
        "https://raw.githubusercontent.com/johannajkenyon/"
        "Abaumannii_surface_polysaccharide_loci/main/Acinetobacter_baumannii_K.gbk",
    ),
    license="GPL-3.0 (database content)",
    note=(
        f"{_REPO} Acinetobacter_baumannii_OC.gbk + Acinetobacter_baumannii_K.gbk"
        " (Kaptive v3 keywords ab_o + ab_k merged into one cluster database);"
        " cite Wyres et al., J Clin Microbiol 2020 (Kaptive)"
    ),
    guidance=DbGuidance(
        references=(
            DbReference(
                citation=(
                    "Cahill SM, Hall RM, Kenyon JJ. An update to the database for"
                    " Acinetobacter baumannii capsular polysaccharide locus typing extends"
                    " the extensive and diverse repertoire of genes found at and outside the"
                    " K locus. Microb Genom 2022;8(10)."
                ),
                doi="10.1099/mgen.0.000878",
                note="The A. baumannii surface-polysaccharide locus database this provider"
                " tracks (Kenyon lab), including the OC locus set.",
            ),
            DbReference(
                citation=_REPO,
                url=f"https://github.com/{_REPO}",
                note="The OC and K GenBank files actually fetched (concatenated in"
                " source_urls order).",
            ),
        ),
        caveats=(
            "One screen covers both locus sets: the JSON `loci` array lists every covered"
            " OC/K locus, while the TSV `BEST_LOCUS` reports only the overall best-ranked"
            " locus (use --format json when both O and K calls are needed).",
            "Kaptive-style locus matching is not agglutination: a locus call names the"
            " biosynthetic locus, while phase variation or mutations inside it can change"
            " the expressed antigen without changing the locus type.",
            "Novel or recombinant loci below the 95/95 floors fall back to the untypeable"
            " call rather than being forced to the nearest type.",
        ),
    ),
)
