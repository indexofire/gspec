"""Kaptive A. baumannii O+K merged provider (cluster kind, download-on-fetch).

One gspec database for the two Kaptive A. baumannii surfaces: the OC
(oligosaccharide cluster) and K capsule locus GenBank files from the same
curated repository are downloaded and built into one kind-cluster database.
At fetch time the provider uses the Kaptive source-note locus names as ids,
drops ``Extra genes:`` fragments, and generates the two-scheme ``typing.json``
(``oc_group`` / ``k_group`` plus ``serotype`` / ``molecular_serotype`` compose
schemes) and a Kaptive-style ``cluster.json`` profile, so one
``gspec screen --db aba_ok`` renders ``gspec.cluster/2`` with independent OC
and K calls and evidence. The database content is GPL-3.0, so nothing is
bundled with gspec (MIT). Cite Kaptive when you use results.
"""

from collections.abc import Sequence
from pathlib import Path

from gspec.cluster.gbfeatures import LocusSequence
from gspec.db.info_models import DbGuidance, DbReference
from gspec.providers.cluster_common import ClusterProvider
from gspec.providers.kaptive_merged import (
    KaptiveFamily,
    build_kaptive_typing,
    rename_loci_to_labels,
    write_kaptive_profile,
)
from gspec.typing.models import TypingDocument

NAME = "aba_ok"

_REPO = "johannajkenyon/Abaumannii_surface_polysaccharide_loci"

_FAMILIES = (
    KaptiveFamily("oc_group", "OC", "OUT"),
    KaptiveFamily("k_group", "KL", "KUT"),
)


def _build_typing(loci: Sequence[LocusSequence]) -> TypingDocument:
    return build_kaptive_typing(loci, _FAMILIES)


def _finalize(_workdir: Path, build_dir: Path) -> None:
    write_kaptive_profile(build_dir)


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
    transform_loci=rename_loci_to_labels,
    typing_builder=_build_typing,
    finalize=_finalize,
    license="GPL-3.0 (database content)",
    note=(
        f"{_REPO} Acinetobacter_baumannii_OC.gbk + Acinetobacter_baumannii_K.gbk"
        " (Kaptive v3 A. baumannii OC + K GenBank files merged into one cluster database);"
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
            "One screen covers both locus sets: the fetched database carries generated"
            " OC and K typing schemes and renders gspec.cluster/2 with leading"
            " `serotype` (phenotype pair) and `molecular_serotype` (winning locus pair)"
            " compose columns, independent `oc_group` / `k_group` calls and evidence,"
            " and Typeable/Untypeable confidence (Kaptive's `Best match type` /"
            " `Best match locus` semantics).",
            "Locus ids are the Kaptive locus names from the source OC/K locus notes;"
            " upstream `Extra genes:` records are gene fragments and are not treated"
            " as candidate loci.",
            "Kaptive-style locus matching is not agglutination: a locus call names the"
            " biosynthetic locus, while phase variation or mutations inside it can change"
            " the expressed antigen without changing the locus type.",
            "Novel or recombinant loci below the 95/95 floors fall back to the untypeable"
            " call rather than being forced to the nearest type.",
        ),
    ),
)
