"""Kaptive K. oxytoca species complex O+K merged provider (cluster kind,
download-on-fetch).

Merges the two Kaptive v3 KoSC locus GenBank files — the O locus and the K
locus — from ``klebgenomics/KoSC-surface-antigen-loci`` into one kind-cluster
database. At fetch time the provider uses the Kaptive source-note locus names
as ids, drops ``Extra genes:`` fragments, and generates the two-scheme
``typing.json`` (``o_group`` / ``k_group`` plus ``serotype`` /
``molecular_serotype`` compose schemes) and a Kaptive-style ``cluster.json``
profile, so one ``gspec screen --db kox_ok`` renders ``gspec.cluster/2`` with
independent O and K calls and evidence. The database content is GPL-3.0, so
nothing is bundled with gspec (MIT). Cite Kaptive when you use results.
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

NAME = "kox_ok"

_REPO = "klebgenomics/KoSC-surface-antigen-loci"

_FAMILIES = (
    KaptiveFamily("o_group", "OL", "OUT"),
    KaptiveFamily("k_group", "KL", "KUT"),
)


def _build_typing(loci: Sequence[LocusSequence]) -> TypingDocument:
    return build_kaptive_typing(loci, _FAMILIES)


def _finalize(_workdir: Path, build_dir: Path) -> None:
    write_kaptive_profile(build_dir)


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
    transform_loci=rename_loci_to_labels,
    typing_builder=_build_typing,
    finalize=_finalize,
    license="GPL-3.0 (database content)",
    note=(
        f"{_REPO} Klebsiella_oxytoca_Species_Complex_O_locus_database.gbk +"
        " Klebsiella_oxytoca_Species_Complex_K_locus_database.gbk (Kaptive v3"
        " KoSC O + K GenBank files merged into one cluster database);"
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
            "One screen covers both locus sets: the fetched database carries generated"
            " O and K typing schemes and renders gspec.cluster/2 with leading"
            " `serotype` (phenotype pair) and `molecular_serotype` (winning locus pair)"
            " compose columns, independent `o_group` / `k_group` calls and evidence,"
            " and Typeable/Untypeable confidence (Kaptive's `Best match type` /"
            " `Best match locus` semantics).",
            "Upstream GenBank files carry duplicate gene names within single loci"
            " (paralogous wzy/wza/wzb/wzc, repeated manC/gnd, generic"
            " 'hypothetical'); gspec auto-deduplicates them with an @start suffix"
            " (e.g. wzy@1234) at build time — the original names remain searchable"
            " as prefixes. Upstream `Extra genes:` records are gene fragments and are"
            " not treated as candidate loci.",
            "The panel covers the K. oxytoca species complex specifically; screening other"
            " Klebsiella species against it produces misleading best-locus calls.",
            "Locus calls are not serotype calls until calibrated against antisera for the"
            " same population.",
        ),
    ),
)
