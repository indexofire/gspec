"""BacMet2 provider (experimentally confirmed, PROTEIN) — transform only.

Upstream ``get_bacmet2`` (abricate-get_db 1.4.0) downloads
``BacMet2_EXP_database.fasta`` — a protein file, hence the set's one
``dbtype="prot"`` provider (screening uses blastx). Headers look like::

    >BAC0098|ctpC|sp|P0A502|CTPC_MYCTU Probable manganese/zinc-exporting

The id token splits on ``|``: ``bac_id|gene|db|uniprot`` plus an optional
5th field (the UniProt entry name) that upstream ignores. Upstream
recombines ``gene-bac_id`` as the gene name and ``db:uniprot`` as the
accession; product falls back to the gene when the description is empty
(save_fasta's ``DESC || ID``). Function is the locked ``biocide`` constant:
BacMet covers biocides + metals but the 4-field id carries no class, so
``biocide`` is the user-approved approximation (Wave F2c).
"""

from collections.abc import Iterable
from pathlib import Path

from gspec.db.info_models import DbGuidance, DbReference
from gspec.fasta import iter_fasta
from gspec.providers.common import Provider
from gspec.records import Record

_NAME = "bacmet2"
_FUNCTION = ("biocide",)  # locked gspec/v1 func vocabulary (Wave F2c)


def transform(workdir: Path) -> Iterable[Record]:
    """Yield Records from ``workdir/BacMet2_EXP_database.fasta``.

    A record whose id has fewer than 4 pipe-separated fields is skipped
    (upstream perl would emit undef-indexed garbage). Sequence arrives raw
    — fetch_provider X-normalizes it for the prot dbtype.
    """
    source = workdir / "BacMet2_EXP_database.fasta"
    if not source.is_file():
        source = workdir / "BacMet_EXP_database.fasta"  # official mirror basename
    for fasta in iter_fasta(source):
        parts = fasta.id.split("|")
        if len(parts) < 4:
            continue
        gene = f"{parts[1]}-{parts[0]}"
        yield Record(
            db=_NAME,
            gene=gene,
            sequence=fasta.sequence,
            accession=f"{parts[2]}:{parts[3]}",
            function=_FUNCTION,
            product=fasta.description or gene,
            source_id=fasta.id,
        )


PROVIDER = Provider(
    name=_NAME,
    description="BacMet2 experimentally confirmed biocide/resistance genes (protein)",
    vendor="University of Gothenburg",
    source_urls=("http://bacmet.biomedicine.gu.se/download/BacMet2_EXP_database.fasta",),
    dbtype="prot",
    transform=transform,
    fallback_urls=(
        "https://raw.githubusercontent.com/ZhihaoXie/BacMet/master/"
        "BacMet2_EXP/BacMet_EXP_database.fasta",
    ),
    note=(
        "BacMet2 experimentally confirmed database v2 (753 protein sequences, "
        "2018-03-11); official host bacmet.biomedicine.gu.se is tried first, with "
        "the ZhihaoXie/BacMet GitHub snapshot as fallback"
    ),
    guidance=DbGuidance(
        references=(
            DbReference(
                citation=(
                    "Pal C, Bengtsson-Palme J, Rensing C, Kristiansson E, Larsson DGJ."
                    " BacMet: antibacterial biocide and metal resistance genes database."
                    " Nucleic Acids Res 2014;42:D737-43."
                ),
                doi="10.1093/nar/gkt1252",
                note="BacMet v1 paper; this snapshot carries the v2 curation (experimentally"
                " confirmed biocide/metal resistance genes).",
            ),
        ),
        caveats=(
            "This is a PROTEIN database: gspec runs blastx and applies --minid to the"
            " protein hits by default; only --compat abricate restores the legacy"
            " abricate quirk of ignoring --minid on protein databases.",
            "Biocide/metal resistance is not antibiotic resistance. Cross-resistance exists"
            " (efflux pumps) but a BacMet hit is not an AMR call.",
        ),
    ),
)
