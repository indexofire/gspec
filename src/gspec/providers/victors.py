"""Victors provider (virulence factors, nucleotide) — transform only.

Upstream ``get_victors`` (abricate-get_db 1.4.0) cross-references two
phidias.us downloads, both served under ``.php`` URLs:

- ``gen_downloads.php`` — nucleotide CDS content (.ffn), ids like
  ``gi|115534241:2616-3152`` carrying the source GI and coordinates;
- ``gen_downloads_protein.php`` — protein content (.faa), headers like
  ``>gi|115534244|ref|YP_783826.1| hypothetical protein pCJ01p4
  [Campylobacter jejuni]``.

Protein headers are keyed by gi; each .ffn record looks its gi up in that
map for accession and product, falling back to ``gi|<gi>:<start>-<stop>``
and ``hypothetical protein``. The gene stays the ORIGINAL .ffn id —
upstream never renames it here.

Perl quirks (phase 7 notepad): upstream's ``.`` in both regexes matches
the literal ``|`` (escaped here); a protein header failing the regex is
skipped (``next unless``); an .ffn id failing its regex would reuse the
PREVIOUS match's stale capture variables — such records are skipped, the
same policy as the vfdb provider. Upstream's product line
(``$s->{DESC} =~ ... || 'hypothetical protein'``) is a void-context match
whose result is discarded; the notepad-locked digest semantics (map
product or ``hypothetical protein``) are implemented instead.

Fallback: when the primary phidias.us downloads fail (the official host is
currently offline), fetch tries the maintained protein database snapshot in
the upstream abricate repository (``victors~~~GENE~~~ACCESSION~~~ product``
headers, CC BY 4.0). The fallback is a protein database (``dbtype="prot"``)
and screens through blastx. The official URLs remain the primary source.
"""

import re
from collections.abc import Iterable
from pathlib import Path

from gspec.db.info_models import DbGuidance, DbReference
from gspec.fasta import iter_fasta
from gspec.providers.common import Provider
from gspec.records import Record

_NAME = "victors"
_FFN_NAME = "gen_downloads.php"  # nucleotide CDS content
_FAA_NAME = "gen_downloads_protein.php"  # protein content
_HYPOTHETICAL = "hypothetical protein"
_FUNCTION = ("virulence",)  # locked gspec/v1 func vocabulary (Wave F2c)
_FALLBACK_NAME = "sequences"  # abricate's built VICTORS protein FASTA basename
_FALLBACK_URL = "https://raw.githubusercontent.com/tseemann/abricate/master/db/victors/sequences"

# Upstream m"^>gi.(\d+).ref.([^|]+). ([^[]+)" — its dots matched the pipes.
# \s+ eats the id/product separator; the product runs to end of line.
_FAA_HEADER = re.compile(r">gi\|(\d+)\|ref\|([^|]+)\|\s+(.+)")
# Upstream m/gi.(\d+):(\d+)-(\d+)/ searched against the .ffn record id.
_FFN_ID = re.compile(r"gi\|(\d+):(\d+)-(\d+)")


def _read_protein_map(path: Path) -> dict[str, tuple[str, str]]:
    """gi -> (accession, product) from .faa header lines.

    Headers failing the pattern are skipped (upstream ``next unless``);
    the product stops at the first `` [`` strain bracket (upstream
    ``([^[]+)``). A later duplicate gi overwrites an earlier one, exactly
    like upstream's hash assignment.
    """
    gi_map: dict[str, tuple[str, str]] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            header = _FAA_HEADER.match(line)
            if header is None:
                continue
            gi, accession, product = (
                header.group(1),
                header.group(2),
                header.group(3).split(" [", 1)[0],
            )
            gi_map[gi] = (accession, product)
    return gi_map


def transform(workdir: Path) -> Iterable[Record]:
    """Yield Records from the two phidias.us downloads in ``workdir``.

    Each .ffn record keeps its ORIGINAL id as the gene; the gi carved out
    of that id looks accession/product up in the protein map, falling back
    to ``gi|<gi>:<start>-<stop>`` / ``hypothetical protein`` for an unknown
    gi. Records whose id carries no gi coordinates are skipped (upstream
    would build them from the previous match's stale captures).
    """
    gi_map = _read_protein_map(workdir / _FAA_NAME)
    for fasta in iter_fasta(workdir / _FFN_NAME):
        coords = _FFN_ID.search(fasta.id)
        if coords is None:
            continue
        gi = coords.group(1)
        fallback = f"gi|{gi}:{coords.group(2)}-{coords.group(3)}"
        accession, product = gi_map.get(gi, (fallback, _HYPOTHETICAL))
        yield Record(
            db=_NAME,
            gene=fasta.id,
            sequence=fasta.sequence,
            accession=accession,
            function=_FUNCTION,
            product=product,
            source_id=gi,
        )


def transform_protein(workdir: Path) -> Iterable[Record]:
    """Yield Records from the fallback abricate protein snapshot.

    Headers look like ``>victors~~~AAA21529.1~~~AAA21529.1~~~ product [...]``:
    fields between ``~~~`` carry gene and accession, the description is the
    product (gene fallback when empty), and the sequence is a protein. Records
    without the ``victors~~~`` header are skipped.
    """
    for fasta in iter_fasta(workdir / _FALLBACK_NAME):
        fields = fasta.id.split("~~~")
        if len(fields) < 3 or fields[0] != _NAME or not fields[1] or not fields[2]:
            continue
        gene, accession = fields[1], fields[2]
        yield Record(
            db=_NAME,
            gene=gene,
            sequence=fasta.sequence,
            accession=accession,
            function=_FUNCTION,
            product=fasta.description or gene,
            source_id=gene,
        )


PROVIDER = Provider(
    name=_NAME,
    description="Victors virulence factors",
    vendor="University of Chicago",
    source_urls=(
        "https://phidias.us/victors/downloads/gen_downloads.php",
        "https://phidias.us/victors/downloads/gen_downloads_protein.php",
    ),
    dbtype="nucl",
    transform=transform,
    fallback_urls=(_FALLBACK_URL,),
    fallback_transform=transform_protein,
    fallback_dbtype="prot",
    license="CC BY 4.0",
    note=(
        "VICTORS (CC BY 4.0); official phidias.us nucleotide downloads are tried"
        " first, with abricate's protein snapshot as fallback"
    ),
    guidance=DbGuidance(
        references=(
            DbReference(
                citation=(
                    "Sayers S, Li L, Ong E, et al. Victors: a web-based knowledge base of"
                    " virulence factors in human and animal pathogens."
                    " Nucleic Acids Res 2019;47(D1):D693-D700."
                ),
                doi="10.1093/nar/gky999",
                url="https://phidias.us/victors/",
                note="The provider's upstream catalogue; the official nucleotide"
                " endpoints are tried first, with abricate's protein snapshot as"
                " fallback when offline.",
            ),
        ),
        caveats=(
            "VICTORS records are virulence factor homologs across human and animal"
            " pathogens; the same gene name may appear for several species, so interpret"
            " hits together with species identification.",
            "The official phidias.us download is nucleotide (dbtype nucl, blastn). If"
            " that host is unavailable, the GitHub protein fallback builds dbtype prot"
            "(blastx, applying --minid by default; --compat abricate restores the legacy"
            " protein-minid ignore).",
            "Curated virulence-factor databases lag the literature: absence of a hit is"
            " weak evidence for absence of the trait.",
        ),
    ),
)
