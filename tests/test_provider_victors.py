"""Tests for the victors provider (Wave B4) — transform only, offline.

Fixtures under tests/data/providers/victors mirror the two phidias.us
downloads (.php URL basenames carrying .ffn/.faa content) plus the abricate
protein fallback downloaded as ``sequences``. No network, no fetch_provider,
no build — the B0 pipeline is already covered by test_providers_common.py.
"""

from pathlib import Path

from gspec.providers.victors import PROVIDER, transform, transform_protein
from gspec.records import Record

DATA = Path(__file__).parent / "data" / "providers" / "victors"

SEQ_MAP_BRACKET = "ACGTTGCA" * 7 + "ACGT"  # 60 bp, minimap2-indexable
SEQ_MAP_CLEAN = "GATCCGTA" * 7 + "GATC"
SEQ_FALLBACK = "TTACGGCA" * 7 + "TTAC"

# gi 115534244: map hit, .faa product carries a strain bracket.
EXPECTED_BRACKET = Record(
    db="victors",
    gene="gi|115534244:5211-5733",
    sequence=SEQ_MAP_BRACKET,
    accession="YP_783826.1",
    function=("virulence",),
    product="hypothetical protein pCJ01p4",
    source_id="115534244",
)
# gi 115534245: map hit, clean .faa product without a bracket.
EXPECTED_CLEAN = Record(
    db="victors",
    gene="gi|115534245:5734-6255",
    sequence=SEQ_MAP_CLEAN,
    accession="YP_783827.1",
    function=("virulence",),
    product="conjugal transfer protein TraG",
    source_id="115534245",
)
# gi 115534241: absent from the .faa -> coordinates fallback.
EXPECTED_FALLBACK = Record(
    db="victors",
    gene="gi|115534241:2616-3152",
    sequence=SEQ_FALLBACK,
    accession="gi|115534241:2616-3152",
    function=("virulence",),
    product="hypothetical protein",
    source_id="115534241",
)


def test_provider_metadata_matches_spec() -> None:
    """Given the victors PROVIDER, When inspected, Then name, description,
    both source URLs in download order, and dbtype match the Wave B4 spec
    (frozen B0 contract)."""
    assert PROVIDER.name == "victors"
    assert PROVIDER.description == "Victors virulence factors"
    assert PROVIDER.source_urls == (
        "https://phidias.us/victors/downloads/gen_downloads.php",
        "https://phidias.us/victors/downloads/gen_downloads_protein.php",
    )
    assert PROVIDER.dbtype == "nucl"
    assert PROVIDER.fallback_urls == (
        "https://raw.githubusercontent.com/tseemann/abricate/master/db/victors/sequences",
    )
    assert PROVIDER.fallback_dbtype == "prot"
    assert PROVIDER.fallback_transform is transform_protein
    assert PROVIDER.license == "CC BY 4.0"


def test_transform_yields_exact_records() -> None:
    """Given the fixture downloads (3 protein headers, 3 CDS records, one
    protein-only gi), When transformed, Then exactly the three expected
    Records come out, in .ffn order, all with db victors."""
    assert tuple(transform(DATA)) == (
        EXPECTED_BRACKET,
        EXPECTED_CLEAN,
        EXPECTED_FALLBACK,
    )


def test_transform_maps_faa_accession_and_product() -> None:
    """Given an .ffn record whose gi has a clean .faa header, When
    transformed, Then both accession and product come from the .faa map."""
    by_source = {record.source_id: record for record in transform(DATA)}
    assert by_source["115534245"].accession == "YP_783827.1"
    assert by_source["115534245"].product == "conjugal transfer protein TraG"


def test_transform_truncates_product_at_strain_bracket() -> None:
    """Given a .faa header whose product ends in a `` [strain]`` bracket,
    When transformed, Then the product stops before the bracket (upstream
    ``([^[]+)`` semantics)."""
    by_source = {record.source_id: record for record in transform(DATA)}
    assert by_source["115534244"].product == "hypothetical protein pCJ01p4"


def test_transform_falls_back_when_gi_missing_from_faa() -> None:
    """Given an .ffn record whose gi has NO .faa header, When transformed,
    Then accession falls back to the gi|N:start-stop form and product to
    'hypothetical protein'."""
    fallback = {record.source_id: record for record in transform(DATA)}["115534241"]
    assert fallback.accession == "gi|115534241:2616-3152"
    assert fallback.product == "hypothetical protein"


def test_transform_skips_records_without_gi_coordinates(tmp_path: Path) -> None:
    """Given an .ffn holding a record whose id carries no gi|N:s-e part,
    When transformed, Then that record is skipped (upstream would build it
    from the PREVIOUS match's stale capture variables) and the well-formed
    record survives."""
    (tmp_path / "gen_downloads_protein.php").write_text(
        ">gi|115534245|ref|YP_783827.1| conjugal transfer protein TraG\nMKV\n",
        encoding="utf-8",
    )
    (tmp_path / "gen_downloads.php").write_text(
        f">gi|115534245:5734-6255 CDS pCJ01p05\n{SEQ_MAP_CLEAN}\n"
        f">plasmid_knob no gi coordinates here\n{SEQ_FALLBACK}\n",
        encoding="utf-8",
    )
    records = tuple(transform(tmp_path))
    assert [record.gene for record in records] == ["gi|115534245:5734-6255"]


FALLBACK_SEQ_A = "MKTAYIAKQRQISFVKDNGTMSFLKSHFSREVLKSFDENLMNEMKRRVAKQRSTQMFVAY"
FALLBACK_SEQ_B = "MENFNKFSKHQSDLLFEQTKSLVWNTVTNDDLEKVLKDFFTASSSSSTSTSTTQQPPAAW"


def test_fallback_transform_parses_abricate_protein_snapshot() -> None:
    """Given the abricate VICTORS protein fallback fixture, When transformed,
    Then gene/accession come from the ~~~ fields, product from the
    description, and the protein sequence is kept."""
    assert tuple(transform_protein(DATA)) == (
        Record(
            db="victors",
            gene="AAA21529.1",
            sequence=FALLBACK_SEQ_A,
            accession="AAA21529.1",
            function=("virulence",),
            product="5-enolpyruvylshikimate 3-phosphate synthase [Mannheimia haemolytica]",
            source_id="AAA21529.1",
        ),
        Record(
            db="victors",
            gene="XP_012048491.1",
            sequence=FALLBACK_SEQ_B,
            accession="XP_012048491.1",
            function=("virulence",),
            product="phosphodiesterase [Cryptococcus neoformans var. grubii H99]",
            source_id="XP_012048491.1",
        ),
    )


def test_fallback_transform_falls_back_to_gene_for_empty_description(tmp_path: Path) -> None:
    """Given a fallback record with no description, Then the product falls back
    to the gene id (upstream DESC || ID)."""
    (tmp_path / "sequences").write_text(
        ">victors~~~AAA21529.1~~~AAA21529.1~~~\nMKTAYIA\n",
        encoding="utf-8",
    )
    (record,) = tuple(transform_protein(tmp_path))
    assert record.product == "AAA21529.1"


def test_fallback_transform_skips_malformed_headers(tmp_path: Path) -> None:
    """Given records without the victors~~~ header, When transformed, Then
    they are skipped and well-formed records survive."""
    (tmp_path / "sequences").write_text(
        ">not-a-victors-header\nMKTAYIA\n>victors~~~AAA21529.1~~~AAA21529.1~~~ ok\nMKTAYIA\n",
        encoding="utf-8",
    )
    assert [record.gene for record in transform_protein(tmp_path)] == ["AAA21529.1"]
