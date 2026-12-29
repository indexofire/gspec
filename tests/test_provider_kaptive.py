"""Kaptive cluster-provider suites (stage 3): `gspec db fetch` for the
official-keyword providers and the merged O+K providers.

Offline by construction: the REGISTRY is monkeypatched so every kaptive
provider's source URL points at a file:// copy of the kaptive-style GBK
fixture — the full download -> parse -> cluster-build pipeline runs against
the pixi env's real makeblastdb/minimap2 with zero network (the
test_cli_db_fetch.py pattern). The pinned upstream URLs are checked
against the real REGISTRY in the first test (no requests are made).
"""

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from gspec.cli import app
from gspec.fasta import iter_fasta
from gspec.providers import REGISTRY
from gspec.providers.cluster_common import ClusterProvider
from gspec.records import read_manifest

DATA = Path(__file__).parent / "data" / "cluster"
FIXTURE = DATA / "kaptive_style.gbk"  # two kaptive-style K loci: KL106, KL107
OC_FIXTURE = DATA / "kaptive_oc_style.gbk"  # one 1200 bp OC locus: OC101
SCREEN_FIXTURE = DATA / "screening.gbk"  # two 1200/900 bp loci for screening
runner = CliRunner()

# The seven official Kaptive v3 install keywords, each sourcing the raw
# GenBank file from main of its actively curated per-species repo.
EXPECTED_SOURCES: dict[str, tuple[str, str]] = {
    "kpsc_k": (
        "https://raw.githubusercontent.com/klebgenomics/"
        "KpSC_surface_antigen_loci/main/"
        "Klebsiella_pneumoniae_Species_Complex_K.gbk",
        "klebgenomics/KpSC_surface_antigen_loci",
    ),
    "kpsc_o": (
        "https://raw.githubusercontent.com/klebgenomics/"
        "KpSC_surface_antigen_loci/main/"
        "Klebsiella_pneumoniae_Species_Complex_O.gbk",
        "klebgenomics/KpSC_surface_antigen_loci",
    ),
    "kosc_k": (
        "https://raw.githubusercontent.com/klebgenomics/"
        "KoSC-surface-antigen-loci/main/"
        "Klebsiella_oxytoca_Species_Complex_K_locus_database.gbk",
        "klebgenomics/KoSC-surface-antigen-loci",
    ),
    "kosc_o": (
        "https://raw.githubusercontent.com/klebgenomics/"
        "KoSC-surface-antigen-loci/main/"
        "Klebsiella_oxytoca_Species_Complex_O_locus_database.gbk",
        "klebgenomics/KoSC-surface-antigen-loci",
    ),
    "ab_k": (
        "https://raw.githubusercontent.com/johannajkenyon/"
        "Abaumannii_surface_polysaccharide_loci/main/Acinetobacter_baumannii_K.gbk",
        "johannajkenyon/Abaumannii_surface_polysaccharide_loci",
    ),
    "ab_o": (
        "https://raw.githubusercontent.com/johannajkenyon/"
        "Abaumannii_surface_polysaccharide_loci/main/Acinetobacter_baumannii_OC.gbk",
        "johannajkenyon/Abaumannii_surface_polysaccharide_loci",
    ),
    "ecoli_kps": (
        "https://raw.githubusercontent.com/rgladstone/EC-K-typing/main/EC-K-typing_group2and3.gbk",
        "rgladstone/EC-K-typing",
    ),
}
# The three merged O+K databases: each combines the two official Kaptive
# keywords for one organism into a single kind-cluster database (O source
# first, K source second). Their K/O source URLs are the same curated files.
EXPECTED_MERGED_SOURCES: dict[str, tuple[tuple[str, str], str]] = {
    "aba_ok": (
        (
            "https://raw.githubusercontent.com/johannajkenyon/"
            "Abaumannii_surface_polysaccharide_loci/main/Acinetobacter_baumannii_OC.gbk",
            "https://raw.githubusercontent.com/johannajkenyon/"
            "Abaumannii_surface_polysaccharide_loci/main/Acinetobacter_baumannii_K.gbk",
        ),
        "johannajkenyon/Abaumannii_surface_polysaccharide_loci",
    ),
    "kpn_ok": (
        (
            "https://raw.githubusercontent.com/klebgenomics/"
            "KpSC_surface_antigen_loci/main/"
            "Klebsiella_pneumoniae_Species_Complex_O.gbk",
            "https://raw.githubusercontent.com/klebgenomics/"
            "KpSC_surface_antigen_loci/main/"
            "Klebsiella_pneumoniae_Species_Complex_K.gbk",
        ),
        "klebgenomics/KpSC_surface_antigen_loci",
    ),
    "kox_ok": (
        (
            "https://raw.githubusercontent.com/klebgenomics/"
            "KoSC-surface-antigen-loci/main/"
            "Klebsiella_oxytoca_Species_Complex_O_locus_database.gbk",
            "https://raw.githubusercontent.com/klebgenomics/"
            "KoSC-surface-antigen-loci/main/"
            "Klebsiella_oxytoca_Species_Complex_K_locus_database.gbk",
        ),
        "klebgenomics/KoSC-surface-antigen-loci",
    ),
}
KAPTIVE_PROVIDERS = tuple(EXPECTED_SOURCES) + tuple(EXPECTED_MERGED_SOURCES)


@pytest.fixture()
def kaptive_registry(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Point the kaptive providers at the file:// fixtures (merged O+K
    providers get the OC + K fixtures); returns an empty datadir."""
    split_url = FIXTURE.as_uri()
    merged_urls = (OC_FIXTURE.as_uri(), FIXTURE.as_uri())
    monkeypatch.setattr(
        "gspec.db.ops.REGISTRY",
        {
            name: ClusterProvider(
                name=name,
                description=f"fixture {name}",
                vendor="Kaptive (klebgenomics)",
                source_urls=merged_urls if name in EXPECTED_MERGED_SOURCES else (split_url,),
                license="GPL-3.0 (database content)",
                note="fixture note",
            )
            for name in KAPTIVE_PROVIDERS
        },
    )
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    return datadir


def test_real_registry_carries_the_kaptive_providers() -> None:
    """Given the shipped provider registry, When inspected, Then the seven
    official-keyword Kaptive names and the three merged O+K names are
    cluster providers alongside vch_oagc/spn_sero, each with its verified
    raw main URL(s), upstream-repo + Wyres provenance, and a GPL-3.0
    content license (nothing bundled)."""
    assert {n for n, p in REGISTRY.items() if p.kind == "cluster"} == {
        *KAPTIVE_PROVIDERS,
        "vch_oagc",
        "spn_sero",
    }
    for name, (url, repo) in EXPECTED_SOURCES.items():
        provider = REGISTRY[name]
        assert isinstance(provider, ClusterProvider), name
        assert provider.kind == "cluster"
        assert provider.dbtype == "nucl"
        assert provider.source_urls == (url,), name
        assert provider.license == "GPL-3.0 (database content)"
        assert repo in provider.note, name
        assert "Wyres" in provider.note, name
    for name, (urls, repo) in EXPECTED_MERGED_SOURCES.items():
        provider = REGISTRY[name]
        assert isinstance(provider, ClusterProvider), name
        assert provider.kind == "cluster"
        assert provider.dbtype == "nucl"
        assert provider.source_urls == urls, name
        assert provider.license == "GPL-3.0 (database content)"
        assert repo in provider.note, name
        assert "Wyres" in provider.note, name


def test_fetch_builds_cluster_database(
    kaptive_registry: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given the file:// kaptive fixture, When `db fetch -d kpsc_k`, Then
    exit 0 with a receipt counting the fixture's loci and the database
    carries every cluster artifact — locus FASTA, features.json, index,
    manifest kind cluster — but NO records.jsonl and NO typing.json
    (phenotype stays null until a typing spec exists)."""
    result = runner.invoke(app, ["db", "fetch", "-d", "kpsc_k", "--datadir", str(kaptive_registry)])
    assert result.exit_code == 0, result.stderr
    db_dir = kaptive_registry / "kpsc_k"
    assert json.loads(result.stdout) == {
        "db": "kpsc_k",
        "records": 2,
        "dbtype": "nucl",
        "destination": str(db_dir),
    }
    headers = [
        line
        for line in (db_dir / "sequences").read_text(encoding="utf-8").splitlines()
        if line.startswith(">")
    ]
    assert headers == [">KL106", ">KL107"]
    assert (db_dir / "features.json").is_file()
    assert (db_dir / "sequences.nin").is_file()
    assert not (db_dir / "records.jsonl").exists()
    assert not (db_dir / "typing.json").exists()


def test_fetch_manifest_carries_provenance(kaptive_registry: Path) -> None:
    """Given a fetched kaptive database, When its manifest is read, Then it
    declares kind cluster, the upstream source URL, the database-content
    license, and the citation note."""
    result = runner.invoke(app, ["db", "fetch", "-d", "kpsc_o", "--datadir", str(kaptive_registry)])
    assert result.exit_code == 0, result.stderr
    manifest = read_manifest(kaptive_registry / "kpsc_o" / "gspec-manifest.json")
    assert manifest.kind == "cluster"
    assert manifest.header_format == "plain"
    assert manifest.n_records == 2
    assert manifest.source_urls == (FIXTURE.as_uri(),)
    assert manifest.license == "GPL-3.0 (database content)"
    assert manifest.note == "fixture note"


@pytest.mark.parametrize("name", sorted(EXPECTED_MERGED_SOURCES))
def test_fetch_merged_kaptive_builds_one_combined_database(
    kaptive_registry: Path, name: str
) -> None:
    """Given the merged O+K provider fixtures, When fetched by the merged
    name, Then one kind-cluster database carries both source files' loci in
    source order (OC first, K next), with no typing.json and one manifest
    source URL tuple."""
    result = runner.invoke(app, ["db", "fetch", "-d", name, "--datadir", str(kaptive_registry)])
    assert result.exit_code == 0, result.stderr
    db_dir = kaptive_registry / name
    assert json.loads(result.stdout) == {
        "db": name,
        "records": 3,
        "dbtype": "nucl",
        "destination": str(db_dir),
    }
    headers = [
        line
        for line in (db_dir / "sequences").read_text(encoding="utf-8").splitlines()
        if line.startswith(">")
    ]
    assert headers == [">OC101", ">KL106", ">KL107"]
    manifest = read_manifest(db_dir / "gspec-manifest.json")
    assert manifest.kind == "cluster"
    assert manifest.n_records == 3
    assert manifest.source_urls == (OC_FIXTURE.as_uri(), FIXTURE.as_uri())
    assert manifest.license == "GPL-3.0 (database content)"
    assert not (db_dir / "typing.json").exists()


def test_merged_kaptive_screen_reports_both_o_and_k_loci_in_one_command(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a merged database built from an OC fixture and a K screening
    fixture, When one gspec screen runs on a genome carrying both loci, Then
    the single JSON result's `loci` array contains both the OC and K locus
    calls (the merged database's one-command contract)."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    monkeypatch.setattr(
        "gspec.db.ops.REGISTRY",
        {
            "kpn_ok": ClusterProvider(
                name="kpn_ok",
                description="screening fixture merged O+K",
                vendor="Kaptive (klebgenomics)",
                source_urls=(OC_FIXTURE.as_uri(), SCREEN_FIXTURE.as_uri()),
                license="GPL-3.0 (database content)",
                note="fixture note",
            )
        },
    )
    fetched = runner.invoke(app, ["db", "fetch", "-d", "kpn_ok", "--datadir", str(datadir)])
    assert fetched.exit_code == 0, fetched.stderr
    sequences = {
        record.id: record.sequence for record in iter_fasta(datadir / "kpn_ok" / "sequences")
    }
    assert {"OC101", "locusA", "locusB"} <= set(sequences)
    sample = tmp_path / "both.fna"
    sample.write_text(
        f">oc\n{sequences['OC101']}\n>k\n{sequences['locusA']}\n",
        encoding="utf-8",
    )
    result = runner.invoke(
        app,
        [
            "screen",
            str(sample),
            "--db",
            "kpn_ok",
            "--datadir",
            str(datadir),
            "--format",
            "json",
            "--quiet",
        ],
    )
    assert result.exit_code == 0, result.stderr
    document = json.loads(result.stdout)
    assert document["schema"] == "gspec.cluster/1"
    entry = document["files"][0]
    found = {locus["locus"]: locus for locus in entry["loci"]}
    assert {"OC101", "locusA"} <= set(found)
    assert found["OC101"]["type"] == "OC101"
    assert found["locusA"]["type"] == "KL101"
    assert entry["best"] is not None
    assert entry["best"]["locus"] in {"OC101", "locusA"}


def test_fetched_kaptive_db_screens_as_cluster(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given the fetched fixture db and a contig extracted from one locus,
    When screened, Then the untyped cluster engine calls the locus (locus
    call only — phenotype '-', no typing model installed). The source is
    screening.gbk: its 1200 bp loci clear minimap2's asm20 thresholds while
    kaptive_style.gbk's 160 bp toy loci do not."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    url = (DATA / "screening.gbk").as_uri()
    monkeypatch.setattr(
        "gspec.db.ops.REGISTRY",
        {
            "ecoli_kps": ClusterProvider(
                name="ecoli_kps",
                description="screening fixture stand-in",
                vendor="Kaptive (Gladstone lab)",
                source_urls=(url,),
                license="GPL-3.0 (database content)",
                note="fixture note",
            )
        },
    )
    assert (
        runner.invoke(app, ["db", "fetch", "-d", "ecoli_kps", "--datadir", str(datadir)]).exit_code
        == 0
    )
    locus = "".join(
        line.strip()
        for line in (datadir / "ecoli_kps" / "sequences").read_text(encoding="utf-8").splitlines()
        if not line.startswith(">")
    )
    sample = tmp_path / "sample.fa"
    sample.write_text(f">ctg\n{locus}\n", encoding="utf-8")
    result = runner.invoke(
        app,
        [
            "screen",
            str(sample),
            "--db",
            "ecoli_kps",
            "--datadir",
            str(datadir),
            "--quiet",
        ],
    )
    assert result.exit_code == 0, result.stderr
    header, row = result.stdout.splitlines()
    assert header == "FILE\tBEST_LOCUS\tTYPE\tCOVERAGE\tIDENTITY\tPRESENT\tPARTIAL\tMISSING_IDS"
    assert row.startswith(f"{sample}\tlocusA\tKL101\t100.00\t100.00\t3\t0\t-")


def test_fetch_refuses_overwrite_and_force_rebuilds(kaptive_registry: Path) -> None:
    """Given an already-fetched kaptive database, When fetched again without
    --force, Then DB_ALREADY_EXISTS; with --force the rebuild succeeds."""
    args = ["db", "fetch", "-d", "ab_k", "--datadir", str(kaptive_registry)]
    assert runner.invoke(app, args).exit_code == 0
    again = runner.invoke(app, args)
    assert again.exit_code == 4
    assert "DB_ALREADY_EXISTS" in again.stderr
    forced = runner.invoke(app, [*args, "--force"])
    assert forced.exit_code == 0, forced.stderr


def test_db_list_marks_kaptive_providers_cluster_kind(kaptive_registry: Path) -> None:
    """Given the kaptive registry with one database fetched, When
    `db list --json`, Then fetched and unfetched kaptive entries alike carry
    kind cluster (gene providers stay gene)."""
    assert (
        runner.invoke(
            app, ["db", "fetch", "-d", "kosc_k", "--datadir", str(kaptive_registry)]
        ).exit_code
        == 0
    )
    result = runner.invoke(app, ["db", "list", "--datadir", str(kaptive_registry), "--json"])
    assert result.exit_code == 0, result.stderr
    entries = {entry["name"]: entry for entry in json.loads(result.stdout)["providers"]}
    assert entries["kosc_k"]["kind"] == "cluster"
    assert entries["kosc_k"]["installed"] is True
    assert entries["kosc_k"]["records"] == 2
    assert entries["kosc_o"]["kind"] == "cluster"
    assert entries["kosc_o"]["installed"] is False
