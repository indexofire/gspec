"""Kaptive cluster-provider suites (stage 3): `gspec db fetch` for the
remaining official-keyword provider and the merged O+K providers.

Offline by construction: the REGISTRY is monkeypatched so every kaptive
provider's source URL points at a file:// copy of the kaptive-style GBK
fixture — the full download -> parse -> cluster-build pipeline runs against
the pixi env's real makeblastdb/minimap2 with zero network (the
test_cli_db_fetch.py pattern). The pinned upstream URLs are checked
against the real REGISTRY in the first test (no requests are made).
"""

import json
from dataclasses import replace
from pathlib import Path

import pytest
from click.testing import CliRunner

from gspec.cli import app
from gspec.fasta import iter_fasta
from gspec.providers import REGISTRY, aba_ok, kox_ok, kpn_ok
from gspec.providers.cluster_common import ClusterProvider
from gspec.records import read_manifest

DATA = Path(__file__).parent / "data" / "cluster"
FIXTURE = DATA / "kaptive_style.gbk"  # two kaptive-style K loci: KL106, KL107
OC_FIXTURE = DATA / "kaptive_oc_style.gbk"  # one 1200 bp OC locus: OC101
SCREEN_FIXTURE = DATA / "screening.gbk"  # two 1200/900 bp loci for screening
runner = CliRunner()

# The one remaining official Kaptive v3 install keyword, sourcing the raw
# GenBank file from main of its actively curated per-species repo.
EXPECTED_SOURCES: dict[str, tuple[str, str]] = {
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
    """Given the shipped provider registry, When inspected, Then the
    remaining official-keyword Kaptive name (`ecoli_kps`) and the three merged
    O+K names are cluster providers alongside vch_oagc/spn_sero, each with its
    verified raw main URL(s), upstream-repo + Wyres provenance, and a GPL-3.0
    content license (nothing bundled); the redundant per-locus ab/o and
    kpsc/kosc providers are gone."""
    for removed in ("ab_o", "ab_k", "kpsc_o", "kpsc_k", "kosc_o", "kosc_k"):
        assert removed not in REGISTRY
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
    """Given the file:// kaptive fixture, When `db fetch -d ecoli_kps`, Then
    exit 0 with a receipt counting the fixture's loci and the database
    carries every cluster artifact — locus FASTA, features.json, index,
    manifest kind cluster — but NO records.jsonl and NO typing.json
    (phenotype stays null until a typing spec exists)."""
    result = runner.invoke(
        app, ["db", "fetch", "-d", "ecoli_kps", "--datadir", str(kaptive_registry)]
    )
    assert result.exit_code == 0, result.stderr
    db_dir = kaptive_registry / "ecoli_kps"
    assert json.loads(result.stdout) == {
        "db": "ecoli_kps",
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
    result = runner.invoke(
        app, ["db", "fetch", "-d", "ecoli_kps", "--datadir", str(kaptive_registry)]
    )
    assert result.exit_code == 0, result.stderr
    manifest = read_manifest(kaptive_registry / "ecoli_kps" / "gspec-manifest.json")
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
    args = ["db", "fetch", "-d", "ecoli_kps", "--datadir", str(kaptive_registry)]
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
            app, ["db", "fetch", "-d", "ecoli_kps", "--datadir", str(kaptive_registry)]
        ).exit_code
        == 0
    )
    result = runner.invoke(app, ["db", "list", "--datadir", str(kaptive_registry), "--json"])
    assert result.exit_code == 0, result.stderr
    entries = {entry["name"]: entry for entry in json.loads(result.stdout)["providers"]}
    assert entries["ecoli_kps"]["kind"] == "cluster"
    assert entries["ecoli_kps"]["installed"] is True
    assert entries["ecoli_kps"]["records"] == 2
    assert entries["aba_ok"]["kind"] == "cluster"
    assert entries["aba_ok"]["installed"] is False


def test_kpn_ok_fetch_generates_typed_kaptive_panel(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given the real kpn_ok provider pointed at the KpSC-shaped fixture
    (two O loci sharing a type, a literal-unknown K locus, an Extra genes
    fragment, and accession LOCUS ids), When fetched, Then the database
    carries the Kaptive locus names as ids, one grouped O rule plus K rules
    (including the KUT fallback for the unassigned K type), the family-prefixed
    typing schemes, the cluster profile, and screens as gspec.cluster/2 with O
    and K calls."""
    fixture = DATA / "kaptive_kpn_style.gbk"
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    monkeypatch.setattr(
        "gspec.db.ops.REGISTRY",
        {"kpn_ok": replace(kpn_ok.PROVIDER, source_urls=(fixture.as_uri(),))},
    )
    fetched = runner.invoke(
        app, ["db", "fetch", "-d", "kpn_ok", "--datadir", str(datadir), "--quiet"]
    )
    assert fetched.exit_code == 0, fetched.stderr
    assert json.loads(fetched.stdout)["records"] == 4
    db_dir = datadir / "kpn_ok"
    headers = [
        line
        for line in (db_dir / "sequences").read_text(encoding="utf-8").splitlines()
        if line.startswith(">")
    ]
    assert headers == [">OL2", ">OL2b", ">KL1", ">KL107"]
    features = json.loads((db_dir / "features.json").read_text(encoding="utf-8"))
    assert [(locus["id"], locus["label"], locus["type"]) for locus in features["loci"]] == [
        ("OL2", "OL2", "O2"),
        ("OL2b", "OL2b", "O2"),
        ("KL1", "KL1", "K1"),
        ("KL107", "KL107", "unknown"),
    ]
    manifest = read_manifest(db_dir / "gspec-manifest.json")
    assert manifest.typing_schema == "gspec.typing/2"
    typing = json.loads((db_dir / "typing.json").read_text(encoding="utf-8"))
    o_scheme, k_scheme, serotype, molecular = typing["schemes"]
    assert (o_scheme["name"], o_scheme["locus_prefix"]) == ("o_group", "OL")
    assert (k_scheme["name"], k_scheme["locus_prefix"]) == ("k_group", "KL")
    assert len(o_scheme["rules"]) == 1
    o_rule = o_scheme["rules"][0]
    assert o_rule["phenotype"] == "O2"
    assert len(o_rule["key_genes"]["groups"]) == 2
    assert [rule["phenotype"] for rule in k_scheme["rules"]] == ["K1", "KUT"]
    assert (serotype["name"], serotype["compose"], serotype["compose_source"]) == (
        "serotype",
        "{o_group}:{k_group}",
        "phenotype",
    )
    assert (molecular["name"], molecular["compose"], molecular["compose_source"]) == (
        "molecular_serotype",
        "{o_group}:{k_group}",
        "winner_locus",
    )
    profile = json.loads((db_dir / "cluster.json").read_text(encoding="utf-8"))
    assert profile == {
        "schema": "gspec.cluster_profile/1",
        "coverage_mode": "primary_secondary",
        "fallback_evidence": True,
        "min_gene_cov": 50.0,
        "min_gene_id": 85.0,
        "secondary_alignments": 1000,
        "secondary_ratio": 0.5,
        "locus_typeable_coverage": 50.0,
        "locus_typeable_identity": 90.0,
    }
    sequences = {record.id: record.sequence for record in iter_fasta(db_dir / "sequences")}
    sample = tmp_path / "carrier.fna"
    sample.write_text(f">o\n{sequences['OL2']}\n>k\n{sequences['KL1']}\n", encoding="utf-8")
    screened = runner.invoke(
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
    assert screened.exit_code == 0, screened.stderr
    document = json.loads(screened.stdout)
    assert document["schema"] == "gspec.cluster/2"
    entry = document["files"][0]
    assert list(entry["phenotypes"]) == [
        "o_group",
        "k_group",
        "serotype",
        "molecular_serotype",
    ]
    o_call = entry["phenotypes"]["o_group"]
    k_call = entry["phenotypes"]["k_group"]
    assert (o_call["phenotype"], o_call["winner_locus"]) == ("O2", "OL2")
    assert (k_call["phenotype"], k_call["winner_locus"]) == ("K1", "KL1")
    assert (o_call["locus_status"], o_call["locus_confidence"]) == ("known", "typeable")
    assert (k_call["locus_status"], k_call["locus_confidence"]) == ("known", "typeable")
    assert entry["phenotypes"]["serotype"]["phenotype"] == "O2:K1"
    assert entry["phenotypes"]["molecular_serotype"]["phenotype"] == "OL2:KL1"
    tsv = runner.invoke(
        app,
        ["screen", str(sample), "--db", "kpn_ok", "--datadir", str(datadir), "--quiet"],
    )
    assert tsv.exit_code == 0, tsv.stderr
    lines = tsv.stdout.splitlines()
    assert lines[0].split("\t") == [
        "FILE",
        "SEROTYPE",
        "MOLECULAR_SEROTYPE",
        "O_GROUP",
        "O_LOCUS",
        "O_COVERAGE",
        "O_IDENTITY",
        "O_PRESENT",
        "O_PARTIAL",
        "O_MISSING",
        "K_GROUP",
        "K_LOCUS",
        "K_COVERAGE",
        "K_IDENTITY",
        "K_PRESENT",
        "K_PARTIAL",
        "K_MISSING",
    ]
    row = lines[1].split("\t")
    assert (row[1], row[2]) == ("O2:K1", "OL2:KL1")


def test_kox_ok_fetch_generates_typed_kaptive_panel(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given the real kox_ok provider pointed at the KpSC-shaped OL/KL
    fixture, When fetched and screened, Then it renders the same two-scheme
    cluster/2 surface as kpn_ok with OL/KL family prefixes."""
    fixture = DATA / "kaptive_kpn_style.gbk"
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    monkeypatch.setattr(
        "gspec.db.ops.REGISTRY",
        {"kox_ok": replace(kox_ok.PROVIDER, source_urls=(fixture.as_uri(),))},
    )
    fetched = runner.invoke(
        app, ["db", "fetch", "-d", "kox_ok", "--datadir", str(datadir), "--quiet"]
    )
    assert fetched.exit_code == 0, fetched.stderr
    assert json.loads(fetched.stdout)["records"] == 4
    db_dir = datadir / "kox_ok"
    typing = json.loads((db_dir / "typing.json").read_text(encoding="utf-8"))
    assert [scheme["name"] for scheme in typing["schemes"]] == [
        "o_group",
        "k_group",
        "serotype",
        "molecular_serotype",
    ]
    profile = json.loads((db_dir / "cluster.json").read_text(encoding="utf-8"))
    assert profile["secondary_alignments"] == 1000
    assert profile["secondary_ratio"] == 0.5
    sequences = {record.id: record.sequence for record in iter_fasta(db_dir / "sequences")}
    sample = tmp_path / "carrier.fna"
    sample.write_text(f">o\n{sequences['OL2']}\n>k\n{sequences['KL1']}\n", encoding="utf-8")
    screened = runner.invoke(
        app,
        [
            "screen",
            str(sample),
            "--db",
            "kox_ok",
            "--datadir",
            str(datadir),
            "--format",
            "json",
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    phenotypes = json.loads(screened.stdout)["files"][0]["phenotypes"]
    assert (phenotypes["o_group"]["phenotype"], phenotypes["k_group"]["phenotype"]) == ("O2", "K1")
    assert phenotypes["serotype"]["phenotype"] == "O2:K1"
    assert phenotypes["molecular_serotype"]["phenotype"] == "OL2:KL1"


def test_aba_ok_fetch_generates_typed_kaptive_panel(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given the real aba_ok provider pointed at the OC/K fixture, When
    fetched and screened, Then the OC scheme is oc_group with the OC prefix,
    the K scheme is k_group, and both compose columns render OC/K pairs."""
    fixture = DATA / "kaptive_aba_style.gbk"
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    monkeypatch.setattr(
        "gspec.db.ops.REGISTRY",
        {"aba_ok": replace(aba_ok.PROVIDER, source_urls=(fixture.as_uri(),))},
    )
    fetched = runner.invoke(
        app, ["db", "fetch", "-d", "aba_ok", "--datadir", str(datadir), "--quiet"]
    )
    assert fetched.exit_code == 0, fetched.stderr
    assert json.loads(fetched.stdout)["records"] == 4
    db_dir = datadir / "aba_ok"
    features = json.loads((db_dir / "features.json").read_text(encoding="utf-8"))
    assert [(locus["id"], locus["label"], locus["type"]) for locus in features["loci"]] == [
        ("OCL2", "OCL2", "OC1"),
        ("OCL3", "OCL3", "unknown"),
        ("KL1", "KL1", "K1"),
        ("KL107", "KL107", "unknown"),
    ]
    typing = json.loads((db_dir / "typing.json").read_text(encoding="utf-8"))
    o_scheme, k_scheme, serotype, molecular = typing["schemes"]
    assert (o_scheme["name"], o_scheme["locus_prefix"]) == ("oc_group", "OC")
    assert [rule["phenotype"] for rule in o_scheme["rules"]] == ["OC1", "OUT"]
    assert (k_scheme["name"], k_scheme["locus_prefix"]) == ("k_group", "KL")
    assert (serotype["compose"], molecular["compose_source"]) == (
        "{oc_group}:{k_group}",
        "winner_locus",
    )
    sequences = {record.id: record.sequence for record in iter_fasta(db_dir / "sequences")}
    sample = tmp_path / "carrier.fna"
    sample.write_text(f">o\n{sequences['OCL2']}\n>k\n{sequences['KL1']}\n", encoding="utf-8")
    screened = runner.invoke(
        app,
        [
            "screen",
            str(sample),
            "--db",
            "aba_ok",
            "--datadir",
            str(datadir),
            "--format",
            "json",
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    document = json.loads(screened.stdout)
    assert document["schema"] == "gspec.cluster/2"
    phenotypes = document["files"][0]["phenotypes"]
    assert (phenotypes["oc_group"]["phenotype"], phenotypes["k_group"]["phenotype"]) == (
        "OC1",
        "K1",
    )
    assert phenotypes["serotype"]["phenotype"] == "OC1:K1"
    assert phenotypes["molecular_serotype"]["phenotype"] == "OCL2:KL1"
    tsv = runner.invoke(
        app, ["screen", str(sample), "--db", "aba_ok", "--datadir", str(datadir), "--quiet"]
    )
    assert tsv.exit_code == 0, tsv.stderr
    header = tsv.stdout.splitlines()[0].split("\t")
    assert header[:5] == ["FILE", "SEROTYPE", "MOLECULAR_SEROTYPE", "OC_GROUP", "OC_LOCUS"]
