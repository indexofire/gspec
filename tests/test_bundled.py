"""Bundled databases: discovery, materialization, and the DEC matrix.

The wheel ships twenty license-clean, gspec-curated bundles — the typed
eco_dec, lmo_sero, cje_cps, shi_sero, and vch_vf panels, the typed vpa_ok
cluster snapshot, the untyped vpa_pai cluster / vpa_vf / cam_vf / cdi_vf
gene panels, the CC BY 4.0 cje_cpsv2 conversion, and the cje_penner
composite recipe over cje_cpsv2/cje_cps. Provider-backed databases (ecoh, ncbi,
resfinder, card, ...) are fetch-on-demand only: their upstream content
carries licensing/provenance risk that a wheel snapshot should not
shoulder. These tests pin the install-time-ready contract — discovery
from the package data dir, auto-materialization on first screen
(idempotent, quiet-respecting, fresh-datadir bootstrapping, kind-aware:
gene bundles replay the gene pipeline, the cluster bundle the cluster
pipeline), the db list bundled → installed transition, and the per-bundle
screen smoke tests. The vpa_ok snapshot↔`db build` differential lives in
test_vpa_ok.py; the lmo_sero serogrouping matrix lives in
test_lmo_sero.py. Real binaries through the
CLI surface (test_cli_db_setup.py conventions).
"""

import json
import re
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from gspec.cli import app
from gspec.db.bundled import BUNDLED_ROOT, bundled_databases, bundled_names, find_bundled
from gspec.dbcodec import decode_seqid
from gspec.errors import DatabaseError
from gspec.fasta import iter_fasta
from gspec.records import Manifest, read_manifest, write_manifest
from gspec.screening.contigs import find_database

TYPING = Path(__file__).parent / "data" / "typing"
GOLDEN = Path(__file__).parent / "golden"

S1 = TYPING / "dec_s1_aggR_pic_uidA.fasta"
S2 = TYPING / "dec_s2_pic_astA_uidA.fasta"
S3 = TYPING / "dec_s3_stx2a_escV_aggR_uidA.fasta"

# The typed cluster snapshot: committed LOCUS count (its records are loci).
VPA_OK_LOCI = 195

# Wheel budget for the bundled root (AGENTS.md §6 size gate): every
# `pip install gspec` re-downloads all bundles and PyPI caps one file at
# 100 MiB — past the budget, split a gspec-data wheel, don't inflate this.
BUDGET_BYTES = 30 * 1024 * 1024

# MUST-NOT guard: VFDB/CARD tags never ride the wheel (license audit
# 2026-10) — no VFG/VF id, no VFDB mention, no ARO accession, anywhere in
# any bundle's headers.
_RED_FLAG = re.compile(r"\bVF\d+\b|VFDB|VFG|ARO:", re.IGNORECASE)

runner = CliRunner()


def screen(sample: Path, datadir: Path, *extra: str) -> Result:
    return runner.invoke(
        app, ["screen", str(sample), "--db", "eco_dec", "--datadir", str(datadir), *extra]
    )


def phenotypes(sample: Path, datadir: Path, tmp_path: Path) -> dict[str, object]:
    """The DEC designation for one sample via the two-stage pipeline:
    screen to a table, then type it (gspec.typing_result/1)."""
    table = tmp_path / f"{sample.stem}.tsv"
    screened = runner.invoke(
        app,
        [
            "screen",
            str(sample),
            "--db",
            "eco_dec",
            "--datadir",
            str(datadir),
            "-o",
            str(table),
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    result = runner.invoke(
        app,
        ["typing", str(table), "--datadir", str(datadir), "--format", "json", "--quiet"],
    )
    assert result.exit_code == 0, result.stderr
    document = json.loads(result.stdout)
    assert document["db"] == "eco_dec"
    return {name: call["phenotype"] for name, call in document["files"][0]["phenotypes"].items()}


def sample_from_bundle(name: str, destination: Path, count: int = 3) -> set[str]:
    """Write the first ``count`` bundled records as one contig each; return
    their decoded gene names (the expected screen calls)."""
    bundled = find_bundled(name)
    assert bundled is not None
    genes: set[str] = set()
    with destination.open("w", encoding="utf-8") as handle:
        for record in [
            r for _, r in zip(range(count), iter_fasta(bundled.sequences_path), strict=False)
        ]:
            handle.write(f">{record.id} sampled\n{record.sequence}\n")
            genes.add(decode_seqid(record.id, default_db=name).gene)
    return genes


def loci_fasta_from_bundle(name: str, destination: Path, *loci: str) -> None:
    """Write the named loci of a bundled CLUSTER database's sequences as one
    FASTA per locus (bare-id records) — the synthetic-carrier sample built
    from the wheel's own content, zero network."""
    bundled = find_bundled(name)
    assert bundled is not None
    wanted = set(loci)
    with destination.open("w", encoding="utf-8") as handle:
        for record in iter_fasta(bundled.sequences_path):
            if record.id in wanted:
                handle.write(f">{record.id} sampled\n{record.sequence}\n")


def screen_db(sample: Path, datadir: Path, name: str, *extra: str) -> Result:
    return runner.invoke(
        app, ["screen", str(sample), "--db", name, "--datadir", str(datadir), *extra]
    )


def test_bundled_discovery_finds_all_bundled() -> None:
    """Given the wheel's data dir, When bundled databases are discovered,
    Then exactly the twenty gspec-curated bundles ship in name order —
    fourteen gene-kind, five cluster-kind (lpn_sero/pau_sero/vch_oagc/
    vpa_ok/vpa_pai), and the cje_penner composite — each metadata parses
    (vendor/dbtype/kind/snapshot date), eco_dec/lmo_sero/cje_cps carry
    their typing documents, shi_sero is the first serotype prototype,
    vch_vf is the CTX/tcpA panel, cam_vf/cdi_vf are the INSDC-rebuilt
    virulence/toxin panels, vpa_vf is the INSDC-rebuilt haemolysin
    panel, cje_cpsv2 is the landed CjejuniTyper Penner panel (CC BY 4.0
    conversion with attribution), and vpa_ok/vpa_pai carry cluster feature
    tables; vpa_pai is screen-only."""
    assert bundled_names() == [
        "cam_vf",
        "cdi_vf",
        "cje_cps",
        "cje_cpsv2",
        "cje_penner",
        "eco_dec",
        "lmo_sero",
        "lpn_sero",
        "lpn_vf",
        "pau_sero",
        "sag_sero",
        "sau_ent",
        "sen_sero",
        "shi_sero",
        "str_lancefield",
        "vch_oagc",
        "vch_vf",
        "vpa_ok",
        "vpa_pai",
        "vpa_vf",
    ]
    by_name = {database.name: database for database in bundled_databases()}
    cam_vf = by_name["cam_vf"]
    assert cam_vf.metadata.vendor == "gspec-curated (INSDC)"
    assert cam_vf.metadata.dbtype == "nucl"
    assert cam_vf.metadata.kind == "gene"
    assert cam_vf.metadata.snapshotted == "2026-11-13"
    assert cam_vf.metadata.license == "Public domain (INSDC sequences)"
    assert cam_vf.typing_path is None
    cdi_vf = by_name["cdi_vf"]
    assert cdi_vf.metadata.vendor == "gspec-curated (INSDC)"
    assert cdi_vf.metadata.dbtype == "nucl"
    assert cdi_vf.metadata.kind == "gene"
    assert cdi_vf.metadata.snapshotted == "2026-11-13"
    assert cdi_vf.metadata.license == "Public domain (INSDC sequences)"
    assert cdi_vf.typing_path is None
    cje_cps = by_name["cje_cps"]
    assert cje_cps.metadata.vendor.startswith("gspec-curated (Poly 2015")
    assert cje_cps.metadata.dbtype == "nucl"
    assert cje_cps.metadata.kind == "gene"
    assert cje_cps.metadata.snapshotted == "2026-10-29"
    assert cje_cps.typing_path is not None
    assert cje_cps.floors_path is not None
    assert cje_cps.screen_path is not None
    cje_cpsv2 = by_name["cje_cpsv2"]
    assert cje_cpsv2.metadata.vendor == "CjejuniTyper 2026 (CC BY 4.0)"
    assert cje_cpsv2.metadata.dbtype == "nucl"
    assert cje_cpsv2.metadata.kind == "gene"
    assert cje_cpsv2.metadata.snapshotted == "2026-11-14"
    assert cje_cpsv2.metadata.license.startswith("CC BY 4.0")
    assert "CjejuniTyper v1.01" in cje_cpsv2.metadata.attribution
    assert cje_cpsv2.typing_path is not None
    assert cje_cpsv2.floors_path is not None
    assert cje_cpsv2.screen_path is not None
    cje_penner = by_name["cje_penner"]
    assert cje_penner.metadata.kind == "composite"
    assert cje_penner.metadata.dbtype == "nucl"
    assert cje_penner.metadata.snapshotted == "2026-12-06"
    assert cje_penner.metadata.license.startswith("CC0")
    assert "Poly 2015" in cje_penner.metadata.note
    assert cje_penner.document_path is not None
    assert not cje_penner.sequences_path.exists()
    eco_dec = by_name["eco_dec"]
    assert eco_dec.metadata.vendor == "gspec-curated (public-domain sources)"
    assert eco_dec.metadata.dbtype == "nucl"
    assert eco_dec.metadata.kind == "gene"
    assert eco_dec.metadata.snapshotted == "2026-10-02"
    assert eco_dec.typing_path is not None
    sen_sero = by_name["sen_sero"]
    assert sen_sero.metadata.kind == "gene"
    assert sen_sero.serotype_path is not None
    assert sen_sero.screen_path is not None
    assert eco_dec.floors_path is not None
    shi_sero = by_name["shi_sero"]
    assert shi_sero.metadata.vendor.startswith("gspec-curated (ShigaTyper")
    assert shi_sero.metadata.dbtype == "nucl"
    assert shi_sero.metadata.kind == "gene"
    assert shi_sero.typing_path is None
    assert shi_sero.markers_path is not None
    assert shi_sero.serotype_path is not None
    lmo_sero = by_name["lmo_sero"]
    assert lmo_sero.metadata.description == "Listeria monocytogenes serogrouping (Doumith 2004)"
    assert lmo_sero.metadata.vendor == "gspec-curated (public-domain INSDC sources)"
    assert lmo_sero.metadata.dbtype == "nucl"
    assert lmo_sero.metadata.snapshotted == "2026-10-03"
    assert lmo_sero.typing_path is not None
    vch_vf = by_name["vch_vf"]
    assert vch_vf.metadata.vendor == "gspec-curated (INSDC)"
    assert vch_vf.metadata.dbtype == "nucl"
    assert vch_vf.metadata.kind == "gene"
    assert vch_vf.metadata.snapshotted == "2026-11-02"
    assert vch_vf.typing_path is None
    assert vch_vf.screen_path is not None
    vpa_ok = by_name["vpa_ok"]
    assert vpa_ok.metadata.kind == "cluster"
    assert vpa_ok.metadata.vendor == "gspec-curated (vpasero)"
    assert vpa_ok.metadata.snapshotted == "2026-10-12"
    assert vpa_ok.metadata.license == "MIT (database content)"
    assert vpa_ok.typing_path is not None
    assert vpa_ok.features_path is not None
    assert vpa_ok.profile_path is not None
    assert vpa_ok.gene_families_path is not None
    vpa_pai = by_name["vpa_pai"]
    assert vpa_pai.metadata.kind == "cluster"
    assert vpa_pai.metadata.vendor == "gspec-curated (Boyd et al. 2008; INSDC)"
    assert vpa_pai.metadata.license == "Public domain (INSDC sequences)"
    assert vpa_pai.typing_path is None
    assert vpa_pai.features_path is not None
    assert vpa_pai.profile_path is None
    vpa_vf = by_name["vpa_vf"]
    assert vpa_vf.metadata.vendor == "gspec-curated (INSDC)"
    assert vpa_vf.metadata.dbtype == "nucl"
    assert vpa_vf.metadata.kind == "gene"
    assert vpa_vf.metadata.snapshotted == "2026-11-13"
    assert vpa_vf.metadata.license == "Public domain (INSDC sequences)"
    assert vpa_vf.typing_path is None
    sau_ent = by_name["sau_ent"]
    assert sau_ent.metadata.vendor == "indexofire/enterotoxin (MIT) + gspec-curated control"
    assert sau_ent.metadata.dbtype == "nucl"
    assert sau_ent.metadata.kind == "gene"
    assert sau_ent.metadata.license.startswith("MIT")
    assert "30c022eeb712" in sau_ent.metadata.note
    assert sau_ent.typing_path is None
    assert by_name["eco_dec"].features_path is None
    assert find_bundled("eco_dec") is not None
    assert find_bundled("vpa_pai") is not None
    assert find_bundled("ncbi") is None
    assert find_bundled("card") is None


def test_bundled_headers_carry_no_red_flag_tags() -> None:
    """Given every bundled panel, When every header is inspected, Then no VF
    tag, VFDB marker, or ARO accession appears anywhere — the DEC lesson
    from the license audit (2 VFDB records hid past header-spotting) is
    locked mechanically across every bundle (record counts pinned;
    the vpa_ok cluster snapshot's bare locus ids are trivially clean)."""
    typed_counts = {
        "cam_vf": 16,
        "cdi_vf": 4,
        "cje_cps": 42,
        "cje_cpsv2": 39,
        "eco_dec": 16,
        "lmo_sero": 5,
        "lpn_sero": 16,
        "lpn_vf": 275,
        "pau_sero": 14,
        "sag_sero": 14,
        "sau_ent": 41,
        "sen_sero": 1456,
        "shi_sero": 96,
        "str_lancefield": 29,
        "vch_oagc": 191,
        "vch_vf": 13,
        "vpa_ok": VPA_OK_LOCI,
        "vpa_pai": 10,
        "vpa_vf": 4,
    }
    for bundled in bundled_databases():
        if bundled.metadata.kind == "composite":
            continue  # a recipe carries no sequences/headers of its own
        text = bundled.sequences_path.read_text(encoding="utf-8")
        headers = [line for line in text.splitlines() if line.startswith(">")]
        assert len(headers) == typed_counts[bundled.name]
        for header in headers:
            assert _RED_FLAG.search(header) is None, header


def test_bundled_root_stays_within_the_wheel_budget() -> None:
    """Given every file under the bundled root, When the bytes are summed,
    Then the total stays within the 30 MiB wheel budget (AGENTS.md §6 size
    gate) — over it, the fix is a gspec-data split or fetch-on-demand,
    never a ceiling bump."""
    total = sum(path.stat().st_size for path in BUNDLED_ROOT.rglob("*") if path.is_file())
    assert total <= BUDGET_BYTES, (
        f"bundled databases total {total / 1024 / 1024:.1f} MiB, over the "
        f"{BUDGET_BYTES // 1024 // 1024} MiB wheel budget (AGENTS.md §6): "
        "split a gspec-data wheel or keep the new content fetch-on-demand"
    )


def test_find_database_tolerates_concurrent_first_use(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a concurrent materializer that wins the lock and publishes first,
    When our materialize call reports DB_ALREADY_EXISTS, Then discovery still
    returns the now-installed database instead of failing the screen."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()

    def wins_the_race(name: str, root: Path, *, quiet: bool = True) -> None:
        target = root / name
        target.mkdir()
        (target / "sequences").write_text(">g\nACGT\n", encoding="utf-8")
        write_manifest(
            Manifest(
                name=name,
                source_urls=(),
                fetched_at="2026-01-01T00:00:00Z",
                sha256="0" * 64,
                n_records=1,
                dbtype="nucl",
            ),
            target / "gspec-manifest.json",
        )
        raise DatabaseError("won by another writer", code="DB_ALREADY_EXISTS")

    monkeypatch.setattr("gspec.screening.contigs.materialize_bundled", wins_the_race)

    database = find_database(datadir, "eco_dec", quiet=True)

    assert database.name == "eco_dec"
    assert database.sequences_path == datadir / "eco_dec" / "sequences"


def test_screen_auto_materializes_on_fresh_empty_datadir(tmp_path: Path) -> None:
    """Given a fresh EMPTY datadir and no prior fetch, When screening
    against the bundled eco_dec, Then the database materializes into the
    datadir first (one stderr note), the screen finds the panel genes, and
    the manifest certifies a bundled-source typed gene database."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()

    result = screen(S1, datadir)

    assert result.exit_code == 0, result.stderr
    assert f"gspec: materializing bundled database eco_dec (16 records) into {datadir}" in (
        result.stderr
    )
    db_dir = datadir / "eco_dec"
    manifest = read_manifest(db_dir / "gspec-manifest.json")
    assert manifest.n_records == 16
    assert manifest.source == "bundled"
    assert manifest.typing_schema == "gspec.typing/2"
    bundled = find_bundled("eco_dec")
    assert bundled is not None
    assert manifest.license == (bundled.metadata.license or None)
    assert manifest.note == (bundled.metadata.note or None)
    assert (db_dir / "typing.json").is_file()
    assert (db_dir / "sequences.nin").is_file()
    floors = json.loads((db_dir / "floors.json").read_text(encoding="utf-8"))
    assert floors == {"schema": "gspec.floors/1", "default": None, "genes": {"pic": 90.0}}
    genes = {line.split("\t")[5] for line in result.stdout.splitlines()[1:]}
    assert genes == {"aggR", "pic", "uidA"}


def test_screen_is_idempotent_and_quiet_suppresses_the_note(tmp_path: Path) -> None:
    """Given a materialized eco_dec, When screening again, Then no rebuild
    happens (no materializing note, manifest bytes unchanged); with --quiet
    even the first materialization note is silent."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    first = screen(S1, datadir)
    assert first.exit_code == 0, first.stderr
    manifest_path = datadir / "eco_dec" / "gspec-manifest.json"
    before = manifest_path.read_bytes()

    second = screen(S2, datadir)

    assert second.exit_code == 0, second.stderr
    assert "materializing" not in second.stderr
    assert manifest_path.read_bytes() == before

    other = tmp_path / "quiet-dd"
    other.mkdir()
    silent = screen(S1, other, "--quiet")
    assert silent.exit_code == 0, silent.stderr
    assert silent.stderr == ""
    assert (other / "eco_dec" / "gspec-manifest.json").is_file()


def test_screen_bootstraps_a_missing_datadir_for_bundled(tmp_path: Path) -> None:
    """Given a --datadir that does not exist at all (fresh machine), When
    screening against a bundled database, Then the datadir is created and
    the database materialized — zero-network first use; a NON-bundled db
    keeps the typed DATADIR_NOT_FOUND error."""
    missing = tmp_path / "does" / "not" / "exist"
    result = screen(S1, missing)
    assert result.exit_code == 0, result.stderr
    assert (missing / "eco_dec" / "gspec-manifest.json").is_file()

    other = tmp_path / "also-missing"
    failure = runner.invoke(app, ["screen", str(S1), "--db", "card", "--datadir", str(other)])
    assert failure.exit_code == 4
    assert json.loads(failure.stderr)["code"] == "DATADIR_NOT_FOUND"


def test_db_list_bundled_to_installed_transition(tmp_path: Path) -> None:
    """Given an empty datadir, When `db list`, Then eco_dec renders as a
    bundled row (vendor from bundled.json, STATUS bundled) between the
    registry rows and any local extras; after one screen the same row reads
    installed (16) and the JSON entry flips installed/source stays bundled."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()

    before = runner.invoke(app, ["db", "list", "--datadir", str(datadir)])
    assert before.exit_code == 0
    lines = before.stdout.splitlines()
    bundled_rows = [line for line in lines if line.startswith("eco_dec\t")]
    assert bundled_rows == [
        "eco_dec\tDiarrheagenic E. coli marker panel (GB 4789.6 + risk-monitoring designation)"
        "\tbundled\tnucl\tgene\tcommand\tgspec-curated (public-domain sources)"
    ]
    bundled_all = set(bundled_names())
    first_bundled = next(
        index for index, line in enumerate(lines[1:], start=1) if line.split("\t")[0] in bundled_all
    )
    registry_rows = lines[1:first_bundled]
    assert registry_rows and all(
        row.split("\t")[2] == "available" for row in registry_rows if row.split("\t")[2] != "local"
    )

    assert screen(S1, datadir).exit_code == 0
    after = runner.invoke(app, ["db", "list", "--datadir", str(datadir)])
    assert after.exit_code == 0
    assert (
        "eco_dec\tDiarrheagenic E. coli marker panel (GB 4789.6 + risk-monitoring designation)"
        "\tinstalled (16)\tnucl\tgene\tcommand\tgspec-curated (public-domain sources)"
        in after.stdout
    )

    as_json = runner.invoke(app, ["db", "list", "--datadir", str(datadir), "--json"])
    entry = {
        e["name"]: e for e in json.loads(as_json.stdout)["providers"] if e["name"] == "eco_dec"
    }["eco_dec"]
    assert entry["source"] == "bundled"
    assert entry["installed"] is True
    assert entry["records"] == 16


def test_dec_designation_matrix_against_the_bundled_database(tmp_path: Path) -> None:
    """Given the bundled eco_dec (typed gspec.typing/2), When the three
    DEC matrix samples run the two-stage pipeline (screen -o table, then
    typing table), Then the dual-scheme calls hold — the equivalence lock
    with the inline engine's former calls: aggR+pic → EAEC/EAEC, pic+astA
    → EAEC/non-DEC (the headline scheme divergence), stx2a+escV hybrid →
    EHEC/EHEC."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    assert screen(S1, datadir).exit_code == 0

    assert phenotypes(S1, datadir, tmp_path) == {"gb4789_6": "EAEC", "risk_monitoring": "EAEC"}
    assert phenotypes(S2, datadir, tmp_path) == {"gb4789_6": "EAEC", "risk_monitoring": "non-DEC"}
    assert phenotypes(S3, datadir, tmp_path) == {"gb4789_6": "EHEC", "risk_monitoring": "EHEC"}


def test_typed_screen_golden_hybrid_and_headline(tmp_path: Path) -> None:
    """Given the bundled eco_dec and the hybrid + headline samples, When
    screened as the DEFAULT format (multi-file, --nopath), Then the output
    is the pure frozen 15-column abricate table — typed and untyped gene
    databases screen byte-identically (the inverted former
    phenotype-column golden; designation now renders via `gspec typing`)."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    result = runner.invoke(
        app,
        [
            "screen",
            str(S3),
            str(S2),
            "--db",
            "eco_dec",
            "--datadir",
            str(datadir),
            "--nopath",
            "--quiet",
        ],
    )
    assert result.exit_code == 0, result.stderr
    assert result.stdout == (GOLDEN / "eco_dec_typed.tsv").read_text(encoding="utf-8")
    for line in result.stdout.splitlines():
        if line.startswith("# gspec: file-end"):
            continue
        assert len(line.split("\t")) == 15


def test_typing_golden_hybrid_and_headline(tmp_path: Path) -> None:
    """Given the screened hybrid + headline tables, When typed as the
    DEFAULT TSV, Then the eight-column designation output is byte-identical
    to the committed golden — the hybrid's EHEC/EHEC beside the headline
    EAEC/non-DEC divergence."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    table = tmp_path / "screen.tsv"
    screened = runner.invoke(
        app,
        [
            "screen",
            str(S3),
            str(S2),
            "--db",
            "eco_dec",
            "--datadir",
            str(datadir),
            "--nopath",
            "-o",
            str(table),
            "--format",
            "tsv",
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    result = runner.invoke(app, ["typing", str(table), "--datadir", str(datadir), "--quiet"])
    assert result.exit_code == 0, result.stderr
    assert result.stdout == (GOLDEN / "eco_dec_typing.tsv").read_text(encoding="utf-8")


def test_typing_genes_column_lists_sorted_present_genes(tmp_path: Path) -> None:
    """Given the screened hybrid + headline tables, When typed as TSV, Then
    every row closes with its FILE's present gene names — sorted
    alphabetically, ``;``-joined with no space — the same list repeating on
    each of the FILE's scheme rows (the audit trail behind the call)."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    table = tmp_path / "screen.tsv"
    screened = runner.invoke(
        app,
        [
            "screen",
            str(S3),
            str(S2),
            "--db",
            "eco_dec",
            "--datadir",
            str(datadir),
            "--nopath",
            "-o",
            str(table),
            "--format",
            "tsv",
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    result = runner.invoke(app, ["typing", str(table), "--datadir", str(datadir), "--quiet"])
    assert result.exit_code == 0, result.stderr
    lines = result.stdout.splitlines()
    assert lines[0].split("\t")[3] == "FORMULA"  # column follows PHENOTYPE
    assert lines[0].split("\t")[4] == "GENES"  # then the hits behind the call
    hybrid = [line for line in lines[1:] if line.startswith("dec_s3_stx2a_escV_aggR_uidA.fasta")]
    headline = [line for line in lines[1:] if line.startswith("dec_s2_pic_astA_uidA.fasta")]
    assert len(hybrid) == 2 and len(headline) == 2
    assert [line.split("\t")[4] for line in hybrid] == ["aggR;escV;stx2a;uidA"] * 2
    assert [line.split("\t")[4] for line in headline] == ["astA;pic;uidA"] * 2


# --------------------------------------------------- untyped gene bundle (vf) --


def test_screen_materializes_bundled_vpa_vf_and_calls_all_markers(tmp_path: Path) -> None:
    """Given the bundled vpa_vf (the INSDC-rebuilt haemolysin panel) and a
    sample built from the BUNDLE's own sequences (each marker its own
    contig — zero network), When screening --db vpa_vf, Then the gene
    bundle materializes and every record calls itself at 100% — four rows,
    the two trh alleles resolved per contig by the best subject."""
    sample = tmp_path / "panel.fna"
    sample.write_bytes((BUNDLED_ROOT / "vpa_vf" / "sequences").read_bytes())
    datadir = tmp_path / "datadir"
    datadir.mkdir()

    result = screen_db(sample, datadir, "vpa_vf", "--quiet")

    assert result.exit_code == 0, result.stderr
    rows = [line.split("\t") for line in result.stdout.splitlines() if not line.startswith("#")]
    assert sorted(row[5] for row in rows) == ["tdh", "tlh", "trh", "trh"]
    assert all(row[9] == "100.00" and row[10] == "100.00" for row in rows)
    alleles = sorted(row[12] for row in rows if row[5] == "trh")
    assert alleles == ["QGG36210.1", "XLX46591.1"]


def test_screen_materializes_bundled_cam_vf_and_calls_all_markers(tmp_path: Path) -> None:
    """Given the bundled cam_vf (the INSDC-rebuilt C. jejuni virulence
    panel) and a sample built from the BUNDLE's own sequences, When
    screening --db cam_vf, Then the bundle materializes and all sixteen
    markers call themselves at 100% — one row per contig, the two cgtA
    alleles resolved per contig by the best subject."""
    sample = tmp_path / "panel.fna"
    sample.write_bytes((BUNDLED_ROOT / "cam_vf" / "sequences").read_bytes())
    datadir = tmp_path / "datadir"
    datadir.mkdir()

    result = screen_db(sample, datadir, "cam_vf", "--quiet")

    assert result.exit_code == 0, result.stderr
    rows = [line.split("\t") for line in result.stdout.splitlines() if not line.startswith("#")]
    assert len(rows) == 16
    assert sorted(row[5] for row in rows) == [
        "cdtA",
        "cdtB",
        "cdtC",
        "cgtA",
        "cgtA",
        "cgtB",
        "ciaB",
        "cstII",
        "ggt",
        "hcp",
        "virB10",
        "virB11",
        "virB4",
        "virB8",
        "virB9",
        "wlaN",
    ]
    assert all(row[9] == "100.00" and row[10] == "100.00" for row in rows)


def test_screen_materializes_bundled_cdi_vf_and_calls_all_markers(tmp_path: Path) -> None:
    """Given the bundled cdi_vf (the INSDC-rebuilt C. difficile toxin
    panel) and a sample built from the BUNDLE's own sequences, When
    screening --db cdi_vf, Then the bundle materializes and all four toxin
    markers call themselves at 100%."""
    sample = tmp_path / "panel.fna"
    sample.write_bytes((BUNDLED_ROOT / "cdi_vf" / "sequences").read_bytes())
    datadir = tmp_path / "datadir"
    datadir.mkdir()

    result = screen_db(sample, datadir, "cdi_vf", "--quiet")

    assert result.exit_code == 0, result.stderr
    rows = [line.split("\t") for line in result.stdout.splitlines() if not line.startswith("#")]
    assert sorted(row[5] for row in rows) == ["cdtA", "cdtB", "tcdA", "tcdB"]
    assert all(row[9] == "100.00" and row[10] == "100.00" for row in rows)


def test_screen_materializes_bundled_sau_ent_and_calls_all_markers(tmp_path: Path) -> None:
    """Given the bundled sau_ent (the indexofire/enterotoxin conversion with
    the sel27/sel28 nomenclature correction, ten curated INSDC additions,
    and the nuc species control) and a sample built from the BUNDLE's own
    sequences, When screening --db sau_ent, Then the bundle materializes
    with forty-one rows at 100 %: one per contig, the multi-allele genes
    (SEC x3; SEI/SEN/SEU/TSST-1 x2) each resolved to their own accession by
    the best subject, and the relabelled sel28 carries Zhang's MF370874
    accession while sel27 is the MN450304 sequence."""
    sample = tmp_path / "panel.fna"
    sample.write_bytes((BUNDLED_ROOT / "sau_ent" / "sequences").read_bytes())
    datadir = tmp_path / "datadir"
    datadir.mkdir()

    result = screen_db(sample, datadir, "sau_ent", "--quiet")

    assert result.exit_code == 0, result.stderr
    rows = [line.split("\t") for line in result.stdout.splitlines() if not line.startswith("#")]
    assert len(rows) == 41
    genes = [row[5] for row in rows]
    assert genes.count("sec") == 3
    assert genes.count("tsst1") == 2
    assert genes.count("sei") == 2 and genes.count("sen") == 2 and genes.count("seu") == 2
    assert "selu2" in genes and "seo" in genes and "nuc" in genes
    assert "sel27" in genes and "sel28" in genes and "sel30" in genes
    assert "sel31" in genes and "sel32" in genes and "sel33" in genes
    assert "se02" in genes
    sel28_acc = {row[12] for row in rows if row[5] == "sel28"}
    sel27_acc = {row[12] for row in rows if row[5] == "sel27"}
    assert sel28_acc == {"MN450304:2472-3197"}
    assert sel27_acc == {"MF370874.1:3420-4172"}
    sec_alleles = sorted(row[12] for row in rows if row[5] == "sec")
    assert sec_alleles == ["AF217235:c1229-2044", "X05815.1:118-918", "X51661:36-836"]
    assert all(row[9] == "100.00" and row[10] == "100.00" for row in rows)


def test_screen_materializes_bundled_cje_cpsv2_and_types_two_loci(tmp_path: Path) -> None:
    """Given the bundled cje_cpsv2 (the landed CjejuniTyper Penner panel)
    and two single-locus samples carrying the HS19 and HS63 records from
    the BUNDLE's own sequences (plus the lpxA control), When screened then
    typed, Then the bundle materializes and each sample designates its own
    category — and a sample carrying BOTH loci stays untypeable, proving
    the mutual-exclusion rules (one genome carries one capsule)."""
    src = (BUNDLED_ROOT / "cje_cpsv2" / "sequences").read_text(encoding="utf-8")

    def write_sample(path: Path, genes: set[str]) -> None:
        with path.open("w") as out:
            take = False
            for line in src.splitlines():
                if line.startswith(">"):
                    take = any(f"gene={name}" in line for name in genes)
                if take:
                    out.write(line + "\n")

    datadir = tmp_path / "datadir"
    datadir.mkdir()
    for genes, expected in ({"HS19", "lpxA"}, "HS19"), ({"HS63", "lpxA"}, "HS63"):
        sample = tmp_path / f"loci_{'_'.join(sorted(genes))}.fna"
        write_sample(sample, genes)
        table = tmp_path / f"{sample.stem}.tsv"
        screened = runner.invoke(
            app,
            [
                "screen",
                str(sample),
                "--db",
                "cje_cpsv2",
                "--datadir",
                str(datadir),
                "-o",
                str(table),
                "--quiet",
            ],
        )
        assert screened.exit_code == 0, screened.stderr
        typed = runner.invoke(app, ["typing", str(table), "--datadir", str(datadir), "--quiet"])
        assert typed.exit_code == 0, typed.stderr
        calls = [line.split("\t")[2] for line in typed.stdout.splitlines()[1:]]
        assert calls == [expected]

    both = tmp_path / "loci_conflict.fna"
    write_sample(both, {"HS19", "HS63", "lpxA"})
    table = tmp_path / "conflict.tsv"
    screened = runner.invoke(
        app,
        [
            "screen",
            str(both),
            "--db",
            "cje_cpsv2",
            "--datadir",
            str(datadir),
            "-o",
            str(table),
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    typed = runner.invoke(app, ["typing", str(table), "--datadir", str(datadir), "--quiet"])
    assert typed.exit_code == 0, typed.stderr
    assert typed.stdout.splitlines()[1].split("\t")[2].startswith("untypeable")


# ------------------------------------------------------- typed cluster bundle --


def test_screen_auto_materializes_bundled_cluster_database(tmp_path: Path) -> None:
    """Given a datadir that does not exist at all (fresh machine) and a
    synthetic carrier built from the BUNDLE's own locus FASTA (OL3 + KL6 —
    zero network, no real GBKs), When screening --db vpa_ok as JSON, Then
    the datadir bootstraps, the cluster bundle materializes through the
    cluster pipeline (loci note, kind-cluster manifest stamped
    source=bundled with typing_schema gspec.typing/2 and the MIT content
    license, typing.json a byte-copy of the committed asset), and the
    screen renders gspec.cluster/2 calling O3:K6 — the install-and-use
    headline."""
    sample = tmp_path / "carrier.fna"
    loci_fasta_from_bundle("vpa_ok", sample, "OL3", "KL6")
    missing = tmp_path / "does" / "not" / "exist"

    result = screen_db(sample, missing, "vpa_ok", "--format", "json")

    assert result.exit_code == 0, result.stderr
    assert f"materializing bundled database vpa_ok ({VPA_OK_LOCI} loci) into {missing}" in (
        result.stderr
    )
    db_dir = missing / "vpa_ok"
    manifest = read_manifest(db_dir / "gspec-manifest.json")
    assert manifest.kind == "cluster"
    assert manifest.source == "bundled"
    assert manifest.n_records == VPA_OK_LOCI
    assert manifest.typing_schema == "gspec.typing/2"
    assert manifest.license == "MIT (database content)"
    bundled = find_bundled("vpa_ok")
    assert bundled is not None and bundled.typing_path is not None
    assert (db_dir / "typing.json").read_bytes() == bundled.typing_path.read_bytes()
    assert (db_dir / "features.json").is_file()
    assert bundled.profile_path is not None
    assert (db_dir / "cluster.json").read_bytes() == bundled.profile_path.read_bytes()
    assert bundled.gene_families_path is not None
    assert (db_dir / "gene_families.json").read_bytes() == bundled.gene_families_path.read_bytes()
    assert (db_dir / "sequences.nin").is_file()
    report = json.loads(result.stdout)
    assert report["schema"] == "gspec.cluster/2"
    phenotypes = report["files"][0]["phenotypes"]
    assert phenotypes["o_group"]["phenotype"] == "O3"
    assert phenotypes["k_group"]["phenotype"] == "K6"
    assert phenotypes["o_group"]["locus_status"] == "known"
    assert phenotypes["k_group"]["locus_status"] == "known"
    assert phenotypes["o_group"]["locus_confidence"] == "typeable"
    assert phenotypes["k_group"]["locus_confidence"] == "typeable"
    assert phenotypes["serotype"]["phenotype"] == "O3:K6"


def test_cluster_bundle_materialization_is_idempotent_and_quiet(
    tmp_path: Path,
) -> None:
    """Given a materialized vpa_ok cluster bundle, When screening again,
    Then no rebuild happens (no materializing note, manifest bytes
    unchanged, db list row flips bundled → installed (195) with kind
    cluster); with --quiet even the first materialization is silent."""
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    sample = tmp_path / "carrier.fna"
    loci_fasta_from_bundle("vpa_ok", sample, "OL3", "KL6")
    first = screen_db(sample, datadir, "vpa_ok")
    assert first.exit_code == 0, first.stderr
    manifest_path = datadir / "vpa_ok" / "gspec-manifest.json"
    before = manifest_path.read_bytes()

    second = screen_db(sample, datadir, "vpa_ok")

    assert second.exit_code == 0, second.stderr
    assert "materializing" not in second.stderr
    assert manifest_path.read_bytes() == before

    listing = runner.invoke(app, ["db", "list", "--datadir", str(datadir), "--json"])
    entry = {e["name"]: e for e in json.loads(listing.stdout)["providers"]}["vpa_ok"]
    assert entry["source"] == "bundled"
    assert entry["installed"] is True
    assert entry["records"] == VPA_OK_LOCI
    assert entry["kind"] == "cluster"

    other = tmp_path / "quiet-dd"
    silent = screen_db(sample, other, "vpa_ok", "--quiet")
    assert silent.exit_code == 0, silent.stderr
    assert silent.stderr == ""
    assert (other / "vpa_ok" / "gspec-manifest.json").is_file()


def test_every_bundle_declares_a_content_license() -> None:
    """Given the wheel's audited bundles, When metadata is parsed, Then every
    one carries a machine-readable content license (the policy gate cannot be
    checked from prose alone)."""
    for database in bundled_databases():
        assert database.metadata.license, database.name


def test_screen_detail_emits_rich_locus_maps(tmp_path: Path) -> None:
    """Given a cluster screen with --detail, When JSON is requested, Then
    the document carries compact phenotypes plus rich per-locus evidence."""
    sample = tmp_path / "carrier.fna"
    loci_fasta_from_bundle("vpa_ok", sample, "OL3", "KL6")
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    result = screen_db(sample, datadir, "vpa_ok", "--format", "json", "--detail", "--quiet")
    assert result.exit_code == 0, result.stderr
    document = json.loads(result.stdout)
    assert document["schema"] == "gspec.locus_map/1"
    file_entry = document["files"][0]
    assert "OL3" in file_entry["locus_maps"]
    assert file_entry["locus_maps"]["OL3"]["quality"]["status"] == "pass"
    assert file_entry["phenotypes"]["o_group"]["phenotype"] == "O3"


def test_screen_detail_requires_json(tmp_path: Path) -> None:
    """Given --detail without JSON, When the cluster screen runs, Then it is
    a usage error instead of silently dropping the rich payload."""
    sample = tmp_path / "carrier.fna"
    loci_fasta_from_bundle("vpa_ok", sample, "OL3", "KL6")
    datadir = tmp_path / "datadir"
    datadir.mkdir()
    result = screen_db(sample, datadir, "vpa_ok", "--detail", "--quiet")
    assert result.exit_code == 2
    envelope = json.loads(result.stderr.splitlines()[-1])
    assert envelope["code"] == "USAGE_ERROR"
