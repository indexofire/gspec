"""`--compat abricate` and the gspec-vs-abricate behavior switch.

Default gspec keeps product punctuation and enforces `--minid` on protein
databases; `--compat abricate` opts into the frozen legacy surface (comma
stripping, protein minid ignored with the upstream note, sidecars ignored,
gene-DB contig tsv/csv only).
"""

import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from gspec.align.blast import BlastRow
from gspec.cli import app
from gspec.db.core import Database, make_blast_db
from gspec.dbcodec import encode_seqid
from gspec.report import ScreeningParams
from gspec.screening.contigs import OutputFormat, run_screen
from gspec.screening.floors import FLOORS_FILENAME

FIXTURE_DB_DIR = Path(__file__).parent / "data" / "db"
CONTIGS = Path(__file__).parent / "data" / "contigs"

runner = CliRunner()


@pytest.fixture()
def datadir(tmp_path: Path) -> Path:
    target = tmp_path / "datadir"
    shutil.copytree(FIXTURE_DB_DIR, target)
    make_blast_db(target / "tinyamr" / "sequences", "tinyamr")
    return target


def screen(datadir: Path, *extra: str) -> Result:
    return runner.invoke(
        app,
        [
            "screen",
            "--db",
            "tinyamr",
            "--datadir",
            str(datadir),
            "--nopath",
            *extra,
        ],
    )


def test_compat_abricate_tsv_matches_default_output(datadir: Path) -> None:
    """Given a sidecar-free gene database, When screened with and without
    --compat abricate, Then stdout is byte-identical."""
    default = screen(datadir, str(CONTIGS / "full.fa"))
    compat = screen(datadir, "--compat", "abricate", str(CONTIGS / "full.fa"))
    assert default.exit_code == 0, default.stderr
    assert compat.exit_code == 0, compat.stderr
    assert compat.stdout == default.stdout


def test_compat_abricate_ignores_database_floors(datadir: Path) -> None:
    """Given a floors.json sidecar that drops the fixture hit, When screened
    normally vs with --compat abricate, Then default drops it and compat keeps
    it (sidecars are ignored for abricate compatibility)."""
    (datadir / "tinyamr" / FLOORS_FILENAME).write_text(
        '{"schema": "gspec.floors/1", "default": null, "genes": {"sul1": 99.0}}',
        encoding="utf-8",
    )
    default = screen(datadir, str(CONTIGS / "gap.fa"))
    compat = screen(datadir, "--compat", "abricate", str(CONTIGS / "gap.fa"))
    assert default.exit_code == 0, default.stderr
    assert compat.exit_code == 0, compat.stderr
    assert "sul1" not in default.stdout
    assert "sul1" in compat.stdout


def test_compat_abricate_ignores_malformed_screen_json(datadir: Path) -> None:
    """Given a malformed screen.json sidecar, When screening normally it is
    rejected, but with --compat abricate it is ignored and the screen succeeds."""
    (datadir / "tinyamr" / "screen.json").write_text("{not json", encoding="utf-8")
    default = screen(datadir, str(CONTIGS / "full.fa"))
    compat = screen(datadir, "--compat", "abricate", str(CONTIGS / "full.fa"))
    assert default.exit_code == 4
    assert compat.exit_code == 0, compat.stderr
    assert "tetA" in compat.stdout


def test_compat_abricate_rejects_json_and_extensions(datadir: Path) -> None:
    """Given --compat abricate, When combined with json output, merge-fragments,
    or reads mode, Then exit 2 with a USAGE_ERROR envelope."""
    cases = [
        ["--compat", "abricate", "--format", "json"],
        ["--compat", "abricate", "--merge-fragments"],
        ["--compat", "abricate", "--no-mash"],
        ["--compat", "abricate", "--r1", str(CONTIGS / "full.fa")],
    ]
    for extra in cases:
        result = screen(datadir, *extra, str(CONTIGS / "full.fa"))
        assert result.exit_code == 2, (extra, result.stderr)
        assert '"code":"USAGE_ERROR"' in result.stderr


def test_default_enforces_protein_minid_and_compat_ignores_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Given a blastx hit at 50% identity and --minid 80, When screened
    normally vs with compat_abricate, Then default drops the hit while compat
    keeps it and prints the legacy protein-minid note."""
    from gspec.align import blast as blast_module

    db_dir = tmp_path / "tinyprot"
    db_dir.mkdir()
    (db_dir / "sequences").write_text(">tox\nACDEFGHIKLMNPQRSTVWY\n", encoding="utf-8")
    database = Database(
        name="tinyprot", path=db_dir, sequences_path=db_dir / "sequences", kind="gene"
    )
    query = tmp_path / "query.fa"
    query.write_text(">contig1\nACGTACGTACGT\n", encoding="utf-8")
    sseqid = encode_seqid("tinyprot", "tox", "ACC", ["virulence"])
    row = BlastRow(
        qseqid="contig1",
        qstart=1,
        qend=12,
        qlen=12,
        sseqid=sseqid,
        sstart=1,
        send=20,
        slen=20,
        sstrand="plus",
        evalue=1e-5,
        length=20,
        pident=50.0,
        gaps=0,
        gapopen=0,
        stitle=sseqid + " toxin",
    )

    def fake_blast_gseek(*args: object, **kwargs: object) -> list[BlastRow]:
        return [row]

    monkeypatch.setattr(blast_module, "run_blast_gseek", fake_blast_gseek)
    params = ScreeningParams(db="tinyprot", minid=80.0, mincov=80.0)

    normal = blast_module.screen_file(query, database, params, dbtype="prot")
    assert normal.hits == ()
    compat = blast_module.screen_file(query, database, params, dbtype="prot", compat_abricate=True)
    assert [hit.gene for hit in compat.hits] == ["tox"]
    assert "--minid is not applied to protein databases" in capsys.readouterr().err


def test_run_screen_compat_rejects_cluster_db(tmp_path: Path) -> None:
    """Given compat_abricate on a non-gene database, When run_screen runs,
    Then USAGE_ERROR fires instead of pretending cluster output is abricate."""
    from gspec.errors import UsageError

    db_dir = tmp_path / "clusterdb"
    db_dir.mkdir()
    (db_dir / "sequences").write_text(">locusA\nACGT\n", encoding="utf-8")
    (db_dir / "composite.json").write_text("{}", encoding="utf-8")
    from gspec.records import Manifest, write_manifest

    write_manifest(
        Manifest(
            name="clusterdb",
            source_urls=(),
            fetched_at="2026-01-01T00:00:00Z",
            sha256="0" * 64,
            n_records=1,
            dbtype="nucl",
            kind="cluster",
        ),
        db_dir / "gspec-manifest.json",
    )
    with pytest.raises(UsageError) as excinfo:
        run_screen(
            [CONTIGS / "full.fa"],
            "clusterdb",
            tmp_path,
            80.0,
            80.0,
            1,
            1,
            None,
            quiet=True,
            noheader=False,
            nopath=True,
            debug=False,
            output_format=OutputFormat.tsv,
            compat_abricate=True,
        )
    assert "--compat abricate applies to gene databases only" in str(excinfo.value)
