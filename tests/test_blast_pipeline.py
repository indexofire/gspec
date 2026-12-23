"""Pipeline tests for run_blastn: native normalization feeds the gseek bridge.

The legacy subprocess pipeline is gone; gspec normalizes the input natively and
hands the FASTA text and typed parameters to ``run_blast_gseek``.
"""

from pathlib import Path

import pytest

from gspec.align import blast
from gspec.db.core import Database
from gspec.errors import InputError
from gspec.report import ScreeningParams

LOWERCASE_FASTA = ">contig1\nacgtacgtac\n"


def fakedb(tmp_path: Path) -> Database:
    return Database(name="fakedb", path=tmp_path, sequences_path=tmp_path / "sequences")


def test_blastn_normalizes_fasta_and_delegates_to_gseek(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Given a lowercase FASTA query and --debug, When run_blastn runs, Then
    the uppercase re-emitted FASTA and typed params reach gseek and stderr
    carries the normalize/gseek diagnostics."""
    query = tmp_path / "contigs.fa"
    query.write_text(LOWERCASE_FASTA, encoding="utf-8")
    params = ScreeningParams(db="fakedb", minid=80.0, mincov=80.0, threads=1)
    database = fakedb(tmp_path)
    captured: dict[str, object] = {}
    sentinel = blast.BlastRow(
        qseqid="contig1",
        qstart=1,
        qend=10,
        qlen=10,
        sseqid="target",
        sstart=1,
        send=10,
        slen=10,
        sstrand="plus",
        evalue=1e-20,
        length=10,
        pident=100.0,
        gaps=0,
        gapopen=0,
        stitle="target gene",
    )

    def fake_gseek(
        fasta_text: str,
        db: Database,
        screening: ScreeningParams,
        *,
        dbtype: str,
        debug: bool = False,
    ) -> list[blast.BlastRow]:
        captured.update(fasta=fasta_text, db=db, params=screening, dbtype=dbtype, debug=debug)
        return [sentinel]

    monkeypatch.setattr(blast, "run_blast_gseek", fake_gseek)

    rows = blast.run_blastn(query, database, params, dbtype="nucl", debug=True)

    assert rows == [sentinel]
    assert captured == {
        "fasta": ">contig1\nACGTACGTAC\n",
        "db": database,
        "params": params,
        "dbtype": "nucl",
        "debug": True,
    }
    assert f"gspec: normalize: {query} (fasta)" in capsys.readouterr().err


def test_run_blastn_protein_reports_minid_note(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Given a protein database in abricate-compat mode, When run_blastn runs,
    Then the legacy note says --minid is not applied and the dbtype reaches gseek."""
    query = tmp_path / "contigs.fa"
    query.write_text(LOWERCASE_FASTA, encoding="utf-8")
    params = ScreeningParams(db="fakedb", threads=1)
    database = fakedb(tmp_path)

    def no_rows(*args: object, **kwargs: object) -> list[blast.BlastRow]:
        return []

    monkeypatch.setattr(blast, "run_blast_gseek", no_rows)

    assert blast.run_blastn(query, database, params, dbtype="prot", compat_abricate=True) == []

    assert (
        "--minid is not applied to protein databases (abricate parity)" in capsys.readouterr().err
    )


def test_run_blastn_invalid_input_is_typed_input_error(tmp_path: Path) -> None:
    """Given unreadable sequence input, When run_blastn runs, Then the
    native converter raises INVALID_INPUT before gseek is called."""
    query = tmp_path / "junk.txt"
    query.write_text("this is not sequence data at all\n", encoding="utf-8")
    params = ScreeningParams(db="fakedb", threads=1)

    with pytest.raises(InputError) as excinfo:
        blast.run_blastn(query, fakedb(tmp_path), params, dbtype="nucl")

    assert excinfo.value.code == "INVALID_INPUT"
