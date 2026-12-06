"""The cje_penner recipe: cje_cpsv2 locus + Poly 2015 PCR brackets.

These tests exercise the real recipe shipped under ``scripts/cje_penner``:
the composite is built into a temporary datadir from the bundled
``cje_cpsv2`` panel, then synthetic carriers are screened through the real
CLI.  The synthetic genome is a full CPS locus (so the base call is stable)
plus the Poly 2015 amplicon that supplies the bracket band.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

gseek = pytest.importorskip("gseek")

from click.testing import CliRunner  # noqa: E402

from gspec.cli import app  # noqa: E402
from gspec.composite.build import build_composite  # noqa: E402
from gspec.db.bundled import find_bundled, materialize_bundled  # noqa: E402
from gspec.dbcodec import decode_seqid  # noqa: E402
from gspec.fasta import iter_fasta  # noqa: E402

RECIPE = Path(__file__).resolve().parents[1] / "scripts" / "cje_penner"


def _records(db_name: str) -> dict[tuple[str, str], str]:
    bundled = find_bundled(db_name)
    assert bundled is not None
    records: dict[tuple[str, str], str] = {}
    for record in iter_fasta(bundled.sequences_path):
        meta = decode_seqid(record.id, default_db=db_name)
        records.setdefault((meta.gene, meta.accession), record.sequence)
    return records


def _find(records: dict[tuple[str, str], str], gene: str, accession_part: str | None = None) -> str:
    for (candidate, accession), sequence in records.items():
        if candidate == gene and (accession_part is None or accession_part in accession):
            return sequence
    raise AssertionError(f"missing {gene!r} / {accession_part!r}")


@pytest.fixture(scope="module")
def penner_datadir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """One materialized cje_cpsv2 + cje_penner composite for the module."""
    if shutil.which("blastn") is None or shutil.which("makeblastdb") is None:
        pytest.skip("BLAST+ is not installed")
    datadir = tmp_path_factory.mktemp("cje_penner_datadir")
    materialize_bundled("cje_cpsv2", datadir)
    materialize_bundled("cje_cps", datadir)
    build_composite(RECIPE / "composite.json", datadir, bundle=True)
    return datadir


def _sample(tmp_path: Path, name: str, locus: str, accession: str, amplicon: str | None) -> Path:
    v2 = _records("cje_cpsv2")
    cps = _records("cje_cps")
    sequences = [_find(v2, locus, accession)]
    if amplicon is not None:
        sequences.append(_find(cps, amplicon))
    sequences.append(_find(v2, "lpxA"))
    path = tmp_path / f"{name}.fa"
    path.write_text(
        "".join(f">{name}_{index}\n{sequence}\n" for index, sequence in enumerate(sequences)),
        encoding="utf-8",
    )
    return path


def _custom_sample(tmp_path: Path, name: str, sequences: list[str]) -> Path:
    path = tmp_path / f"{name}.fa"
    path.write_text(
        "".join(f">{name}_{index}\n{sequence}\n" for index, sequence in enumerate(sequences)),
        encoding="utf-8",
    )
    return path


def _screen_call(penner_datadir: Path, sample: Path) -> dict[str, object]:
    result = CliRunner().invoke(
        app,
        [
            "screen",
            "-d",
            "cje_penner",
            "-D",
            str(penner_datadir),
            "-f",
            "json",
            str(sample),
            "--quiet",
        ],
    )
    assert result.exit_code == 0, result.stderr
    return json.loads(result.stdout)["files"][0]


@pytest.mark.parametrize(
    ("name", "locus", "accession", "amplicon", "expected"),
    [
        ("hs4c_hs16", "HS4c", "CjejuniTyper:HS4", "HS4B", "HS4c (HS16/64*)"),
        ("hs45c_hs32", "HS45c", "CjejuniTyper:HS32", None, "HS45c (HS32*)"),
        ("hs15c_hs58", "HS15c", "CjejuniTyper:HS58", None, "HS15c (HS58*)"),
        ("hs5_31c_hs31", "HS5_31c", "CjejuniTyper:HS5_31", "HS15", "HS5_31c (HS31*)"),
        ("hs1c_hs44", "HS1c", "CjejuniTyper:HS44", None, "HS1c (HS44*)"),
    ],
)
def test_cje_penner_synthetic_bracket(
    tmp_path: Path,
    penner_datadir: Path,
    name: str,
    locus: str,
    accession: str,
    amplicon: str | None,
    expected: str,
) -> None:
    """Given a full CPS locus plus the paper's bracket band, When the composite
    runs, Then the base category is refined to the expected genomic subtype."""
    sample = _sample(tmp_path, name, locus, accession, amplicon)
    result = CliRunner().invoke(
        app,
        [
            "screen",
            "-d",
            "cje_penner",
            "-D",
            str(penner_datadir),
            "-f",
            "json",
            str(sample),
            "--quiet",
        ],
    )
    assert result.exit_code == 0, result.stderr
    document = json.loads(result.stdout)
    call = document["files"][0]
    assert call["phenotype"] == expected
    assert call["stage"] == "pcr"


def test_cje_penner_without_bracket_keeps_the_locus_call(
    tmp_path: Path, penner_datadir: Path
) -> None:
    """A locus with no bracket band stays at the conservative category."""
    sample = _sample(tmp_path, "hs4c_plain", "HS4c", "CjejuniTyper:HS4", None)
    result = CliRunner().invoke(
        app,
        [
            "screen",
            "-d",
            "cje_penner",
            "-D",
            str(penner_datadir),
            "-f",
            "json",
            str(sample),
            "--quiet",
        ],
    )
    assert result.exit_code == 0, result.stderr
    call = json.loads(result.stdout)["files"][0]
    assert call["phenotype"] == "HS4c (HS4/13/43/50/62/65 complex)"
    assert call["stage"] == "locus"


def test_cje_penner_falls_back_to_amplicon_when_locus_is_absent(
    tmp_path: Path, penner_datadir: Path
) -> None:
    """A draft that carries only the HS16 amplicons (no 15-42 kb locus) is
    amplicon-only: the fallback fills the untypeable locus call at tier AMP."""
    v2 = _records("cje_cpsv2")
    cps = _records("cje_cps")
    sample = _custom_sample(
        tmp_path,
        "hs16_amplicon_only",
        [_find(cps, gene) for gene in ("HS4A", "HS4B", "HS52")] + [_find(v2, "lpxA")],
    )
    call = _screen_call(penner_datadir, sample)
    assert call["phenotype"] == "HS16"
    assert call["stage"] == "amplicon"
    assert call["tier"] == "AMP"


def test_cje_penner_amplicon_only_without_lpxa_is_untypeable(
    tmp_path: Path, penner_datadir: Path
) -> None:
    """Without the lpxA QC control the amplicon scheme cannot designate; the
    composite must return untypeable rather than aborting on the empty locus
    table."""
    cps = _records("cje_cps")
    sample = _custom_sample(
        tmp_path,
        "hs16_no_lpxa",
        [_find(cps, gene) for gene in ("HS4A", "HS4B", "HS52")],
    )
    call = _screen_call(penner_datadir, sample)
    assert call["phenotype"] == "untypeable (atypical/novel CPS locus or non-jejuni)"
    assert call["stage"] == "-"


def test_cje_penner_locus_wins_over_amplicon(tmp_path: Path, penner_datadir: Path) -> None:
    """A successful full-locus call is never replaced by an amplicon conflict."""
    v2 = _records("cje_cpsv2")
    cps = _records("cje_cps")
    sample = _custom_sample(
        tmp_path,
        "hs53_plus_hs16_amplicons",
        [_find(v2, "HS53", "CjejuniTyper:HS53")]
        + [_find(cps, gene) for gene in ("HS4A", "HS4B", "HS52")]
        + [_find(v2, "lpxA")],
    )
    call = _screen_call(penner_datadir, sample)
    assert call["phenotype"] == "HS53"
    assert call["stage"] == "locus"
