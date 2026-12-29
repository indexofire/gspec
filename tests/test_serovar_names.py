"""Chinese serovar display names: the embedded table and --serovar-lang zh."""

from __future__ import annotations

import csv
import json
import re
import subprocess
import sys
from io import StringIO
from pathlib import Path

import pytest
from click.testing import CliRunner, Result
from pydantic import ValidationError

from gspec.cli import app
from gspec.db.bundled import find_bundled, materialize_bundled
from gspec.dbcodec import decode_seqid
from gspec.fasta import iter_fasta
from gspec.mcp.server import serve
from gspec.typing.results import PhenotypeScore, SchemeCall, ScoreComponent
from gspec.typing.serotype_models import (
    SerotypeDocument,
    SerotypeDocumentV2,
    read_serotype_document,
)
from gspec.typing.serovar_names import SerovarNameTable

REPO = Path(__file__).resolve().parents[1]
ASSET = REPO / "src" / "gspec" / "data" / "dbs" / "sen_sero"
NAME_TABLE = REPO / "scripts" / "salmonella" / "serovar_names_zh.tsv"
IMPORTER = REPO / "scripts" / "salmonella" / "import_upstream.py"

runner = CliRunner()


def _script_table() -> dict[str, str]:
    text = NAME_TABLE.read_text(encoding="utf-8")
    rows = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    reader = csv.DictReader(rows, delimiter="\t")
    return {row["en"]: row["zh"] for row in reader}


def _minimal_panel(mapping: dict[str, str]) -> dict[str, object]:
    return {
        "schema": "gspec.serotype/2",
        "name": "zh_test",
        "antigens": [{"key": "o", "entries": [{"name": "4", "genes": ["o_4"]}]}],
        "formulas": [{"o": "4", "h1": "i", "h2": "1,2", "serovar": "Typhimurium"}],
        "serovar_names_zh": mapping,
    }


def test_bundled_panel_embeds_the_curated_zh_table() -> None:
    document = read_serotype_document(ASSET / "serotype.json")
    assert isinstance(document, SerotypeDocumentV2)
    assert document.serovar_names_zh == _script_table()
    assert document.serovar_names_zh["Typhimurium"] == "鼠伤寒"
    assert document.serovar_names_zh["Enteritidis"] == "肠炎"
    assert document.serovar_names_zh["Heidelberg"] == "海德堡"
    assert document.serovar_names_zh["Paratyphi B var. Java"] == "乙型副伤寒爪哇变种"
    assert document.serovar_names_zh["Typhimurium monophasic variant"] == "鼠伤寒单相变异株"
    named = {
        row.serovar
        for row in document.formulas
        if re.fullmatch(r"[A-Za-z][A-Za-z' .()-]*", row.serovar)
        and not re.match(r"^(I|II|IIIa|IIIb|IV|V|VI)\s", row.serovar)
    }
    assert len(named) == 1534
    assert set(document.serovar_names_zh) == named
    assert len(document.serovar_names_zh) == 1534
    assert all(
        re.search(r"[\u4e00-\u9fff]", value) is not None
        for value in document.serovar_names_zh.values()
    )


@pytest.mark.parametrize(
    "mapping",
    [
        {"": "鼠伤寒"},
        {"Typhimurium": ""},
        {"Typhimurium": "鼠\n伤寒"},
        {"Typhi\tmurium": "鼠伤寒"},
    ],
)
def test_serotype_documents_reject_unsafe_zh_names(mapping: dict[str, str]) -> None:
    with pytest.raises(ValidationError):
        SerotypeDocumentV2.model_validate(_minimal_panel(mapping))
    with pytest.raises(ValidationError):
        SerotypeDocument.model_validate(
            {
                "schema": "gspec.serotype/1",
                "name": "zh_test",
                "rules": [{"phenotype": "X", "requires": ["a"]}],
                "serovar_names_zh": mapping,
            }
        )


def test_name_table_localizes_call_fields_and_note_tokens() -> None:
    table = SerovarNameTable(
        {
            "Typhimurium": "鼠伤寒",
            "Goldcoast": "黄金海岸",
            "Brikama": "布里卡马",
            "Paratyphi C": "丙型副伤寒",
            "Choleraesuis": "猪霍乱",
            "Typhisuis": "猪伤寒",
        }
    )
    call = SchemeCall(
        phenotype="Typhimurium",
        score=1.0,
        confidence="high",
        components=(ScoreComponent(name="antigen:o_B__3", score=1.0),),
        runner_up=PhenotypeScore(phenotype="Brikama", score=0.5),
        ambiguous=(
            PhenotypeScore(phenotype="Goldcoast", score=1.0),
            PhenotypeScore(phenotype="Brikama", score=1.0),
        ),
        neighbours=("Typhimurium 99.88", "UnmappedVar 95.00"),
        notes=(
            "formula shared with Brikama",
            "nomenclature priority: Goldcoast over Brikama",
            "nearest reference genomes: Typhimurium 99.88",
        ),
    )
    localized = table.call(call)
    assert localized.phenotype == "鼠伤寒"
    assert localized.runner_up is not None and localized.runner_up.phenotype == "布里卡马"
    assert [entry.phenotype for entry in localized.ambiguous] == ["黄金海岸", "布里卡马"]
    assert localized.neighbours == ("鼠伤寒 99.88", "UnmappedVar 95.00")
    assert localized.notes == (
        "formula shared with 布里卡马",
        "nomenclature priority: 黄金海岸 over 布里卡马",
        "nearest reference genomes: 鼠伤寒 99.88",
    )
    # The structured fields stay localized even when a phenotype is a report-all
    # combination or an unmapped fallback.
    combined = SchemeCall(
        phenotype="Paratyphi C or Choleraesuis or Typhisuis",
        score=1.0,
        confidence="medium",
    )
    assert table.call(combined).phenotype == "丙型副伤寒或猪霍乱或猪伤寒"
    unknown = SchemeCall(phenotype="Not Salmonella", score=0.0, confidence="low")
    assert table.call(unknown).phenotype == "Not Salmonella"
    assert SerovarNameTable({}).call(unknown) is unknown


@pytest.fixture(scope="module")
def sen_sero_run(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Path]:
    root = tmp_path_factory.mktemp("sen_zh")
    datadir = root / "dd"
    materialize_bundled("sen_sero", datadir, quiet=True)
    bundled = find_bundled("sen_sero")
    assert bundled is not None
    genes = {
        decode_seqid(record.id, "sen_sero").gene: record.sequence
        for record in iter_fasta(bundled.sequences_path)
    }
    genome = root / "typhimurium.fna"
    genome.write_text(
        ">ctg1\n" + "".join(genes[gene] for gene in ("o_B__3", "h1_i", "h2_1_2")) + "\n",
        encoding="utf-8",
    )
    table = root / "screen.tsv"
    screened = runner.invoke(
        app,
        [
            "screen",
            str(genome),
            "-d",
            "sen_sero",
            "--datadir",
            str(datadir),
            "-N",
            "-o",
            str(table),
            "--quiet",
        ],
    )
    assert screened.exit_code == 0, screened.stderr
    return datadir, table


def test_typing_scheme_selection_on_serotype_database(
    sen_sero_run: tuple[Path, Path],
) -> None:
    """Given the single-scheme serotype panel, When --scheme names
    `serotype`, Then the call renders; an unknown name fails typed with the
    available scheme listed."""
    datadir, table = sen_sero_run
    selected = runner.invoke(
        app,
        [
            "typing",
            str(table),
            "--datadir",
            str(datadir),
            "--scheme",
            "serotype",
            "--format",
            "json",
            "--quiet",
        ],
    )
    assert selected.exit_code == 0, selected.stderr
    document = json.loads(selected.stdout)
    assert list(document["files"][0]["phenotypes"]) == ["serotype"]
    unknown = runner.invoke(
        app,
        ["typing", str(table), "--datadir", str(datadir), "--scheme", "other", "--quiet"],
    )
    assert unknown.exit_code == 5
    envelope = json.loads(unknown.stderr.splitlines()[-1])
    assert envelope["code"] == "TYPING_UNKNOWN_SCHEME"
    assert envelope["context"]["available"] == "serotype"


def test_typing_serovar_lang_zh_localizes_tsv_json_and_md(
    sen_sero_run: tuple[Path, Path],
) -> None:
    datadir, table = sen_sero_run

    def invoke(*extra: str) -> Result:
        return runner.invoke(
            app,
            [
                "typing",
                str(table),
                "--datadir",
                str(datadir),
                "--quiet",
                *extra,
            ],
            catch_exceptions=False,
        )

    english = invoke()
    assert english.exit_code == 0
    assert "\tTyphimurium\t" in english.stdout
    assert "鼠伤寒" not in english.stdout
    explicit_en = invoke("--serovar-lang", "en")
    assert explicit_en.stdout == english.stdout

    chinese = invoke("--serovar-lang", "zh")
    assert chinese.exit_code == 0
    rows = [line.split("\t") for line in chinese.stdout.splitlines()]
    header, body = rows[0], rows[1]
    assert header[2] == "PHENOTYPE"
    assert body[2] == "鼠伤寒"
    assert "Typhimurium" not in chinese.stdout
    alias = invoke("--lang", "zh")
    assert alias.stdout == chinese.stdout
    assert "鼠伤寒" in invoke("--format", "md", "--lang", "zh").stdout

    payload = invoke("--format", "json", "--serovar-lang", "zh")
    document = json.loads(payload.stdout)
    call = document["files"][0]["phenotypes"]["serotype"]
    assert call["phenotype"] == "鼠伤寒"
    assert all("Typhimurium" not in note for note in call["notes"])
    invalid = runner.invoke(
        app,
        [
            "typing",
            str(table),
            "--datadir",
            str(datadir),
            "--serovar-lang",
            "fr",
        ],
    )
    assert invalid.exit_code == 2


def test_mcp_typing_accepts_serovar_lang(
    sen_sero_run: tuple[Path, Path],
) -> None:
    datadir, table = sen_sero_run
    request = {
        "jsonrpc": "2.0",
        "id": 1,
        "method": "tools/call",
        "params": {
            "name": "typing",
            "arguments": {
                "table": table.read_text(encoding="utf-8"),
                "datadir": str(datadir),
                "serovar_lang": "zh",
            },
        },
    }
    out = StringIO()
    serve(StringIO(json.dumps(request) + "\n"), out)
    response = json.loads(out.getvalue().splitlines()[0])
    result = response["result"]
    assert result["isError"] is False
    document = json.loads(result["content"][0]["text"])
    assert document["files"][0]["phenotypes"]["serotype"]["phenotype"] == "鼠伤寒"


def test_import_upstream_embeds_only_relevant_zh_names(tmp_path: Path) -> None:
    sistr = tmp_path / "sistr"
    (sistr / "antigens").mkdir(parents=True)
    (sistr / "antigens" / "wzy.fasta").write_text(
        ">ref|gene|O:4\n" + "ACGT" * 200 + "\n", encoding="utf-8"
    )
    (sistr / "antigens" / "fliC.fasta").write_text(
        ">ref|gene|i\n" + "TTTT" * 200 + "\n", encoding="utf-8"
    )
    (sistr / "antigens" / "fljB.fasta").write_text(
        ">ref|gene|1,2\n" + "GGGG" * 200 + "\n", encoding="utf-8"
    )
    formulas = sistr / "formulas.csv"
    formulas.write_text("Serovar,Serogroup,H1,H2\nTyphimurium,O:4,i,1,2\n", encoding="utf-8")
    dest = tmp_path / "db"
    imported = subprocess.run(
        [
            sys.executable,
            str(IMPORTER),
            "sistr",
            "--source",
            str(sistr),
            "--formulas",
            str(formulas),
            "--dest",
            str(dest),
            "--name",
            "sal_sistr",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert imported.returncode == 0, imported.stderr
    raw = json.loads((dest / "serotype.json").read_text(encoding="utf-8"))
    assert raw["serovar_names_zh"] == {"Typhimurium": "鼠伤寒"}
    assert "Heidelberg" not in raw["serovar_names_zh"]
