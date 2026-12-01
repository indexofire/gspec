"""Mash stages: a sketch library of labelled reference genomes as a pipeline's evidence source.

A ``kind: "mash"`` stage calls a genome's nearest label in a sketch library
(``mash dist``, no alignment). It is the pipeline's fifth method family beside
alignment (``db``), k-mer sets (``kmer``) and in-silico PCR (``pcr``). A fake
``mash`` on PATH answers with canned distances per genome, so the rules and the
plumbing are pinned without the binary.
"""

from __future__ import annotations

import json
import os
import stat
from collections.abc import Callable
from pathlib import Path

import pytest
from click.testing import CliRunner
from pydantic import ValidationError

from gspec.align.mash import Neighbour, load_sketch_library
from gspec.composite.calls import Call, FileCall
from gspec.composite.mash import mash_call
from gspec.composite.models import CompositeStage, read_composite
from gspec.composite.render import render_composite_json, render_composite_tsv
from gspec.db.bundled import find_bundled, materialize_bundled
from gspec.errors import DatabaseError, InputError
from gspec.fasta import iter_fasta

runner = CliRunner()
#: sketch -> label
LABELS = {
    "ref1": "Typhimurium",
    "ref2": "Typhimurium",
    "ref3": "Enteritidis",
    "ref4": "Typhimurium monophasic variant",
}
#: genome name suffix -> {sketch: (distance, matching hashes)}
ANSWERS = {
    "typhi": {"ref1": ("0.001", "990"), "ref2": ("0.004", "960"), "ref3": ("0.05", "700")},
    "near": {"ref3": ("0.008", "940"), "ref1": ("0.03", "850")},
    "far": {"ref3": ("0.08", "700")},
    "tied": {"ref1": ("0.0010", "990"), "ref4": ("0.0015", "988"), "ref3": ("0.05", "700")},
    "sparse": {"ref1": ("0.001", "300")},
    "quiet": {},
}


def _library(tmp_path: Path, *, name: str = "lib") -> Path:
    directory = tmp_path / name
    directory.mkdir()
    (directory / "refs.msh").write_bytes(b"placeholder")
    (directory / "labels.tsv").write_text(
        "sketch\tlabel\n" + "".join(f"{sketch}\t{label}\n" for sketch, label in LABELS.items()),
        encoding="utf-8",
    )
    (directory / "mash.json").write_text(
        json.dumps(
            {
                "schema": "gspec.sketchdb/1",
                "name": "tiny",
                "sketches": "refs.msh",
                "labels": "labels.tsv",
                "k": 21,
                "hashes": 1000,
            }
        ),
        encoding="utf-8",
    )
    return directory


@pytest.fixture()
def fake_mash(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Callable[[], list[list[str]]]:
    """A `mash` on PATH that answers by the query's name; returns the argv-log reader."""
    binary = tmp_path / "bin" / "mash"
    binary.parent.mkdir(exist_ok=True)
    # one log per invocation: with -j several fakes append at once, and a shared
    # file would interleave their lines
    logs = tmp_path / "argv"
    logs.mkdir()
    lines = [
        "#!/bin/sh",
        f'printf "%s\\t" "$@" > "{logs}/$$"',
        f'printf "\\n" >> "{logs}/$$"',
        'case "$7" in',
    ]
    for suffix, answer in ANSWERS.items():
        lines.append(f"  *{suffix}.fna)")
        for sketch, (distance, matching) in answer.items():
            lines.append(f'    printf "{sketch}\\t$7\\t{distance}\\t0\\t{matching}/1000\\n"')
        lines.append("    ;;")
    lines += ["esac", "exit 0", ""]
    binary.write_text("\n".join(lines), encoding="utf-8")
    binary.chmod(binary.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{binary.parent}{os.pathsep}{os.environ.get('PATH', '')}")

    def calls() -> list[list[str]]:
        written = sorted(logs.iterdir(), key=lambda path: path.stat().st_mtime_ns)
        return [
            line.rstrip("\t").split("\t")
            for path in written
            for line in path.read_text().splitlines()
        ]

    return calls


def _stage(**overrides: object) -> CompositeStage:
    payload: dict[str, object] = {"kind": "mash", "name": "mash", "db": "refs", "tier": "M"}
    payload.update(overrides)
    return CompositeStage.model_validate(payload)


def _evidence(result: FileCall, stage: str) -> Call:
    """One stage's call in a file result (a call here, never a PCR string)."""
    value = dict(result.evidence)[stage]
    assert isinstance(value, Call), value
    return value


def _neighbours(*rows: tuple[str, float, int]) -> list[Neighbour]:
    return [
        Neighbour(sketch, LABELS[sketch], distance, matching, 1000)
        for sketch, distance, matching in rows
    ]


def _genome(tmp_path: Path, suffix: str) -> Path:
    path = tmp_path / f"{suffix}.fna"
    path.write_text(">ctg1\nACGT\n", encoding="utf-8")
    return path


def _pipeline(tmp_path: Path, *stages: dict[str, object]) -> Path:
    path = tmp_path / "composite.json"
    path.write_text(
        json.dumps(
            {
                "schema": "gspec.composite/1",
                "name": "mash_demo",
                "fallback": "untypeable",
                "stages": list(stages),
            }
        ),
        encoding="utf-8",
    )
    return path


# --------------------------------------------------------------------------- the rule


def test_the_nearest_label_is_the_call_and_its_distance_sets_the_confidence() -> None:
    close = mash_call(_neighbours(("ref1", 0.001, 990), ("ref2", 0.004, 960)), _stage())
    assert close == Call(phenotype="Typhimurium", score=0.999, confidence="high", scheme="mash")
    # one label, several sketches: the nearest sketch of the label is the evidence
    farther = mash_call(_neighbours(("ref3", 0.008, 940), ("ref1", 0.03, 850)), _stage())
    assert farther == Call(phenotype="Enteritidis", score=0.992, confidence="medium", scheme="mash")
    assert mash_call([], _stage()) == Call(
        phenotype=None, score=0.0, confidence="low", scheme="mash"
    )


def test_beyond_max_distance_the_nearest_label_is_evidence_only() -> None:
    """A distant neighbour names its label at low confidence, which the cascade
    never accepts — the same convention as a marker scheme's own fallback."""
    call = mash_call(_neighbours(("ref3", 0.08, 700)), _stage())
    assert call == Call(phenotype="Enteritidis", score=0.92, confidence="low", scheme="mash")
    assert mash_call(_neighbours(("ref3", 0.04, 700)), _stage()).confidence == "medium"


def test_a_tie_within_the_margin_is_never_accepted() -> None:
    """Typhimurium and its monophasic variant share a genome: a second label
    within `margin` of the nearest reads `A or B` at low confidence, so the next
    stage decides; with a wide enough margin the tie holds even for a runner-up
    a little further off."""
    call = mash_call(_neighbours(("ref1", 0.001, 990), ("ref4", 0.0015, 988)), _stage())
    assert call == Call(
        phenotype="Typhimurium or Typhimurium monophasic variant",
        score=0.999,
        confidence="low",
        scheme="mash",
    )
    decided = mash_call(
        _neighbours(("ref1", 0.001, 990), ("ref4", 0.0015, 988)), _stage(margin=0.0004)
    )
    assert decided.phenotype == "Typhimurium" and decided.confidence == "high"
    three_way = mash_call(
        _neighbours(("ref1", 0.001, 990), ("ref4", 0.002, 988), ("ref3", 0.0025, 985)),
        _stage(margin=0.002),
    )
    assert three_way.phenotype == "Typhimurium or Typhimurium monophasic variant or Enteritidis"


def test_a_poorly_shared_neighbour_is_no_evidence() -> None:
    """A small distance on few shared hashes means little: below `min_shared`
    the label is reported at low confidence and never accepted."""
    call = mash_call(_neighbours(("ref1", 0.001, 300)), _stage())
    assert call == Call(phenotype="Typhimurium", score=0.999, confidence="low", scheme="mash")
    assert mash_call(_neighbours(("ref1", 0.001, 300)), _stage(min_shared=0.2)).confidence == "high"


# --------------------------------------------------------------------------- running


def test_a_mash_stage_calls_the_genome_from_the_library(
    tmp_path: Path, fake_mash: Callable[[], list[list[str]]]
) -> None:
    from gspec.composite.run import run_composite

    _library(tmp_path)
    document = read_composite(
        _pipeline(
            tmp_path, {"kind": "mash", "name": "mash", "db": "refs", "tier": "M", "library": "lib"}
        )
    )
    result = run_composite(
        [_genome(tmp_path, "typhi"), _genome(tmp_path, "near")], document, datadir=None, jobs=2
    )

    assert [(call.phenotype, call.stage, call.tier) for call in result] == [
        ("Typhimurium", "mash", "M"),
        ("Enteritidis", "mash", "M"),
    ]
    assert result[0].score == 0.999 and result[1].score == 0.992
    assert _evidence(result[0], "mash").confidence == "high"
    # every genome went through `mash dist` against the library with its hash count
    assert sorted(argv[-1].rsplit("/", 1)[1] for argv in fake_mash()) == ["near.fna", "typhi.fna"]
    assert all(argv[argv.index("-s") + 1] == "1000" for argv in fake_mash())


def test_ties_and_distant_neighbours_fall_through_to_the_next_stage(
    tmp_path: Path, fake_mash: Callable[[], list[list[str]]]
) -> None:
    """A strict stage accepts only a close, unique neighbour; the loose stage
    behind it takes what is merely near; a tie or a far genome is untypeable,
    with the tie and the far label still in the evidence."""
    from gspec.composite.run import run_composite

    _library(tmp_path)
    document = read_composite(
        _pipeline(
            tmp_path,
            {
                "kind": "mash",
                "name": "strict",
                "db": "refs",
                "tier": "A",
                "library": "lib",
                "require_confidence": "high",
            },
            {
                "kind": "mash",
                "name": "loose",
                "db": "refs",
                "tier": "C",
                "library": "lib",
                "min_score": 0.99,
            },
        )
    )
    genomes = [_genome(tmp_path, name) for name in ("typhi", "near", "tied", "far", "sparse")]
    result = run_composite(genomes, document, datadir=None)

    assert [(call.phenotype, call.stage) for call in result] == [
        ("Typhimurium", "strict"),
        ("Enteritidis", "loose"),
        ("untypeable", "-"),
        ("untypeable", "-"),
        ("untypeable", "-"),
    ]
    assert (
        _evidence(result[2], "strict").phenotype == "Typhimurium or Typhimurium monophasic variant"
    )
    assert _evidence(result[3], "loose").phenotype == "Enteritidis"
    assert _evidence(result[3], "loose").confidence == "low"
    assert _evidence(result[4], "strict").confidence == "low"
    assert _evidence(result[4], "loose").confidence == "low"


def test_a_database_may_declare_the_library(
    tmp_path: Path, fake_mash: Callable[[], list[list[str]]]
) -> None:
    """Without `library`, the stage's `db` is a database and the library is the
    one it declares beside itself (mash.json) — the library a plain screen of
    that database takes its neighbours from."""
    from gspec.composite.run import run_composite

    library = _library(tmp_path)
    datadir = tmp_path / "datadir"
    panel = datadir / "panel_db"
    panel.mkdir(parents=True)
    (panel / "sequences").write_text(
        ">gspec|db=panel_db|gene=A|acc=a|func=x A\nACGT\n", encoding="utf-8"
    )
    (panel / "gspec-manifest.json").write_text(
        json.dumps(
            {
                "schema": "gspec.manifest/1",
                "name": "panel_db",
                "source_urls": ["local"],
                "fetched_at": "2026-01-01T00:00:00Z",
                "sha256": "0" * 64,
                "n_records": 1,
                "dbtype": "nucl",
                "kind": "gene",
            }
        ),
        encoding="utf-8",
    )
    document = json.loads((library / "mash.json").read_text(encoding="utf-8"))
    document.update(sketches=str(library / "refs.msh"), labels=str(library / "labels.tsv"))
    (panel / "mash.json").write_text(json.dumps(document), encoding="utf-8")
    pipeline = _pipeline(tmp_path, {"kind": "mash", "name": "mash", "db": "panel_db", "tier": "M"})

    result = run_composite([_genome(tmp_path, "typhi")], read_composite(pipeline), datadir=datadir)

    assert result[0].phenotype == "Typhimurium"


def test_a_mash_stage_without_any_library_is_a_typed_error(
    tmp_path: Path, fake_mash: Callable[[], list[list[str]]]
) -> None:
    from gspec.composite.run import run_composite

    datadir = tmp_path / "datadir"
    panel = datadir / "panel_db"
    panel.mkdir(parents=True)
    (panel / "sequences").write_text(
        ">gspec|db=panel_db|gene=A|acc=a|func=x A\nACGT\n", encoding="utf-8"
    )
    (panel / "gspec-manifest.json").write_text(
        json.dumps(
            {
                "schema": "gspec.manifest/1",
                "name": "panel_db",
                "source_urls": ["local"],
                "fetched_at": "2026-01-01T00:00:00Z",
                "sha256": "0" * 64,
                "n_records": 1,
                "dbtype": "nucl",
                "kind": "gene",
            }
        ),
        encoding="utf-8",
    )
    without = read_composite(
        _pipeline(tmp_path, {"kind": "mash", "name": "mash", "db": "panel_db"})
    )
    with pytest.raises(DatabaseError) as refused:
        run_composite([_genome(tmp_path, "typhi")], without, datadir=datadir)
    assert refused.value.code == "COMPOSITE_MALFORMED" and "sketch library" in str(refused.value)

    absent = read_composite(
        _pipeline(tmp_path, {"kind": "mash", "name": "mash", "db": "refs", "library": "gone"})
    )
    with pytest.raises(DatabaseError) as missing:
        run_composite([_genome(tmp_path, "typhi")], absent, datadir=None)
    assert missing.value.code == "SKETCHLIB_NOT_FOUND"


def test_the_result_carries_the_stage_and_its_evidence(
    tmp_path: Path, fake_mash: Callable[[], list[list[str]]]
) -> None:
    from gspec.composite.run import run_composite

    _library(tmp_path)
    document = read_composite(
        _pipeline(
            tmp_path, {"kind": "mash", "name": "mash", "db": "refs", "tier": "M", "library": "lib"}
        )
    )
    result = run_composite([_genome(tmp_path, "typhi")], document, datadir=None)

    payload = json.loads(render_composite_json(result, document))
    (stage,) = payload["stages"]
    assert stage["kind"] == "mash" and stage["library"] == "lib" and stage["db"] == "refs"
    (entry,) = payload["files"]
    assert entry["phenotype"] == "Typhimurium" and entry["stage"] == "mash"
    assert entry["evidence"]["mash"] == {
        "phenotype": "Typhimurium",
        "score": 0.999,
        "confidence": "high",
        "scheme": "mash",
    }
    assert "mash=Typhimurium(0.9990)" in render_composite_tsv(result, document)


# --------------------------------------------------------------------------- the document


def test_a_library_is_mash_only_and_a_high_confidence_call_must_be_acceptable(
    tmp_path: Path,
) -> None:
    with pytest.raises(ValidationError, match="mash-only"):
        _stage(kind="kmer", library="lib", sets=[{"set": "s", "phenotype": "p"}])
    with pytest.raises(ValidationError, match="exceeds max_distance"):
        _stage(max_distance=0.001, strong_distance=0.002)


def test_mash_stage_defaults(tmp_path: Path) -> None:
    stage = _stage()
    assert (stage.max_distance, stage.margin, stage.strong_distance, stage.min_shared) == (
        0.05,
        0.002,
        0.002,
        0.5,
    )
    assert stage.library is None and stage.tier == "M"


# --------------------------------------------------------------------------- installing


def test_a_relative_library_travels_with_the_installed_document(
    tmp_path: Path, fake_mash: Callable[[], list[list[str]]]
) -> None:
    """`db build NAME -C composite.json` copies the library's three files beside
    the document under the library's own name, so the stage's relative path
    resolves from the datadir; an absolute library is not copied."""
    from gspec.composite.build import build_composite

    _library(tmp_path)
    (tmp_path / "elsewhere").mkdir()
    absolute = _library(tmp_path, name="elsewhere/abs_lib")
    pipeline = _pipeline(
        tmp_path,
        {"kind": "mash", "name": "near", "db": "refs", "library": "lib"},
        {
            "kind": "mash",
            "name": "far",
            "db": "refs",
            "library": str(absolute / "mash.json"),
            "max_distance": 0.0005,
            "strong_distance": 0.0001,
        },
    )
    datadir = tmp_path / "datadir"
    installed = build_composite(pipeline, datadir)
    target = installed.parent
    assert sorted(path.name for path in (target / "lib").iterdir()) == [
        "labels.tsv",
        "mash.json",
        "refs.msh",
    ]
    assert not (target / "elsewhere").exists()
    assert load_sketch_library(target / "lib").labels == LABELS

    from gspec.composite.run import run_composite

    result = run_composite([_genome(tmp_path, "typhi")], read_composite(installed), datadir=datadir)
    assert result[0].phenotype == "Typhimurium" and result[0].stage == "near"


def test_a_mash_stage_without_a_library_needs_its_database_installed(tmp_path: Path) -> None:
    from gspec.composite.build import build_composite

    pipeline = _pipeline(tmp_path, {"kind": "mash", "name": "mash", "db": "panel_db"})
    with pytest.raises(DatabaseError) as refused:
        build_composite(pipeline, tmp_path / "datadir")
    assert refused.value.code == "DATABASE_NOT_FOUND"


def test_a_missing_relative_library_is_an_input_error(tmp_path: Path) -> None:
    from gspec.composite.build import build_composite

    pipeline = _pipeline(
        tmp_path, {"kind": "mash", "name": "mash", "db": "refs", "library": "gone"}
    )
    with pytest.raises(InputError) as refused:
        build_composite(pipeline, tmp_path / "datadir")
    assert refused.value.code == "INPUT_NOT_FOUND"


def test_gene_stage_caches_know_whether_the_database_prescreens(
    tmp_path: Path, fake_mash: Callable[[], list[list[str]]]
) -> None:
    """A composite's gene stage screens its database through the same path as
    `gspec screen`, so a database that declares a sketch library gains the
    neighbour rows; a table cached without them is stale, and the cache key
    says which."""
    from gspec.composite.gene import screen_gene_table
    from gspec.composite.stages import gene_params, stage_database
    from gspec.screening.defaults import screen_defaults

    bundled = find_bundled("sen_sero")
    assert bundled is not None
    datadir = tmp_path / "dd"
    materialize_bundled("sen_sero", datadir, quiet=True)
    # the bundle ships a library whose labels the fake mash does not name; this
    # test brings its own below, so start from the database without one
    declared = datadir / "sen_sero" / "mash.json"
    declared.unlink()
    genome = tmp_path / "typhi.fna"
    records = list(iter_fasta(bundled.sequences_path))
    genome.write_text(
        "".join(f">{record.id}\n{record.sequence}\n" for record in records[:3]), encoding="utf-8"
    )
    cache = tmp_path / "cache"

    def table() -> str:
        probe = _pipeline(tmp_path, {"kind": "db", "name": "probe", "db": "sen_sero"})
        database = stage_database(read_composite(probe), "sen_sero", datadir)
        params = gene_params(database, screen_defaults(database), 1)
        return screen_gene_table(
            database, [genome], params, datadir=datadir, jobs=1, quiet=True, cache_dir=cache
        )

    def gene_rows(text: str) -> list[str]:
        return [line for line in text.splitlines() if "\tmash__" not in line]

    plain = table()
    assert "mash__" not in plain and len(gene_rows(plain)) > 1
    assert [path.name for path in cache.iterdir() if "-plain-" in path.name]

    library = _library(tmp_path)
    document = json.loads((library / "mash.json").read_text(encoding="utf-8"))
    document.update(sketches=str(library / "refs.msh"), labels=str(library / "labels.tsv"))
    declared.write_text(json.dumps(document), encoding="utf-8")

    with_prescreen = table()
    neighbour_rows = [line for line in with_prescreen.splitlines() if "\tmash__" in line]
    assert [row.split("\t")[5] for row in neighbour_rows] == [
        "mash__Typhimurium",
        "mash__Enteritidis",
    ]
    assert gene_rows(with_prescreen) == gene_rows(plain)
    assert [path.name for path in cache.iterdir() if "-mash-" in path.name]
