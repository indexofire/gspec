"""Composite result rendering: the gspec.composite_result/1 document and its table."""

from datetime import UTC, datetime
from pathlib import PurePath

from gspec.composite.calls import Call, FileCall
from gspec.composite.models import CompositeDocument
from gspec.formats.composite_result import (
    COMPOSITE_RESULT_SCHEMA,
    CompositeCallEvidence,
    CompositeFileResult,
    CompositeProductsEvidence,
    CompositeResultDocument,
    CompositeStageResult,
)
from gspec.formats.csvutil import delimited_line
from gspec.formats.json import utc_timestamp


def evidence_cell(value: Call | str | None) -> str:
    """One stage's evidence as a table cell: a call, a PCR product list, or ``-``."""
    if isinstance(value, str):
        return value
    if value is None or not value.phenotype:
        return "-"
    return f"{value.phenotype}({value.score:.4f})"


_COMPOSITE_COLUMNS = ("FILE", "PIPELINE", "PHENOTYPE", "TIER", "STAGE", "SCORE", "EVIDENCE")


def composite_tsv_preamble(*, noheader: bool = False, as_csv: bool = False) -> str:
    """The composite table's header chunk, or "" under ``noheader``."""
    return "" if noheader else delimited_line(_COMPOSITE_COLUMNS, as_csv=as_csv)


def composite_tsv_file_chunk(
    result: FileCall,
    document: CompositeDocument,
    *,
    nopath: bool = False,
    as_csv: bool = False,
) -> str:
    """One file's composite table row, the streaming unit."""
    evidence = "|".join(f"{name}={evidence_cell(value)}" for name, value in result.evidence)
    return delimited_line(
        (
            PurePath(result.file).name if nopath else result.file,
            document.name,
            result.phenotype,
            result.tier,
            result.stage,
            f"{result.score:.4f}",
            evidence,
        ),
        as_csv=as_csv,
    )


def render_composite_tsv(
    results: list[FileCall],
    document: CompositeDocument,
    *,
    noheader: bool = False,
    nopath: bool = False,
    as_csv: bool = False,
) -> str:
    """One row per file: the fused call plus every stage's raw call as evidence.

    ``as_csv`` renders RFC 4180 CSV rows; the default remains raw TSV.
    """
    return composite_tsv_preamble(noheader=noheader, as_csv=as_csv) + "".join(
        composite_tsv_file_chunk(result, document, nopath=nopath, as_csv=as_csv)
        for result in results
    )


def evidence_document(
    value: Call | str | None,
) -> CompositeCallEvidence | CompositeProductsEvidence | None:
    """One stage's evidence in the JSON result: call object, PCR string, or null."""
    if isinstance(value, str):
        return CompositeProductsEvidence(products=value.split("+") if value else [])
    if value is None or not value.phenotype:
        return None
    return CompositeCallEvidence(
        phenotype=value.phenotype,
        score=round(value.score, 4),
        confidence=value.confidence,
        scheme=value.scheme,
    )


def render_composite_json(
    results: list[FileCall], document: CompositeDocument, *, now: datetime | None = None
) -> str:
    """``gspec.composite_result/1`` — the fused call plus per-stage evidence."""
    stamp = utc_timestamp(now or datetime.now(UTC))
    payload = CompositeResultDocument(
        pipeline=document.name,
        created_at=stamp,
        stages=tuple(
            CompositeStageResult(
                name=stage.name,
                kind=stage.kind,
                db=stage.db,
                scheme=stage.scheme,
                tier=stage.tier,
                min_score=stage.min_score,
                require_confidence=stage.require_confidence,
                primers=stage.primers,
                # mash stages: the sketch library by its document path (None:
                # the db database's own); other stages: None
                library=stage.library,
            )
            for stage in document.stages
        ),
        files=tuple(
            CompositeFileResult(
                file=result.file,
                phenotype=result.phenotype,
                tier=result.tier,
                stage=result.stage,
                score=round(result.score, 4),
                evidence={name: evidence_document(value) for name, value in result.evidence},
            )
            for result in results
        ),
    )
    return payload.model_dump_json(by_alias=True, indent=2) + "\n"


__all__ = [
    "COMPOSITE_RESULT_SCHEMA",
    "composite_tsv_file_chunk",
    "composite_tsv_preamble",
    "evidence_cell",
    "evidence_document",
    "render_composite_json",
    "render_composite_tsv",
]
