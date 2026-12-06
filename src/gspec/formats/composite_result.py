"""``gspec.composite_result/1`` — the public result of a composite pipeline."""

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

COMPOSITE_RESULT_SCHEMA = "gspec.composite_result/1"


class CompositeStageResult(BaseModel, frozen=True):
    """One declared stage, as it appears in the result document."""

    name: str
    kind: Literal["db", "kmer", "pcr", "mash"]
    db: str
    scheme: str | None = None
    tier: str
    min_score: float
    require_confidence: Literal["high", "any"]
    primers: str | None = None
    library: str | None = None


class CompositeCallEvidence(BaseModel, frozen=True):
    """A typed call from a db/kmer/mash stage."""

    phenotype: str
    score: float
    confidence: str
    scheme: str


class CompositeProductsEvidence(BaseModel, frozen=True):
    """PCR products from a pcr stage."""

    products: list[str]


CompositeEvidence = CompositeCallEvidence | CompositeProductsEvidence


class CompositeFileResult(BaseModel, frozen=True):
    """One input's fused call plus every stage's raw evidence."""

    file: str
    phenotype: str
    tier: str
    stage: str
    score: float
    evidence: dict[str, CompositeEvidence | None]


class CompositeResultDocument(BaseModel, frozen=True):
    """The full ``gspec.composite_result/1`` document."""

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.composite_result/1"] = Field(
        default=COMPOSITE_RESULT_SCHEMA, alias="schema"
    )
    pipeline: str
    created_at: str
    stages: tuple[CompositeStageResult, ...]
    files: tuple[CompositeFileResult, ...]
