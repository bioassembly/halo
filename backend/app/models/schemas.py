"""HALO Pydantic models v1 — API + extractor contract (Phase 3/4)."""
from typing import Literal

from pydantic import BaseModel, Field, field_validator, model_validator

Confidence = Field(ge=0.0, le=1.0)
CuratorStatus = Literal["pending", "approved", "rejected", "requires_validation"]
StudyType = Literal["human_rct", "human_cohort", "in_vivo_mouse", "in_vivo_other",
                    "in_vitro", "review", "computational", "worm_fly_yeast",
                    "curated_db"]  # attributed curated-DB entry (GenAge/DrugAge/...), ideally + primary PMID

REL_TYPES = {"INHIBITS","ACTIVATES","UPREGULATES","DOWNREGULATES","METHYLATES","DEMETHYLATES",
"ACETYLATES","DEACETYLATES","PHOSPHORYLATES","INTERACTS_WITH","TARGETS","MODULATES",
"EXTENDS_LIFESPAN_IN","IMPROVES_HEALTHSPAN_IN","ASSOCIATED_WITH","CAUSES","REDUCES",
"INCREASES","BIOMARKER_FOR","SUPPORTED_BY","CONTRADICTED_BY","CITED_IN","TESTED_IN",
"PATENTED_BY","DEVELOPED_BY","MAPPED_TO","SUBCLASS_OF","PART_OF","PARTICIPATES_IN",
"REGULATES","HAS_EVIDENCE"}

class Evidence(BaseModel):
    source: str
    pmid: str | None = None
    doi: str | None = None
    quote: str | None = None
    species: str = "unknown"
    study_type: str = "review"

class RelationIn(BaseModel):
    from_id: str
    to_id: str
    type: str
    confidence: float = Field(ge=0.0, le=1.0)
    evidence: list[Evidence] = Field(min_length=1)
    curator_status: CuratorStatus = "pending"
    extraction_method: str = "manual"

    @field_validator("type")
    @classmethod
    def check_rel(cls, v: str) -> str:
        if v not in REL_TYPES:
            raise ValueError(f"unknown relationship type {v}")
        return v

    @model_validator(mode="after")
    def check_high_conf(self):
        # >=0.8 needs >=2 evidence OR a human study (post-validation: evidence are Evidence objects).
        ev = self.evidence or []
        if self.confidence >= 0.8 and len(ev) < 2 and not any(
            (e.study_type or "").startswith("human") for e in ev):
            raise ValueError("confidence>=0.8 requires >=2 evidence or a human study")
        return self

class EntityIn(BaseModel):
    label: str = Field(min_length=1)
    type: str = Field(min_length=1)
    ids: dict[str, str] = Field(default_factory=dict)

class ExtractionOut(BaseModel):
    entities: list[EntityIn]
    relations: list[RelationIn]
