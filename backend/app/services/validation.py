"""FR-08 write-path validation (SHACL-equivalent at the API layer).

Pure functions over plain dicts so the same rules guard every ingestion path:
HTTP propose/review, worker extraction, and source adapters. Violations are
returned as messages (fail-closed at the call site); nothing here touches I/O.

Rules:
  R1 evidence mandatory (≥1 entry with source).
  R2 confidence in [0, 1].
  R3 confidence ≥0.8 requires ≥2 evidence entries or a human study.
  R4 drug→gene directionality: Compound -[INHIBITS|ACTIVATES|TARGETS|
     MODULATES|UPREGULATES|DOWNREGULATES]-> X requires X ∈ {Gene, Protein};
     the reverse (Gene/Protein -[those]-> Compound) is rejected.
  R5 human lifespan ban: EXTENDS_LIFESPAN_IN / IMPROVES_HEALTHSPAN_IN with any
     Homo sapiens evidence is rejected — use TESTED_IN / ASSOCIATED_WITH.
  R6 review-only CAUSES with confidence >0.7 is rejected (reviews don't
     establish causation at high confidence).
"""
from __future__ import annotations

TARGETING_RELS = frozenset({
    "INHIBITS", "ACTIVATES", "TARGETS", "MODULATES",
    "UPREGULATES", "DOWNREGULATES",
})
LIFESPAN_RELS = frozenset({"EXTENDS_LIFESPAN_IN", "IMPROVES_HEALTHSPAN_IN"})
GENE_TARGET_TYPES = frozenset({"Gene", "Protein"})

_PREFIX_TYPES = {
    "compound": "Compound",
    "gene": "Gene",
    "protein": "Protein",
    "hallmark": "Hallmark",
    "disease": "Disease",
    "pathway": "Pathway",
    "organism": "Organism",
    "study": "Study",
    "trial": "Trial",
    "biomarker": "Biomarker",
    "mechanism": "Mechanism",
}


def infer_type(entity_id: str) -> str:
    """Infer entity type from a `prefix:rest` id. Unknown → 'Unknown' (rules fail open)."""
    prefix = (entity_id or "").split(":", 1)[0].strip().lower()
    return _PREFIX_TYPES.get(prefix, "Unknown")


def _human_evidence(evidence: list[dict]) -> bool:
    return any((e.get("species") or "").casefold().strip() in ("homo sapiens", "human", "9606") for e in evidence)


def high_confidence_supported(evidence):
    pmids = {str(e["pmid"]) for e in evidence if e.get("pmid") and str(e["pmid"]).isdigit()}
    return len(pmids) >= 2 or any(e.get("study_type") in ("human_cohort", "human_rct")
                                  and _human_evidence([e]) for e in evidence)


def validate_relation(from_id: str, to_id: str, rel_type: str,
                      confidence: float, evidence: list[dict],
                      from_type: str = "", to_type: str = "") -> list[str]:
    """Return violation messages (empty = valid)."""
    errors: list[str] = []
    ev = evidence or []
    ftype = from_type or infer_type(from_id)
    ttype = to_type or infer_type(to_id)

    # R1
    if not ev or not all((e.get("source") or "").strip() for e in ev):
        errors.append("R1: at least one evidence entry with a source is required")
    # R2
    if not isinstance(confidence, (int, float)) or not 0.0 <= float(confidence) <= 1.0:
        errors.append("R2: confidence must be in [0, 1]")
        return errors  # further confidence rules are meaningless
    # R3
    if float(confidence) >= 0.8 and not high_confidence_supported(ev):
        errors.append("R3: confidence>=0.8 requires two distinct PMIDs or a human study")
    # R4
    if rel_type in TARGETING_RELS:
        if ftype == "Compound" and ttype not in GENE_TARGET_TYPES and ttype != "Unknown":
            errors.append(
                f"R4: drug→gene directionality violated: Compound -[{rel_type}]-> {ttype}")
        if ftype in GENE_TARGET_TYPES and ttype == "Compound":
            errors.append(
                f"R4: drug→gene directionality violated: {ftype} -[{rel_type}]-> Compound")
    # R5
    if rel_type in LIFESPAN_RELS and (_human_evidence(ev) or
            to_id.lower().replace("_", " ").split(":")[-1] in ("homo sapiens", "human", "9606")):
        errors.append("R5: human lifespan-extension claims forbidden; use TESTED_IN/ASSOCIATED_WITH")
    # R6
    if (rel_type == "CAUSES" and float(confidence) > 0.7 and ev
            and all((e.get("study_type") or "") == "review" for e in ev)):
        errors.append("R6: review-only evidence cannot support CAUSES above 0.7")
    return errors
