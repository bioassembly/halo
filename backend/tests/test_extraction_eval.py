"""Extraction eval set (PRD risk mitigation: curator gate + scored extractor).

Scores the extraction seam every extractor (mock today, JSON-schema LLM
tomorrow) must satisfy. Golden cases use corrected, verified PMIDs —
notably Harrison 2009 = 19587680 (see test_seed_provenance history).
An extractor passes a case when its relations survive validate_relation
with the expected relation type and capped confidence.
"""
from backend.app.services.normalizer import resolve_entity
from backend.app.services.validation import validate_relation
from backend.app.services.worker import extract_entities_relations

CASES = [
    {
        "id": "harrison2009-rapamycin",
        "abstract": {"pmid": "19587680",
                     "title": "Rapamycin fed late in life extends lifespan in genetically heterogeneous mice",
                     "species": "Mus musculus", "study_type": "in_vivo_mouse"},
        "expect": {"to_label": "Cellular senescence", "type": "ASSOCIATED_WITH",
                   "max_confidence": 0.75, "must_pass_validation": True},
    },
    {
        "id": "baker2011-clearance",
        "abstract": {"pmid": "22048312",
                     "title": "Clearance of p16Ink4a-positive senescent cells delays ageing-associated disorders",
                     "species": "Mus musculus", "study_type": "in_vivo_mouse"},
        "expect": {"to_label": "Cellular senescence", "type": "ASSOCIATED_WITH",
                   "max_confidence": 0.75, "must_pass_validation": True},
    },
]


def _score(case: dict) -> dict:
    rels = extract_entities_relations(case["abstract"])["relations"]
    matched = [r for r in rels if r["type"] == case["expect"]["type"]
               and r["to_label"] == case["expect"]["to_label"]]
    if not matched:
        return {"case": case["id"], "pass": False, "reason": "no matching relation"}
    r = matched[0]
    violations = validate_relation(r["from_label"], r["to_label"], r["type"],
                                   r["confidence"], r["evidence"],
                                   r["from_type"], r["to_type"])
    ok = (not violations) == case["expect"]["must_pass_validation"]
    ok = ok and r["confidence"] <= case["expect"]["max_confidence"]
    ok = ok and any(e.get("pmid") == case["abstract"]["pmid"] for e in r["evidence"])
    return {"case": case["id"], "pass": ok, "confidence": r["confidence"],
            "violations": violations}


def test_extractor_golden_cases():
    results = [_score(c) for c in CASES]
    failed = [r for r in results if not r["pass"]]
    assert not failed, f"extractor eval failures: {failed}"


def test_eval_gate_rejects_reversed_extraction():
    # A (bad) extractor emitting Gene -INHIBITS-> Compound must die at the gate.
    violations = validate_relation("MTOR", "Sirolimus", "INHIBITS", 0.6,
                                   [{"source": "llm", "species": "Mus musculus",
                                     "study_type": "in_vivo_mouse"}],
                                   "Gene", "Compound")
    assert any("R4" in v for v in violations)


def test_eval_gate_rejects_human_lifespan_extraction():
    violations = validate_relation("StudyX", "Homo sapiens", "EXTENDS_LIFESPAN_IN", 0.7,
                                   [{"source": "llm", "pmid": "1",
                                     "species": "Homo sapiens",
                                     "study_type": "human_cohort"}],
                                   "Study", "Organism")
    assert any("R5" in v for v in violations)


def test_eval_synonym_resolution():
    assert resolve_entity("rapamycin", "Compound")["canonical"] == "Sirolimus"
    assert resolve_entity("mTOR", "Gene")["canonical"] == "MTOR"
    unknown = resolve_entity("zz-novel-entity", "Gene")
    assert unknown["needs_review"] is True
