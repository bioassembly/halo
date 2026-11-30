"""FR-08 write-path validation tests."""
from fastapi.testclient import TestClient

from backend.app.main import app
from backend.app.services.validation import infer_type, validate_relation

client = TestClient(app)
EV = [{"source": "t", "species": "Mus musculus", "study_type": "in_vivo_mouse"}]


def test_compound_to_gene_valid():
    assert validate_relation("compound:sirolimus", "gene:mtor", "INHIBITS",
                             0.6, EV, "Compound", "Gene") == []


def test_reversed_direction_rejected():
    errs = validate_relation("gene:mtor", "compound:sirolimus", "INHIBITS",
                             0.6, EV, "Gene", "Compound")
    assert any("R4" in e for e in errs)


def test_compound_to_disease_targeting_rejected():
    errs = validate_relation("compound:x", "disease:y", "INHIBITS", 0.5, EV,
                             "Compound", "Disease")
    assert any("R4" in e for e in errs)


def test_human_lifespan_claim_rejected():
    ev = [{"source": "t", "pmid": "1", "species": "Homo sapiens",
           "study_type": "human_cohort"}]
    errs = validate_relation("compound:x", "organism:y", "EXTENDS_LIFESPAN_IN",
                             0.6, ev, "Compound", "Organism")
    assert any("R5" in e for e in errs)


def test_mouse_lifespan_claim_allowed():
    assert validate_relation("compound:sirolimus", "organism:mus_musculus",
                             "EXTENDS_LIFESPAN_IN", 0.6, EV,
                             "Compound", "Organism") == []


def test_high_confidence_single_mouse_rejected():
    errs = validate_relation("compound:x", "gene:y", "INHIBITS", 0.9, EV,
                             "Compound", "Gene")
    assert any("R3" in e for e in errs)


def test_review_only_causes_capped():
    ev = [{"source": "r", "pmid": "1", "species": "N/A (review)", "study_type": "review"}]
    errs = validate_relation("hallmark:a", "hallmark:b", "CAUSES", 0.8, ev,
                             "Hallmark", "Hallmark")
    assert any("R6" in e for e in errs)


def test_infer_type_unknown_fail_open():
    assert infer_type("???") == "Unknown"
    assert validate_relation("???", "gene:mtor", "INHIBITS", 0.5, EV) == []


def test_propose_endpoint_rejects_violation():
    r = client.post("/api/v1/relations", json={
        "from_id": "gene:mtor", "to_id": "compound:sirolimus", "type": "INHIBITS",
        "confidence": 0.6, "evidence": [dict(EV[0])]})
    assert r.status_code == 422
    assert "R4" in str(r.json())


def test_propose_endpoint_accepts_valid():
    r = client.post("/api/v1/relations", json={
        "from_id": "compound:sirolimus", "to_id": "gene:mtor", "type": "INHIBITS",
        "confidence": 0.6, "evidence": [dict(EV[0])]})
    assert r.status_code == 200 and r.json()["status"] == "pending"


def test_review_approve_blocks_violation_without_override():
    tok = client.post("/api/v1/auth/login",
                      json={"email": "curator@halo.local",
                            "password": "curator-pass"}).json()["access_token"]
    # stage a violating edge directly, then attempt approval
    from backend.app.core.store import DB
    rel = DB.add_relation("gene:mtor", "compound:sirolimus", "INHIBITS", 0.5,
                          [{**EV[0], "pmid": "1"}], "pending", "test")
    DB.entities.setdefault("gene:mtor", {"id": "gene:mtor", "type": "Gene"})
    DB.entities.setdefault("compound:sirolimus", {"id": "compound:sirolimus", "type": "Compound"})
    h = {"Authorization": f"Bearer {tok}"}
    r = client.post(f"/api/v1/admin/review/{rel['id']}",
                    json={"decision": "approved"}, headers=h)
    assert r.status_code == 422
    r2 = client.post(f"/api/v1/admin/review/{rel['id']}",
                     json={"decision": "approved", "override": True,
                           "note": "test override with justification"}, headers=h)
    assert r2.status_code == 200
    assert any(a["action"] == "review_override" for a in DB.audit)
