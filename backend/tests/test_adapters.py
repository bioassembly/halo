"""Adapter tests — fixture-driven, no network (FR-03)."""
from fastapi.testclient import TestClient

from backend.app.main import app
from backend.app.services.adapters import drugage, genage, opengenes
from backend.app.services.adapters.base import stage_candidates

client = TestClient(app)


def test_genage_rows_to_candidates():
    rows = [{"symbol": "FOXO3", "name": "forkhead box O3",
             "effect": "pro-longevity", "organism": "Homo sapiens"}]
    cands = genage.rows_to_candidates(rows)
    assert len(cands) == 1
    c = cands[0]
    assert (c["from_label"], c["rel"], c["confidence"]) == ("FOXO3", "LISTED_IN", 0.45)
    assert "GenAge" in c["evidence"][0]["source"]


def test_genage_run_without_inbox_reports_origin():
    r = genage.run()
    assert r["source"] == "genage" and r["origin"] in ("inbox", "unavailable")
    assert r["rejected"] == 0 or r["errors"]


def test_drugage_compound_never_human_claim():
    rows = [{"compound": "Rapamycin", "target": "MTOR",
             "organism": "Mus musculus", "effect": "extends lifespan"}]
    cands = drugage.rows_to_candidates(rows)
    assert len(cands) == 1 and cands[0]["to_type"] == "Organism"
    assert cands[0]["evidence"][0]["reported_target"] == "MTOR"
    assert all(e["species"] != "Homo sapiens"
               for c in cands for e in c["evidence"])


def test_opengenes_keeps_annotation_as_evidence():
    rows = [{"symbol": "CDKN2A", "function": "induces cellular senescence via p16"},
            {"symbol": "GHR", "function": "growth hormone receptor signaling"}]
    cands = opengenes.rows_to_candidates(rows)
    assert all(c["rel"] == "LISTED_IN" and c["to_label"] == "Open Genes" for c in cands)
    assert cands[0]["evidence"][0]["source_annotation"] == rows[0]["function"]


def test_stage_validates_and_never_approves():
    from backend.app.core.store import DB
    before = len(DB.relations)
    res = stage_candidates(
        [{"from_label": "GeneX", "from_type": "Gene", "to_label": "CompoundY",
          "to_type": "Compound", "rel": "INHIBITS", "confidence": 0.5,  # R4 violation
          "evidence": [{"source": "t", "species": "Mus musculus",
                        "study_type": "in_vivo_mouse"}]}],
        "test-src")
    assert res["staged"] == 0 and res["rejected"] == 1
    assert len(DB.relations) == before
    res2 = stage_candidates(
        [{"from_label": "TestCpd", "from_type": "Compound", "to_label": "TestGene",
          "to_type": "Gene", "rel": "PARTICIPATES_IN", "confidence": 0.4,
          "evidence": [{"source": "t", "species": "Mus musculus",
                        "study_type": "in_vivo_mouse"}]}],
        "test-src")
    assert res2["staged"] == 1
    assert DB.relations[-1]["curator_status"] == "pending"


def test_adapter_endpoint_rbac_and_routing():
    assert client.post("/api/v1/ingest/adapters",
                       json={"source": "genage"}).status_code == 403
    tok = client.post("/api/v1/auth/login",
                      json={"email": "curator@halo.local",
                            "password": "curator-pass"}).json()["access_token"]
    h = {"Authorization": f"Bearer {tok}"}
    bad = client.post("/api/v1/ingest/adapters", json={"source": "nope"}, headers=h)
    assert bad.status_code == 422
    ok = client.post("/api/v1/ingest/adapters", json={"source": "opengenes"}, headers=h)
    assert ok.status_code == 200 and "staged" in ok.json()
