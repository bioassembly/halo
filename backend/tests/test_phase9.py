"""Phase 9 tests: quotas, answer cards, round-2 seeds."""
from fastapi.testclient import TestClient

from backend.app.core.quotas import check_and_record
from backend.app.core.store import DB
from backend.app.main import app
from backend.app.services.search import build_answer_card

client = TestClient(app)

def test_answer_card_cites_edges():
    rows = DB.relations[:3]
    card = build_answer_card(rows, DB.entities)
    assert len(card["bullets"]) == min(3, len(rows))
    assert card["cited_edges"] and card["bullets"][0]["edge"]

def test_answer_card_cites_the_evidence_it_summarizes():
    row = {**DB.relations[0], "evidence": [
        {"source": "Catalogue", "summary": "This gene is listed.", "url": "https://example.org/catalogue"},
        {"source": "Paper", "pmid": "12345"},
    ]}
    bullet, = build_answer_card([row], DB.entities)["bullets"]
    assert bullet["source"] == "Catalogue"
    assert bullet["url"] == "https://example.org/catalogue"
    assert bullet["pmid"] is None

def test_search_returns_answer_card_and_quota():
    r = client.post("/api/v1/search", json={"query": "genes linking mitochondrial dysfunction to chronic inflammation"}).json()
    assert r["mode"] == "bridge_genes" and "quota" in r and "bullets" in r["answer_card"]

def test_quota_records_and_allows():
    q1 = check_and_record("test-prefix-xyz", "search-test")
    assert q1["allowed"] is True

def test_round2_seeds_loaded():
    labels = {e["label"] for e in DB.entities.values()}
    assert {"FOXO3", "TERT", "APOE", "GHR"} <= labels
    assert len(DB.relations) >= 20
    r2 = [r for r in DB.relations if r["extraction_method"] == "manual_seed_r2"]
    assert len(r2) == 12 and all(r["confidence"] <= 0.75 for r in r2)
