"""Hardening tests (Phase 7). Runnable: pytest backend/tests -v."""
import pytest

from backend.app.core.persistence import record_usage, save_state
from backend.app.core.rate_limit import tier_limit
from backend.app.services.billing import checkout_url
from backend.app.services.neo4j_loader import dry_run
from backend.app.services.phi_scanner import scan
from backend.app.services.worker import extract_entities_relations, run_ingest_job


def test_phi_blocks_clinical_note():
    assert scan("Discharge Summary: patient John, MRN: 123456") != []
    assert scan("Rapamycin extends lifespan in mice via mTOR inhibition.") == []

def test_neo4j_dry_run():
    assert dry_run()["status"] == "dry-run-ok"

def test_billing_stub():
    assert checkout_url("team")["price"] == 199
    with pytest.raises(ValueError):
        checkout_url("nope")

def test_worker_previews_articles_without_staging(monkeypatch):
    from backend.app.services import worker
    monkeypatch.setattr(worker, "esearch", lambda term, retmax: ["123"])
    monkeypatch.setattr(worker, "efetch", lambda pmid: {"pmid": pmid, "title": "Example"})
    out = run_ingest_job("example", max_pmids=1)
    assert out["staged"] == 0 and out["articles"][0]["pmid"] == "123"
    assert extract_entities_relations({"pmid": "123"})["relations"] == []

def test_persistence_roundtrip(tmp_path, monkeypatch):
    import backend.app.core.persistence as p
    monkeypatch.setattr(p, "DB_PATH", tmp_path / "t.db")
    save_state({"a@x.io": {"pw": "h", "role": "viewer"}}, {}, [])
    users, _ = p.load_state()
    assert users["a@x.io"]["role"] == "viewer"
    record_usage("pref", "/api/v1/search")

def test_tier_limits():
    assert "50000" in tier_limit("team")
