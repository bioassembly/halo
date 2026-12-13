"""API + service tests (Phase 5/7). Runnable: pytest backend/tests -v."""
import json
from pathlib import Path

import yaml
from fastapi.testclient import TestClient

from backend.app.core.store import DB
from backend.app.main import app
from backend.app.services.exporter import relations_to_csv, to_cypher
from backend.app.services.pubmed import efetch, esearch
from backend.app.services.search import nl_to_filters

client = TestClient(app)

def test_healthz():
    assert client.get("/healthz").json()["status"] == "ok"


def test_release_metadata_matches_running_version():
    root = Path(__file__).resolve().parents[2]
    version = (root / "VERSION").read_text().strip()
    package = json.loads((root / "frontend/package.json").read_text())
    lockfile = json.loads((root / "frontend/package-lock.json").read_text())
    citation = yaml.safe_load((root / "CITATION.cff").read_text())

    assert client.get("/openapi.json").json()["info"]["version"] == version
    assert package["version"] == lockfile["version"] == lockfile["packages"][""]["version"] == version
    assert citation["version"] == version
    assert citation["preferred-citation"]["version"] == version
    assert citation["preferred-citation"]["url"].endswith(f"/tree/v{version}")
    assert f"## {version} ({citation['date-released']})" in (root / "CHANGELOG.md").read_text().splitlines()


def test_entities_list_and_detail():
    r = client.get("/api/v1/entities", params={"q": "MTOR"})
    assert r.status_code == 200 and r.json()["total"] >= 1
    eid = r.json()["data"][0]["id"]
    assert "relations" in client.get(f"/api/v1/entities/{eid}").json()

def test_relations_filter():
    r = client.get("/api/v1/relations", params={"min_confidence": 0.7})
    assert r.json()["total"] == 0  # HAGR publishes no confidence scores
    assert client.get("/api/v1/relations").json()["total"] == 8188

def test_search_hero_and_refusal():
    hero = client.post("/api/v1/search", json={"query": "Show compounds that inhibit cellular senescence"}).json()
    assert hero["mode"] == "senescence_inhibitors" and "cypher_hint" in hero
    refused = client.post("/api/v1/search", json={"query": "what dose should i take to treat my aging"}).json()
    assert refused.get("refused") is True

def test_nl_templates():
    assert nl_to_filters("Which compounds target MTOR and affect senescence?")["mode"] == "mtor_senescence"
    assert nl_to_filters("genes linking mitochondrial dysfunction to chronic inflammation")["mode"] == "bridge_genes"
    assert nl_to_filters("biomarkers for epigenetic age acceleration")["mode"] == "epigenetic_biomarkers"

def test_export_formats():
    assert "from,to,type" in client.post("/api/v1/export", json={"format": "csv"}).json()["content"]
    assert "MERGE" in to_cypher(list(DB.entities.values())[:2], DB.relations[:2])
    assert "from" in relations_to_csv(DB.relations[:1])

def test_auth_rbac_and_review():
    tok = client.post("/api/v1/auth/login", json={"email": "curator@halo.local", "password": "curator-pass"}).json()["access_token"]
    assert client.get("/api/v1/admin/review").status_code == 403
    assert client.get("/api/v1/admin/review", headers={"Authorization": f"Bearer {tok}"}).status_code == 200
    prop = client.post("/api/v1/relations", json={
        "from_id": "compound:sirolimus", "to_id": "gene:mtor", "type": "INHIBITS",
        "confidence": 0.6, "evidence": [{"source": "t", "species": "Mus musculus", "study_type": "in_vivo_mouse"}]}).json()
    assert prop["status"] == "pending"

def test_pubmed_bibliography(monkeypatch):
    from io import BytesIO
    from Bio import Entrez
    monkeypatch.setattr(Entrez, "esearch", lambda **kw: BytesIO())
    monkeypatch.setattr(Entrez, "efetch", lambda **kw: BytesIO())
    monkeypatch.setattr(Entrez, "read", lambda handle: {"IdList": ["19587680"]})
    assert esearch("rapamycin") == ["19587680"]
    monkeypatch.setattr(Entrez, "read", lambda handle: {"PubmedArticle": [
        {"MedlineCitation": {"PMID": "19587680", "Article": {
            "ArticleTitle": "Example title", "Abstract": {"AbstractText": ["First.", "Second."]}}}}]})
    article = efetch("19587680")
    assert article["title"] == "Example title" and article["abstract"] == "First.\nSecond."
    assert article["study_type"] == "unknown"

def test_apikey_flow():
    admin = client.post("/api/v1/auth/login", json={"email": "admin@halo.local", "password": "admin-pass"}).json()["access_token"]
    key = client.post("/api/v1/apikeys", json={"role": "viewer"},
                      headers={"Authorization": f"Bearer {admin}"}).json()["api_key"]
    assert key.startswith("halo_")


def test_chembl_clinical_drug_cascade_and_safety_audit_api():
    resp = client.get("/api/v1/cascade", params={"compound": "ANAKINRA"})
    assert resp.status_code == 200
    body = resp.json()
    assert body["compound"]["db"] == "ChEMBL"
    assert body["compound"]["source"] == "chembl_clinical"

    combo = client.get("/api/v1/cascade/combo", params={"a_compound": "ANAKINRA", "b_compound": "sirolimus"})
    assert combo.status_code == 200
    assert "safety_audit" in combo.json()
    assert len(combo.json()["safety_audit"]["single_cell_exposure"]) == 4

    tsv = client.get("/api/v1/export/cross-source/clinical-drugs.tsv")
    assert tsv.status_code == 200
    assert len(tsv.text.strip().splitlines()) - 1 == 653

    st = client.get("/api/v1/targets/BCL2L1/stress-test", params={"action": "inhibit"})
    assert st.status_code == 200
    st_body = st.json()
    assert st_body["verdict"] == "high_risk"
    assert len(st_body["checks"]) == 10
    assert client.get("/api/v1/targets/NO_SUCH_GENE/stress-test").status_code == 404
