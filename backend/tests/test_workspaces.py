"""Workspace scoping + saved items tests (FR-06)."""
from fastapi.testclient import TestClient

from backend.app.core.store import DB
from backend.app.main import app

client = TestClient(app)
EV = [{"source": "t", "species": "Mus musculus", "study_type": "in_vivo_mouse"}]


def _auth():
    tok = client.post("/api/v1/auth/login",
                      json={"email": "curator@halo.local",
                            "password": "curator-pass"}).json()["access_token"]
    return {"Authorization": f"Bearer {tok}"}


def test_private_triple_isolated_by_workspace():
    r = client.post("/api/v1/relations?workspace=lab-a", headers=_auth(), json={
        "from_id": "gene:tert", "to_id": "gene:mtor", "type": "PARTICIPATES_IN",
        "confidence": 0.4, "evidence": [{**EV[0], "pmid": "1"}]})
    assert r.status_code == 200 and r.json()["workspace"] == "lab-a"
    rid = r.json()["id"]
    assert client.get("/api/v1/relations?workspace=lab-a").status_code == 403
    approved = client.post(f"/api/v1/admin/review/{rid}", headers=_auth(), json={"decision": "approved"})
    assert approved.status_code == 200
    pub = client.get("/api/v1/relations", params={"type": "PARTICIPATES_IN"}).json()
    assert all(x.get("tenant_id") is None for x in pub["data"])
    scoped = client.get("/api/v1/relations",
                        headers=_auth(), params={"type": "PARTICIPATES_IN", "workspace": "lab-a"}).json()
    assert any(x["id"] == rid and x.get("tenant_id") == "lab-a" for x in scoped["data"])
    other = client.get("/api/v1/relations",
                       headers=_auth(), params={"type": "PARTICIPATES_IN", "workspace": "lab-b"}).json()
    assert all(x.get("tenant_id") != "lab-a" for x in other["data"])


def test_seed_relations_are_public():
    assert all(r.get("tenant_id") is None for r in DB.relations
               if r["extraction_method"].startswith("manual_seed"))


def test_saved_crud_requires_auth_and_roundtrips():
    assert client.get("/api/v1/saved").status_code == 401
    h = _auth()
    put = client.post("/api/v1/saved", headers=h, json={
        "kind": "search", "name": "senescence-human",
        "payload": {"query": "senescence inhibitors human"},
        "workspace": "public"})
    assert put.status_code == 200
    lst = client.get("/api/v1/saved", headers=h).json()
    assert any(i["name"] == "senescence-human" for i in lst["data"])
    bad = client.post("/api/v1/saved", headers=h,
                      json={"kind": "nope", "name": "x"})
    assert bad.status_code == 422
    assert client.delete("/api/v1/saved/search/senescence-human",
                         headers=h).status_code == 200
    assert client.delete("/api/v1/saved/search/senescence-human",
                         headers=h).status_code == 404
