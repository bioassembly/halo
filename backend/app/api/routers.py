"""HALO API routers v1 (Phase 5). Thin HTTP; logic lives in core/services."""
import hashlib

from fastapi import APIRouter, Header, HTTPException

from backend.app.core.config import RUO
from backend.app.core.security import (
    decode_token,
    make_token,
    new_api_key,
    verify_password,
)
from backend.app.core.store import DB
from backend.app.models.schemas import RelationIn
from backend.app.services.exporter import (
    relations_to_csv,
    to_cypher,
    to_graphml,
    to_jsonld,
    to_turtle,
)
from backend.app.services.pubmed import efetch, esearch
from backend.app.services.search import CYPHER_HINTS, build_answer_card, nl_to_filters

DB.seed()
entities_rt = APIRouter(prefix="/api/v1/entities", tags=["entities"])
relations_rt = APIRouter(prefix="/api/v1/relations", tags=["relations"])
search_rt = APIRouter(prefix="/api/v1/search", tags=["search"])
export_rt = APIRouter(prefix="/api/v1/export", tags=["export"])
admin_rt = APIRouter(prefix="/api/v1/admin", tags=["admin"])
auth_rt = APIRouter(prefix="/api/v1/auth", tags=["auth"])
keys_rt = APIRouter(prefix="/api/v1/apikeys", tags=["apikeys"])
ingest_rt = APIRouter(prefix="/api/v1/ingest", tags=["ingest"])
saved_rt = APIRouter(prefix="/api/v1/saved", tags=["saved"])

def _role(auth: str | None) -> str:
    if not auth or not auth.startswith("Bearer "):
        return "viewer"
    try:
        return decode_token(auth[7:]).get("role", "viewer")
    except Exception:  # noqa: BLE001 - JWT-or-API-key fallback is intentional
        # API key path
        h = hashlib.sha256(auth[7:].encode()).hexdigest()
        return DB.api_keys.get(h, {}).get("role", "viewer")


def _prefix(auth: str | None) -> str:
    if not auth or not auth.startswith("Bearer "):
        return "anon"
    try:
        return "jwt:" + str(decode_token(auth[7:]).get("sub", "?"))
    except Exception:  # noqa: BLE001 - API-key path
        return "key:" + hashlib.sha256(auth[7:].encode()).hexdigest()[:12]


def _persist() -> None:
    try:
        from backend.app.core.persistence import save_state
        save_state(DB.users, DB.api_keys, DB.audit)
    except Exception:  # noqa: BLE001,S110 - persistence is best-effort in dev
        pass

def _in_scope(r: dict, workspace: str) -> bool:
    """Public graph serves tenant_id=None; a workspace sees public + its own."""
    t = r.get("tenant_id")
    return t is None if workspace == "public" else t in (None, workspace)

@entities_rt.get("")
def list_entities(q: str = "", type: str = "", page: int = 1, size: int = 50):
    items = [e for e in DB.entities.values()
             if (not q or q.lower() in e["label"].lower()) and (not type or e["type"] == type)]
    return {"data": items[(page-1)*size:page*size], "total": len(items), "disclaimer": RUO}

@entities_rt.get("/{eid}")
def get_entity(eid: str, workspace: str = "public"):
    if eid not in DB.entities:
        raise HTTPException(404, "entity not found")
    rels = [r for r in DB.relations
            if (r["from"] == eid or r["to"] == eid) and _in_scope(r, workspace)]
    return {"entity": DB.entities[eid], "relations": rels, "disclaimer": RUO}

@relations_rt.get("")
def list_relations(type: str = "", min_confidence: float = 0.0, study_type: str = "",
                   species: str = "", limit: int = 100, workspace: str = "public"):
    out = []
    for r in DB.relations:
        if not _in_scope(r, workspace):
            continue
        if type and r["type"] != type:
            continue
        if r["confidence"] < min_confidence:
            continue
        if study_type and not any(e.get("study_type") == study_type for e in r["evidence"]):
            continue
        if species and not any(e.get("species") == species for e in r["evidence"]):
            continue
        out.append(r)
    return {"data": out[:limit], "total": len(out), "disclaimer": RUO}

@relations_rt.post("")
def propose_relation(rel: RelationIn, workspace: str = "public",
                     authorization: str | None = Header(None)):
    from backend.app.services.validation import validate_relation
    ev = [e.model_dump() for e in rel.evidence]
    ftype = DB.entities.get(rel.from_id, {}).get("type", "")
    ttype = DB.entities.get(rel.to_id, {}).get("type", "")
    violations = validate_relation(rel.from_id, rel.to_id, rel.type,
                                   rel.confidence, ev, ftype, ttype)
    if violations:
        raise HTTPException(422, {"violations": violations})
    tenant = None if workspace == "public" else workspace
    rid = DB.add_relation(rel.from_id, rel.to_id, rel.type, rel.confidence,
                          ev, "pending", rel.extraction_method, tenant)
    DB.review_queue.append(rid["id"])
    DB.audit_emit(_role(authorization), "propose_relation",
                  {"id": rid["id"], "workspace": workspace})
    return {"id": rid["id"], "status": "pending", "workspace": workspace, "disclaimer": RUO}

@search_rt.post("")
def search(body: dict, authorization: str | None = Header(None)):
    from backend.app.core.quotas import check_and_record
    q = body.get("query", "")
    if any(w in q.lower() for w in ["dose for me", "diagnose", "treat my", "should i take"]):
        return {"refused": True, "message": "HALO is research-use-only and cannot give medical advice. " + RUO}
    quota = check_and_record(_prefix(authorization), "search")
    if not quota["allowed"]:
        raise HTTPException(429, "search quota exceeded")
    f = nl_to_filters(q)
    mode = f["mode"]
    if mode == "senescence_inhibitors":
        rows = [r for r in DB.relations if r["type"] in ("INHIBITS", "REDUCES", "TARGETS")
                and "senescence" in (DB.entities.get(r["to"], {}).get("label", "").lower()
                + DB.entities.get(r["from"], {}).get("label", "").lower())
                or (DB.entities.get(r["to"], {}).get("halo_id") == "HALO:000008")]
        if f.get("human_only"):
            rows = [r for r in rows if any(e.get("species") == "Homo sapiens" for e in r["evidence"])]
    elif mode == "epigenetic_biomarkers":
        rows = [r for r in DB.relations if r["type"] == "BIOMARKER_FOR"
                and DB.entities.get(r["to"], {}).get("halo_id") == "HALO:000003"]
    else:
        rows = [r for r in DB.relations if q.lower().split()[0] in
                (DB.entities.get(r["from"], {}).get("label", "") + DB.entities.get(r["to"], {}).get("label", "")).lower()] \
               if q else DB.relations[:20]
    ws = body.get("workspace", "public")
    rows = [r for r in rows if _in_scope(r, ws)]
    return {"mode": mode, "filters": f, "cypher_hint": CYPHER_HINTS[mode],
            "rows": rows[:50], "answer_card": build_answer_card(rows, DB.entities),
            "quota": quota, "disclaimer": RUO}

@export_rt.post("")
def export(body: dict):
    fmt = body.get("format", "json")
    rels = [r for r in DB.relations if r.get("tenant_id") is None]  # exports are public-graph only
    ents = list(DB.entities.values())
    if fmt == "csv":
        return {"format": "csv", "content": relations_to_csv(rels)}
    if fmt == "jsonld":
        return to_jsonld(ents, rels)
    if fmt == "graphml":
        return {"format": "graphml", "content": to_graphml(ents, rels)}
    if fmt == "cypher":
        return {"format": "cypher", "content": to_cypher(ents, rels)}
    if fmt == "turtle":
        return {"format": "turtle", "content": to_turtle(ents, rels)}
    return {"format": "json", "entities": ents, "relations": rels, "disclaimer": RUO}

@admin_rt.get("/review")
def review_queue(authorization: str | None = Header(None)):
    if _role(authorization) not in ("curator", "admin"):
        raise HTTPException(403, "curator role required")
    return {"pending": [r for r in DB.relations if r["curator_status"] == "pending"]}

@admin_rt.post("/review/{rid}")
def review_decide(rid: str, body: dict, authorization: str | None = Header(None)):
    if _role(authorization) not in ("curator", "admin"):
        raise HTTPException(403, "curator role required")
    from backend.app.services.validation import validate_relation
    for r in DB.relations:
        if r["id"] == rid:
            decision = body.get("decision", "approved")
            if decision == "approved":
                ftype = DB.entities.get(r["from"], {}).get("type", "")
                ttype = DB.entities.get(r["to"], {}).get("type", "")
                violations = validate_relation(r["from"], r["to"], r["type"],
                                               r["confidence"], r["evidence"], ftype, ttype)
                override = body.get("override") is True and (body.get("note") or "").strip()
                if violations and not override:
                    raise HTTPException(422, {"violations": violations,
                        "hint": "fix the edge or re-submit with override:true plus a note (audit-logged)"})
                if violations:
                    DB.audit_emit(_role(authorization), "review_override",
                                  {"id": rid, "violations": violations, "note": body.get("note", "")})
            r["curator_status"] = decision
            r["note"] = body.get("note", "")
            DB.audit_emit(_role(authorization), "review_" + r["curator_status"], {"id": rid})
            _persist()
            return {"id": rid, "status": r["curator_status"]}
    raise HTTPException(404, "relation not found")

@auth_rt.post("/login")
def login(body: dict):
    u = DB.users.get(body.get("email", ""))
    if not u or not verify_password(body.get("password", ""), u["pw"]):
        raise HTTPException(401, "invalid credentials")
    return {"access_token": make_token(body["email"], u["role"]), "role": u["role"]}

@keys_rt.post("")
def create_key(body: dict, authorization: str | None = Header(None)):
    if _role(authorization) not in ("admin", "curator"):
        raise HTTPException(403, "admin/curator required")
    raw, h, prefix = new_api_key()
    DB.api_keys[h] = {"prefix": prefix, "role": body.get("role", "viewer")}
    DB.audit_emit(_role(authorization), "key_created", {"prefix": prefix})
    return {"api_key": raw, "prefix": prefix, "warning": "store once; only hash retained"}

@saved_rt.get("")
def saved_list(authorization: str | None = Header(None)):
    if not authorization or not authorization.startswith("Bearer "):
        raise HTTPException(401, "login or API key required")
    from backend.app.core.persistence import list_items
    try:
        items = list_items(_prefix(authorization))
    except Exception:  # noqa: BLE001 - fail-open empty when state DB absent
        items = []
    return {"data": items, "disclaimer": RUO}

@saved_rt.post("")
def saved_upsert(body: dict, authorization: str | None = Header(None)):
    if not authorization or not authorization.startswith("Bearer "):
        raise HTTPException(401, "login or API key required")
    import json as _json
    kind, name = body.get("kind", ""), (body.get("name") or "").strip()
    if kind not in ("graph", "search") or not name or len(name) > 120:
        raise HTTPException(422, "kind must be graph|search and name 1-120 chars")
    from backend.app.core.persistence import save_item
    save_item(_prefix(authorization), kind, name,
              _json.dumps(body.get("payload", {}))[:20000],
              body.get("workspace", "public"))
    DB.audit_emit(_prefix(authorization), "saved_upsert", {"kind": kind, "name": name})
    return {"kind": kind, "name": name, "disclaimer": RUO}

@saved_rt.delete("/{kind}/{name}")
def saved_delete(kind: str, name: str, authorization: str | None = Header(None)):
    if not authorization or not authorization.startswith("Bearer "):
        raise HTTPException(401, "login or API key required")
    from backend.app.core.persistence import delete_item
    if not delete_item(_prefix(authorization), kind, name):
        raise HTTPException(404, "saved item not found")
    return {"deleted": True}

@ingest_rt.post("/adapters")
def ingest_adapter(body: dict, authorization: str | None = Header(None)):
    if _role(authorization) not in ("curator", "admin"):
        raise HTTPException(403, "curator role required")
    from backend.app.services.adapters import drugage, genage, opengenes
    runners = {"genage": genage.run, "drugage": drugage.run, "opengenes": opengenes.run}
    source = (body.get("source") or "").lower()
    if source not in runners:
        raise HTTPException(422, f"unknown adapter; choose one of {sorted(runners)}")
    result = runners[source](actor=_role(authorization))
    result["note"] = ("staged as pending — curator review required before serving; "
                      "adapters never self-approve")
    return result

@ingest_rt.post("/jobs")
def ingest_job(body: dict, authorization: str | None = Header(None)):
    import uuid
    term = body.get("term", "")
    pmids = esearch(term)[:5]
    jid = str(uuid.uuid4())[:8]
    DB.jobs[jid] = {"term": term, "pmids": pmids, "status": "preview",
                    "sample": efetch(pmids[0]) if pmids else None}
    DB.audit_emit(_role(authorization), "ingest_preview", {"jid": jid, "term": term})
    return {"job_id": jid, **DB.jobs[jid], "note": "LLM extraction enqueued in worker (Phase 4 full); preview only"}
