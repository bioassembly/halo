"""SQLite graph repository shared by ingestion, curation and public reads."""
from __future__ import annotations

import hashlib
import json
import threading
import uuid
from datetime import datetime, timezone

from backend.app.core import persistence
from backend.app.services.normalizer import resolve_entity

PUBLIC_STATUSES = ("approved", "source_curated")
_GRAPH_LOCK = threading.Lock()
_GRAPH_CACHE: dict[tuple, tuple[dict, list]] = {}


def record_id(source: str, record: dict) -> str:
    content = json.dumps(record, sort_keys=True, ensure_ascii=False).encode()
    return f"{source}-{hashlib.sha256(content).hexdigest()[:24]}"


def put_entity(conn, label, etype, ids=None, *, listed=False, **attributes):
    resolved = resolve_entity(label, etype)
    canonical = resolved["canonical"]
    eid = f"{etype}:{canonical}".lower().replace(" ", "_")
    row = conn.execute("SELECT data FROM graph_entities WHERE id=?", (eid,)).fetchone()
    if not listed and etype == "Gene":
        entrez = (ids or {}).get("entrez")
        if row and entrez and json.loads(row[0])["ids"].get("entrez") not in (None, entrez):
            raise ValueError(f"Conflicting NCBI Gene ID for {label}")
        if not row:
            match = conn.execute(
                "SELECT id FROM graph_entities e WHERE json_extract(data,'$.type')='Gene' AND "
                "(json_extract(data,'$.ids.entrez')=? OR EXISTS "
                "(SELECT 1 FROM json_each(e.data,'$.aliases') WHERE value=? COLLATE NOCASE))",
                (entrez, label)).fetchone()
            if match:
                return match[0]
    if row and not listed:
        return eid
    entity = json.loads(row[0]) if row else {"id": eid, "label": canonical, "type": etype, "ids": {}}
    entity["ids"].update({**resolved["ids"], **(ids or {})})
    entity.update(attributes)
    conn.execute(
        "INSERT INTO graph_entities VALUES (?,?,?) ON CONFLICT(id) DO UPDATE "
        "SET data=excluded.data, listed=max(listed,excluded.listed)",
        (eid, json.dumps(entity), int(listed)))
    return eid


def insert_relation(conn, rid, subject, obj, kind, confidence, evidence, status, method, workspace=None, *, symmetric=False):
    data = {"type": kind, "confidence": confidence, "evidence": evidence, "extraction_method": method}
    if symmetric:
        data["symmetric"] = True
    result = conn.execute(
        "INSERT INTO graph_relations(id,subject,object,status,workspace,data) VALUES (?,?,?,?,?,?) "
        "ON CONFLICT(id) DO NOTHING", (rid, subject, obj, status, workspace, json.dumps(data)))
    return result.rowcount == 1


def unpack(row):
    rid, subject, obj, status, workspace, data = row
    return {"id": rid, "from": subject, "to": obj, "curator_status": status,
            "tenant_id": workspace, **json.loads(data)}


def log_event(conn, actor, action, detail):
    conn.execute("INSERT INTO audit VALUES (?,?,?,?)",
                 (datetime.now(timezone.utc).isoformat(), actor, action, json.dumps(detail)))


def read_graph(conn, workspace="public", *, published=True):
    """Read edges and both endpoints using the caller's SQLite snapshot."""
    query = "SELECT id,subject,object,status,workspace,data FROM graph_relations"
    args = ()
    if published:
        query += " WHERE status IN (?,?) AND (workspace IS NULL OR workspace=?)"
        args = (*PUBLIC_STATUSES, None if workspace == "public" else workspace)
    relations = [unpack(row) for row in conn.execute(query + " ORDER BY rowid", args)]
    endpoints = {eid for r in relations for eid in (r["from"], r["to"])}
    entities = {eid: json.loads(data) for eid, data, listed in
                conn.execute("SELECT id,data,listed FROM graph_entities")
                if not published or listed or eid in endpoints}
    return entities, relations


class Store:
    def seed(self):
        from backend.app.core.security import hash_password
        from backend.app.services.seed_loader import populate
        with persistence.transaction(write=True) as conn:
            populate(conn)
            for role in ("curator", "admin"):
                email = f"{role}@halo.local"
                if not conn.execute("SELECT 1 FROM users WHERE email=?", (email,)).fetchone():
                    conn.execute("INSERT INTO users VALUES (?,?,?)",
                                 (email, hash_password(f"{role}-pass"), role))

    def graph(self, workspace="public", *, published=True):
        key = (persistence.cache_stamp(), workspace, published)
        with _GRAPH_LOCK:
            cached = _GRAPH_CACHE.get(key)
            if cached is None:
                with persistence.transaction() as conn:
                    cached = read_graph(conn, workspace, published=published)
                if len(_GRAPH_CACHE) >= 8:
                    _GRAPH_CACHE.clear()
                _GRAPH_CACHE[key] = cached
        entities, relations = cached
        return {eid: dict(entity) for eid, entity in entities.items()}, list(relations)

    @property
    def relations(self):
        return self.graph(published=False)[1]

    @property
    def entities(self):
        return self.graph(published=False)[0]

    @property
    def audit(self):
        with persistence.transaction() as conn:
            return [{"at": at, "actor": actor, "action": action, "detail": json.loads(detail)}
                    for at, actor, action, detail in conn.execute("SELECT * FROM audit")]

    def audit_emit(self, actor, action, detail=None):
        with persistence.transaction(write=True) as conn:
            log_event(conn, actor, action, detail or {})

    def add_relation(self, from_id, to_id, rtype, confidence, evidence, status="pending",
                     method="manual", tenant_id=None, actor="local"):
        rid = str(uuid.uuid4())
        with persistence.transaction(write=True) as conn:
            insert_relation(conn, rid, from_id, to_id, rtype, confidence, evidence, status, method, tenant_id)
            log_event(conn, actor, "propose_relation", {"id": rid, "workspace": tenant_id or "public"})
        return {"id": rid, "curator_status": status}


DB = Store()
