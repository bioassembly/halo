"""In-memory store with seed bootstrap (Phase 5).

Production uses Neo4j (Bolt) for graph + Postgres for auth; this module is the
testable fallback and local-dev default so the API is fully runnable without
Docker. Interface mirrors the Neo4j repo that replaces it (same function names).
"""
from __future__ import annotations

import json
import uuid
from pathlib import Path

from backend.app.services.normalizer import resolve_entity

ROOT = Path(__file__).resolve().parents[3]

class Store:
    def __init__(self):
        self.entities: dict[str, dict] = {}
        self.relations: list[dict] = []
        self.review_queue: list[dict] = []
        self.users: dict[str, dict] = {}
        self.api_keys: dict[str, dict] = {}  # hash -> meta
        self.audit: list[dict] = []
        self.jobs: dict[str, dict] = {}
        self._seeded = False

    def audit_emit(self, actor: str, action: str, detail: dict | None = None):
        from datetime import datetime, timezone
        self.audit.append({"actor": actor, "action": action,
                           "detail": detail or {},
                           "at": datetime.now(timezone.utc).isoformat()})

    def upsert_entity(self, label: str, etype: str, ids: dict | None = None) -> dict:
        eid = f"{etype}:{label}".lower().replace(" ", "_")
        if eid not in self.entities:
            res = resolve_entity(label, etype)
            self.entities[eid] = {"id": eid, "label": res["canonical"],
                                  "type": etype, "ids": {**(res["ids"]), **(ids or {})}}
        return self.entities[eid]

    def add_relation(self, from_id: str, to_id: str, rtype: str, confidence: float,
                     evidence: list[dict], status: str = "approved",
                     method: str = "manual_seed", tenant_id: str | None = None) -> dict:
        rid = str(uuid.uuid4())[:8]
        rel = {"id": rid, "from": from_id, "to": to_id, "type": rtype,
               "confidence": confidence, "evidence": evidence,
               "curator_status": status, "extraction_method": method,
               "tenant_id": tenant_id}  # None = public curated graph
        self.relations.append(rel)
        return rel

    def seed(self):
        if self._seeded:
            return
        self._seeded = True
        try:  # restore persisted SaaS state (users/keys) when present
            from backend.app.core.persistence import load_state
            pu, pk = load_state()
            self.users.update(pu)
            self.api_keys.update(pk)
        except Exception:  # noqa: BLE001,S110 - fresh boot with no state file is normal
            pass
        for h in json.loads((ROOT / "data/seed/hallmarks.json").read_text())["hallmarks"]:
            e = self.upsert_entity(h["label"], "Hallmark", {"halo_id": h["halo_id"]})
            e["halo_id"] = h["halo_id"]
        for seed_file in ("data/seed/triples.json", "data/seed/triples_round2.json"):
            path = ROOT / seed_file
            if not path.exists():
                continue
            for t in json.loads(path.read_text())["triples"]:
                f = self.upsert_entity(t["from"]["label"], t["from"]["type"])
                to = t["to"]
                tid = to.get("halo_id") or to.get("label", "?")
                tt = self.upsert_entity(to.get("label", tid), to.get("type", "Mechanism"))
                self.add_relation(f["id"], tt["id"], t["rel"], t["confidence"],
                                  t["evidence"], "approved", t.get("extraction_method", "manual_seed"))
        # demo curator + viewer
        from backend.app.core.security import hash_password
        self.users["curator@halo.local"] = {"pw": hash_password("curator-pass"),
                                            "role": "curator"}
        self.users["admin@halo.local"] = {"pw": hash_password("admin-pass"),
                                          "role": "admin"}

DB = Store()
