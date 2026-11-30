"""SQLite persistence for auth/billing/audit/usage (Phase 7). Stdlib only.

Graph stays in Neo4j (prod) / in-memory Store (dev); this module persists the
stateful SaaS side so demo users/keys/audit survive restarts without Postgres.
Postgres remains the prod profile — same table names transfer 1:1.
"""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

DB_PATH = Path(__file__).resolve().parents[3] / "data" / "halo_state.db"
SCHEMA = """
CREATE TABLE IF NOT EXISTS users(email TEXT PRIMARY KEY, pw TEXT, role TEXT);
CREATE TABLE IF NOT EXISTS api_keys(hash TEXT PRIMARY KEY, prefix TEXT, role TEXT);
CREATE TABLE IF NOT EXISTS audit(at TEXT, actor TEXT, action TEXT, detail TEXT);
CREATE TABLE IF NOT EXISTS usage(key_prefix TEXT, endpoint TEXT, count INTEGER DEFAULT 0,
  PRIMARY KEY(key_prefix, endpoint));
CREATE TABLE IF NOT EXISTS subscriptions(email TEXT PRIMARY KEY, tier TEXT, status TEXT);
CREATE TABLE IF NOT EXISTS saved_items(owner TEXT, kind TEXT, name TEXT, payload TEXT,
  workspace TEXT DEFAULT 'public', updated TEXT,
  PRIMARY KEY(owner, kind, name));
"""

def connect() -> sqlite3.Connection:
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    c = sqlite3.connect(str(DB_PATH))
    c.executescript(SCHEMA)
    return c

def save_state(users: dict, keys: dict, audit: list):
    c = connect()
    for email, u in users.items():
        c.execute("INSERT OR REPLACE INTO users VALUES (?,?,?)", (email, u["pw"], u["role"]))
    for h, k in keys.items():
        c.execute("INSERT OR REPLACE INTO api_keys VALUES (?,?,?)", (h, k["prefix"], k["role"]))
    for a in audit[-500:]:
        c.execute("INSERT INTO audit VALUES (?,?,?,?)",
                  (a["at"], a["actor"], a["action"], json.dumps(a["detail"])))
    c.commit()
    c.close()

def load_state() -> tuple[dict, dict]:
    c = connect()
    users = {r[0]: {"pw": r[1], "role": r[2]} for r in c.execute("SELECT * FROM users")}
    keys = {r[0]: {"prefix": r[1], "role": r[2]} for r in c.execute("SELECT * FROM api_keys")}
    c.close()
    return users, keys

def record_usage(prefix: str, endpoint: str):
    c = connect()
    c.execute("INSERT INTO usage VALUES (?,?,1) ON CONFLICT(key_prefix, endpoint) DO UPDATE SET count=count+1",
              (prefix, endpoint))
    c.commit()
    c.close()

def save_item(owner: str, kind: str, name: str, payload: str, workspace: str = "public"):
    from datetime import datetime, timezone
    c = connect()
    c.execute("INSERT INTO saved_items VALUES (?,?,?,?,?,?) "
              "ON CONFLICT(owner, kind, name) DO UPDATE SET payload=excluded.payload, "
              "workspace=excluded.workspace, updated=excluded.updated",
              (owner, kind, name, payload, workspace,
               datetime.now(timezone.utc).isoformat()))
    c.commit()
    c.close()

def list_items(owner: str) -> list[dict]:
    c = connect()
    rows = c.execute("SELECT kind, name, payload, workspace, updated FROM saved_items "
                     "WHERE owner=? ORDER BY updated DESC", (owner,)).fetchall()
    c.close()
    return [{"kind": k, "name": n, "payload": p, "workspace": w, "updated": u}
            for k, n, p, w, u in rows]

def delete_item(owner: str, kind: str, name: str) -> bool:
    c = connect()
    cur = c.execute("DELETE FROM saved_items WHERE owner=? AND kind=? AND name=?",
                    (owner, kind, name))
    c.commit()
    c.close()
    return cur.rowcount > 0
