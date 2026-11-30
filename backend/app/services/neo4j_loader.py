"""Neo4j loader (Phase 7/8). Dry-run generates Cypher; live load needs Bolt.

Usage: dry_run() in CI (no DB); load_live() when NEO4J up. Idempotent MERGEs.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]

def build_cypher() -> str:
    stmts = [Path(ROOT / "ontology/cypher/constraints.cypher").read_text()]
    halls = json.loads((ROOT / "data/seed/hallmarks.json").read_text())["hallmarks"]
    for h in halls:
        stmts.append(f'MERGE (:Hallmark {{halo_id:"{h["halo_id"]}", label:"{h["label"]}"}});')
    trips = json.loads((ROOT / "data/seed/triples.json").read_text())["triples"]
    for t in trips:
        f, to = t["from"]["label"].replace('"', ''), t["to"].get("label", "?").replace('"', '')
        stmts.append(f'MERGE (a:{t["from"]["type"]} {{label:"{f}"}}) '
                     f'MERGE (b:{to and t["to"].get("type", "Mechanism")} {{label:"{to}"}}) '
                     f'MERGE (a)-[:{t["rel"]} {{confidence:{t["confidence"]}}}]->(b);')
    return "\n".join(stmts)

def dry_run() -> dict:
    cy = build_cypher()
    assert "HALO:000008" in cy and "MERGE" in cy
    return {"statements": cy.count("MERGE"), "chars": len(cy), "status": "dry-run-ok"}

def load_live(uri: str, user: str, password: str) -> dict:
    from neo4j import GraphDatabase
    drv = GraphDatabase.driver(uri, auth=(user, password))
    cy = build_cypher()
    with drv.session() as s:
        for stmt in [x.strip() for x in cy.split(";") if x.strip()]:
            s.run(stmt)
    drv.close()
    return {"status": "loaded", "statements": cy.count("MERGE")}
