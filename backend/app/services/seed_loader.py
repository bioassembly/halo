"""Seed loader stub (Phase 3): validates seed JSON against Pydantic models."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from backend.app.models.schemas import RelationIn

root = Path(__file__).resolve().parents[3]
triples = []
for fn in ("data/seed/triples.json", "data/seed/triples_round2.json"):
    p = root / fn
    if p.exists():
        triples += json.loads(p.read_text())["triples"]
ok = sum(1 for t in triples for _ in [RelationIn(
    from_id=t["from"]["label"], to_id=t["to"].get("label", "?"), type=t["rel"],
    confidence=t["confidence"],
    evidence=[{"source": e["source"], "pmid": e.get("pmid"), "species": e.get("species", "unknown"),
               "study_type": e.get("study_type", "review"), "quote": e.get("quote")} for e in t["evidence"]])])
print(f"validated {ok}/{len(triples)} seed relations OK (Neo4j load = Phase 3 next)")
