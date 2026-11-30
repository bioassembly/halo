"""Seed provenance audit (DoD guardrail).

Every seed triple must carry at least one evidence entry with a PMID, a species,
and a study_type. Review-level hallmark↔hallmark edges may use species
"N/A (review)" only when study_type == "review". No "no single PMID" markers
may remain — curated-DB entries must be paired with a primary PMID.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SEED_FILES = ["data/seed/triples.json", "data/seed/triples_round2.json"]


def _triples():
    out = []
    for fn in SEED_FILES:
        out += json.loads((ROOT / fn).read_text())["triples"]
    return out


def test_all_seed_evidence_has_pmid_species_study_type():
    bad = []
    for t in _triples():
        ok = any(
            (e.get("pmid") or "").strip()
            and (e.get("species") or "").strip()
            and (e.get("study_type") or "").strip()
            and (e["species"] != "N/A (review)" or e["study_type"] == "review")
            for e in t["evidence"]
        )
        if not ok:
            bad.append(f'{t["from"]["label"]} -[{t["rel"]}]-> {t["to"].get("label")}')
    assert not bad, f"seed triples missing PMID/species/study_type: {bad}"


def test_no_unresolved_pmid_markers():
    raw = "".join((ROOT / fn).read_text() for fn in SEED_FILES)
    assert "no single PMID" not in raw


def test_hallmark_seed_complete():
    halls = json.loads((ROOT / "data/seed/hallmarks.json").read_text())["hallmarks"]
    assert len(halls) == 12
    assert {h["halo_id"] for h in halls} == {f"HALO:00000{i}" for i in range(1, 10)} | {
        "HALO:000010", "HALO:000011", "HALO:000012"}


def test_loaded_graph_preserves_provenance():
    from backend.app.core.store import DB
    DB.seed()
    assert len(DB.relations) >= 20
    missing = [r["id"] for r in DB.relations if not r["evidence"]]
    assert not missing, f"relations without evidence: {missing}"
