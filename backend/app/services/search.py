"""Template NL->structured search v1 (Phase 5). Deterministic, no LLM needed.

Matches hero questions by keyword rules; returns {mode, filters, cypher_hint}.
LLM GraphRAG (v2) will call the same filter contract.
"""
from __future__ import annotations


def nl_to_filters(q: str) -> dict:
    s = q.lower()
    f: dict = {"q": q}
    if "senescence" in s and ("compound" in s or "inhibit" in s or "drug" in s):
        f.update({"mode": "senescence_inhibitors", "hallmark": "HALO:000008",
                   "rel": ["INHIBITS", "REDUCES", "TARGETS"], "human_only": "human" in s})
    elif "mitochondrial" in s and "inflammation" in s:
        f.update({"mode": "bridge_genes", "hallmarks": ["HALO:000007", "HALO:000011"]})
    elif "mtor" in s:
        f.update({"mode": "mtor_senescence", "gene": "MTOR", "hallmark": "HALO:000008"})
    elif "biomarker" in s and ("epigenetic" in s or "age acceleration" in s):
        f.update({"mode": "epigenetic_biomarkers", "hallmark": "HALO:000003"})
    elif "healthspan" in s and ("trial" in s or "human" in s):
        f.update({"mode": "healthspan_with_trials", "organism": "Mus musculus"})
    elif "proteostasis" in s and ("macroautophagy" in s or "autophagy" in s):
        f.update({"mode": "pathway_bridge", "hallmarks": ["HALO:000004", "HALO:000005"]})
    else:
        f.update({"mode": "keyword"})
    return f

CYPHER_HINTS = {    "senescence_inhibitors": "MATCH (c)-[r:INHIBITS|REDUCES|TARGETS]->(m) WHERE m.halo_id='HALO:000008' RETURN c,r,m",
    "bridge_genes": "MATCH (g:Gene)--(h1:Hallmark),(g)--(h2:Hallmark) WHERE h1.halo_id IN $hallmarks RETURN g",
    "mtor_senescence": "MATCH (c)-[:INHIBITS|TARGETS]->(:Gene {label:'MTOR'}) MATCH (c)--(m) WHERE m.halo_id='HALO:000008' RETURN c,m",
    "epigenetic_biomarkers": "MATCH (b:Biomarker)-[r:BIOMARKER_FOR]->(:Hallmark {halo_id:'HALO:000003'}) RETURN b,r",
    "healthspan_with_trials": "MATCH (i)-[:EXTENDS_LIFESPAN_IN|IMPROVES_HEALTHSPAN_IN]->(:Organism) MATCH (i)-[:TESTED_IN]->(t:Trial) RETURN i,t",
    "pathway_bridge": "MATCH (p:Pathway)--(:Hallmark {halo_id:'HALO:000004'}) MATCH (p)--(:Hallmark {halo_id:'HALO:000005'}) RETURN p",
    "keyword": "MATCH (n) WHERE toLower(n.label) CONTAINS toLower($q) RETURN n LIMIT 50",
}


def build_answer_card(rows: list[dict], entities: dict, max_edges: int = 5) -> dict:
    """Evidence-grounded answer card v1 (GraphRAG seam).

    Each bullet cites one edge id + first PMID. No prose beyond joined labels —
    the LLM layer (Phase 9 full) may verbalize but must keep these citations.
    """
    bullets = []
    for r in rows[:max_edges]:
        f = entities.get(r["from"], {}).get("label", r["from"])
        t = entities.get(r["to"], {}).get("label", r["to"])
        pmids = [e.get("pmid") for e in r.get("evidence", []) if e.get("pmid")]
        species = sorted({e.get("species", "?") for e in r.get("evidence", [])})
        bullets.append({
            "text": f"{f} —{r['type']}→ {t} (conf {r['confidence']})",
            "edge": r["id"],
            "pmid": pmids[0] if pmids else None,
            "species": species,
        })
    return {"bullets": bullets, "cited_edges": [b["edge"] for b in bullets],
            "note": "research-use-only; verify PMIDs before citing"}
