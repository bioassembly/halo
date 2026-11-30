"""DrugAge adapter (HAGR drug ageing database).

Attribution: HAGR DrugAge. Staged edges are Compound -ASSOCIATED_WITH->
Organism at 0.45 (lifespan observation in a model, NOT a human claim —
R5-safe by construction: species is the model organism, organism nodes are
never Homo sapiens here) plus Compound -PARTICIPATES_IN-> Deregulated
nutrient-sensing when a target pathway is annotated. All pending.

Input columns (data/inbox/drugage.tsv): compound (required) | target |
  organism (default Mus musculus) | effect | url
"""
from __future__ import annotations

from backend.app.services.adapters.base import now_iso, read_tsv, stage_candidates

SOURCE = "drugage"


def rows_to_candidates(rows: list[dict]) -> list[dict]:
    out = []
    for r in rows:
        compound = (r.get("compound") or r.get("drug") or "").strip()
        if not compound:
            continue
        organism = r.get("organism") or "Mus musculus"
        base_ev = {
            "source": f"HAGR DrugAge (retrieved {now_iso()[:10]})",
            "species": organism, "study_type": "curated_db",
            "quote": f"DrugAge annotates {compound}"
                     + (f" lifespan effect: {r['effect']}" if r.get("effect") else "")
                     + f" in {organism}. Model-organism observation only.",
        }
        out.append({
            "from_label": compound, "from_type": "Compound",
            "to_label": organism, "to_type": "Organism",
            "rel": "ASSOCIATED_WITH", "confidence": 0.45,
            "evidence": [dict(base_ev)],
        })
        if r.get("target"):
            out.append({
                "from_label": compound, "from_type": "Compound",
                "to_label": r["target"], "to_type": "Gene",
                "rel": "PARTICIPATES_IN", "confidence": 0.4,
                "evidence": [dict(base_ev,
                                  quote=base_ev["quote"] + f" Annotated target: {r['target']}.")],
            })
    return out


def run(actor: str = "adapter") -> dict:
    rows = read_tsv(SOURCE)
    result = stage_candidates(rows_to_candidates(rows or []), SOURCE, actor)
    result["origin"] = "inbox" if rows is not None else "unavailable"
    return result
