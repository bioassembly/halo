"""Stage model-organism observations from a local DrugAge record."""
from __future__ import annotations

from backend.app.services.adapters.base import read_tsv, stage_candidates

SOURCE = "drugage"


def rows_to_candidates(rows: list[dict]) -> list[dict]:
    out = []
    for r in rows:
        compound = (r.get("compound") or r.get("drug") or "").strip()
        if not compound:
            continue
        organism = r.get("organism")
        if not organism:
            raise ValueError(f"DrugAge record for {compound} is missing its organism")
        base_ev = {
            "source": "HAGR DrugAge", "url": r.get("url") or "https://genomics.senescence.info/drugs/",
            "species": organism, "study_type": "curated_db", "reported_target": r.get("target", ""),
            "summary": f"DrugAge annotates {compound}"
                     + (f" lifespan effect: {r['effect']}" if r.get("effect") else "")
                     + f" in {organism}.",
        }
        out.append({
            "from_label": compound, "from_type": "Compound",
            "to_label": organism, "to_type": "Organism",
            "rel": "ASSOCIATED_WITH", "confidence": 0.45,
            "evidence": [dict(base_ev)],
        })
    return out


def run(actor: str = "adapter") -> dict:
    rows = read_tsv(SOURCE)
    result = stage_candidates(rows_to_candidates(rows or []), SOURCE, actor)
    result["origin"] = "inbox" if rows is not None else "unavailable"
    return result
