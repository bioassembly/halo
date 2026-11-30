"""OpenGenes adapter (open-genes.com, CC-BY-4.0).

Attribution: Open Genes team, 2,402 aging-associated genes. Staged edges are
Gene -ASSOCIATED_WITH-> Cellular senescence at 0.4 ONLY when the row's
function annotation mentions senescence/inflammation; otherwise
Gene -PARTICIPATES_IN-> Deregulated nutrient-sensing at 0.35. All pending,
curated_db evidence with retrieval date.

Input columns (data/inbox/opengenes.tsv): symbol (required) | name |
  function | homologue | url
"""
from __future__ import annotations

from backend.app.services.adapters.base import now_iso, read_tsv, stage_candidates

SOURCE = "opengenes"
_SEN = ("senescence", "senescent", "inflamm", "sasp")


def rows_to_candidates(rows: list[dict]) -> list[dict]:
    out = []
    for r in rows:
        symbol = (r.get("symbol") or r.get("gene") or "").strip()
        if not symbol:
            continue
        func = (r.get("function") or "").lower()
        sen = any(k in func for k in _SEN)
        out.append({
            "from_label": symbol, "from_type": "Gene",
            "to_label": "Cellular senescence" if sen else "Deregulated nutrient-sensing",
            "to_type": "Hallmark",
            "rel": "ASSOCIATED_WITH" if sen else "PARTICIPATES_IN",
            "confidence": 0.4 if sen else 0.35,
            "evidence": [{
                "source": f"OpenGenes (CC-BY-4.0, retrieved {now_iso()[:10]})",
                "species": "Homo sapiens", "study_type": "curated_db",
                "quote": f"OpenGenes lists {symbol}"
                         + (f": {r['function'][:200]}" if r.get("function") else "")
                         + ". Database membership only.",
            }],
        })
    return out


def run(actor: str = "adapter") -> dict:
    rows = read_tsv(SOURCE)
    result = stage_candidates(rows_to_candidates(rows or []), SOURCE, actor)
    result["origin"] = "inbox" if rows is not None else "unavailable"
    return result
