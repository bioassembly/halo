"""GenAge adapter (HAGR — genomics.senescence.info).

Attribution: de Magalhães lab, Human Ageing Genomic Resources. Every staged
edge cites the GenAge download + retrieval date as curated_db evidence and
ships pending at LOW confidence (0.45, REQUIRES_VALIDATION semantics):
database membership is association, not mechanism.

Input columns (data/inbox/genage.tsv, tab-delimited, headers case-insensitive):
  symbol (required) | name | entrez | effect (pro-longevity|anti-longevity|...)
  | organism (default Homo sapiens) | url
Effect maps to rel: pro-longevity → ASSOCIATED_WITH human-longevity proxy?
No — HALO has no longevity node; edges go Gene -ASSOCIATED_WITH-> the
nutrient-sensing/senescence hallmark ONLY when effect is explicit, else
Gene -PARTICIPATES_IN-> Deregulated nutrient-sensing at 0.4. Conservative by
design; curators upgrade with primary PMIDs.
"""
from __future__ import annotations

from backend.app.services.adapters.base import (
    fetch_text,
    now_iso,
    parse_loose_tsv,
    read_tsv,
    stage_candidates,
)

SOURCE = "genage"
HALLMARK = "Deregulated nutrient-sensing"
GENAGE_URL = "https://genomics.senescence.info/genes/"


def rows_to_candidates(rows: list[dict]) -> list[dict]:
    out = []
    for r in rows:
        symbol = (r.get("symbol") or r.get("gene") or "").strip()
        if not symbol:
            continue
        organism = r.get("organism") or "Homo sapiens"
        effect = (r.get("effect") or "").lower()
        rel = "ASSOCIATED_WITH" if "longevity" in effect else "PARTICIPATES_IN"
        conf = 0.45 if "longevity" in effect else 0.4
        out.append({
            "from_label": symbol, "from_type": "Gene",
            "to_label": HALLMARK, "to_type": "Hallmark",
            "rel": rel, "confidence": conf,
            "evidence": [{
                "source": f"HAGR GenAge ({r.get('url') or GENAGE_URL}, retrieved {now_iso()[:10]})",
                "species": organism, "study_type": "curated_db",
                "quote": f"GenAge lists {symbol}"
                         + (f" ({r['name']})" if r.get("name") else "")
                         + (f"; reported effect: {r['effect']}" if r.get("effect") else "")
                         + ". Database membership only — mechanism requires primary PMID.",
            }],
        })
    return out


def run(actor: str = "adapter") -> dict:
    rows = read_tsv(SOURCE)
    origin = "inbox"
    if rows is None:
        origin = "live"
        text = fetch_text(GENAGE_URL)
        rows = parse_loose_tsv(text) if text and "\t" in text else []
    result = stage_candidates(rows_to_candidates(rows or []), SOURCE, actor)
    result["origin"] = origin
    return result
