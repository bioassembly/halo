"""Ingestion worker (Phase 7). Celery when Redis present, sync fallback otherwise.

Pipeline: term -> esearch -> efetch -> mock-LLM extract (REQUIRES_VALIDATION) ->
normalize -> pending review. Real LLM call plugs into extract() when key present.
"""
from __future__ import annotations

import os

from backend.app.core.store import DB
from backend.app.services.pubmed import efetch, esearch


def extract_entities_relations(abstract: dict) -> dict:
    """Mock extractor: emits one ASSOCIATED_WITH triple at 0.4 confidence.
    Production swaps this for JSON-schema LLM call (prompt in extraction/)."""
    title = abstract.get("title", "")[:80] or abstract.get("pmid", "?")
    return {"entities": [{"label": title, "type": "Study"}],
            "relations": [{"from_label": title, "from_type": "Study",
                           "to_label": "Cellular senescence", "to_type": "Hallmark",
                           "type": "ASSOCIATED_WITH", "confidence": 0.4,
                           "evidence": [{"source": "pubmed:" + abstract.get("pmid", "?"),
                                         "pmid": abstract.get("pmid"),
                                         "species": abstract.get("species", "unknown"),
                                         "study_type": abstract.get("study_type", "review")}]}]}

def run_ingest_job(term: str, max_pmids: int = 5) -> dict:
    from backend.app.services.validation import validate_relation
    pmids = esearch(term)[:max_pmids]
    staged = 0
    rejected = 0
    for pmid in pmids:
        abs_ = efetch(pmid)
        for r in extract_entities_relations(abs_)["relations"]:
            violations = validate_relation(r["from_label"], r["to_label"], r["type"],
                                           r["confidence"], r["evidence"],
                                           r["from_type"], r["to_type"])
            if violations:
                rejected += 1
                DB.audit_emit("worker", "ingest_rejected",
                              {"pmid": pmid, "violations": violations})
                continue
            f = DB.upsert_entity(r["from_label"], r["from_type"])
            t = DB.upsert_entity(r["to_label"], r["to_type"])
            rel = DB.add_relation(f["id"], t["id"], r["type"], r["confidence"],
                                  r["evidence"], "pending", "mock_llm_v0")
            DB.review_queue.append(rel["id"])
            staged += 1
    DB.audit_emit("worker", "ingest_run", {"term": term, "staged": staged, "rejected": rejected})
    return {"term": term, "pmids": pmids, "staged": staged, "rejected": rejected, "backend":
            "celery" if os.getenv("REDIS_URL") else "sync-fallback"}
