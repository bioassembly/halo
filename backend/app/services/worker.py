"""Collect bibliography for manual review. Article retrieval establishes no biological relation."""
from backend.app.services.pubmed import efetch, esearch


def extract_entities_relations(abstract: dict) -> dict:
    entities = [{"label": abstract["title"], "type": "Study"}] if abstract.get("title") else []
    return {"entities": entities, "relations": []}


def run_ingest_job(term: str, max_pmids: int = 5) -> dict:
    pmids = esearch(term, retmax=max_pmids)
    return {"term": term, "pmids": pmids, "articles": [efetch(pmid) for pmid in pmids],
            "staged": 0, "rejected": 0, "backend": "bibliography_preview"}
