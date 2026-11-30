"""Fetch PubMed bibliography on request. Graph browsing is entirely offline."""
from Bio import Entrez

from backend.app.core.config import settings


def _options():
    return {"email": settings.ncbi_email, "tool": settings.ncbi_tool, "api_key": settings.ncbi_api_key or None}


def esearch(term: str, retmax: int = 20) -> list[str]:
    if not term.strip():
        return []
    with Entrez.esearch(db="pubmed", term=term, retmax=retmax, **_options()) as handle:
        return [str(item) for item in Entrez.read(handle)["IdList"]]


def efetch(pmid: str) -> dict:
    with Entrez.efetch(db="pubmed", id=pmid, retmode="xml", **_options()) as handle:
        articles = Entrez.read(handle).get("PubmedArticle", [])
    for record in articles:
        citation = record["MedlineCitation"]
        if str(citation["PMID"]) == pmid:
            article = citation["Article"]
            sections = article.get("Abstract", {}).get("AbstractText", [])
            return {"pmid": pmid, "title": str(article["ArticleTitle"]),
                    "abstract": "\n".join(map(str, sections)), "species": "unknown", "study_type": "unknown"}
    raise ValueError(f"PubMed did not return article {pmid}")
