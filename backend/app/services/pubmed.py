"""PubMed E-utilities adapter (Phase 4/5). Real path via Biopython; mock fallback offline.

Rate policy: 3 rps anon, 10 rps with API key. Always sets tool+email.
"""
from __future__ import annotations

from backend.app.core.config import settings

MOCK_ABSTRACTS = {
    "19587680": {"pmid": "19587680", "title": "Rapamycin fed late in life extends lifespan in genetically heterogeneous mice",
                 "abstract": "Rapamycin inhibits mTOR and extends lifespan in mice.",
                 "species": "Mus musculus", "study_type": "in_vivo_mouse"},
}

def esearch(term: str, retmax: int = 20) -> list[str]:
    try:
        from Bio import Entrez
        Entrez.email, Entrez.tool = settings.ncbi_email, settings.ncbi_tool
        if settings.ncbi_api_key:
            Entrez.api_key = settings.ncbi_api_key
        h = Entrez.esearch(db="pubmed", term=term, retmax=retmax)
        return Entrez.read(h)["IdList"]
    except Exception:  # noqa: BLE001 - offline mock fallback is intentional
        return [pmid for pmid, a in MOCK_ABSTRACTS.items() if term.lower().split()[0] in a["title"].lower()][:retmax]

def efetch(pmid: str) -> dict:
    if pmid in MOCK_ABSTRACTS:
        return MOCK_ABSTRACTS[pmid]
    try:
        from Bio import Entrez
        Entrez.email, Entrez.tool = settings.ncbi_email, settings.ncbi_tool
        h = Entrez.efetch(db="pubmed", id=pmid, retmode="xml")
        rec = Entrez.read(h)[0]
        return {"pmid": pmid, "title": str(rec.get("Title", "")),
                "abstract": str(rec.get("Abstract", "")),
                "species": "unknown", "study_type": "review"}
    except Exception:  # noqa: BLE001 - offline stub record is intentional
        return {"pmid": pmid, "title": "", "abstract": "", "species": "unknown", "study_type": "review"}
