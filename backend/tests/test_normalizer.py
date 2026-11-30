"""Normalizer tests (runnable now)."""
from backend.app.services.normalizer import resolve_entity


def test_rapamycin_resolves_sirolimus():
    r = resolve_entity("Rapamycin", "Compound")
    assert r["canonical"] == "Sirolimus" and not r["needs_review"]

def test_mtor_gene_resolves():
    r = resolve_entity("mechanistic target of rapamycin", "Gene")
    assert r["canonical"] == "MTOR"

def test_unknown_needs_review():
    assert resolve_entity("mystery-x-123", "Gene")["needs_review"] is True
