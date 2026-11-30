"""Ontology validation tests (Phase 7 subset — runnable now)."""
import pytest

from backend.app.models.schemas import RelationIn


def _rel(**kw):
    base = {"from_id": "C:sirolimus", "to_id": "G:MTOR", "type": "INHIBITS",
            "confidence": 0.6, "evidence": [{"source": "X", "species": "Mus musculus",
                                             "study_type": "in_vivo_mouse"}]}
    base.update(kw)
    return RelationIn(**base)

def test_evidence_required():
    with pytest.raises(ValueError):
        _rel(evidence=[])

def test_high_confidence_needs_two_sources_or_human():
    with pytest.raises(ValueError):
        _rel(confidence=0.9)  # single mouse evidence
    ok = _rel(confidence=0.9, evidence=[
        {"source": "A", "pmid": "1", "species": "Mus musculus", "study_type": "in_vivo_mouse"},
        {"source": "B", "pmid": "2", "species": "Mus musculus", "study_type": "in_vivo_mouse"}])
    assert ok.confidence == 0.9

def test_unknown_rel_rejected():
    with pytest.raises(ValueError):
        _rel(type="CURES_AGING")
