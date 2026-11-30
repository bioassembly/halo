"""A bibliography entry alone supplies no biological relation."""
from backend.app.services.normalizer import resolve_entity
from backend.app.services.validation import validate_relation
from backend.app.services.worker import extract_entities_relations

def test_titles_do_not_create_senescence_assertions():
    for title in ("Rapamycin fed late in life", "Study of cellular senescence", "Unrelated article"):
        result = extract_entities_relations({"pmid": "123", "title": title})
        assert result["entities"] == [{"label": title, "type": "Study"}]
        assert result["relations"] == []


def test_eval_gate_rejects_reversed_extraction():
    # A (bad) extractor emitting Gene -INHIBITS-> Compound must die at the gate.
    violations = validate_relation("MTOR", "Sirolimus", "INHIBITS", 0.6,
                                   [{"source": "llm", "species": "Mus musculus",
                                     "study_type": "in_vivo_mouse"}],
                                   "Gene", "Compound")
    assert any("R4" in v for v in violations)


def test_eval_gate_rejects_human_lifespan_extraction():
    violations = validate_relation("StudyX", "Homo sapiens", "EXTENDS_LIFESPAN_IN", 0.7,
                                   [{"source": "llm", "pmid": "1",
                                     "species": "Homo sapiens",
                                     "study_type": "human_cohort"}],
                                   "Study", "Organism")
    assert any("R5" in v for v in violations)


def test_eval_synonym_resolution():
    assert resolve_entity("rapamycin", "Compound")["canonical"] == "Sirolimus"
    assert resolve_entity("mTOR", "Gene")["canonical"] == "MTOR"
    unknown = resolve_entity("zz-novel-entity", "Gene")
    assert unknown["needs_review"] is True
