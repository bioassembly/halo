# HALO: Hallmarks of Aging Linked Ontology

> Research-use-only longevity knowledge graph SaaS. Not medical advice. For research use only.

HALO is a linked ontology + queryable knowledge graph mapping the biology of aging:
hallmarks → genes → proteins → pathways → mechanisms → compounds → diseases →
biomarkers → studies → trials → tissues → cell types → interventions, all with
evidence provenance, confidence scores, and machine-readable export.

## Scientific anchor

López-Otín et al., *Hallmarks of aging: An expanding universe*, Cell 186(2):243–278 (2023).
DOI: `10.1016/j.cell.2022.11.001` — PMID `36599349`. Expands 2013 9-hallmark set to 12
by adding **disabled macroautophagy, chronic inflammation, dysbiosis**.

Hallmark triage criteria (must satisfy all three):
1. age-associated manifestation,
2. acceleration of aging when experimentally accentuated,
3. opportunity to decelerate/reverse aging by therapeutic intervention.

## Quickstart (local, no credentials)

```bash
cp .env.example .env
docker compose -f infra/docker-compose.yml up --build   # api + neo4j + redis + web (Astro)
# without docker:
pip install -r backend/requirements.txt
uvicorn backend.app.main:app --reload                   # :8000
npm install --prefix frontend && npm run --prefix frontend dev   # :4321
```

Seed data: `data/seed/hallmarks.json` (12 hallmarks, canonical PMIDs).
Ontology schema: `ontology/halo-schema.yaml`.
See the [architecture and workflow diagrams](docs/ARCHITECTURE.md), [product vision](docs/00-vision.md), and [architecture direction](docs/05-architecture-direction.md).

## Repo layout

```
docs/          Phase 0-1 product + science docs
ontology/      schema, SHACL, JSON-LD context, Cypher constraints
backend/       FastAPI + ingestion + extraction (Phases 4-5)
frontend/      Astro explorer (Phase 6, static + React islands)
data/seed/     evidence-grounded seed triples
infra/         compose + CI/CD (Phase 8)
```

## Zero-hallucination policy

Every biological assertion carries: entity IDs, relationship type, evidence source,
quote/summary, confidence 0.0–1.0, citation URL/ID, species/context, study type.
Uncertain = `HYPOTHESIS` / `LOW_CONFIDENCE` / `REQUIRES_VALIDATION`.

## License / disclaimer

Research-use-only. No diagnosis/treatment recommendations. See `docs/legal/` (Phase 8).
