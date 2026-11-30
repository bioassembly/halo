# HALO Architecture — Phase 2 v1.0

## Target topology

![Phase 2 web app, API, graph, application state, and ingestion worker](diagrams/topology.svg)

*Editable source and full-size preview. [topology.dot](diagrams/topology.dot) · [topology.svg](diagrams/topology.svg)*

This diagram shows the Phase 2 design. In the current checkout, FastAPI serves a seeded in-memory graph and SQLite stores application state. A separate loader imports the seed graph into Neo4j. [Graph store](../backend/app/core/store.py) · [Neo4j loader](../backend/app/services/neo4j_loader.py)

The design specifies Cytoscape.js for graph exploration, Zod for client-side validation, and OpenAPI 3.1 for the request interface. Export formats include JSON, CSV, JSON-LD, GraphML, Cypher, and RDF Turtle.

## Service boundaries

- `api/routers/{entities,relations,search,export,admin,auth,apikeys,ingest}.py` — thin HTTP,
  Pydantic v2 I/O, RBAC deps, rate-limit deps, audit emit.
- `services/{extraction,normalizer,graph,search,exporter,provenance,scoring}.py` — pure logic,
  unit-tested, no HTTP imports.
- `core/{config,security,rate_limit,audit,deps}.py` — env, JWT, key hashing, slowapi/redis.
- `models/{entities,relations,evidence,jobs}.py` — Pydantic schemas = API + extractor contract.
- Worker `services/ingestion/{pubmed,adapters,pipeline}.py` — esearch→efetch→extract→
  normalize→pending; 3 rps anon / 10 rps keyed; History server for bulk.

## Ingestion and curation

![Target flow from literature and dataset ingestion through curator approval or rejection](diagrams/ingestion.svg)

*Editable source and full-size preview. [ingestion.dot](diagrams/ingestion.dot) · [ingestion.svg](diagrams/ingestion.svg)*

The Phase 2 design normalizes names against HGNC, ChEBI, and synonyms. It puts curator review before serving public results and uses rejected proposals for extractor evaluation. The current PubMed route fetches a preview, dataset adapters stage pending records, and the worker has a mock extractor. Workspace queries scope results to public records and the selected workspace. Exports use the public scope. [Routes](../backend/app/api/routers.py) · [Ingestion worker](../backend/app/services/worker.py)

## API design (v1 routes)

- `GET /api/v1/entities?q=&type=&hallmark=&page=` · `GET /api/v1/entities/{id}`
- `GET /api/v1/relations?from=&to=&type=&min_confidence=&study_type=&species=`
- `POST /api/v1/search` `{query, filters}` → `{cypher, rows, answer_card{cited_edges}}` (v1: template NL→Cypher + keyword fallback)
- `POST /api/v1/export` `{format: json|csv|jsonld|graphml|cypher|turtle, query}` → file
- `GET/POST /api/v1/admin/review` (curator+) approve/reject/merge + notes; `POST /api/v1/ingest/jobs`
- `POST /api/v1/auth/{login,refresh}` · `/api/v1/apikeys` (create sha256, prefix index, revoke)
- Standard: cursor pagination, `X-Request-Id`, problem+json errors, `/healthz`, `/openapi.json`.

## Auth/security/multi-tenancy

JWT access 15m + refresh 30d rotation (httpOnly, Redis denylist); bcrypt12; RBAC
admin>curator>viewer; API keys `halo_<rand>` sha256-stored; slowapi 60/min anon, metered tiers
authed; audit append-only (who/what/when/diff); secrets via env, never logs; OWASP: Zod+Pydantic
validation, parameterized Cypher only, CORS allowlist, CSP headers, upload scanner (PHI patterns);
RUO refusal blocklist for medical-advice prompts.

## LLM extraction design

Strict JSON schema (`models/extraction.py`): entities[{label,type,ids}], relations[{from,to,
type,direction,evidence{pmid,quote,species,study_type},confidence}], study_class.
Prompts in `services/extraction/prompts/` (system + user + 2 few-shots). Confidence rubric:
+0.3 human study, +0.2 ≥2 PMIDs, +0.15 dose-response/mechanistic, −0.3 review-only,
−0.4 single in-vitro → clamp 0–1, ≥0.8 needs curator + 2nd source. Temp 0, JSON mode.

## Deployment

Local: `infra/docker-compose.yml` (neo4j:5.24 + apoc, redis:7, api). Prod: same + Postgres
profile + Aura option, nightly `neo4j-admin dump` + APOC export, Prometheus `/metrics` stub +
Sentry hook, GH Actions (lint/test/sast/build). Backup/restore runbook in `docs/DEPLOY.md`
(Phase 8). Analytics: privacy-minimal Plausible stub.

## Regenerate the diagrams

After editing a DOT source, render its SVG with Graphviz. Run these commands from the workspace's HALO directory.

```bash
cd docs/diagrams
dot -Tsvg topology.dot -o topology.svg
dot -Tsvg ingestion.dot -o ingestion.svg
```
