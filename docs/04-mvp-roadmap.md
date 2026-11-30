# MVP → V2 Roadmap — Phase 0

## MVP definition of done (Phase 1–8 exit)

- [ ] 12 Hallmark nodes + ≥60 entities + ≥120 approved edges, all with PMID + species + study_type.
- [ ] Neo4j constraints/indexes applied; seed via `data/seed/*.json` idempotently.
- [ ] FastAPI: `/entities`, `/relations`, `/search` (structured), `/export`, `/admin/review`, `/auth`, `/apikeys` with tests ≥80% on services.
- [ ] Next.js: landing, dashboard, Cytoscape.js explorer with filters + detail panel, entity page, admin queue, RUO banners.
- [ ] Ingestion: PubMed esearch→efetch→extract(JSON schema)→normalize→review queue; rate 3/s anon, 10/s keyed; tool+email set.
- [ ] SaaS: JWT+RBAC, API key hashing (sha256), rate limit (slowapi/redis), audit log, Stripe stub.
- [ ] Exports: JSON/CSV/JSON-LD/GraphML/Cypher; SHACL-equivalent API validation.
- [ ] Docker Compose up; CI green; backup + monitoring docs.

## Phase exit mapping

P1 PRD → `docs/PRD.md`. P2 arch → `docs/ARCHITECTURE.md` + this dir's `05-architecture-direction.md`.
P3 model → `ontology/*` + `backend/app/models/*` + Cypher in `ontology/cypher/`.
P4 pipeline → `backend/app/services/ingestion/*` + prompts in `backend/app/services/extraction/prompts/`.
P5 API → `backend/app/**` + `backend/tests/**`. P6 web → `frontend/**`.
P7 hardening → evals `backend/tests/test_extraction_eval.py`, `test_ontology_validation.py`.
P8 deploy → `infra/docker-compose.yml`, `.github/workflows/ci.yml`, `docs/DEPLOY.md`, `docs/legal/*`.

## Pricing sketch (validate in Phase 1)

Researcher $29/mo (explorer + 1k API calls), Team $199/mo (workspaces, saved graphs, 50k calls),
Enterprise custom (SSO, private PDFs, Aura/VPC, audit export, SLA). Metering from day one.
