# Architecture Direction — Phase 0 (binding for Phase 2)

```
[Astro Web] ──REST/JSON──> [FastAPI api] ──Bolt──> [Neo4j graph (system of record)]
     │                           │  ├─> [Postgres|SQLite auth/billing]*   ├─> Neosemantics RDF export
     │                           │  ├─> [Redis queue/cache] + [Celery worker: ingest/extract]
     │                           └──> [Audit log + metering + API-key vault (hashed)]
[Ingestion worker] ──E-utilities (Biopython, 3/10 rps)──> PubMed
                   ──adapters──> GenAge/DrugAge/OpenGenes/OpenTargets/ChEMBL/UniProt
                   ──LLM extract (strict JSON schema)──> normalize ──> Neo4j (pending) ──> curator UI ──> approved
[Exports] JSON/CSV/JSON-LD/RDF-Turtle/GraphML/Cypher (+ OWL where feasible)
```

## Key choices (why)

- **Neo4j primary; relational only for auth/billing.** Graph traversals ("genes linking
  two hallmarks") are 10–100× simpler in Cypher than SQL joins. No graph-in-Postgres.
- **FastAPI + Pydantic v2 + strict JSON-schema extraction.** Single validation language
  from HTTP → extractor → SHACL-equivalent checks.
- **Celery+Redis for ingest** (long PubMed backfills, LLM batches); sync path only for
  single-abstract preview. RQ acceptable swap; interface `enqueue_ingest_job()` isolates it.
- **Astro 4 static + React islands + Cytoscape.js + Zod (migrated from Next.js).**
  Content-first static shell with `client:load` islands for the interactive
  explorer/admin/search/export; Cytoscape stays in the explorer island.
  Rationale: smaller JS, faster first paint for research docs, same React reuse.
- **JWT (short-lived access + rotating refresh, httpOnly) + RBAC admin/curator/viewer;**
  Clerk/Auth0 adapter noted for Enterprise SSO (Phase 9). API keys: `halo_` prefix,
  stored as sha256, prefix indexed for lookup.
- **Multi-tenancy:** shared graph (public curated) + `workspace_id` scoping for private
  uploads/saved graphs; private triples carry `tenant_id`, never leak to public queries.
- **Observability:** structlog JSON logs, /healthz, Prometheus metrics stub, Sentry hook.
  Backups: Neo4j dump + APOC export nightly; tested restore in DEPLOY.md.

## What Phase 2 must finalize

Service boundaries + data-flow sequence, full OpenAPI route table, Cypher query catalog
for the 6 hero NL questions, LLM prompt + JSON schema + confidence rubric, threat model
(OWASP Top 10, no PHI), tenancy + RLS rules, local-vs-prod topology with Aura option.

*SQLite default for local (zero-ops); Postgres in prod compose profile.
