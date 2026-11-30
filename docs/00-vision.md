# HALO Product Vision — Phase 0

**Version:** 0.1.0 (Phase 0 discovery) · **Date:** 2026-09-09 · **Status:** DRAFT for PRD (Phase 1)

## 1. Thesis

Aging biology is fragmented across papers, databases, and preprints. No single
system links **mechanism → evidence → intervention** with ontology rigor and
machine readability. HALO becomes that system: the trusted map of *why we age*
and *what modulates it*, with every edge cited, scored, and queryable.

## 2. Who HALO serves (v1 priority order)

1. Academic aging labs (PI, postdoc, bioinformatician) — literature triage, hypothesis gen.
2. Longevity biotech / pharma discovery — target + repurposing screens with provenance.
3. Computational biologists / ontology engineers — API + exports (JSON-LD/RDF/Cypher).
4. Longevity VCs / scouts — landscape maps (company→target→hallmark→trial).
5. Concierge clinics / serious biohackers (read-only, RUO-gated) — evidence summaries, never advice.

## 3. Category definition

HALO is **not** a chatbot over papers (Elicit/Consensus), **not** a generic ELN
(Benchling), **not** a target portal (Open Targets). It is:

> **Evidence-grounded aging ontology + knowledge graph + curation loop + API.**

Moat = (a) aging-specific ontology with cross-refs, (b) provenance on every edge,
(c) human-in-the-loop curation that compounds data quality, (d) machine-readable
exports that embed HALO in other pipelines.

## 4. MVP (8–10 weeks, single dev + AI)

- 12 hallmark nodes + ~60 seed entities + ~120 evidence-backed edges (GenAge/CellAge/DrugAge/Open Genes slice + 2023 review).
- Neo4j + FastAPI (entity/relation/search/export endpoints) + Next.js explorer (Cytoscape.js, detail panel with citations).
- Ingestion v0: PubMed E-utilities → structured extraction (JSON schema) → review queue → approve/reject.
- Auth (JWT) + RBAC (admin/curator/viewer) + API keys + rate limits + audit log.
- Exports: JSON/CSV/JSON-LD/GraphML/Cypher. RDF/Turtle + SHACL validation.
- Docker Compose local. CI (lint/test/sast). RUO disclaimers everywhere.

## 5. Category-defining v2 (6–12 mo)

- 10k+ curated edges, full GenAge/DrugAge/CellAge/OpenGenes import adapters, trial registry (ClinicalTrials.gov) + patent adapters.
- GraphRAG semantic search (NL → Cypher + cited answer), saved graphs/searches, workspaces.
- Enterprise: SSO, private PDF ingestion, VPC/BYOC Neo4j Aura, webhooks, SLA audit exports.
- OWL reasoning (Neosemantics), BioCypher-compatible schema sharing, OBO crosswalks (GO/MONDO/UBERON/CL/ChEBI).
- Stripe billing (Researcher/Team/Enterprise), usage metering, MCP server for agents.

## 6. Non-goals (v1)

No dosing guidance, no diagnosis/treatment recommender, no PHI ingestion, no EHR
integration, no claim of FDA-recognized "aging indication", no auto-publishing of
LLM extractions without curator approval.

## 7. Success metrics

- Science trust: % edges with ≥1 PMID + species + study-type (target 100%); % high-conf edges with ≥2 sources (target ≥60%).
- Product: time-to-answer for "compounds inhibiting senescence with human evidence" <30s; weekly returning curators; API p95 <400ms.
- Commercial: 10 design-partner labs, 3 paid pilots in 6 mo; NRR via exports/API dependence.

## 8. Risks → mitigations

Bio-hallucination → JSON-schema extraction + mandatory evidence + curator gate + eval set.
Scope explosion → hallmark-bounded MVP, BioCypher/OBO reuse, no custom ontology religion.
Neo4j ops cost → local Docker default, Aura-managed path, Postgres fallback only for auth/billing (never graph).
Regulatory → RUO banners, no medical-advice endpoints, abuse/rate limits, retention policy.
