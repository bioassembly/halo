# HALO PRD — Phase 1 v1.0

**Status:** APPROVED for build · **Date:** 2026-09-09 · **Owner:** HALO Autonomous Builder
**Anchors:** `docs/00-vision.md`, `01-scientific-foundation.md`, `02-ontology-foundation.md`

## 1. Problem statement

Aging biology knowledge is fragmented across 100k+ papers, HAGR/GenAge/DrugAge/CellAge,
Open Genes (2,402 genes), Open Targets, trial registries, and patents. Researchers asking
"which compounds inhibit senescence with human evidence?" must manually join 4–6 sources,
assess study types, and resolve synonyms (rapamycin=sirolimus). No system provides an
aging-specific, evidence-scored, machine-readable map. Result: slow hypothesis generation,
duplicated screens, low-trust AI answers without provenance.

## 2. Target users & personas

| Persona | JTBD | Willingness to pay signal |
|---|---|---|
| **P1 Lab PI / Postdoc (primary)** | Triage literature, find repurposing candidates with citations in <30s | Grant-funded seat; design-partner LOIs |
| **P2 Biotech/pharma scientist** | Target landscape: gene→hallmark→disease→trial→company | Team/Enterprise, API dependence |
| **P3 Bioinformatician / ontologist** | Query + export (JSON-LD/RDF/Cypher) into pipelines | API metered |
| **P4 VC/scout** | Map company→target→hallmark→trial momentum | Team seat |
| **P5 Clinician/biohacker (RUO-gated)** | Read evidence summaries, never advice | Low-tier, strict guardrails |

## 3. Core features (MVP, FR-IDs)

- **FR-01 Graph explorer:** Cytoscape.js, expand/collapse, filters (hallmark, organism, tissue, study_type, confidence≥slider), node detail (IDs, citations, quotes), hierarchy view. Acceptance: 6 hero queries render <3s on seed.
- **FR-02 Structured + semantic search:** keyword + faceted; NL→Cypher (template-based v1, LLM v2) with cited answer card. Hero NLs: (1) senescence inhibitors + human evidence; (2) genes linking mito↔inflammation; (3) mTOR compounds + senescence; (4) epigenetic-age biomarkers; (5) mouse-healthspan + human-trial interventions; (6) pathways linking proteostasis↔autophagy.
- **FR-03 Ingestion v0:** PubMed esearch→efetch (Biopython, 3/10 rps, tool+email) → strict-JSON extraction → normalize → `pending` queue. Adapters: GenAge/DrugAge/OpenGenes import scripts (attributed).
- **FR-04 Curation queue:** approve/reject/note/merge/flag/manual-add, audit-logged, role-gated (curator+).
- **FR-05 API:** `/entities /relations /search /export /admin/* /auth /apikeys`, OpenAPI, pagination, ETags where cheap, OpenAPI key auth + JWT.
- **FR-06 SaaS:** JWT+RBAC (admin/curator/viewer), workspaces (`tenant_id` on private triples), saved searches/graphs, API keys (sha256), rate limits, metering, audit log, Stripe stub, RUO banners.
- **FR-07 Exports:** JSON/CSV/JSON-LD/GraphML/Cypher (+ RDF-Turtle via Neosemantics mapping).
- **FR-08 Validation:** API-level SHACL-equivalent (evidence mandatory; conf≥0.8 needs 2 PMIDs or human+curator; drug→gene directional; no human EXTENDS_LIFESPAN_IN).

## 4. Non-goals (v1)

No dosing/diagnosis/treatment recommender; no PHI/EHR; no auto-publish of LLM triples;
no FDA "aging indication" claims; no EHR SSO; no multi-region HA.

## 5. Scientific constraints

Zero-hallucination policy (§README): every edge has IDs, type, evidence source, quote/summary,
confidence 0–1, citation URL/ID, species/context, study_type. Uncertain → HYPOTHESIS/
LOW_CONFIDENCE/REQUIRES_VALIDATION. Human lifespan-extension claims forbidden (use TESTED_IN/
ASSOCIATED_WITH). Directionality mandatory drug→gene.

## 6. Compliance constraints

RUO-only banners (landing, explorer, API docs, exports); no medical-advice endpoints
(blocklist: dose/diagnos*/treat-my/prompts requesting personal advice → refusal + RUO text);
no PHI ingestion (upload scanner rejects clinical-note patterns; Phase 7 test); GDPR: export/
delete workspace, retention policy template in `docs/legal/`; audit log immutable (append-only).

## 7. MVP definition of done

12 Hallmarks + ≥60 entities + ≥120 approved edges (100% with PMID+species+study_type);
p95 API <400ms on seed; explorer answers 6 heroes <30s user-time; backend coverage ≥80% on
services; CI green (lint/test/sast); compose up documented; backup/restore tested.

## 8. V2 roadmap (6–12 mo)

10k curated edges; ClinicalTrials.gov + patent adapters; GraphRAG cited answers; SSO/VPC/Aura;
private-PDF ingestion; webhooks; OWL reasoning; BioCypher schema share; OBO crosswalks;
MCP server; usage-based billing.

## 9. Monetization

Researcher $29/mo (1k calls), Team $199/mo (50k calls, workspaces), Enterprise custom
(SSO, VPC, SLA, audit export). Metering from day one (`api_usage` table). Design partners:
10 labs, 3 paid pilots/6mo. NRR via export/API lock-in.

## 10. Success metrics

Science: 100% edges with PMID+species+study_type; ≥60% high-conf with ≥2 sources; <5% curator
overturn/month. Product: hero TTA <30s; WAU curators ≥8; API p95 <400ms; export reuse ≥30%.
Commercial: 10 LOIs, 3 pilots, NRR ≥110% on Team.

## 11. Open risks → owner → mitigation

Bio-trust → Builder → curator gate + eval set (`backend/tests/test_extraction_eval.py`).
Scope creep → Builder → hallmark-bounded MVP, FR freeze without ADR. Neo4j ops → DevOps →
Aura path + dump/restore runbook. Regulatory → Builder → RUO + blocklist + legal templates.
