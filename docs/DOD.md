# HALO MVP Definition-of-Done Tracker

> Historical prototype record. Current behavior, coverage and verification are documented in the [local project guide](../README.md).

Source of truth for exit criteria (`docs/04-mvp-roadmap.md`, PRD §7).
Counts verified by `backend/tests/test_seed_provenance.py` + `test_phase9.py`.
Last updated: 2026-09-12 (UTC).

## Graph scale

| Metric | Have | Target | Status |
|---|---|---|---|
| Hallmark nodes | 12 | 12 | ✅ |
| Seed triples (round 1 + 2) | 20 | ≥120 approved edges | 🟡 pipeline ready, curator-driven |
| Entities | ~40 (seed-dependent) | ≥60 | 🟡 adapters staged |
| Edges with PMID + species + study_type | 100% (enforced by test) | 100% | ✅ |
| High-conf edges with ≥2 sources | schema-enforced (R3) | ≥60% | 🟡 |

Growth path (no fabrication): FR-03 adapters (`genage`, `drugage`, `opengenes`)
stage attributed `pending` triples → curators approve with primary PMIDs →
counts grow. Drop exports in `data/inbox/`, run `POST /ingest/adapters`.

## Capability checklist

- [x] 12 Hallmark nodes + seed triples, all with PMID + species + study_type
- [x] FastAPI: entities / relations / search / export / admin / auth / apikeys / ingest / saved
- [x] FR-08 write-path validation (R1–R6) on propose / review / worker / adapters
- [x] Extraction eval set (`test_extraction_eval.py`)
- [x] Astro web: landing, dashboard, explorer+filters, entity page, search, export, admin queue, RUO banners
- [x] Query cache (SWR-lite) + saved graphs/searches + workspace scoping
- [x] JWT + RBAC, API-key hashing, quotas, audit log, Stripe stub, RUO refusal
- [x] Exports: JSON / CSV / JSON-LD / GraphML / Cypher / Turtle (public graph only)
- [x] Compose + CI (pytest + Astro build + fetch smoke); browser smoke local
- [ ] ≥120 approved edges (curator-driven; adapters unblock)
- [ ] Neo4j prod-path proof (needs Docker daemon; loader + constraints ready)
- [ ] Backup/restore drill (runbook in `docs/DEPLOY.md`)
