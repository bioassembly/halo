# HALO Hardening Record v1.0 (Phase 7) — 2026-09-09

> Historical prototype record. Current behavior, coverage and verification are documented in the [local project guide](../README.md).

## Tests: 21 passed (pytest backend/tests)
15 API/ontology + 6 hardening (PHI, Neo4j dry-run, billing, worker, persistence, tiers).

## Lint: ruff clean (was 41 → 0)
Fixed: import sort, unused imports, re.I→IGNORECASE, open() context manager,
dict() literal, ValueError-specific asserts. Intentional broad-excepts kept with noqa:
auth fallback (routers._role), offline mock fallbacks (pubmed×2), fresh-boot state (store.seed).

## SAST: pass (tier_a, 4 core files, 0 findings ≥medium)
Full-dir scan returns coverage error (engine needs explicit files); re-ran with
routers/security/store/main → pass.

## Secrets: 6 findings, all triaged false-positives
- .env.example + compose: placeholder var names, no values.
- frontend admin stub + repo-graph: demo `curator-pass` local stub + param name `password`.
Action: no rotation needed; prod uses vault. Demo creds documented local-only.

## Added this phase
SQLite persistence (users/keys/audit/usage), slowapi limits + security headers + CORS
allowlist, billing stub w/ tiers, worker pipeline (sync-fallback, mock extractor 0.4 pending),
Neo4j loader dry-run, PHI scanner, MCP contract stub.
