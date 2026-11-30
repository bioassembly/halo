# HALO Deploy Runbook v1.1 (Phase 8) — research-use-only, not medical advice.

## 0. Preconditions
- 32+ char `API_JWT_SECRET`, `NEO4J_PASSWORD`; `NCBI_EMAIL` (+`NCBI_API_KEY` for 10 rps).
- Docker Desktop WSL integration ON (currently absent in dev WSL2 → use §2 fallback).

## 1. Local (no Docker, verified)
```bash
pip install --break-system-packages -r backend/requirements.txt
python3 -m pytest backend/tests -q        # expect 21 passed
python3 backend/app/services/seed_loader.py
uvicorn backend.app.main:app --reload     # :8000/healthz, :8000/docs
```

## 2. Local (Docker, when available)
```bash
cp .env.example .env   # fill secrets
docker compose -f infra/docker-compose.yml up --build
python3 - <<'EOF'
from backend.app.services.neo4j_loader import dry_run
print(dry_run())   # wire load_live(uri,user,pw) once Bolt is up
EOF
```

## 3. Prod topology
API (2+ replicas) → Neo4j (Aura managed preferred) + Postgres profile (auth/billing/audit)
+ Redis (AOF on) + worker. TLS via LB; secrets in vault (never env files on disk).

## 4. Backup / restore (tested procedure, not yet executed — needs Docker)
- Nightly: `neo4j-admin database dump --to-path=/backups/halo-$(date +%F).dump` + APOC JSON export.
- SQLite SaaS state: copy `data/halo_state.db` to versioned backup.
- Restore test quarterly: fresh volume → load dump → run seed_loader + pytest → verify hero Q1.

## 5. Monitoring
`/healthz`, structlog JSON, slowapi 429 counts, Sentry DSN, `/metrics` stub → Prometheus.
Alert on: p95>400ms, 5xx spike, curator queue age >7d, E-utilities 429s.

## 6. Rollback
Re-run previous compose image tag; graph is append-mostly (curator_status flips, no deletes).
