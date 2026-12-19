"""Serve the local HALO graph API and browser."""
from pathlib import Path

from fastapi import FastAPI, Request
from fastapi.staticfiles import StaticFiles
from fastapi.middleware.cors import CORSMiddleware

from backend.app.api.routers import (
    admin_rt,
    auth_rt,
    cascade_rt,
    compare_rt,
    crosstalk_rt,
    discovery_rt,
    dna_rt,
    drugs_rt,
    enrich_rt,
    entities_rt,
    export_rt,
    ingest_rt,
    keys_rt,
    organs_rt,
    relations_rt,
    saved_rt,
    search_rt,
    targets_rt,
)
from backend.app.services.billing import checkout_url
from backend.app.services.seed_loader import source_manifest

ROOT = Path(__file__).resolve().parents[2]

app = FastAPI(title="HALO API", version=(ROOT / "VERSION").read_text().strip(),
              description="Research-use-only aging ontology API. Not medical advice.")
app.add_middleware(CORSMiddleware, allow_origins=["http://localhost:3000", "http://localhost:4321", "http://localhost", "http://web"],
                   allow_origin_regex=r"http://(localhost|127\.0\.0\.1)(:\d+)?",
                   allow_methods=["GET", "POST", "DELETE"], allow_headers=["Authorization", "Content-Type"])
for rt in (entities_rt, relations_rt, search_rt, compare_rt, enrich_rt, targets_rt, cascade_rt, crosstalk_rt, organs_rt, drugs_rt, discovery_rt, dna_rt, export_rt, admin_rt, auth_rt, keys_rt, ingest_rt, saved_rt):
    app.include_router(rt)

@app.middleware("http")
async def security_headers(request: Request, call_next):
    resp = await call_next(request)
    resp.headers["X-Content-Type-Options"] = "nosniff"
    resp.headers["X-Frame-Options"] = "DENY"
    if request.url.path.startswith("/api/"):
        resp.headers["Content-Security-Policy"] = "default-src 'none'"
    return resp

@app.get("/api/v1/sources")
def sources():
    return source_manifest()


@app.get("/healthz")
def healthz() -> dict:
    return {"status": "ok", "ruo": "research-use-only, not medical advice"}

@app.post("/api/v1/billing/checkout", include_in_schema=False)
def billing_checkout(body: dict) -> dict:
    return checkout_url(body.get("tier", "team"))

# The local build serves the browser and API from one loopback address.
dist = ROOT / "frontend/dist"
if dist.is_dir():
    app.mount("/", StaticFiles(directory=dist, html=True), name="web")
