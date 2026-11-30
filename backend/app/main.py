"""HALO FastAPI entrypoint v2 (Phases 5-7: +security headers, rate limits, billing)."""
from fastapi import FastAPI, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse

from backend.app.api.routers import (
    admin_rt,
    auth_rt,
    entities_rt,
    export_rt,
    ingest_rt,
    keys_rt,
    relations_rt,
    saved_rt,
    search_rt,
)
from backend.app.services.billing import checkout_url

app = FastAPI(title="HALO API", version="1.1.0",
              description="Research-use-only aging ontology API. Not medical advice.")
app.add_middleware(CORSMiddleware, allow_origins=["http://localhost:3000", "http://localhost:4321", "http://localhost", "http://web"],
                   allow_origin_regex=r"http://(localhost|127\.0\.0\.1)(:\d+)?",
                   allow_methods=["GET", "POST"], allow_headers=["Authorization", "Content-Type"])
for rt in (entities_rt, relations_rt, search_rt, export_rt, admin_rt, auth_rt, keys_rt, ingest_rt, saved_rt):
    app.include_router(rt)

try:
    from slowapi import Limiter
    from slowapi.errors import RateLimitExceeded
    from slowapi.util import get_remote_address
    limiter = Limiter(key_func=get_remote_address, default_limits=["60/minute"])
    app.state.limiter = limiter
    app.add_exception_handler(RateLimitExceeded,
        lambda req, exc: JSONResponse({"detail": "rate limit exceeded"}, status_code=429))
except ImportError:  # slowapi optional in minimal envs
    limiter = None

@app.middleware("http")
async def security_headers(request: Request, call_next):
    resp = await call_next(request)
    resp.headers["X-Content-Type-Options"] = "nosniff"
    resp.headers["X-Frame-Options"] = "DENY"
    resp.headers["Content-Security-Policy"] = "default-src 'self'"
    return resp

@app.get("/healthz")
def healthz() -> dict:
    return {"status": "ok", "ruo": "research-use-only, not medical advice"}

@app.post("/api/v1/billing/checkout")
def billing_checkout(body: dict) -> dict:
    return checkout_url(body.get("tier", "team"))
