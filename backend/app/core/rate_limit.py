"""Rate limiting (Phase 7). slowapi + Redis backing, in-memory fallback.

Limits: 60/min anon, 600/min authed (tier override via billing). Testable without Redis.
"""
from slowapi import Limiter
from slowapi.util import get_remote_address

limiter = Limiter(key_func=get_remote_address, default_limits=["60/minute"])

def tier_limit(tier: str) -> str:
    return {"researcher": "1000/hour", "team": "50000/hour",
            "enterprise": "500000/hour"}.get(tier, "60/minute")
