"""Quota enforcement (Phase 9). Tier quotas from billing; usage from persistence.

Anonymous: 60 calls/day per endpoint (generous local default; prod uses IP+Redis).
Keyed: quota by tier. Enforcement is best-effort when DB file absent.
"""
from __future__ import annotations

from backend.app.core import persistence as P
from backend.app.services.billing import TIERS

ANON_DAILY = 60

def _counts(prefix: str, endpoint: str) -> int:
    try:
        c = P.connect()
        row = c.execute("SELECT count FROM usage WHERE key_prefix=? AND endpoint=?",
                        (prefix, endpoint)).fetchone()
        c.close()
        return row[0] if row else 0
    except Exception:  # noqa: BLE001 - quota fail-open when state DB absent
        return 0

def check_and_record(prefix: str, endpoint: str, tier: str = "researcher") -> dict:
    """Return {allowed, remaining}. Records the call when allowed."""
    quota = (TIERS.get(tier, {}).get("quota") if prefix != "anon" else ANON_DAILY)
    used = _counts(prefix, endpoint)
    if quota is not None and used >= quota:
        return {"allowed": False, "remaining": 0, "quota": quota, "used": used}
    try:
        P.record_usage(prefix, endpoint)
    except Exception:  # noqa: BLE001,S110 - usage metering is best-effort
        pass
    return {"allowed": True, "remaining": (quota - used - 1) if quota else -1,
            "quota": quota, "used": used + 1}
