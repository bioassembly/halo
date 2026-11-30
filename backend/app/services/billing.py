"""Billing stub (Phase 8). Tier metering + Stripe adapter seam.

Tiers: researcher $29 (1k calls), team $199 (50k), enterprise custom.
No live charge without STRIPE_SECRET_KEY; stub returns checkout placeholder.
"""
TIERS = {"researcher": {"price": 29, "quota": 1_000},
         "team": {"price": 199, "quota": 50_000},
         "enterprise": {"price": None, "quota": None}}

def checkout_url(tier: str) -> dict:
    import os
    if tier not in TIERS:
        raise ValueError("unknown tier")
    if not os.getenv("STRIPE_SECRET_KEY"):
        return {"tier": tier, "checkout": "stub — set STRIPE_SECRET_KEY for live",
                "price": TIERS[tier]["price"]}
    return {"tier": tier, "checkout": "live-stripe-session (adapter wired in Phase 9)"}
