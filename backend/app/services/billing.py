"""Legacy tier information retained for callers of the prototype billing endpoint."""
TIERS = {"researcher": {"price": 29, "quota": 1_000},
         "team": {"price": 199, "quota": 50_000},
         "enterprise": {"price": None, "quota": None}}

def checkout_url(tier: str) -> dict:
    if tier not in TIERS:
        raise ValueError("unknown tier")
    return {"tier": tier, "checkout": "unavailable in local HALO", "price": TIERS[tier]["price"]}
