"""Local graph queries have no usage cap. Keep the API quota response shape."""


def check_and_record(prefix: str, endpoint: str, tier: str = "researcher") -> dict:
    return {"allowed": True, "quota": None, "remaining": -1}
