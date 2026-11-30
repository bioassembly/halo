"""Auth primitives: bcrypt passwords, JWT, API-key hashing (Phase 5)."""
import hashlib
import secrets
from datetime import datetime, timedelta, timezone

from jose import jwt
from passlib.context import CryptContext

from backend.app.core.config import settings

pwd_ctx = CryptContext(schemes=["pbkdf2_sha256"], deprecated="auto")

def hash_password(pw: str) -> str:
    return pwd_ctx.hash(pw)

def verify_password(pw: str, h: str) -> bool:
    return pwd_ctx.verify(pw, h)

def make_token(sub: str, role: str = "viewer") -> str:
    exp = datetime.now(timezone.utc) + timedelta(minutes=settings.api_jwt_exp_min)
    return jwt.encode({"sub": sub, "role": role, "exp": exp},
                      settings.api_jwt_secret, algorithm="HS256")

def decode_token(tok: str) -> dict:
    return jwt.decode(tok, settings.api_jwt_secret, algorithms=["HS256"])

def new_api_key() -> tuple[str, str, str]:
    """Return (display_key, sha256_hash, prefix). Only hash is stored."""
    raw = "halo_" + secrets.token_urlsafe(32)
    return raw, hashlib.sha256(raw.encode()).hexdigest(), raw[:12]
