"""HALO core config (Phase 5). Env-driven, safe defaults for local."""
from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    model_config = SettingsConfigDict(env_file=".env", extra="ignore")
    env: str = "dev"
    api_jwt_secret: str = "changeme-32chars-min-local-only"
    api_jwt_exp_min: int = 15
    neo4j_uri: str = "bolt://localhost:7687"
    neo4j_user: str = "neo4j"
    neo4j_password: str = "changeme-32chars-min"
    redis_url: str = "redis://localhost:6379/0"
    ncbi_email: str = "halo@example.org"
    ncbi_api_key: str = ""
    ncbi_tool: str = "halo-ingest"

settings = Settings()
RUO = "research-use-only, not medical advice"
