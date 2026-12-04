"""HALO normalizer v0 (Phase 4) — synonym + canonical-ID resolution."""
from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path

_SYN_PATH = Path(__file__).resolve().parents[3] / "data" / "seed" / "synonyms.json"

@lru_cache(maxsize=1)
def _load_synonyms() -> list[dict]:
    try:
        return json.loads(_SYN_PATH.read_text()).get("synonyms", [])
    except FileNotFoundError:
        return []

def normalize_label(label: str) -> str:
    return re.sub(r"\s+", " ", label.strip().lower())

def resolve_entity(label: str, etype: str) -> dict:
    """Return {canonical, ids, needs_review}. Exact synonym match first, else canonical-ID lookup stub."""
    norm = normalize_label(label)
    for cluster in _load_synonyms():
        variants = [normalize_label(v) for v in [cluster["canonical"], *cluster.get("variants", [])]]
        if norm in variants and cluster.get("type", "").lower() == etype.lower():
            ids = {k: v for k, v in cluster.items() if k.startswith("canonical_")}
            return {"canonical": cluster["canonical"], "ids": ids, "needs_review": False}
    return {"canonical": label.strip(), "ids": {}, "needs_review": True}


def entity_aliases(label: str, etype: str) -> list[str]:
    for entry in _load_synonyms():
        if entry["canonical"] == label and entry.get("type") == etype:
            return entry.get("variants", [])
    return []


def add_entity_aliases(entities):
    for entity in entities.values():
        aliases = entity_aliases(entity["label"], entity["type"])
        if aliases:
            entity["aliases"] = sorted(set(entity.get("aliases", [])) | set(aliases))
