"""Zero-dependency Python client and CLI for HALO (Human Aging & Longevity Ontology)."""
from __future__ import annotations

from pathlib import Path

from .client import DEFAULT_REMOTE_BASE, HaloClient

_VERSION_FILE = Path(__file__).resolve().parent.parent / "VERSION"
__version__ = _VERSION_FILE.read_text(encoding="utf-8").strip() if _VERSION_FILE.is_file() else "0.9.1"

__all__ = ["DEFAULT_REMOTE_BASE", "HaloClient", "__version__"]
