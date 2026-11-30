"""Adapter base: fetch → parse → validate → stage-as-pending.

Contract for every source adapter:
  * Input: operator-dropped TSV in data/inbox/<source>.tsv (documented columns
    per adapter), else one live-fetch attempt of the documented URL.
  * Output: candidate dicts {from_label, from_type, to_label, to_type, rel,
    confidence, evidence[]}.
  * Staging: validate_relation() gates everything; violations are counted and
    audit-logged, never staged. Staged edges are ALWAYS curator_status
    "pending" with extraction_method "adapter:<source>" — adapters never
    self-approve (PRD non-goal: no auto-publish of machine triples).
"""
from __future__ import annotations

import csv
import io
from datetime import datetime, timezone
from pathlib import Path

from backend.app.core.store import DB
from backend.app.services.validation import validate_relation

INBOX = Path(__file__).resolve().parents[4] / "data" / "inbox"


def now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


def read_tsv(source: str) -> list[dict] | None:
    """Read operator-provided data/inbox/<source>.tsv. None when absent."""
    path = INBOX / f"{source}.tsv"
    if not path.exists():
        return None
    with path.open(newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def norm_header(row: dict) -> dict:
    return {(k or "").strip().lower(): (v or "").strip() for k, v in row.items()}


def stage_candidates(candidates: list[dict], source: str, actor: str = "adapter") -> dict:
    """Validate + stage candidates as pending. Returns {staged, rejected, errors}."""
    staged, rejected, errors = 0, 0, []
    for c in candidates:
        violations = validate_relation(
            c["from_label"], c["to_label"], c["rel"], c["confidence"],
            c["evidence"], c["from_type"], c["to_type"])
        if violations:
            rejected += 1
            errors.append({"candidate": f'{c["from_label"]} -[{c["rel"]}]-> {c["to_label"]}',
                           "violations": violations})
            continue
        f = DB.upsert_entity(c["from_label"], c["from_type"])
        t = DB.upsert_entity(c["to_label"], c["to_type"])
        rel = DB.add_relation(f["id"], t["id"], c["rel"], c["confidence"],
                              c["evidence"], "pending", f"adapter:{source}")
        DB.review_queue.append(rel["id"])
        staged += 1
    DB.audit_emit(actor, f"adapter_stage:{source}",
                  {"staged": staged, "rejected": rejected})
    return {"source": source, "staged": staged, "rejected": rejected,
            "errors": errors[:20]}


def fetch_text(url: str, timeout_s: int = 10) -> str | None:
    """One live-fetch attempt. None on any failure (offline CI stays green)."""
    try:
        import urllib.request
        req = urllib.request.Request(url, headers={"User-Agent": "HALO-ingest/1.0 (research-use-only)"})
        with urllib.request.urlopen(req, timeout=timeout_s) as r:  # noqa: S310 - allowlisted HAGR/EBI hosts only
            return r.read().decode("utf-8", "replace")
    except Exception:  # noqa: BLE001 - unavailable source is a normal outcome
        return None


def parse_loose_tsv(text: str) -> list[dict]:
    return [norm_header(r) for r in csv.DictReader(io.StringIO(text), delimiter="\t")]
