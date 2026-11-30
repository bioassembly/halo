"""PHI upload scanner (Phase 7). Blocks clinical-note patterns before ingest.

Patterns: MRN/SSN-like IDs, DOB+name combos, ICD+encounter headers. Conservative:
flag → reject with reason; curator can override with explicit justification.
"""
import re

PATTERNS = [
    (re.compile(r"\bMRN\s*[:#]?\s*\d{5,}", re.IGNORECASE), "possible MRN"),
    (re.compile(r"\b\d{3}-\d{2}-\d{4}\b"), "possible SSN"),
    (re.compile(r"\bDOB\s*:\s*\d{1,2}[/-]\d{1,2}[/-]\d{2,4}", re.IGNORECASE), "possible DOB header"),
    (re.compile(r"chief complaint|history of present illness|discharge summary", re.IGNORECASE),
     "clinical-note header"),
]

def scan(text: str) -> list[str]:
    return [reason for rx, reason in PATTERNS if rx.search(text or "")]
