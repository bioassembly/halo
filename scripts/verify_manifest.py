"""Verify SHA-256 checksums, row counts, and open-license metadata for all pinned HALO sources.

Zero external network calls. Reads `data/sources/manifest.json`, hashes every bundled
source file, validates exact CSV/TSV row counts, and confirms every dataset declares an
approved open license (CC0, CC BY, MIT, BSD, or Public Domain).

Usage:
    python3 scripts/verify_manifest.py
"""
from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
MANIFEST_PATH = SOURCES / "manifest.json"

ALLOWED_LICENSE_PREFIXES = (
    "CC0",
    "CC BY 3.0",
    "CC BY 4.0",
    "MIT",
    "BSD",
    "Public Domain",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def count_rows(path: Path, key: str) -> int:
    if path.suffix == ".tsv":
        delim = "\t"
    elif key == "cellage_signatures":
        delim = ";"
    else:
        delim = ","
    with path.open(encoding="utf-8", newline="") as fh:
        return sum(1 for _ in csv.DictReader(fh, delimiter=delim))


def main() -> int:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    errors: list[str] = []
    print(f"Verifying {len(manifest)} pinned sources in {MANIFEST_PATH}...")
    for key, meta in manifest.items():
        fname = meta.get("file")
        if not fname:
            errors.append(f"{key}: missing 'file'")
            continue
        path = SOURCES / fname
        if not path.is_file():
            errors.append(f"{key}: missing file {path}")
            continue

        actual_sha = sha256_file(path)
        expected_sha = meta.get("sha256")
        if actual_sha != expected_sha:
            errors.append(f"{key}: SHA-256 mismatch (expected {expected_sha}, got {actual_sha})")

        expected_rows = meta.get("rows")
        actual_rows = count_rows(path, key)
        if expected_rows is not None and actual_rows != expected_rows:
            errors.append(f"{key}: row count mismatch (expected {expected_rows}, got {actual_rows})")

        lic = str(meta.get("license") or "")
        if not any(lic.startswith(prefix) for prefix in ALLOWED_LICENSE_PREFIXES):
            errors.append(f"{key}: unverified or missing open license ({lic!r})")

        if not meta.get("citation") or not meta.get("url"):
            errors.append(f"{key}: missing citation or source URL")

        print(f"  OK  {key:24s} rows={actual_rows:6d}  license={lic:34s} sha256={actual_sha[:12]}")

    if errors:
        print("\nFAILED manifest verification:", file=sys.stderr)
        for err in errors:
            print("  -", err, file=sys.stderr)
        return 1

    print(f"\nAll {len(manifest)} pinned HALO sources passed SHA-256, row-count and open-license checks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
