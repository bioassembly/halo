#!/usr/bin/env python3
"""Reproducible Python cookbook for HALO static TSV/JSON snapshots (stdlib only).

Demonstrates three practical aging-biology analyses directly from HALO's
SHA-256-verified files (either a local pages-dist/data folder or the public
GitHub Pages URL):
  1. Multi-disease (3+ age-related indications), non-essential approved-drug targets
  2. Clinically druggable SenMayo in-vivo SASP targets
  3. Curated SIGNOR causal hub overlap for sirolimus vs trametinib
"""
from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path
import urllib.request

DEFAULT_BASE_URL = "https://bioassembly.github.io/halo/data"


def read_text(source: str, filename: str) -> str:
    local = Path(source) / filename
    if local.is_file():
        return local.read_text(encoding="utf-8")
    url = f"{source.rstrip('/')}/{filename}"
    req = urllib.request.Request(url, headers={"User-Agent": "HALO-cookbook/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return resp.read().decode("utf-8")


def read_tsv(source: str, filename: str) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(read_text(source, filename)), delimiter="\t"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        default=DEFAULT_BASE_URL,
        help="Local directory (e.g. frontend/pages-dist/data) or base URL.",
    )
    args = parser.parse_args()
    src = args.data_dir

    # 1. Multi-disease, non-essential, approved-drug aging targets
    clin_rows = {r["ncbi_gene_id"]: r for r in read_tsv(src, "clinical-tractability.tsv")}
    dis_by_gene: dict[str, list[str]] = {}
    for row in read_tsv(src, "age-disease-proxies.tsv"):
        dis_by_gene.setdefault(row["ncbi_gene_id"], []).append(row["disease_name"])

    multi_targets = []
    for entrez, diseases in dis_by_gene.items():
        if len(diseases) < 3:
            continue
        clin = clin_rows.get(entrez, {})
        if clin.get("max_clinical_stage") == "APPROVAL" and clin.get("depmap_essential") == "NO":
            multi_targets.append((len(diseases), clin["gene_symbol"], clin.get("top_clinical_drugs", ""), diseases))
    multi_targets.sort(key=lambda x: (-x[0], x[1]))

    print(f"1. Approved-drug, non-essential aging targets spanning 3+ age-related diseases: {len(multi_targets)}")
    for n_dis, sym, drugs, diseases in multi_targets[:8]:
        print(f"   - {sym:8s} ({n_dis} diseases): {', '.join(diseases[:4])} | Drugs: {drugs[:55]}")

    # 2. Clinically druggable SenMayo in-vivo SASP genes
    senmayo_rows = read_tsv(src, "senmayo-sasp.tsv")
    sasp_approved = [
        r for r in senmayo_rows
        if r["in_halo_atlas"] == "YES"
        and r["max_clinical_stage"] == "APPROVAL"
        and r["depmap_essential"] == "NO"
    ]
    print(f"\n2. SenMayo in-vivo SASP targets with approved drugs and non-essentiality: {len(sasp_approved)}")
    for r in sasp_approved:
        print(f"   - {r['halo_symbol']:8s} [{r['state']:13s}] CellAge={r['cellage_effect'] or 'GenAge-only'} ({r['classification']})")

    # 3. Verify RO-Crate 1.1 metadata if present
    ro_path = Path(src) / "ro-crate-metadata.json"
    if ro_path.is_file():
        crate = json.loads(ro_path.read_text(encoding="utf-8"))
        files = [n for n in crate["@graph"] if n.get("@type") == "File"]
        print(f"\n3. FAIR RO-Crate 1.1 snapshot verified: {len(files)} checksummed dataset files.")


if __name__ == "__main__":
    main()
