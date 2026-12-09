"""Prepare Open Targets 26.09 / GTEx (CC0 1.0) human baseline organ expression slice for HALO's 1,060 genes.

Fetches GTEx median TPM and tissue specificity scores across 51 human tissues via Open Targets 26.09
and aggregates them cleanly into 10 canonical aging organ systems:
brain, heart, vascular, lung, liver, kidney, muscle, adipose, immune, skin.

Writes: data/sources/tissue_expression.tsv
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
import json
from statistics import median
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OT_FILE = SOURCES / "opentargets_targets.tsv"
OUT_PATH = SOURCES / "tissue_expression.tsv"
GQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

QUERY = """
query($ensemblIds: [String!]!) {
  targets(ensemblIds: $ensemblIds) {
    id
    approvedSymbol
    baselineExpression(page: {size: 2000, index: 0}) {
      rows {
        datasourceId
        median
        specificity_score
        tissueBiosampleParent { biosampleName }
      }
    }
  }
}
"""

ORGANS = (
    "brain",
    "heart",
    "vascular",
    "lung",
    "liver",
    "kidney",
    "muscle",
    "adipose",
    "immune",
    "skin",
)

PARENT_TO_ORGAN = {
    "brain": "brain",
    "spinal cord": "brain",
    "heart": "heart",
    "blood vessel": "vascular",
    "lung": "lung",
    "liver": "liver",
    "kidney": "kidney",
    "muscle tissue": "muscle",
    "adipose tissue": "adipose",
    "blood": "immune",
    "spleen": "immune",
    "skin of body": "skin",
}


def gql_post(ensembl_ids: list[str]) -> list[dict]:
    payload = json.dumps({"query": QUERY, "variables": {"ensemblIds": ensembl_ids}}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                GQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "HALO-prepare-tissue/1.0"},
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if "errors" in data:
                raise RuntimeError(str(data["errors"]))
            return data["data"]["targets"]
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError("Unreachable")


def main() -> None:
    halo_by_ens: dict[str, tuple[str, str]] = {}
    with OT_FILE.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ens = row["ensembl_id"].strip()
            if ens:
                halo_by_ens[ens] = (row["entrez"].strip(), row["symbol"].strip())

    ens_ids = sorted(halo_by_ens)
    batches = [ens_ids[i : i + 6] for i in range(0, len(ens_ids), 6)]
    out_rows: list[dict] = []

    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(gql_post, batch) for batch in batches]
        for fut in as_completed(futs):
            for t in fut.result():
                ens = t["id"]
                entrez, sym = halo_by_ens[ens]
                rows = ((t.get("baselineExpression") or {}).get("rows")) or []
                gtex_rows = [r for r in rows if r.get("datasourceId") == "gtex" and r.get("median") is not None]
                if not gtex_rows:
                    continue

                organ_tpm: dict[str, float] = {org: 0.0 for org in ORGANS}
                organ_spec: dict[str, float] = {org: 0.0 for org in ORGANS}
                for r in gtex_rows:
                    parent = ((r.get("tissueBiosampleParent") or {}).get("biosampleName") or "").strip().lower()
                    org = PARENT_TO_ORGAN.get(parent)
                    if not org:
                        continue
                    tpm = float(r["median"])
                    spec = float(r["specificity_score"] or 0.0)
                    if tpm > organ_tpm[org]:
                        organ_tpm[org] = tpm
                    if spec > organ_spec[org]:
                        organ_spec[org] = spec

                vals = [organ_tpm[o] for o in ORGANS]
                med_val = median(vals)
                expressed = sum(1 for v in vals if v >= 1.0)
                top_org = max(ORGANS, key=lambda o: (organ_tpm[o], organ_spec[o]))
                top_tpm = organ_tpm[top_org]

                if expressed == 0:
                    breadth = "low_baseline"
                elif expressed <= 3:
                    breadth = "organ_specific"
                elif expressed <= 7:
                    breadth = "selective"
                else:
                    breadth = "ubiquitous"

                enriched = [
                    org for org in sorted(ORGANS, key=lambda o: (-organ_tpm[o], o))
                    if organ_tpm[org] >= 2.0 and (
                        organ_spec[org] >= 0.35
                        or (med_val > 0 and organ_tpm[org] >= 3.0 * med_val)
                        or (med_val == 0 and organ_tpm[org] >= 5.0)
                    )
                ][:4]

                rec = {
                    "entrez": entrez,
                    "symbol": sym,
                    "ensembl_id": ens,
                    "breadth": breadth,
                    "expressed_organs": expressed,
                    "top_organ": top_org if top_tpm >= 0.5 else "",
                    "top_organ_tpm": f"{top_tpm:.2f}",
                    "enriched_organs": "|".join(enriched),
                }
                for org in ORGANS:
                    rec[f"{org}_tpm"] = f"{organ_tpm[org]:.2f}"
                out_rows.append(rec)

    out_rows.sort(key=lambda r: (r["symbol"], int(r["entrez"])))
    fields = [
        "entrez", "symbol", "ensembl_id", "breadth", "expressed_organs",
        "top_organ", "top_organ_tpm", "enriched_organs",
        *(f"{org}_tpm" for org in ORGANS),
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    by_breadth = {b: sum(1 for r in out_rows if r["breadth"] == b) for b in ("organ_specific", "selective", "ubiquitous", "low_baseline")}
    print(f"Wrote {len(out_rows)} GTEx organ expression rows to {OUT_PATH}")
    print(f"SHA256: {sha}")
    print("Breadth:", by_breadth)
    for g in ("KL", "IL6", "MTOR", "TERT", "APOE", "TP53"):
        row = next((r for r in out_rows if r["symbol"] == g), None)
        if row:
            print(f"  {g}: breadth={row['breadth']} top={row['top_organ']}({row['top_organ_tpm']}) enriched={row['enriched_organs']}")


if __name__ == "__main__":
    main()
