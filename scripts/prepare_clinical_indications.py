"""Prepare Open Targets 26.09 (CC0 1.0) clinical trial therapeutic-area slice for HALO's clinical targets.

Separates human clinical drugs targeting HALO aging genes into non-oncology indications
(cardiovascular, immune, metabolic/endocrine, CNS, musculoskeletal, respiratory, renal, visual)
versus oncology-only trials so geroscience researchers can distinguish chronic-use repurposing
candidates from cytotoxic cancer-only targets.

Writes: data/sources/clinical_indications.tsv
"""
from __future__ import annotations

import csv
import hashlib
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OT_FILE = SOURCES / "opentargets_targets.tsv"
OUT_PATH = SOURCES / "clinical_indications.tsv"
GQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

QUERY = """
query($ensemblIds: [String!]!) {
  targets(ensemblIds: $ensemblIds) {
    id
    approvedSymbol
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug { id name drugType }
        diseases {
          disease {
            id
            name
            therapeuticAreas { id name }
          }
        }
      }
    }
  }
}
"""

STAGE_RANK = {
    "APPROVAL": 6,
    "PHASE_4": 5,
    "PHASE_3": 4,
    "PHASE_2_3": 3,
    "PHASE_2": 3,
    "PHASE_1_2": 2,
    "PHASE_1": 1,
    "EARLY_PHASE_1": 1,
}

NON_ONC_THERAPEUTIC_AREAS = {
    "cardiovascular disorder": "cardiovascular",
    "immune system disorder": "immune",
    "endocrine system disorder": "endocrine_metabolic",
    "nutritional or metabolic disease": "endocrine_metabolic",
    "nervous system disease": "neurological",
    "musculoskeletal or connective tissue disease": "musculoskeletal",
    "respiratory or thoracic disease": "respiratory",
    "urinary system disease": "renal",
    "disorder of visual system": "visual",
    "gastrointestinal disease": "gastrointestinal",
    "integumentary system disease": "dermatologic",
}

CANCER_AREA = "cancer or benign tumor"


def gql_post(ensembl_ids: list[str]) -> list[dict]:
    payload = json.dumps({"query": QUERY, "variables": {"ensemblIds": ensembl_ids}}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                GQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "HALO-prepare-clinical-ind/1.0"},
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
    halo_clin: dict[str, tuple[str, str]] = {}
    with OT_FILE.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ens = row["ensembl_id"].strip()
            if ens and int(row["clinical_drug_count"] or 0) > 0:
                halo_clin[ens] = (row["entrez"].strip(), row["symbol"].strip())

    ens_ids = sorted(halo_clin)
    out_rows: list[dict] = []
    batch_size = 35
    for i in range(0, len(ens_ids), batch_size):
        targets = gql_post(ens_ids[i : i + batch_size])
        for t in targets:
            ens = t["id"]
            entrez, sym = halo_clin[ens]
            rows = ((t.get("drugAndClinicalCandidates") or {}).get("rows")) or []
            if not rows:
                continue

            non_onc_drugs: list[tuple[int, str, str]] = []
            onc_only_drugs: list[tuple[int, str, str]] = []
            non_onc_areas: set[str] = set()
            non_onc_max_stage = ""
            non_onc_max_rank = 0

            for r in rows:
                stage = (r.get("maxClinicalStage") or "").strip()
                rank = STAGE_RANK.get(stage, 0)
                if rank == 0:
                    continue
                dobj = r.get("drug") or {}
                dname = (dobj.get("name") or "").strip()
                if not dname:
                    continue

                drug_has_non_onc = False
                drug_has_cancer = False
                for dwrap in r.get("diseases") or []:
                    dis = dwrap.get("disease") or {}
                    tas = [(ta.get("name") or "").strip().lower() for ta in (dis.get("therapeuticAreas") or [])]
                    if CANCER_AREA in tas:
                        drug_has_cancer = True
                    # A disease belongs to non-oncology if it is NOT tagged as cancer/benign tumor
                    # and maps to a non-oncology systemic therapeutic area.
                    if CANCER_AREA not in tas:
                        mapped = [NON_ONC_THERAPEUTIC_AREAS[ta] for ta in tas if ta in NON_ONC_THERAPEUTIC_AREAS]
                        if mapped:
                            drug_has_non_onc = True
                            non_onc_areas.update(mapped)

                if drug_has_non_onc:
                    non_onc_drugs.append((rank, dname, stage))
                    if rank > non_onc_max_rank:
                        non_onc_max_rank = rank
                        non_onc_max_stage = stage
                elif drug_has_cancer:
                    onc_only_drugs.append((rank, dname, stage))

            non_onc_drugs.sort(key=lambda x: (-x[0], x[1]))
            onc_only_drugs.sort(key=lambda x: (-x[0], x[1]))

            if non_onc_max_stage in ("APPROVAL", "PHASE_4"):
                scope = "non_oncology_approved"
            elif non_onc_drugs:
                scope = "non_oncology_clinical"
            elif onc_only_drugs:
                scope = "oncology_only"
            else:
                scope = "unspecified"

            out_rows.append({
                "entrez": entrez,
                "symbol": sym,
                "ensembl_id": ens,
                "indication_scope": scope,
                "non_oncology_max_stage": non_onc_max_stage,
                "non_oncology_drug_count": len(non_onc_drugs),
                "oncology_only_drug_count": len(onc_only_drugs),
                "non_oncology_areas": "|".join(sorted(non_onc_areas)),
                "top_non_oncology_drugs": "|".join(f"{n}({s})" for _, n, s in non_onc_drugs[:5]),
                "top_oncology_only_drugs": "|".join(f"{n}({s})" for _, n, s in onc_only_drugs[:4]),
            })

    out_rows.sort(key=lambda r: (r["symbol"], int(r["entrez"])))
    fields = [
        "entrez", "symbol", "ensembl_id", "indication_scope",
        "non_oncology_max_stage", "non_oncology_drug_count", "oncology_only_drug_count",
        "non_oncology_areas", "top_non_oncology_drugs", "top_oncology_only_drugs",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    counts = {s: sum(1 for r in out_rows if r["indication_scope"] == s)
              for s in ("non_oncology_approved", "non_oncology_clinical", "oncology_only", "unspecified")}
    print(f"Wrote {len(out_rows)} clinical indication rows to {OUT_PATH}")
    print(f"SHA256: {sha}")
    print("Scopes:", counts)
    for g in ("IL6", "MTOR", "BCL2", "CDK4", "IGF1R", "TNF", "TERT"):
        row = next((r for r in out_rows if r["symbol"] == g), None)
        if row:
            print(f"  {g}: scope={row['indication_scope']} non_onc={row['non_oncology_drug_count']} onc_only={row['oncology_only_drug_count']} areas={row['non_oncology_areas']} top={row['top_non_oncology_drugs'][:60]}")


if __name__ == "__main__":
    main()
