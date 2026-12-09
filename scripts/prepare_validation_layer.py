"""Prepare Open Targets 26.09 (CC0 1.0) translational safety and wet-lab validation slice for HALO's 1,060 genes.

Fetches gnomAD loss-of-function evolutionary constraint (LOEUF = lof.oeUpper),
high-quality selective wet-lab chemical probes (Chemical Probes Portal / SGC),
subcellular localization (UniProt + HPA secreted / membrane), human cancer-driver
status, tissue specificity score, and mouse ortholog sequence identity.

Writes: data/sources/opentargets_validation.tsv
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
OUT_PATH = SOURCES / "opentargets_validation.tsv"
GQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

QUERY = """
query($ensemblIds: [String!]!) {
  targets(ensemblIds: $ensemblIds) {
    id
    approvedSymbol
    geneticConstraint { constraintType oe oeUpper score }
    chemicalProbes { id isHighQuality mechanismOfAction drugId }
    subcellularLocations { location source }
    prioritisation { items { key value } }
  }
}
"""


def gql_post(ensembl_ids: list[str]) -> list[dict]:
    payload = json.dumps({"query": QUERY, "variables": {"ensemblIds": ensembl_ids}}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                GQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "HALO-prepare-validation/1.0"},
            )
            with urllib.request.urlopen(req, timeout=45) as resp:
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
    out_rows: list[dict] = []
    batch_size = 50
    for i in range(0, len(ens_ids), batch_size):
        targets = gql_post(ens_ids[i : i + batch_size])
        for t in targets:
            ens = t["id"]
            entrez, sym = halo_by_ens[ens]
            lof = next((g for g in (t.get("geneticConstraint") or []) if g.get("constraintType") == "lof"), None)
            loeuf = round(float(lof["oeUpper"]), 3) if (lof and lof.get("oeUpper") is not None) else None
            lof_oe = round(float(lof["oe"]), 3) if (lof and lof.get("oe") is not None) else None

            probes = [p for p in (t.get("chemicalProbes") or []) if p.get("isHighQuality")]
            probe_strs = []
            seen_probes = set()
            for p in probes:
                pid = (p.get("id") or "").strip()
                if not pid or pid.lower() in seen_probes:
                    continue
                seen_probes.add(pid.lower())
                moa = ",".join((p.get("mechanismOfAction") or [])[:1])
                probe_strs.append(f"{pid}({moa})" if moa else pid)

            prio = {item["key"]: item["value"] for item in ((t.get("prioritisation") or {}).get("items") or [])}
            is_secreted = prio.get("isSecreted") == "1"
            is_membrane = prio.get("isInMembrane") == "1"
            is_cancer_driver = prio.get("isCancerDriverGene") == "-1"
            tissue_spec = round(float(prio["tissueSpecificity"]), 3) if "tissueSpecificity" in prio else None
            mouse_id = round(float(prio["mouseOrthologMaxIdentityPercentage"]) * 100, 1) if (
                "mouseOrthologMaxIdentityPercentage" in prio and float(prio["mouseOrthologMaxIdentityPercentage"]) > 0
            ) else None

            # Clean top unique subcellular compartments (prefer HPA_main / UniProt concise names)
            locs = []
            seen_loc = set()
            for item in t.get("subcellularLocations") or []:
                loc = (item.get("location") or "").split(";")[0].strip()
                if not loc or loc.lower().startswith("predicted"):
                    continue
                if loc.lower() not in seen_loc:
                    seen_loc.add(loc.lower())
                    locs.append(loc)
                if len(locs) >= 4:
                    break

            out_rows.append({
                "entrez": entrez,
                "symbol": sym,
                "ensembl_id": ens,
                "gnomad_loeuf": f"{loeuf:.3f}" if loeuf is not None else "",
                "gnomad_lof_oe": f"{lof_oe:.3f}" if lof_oe is not None else "",
                "hq_probe_count": len(probe_strs),
                "hq_probes": "|".join(probe_strs[:5]),
                "is_secreted": "YES" if is_secreted else "NO",
                "is_membrane": "YES" if is_membrane else "NO",
                "is_cancer_driver": "YES" if is_cancer_driver else "NO",
                "tissue_specificity": f"{tissue_spec:.3f}" if tissue_spec is not None else "",
                "mouse_ortholog_pct": f"{mouse_id:.1f}" if mouse_id is not None else "",
                "subcellular_locations": "|".join(locs),
            })

    out_rows.sort(key=lambda r: r["symbol"])
    with OUT_PATH.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "entrez", "symbol", "ensembl_id", "gnomad_loeuf", "gnomad_lof_oe",
                "hq_probe_count", "hq_probes", "is_secreted", "is_membrane",
                "is_cancer_driver", "tissue_specificity", "mouse_ortholog_pct",
                "subcellular_locations",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(out_rows)

    sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    print(f"sha256={sha}")
    print(f"rows={len(out_rows)}")
    print("with_loeuf:", sum(1 for r in out_rows if r["gnomad_loeuf"]))
    print("loeuf_constrained (<0.35):", sum(1 for r in out_rows if r["gnomad_loeuf"] and float(r["gnomad_loeuf"]) < 0.35))
    print("with_hq_probes:", sum(1 for r in out_rows if int(r["hq_probe_count"]) > 0))
    print("secreted:", sum(1 for r in out_rows if r["is_secreted"] == "YES"))
    print("membrane:", sum(1 for r in out_rows if r["is_membrane"] == "YES"))
    print("cancer_drivers:", sum(1 for r in out_rows if r["is_cancer_driver"] == "YES"))


if __name__ == "__main__":
    main()
