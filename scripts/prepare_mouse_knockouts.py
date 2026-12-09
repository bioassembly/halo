"""Prepare Open Targets 26.09 (CC0 1.0) mammalian mouse knockout phenotype slice for HALO's 1,060 genes.

Fetches curated IMPC/MGI mouse knockout phenotypes strictly separated from human evidence,
summarizing:
- total mouse knockout phenotypes and unique mouse models
- embryonic / prenatal / perinatal / preweaning lethality flag (crucial for inducible vs constitutive KO design)
- aging / lifespan phenotype flags (mortality/aging class, extended/decreased lifespan, premature aging)
- top aging-relevant organ system classes (cardiovascular, nervous, immune, metabolism, neoplasm)
- concise exemplar phenotypes for each gene

Writes: data/sources/mouse_knockouts.tsv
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
OUT_PATH = SOURCES / "mouse_knockouts.tsv"
GQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

QUERY = """
query($ensemblIds: [String!]!) {
  targets(ensemblIds: $ensemblIds) {
    id
    approvedSymbol
    mousePhenotypes {
      modelPhenotypeId
      modelPhenotypeLabel
      modelPhenotypeClasses { id label }
      biologicalModels { id }
    }
  }
}
"""

LETHALITY_KEYWORDS = (
    "embryonic lethality",
    "prenatal lethality",
    "perinatal lethality",
    "preweaning lethality",
    "lethality throughout fetal growth",
    "lethality at weaning",
)

EXTENDED_LIFE_KEYWORDS = (
    "increased life span",
    "extended life span",
    "prolonged life span",
    "increased longevity",
)

SHORT_OR_AGING_KEYWORDS = (
    "premature aging",
    "decreased life span",
    "shortened life span",
    "premature death",
    "early cellular replicative senescence",
    "accelerated aging",
    "kyphosis",
)

ORGAN_MAP = {
    "mortality/aging": "mortality_aging",
    "homeostasis/metabolism phenotype": "metabolism",
    "cardiovascular system phenotype": "cardiovascular",
    "nervous system phenotype": "nervous",
    "immune system phenotype": "immune",
    "neoplasm": "neoplasm",
    "growth/size/body region phenotype": "growth",
}


def gql_post(ensembl_ids: list[str]) -> list[dict]:
    payload = json.dumps({"query": QUERY, "variables": {"ensemblIds": ensembl_ids}}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                GQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "HALO-prepare-mouse-ko/1.0"},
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
    out_rows: list[dict] = []
    batch_size = 40
    for i in range(0, len(ens_ids), batch_size):
        targets = gql_post(ens_ids[i : i + batch_size])
        for t in targets:
            ens = t["id"]
            entrez, sym = halo_by_ens[ens]
            mps = t.get("mousePhenotypes") or []
            if not mps:
                continue

            model_ids: set[str] = set()
            organ_systems: set[str] = set()
            lethal_hits: list[str] = []
            extended_hits: list[str] = []
            aging_hits: list[str] = []
            all_labels: list[str] = []
            seen_labels: set[str] = set()

            for mp in mps:
                lbl = (mp.get("modelPhenotypeLabel") or "").strip()
                low = lbl.lower()
                if lbl and low not in seen_labels:
                    seen_labels.add(low)
                    all_labels.append(lbl)
                for bm in mp.get("biologicalModels") or []:
                    if bm.get("id"):
                        model_ids.add(bm["id"])
                for cls in mp.get("modelPhenotypeClasses") or []:
                    cname = (cls.get("label") or "").strip().lower()
                    if cname in ORGAN_MAP:
                        organ_systems.add(ORGAN_MAP[cname])
                if any(k in low for k in LETHALITY_KEYWORDS):
                    if lbl not in lethal_hits:
                        lethal_hits.append(lbl)
                if any(k in low for k in EXTENDED_LIFE_KEYWORDS):
                    if lbl not in extended_hits:
                        extended_hits.append(lbl)
                if any(k in low for k in SHORT_OR_AGING_KEYWORDS):
                    if lbl not in aging_hits:
                        aging_hits.append(lbl)

            # Prioritize the most informative aging/lethality exemplars first
            exemplars: list[str] = []
            for bucket in (extended_hits, aging_hits, lethal_hits, all_labels):
                for item in bucket:
                    if item not in exemplars:
                        exemplars.append(item)
                    if len(exemplars) >= 6:
                        break
                if len(exemplars) >= 6:
                    break

            out_rows.append({
                "entrez": entrez,
                "symbol": sym,
                "ensembl_id": ens,
                "phenotype_count": len(all_labels),
                "model_count": len(model_ids),
                "has_mortality_aging": "YES" if "mortality_aging" in organ_systems else "NO",
                "developmental_lethal": "YES" if lethal_hits else "NO",
                "lifespan_extended": "YES" if extended_hits else "NO",
                "premature_aging_or_short_life": "YES" if aging_hits else "NO",
                "organ_systems": "|".join(sorted(organ_systems)),
                "aging_lifespan_phenotypes": "|".join((extended_hits + aging_hits)[:6]),
                "lethality_phenotypes": "|".join(lethal_hits[:4]),
                "top_phenotypes": "|".join(exemplars[:6]),
            })

    out_rows.sort(key=lambda r: (r["symbol"], int(r["entrez"])))
    fields = [
        "entrez", "symbol", "ensembl_id", "phenotype_count", "model_count",
        "has_mortality_aging", "developmental_lethal", "lifespan_extended",
        "premature_aging_or_short_life", "organ_systems",
        "aging_lifespan_phenotypes", "lethality_phenotypes", "top_phenotypes",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    n_mort = sum(1 for r in out_rows if r["has_mortality_aging"] == "YES")
    n_leth = sum(1 for r in out_rows if r["developmental_lethal"] == "YES")
    n_ext = sum(1 for r in out_rows if r["lifespan_extended"] == "YES")
    n_short = sum(1 for r in out_rows if r["premature_aging_or_short_life"] == "YES")
    n_viable = sum(1 for r in out_rows if r["developmental_lethal"] == "NO")
    print(f"Wrote {len(out_rows)} mouse knockout rows to {OUT_PATH}")
    print(f"SHA256: {sha}")
    print(f"mortality/aging: {n_mort}, developmental_lethal: {n_leth}, viable KO: {n_viable}, lifespan_extended: {n_ext}, premature_aging/short_life: {n_short}")
    print("Extended lifespan KO genes:", [r["symbol"] for r in out_rows if r["lifespan_extended"] == "YES"][:20])
    print("Premature aging/short life viable KOs:", [r["symbol"] for r in out_rows if r["premature_aging_or_short_life"] == "YES" and r["developmental_lethal"] == "NO"][:20])


if __name__ == "__main__":
    main()
