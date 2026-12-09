"""Prepare Open Targets Platform 26.09 (CC0 1.0) age-related disease proxy slice for HALO's 1,060 genes.

Queries Open Targets GraphQL API across 12 canonical human age-related diseases
and keeps ONLY rows matching HALO's verified Ensembl target IDs that have
human genetic association (GWAS credible sets, ClinVar/EVA, gene burden, ClinGen,
Genomics England) OR clinical trial precedence (clinical_precedence).
Literature-only text-mining hits are explicitly excluded.

Writes: data/sources/age_disease_proxies.tsv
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
OUT_PATH = SOURCES / "age_disease_proxies.tsv"
GQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

AGE_DISEASES: list[tuple[str, str, str]] = [
    ("MONDO_0004975", "Alzheimer disease", "Neurodegeneration"),
    ("MONDO_0005180", "Parkinson disease", "Neurodegeneration"),
    ("MONDO_0005010", "Coronary artery disease", "Cardiovascular"),
    ("MONDO_0005311", "Atherosclerosis", "Cardiovascular"),
    ("MONDO_0005252", "Heart failure", "Cardiovascular"),
    ("MONDO_0005148", "Type 2 diabetes", "Metabolic"),
    ("EFO_0000768", "Idiopathic pulmonary fibrosis", "Fibrotic & respiratory"),
    ("MONDO_0005178", "Osteoarthritis", "Musculoskeletal"),
    ("MONDO_0005298", "Osteoporosis", "Musculoskeletal"),
    ("EFO_1000653", "Sarcopenia", "Musculoskeletal"),
    ("MONDO_0005300", "Chronic kidney disease", "Renal"),
    ("MONDO_0005150", "Age-related macular degeneration", "Ocular"),
]

# Query directly by target's associatedDiseases? Better: query per disease with page size 1000
# filtered to our 1,060 Ensembl IDs OR query disease.associatedTargets paginated.
# Querying each of the 12 diseases paginated by 500 (filtered client-side to our 1,060 Ensembl IDs
# with genetic_association > 0 or clinical > 0) is fast and deterministic; even better, Open Targets
# supports associatedTargets(Bs: [ensemblIds])? Let's use targets(ensemblIds: [...]) or disease pages.
TARGET_DISEASE_GQL = """
query($ensemblIds: [String!]!, $diseaseIds: [String!]!) {
  targets(ensemblIds: $ensemblIds) {
    id
    approvedSymbol
    associatedDiseases(Bs: $diseaseIds, page: {index: 0, size: 20}) {
      rows {
        disease { id name }
        score
        datatypeScores { id score }
        datasourceScores { id score }
      }
    }
  }
}
"""


def gql_post(query: str, variables: dict) -> dict:
    payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                GQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "HALO-prepare-disease-proxies/1.0"},
            )
            with urllib.request.urlopen(req, timeout=45) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if "errors" in data:
                raise RuntimeError(str(data["errors"]))
            return data["data"]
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

    disease_meta = {did: (label, cat) for did, label, cat in AGE_DISEASES}
    disease_ids = [did for did, _, _ in AGE_DISEASES]
    ens_ids = sorted(halo_by_ens)

    out_rows: list[dict] = []
    batch_size = 50
    for i in range(0, len(ens_ids), batch_size):
        batch = ens_ids[i : i + batch_size]
        data = gql_post(TARGET_DISEASE_GQL, {"ensemblIds": batch, "diseaseIds": disease_ids})
        for target in data["targets"]:
            ens = target["id"]
            entrez, sym = halo_by_ens[ens]
            for assoc in target["associatedDiseases"]["rows"]:
                did = assoc["disease"]["id"]
                if did not in disease_meta:
                    continue
                dt = {d["id"]: float(d["score"]) for d in assoc["datatypeScores"]}
                ds = {d["id"]: float(d["score"]) for d in assoc["datasourceScores"]}
                gen_score = round(dt.get("genetic_association", 0.0), 4)
                clin_score = round(dt.get("clinical", 0.0), 4)
                # Strict filter: require human genetic evidence OR clinical trial precedence (no text-mining-only noise)
                if gen_score <= 0.0 and clin_score <= 0.0:
                    continue
                evidence_sources = sorted(
                    k for k, v in ds.items()
                    if v > 0 and k in (
                        "gwas_credible_sets",
                        "eva",
                        "gene_burden",
                        "clingen",
                        "genomics_england",
                        "uniprot_variants",
                        "orphanet",
                        "clinical_precedence",
                        "chembl",
                    )
                )
                label, category = disease_meta[did]
                out_rows.append({
                    "entrez": entrez,
                    "symbol": sym,
                    "ensembl_id": ens,
                    "disease_id": did,
                    "disease_name": label,
                    "disease_category": category,
                    "genetic_score": f"{gen_score:.4f}" if gen_score > 0 else "",
                    "clinical_score": f"{clin_score:.4f}" if clin_score > 0 else "",
                    "overall_score": f"{float(assoc['score']):.4f}",
                    "evidence_sources": "|".join(evidence_sources),
                })

    out_rows.sort(
        key=lambda r: (
            r["disease_name"],
            -(max(float(r["clinical_score"] or 0), float(r["genetic_score"] or 0))),
            r["symbol"],
        )
    )

    with OUT_PATH.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "entrez", "symbol", "ensembl_id", "disease_id", "disease_name",
                "disease_category", "genetic_score", "clinical_score", "overall_score",
                "evidence_sources",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(out_rows)

    sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    from collections import Counter
    by_dis = Counter(r["disease_name"] for r in out_rows)
    by_gene = Counter(r["symbol"] for r in out_rows)
    clin_rows = sum(1 for r in out_rows if r["clinical_score"])
    gen_rows = sum(1 for r in out_rows if r["genetic_score"])
    print(f"sha256={sha}")
    print(f"rows={len(out_rows)} genes={len(by_gene)} genetic_rows={gen_rows} clinical_rows={clin_rows}")
    print("genes_with_3plus_diseases:", sum(1 for c in by_gene.values() if c >= 3))
    print("top_pleiotropic:", by_gene.most_common(12))
    print("by_disease:", by_dis.most_common())


if __name__ == "__main__":
    main()
