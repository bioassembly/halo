"""Extract pinned human ClinVar (Public Domain) and Open Targets Platform (CC0 1.0) clinical metadata for HALO's 1,060 genes."""

import argparse
from collections import defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import time
import urllib.request

SOURCES = Path(__file__).resolve().parents[1] / "data/sources"
CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id"
OPENTARGETS_GQL = "https://api.platform.opentargets.org/api/v4/graphql"

STAGE_RANK = {
    "APPROVAL": 5,
    "PREAPPROVAL": 4,
    "PHASE_3": 3,
    "PHASE_2_3": 3,
    "PHASE_2": 2,
    "PHASE_1_2": 2,
    "PHASE_1": 1,
    "EARLY_PHASE_1": 1,
}


def load_halo_genes(manifest: dict) -> dict[str, str]:
    genes: dict[str, str] = {}
    for source, id_col, sym_col, delim in (
        ("genage", "entrez gene id", "symbol", ","),
        ("cellage", "Entrez ID", "Gene symbol", "\t"),
    ):
        with (SOURCES / manifest[source]["file"]).open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle, delimiter=delim):
                entrez = row[id_col].strip()
                symbol = row[sym_col].strip()
                if entrez not in genes:
                    genes[entrez] = symbol
    return genes


def fetch_clinvar(genes: dict[str, str], out_path: Path) -> tuple[int, str, str]:
    req = urllib.request.Request(CLINVAR_URL, headers={"User-Agent": "HALO-builder/1.0"})
    raw = urllib.request.urlopen(req, timeout=30).read()
    archive_sha = hashlib.sha256(raw).hexdigest()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8", "replace")), delimiter="\t")

    rows = []
    seen: set[tuple[str, str, str]] = set()
    for row in reader:
        entrez = (row.get("#GeneID") or "").strip()
        if entrez not in genes:
            continue
        disease = (row.get("DiseaseName") or "").strip()
        concept = (row.get("ConceptID") or "").strip()
        if not disease:
            continue
        key = (entrez, concept or disease.lower(), disease)
        if key in seen:
            continue
        seen.add(key)
        rows.append({
            "entrez": entrez,
            "symbol": genes[entrez],
            "disease_name": disease,
            "concept_id": concept,
            "disease_mim": (row.get("DiseaseMIM") or "").strip(),
            "source_name": (row.get("SourceName") or "").strip(),
        })
    rows.sort(key=lambda r: (int(r["entrez"]), r["disease_name"].casefold(), r["concept_id"]))
    cols = ("entrez", "symbol", "disease_name", "concept_id", "disease_mim", "source_name")
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    return len(rows), sha, archive_sha


def _gql(query: str, variables: dict | None = None) -> dict:
    payload = json.dumps({"query": query, "variables": variables or {}}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                OPENTARGETS_GQL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "HALO-builder/1.0"},
            )
            with urllib.request.urlopen(req, timeout=40) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if "errors" in data:
                raise RuntimeError(str(data["errors"][:2]))
            return data["data"]
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError("Unreachable")


def fetch_opentargets(genes: dict[str, str], out_path: Path) -> tuple[int, str, str]:
    meta = _gql("{ meta { dataVersion { year month } } }")["meta"]["dataVersion"]
    release = f"{meta['year']}.{int(meta['month']):02d}"

    # Step 1: Resolve HALO gene symbols to Open Targets Ensembl IDs in batches of 150.
    entrez_list = sorted(genes.keys(), key=int)
    sym_to_entrez = {sym.upper(): e for e, sym in genes.items()}
    ensg_to_entrez: dict[str, str] = {}

    map_query = """
    query($terms: [String!]!) {
      mapIds(queryTerms: $terms, entityNames: ["target"]) {
        mappings { term hits { id name } }
      }
    }
    """
    for i in range(0, len(entrez_list), 150):
        batch = [genes[e] for e in entrez_list[i : i + 150]]
        res = _gql(map_query, {"terms": batch})["mapIds"]["mappings"]
        for m in res:
            term = m["term"].upper()
            entrez = sym_to_entrez.get(term)
            if not entrez or not m["hits"]:
                continue
            # Prefer exact symbol match among hits, else top Ensembl hit
            chosen = next((h for h in m["hits"] if (h.get("name") or "").upper() == term), m["hits"][0])
            if chosen["id"].startswith("ENSG"):
                ensg_to_entrez[chosen["id"]] = entrez

    # Step 2: Fetch tractability, clinical candidates, safety liabilities and DepMap essentiality in batches of 40.
    target_query = """
    query($ids: [String!]!) {
      targets(ensemblIds: $ids) {
        id
        approvedSymbol
        isEssential
        tractability { label modality value }
        safetyLiabilities { event }
        drugAndClinicalCandidates {
          count
          rows {
            maxClinicalStage
            drug { id name }
          }
        }
      }
    }
    """
    all_ensg = sorted(ensg_to_entrez.keys())
    rows_by_entrez: dict[str, dict] = {}
    for i in range(0, len(all_ensg), 40):
        batch = all_ensg[i : i + 40]
        targets = _gql(target_query, {"ids": batch})["targets"]
        for t in targets:
            eid = t["id"]
            entrez = ensg_to_entrez.get(eid)
            if not entrez:
                continue
            tr_by_mod: dict[str, list[str]] = defaultdict(list)
            for item in t.get("tractability") or []:
                if item.get("value"):
                    tr_by_mod[item["modality"]].append(item["label"])
            safety = sorted({(s.get("event") or "").strip() for s in (t.get("safetyLiabilities") or []) if s.get("event")})
            dc = t.get("drugAndClinicalCandidates") or {}
            drug_rows = dc.get("rows") or []
            drug_map: dict[str, tuple[int, str, str]] = {}
            max_stage = ""
            max_rank = 0
            for dr in drug_rows:
                stage = (dr.get("maxClinicalStage") or "").strip()
                rank = STAGE_RANK.get(stage, 0)
                if rank > max_rank:
                    max_rank = rank
                    max_stage = stage
                d = dr.get("drug") or {}
                dname = (d.get("name") or "").strip()
                did = (d.get("id") or "").strip()
                if dname:
                    prev = drug_map.get(dname.upper())
                    if not prev or rank > prev[0]:
                        drug_map[dname.upper()] = (rank, dname, f"{dname}[{stage or 'CLINICAL'}|{did}]")

            top_drugs = [
                entry[2] for entry in sorted(drug_map.values(), key=lambda x: (-x[0], x[1]))[:8]
            ]
            ess = t.get("isEssential")
            rows_by_entrez[entrez] = {
                "entrez": entrez,
                "symbol": genes[entrez],
                "ensembl_id": eid,
                "ot_symbol": t.get("approvedSymbol") or "",
                "is_essential": "YES" if ess is True else ("NO" if ess is False else ""),
                "sm_tractability": "|".join(tr_by_mod.get("SM", [])),
                "ab_tractability": "|".join(tr_by_mod.get("AB", [])),
                "protac_tractability": "|".join(tr_by_mod.get("PR", [])),
                "max_clinical_stage": max_stage,
                "clinical_drug_count": dc.get("count") or 0,
                "top_clinical_drugs": "|".join(top_drugs),
                "safety_liability_count": len(safety),
                "safety_events": "|".join(safety[:8]),
            }

    ordered = [rows_by_entrez[e] for e in sorted(rows_by_entrez, key=int)]
    cols = (
        "entrez", "symbol", "ensembl_id", "ot_symbol", "is_essential",
        "sm_tractability", "ab_tractability", "protac_tractability",
        "max_clinical_stage", "clinical_drug_count", "top_clinical_drugs",
        "safety_liability_count", "safety_events",
    )
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(ordered)
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    return len(ordered), sha, release


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clinvar", type=Path, default=SOURCES / "clinvar_genes.tsv")
    parser.add_argument("--opentargets", type=Path, default=SOURCES / "opentargets_targets.tsv")
    args = parser.parse_args()
    manifest = json.loads((SOURCES / "manifest.json").read_text(encoding="utf-8"))
    halo_genes = load_halo_genes(manifest)
    cv_rows, cv_sha, cv_archive_sha = fetch_clinvar(halo_genes, args.clinvar)
    print(f"ClinVar: {cv_rows} rows, sha256={cv_sha}, archive_sha256={cv_archive_sha}")
    ot_rows, ot_sha, ot_rel = fetch_opentargets(halo_genes, args.opentargets)
    print(f"Open Targets {ot_rel}: {ot_rows} rows, sha256={ot_sha}")
