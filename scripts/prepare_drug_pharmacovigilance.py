"""Prepare Open Targets 26.09 / ChEMBL human drug warnings, FDA FAERS pharmacovigilance, and PGx slice.

Resolves exact ChEMBL IDs (no fuzzy matching) for all HALO clinical drugs (Open Targets / ChEMBL),
SIGNOR 4.0 chemical modulators, and LINCS L1000 matched HALO compounds, then fetches Open Targets
26.09 CC0 1.0 drug-level safety records:
- ChEMBL Drug Warnings (Market Withdrawals, FDA Black-Box Warnings, toxicity classes)
- FDA FAERS statistically significant adverse-event disproportionality signals (top 12 MedDRA terms by LLR)
- PharmGKB / ClinPGx human pharmacogenomic variant counts and genes (e.g. CYP2C19, CYP2D6, HLA)
- Parent-molecule fallback when a salt formulation has no standalone FAERS/warning entries

Citation:
- Ochoa et al. (2023), The next-generation Open Targets Platform: reimagined, redesigned, rebuilt,
  Nucleic Acids Research 51:D1353-D1359, doi:10.1093/nar/gkac1046

License: CC0 1.0 (Open Targets Platform / ChEMBL / FDA FAERS summary statistics)
Writes: data/sources/drug_pharmacovigilance.tsv
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
import json
from pathlib import Path
import re
import time
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OT_FILE = SOURCES / "opentargets_targets.tsv"
DRUG_MOA_FILE = SOURCES / "drug_moa.tsv"
SIGNOR_FILE = SOURCES / "signor_human.tsv"
LINCS_FILE = SOURCES / "lincs_l1000_drugs.tsv"
OUT_PATH = SOURCES / "drug_pharmacovigilance.tsv"
GQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

_SALT_SUFFIX_RE = re.compile(
    r"\s+(?:anhydrous|hydrochloride|dihydrochloride|mesylate|dimesylate|maleate|sodium|disodium|"
    r"potassium|sulfate|citrate|carbonate|fumarate|tartrate|tosylate|calcium|acetate|benzoate|"
    r"phosphate|pamoate|pidolate|propanediol|l-proline|hemifumarate|succinate|malate|besylate|"
    r"bromide|chloride|nitrate|gluconate|lactate|oxalate|triflate|tromethamine|olamine|meglumine)$",
    re.IGNORECASE,
)

STAGE_RANK = {
    "APPROVAL": 5,
    "PHASE_4": 4,
    "PHASE_3": 3,
    "PHASE_2_3": 2,
    "PHASE_2": 2,
    "PHASE_1_2": 1,
    "PHASE_1": 1,
}

SEARCH_QUERY = """
query($q: String!) {
  search(queryString: $q, entityNames: ["drug"], page: {size: 5, index: 0}) {
    hits {
      id
      name
      object {
        ... on Drug {
          id
          name
          maximumClinicalStage
          synonyms { label }
          parentMolecule { id name }
        }
      }
    }
  }
}
"""

DRUGS_QUERY = """
query($ids: [String!]!) {
  drugs(chemblIds: $ids) {
    id
    name
    drugType
    maximumClinicalStage
    parentMolecule { id name }
    drugWarnings {
      warningType
      toxicityClass
      description
      year
    }
    adverseEvents(page: {size: 12, index: 0}) {
      count
      criticalValue
      rows {
        name
        count
        logLR
      }
    }
    pharmacogenomics {
      variantRsId
      pgxCategory
      evidenceLevel
      target { approvedSymbol }
    }
  }
}
"""


def canonical_key(raw: str) -> str:
    k = raw.strip().lower()
    for _ in range(2):
        nxt = _SALT_SUFFIX_RE.sub("", k).strip()
        if nxt == k or len(nxt) < 4:
            break
        k = nxt
    return k


def norm_alnum(raw: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", raw.lower())


def gql_post(query: str, variables: dict) -> dict:
    payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                GQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "User-Agent": "HALO-prepare-drug-pv/1.0"},
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if "errors" in data:
                raise RuntimeError(str(data["errors"]))
            return data["data"]
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError("Unreachable")


def collect_halo_compounds() -> dict[str, dict]:
    """Gather all canonical HALO compounds and any already-known ChEMBL IDs."""
    entries: dict[str, dict] = {}

    def register(name: str, chembl_id: str = "", stage: str = "") -> None:
        clean = name.strip()
        if not clean:
            return
        key = canonical_key(clean)
        if not key or len(key) < 3:
            return
        rec = entries.get(key)
        if rec is None:
            entries[key] = {
                "compound_key": key,
                "halo_compound": clean,
                "chembl_id": chembl_id if chembl_id.startswith("CHEMBL") else "",
                "max_stage": stage,
                "query_names": {clean},
            }
            return
        rec["query_names"].add(clean)
        if chembl_id.startswith("CHEMBL") and not rec["chembl_id"]:
            rec["chembl_id"] = chembl_id
        if STAGE_RANK.get(stage, 0) > STAGE_RANK.get(rec["max_stage"], 0):
            rec["max_stage"] = stage
            rec["halo_compound"] = clean

    # 1. Exact ChEMBL IDs from opentargets_targets.tsv
    with OT_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            raw = (row.get("top_clinical_drugs") or "").strip()
            for m in re.finditer(r"([^|]+?)\[([^|\]]+)\|([^\]]+)\]", raw):
                register(m.group(1).strip().upper(), m.group(3).strip(), m.group(2).strip())

    # 2. Clinical drugs from drug_moa.tsv
    with DRUG_MOA_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            for col in ("top_inhibitors", "top_agonists"):
                raw = (row.get(col) or "").strip()
                if not raw:
                    continue
                for chunk in raw.split(";;"):
                    m = re.match(r"^(.+?)\[([^|\]]+)\|([^\]]+)\]$", chunk.strip())
                    if m:
                        register(m.group(1).strip().upper(), "", m.group(3).strip())

    # 3. LINCS L1000 matched compounds (clinical + SIGNOR + DrugAge)
    with LINCS_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            register(row["halo_compound"], "", row.get("max_stage") or "")
            key = canonical_key(row["halo_compound"])
            if key in entries:
                entries[key]["query_names"].add(row["lincs_name"])

    # 4. SIGNOR chemical modulators
    with SIGNOR_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row.get("type_a") or "").strip().lower() in ("smallmolecule", "chemical"):
                register((row.get("entity_a") or "").strip())

    return entries


def resolve_chembl_exact(rec: dict) -> tuple[str, str]:
    """Resolve an exact ChEMBL ID via Open Targets drug search (no fuzzy matches)."""
    key = rec["compound_key"]
    accepted_keys = {key, norm_alnum(key)}
    for qn in rec["query_names"]:
        ck = canonical_key(qn)
        accepted_keys.add(ck)
        accepted_keys.add(norm_alnum(ck))
        accepted_keys.add(norm_alnum(qn))

    # Try canonical key first, then lincs/halo display name
    probes = [key]
    if rec["halo_compound"].lower() != key:
        probes.append(rec["halo_compound"])

    for probe in probes[:2]:
        try:
            data = gql_post(SEARCH_QUERY, {"q": probe})
        except Exception:
            continue
        hits = ((data.get("search") or {}).get("hits")) or []
        best_id = ""
        best_rank = -1
        for hit in hits:
            obj = hit.get("object") or {}
            cid = obj.get("id") or hit.get("id") or ""
            if not cid.startswith("CHEMBL"):
                continue
            names = [obj.get("name") or hit.get("name") or ""]
            for s in obj.get("synonyms") or ():
                if s.get("label"):
                    names.append(s["label"])
            matched = False
            for nm in names:
                if not nm:
                    continue
                if canonical_key(nm) in accepted_keys or norm_alnum(nm) in accepted_keys:
                    matched = True
                    break
            if not matched:
                continue
            # Prefer parent molecule if present so salt formulations inherit full warnings/FAERS
            parent = obj.get("parentMolecule") or {}
            chosen_id = parent["id"] if parent.get("id", "").startswith("CHEMBL") else cid
            rank = STAGE_RANK.get(obj.get("maximumClinicalStage") or "", 0)
            if rank > best_rank:
                best_rank = rank
                best_id = chosen_id
        if best_id:
            return key, best_id
    return key, ""


def clean_text(raw: str, max_len: int = 120) -> str:
    txt = re.sub(r"\s+", " ", (raw or "").replace("\t", " ").replace("|", "/")).strip()
    if len(txt) > max_len:
        txt = txt[: max_len - 3].rstrip() + "..."
    return txt


def main() -> None:
    entries = collect_halo_compounds()
    already_known = sum(1 for r in entries.values() if r["chembl_id"])
    to_resolve = [r for r in entries.values() if not r["chembl_id"]]
    print(f"Collected {len(entries)} unique HALO compounds ({already_known} with ChEMBL ID, {len(to_resolve)} to resolve via exact Open Targets search)...")

    with ThreadPoolExecutor(max_workers=8) as pool:
        futs = [pool.submit(resolve_chembl_exact, r) for r in to_resolve]
        for fut in as_completed(futs):
            k, cid = fut.result()
            if cid:
                entries[k]["chembl_id"] = cid

    resolved_total = sum(1 for r in entries.values() if r["chembl_id"])
    print(f"Resolved exact ChEMBL IDs for {resolved_total} of {len(entries)} compounds.")

    all_cids = sorted({r["chembl_id"] for r in entries.values() if r["chembl_id"]})
    drug_data: dict[str, dict] = {}
    batches = [all_cids[i : i + 25] for i in range(0, len(all_cids), 25)]
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(gql_post, DRUGS_QUERY, {"ids": b}) for b in batches]
        for fut in as_completed(futs):
            for d in fut.result().get("drugs") or ():
                if d and d.get("id"):
                    drug_data[d["id"]] = d

    # Fetch any missing parent molecules so salt forms inherit full warnings & FAERS
    parent_ids = sorted({
        (d.get("parentMolecule") or {}).get("id")
        for d in drug_data.values()
        if (d.get("parentMolecule") or {}).get("id")
        and (d.get("parentMolecule") or {}).get("id") not in drug_data
    })
    if parent_ids:
        print(f"Fetching {len(parent_ids)} parent molecules for salt-form warning/FAERS fallback...")
        p_batches = [parent_ids[i : i + 25] for i in range(0, len(parent_ids), 25)]
        with ThreadPoolExecutor(max_workers=6) as pool:
            futs = [pool.submit(gql_post, DRUGS_QUERY, {"ids": b}) for b in p_batches]
            for fut in as_completed(futs):
                for d in fut.result().get("drugs") or ():
                    if d and d.get("id"):
                        drug_data[d["id"]] = d

    out_rows: list[dict] = []
    for key, rec in sorted(entries.items()):
        cid = rec["chembl_id"]
        d = drug_data.get(cid)
        if not d:
            continue
        parent = drug_data.get((d.get("parentMolecule") or {}).get("id") or "")

        # Merge drugWarnings from drug + parent molecule
        raw_warnings = list(d.get("drugWarnings") or ())
        if parent and parent.get("drugWarnings"):
            raw_warnings.extend(parent["drugWarnings"])

        withdrawn = any((w.get("warningType") or "").lower() == "withdrawn" for w in raw_warnings)
        black_box = any("black box" in (w.get("warningType") or "").lower() for w in raw_warnings)
        tox_classes = sorted({
            (w.get("toxicityClass") or "").strip().lower()
            for w in raw_warnings
            if (w.get("toxicityClass") or "").strip()
        })
        warn_descs: list[str] = []
        seen_desc: set[str] = set()
        for w in raw_warnings:
            desc = clean_text(w.get("description") or "", 110)
            if desc and desc.lower() not in seen_desc:
                seen_desc.add(desc.lower())
                warn_descs.append(desc)
            if len(warn_descs) >= 2:
                break

        # Use drug's FAERS if present, else parent molecule's FAERS
        ae = d.get("adverseEvents") or {}
        if (not ae.get("rows")) and parent and (parent.get("adverseEvents") or {}).get("rows"):
            ae = parent["adverseEvents"]
        faers_count = int(ae.get("count") or 0)
        faers_items: list[str] = []
        for row in (ae.get("rows") or ())[:12]:
            nm = clean_text(row.get("name") or "", 60)
            llr = float(row.get("logLR") or 0.0)
            if nm and llr > 0:
                faers_items.append(f"{nm}:{round(llr)}")

        # Pharmacogenomics (ClinPGx / PharmGKB)
        pgx_rows = list(d.get("pharmacogenomics") or ())
        if not pgx_rows and parent and parent.get("pharmacogenomics"):
            pgx_rows = list(parent["pharmacogenomics"])
        pgx_genes = sorted({
            ((p.get("target") or {}).get("approvedSymbol") or "").strip()
            for p in pgx_rows
            if ((p.get("target") or {}).get("approvedSymbol") or "").strip()
        })

        # Keep drugs that have real clinical stage, warnings, FAERS, or PGx
        stage = d.get("maximumClinicalStage") or (parent.get("maximumClinicalStage") if parent else "") or rec["max_stage"] or ""
        if not (stage or raw_warnings or faers_count or pgx_rows):
            continue

        out_rows.append({
            "compound_key": key,
            "halo_compound": rec["halo_compound"],
            "chembl_id": d["id"],
            "drug_type": d.get("drugType") or "",
            "max_stage": stage,
            "withdrawn": "YES" if withdrawn else "NO",
            "black_box_warning": "YES" if black_box else "NO",
            "warning_count": len(raw_warnings),
            "toxicity_classes": "|".join(tox_classes),
            "warning_summary": "; ".join(warn_descs),
            "faers_total_signals": faers_count,
            "top_faers_events": "|".join(faers_items),
            "pgx_variant_count": len(pgx_rows),
            "pgx_genes": "|".join(pgx_genes[:8]),
        })

    out_rows.sort(
        key=lambda r: (
            r["withdrawn"] != "YES",
            r["black_box_warning"] != "YES",
            -r["faers_total_signals"],
            r["compound_key"],
        )
    )

    fields = [
        "compound_key",
        "halo_compound",
        "chembl_id",
        "drug_type",
        "max_stage",
        "withdrawn",
        "black_box_warning",
        "warning_count",
        "toxicity_classes",
        "warning_summary",
        "faers_total_signals",
        "top_faers_events",
        "pgx_variant_count",
        "pgx_genes",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    n_withdrawn = sum(1 for r in out_rows if r["withdrawn"] == "YES")
    n_bbox = sum(1 for r in out_rows if r["black_box_warning"] == "YES")
    n_faers = sum(1 for r in out_rows if r["faers_total_signals"] > 0)
    n_pgx = sum(1 for r in out_rows if r["pgx_variant_count"] > 0)
    print(f"Wrote {len(out_rows)} Open Targets drug pharmacovigilance rows to {OUT_PATH}")
    print(f"SHA256: {sha}")
    print(f"Summary: withdrawn={n_withdrawn}, black_box={n_bbox}, faers={n_faers}, pgx={n_pgx}")
    for probe in ("metformin", "rapamycin", "dexamethasone", "alpelisib", "doxycycline", "carmustine", "ceritinib", "veliparib", "racecadotril", "estradiol", "torcetrapib"):
        hit = next((r for r in out_rows if r["compound_key"] == probe), None)
        if hit:
            print(f"  {probe:15s} {hit['chembl_id']:14s} {hit['max_stage']:10s} wd={hit['withdrawn']} bb={hit['black_box_warning']} tox=[{hit['toxicity_classes']}] faers={hit['faers_total_signals']} pgx={hit['pgx_variant_count']}")


if __name__ == "__main__":
    main()
