"""Build SHA-256-verified TSVs for Smer-Barreto 2023 senolytics and Wang 2026 multi-ancestry organ clocks.

1. Smer-Barreto et al. (Nature Communications 2023, DOI 10.1038/s41467-023-39120-1,
   Zenodo 10.5281/zenodo.7870357, CC BY 4.0): 2,523 screened compounds with experimental
   senolytic ground truth joined to HALO's drug registries, separating peer-reviewed
   senolytics from patent-claimed senolytics and experimentally screened negatives.

2. Wang et al. (Nature Aging 2026, DOI 10.1038/s43587-025-01016-8, CC BY 4.0):
   Multi-ancestry organ-specific plasma proteomic aging clocks across UK Biobank
   (n=43,616), China Kadoorie Biobank (n=3,977), and Nurses' Health Study (n=800).
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sqlite3
import sys
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from backend.app.core.persistence import SCHEMA  # noqa: E402
from backend.app.core.store import read_graph  # noqa: E402
from backend.app.services.cross_source import cross_source_index  # noqa: E402
from backend.app.services.normalizer import add_entity_aliases  # noqa: E402
from backend.app.services.seed_loader import populate  # noqa: E402
from halo_aging.organ_balance import canonical_key  # noqa: E402

SCRATCH = Path("/home/evernest/.gemini/antigravity-cli/brain/da4353b7-9bec-4ad3-bd43-e527ab3c845d/scratch")
SENOLYTICS_URL = "https://zenodo.org/records/7870357/files/list_of_compounds_for_training.csv?download=1"
WANG_MOESM3_URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs43587-025-01016-8/MediaObjects/43587_2025_1016_MOESM3_ESM.xlsx"
WANG_MOESM4_URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs43587-025-01016-8/MediaObjects/43587_2025_1016_MOESM4_ESM.xlsx"

SALT_RE = re.compile(
    r"\b(hydrochloride|dihydrochloride|trihydrochloride|dihydrate|hydrate|monohydrate|trihydrate|"
    r"sulfate|sulphate|sodium|potassium|calcium|chloride|bromide|mesylate|maleate|fumarate|"
    r"tartrate|citrate|acetate|succinate|phosphate|nitrate|besylate|tosylate|lactate|oxalate|hcl)\b",
    re.I,
)


def norm_drug(name: str) -> str:
    return canonical_key(SALT_RE.sub(" ", name or ""))


def fetch_cached(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "HALO-prepare/1.0"})
        dest.write_bytes(urllib.request.urlopen(req, timeout=45).read())
    return dest


def load_xlsx_sheet(path: Path, sheet_name: str) -> list[list[str]]:
    ns = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sroot.findall("x:si", ns):
                shared.append("".join(t.text or "" for t in si.findall(".//x:t", ns)))
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        sheets = [s.attrib.get("name", "") for s in wb.findall(".//x:sheet", ns)]
        idx = sheets.index(sheet_name) + 1
        ws = ET.fromstring(zf.read(f"xl/worksheets/sheet{idx}.xml"))
        rows: list[list[str]] = []
        for row in ws.findall(".//x:sheetData/x:row", ns):
            vals: dict[int, str] = {}
            for c in row.findall("x:c", ns):
                ref = c.attrib.get("r", "")
                col = "".join(ch for ch in ref if ch.isalpha())
                ci = 0
                for ch in col:
                    ci = ci * 26 + (ord(ch) - ord("A") + 1)
                t = c.attrib.get("t")
                v = c.find("x:v", ns)
                if v is None:
                    is_el = c.find("x:is", ns)
                    val = "".join(x.text or "" for x in is_el.findall(".//x:t", ns)) if is_el is not None else ""
                elif t == "s":
                    val = shared[int(v.text)]
                else:
                    val = v.text or ""
                vals[ci - 1] = val
            if vals:
                mx = max(vals) + 1
                rows.append([vals.get(i, "") for i in range(mx)])
        return rows


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_halo_index() -> dict:
    conn = sqlite3.connect(":memory:")
    conn.executescript(SCHEMA)
    populate(conn)
    entities, relations = read_graph(conn)
    add_entity_aliases(entities)
    return cross_source_index(entities, relations)


def prepare_senolytics(idx: dict, out_path: Path) -> int:
    sb_csv = fetch_cached(SENOLYTICS_URL, SCRATCH / "smer_barreto_2023_training.csv")
    halo_keys: set[str] = set()
    for d in idx["clinical_drugs"]:
        for k in (canonical_key(d["compound"]), norm_drug(d["compound"])):
            if k:
                halo_keys.add(k)
    for c in idx["chemical_modulators"]:
        for k in (canonical_key(c["compound"]), norm_drug(c["compound"])):
            if k:
                halo_keys.add(k)
    for lk, r in idx["lincs_l1000_drugs"].items():
        for alias in (
            lk,
            canonical_key(r["lincs_name"]),
            norm_drug(r["lincs_name"]),
            canonical_key(r["halo_compound"]),
            norm_drug(r["halo_compound"]),
            *(r.get("alt_keys") or ()),
        ):
            if alias:
                halo_keys.add(alias)
    for r in idx["nia_itp_outcomes"]:
        for k in (canonical_key(r["compound"]), norm_drug(r["compound"])):
            if k:
                halo_keys.add(k)
    for pk in idx["drug_pharmacovigilance"]:
        for k in (pk, norm_drug(pk)):
            if k:
                halo_keys.add(k)
    for bk in idx["drug_bbb"]:
        for k in (bk, norm_drug(bk)):
            if k:
                halo_keys.add(k)

    # Deduplicate by matched canonical key, prioritizing peer_reviewed > patent_claim > screened_negative
    rank = {"peer_reviewed_senolytic": 0, "patent_claim_senolytic": 1, "screened_negative": 2}
    matched: dict[str, dict] = {}
    with sb_csv.open(encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            src_name = (row.get("Name") or "").strip()
            k = canonical_key(src_name)
            nk = norm_drug(src_name)
            hit_k = k if k in halo_keys else (nk if nk in halo_keys else "")
            if not hit_k:
                continue
            is_pos = (row.get("senolytic") or "").strip() == "1"
            ev_src = (row.get("Source") or "").strip()
            if is_pos:
                scls = "patent_claim_senolytic" if "patent" in ev_src.lower() else "peer_reviewed_senolytic"
            else:
                scls = "screened_negative"
            rec = {
                "compound_key": hit_k,
                "source_name": src_name,
                "senolytic_class": scls,
                "senolytic_label": "1" if is_pos else "0",
                "evidence_source": ev_src,
                "library": (row.get("Library") or "").strip(),
                "smiles": (row.get("SMILES") or "").strip(),
            }
            prev = matched.get(hit_k)
            if prev is None or rank[scls] < rank[prev["senolytic_class"]]:
                matched[hit_k] = rec

    rows = sorted(matched.values(), key=lambda r: (rank[r["senolytic_class"]], r["compound_key"]))
    cols = ["compound_key", "source_name", "senolytic_class", "senolytic_label", "evidence_source", "library", "smiles"]
    with out_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def prepare_wang_organ_clocks(idx: dict, out_path: Path) -> int:
    m3 = fetch_cached(WANG_MOESM3_URL, SCRATCH / "43587_2025_1016_MOESM3_ESM.xlsx")
    m4 = fetch_cached(WANG_MOESM4_URL, SCRATCH / "43587_2025_1016_MOESM4_ESM.xlsx")

    halo_by_sym = {p["symbol"].upper(): (ent, p["symbol"]) for ent, p in idx["gene_profiles"].items()}

    # ST3: Olink Explore 3072 organ enrichment
    organ_enrich: dict[str, str] = {}
    for r in load_xlsx_sheet(m3, "ST3")[1:]:
        if len(r) >= 3:
            g = r[0].strip().upper()
            if g in halo_by_sym:
                organ_enrich[g] = r[2].strip()

    # ST4: Multi-ancestry organ-specific + organismal clock proteins
    st4 = load_xlsx_sheet(m3, "ST4")
    clock_organs: dict[str, list[str]] = {}
    in_organismal: set[str] = set()
    for ci, org_hdr in enumerate(st4[0]):
        org = org_hdr.strip()
        if not org:
            continue
        for r in st4[1:]:
            if ci >= len(r):
                continue
            g = r[ci].strip().upper()
            if g not in halo_by_sym:
                continue
            if org == "Organismal":
                in_organismal.add(g)
            else:
                clock_organs.setdefault(g, [])
                if org not in clock_organs[g]:
                    clock_organs[g].append(org)

    # MOESM4: Cross-ancestry PC1 organ-aging loadings across UKB, CKB, NHS1
    pc1: dict[str, dict] = {}
    for cohort_key, sheet_name in (("ukb", "pc1_loading_ukb"), ("ckb", "pc1_loading_ckb"), ("nhs", "pc1_loading_nhs1")):
        for r in load_xlsx_sheet(m4, sheet_name)[1:]:
            if len(r) < 3:
                continue
            g = r[0].strip().upper()
            if g not in halo_by_sym:
                continue
            try:
                val = float(r[1])
            except ValueError:
                continue
            pc1.setdefault(g, {"organ": r[2].strip()})[cohort_key] = val

    all_genes = sorted(set(organ_enrich) | set(clock_organs) | in_organismal | set(pc1))
    rows = []
    for g in all_genes:
        ent, sym = halo_by_sym[g]
        c_orgs = sorted(clock_organs.get(g, []))
        p_info = pc1.get(g, {})
        cohorts = [c for c in ("UKB", "CKB", "NHS") if c.lower() in p_info]
        rows.append({
            "entrez": ent,
            "symbol": sym,
            "organ_enrichment": organ_enrich.get(g, ""),
            "in_organ_clock": "YES" if c_orgs else "NO",
            "in_organismal_clock": "YES" if g in in_organismal else "NO",
            "clock_organs": "|".join(c_orgs),
            "pc1_organ": p_info.get("organ", ""),
            "pc1_ukb": f"{p_info['ukb']:.4f}" if "ukb" in p_info else "",
            "pc1_ckb": f"{p_info['ckb']:.4f}" if "ckb" in p_info else "",
            "pc1_nhs": f"{p_info['nhs']:.4f}" if "nhs" in p_info else "",
            "cohorts_measured": "|".join(cohorts),
        })

    rows.sort(
        key=lambda r: (
            0 if r["in_organ_clock"] == "YES" else (1 if r["in_organismal_clock"] == "YES" else 2),
            r["symbol"],
        )
    )
    cols = [
        "entrez", "symbol", "organ_enrichment", "in_organ_clock", "in_organismal_clock",
        "clock_organs", "pc1_organ", "pc1_ukb", "pc1_ckb", "pc1_nhs", "cohorts_measured",
    ]
    with out_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def main() -> None:
    idx = build_halo_index()
    sen_path = ROOT / "data" / "sources" / "drug_senolytic_ground_truth.tsv"
    clk_path = ROOT / "data" / "sources" / "multi_ancestry_organ_clocks.tsv"

    n_sen = prepare_senolytics(idx, sen_path)
    n_clk = prepare_wang_organ_clocks(idx, clk_path)

    print(json.dumps({
        "drug_senolytic_ground_truth": {"rows": n_sen, "sha256": sha256_file(sen_path)},
        "multi_ancestry_organ_clocks": {"rows": n_clk, "sha256": sha256_file(clk_path)},
    }, indent=2))


if __name__ == "__main__":
    main()
