"""Build human multi-tissue and whole-blood aging transcriptomics table from CC BY 4.0 sources.

Sources (both Nature Communications, CC BY 4.0):
  1. Peters et al. (2015), The transcriptional landscape of age in human peripheral blood,
     Nature Communications 6:8570 (doi:10.1038/ncomms9570, N=14,983 whole blood + brain
     cerebellum, brain frontal cortex, CD4+ T cells, CD8+ T cells, CD14+ monocytes, PBMCs).
     Supplementary Data 1 (41467_2015_BFncomms9570_MOESM436_ESM.xlsx).
  2. Yamamoto et al. (2022), Tissue-specific impacts of aging and genetics on gene expression
     patterns in humans, Nature Communications 13:5803 (doi:10.1038/s41467-022-33509-0,
     GTEx V8 across 27 human tissues: Supplementary Data 3 age heteroscedasticity and
     Supplementary Data 4 tissue-specific age variance explained age_r2).
     Supplementary Data 1-6 (41467_2022_33509_MOESM3_ESM.xlsx).

Output:
  data/sources/human_aging_transcriptomics.tsv
"""
from __future__ import annotations

import csv
import hashlib
import pathlib
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parents[1]
GENAGE_CSV = ROOT / "data" / "sources" / "genage_human.csv"
CELLAGE_TSV = ROOT / "data" / "sources" / "cellage3.tsv"
OPENTARGETS_TSV = ROOT / "data" / "sources" / "opentargets_clinical.tsv"
OUT_TSV = ROOT / "data" / "sources" / "human_aging_transcriptomics.tsv"
SCRATCH = pathlib.Path(
    "/home/evernest/.gemini/antigravity-cli/brain/da4353b7-9bec-4ad3-bd43-e527ab3c845d/scratch"
)
UA = "HALO-Transcriptomics-Prep/1.0 (+https://github.com/bioassembly/halo)"

PETERS_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9570/"
    "MediaObjects/41467_2015_BFncomms9570_MOESM436_ESM.xlsx"
)
YAMAMOTO_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-33509-0/"
    "MediaObjects/41467_2022_33509_MOESM3_ESM.xlsx"
)


def ensure_file(url: str, local_path: pathlib.Path) -> tuple[pathlib.Path, str]:
    if not local_path.exists():
        local_path.parent.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        local_path.write_bytes(urllib.request.urlopen(req, timeout=45).read())
    sha = hashlib.sha256(local_path.read_bytes()).hexdigest()
    return local_path, sha


def load_halo_maps() -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    entrez_to_sym: dict[str, str] = {}
    with GENAGE_CSV.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            eid = (row.get("entrez gene id") or "").strip()
            sym = (row.get("symbol") or "").strip()
            if eid and sym:
                entrez_to_sym[eid] = sym
    with CELLAGE_TSV.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            eid = (row.get("Entrez ID") or "").strip()
            sym = (row.get("Gene symbol") or "").strip()
            if eid and sym and eid not in entrez_to_sym:
                entrez_to_sym[eid] = sym
    sym_to_entrez = {sym.upper(): eid for eid, sym in entrez_to_sym.items()}
    ens_to_entrez: dict[str, str] = {}
    if OPENTARGETS_TSV.exists():
        with OPENTARGETS_TSV.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                eid = (row.get("entrez") or "").strip()
                ens = (row.get("ensembl_id") or "").strip()
                if eid in entrez_to_sym and ens:
                    ens_to_entrez[ens] = eid
    return entrez_to_sym, sym_to_entrez, ens_to_entrez


def read_xlsx_sheet(path: pathlib.Path, sheet_xml: str) -> list[dict[str, str]]:
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        sst: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sst = [
                "".join(t.text or "" for t in si.findall(".//m:t", ns))
                for si in ET.fromstring(zf.read("xl/sharedStrings.xml")).findall("m:si", ns)
            ]
        root = ET.fromstring(zf.read(sheet_xml))
        rows: list[dict[str, str]] = []
        for r in root.findall(".//m:sheetData/m:row", ns):
            vals: dict[str, str] = {}
            for c in r.findall("m:c", ns):
                ref = "".join(ch for ch in c.attrib["r"] if ch.isalpha())
                t = c.attrib.get("t")
                v = c.find("m:v", ns)
                vals[ref] = "" if v is None else (sst[int(v.text)] if t == "s" else (v.text or ""))
            rows.append(vals)
        return rows


def to_float(raw: str | None) -> float | None:
    if not raw:
        return None
    s = raw.strip()
    if not s or s.lower() in ("na", "ns", "nan"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def main() -> None:
    entrez_to_sym, sym_to_entrez, ens_to_entrez = load_halo_maps()
    peters_path, peters_sha = ensure_file(PETERS_URL, SCRATCH / "peters2015_MOESM436.xlsx")
    yama_path, yama_sha = ensure_file(YAMAMOTO_URL, SCRATCH / "yamamoto2022_MOESM3.xlsx")
    print(f"Peters 2015 sha256:   {peters_sha}")
    print(f"Yamamoto 2022 sha256: {yama_sha}")

    # 1. Parse Peters et al. 2015 (N=14,983 human whole blood + brain & immune replication)
    peters_by_eid: dict[str, dict[str, Any]] = {}
    p_rows = read_xlsx_sheet(peters_path, "xl/worksheets/sheet1.xml")
    for row in p_rows[3:]:
        eid = (row.get("E") or "").strip()
        sym_raw = (row.get("F") or "").strip().upper()
        if eid not in entrez_to_sym:
            eid = sym_to_entrez.get(sym_raw, "")
        if not eid:
            continue
        meta_z = to_float(row.get("R"))
        meta_p = to_float(row.get("T"))
        replicated = (row.get("C") == "y" and row.get("D") == "y")
        if meta_z is None:
            continue

        # Keep strongest probe if gene appears on multiple rows
        prev = peters_by_eid.get(eid)
        if prev is not None and (prev["replicated"], abs(prev["blood_meta_z"])) >= (replicated, abs(meta_z)):
            continue

        if replicated:
            blood_dir = "replicated_up" if meta_z > 0 else "replicated_down"
        elif meta_p is not None and meta_p < 0.05:
            blood_dir = "nominal_up" if meta_z > 0 else "nominal_down"
        else:
            blood_dir = "not_sig"

        brain_hits: list[tuple[str, str]] = []
        for region, eff_col, p_col in (("cerebellum", "W", "Y"), ("frontal_cortex", "AB", "AD")):
            ev = to_float(row.get(eff_col))
            pv = to_float(row.get(p_col))
            if ev is not None and pv is not None and pv < 0.05:
                brain_hits.append((region, "up" if ev > 0 else "down"))
        brain_dirs = {d for _, d in brain_hits}
        brain_dir = (
            "mixed" if len(brain_dirs) > 1
            else (next(iter(brain_dirs)) if brain_dirs else "")
        )

        immune_hits: list[str] = []
        for label, eff_col, p_col in (
            ("CD4+", "AG", "AH"),
            ("CD8+", "AK", "AM"),
            ("CD14+ monocytes", "AP", "AQ"),
            ("PBMCs", "BD", "BE"),
        ):
            ev = to_float(row.get(eff_col))
            pv = to_float(row.get(p_col))
            if ev is not None and pv is not None and pv < 0.05:
                immune_hits.append(f"{label}({'+' if ev > 0 else '-'})")

        peters_by_eid[eid] = {
            "replicated": replicated,
            "blood_direction": blood_dir,
            "blood_meta_z": meta_z,
            "blood_meta_p": meta_p,
            "brain_direction": brain_dir,
            "brain_regions": [f"{reg}({d})" for reg, d in brain_hits],
            "immune_subsets": immune_hits,
        }

    # 2. Parse Yamamoto et al. 2022 (GTEx V8 27 tissues: S3 heteroscedasticity + S4 age_r2)
    het_by_eid: dict[str, list[str]] = {}
    s3_rows = read_xlsx_sheet(yama_path, "xl/worksheets/sheet3.xml")
    for row in s3_rows[2:]:
        sym_raw = (row.get("B") or "").strip().upper()
        eid = sym_to_entrez.get(sym_raw, "")
        tissue = (row.get("A") or "").strip()
        if eid and tissue:
            het_by_eid.setdefault(eid, []).append(tissue)

    gtex_r2_by_eid: dict[str, dict[str, float]] = {}
    s4_rows = read_xlsx_sheet(yama_path, "xl/worksheets/sheet4.xml")
    for row in s4_rows[2:]:
        ens = (row.get("B") or "").strip()
        sym_raw = (row.get("C") or "").strip().upper()
        eid = ens_to_entrez.get(ens) or sym_to_entrez.get(sym_raw, "")
        tissue = (row.get("A") or "").strip()
        ar2 = to_float(row.get("F"))
        if eid and tissue and ar2 is not None and ar2 > 0:
            bucket = gtex_r2_by_eid.setdefault(eid, {})
            if tissue not in bucket or ar2 > bucket[tissue]:
                bucket[tissue] = ar2

    all_eids = sorted(set(peters_by_eid) | set(gtex_r2_by_eid) | set(het_by_eid), key=int)
    rows: list[dict[str, Any]] = []
    rep_up = rep_down = brain_cnt = gtex_cnt = het_cnt = 0
    for eid in all_eids:
        pt = peters_by_eid.get(eid)
        gtex = gtex_r2_by_eid.get(eid, {})
        hets = sorted(set(het_by_eid.get(eid, [])))

        if pt:
            if pt["blood_direction"] == "replicated_up":
                rep_up += 1
            elif pt["blood_direction"] == "replicated_down":
                rep_down += 1
            if pt["brain_direction"]:
                brain_cnt += 1
        if gtex:
            gtex_cnt += 1
        if hets:
            het_cnt += 1

        top_tissues = sorted(gtex.items(), key=lambda kv: (-kv[1], kv[0]))
        max_r2 = top_tissues[0][1] if top_tissues else None
        top_str = "|".join(f"{t.replace('_', ' ')}:{v:.3f}" for t, v in top_tissues[:4])

        rows.append(
            {
                "entrez": eid,
                "symbol": entrez_to_sym[eid],
                "blood_direction": pt["blood_direction"] if pt else "",
                "blood_meta_z": f"{pt['blood_meta_z']:.3f}" if pt else "",
                "blood_meta_p": f"{pt['blood_meta_p']:.3e}" if (pt and pt["blood_meta_p"] is not None) else "",
                "brain_direction": pt["brain_direction"] if pt else "",
                "brain_regions": "|".join(pt["brain_regions"]) if pt else "",
                "immune_subsets": "|".join(pt["immune_subsets"]) if pt else "",
                "gtex_age_tissue_count": len(top_tissues),
                "gtex_max_age_r2": f"{max_r2:.4f}" if max_r2 is not None else "",
                "gtex_top_tissues": top_str,
                "age_heteroscedasticity": "YES" if hets else "NO",
                "het_tissues": "|".join(t.replace("_", " ") for t in hets[:4]),
            }
        )

    fields = [
        "entrez",
        "symbol",
        "blood_direction",
        "blood_meta_z",
        "blood_meta_p",
        "brain_direction",
        "brain_regions",
        "immune_subsets",
        "gtex_age_tissue_count",
        "gtex_max_age_r2",
        "gtex_top_tissues",
        "age_heteroscedasticity",
        "het_tissues",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    out_sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    print(f"Wrote {len(rows)} rows to {OUT_TSV} (sha256={out_sha})")
    print(
        f"Summary: blood_replicated_up={rep_up}, blood_replicated_down={rep_down}, "
        f"brain_sig={brain_cnt}, gtex_age_r2_genes={gtex_cnt}, heteroscedastic={het_cnt}"
    )


if __name__ == "__main__":
    main()
