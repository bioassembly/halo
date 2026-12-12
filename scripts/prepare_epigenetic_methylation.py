"""Build pinned CC BY human DNA methylation aging & mortality CpG table for HALO.

Joins two verbatim-verified open-license epigenomic aging datasets onto HALO's 1,060
human aging genes using exact NCBI Gene IDs / HGNC symbols (zero external deps):

1. Bernabeu et al. (2023, Genome Medicine 15:12, doi:10.1186/s13073-023-01161-y,
   CC BY 4.0) N=18,413 Generation Scotland cohort:
   - Table S1: Top 10,000 epigenome-wide significant linear CpG-age associations (p < 3.6e-8)
   - Table S2: Top 10,000 epigenome-wide significant non-linear CpG^2-age associations (p < 3.6e-8)
   - Table S4: Epigenome-wide significant all-cause mortality CpGs (coxme relatedness-adjusted, p < 3.6e-8)
   - Table S8: cAge elastic-net chronological clock predictor CpG weights

2. Horvath (2013, Genome Biology 14:R115, doi:10.1186/gb-2013-14-10-r115,
   CC BY 2.0) 353-CpG pan-tissue human epigenetic clock (Additional File 3):
   - Exact CpG marker, NCBI Gene_ID, HGNC symbol, and elastic-net coefficient.

Output:
  data/sources/epigenetic_methylation.tsv
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_TSV = ROOT / "data" / "sources" / "epigenetic_methylation.tsv"

BERNABEU_URL = (
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-023-01161-y/"
    "MediaObjects/13073_2023_1161_MOESM4_ESM.xlsx"
)
HORVATH_URL = (
    "https://static-content.springer.com/esm/art%3A10.1186%2Fgb-2013-14-10-r115/"
    "MediaObjects/13059_2013_3156_MOESM3_ESM.csv"
)

XNS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def _load_halo_genes() -> tuple[dict[str, str], dict[str, tuple[str, str]]]:
    by_entrez: dict[str, str] = {}
    by_sym: dict[str, tuple[str, str]] = {}
    with (ROOT / "data" / "sources" / "genage_human.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            eid = row["entrez gene id"].strip()
            sym = row["symbol"].strip()
            if eid and sym:
                by_entrez[eid] = sym
                by_sym[sym.upper()] = (eid, sym)
    with (ROOT / "data" / "sources" / "cellage3.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            eid = row["Entrez ID"].strip()
            sym = row["Gene symbol"].strip()
            if eid and sym:
                by_entrez.setdefault(eid, sym)
                by_sym.setdefault(sym.upper(), (eid, sym))
    return by_entrez, by_sym


def _ensure_file(path: Path, url: str) -> bytes:
    if path.is_file() and path.stat().st_size > 10000:
        return path.read_bytes()
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 HALO-prepare/1.0"})
    raw = urllib.request.urlopen(req, timeout=60).read()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)
    return raw


def _read_xlsx_sheets(xlsx_path: Path, target_sheets: tuple[str, ...]) -> dict[str, list[list[str]]]:
    ns = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    out: dict[str, list[list[str]]] = {}
    with zipfile.ZipFile(xlsx_path) as zf:
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        sst: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sst_xml = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sst_xml.findall("x:si", ns):
                sst.append("".join(t.text or "" for t in si.iter(f"{XNS}t")))
        sheet_paths: dict[str, str] = {}
        for sh in wb.findall(".//x:sheet", ns):
            rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            tgt = "xl/" + rid_to_target[rid].lstrip("/")
            if tgt.startswith("xl/xl/"):
                tgt = tgt[3:]
            sheet_paths[sh.attrib["name"]] = tgt

        for name in target_sheets:
            rows: list[list[str]] = []
            with zf.open(sheet_paths[name]) as sf:
                for _, elem in ET.iterparse(sf, events=("end",)):
                    if elem.tag == f"{XNS}row":
                        vals: list[str] = []
                        for c in elem:
                            t = c.attrib.get("t")
                            v = c.find(f"{XNS}v")
                            if v is None:
                                is_el = c.find(f"{XNS}is")
                                vals.append("".join(x.text or "" for x in is_el.iter()) if is_el is not None else "")
                            elif t == "s":
                                vals.append(sst[int(v.text)])
                            else:
                                vals.append(v.text or "")
                        if any(vals):
                            rows.append(vals)
                        elem.clear()
            out[name] = rows
    return out


def _float_or_none(val: str) -> float | None:
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate data/sources/epigenetic_methylation.tsv")
    parser.add_argument("--cache-dir", type=Path, default=ROOT / ".cache" / "epigenetics")
    args = parser.parse_args()

    by_entrez, by_sym = _load_halo_genes()
    bern_path = args.cache_dir / "bernabeu2023_moesm4.xlsx"
    horv_path = args.cache_dir / "horvath2013_moesm3.csv"

    bern_bytes = _ensure_file(bern_path, BERNABEU_URL)
    horv_bytes = _ensure_file(horv_path, HORVATH_URL)
    bern_sha = hashlib.sha256(bern_bytes).hexdigest()
    horv_sha = hashlib.sha256(horv_bytes).hexdigest()

    # 1. Parse Horvath 2013 pan-tissue 353-CpG clock
    horvath_by_entrez: dict[str, list[tuple[str, float]]] = defaultdict(list)
    with horv_path.open(encoding="latin-1") as fh:
        next(fh)
        next(fh)
        for row in csv.DictReader(fh):
            cpg = (row.get("CpGmarker") or "").strip()
            if not cpg.startswith("cg"):
                continue
            coef = _float_or_none(row.get("CoefficientTraining", ""))
            if coef is None:
                continue
            eid = (row.get("Gene_ID") or "").strip()
            sym = (row.get("Symbol") or "").strip().upper()
            matched_eid: str | None = None
            if eid in by_entrez:
                matched_eid = eid
            elif sym in by_sym:
                matched_eid = by_sym[sym][0]
            if matched_eid:
                horvath_by_entrez[matched_eid].append((cpg, coef))

    # 2. Parse Bernabeu 2023 S1, S2, S4, S8
    sheets = _read_xlsx_sheets(bern_path, ("S1", "S2", "S4", "S8"))

    # S8: cAge elastic net CpG set (strip "_2" quadratic suffix to base CpG ID)
    cage_cpgs: set[str] = set()
    for row in sheets["S8"][2:]:
        if row and row[0].startswith("cg"):
            cage_cpgs.add(row[0].split("_")[0])

    # S1: Linear CpG-age EWAS (p < 3.6e-8; positive Beta = hypermethylated with age, e.g. ELOVL2)
    linear_by_entrez: dict[str, list[tuple[str, float]]] = defaultdict(list)
    s1_hdr_idx = next(i for i, r in enumerate(sheets["S1"][:5]) if r and r[0] == "CpG")
    for row in sheets["S1"][s1_hdr_idx + 1 :]:
        if len(row) < 5 or not row[0].startswith("cg"):
            continue
        cpg = row[0].strip()
        beta = _float_or_none(row[4])
        if beta is None:
            continue
        genes = {g.strip().upper() for g in row[3].split(";") if g.strip() and g.strip() != "NA"}
        for g in genes:
            if g in by_sym:
                linear_by_entrez[by_sym[g][0]].append((cpg, beta))

    # S2: Non-linear CpG^2-age EWAS (p < 3.6e-8)
    nonlinear_by_entrez: dict[str, list[tuple[str, float]]] = defaultdict(list)
    s2_hdr_idx = next(i for i, r in enumerate(sheets["S2"][:5]) if r and r[0] == "CpG")
    for row in sheets["S2"][s2_hdr_idx + 1 :]:
        if len(row) < 8 or not row[0].startswith("cg"):
            continue
        cpg = row[0].strip()
        beta2 = _float_or_none(row[7])
        if beta2 is None:
            continue
        genes = {g.strip().upper() for g in row[3].split(";") if g.strip() and g.strip() != "NA"}
        for g in genes:
            if g in by_sym:
                nonlinear_by_entrez[by_sym[g][0]].append((cpg, beta2))

    # S4: All-cause mortality EWAS (relatedness-adjusted coxme, p < 3.6e-8)
    mortality_by_entrez: dict[str, list[tuple[str, float, float]]] = defaultdict(list)
    s4_hdr_idx = next(i for i, r in enumerate(sheets["S4"][:5]) if r and r[0] == "CpG")
    for row in sheets["S4"][s4_hdr_idx + 1 :]:
        if len(row) < 8 or not row[0].startswith("cg"):
            continue
        cpg = row[0].strip()
        loghr = _float_or_none(row[4])
        hr = _float_or_none(row[7])
        if loghr is None or hr is None:
            continue
        genes = {g.strip().upper() for g in row[3].split(";") if g.strip() and g.strip() != "NA"}
        for g in genes:
            if g in by_sym:
                mortality_by_entrez[by_sym[g][0]].append((cpg, loghr, hr))

    all_entrez = sorted(
        set(horvath_by_entrez) | set(linear_by_entrez) | set(nonlinear_by_entrez) | set(mortality_by_entrez),
        key=lambda e: int(e),
    )

    out_rows: list[list[str | int]] = []
    for eid in all_entrez:
        sym = by_entrez[eid]
        lin = linear_by_entrez.get(eid, [])
        nlin = nonlinear_by_entrez.get(eid, [])
        mort = mortality_by_entrez.get(eid, [])
        horv = horvath_by_entrez.get(eid, [])

        # Deduplicate CpG IDs per gene keeping strongest absolute effect
        lin_map: dict[str, float] = {}
        for cpg, b in lin:
            if cpg not in lin_map or abs(b) > abs(lin_map[cpg]):
                lin_map[cpg] = b
        nlin_map: dict[str, float] = {}
        for cpg, b2 in nlin:
            if cpg not in nlin_map or abs(b2) > abs(nlin_map[cpg]):
                nlin_map[cpg] = b2
        mort_map: dict[str, tuple[float, float]] = {}
        for cpg, lhr, hr in mort:
            if cpg not in mort_map or abs(lhr) > abs(mort_map[cpg][0]):
                mort_map[cpg] = (lhr, hr)
        horv_map: dict[str, float] = {}
        for cpg, coef in horv:
            horv_map[cpg] = coef

        lin_dir = ""
        top_lin = ""
        if lin_map:
            pos = sum(1 for v in lin_map.values() if v > 0)
            neg = sum(1 for v in lin_map.values() if v < 0)
            lin_dir = "hypermethylated" if (pos and not neg) else "hypomethylated" if (neg and not pos) else "mixed"
            best_cpg, best_b = max(lin_map.items(), key=lambda kv: abs(kv[1]))
            top_lin = f"{best_cpg}:{best_b:+.2f}"

        top_nlin = ""
        if nlin_map:
            best_cpg, best_b2 = max(nlin_map.items(), key=lambda kv: abs(kv[1]))
            top_nlin = f"{best_cpg}:{best_b2:+.2f}"

        top_mort = ""
        max_abs_lhr = ""
        if mort_map:
            best_cpg, (best_lhr, best_hr) = max(mort_map.items(), key=lambda kv: abs(kv[1][0]))
            top_mort = f"{best_cpg}:HR={best_hr:.2f}"
            max_abs_lhr = f"{abs(best_lhr):.4f}"

        horv_str = "|".join(f"{cpg}:{coef:+.4f}" for cpg, coef in sorted(horv_map.items(), key=lambda kv: -abs(kv[1])))

        gene_cpgs = set(lin_map) | set(nlin_map) | set(mort_map)
        cage_hits = sorted(cpg for cpg in gene_cpgs if cpg in cage_cpgs)

        if mort_map:
            tier = "mortality_ewas"
        elif horv_map or cage_hits:
            tier = "clock_cpg"
        elif lin_map:
            tier = "linear_age_ewas"
        else:
            tier = "nonlinear_age_ewas"

        out_rows.append([
            eid,
            sym,
            tier,
            len(lin_map),
            lin_dir,
            top_lin,
            len(nlin_map),
            top_nlin,
            len(mort_map),
            top_mort,
            max_abs_lhr,
            horv_str,
            len(cage_hits),
            "|".join(cage_hits[:5]),
        ])

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_TSV.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "entrez", "symbol", "epigenetic_tier",
            "linear_age_cpgs", "linear_direction", "top_linear_cpg",
            "nonlinear_age_cpgs", "top_nonlinear_cpg",
            "mortality_cpgs", "top_mortality_cpg", "mortality_max_abs_loghr",
            "horvath_cpgs", "cage_clock_count", "cage_clock_cpgs",
        ])
        writer.writerows(out_rows)

    out_sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    print(f"Wrote {len(out_rows)} rows to {OUT_TSV}")
    print(f"OUT sha256:      {out_sha}")
    print(f"Bernabeu sha256: {bern_sha}")
    print(f"Horvath sha256:  {horv_sha}")
    print("Tier breakdown:", {
        t: sum(1 for r in out_rows if r[2] == t)
        for t in ("mortality_ewas", "clock_cpg", "linear_age_ewas", "nonlinear_age_ewas")
    })
    print("Horvath 2013 genes:", sum(1 for r in out_rows if r[11]))
    print("Bernabeu cAge clock genes:", sum(1 for r in out_rows if int(r[12]) > 0))
    print("Linear EWAS genes:", sum(1 for r in out_rows if int(r[3]) > 0))
    print("Non-linear EWAS genes:", sum(1 for r in out_rows if int(r[6]) > 0))
    print("Mortality EWAS genes:", sum(1 for r in out_rows if int(r[8]) > 0))


if __name__ == "__main__":
    main()
