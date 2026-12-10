"""Prepare CC BY 4.0 human causal aging genetics table across three peer-reviewed studies.

Integrates strictly human genetic aging evidence (zero model-organism conflation), all
under verified Creative Commons Attribution 4.0 (CC BY 4.0) licenses:

1. Timmers et al. (2020), Nature Communications (doi:10.1038/s41467-020-17312-3, CC BY 4.0):
   Multivariate human aging GWAS (>1M genomes: healthspan, parental lifespan, longevity)
   SMR-HEIDI Mendelian randomization (Supplementary Data 5 & 6), separating damaging vs
   adaptive/compensatory age-related expression shifts.
2. McCartney et al. (2021), Genome Biology (doi:10.1186/s13059-021-02398-9, CC BY 4.0):
   DNA methylation aging-clock GWAS (N=34,710 across 28 cohorts; GrimAge, PhenoAge,
   Hannum, Horvath IEAA, DNAm PAI-1), gene-level MAGMA (Table S10) and Bayesian mQTL
   colocalization PP.H4 >= 0.80 (Table S12), excluding blood granulocyte proportion.
3. Morseburg et al. (2025), npj Aging (doi:10.1038/s41514-025-00205-4, CC BY 4.0):
   UK Biobank proteomic biological age acceleration GWAS-to-Genes prioritization (ST6)
   and rare-variant coding ExWAS burden (ST9, honestly tagged as exploratory nominal
   p < 0.05 because no single gene passed exome-wide Bonferroni correction).

Writes: data/sources/causal_aging_genetics.tsv
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OT_FILE = SOURCES / "opentargets_targets.tsv"
OUT_PATH = SOURCES / "causal_aging_genetics.tsv"

URLS = {
    "timmers_moesm8": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-17312-3/"
        "MediaObjects/41467_2020_17312_MOESM8_ESM.xlsx"
    ),
    "timmers_moesm9": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-17312-3/"
        "MediaObjects/41467_2020_17312_MOESM9_ESM.xlsx"
    ),
    "mccartney_moesm2": (
        "https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-021-02398-9/"
        "MediaObjects/13059_2021_2398_MOESM2_ESM.xlsx"
    ),
    "morseburg_moesm2": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41514-025-00205-4/"
        "MediaObjects/41514_2025_205_MOESM2_ESM.xlsx"
    ),
}

NS = {
    "s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}

CLOCK_MAP = {
    "grimage": "GrimAge",
    "grimage acceleration": "GrimAge",
    "phenoage": "PhenoAge",
    "phenoage acceleration": "PhenoAge",
    "hannum": "Hannum",
    "hannumage": "Hannum",
    "hannum age acceleration": "Hannum",
    "ieaa": "Horvath IEAA",
    "intrinsic epigenetic age acceleration": "Horvath IEAA",
    "pai1": "DNAm PAI-1",
    "dnam pai1": "DNAm PAI-1",
    "plasminogen activator inhibitor-1": "DNAm PAI-1",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_file(cache_dir: Path, filename: str, url: str) -> Path:
    path = cache_dir / filename
    if not path.exists():
        cache_dir.mkdir(parents=True, exist_ok=True)
        print(f"Downloading {url} -> {path}")
        req = urllib.request.Request(url, headers={"User-Agent": "HALO-Aging-Atlas/1.0"})
        with urllib.request.urlopen(req, timeout=60) as resp, path.open("wb") as out:
            out.write(resp.read())
    return path


def read_xlsx_sheets(path: Path, wanted: set[str]) -> dict[str, list[list[str]]]:
    result: dict[str, list[list[str]]] = {}
    with zipfile.ZipFile(path) as zf:
        ss: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("s:si", NS):
                ss.append("".join(t.text or "" for t in si.findall(".//s:t", NS)))
        rels = {
            rel.attrib["Id"]: rel.attrib["Target"]
            for rel in ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        }
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        for sh in wb.findall(".//s:sheet", NS):
            name = sh.attrib["name"]
            if name not in wanted:
                continue
            rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            target = "xl/" + rels[rid].lstrip("/")
            rows: list[list[str]] = []
            for r in ET.fromstring(zf.read(target)).findall(".//s:sheetData/s:row", NS):
                vals: list[str] = []
                for c in r.findall("s:c", NS):
                    t = c.attrib.get("t")
                    v = c.find("s:v", NS)
                    if v is None:
                        vals.append("")
                    elif t == "s":
                        vals.append(ss[int(v.text or "0")])
                    else:
                        vals.append(v.text or "")
                rows.append(vals)
            result[name] = rows
    return result


def parse_float(val: str) -> float | None:
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def norm_clock(raw: str) -> str | None:
    key = " ".join((raw or "").strip().lower().split())
    if "gran" in key:
        return None
    if key in CLOCK_MAP:
        return CLOCK_MAP[key]
    for k, label in CLOCK_MAP.items():
        if k in key:
            return label
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare CC BY 4.0 causal aging genetics table for HALO.")
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path("/tmp/halo-causal-cache"),
        help="Directory for downloaded CC BY 4.0 source workbooks.",
    )
    args = parser.parse_args()

    halo_by_sym: dict[str, tuple[str, str]] = {}
    with OT_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            halo_by_sym[row["symbol"].upper()] = (row["entrez"], row["symbol"])

    f_t8 = ensure_file(args.cache_dir, "timmers2020_MOESM8.xlsx", URLS["timmers_moesm8"])
    f_t9 = ensure_file(args.cache_dir, "timmers2020_MOESM9.xlsx", URLS["timmers_moesm9"])
    f_mc = ensure_file(args.cache_dir, "mccartney2021_MOESM2.xlsx", URLS["mccartney_moesm2"])
    f_mo = ensure_file(args.cache_dir, "npj_aging_2025_supp.xlsx", URLS["morseburg_moesm2"])

    for label, fp in [("timmers_moesm8", f_t8), ("timmers_moesm9", f_t9), ("mccartney_moesm2", f_mc), ("morseburg_moesm2", f_mo)]:
        print(f"Archive {label}: sha256={sha256_file(fp)}")

    records: dict[str, dict] = {}

    def slot(sym_upper: str) -> dict:
        entrez, canonical = halo_by_sym[sym_upper]
        if sym_upper not in records:
            records[sym_upper] = {
                "entrez": entrez,
                "symbol": canonical,
                "smr_mode": "",
                "smr_z": None,
                "smr_p": None,
                "smr_fdr": None,
                "heidi_p": None,
                "smr_direction": "",
                "smr_tissues": set(),
                "age_expr_dir": "",
                "age_shift_role": "",
                "epigenetic_clocks": set(),
                "epigenetic_best_p": None,
                "epigenetic_mqtl_pph4": None,
                "proteomic_g2g_rank": None,
                "proteomic_g2g_score": None,
                "proteomic_g2g_signal": "",
                "proteomic_g2g_qtl": "",
                "exwas_beta": None,
                "exwas_p": None,
                "exwas_mask": "",
            }
        return records[sym_upper]

    # 1. Timmers 2020 MOESM8 (SMR-HEIDI Cis & Trans)
    t8 = read_xlsx_sheets(f_t8, {"Supplementary Data 5 - Cis", "Supplementary Data 5 - Trans"})
    for sname, mode in [("Supplementary Data 5 - Cis", "Cis"), ("Supplementary Data 5 - Trans", "Trans")]:
        rows = t8.get(sname, [])
        for r in rows[2:]:
            if len(r) < 13:
                continue
            sym = r[3].strip().upper()
            if sym not in halo_by_sym:
                continue
            smr_z = parse_float(r[6])
            smr_p = parse_float(r[7])
            smr_fdr = parse_float(r[8])
            heidi_p = parse_float(r[9])
            if smr_z is None or smr_p is None:
                continue
            if smr_fdr is not None and smr_fdr >= 0.05:
                continue
            # For cis eQTLs require HEIDI non-heterogeneity P > 0.01 (per Timmers 2020)
            if mode == "Cis" and heidi_p is not None and heidi_p <= 0.01:
                continue
            rec = slot(sym)
            tissue = r[12].strip()
            if tissue:
                rec["smr_tissues"].add(tissue)
            # Keep strongest SMR signal (prefer Cis over Trans, then smallest p-value)
            better = (
                rec["smr_p"] is None
                or (mode == "Cis" and rec["smr_mode"] != "Cis")
                or (mode == rec["smr_mode"] and smr_p < rec["smr_p"])
            )
            if better:
                rec["smr_mode"] = mode
                rec["smr_z"] = smr_z
                rec["smr_p"] = smr_p
                rec["smr_fdr"] = smr_fdr
                rec["heidi_p"] = heidi_p
                rec["smr_direction"] = "protective_higher_expr" if smr_z > 0 else "damaging_higher_expr"

    # 1b. Timmers 2020 MOESM9 (SMR vs Age-related expression -> damaging vs adaptive shift)
    t9 = read_xlsx_sheets(f_t9, {"Supplementary Data 6"}).get("Supplementary Data 6", [])
    for r in t9[3:]:
        if len(r) < 7:
            continue
        sym = r[1].strip().upper()
        if sym not in halo_by_sym:
            continue
        smr_sign = r[3].strip()
        # Use meta-analysis if available, otherwise discovery
        age_dir = (r[9].strip() if len(r) > 9 and r[9].strip() in ("+", "-") else r[5].strip())
        age_p = parse_float(r[10] if len(r) > 10 and r[10].strip() else r[6])
        if smr_sign not in ("+", "-") or age_dir not in ("+", "-"):
            continue
        if age_p is not None and age_p >= 0.05:
            continue
        rec = slot(sym)
        if not rec["smr_direction"]:
            rec["smr_mode"] = r[2].strip() or "SMR"
            rec["smr_direction"] = "protective_higher_expr" if smr_sign == "+" else "damaging_higher_expr"
        rec["age_expr_dir"] = "up_with_age" if age_dir == "+" else "down_with_age"
        # Same sign = age change moves in pro-survival direction (adaptive); opposite = damaging
        rec["age_shift_role"] = "adaptive_shift" if smr_sign == age_dir else "damaging_shift"

    # 2. McCartney 2021 MOESM2 (Table_S10 MAGMA & Table_S12 mQTL colocalization)
    mc = read_xlsx_sheets(f_mc, {"Table_S10_Significant_Genes", "Table_S12_mQTL_Colocalization"})
    for r in mc.get("Table_S10_Significant_Genes", [])[2:]:
        if len(r) < 12:
            continue
        clock = norm_clock(r[1])
        if not clock:
            continue
        sym = r[11].strip().upper()
        if sym not in halo_by_sym:
            continue
        pval = parse_float(r[10])
        rec = slot(sym)
        rec["epigenetic_clocks"].add(clock)
        if pval is not None and (rec["epigenetic_best_p"] is None or pval < rec["epigenetic_best_p"]):
            rec["epigenetic_best_p"] = pval

    for r in mc.get("Table_S12_mQTL_Colocalization", [])[4:]:
        if len(r) < 12:
            continue
        clock = norm_clock(r[0])
        if not clock:
            continue
        pph4 = parse_float(r[8])
        if pph4 is None or pph4 < 0.80:
            continue
        raw_genes = r[11].replace(";", ",").split(",")
        for g in raw_genes:
            sym = g.strip().upper()
            if sym not in halo_by_sym:
                continue
            rec = slot(sym)
            rec["epigenetic_clocks"].add(clock)
            if rec["epigenetic_mqtl_pph4"] is None or pph4 > rec["epigenetic_mqtl_pph4"]:
                rec["epigenetic_mqtl_pph4"] = pph4

    # 3. Morseburg 2025 npj Aging (ST6 G2G & ST9 ExWAS nominal p < 0.05)
    mo = read_xlsx_sheets(f_mo, {"ST6 G2G scores", "ST9 ExWAS"})
    for r in mo.get("ST6 G2G scores", [])[2:]:
        if len(r) < 10:
            continue
        sym = r[0].strip().upper()
        if sym not in halo_by_sym:
            continue
        rank = int(float(r[5])) if parse_float(r[5]) is not None else None
        score = parse_float(r[6])
        if score is None or score <= 0:
            continue
        signal = r[7].strip()
        qtl_parts = [x.strip() for x in (r[8], r[9]) if x.strip() and x.strip().upper() != "NA"]
        rec = slot(sym)
        if rec["proteomic_g2g_score"] is None or (score is not None and score > rec["proteomic_g2g_score"]):
            rec["proteomic_g2g_rank"] = rank
            rec["proteomic_g2g_score"] = score
            rec["proteomic_g2g_signal"] = signal
            rec["proteomic_g2g_qtl"] = "|".join(qtl_parts)

    ex_rows = mo.get("ST9 ExWAS", [])
    if len(ex_rows) > 2:
        hdr = ex_rows[1]
        si = hdr.index("SYMBOL")
        pi = hdr.index("P_BOLT_LMM_INF")
        bi = hdr.index("BETA")
        mi = hdr.index("MASK")
        for r in ex_rows[2:]:
            if len(r) <= max(si, pi, bi, mi):
                continue
            sym = r[si].strip().upper()
            if sym not in halo_by_sym:
                continue
            p = parse_float(r[pi])
            b = parse_float(r[bi])
            if p is None or b is None or p >= 0.05:
                continue
            rec = slot(sym)
            if rec["exwas_p"] is None or p < rec["exwas_p"]:
                rec["exwas_p"] = p
                rec["exwas_beta"] = b
                rec["exwas_mask"] = r[mi].strip()

    fieldnames = [
        "entrez", "symbol", "evidence_tier", "study_count",
        "smr_mode", "smr_z", "smr_p", "smr_fdr", "heidi_p", "smr_direction", "smr_tissues",
        "age_expr_dir", "age_shift_role",
        "epigenetic_clocks", "epigenetic_best_p", "epigenetic_mqtl_pph4",
        "proteomic_g2g_rank", "proteomic_g2g_score", "proteomic_g2g_signal", "proteomic_g2g_qtl",
        "exwas_beta", "exwas_p", "exwas_mask",
    ]

    out_rows: list[dict[str, str]] = []
    tier_counts = {"causal_mr": 0, "gwas_coloc": 0, "exploratory_exwas": 0}
    for sym in sorted(records):
        rec = records[sym]
        has_mr = bool(rec["smr_direction"])
        has_epi = bool(rec["epigenetic_clocks"])
        has_g2g = rec["proteomic_g2g_score"] is not None
        has_exwas = rec["exwas_p"] is not None
        if not (has_mr or has_epi or has_g2g or has_exwas):
            continue
        if has_mr:
            tier = "causal_mr"
        elif has_epi or has_g2g:
            tier = "gwas_coloc"
        else:
            tier = "exploratory_exwas"
        tier_counts[tier] += 1
        study_count = int(has_mr) + int(has_epi) + int(has_g2g or has_exwas)
        out_rows.append(
            {
                "entrez": rec["entrez"],
                "symbol": rec["symbol"],
                "evidence_tier": tier,
                "study_count": str(study_count),
                "smr_mode": rec["smr_mode"],
                "smr_z": f"{rec['smr_z']:.3f}" if rec["smr_z"] is not None else "",
                "smr_p": f"{rec['smr_p']:.2e}" if rec["smr_p"] is not None else "",
                "smr_fdr": f"{rec['smr_fdr']:.4f}" if rec["smr_fdr"] is not None else "",
                "heidi_p": f"{rec['heidi_p']:.4f}" if rec["heidi_p"] is not None else "",
                "smr_direction": rec["smr_direction"],
                "smr_tissues": "|".join(sorted(rec["smr_tissues"])[:4]),
                "age_expr_dir": rec["age_expr_dir"],
                "age_shift_role": rec["age_shift_role"],
                "epigenetic_clocks": "|".join(sorted(rec["epigenetic_clocks"])),
                "epigenetic_best_p": f"{rec['epigenetic_best_p']:.2e}" if rec["epigenetic_best_p"] is not None else "",
                "epigenetic_mqtl_pph4": f"{rec['epigenetic_mqtl_pph4']:.3f}" if rec["epigenetic_mqtl_pph4"] is not None else "",
                "proteomic_g2g_rank": str(rec["proteomic_g2g_rank"]) if rec["proteomic_g2g_rank"] is not None else "",
                "proteomic_g2g_score": f"{rec['proteomic_g2g_score']:.2f}" if rec["proteomic_g2g_score"] is not None else "",
                "proteomic_g2g_signal": rec["proteomic_g2g_signal"],
                "proteomic_g2g_qtl": rec["proteomic_g2g_qtl"],
                "exwas_beta": f"{rec['exwas_beta']:.3f}" if rec["exwas_beta"] is not None else "",
                "exwas_p": f"{rec['exwas_p']:.2e}" if rec["exwas_p"] is not None else "",
                "exwas_mask": rec["exwas_mask"],
            }
        )

    with OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"Wrote {len(out_rows)} HALO genes to {OUT_PATH}")
    print(f"SHA-256: {sha256_file(OUT_PATH)}")
    print("Tiers:", tier_counts)


if __name__ == "__main__":
    main()
