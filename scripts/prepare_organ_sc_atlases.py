"""Prepare HALO open-license TSVs for three CC BY 4.0 human single-cell organ aging atlases:
1. Read et al. (2024, Communications Biology, CC BY 4.0) human heart snRNA-seq + snATAC-seq aging
   (SD2 primary snRNA age DEGs, SD11 6-study 74-donor meta-analysis age DEGs, SD5 snATAC age TF motifs).
2. Whytock et al. (2024, Aging Cell, CC BY 4.0) human abdominal subcutaneous white adipose snRNA-seq aging
   (Sup Table 3 Older vs Younger DEGs across 6 clusters, Sup Table 6 waist-to-hip ratio correlations).
3. Sole-Boldo et al. (2020, Communications Biology, CC BY 4.0) human dermal fibroblast scRNA-seq aging
   (SD5 age-related DEGs across 4 fibroblast subpopulations: Sec.Ret, Pro-inf, Sec.Pap, Mes).

Pure Python standard library; updates data/sources/manifest.json with SHA-256 and exact row counts.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES_DIR = ROOT / "data" / "sources"
MANIFEST_PATH = SOURCES_DIR / "manifest.json"
SCRATCH_DEFAULT = Path(
    "/home/evernest/.gemini/antigravity-cli/brain/da4353b7-9bec-4ad3-bd43-e527ab3c845d/scratch"
)

HEART_BASE = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs42003-024-06582-y/MediaObjects/"
)
HEART_SD2_URL = HEART_BASE + "42003_2024_6582_MOESM4_ESM.csv"
HEART_SD11_URL = HEART_BASE + "42003_2024_6582_MOESM13_ESM.csv"
HEART_SD5_URL = HEART_BASE + "42003_2024_6582_MOESM7_ESM.csv"

ADIPOSE_URL = "https://ndownloader.figshare.com/files/46631584"

SKIN_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs42003-020-0922-4/MediaObjects/42003_2020_922_MOESM7_ESM.xlsx"
)

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"

SKIN_SHEETS = [
    ("Sec.Ret", "reticular_dir"),
    ("Pro-inf", "proinf_dir"),
    ("Sec.Pap", "papillary_dir"),
    ("Mes", "mesenchymal_dir"),
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _download_if_needed(url: str, filename: str) -> Path:
    cache_dir = SCRATCH_DEFAULT if SCRATCH_DEFAULT.exists() else ROOT / ".cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / filename
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "HALO-data-builder/1.5"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            dest.write_bytes(resp.read())
    return dest


def _read_xlsx_sheets(path: Path, wanted: set[str]) -> dict[str, list[list[str]]]:
    with zipfile.ZipFile(path) as zf:
        ss: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall(f"{NS}si"):
                ss.append("".join(t.text or "" for t in si.iter(f"{NS}t")))
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rmap = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        out: dict[str, list[list[str]]] = {}
        for sh in wb.iter(f"{NS}sheet"):
            name = sh.attrib["name"]
            if name not in wanted:
                continue
            tgt = "xl/" + rmap[sh.attrib[f"{REL}id"]].lstrip("/")
            if tgt.startswith("xl/xl/"):
                tgt = tgt[3:]
            rows: list[list[str]] = []
            with zf.open(tgt) as f:
                for _, elem in ET.iterparse(f, events=("end",)):
                    if elem.tag == f"{NS}row":
                        row: dict[int, str] = {}
                        for c in elem.findall(f"{NS}c"):
                            ref = c.attrib.get("r", "")
                            col = "".join(ch for ch in ref if ch.isalpha())
                            idx = 0
                            for ch in col:
                                idx = idx * 26 + (ord(ch) - 64)
                            t = c.attrib.get("t")
                            v = c.find(f"{NS}v")
                            if t == "s" and v is not None and v.text is not None:
                                val = ss[int(v.text)]
                            elif t == "inlineStr":
                                val = "".join(x.text or "" for x in c.iter(f"{NS}t"))
                            elif v is not None and v.text is not None:
                                val = v.text
                            else:
                                val = ""
                            row[idx - 1] = val
                        if row:
                            mx = max(row) + 1
                            rows.append([row.get(i, "") for i in range(mx)])
                        elem.clear()
            out[name] = rows
        return out


def _load_halo_genes() -> set[str]:
    genes: set[str] = set()
    with (SOURCES_DIR / "opentargets_validation.tsv").open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            g = (row.get("gene_symbol") or row.get("symbol") or "").strip().upper()
            if g:
                genes.add(g)
    return genes


def _sign_consensus(signs: set[str], fallback: str = "") -> str:
    if not signs:
        return fallback
    if signs == {"up"}:
        return "up"
    if signs == {"down"}:
        return "down"
    return "mixed"


def _heart_compartment(cell_type: str) -> str:
    c = cell_type.lower()
    if "cardio" in c:
        return "cardiomyocyte"
    if "fibro" in c:
        return "fibroblast"
    if any(k in c for k in ("endothel", "endocard", "perivasc", "vsm", "pericyte")):
        return "vascular"
    if any(k in c for k in ("macro", "myeloid", "t_cell", "lympho", "mast")):
        return "immune"
    if "adipo" in c:
        return "adipocyte"
    if "neuro" in c:
        return "neuronal"
    return c


def build_heart_sc_tsv(halo_genes: set[str]) -> tuple[Path, int, str, dict]:
    sd2_path = _download_if_needed(HEART_SD2_URL, "read_2024_heart_sd2.csv")
    sd11_path = _download_if_needed(HEART_SD11_URL, "read_2024_heart_sd11.csv")
    sd5_path = _download_if_needed(HEART_SD5_URL, "read_2024_heart_sd5.csv")

    records: dict[str, dict] = {}

    def _get(sym: str) -> dict:
        rec = records.get(sym)
        if rec is None:
            rec = {
                "in_primary_snrna": False,
                "in_meta_snrna": False,
                "in_snatac_motif": False,
                "rna_cts": set(),
                "atac_cts": set(),
                "rna_signs": set(),
                "comp_signs": defaultdict(set),
                "ct_best": {},
                "max_abs_coef_rna": 0.0,
                "min_qval": None,
            }
            records[sym] = rec
        return rec

    def _ingest_csv(path: Path, source_flag: str, is_rna: bool) -> None:
        with path.open(newline="", encoding="utf-8", errors="replace") as f:
            for row in csv.DictReader(f):
                sym = (row.get("gene") or "").strip().upper()
                if sym not in halo_genes:
                    continue
                ct = (row.get("cellType") or "").strip()
                if not ct:
                    continue
                try:
                    coef = float(row.get("coefficientValue") or "")
                    qval = float(row.get("q_val") or "")
                except ValueError:
                    continue
                direction = "up" if coef > 0 else ("down" if coef < 0 else "mixed")
                rec = _get(sym)
                rec[source_flag] = True
                if is_rna:
                    rec["rna_cts"].add(ct)
                    if direction in ("up", "down"):
                        rec["rna_signs"].add(direction)
                    if abs(coef) > rec["max_abs_coef_rna"]:
                        rec["max_abs_coef_rna"] = abs(coef)
                else:
                    rec["atac_cts"].add(ct)
                comp = _heart_compartment(ct)
                if direction in ("up", "down"):
                    rec["comp_signs"][comp].add(direction)
                if rec["min_qval"] is None or qval < rec["min_qval"]:
                    rec["min_qval"] = qval
                prev = rec["ct_best"].get(ct)
                rank = (qval, -abs(coef))
                if prev is None or rank < prev:
                    rec["ct_best"][ct] = rank

    _ingest_csv(sd2_path, "in_primary_snrna", True)
    _ingest_csv(sd11_path, "in_meta_snrna", True)
    _ingest_csv(sd5_path, "in_snatac_motif", False)

    out_path = SOURCES_DIR / "heart_single_cell_aging.tsv"
    fieldnames = [
        "gene_symbol",
        "in_primary_snrna",
        "in_meta_snrna",
        "in_snatac_motif",
        "n_celltypes_rna",
        "n_celltypes_atac",
        "consensus_direction",
        "cardiomyocyte_dir",
        "fibroblast_dir",
        "vascular_dir",
        "immune_dir",
        "compartments",
        "top_celltypes",
        "max_abs_coef_rna",
        "min_qval",
    ]
    rows_out: list[dict] = []
    for sym in sorted(records):
        rec = records[sym]
        if rec["rna_cts"]:
            consensus = _sign_consensus(rec["rna_signs"], fallback="mixed")
        else:
            consensus = "atac_only"
        comp_items = [
            f"{comp}:{_sign_consensus(rec['comp_signs'][comp], fallback='mixed')}"
            for comp in sorted(rec["comp_signs"])
        ]
        top_cts = [
            ct for ct, _ in sorted(rec["ct_best"].items(), key=lambda kv: (kv[1][0], kv[1][1], kv[0]))[:4]
        ]
        rows_out.append({
            "gene_symbol": sym,
            "in_primary_snrna": "1" if rec["in_primary_snrna"] else "0",
            "in_meta_snrna": "1" if rec["in_meta_snrna"] else "0",
            "in_snatac_motif": "1" if rec["in_snatac_motif"] else "0",
            "n_celltypes_rna": str(len(rec["rna_cts"])),
            "n_celltypes_atac": str(len(rec["atac_cts"])),
            "consensus_direction": consensus,
            "cardiomyocyte_dir": _sign_consensus(rec["comp_signs"].get("cardiomyocyte", set())),
            "fibroblast_dir": _sign_consensus(rec["comp_signs"].get("fibroblast", set())),
            "vascular_dir": _sign_consensus(rec["comp_signs"].get("vascular", set())),
            "immune_dir": _sign_consensus(rec["comp_signs"].get("immune", set())),
            "compartments": ";".join(comp_items),
            "top_celltypes": ";".join(top_cts),
            "max_abs_coef_rna": f"{rec['max_abs_coef_rna']:.4f}" if rec["rna_cts"] else "",
            "min_qval": f"{rec['min_qval']:.3e}" if rec["min_qval"] is not None else "",
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "primary_snrna": sum(1 for r in rows_out if r["in_primary_snrna"] == "1"),
        "meta_snrna": sum(1 for r in rows_out if r["in_meta_snrna"] == "1"),
        "snatac_motif": sum(1 for r in rows_out if r["in_snatac_motif"] == "1"),
        "cardiomyocyte_genes": sum(1 for r in rows_out if r["cardiomyocyte_dir"]),
        "fibroblast_genes": sum(1 for r in rows_out if r["fibroblast_dir"]),
        "vascular_genes": sum(1 for r in rows_out if r["vascular_dir"]),
        "immune_genes": sum(1 for r in rows_out if r["immune_dir"]),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def build_adipose_sc_tsv(halo_genes: set[str]) -> tuple[Path, int, str, dict]:
    xlsx = _download_if_needed(ADIPOSE_URL, "whytock_2024_adipose_tables.xlsx")
    sheets = _read_xlsx_sheets(xlsx, {"Sup Table 3", "Sup Table 6"})

    whr_genes: set[str] = set()
    for row in (sheets.get("Sup Table 6") or [])[2:]:
        if row and row[0].strip().upper() in halo_genes:
            whr_genes.add(row[0].strip().upper())

    st3 = sheets.get("Sup Table 3") or []
    hdr = st3[1] if len(st3) > 1 else []
    blocks = [(i, hdr[i].strip()) for i in range(len(hdr) - 5) if hdr[i + 1].strip() == "p_val"]

    records: dict[str, dict] = {}
    for row in st3[2:]:
        for idx, ct in blocks:
            if idx + 5 >= len(row):
                continue
            sym = row[idx].strip().upper()
            if sym not in halo_genes:
                continue
            try:
                lfc = float(row[idx + 2])
                padj = float(row[idx + 5])
            except ValueError:
                continue
            if not (padj < 0.05):
                continue
            direction = "up" if lfc > 0 else ("down" if lfc < 0 else "mixed")
            rec = records.get(sym)
            if rec is None:
                rec = {
                    "cts": {},
                    "n_up": 0,
                    "n_down": 0,
                    "max_abs_log2fc": 0.0,
                    "min_padj": None,
                }
                records[sym] = rec
            if ct not in rec["cts"]:
                rec["cts"][ct] = direction
                if direction == "up":
                    rec["n_up"] += 1
                elif direction == "down":
                    rec["n_down"] += 1
            if abs(lfc) > rec["max_abs_log2fc"]:
                rec["max_abs_log2fc"] = abs(lfc)
            if rec["min_padj"] is None or padj < rec["min_padj"]:
                rec["min_padj"] = padj

    out_path = SOURCES_DIR / "adipose_single_cell_aging.tsv"
    fieldnames = [
        "gene_symbol",
        "n_celltypes",
        "n_up",
        "n_down",
        "consensus_direction",
        "preadipocyte_dir",
        "adipocyte_dir",
        "stem_dir",
        "vascular_dir",
        "macrophage_dir",
        "celltypes_detail",
        "max_abs_log2fc",
        "min_padj",
        "whr_correlated",
    ]
    rows_out: list[dict] = []
    for sym in sorted(records):
        rec = records[sym]
        cts = rec["cts"]
        all_signs = {v for v in cts.values() if v in ("up", "down")}
        adip_signs = {cts[k] for k in ("Adip_1", "Adip_2") if k in cts and cts[k] in ("up", "down")}
        detail = ";".join(f"{ct}:{cts[ct]}" for ct in sorted(cts))
        rows_out.append({
            "gene_symbol": sym,
            "n_celltypes": str(len(cts)),
            "n_up": str(rec["n_up"]),
            "n_down": str(rec["n_down"]),
            "consensus_direction": _sign_consensus(all_signs, fallback="mixed"),
            "preadipocyte_dir": cts.get("Pre_Ad", ""),
            "adipocyte_dir": _sign_consensus(adip_signs),
            "stem_dir": cts.get("Stem", ""),
            "vascular_dir": cts.get("Vascular", ""),
            "macrophage_dir": cts.get("Macrophage", ""),
            "celltypes_detail": detail,
            "max_abs_log2fc": f"{rec['max_abs_log2fc']:.4f}",
            "min_padj": f"{rec['min_padj']:.3e}" if rec["min_padj"] is not None else "",
            "whr_correlated": "1" if sym in whr_genes else "0",
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "preadipocyte_genes": sum(1 for r in rows_out if r["preadipocyte_dir"]),
        "adipocyte_genes": sum(1 for r in rows_out if r["adipocyte_dir"]),
        "stem_genes": sum(1 for r in rows_out if r["stem_dir"]),
        "vascular_genes": sum(1 for r in rows_out if r["vascular_dir"]),
        "macrophage_genes": sum(1 for r in rows_out if r["macrophage_dir"]),
        "whr_correlated": sum(1 for r in rows_out if r["whr_correlated"] == "1"),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def build_skin_sc_tsv(halo_genes: set[str]) -> tuple[Path, int, str, dict]:
    xlsx = _download_if_needed(SKIN_URL, "sole_boldo_2020_sd5.xlsx")
    sheets = _read_xlsx_sheets(xlsx, {name for name, _ in SKIN_SHEETS})

    records: dict[str, dict] = {}
    for sheet_name, _col_key in SKIN_SHEETS:
        rows = sheets.get(sheet_name) or []
        for row in rows[4:]:
            for g_col, lfc_col, p_col, direction in ((0, 2, 6, "up"), (8, 10, 14, "down")):
                if len(row) <= p_col:
                    continue
                sym = row[g_col].strip().upper()
                if sym not in halo_genes:
                    continue
                try:
                    lfc = abs(float(row[lfc_col]))
                    padj = float(row[p_col])
                except ValueError:
                    continue
                rec = records.get(sym)
                if rec is None:
                    rec = {
                        "subpops": {},
                        "subpop_signs": defaultdict(set),
                        "max_abs_logfc": 0.0,
                        "min_padj": None,
                    }
                    records[sym] = rec
                rec["subpop_signs"][sheet_name].add(direction)
                if lfc > rec["max_abs_logfc"]:
                    rec["max_abs_logfc"] = lfc
                if rec["min_padj"] is None or padj < rec["min_padj"]:
                    rec["min_padj"] = padj

    out_path = SOURCES_DIR / "skin_single_cell_aging.tsv"
    fieldnames = [
        "gene_symbol",
        "n_subpops",
        "n_up",
        "n_down",
        "consensus_direction",
        "reticular_dir",
        "proinf_dir",
        "papillary_dir",
        "mesenchymal_dir",
        "subpops_detail",
        "max_abs_logfc",
        "min_padj",
        "bonferroni_sig",
    ]
    rows_out: list[dict] = []
    for sym in sorted(records):
        rec = records[sym]
        sub_dirs: dict[str, str] = {}
        n_up = 0
        n_down = 0
        all_signs: set[str] = set()
        for sheet_name, _ in SKIN_SHEETS:
            signs = rec["subpop_signs"].get(sheet_name)
            if not signs:
                continue
            d = _sign_consensus(signs, fallback="mixed")
            sub_dirs[sheet_name] = d
            all_signs.update(signs)
            if d == "up":
                n_up += 1
            elif d == "down":
                n_down += 1
        detail = ";".join(f"{name}:{sub_dirs[name]}" for name, _ in SKIN_SHEETS if name in sub_dirs)
        min_padj = rec["min_padj"]
        rows_out.append({
            "gene_symbol": sym,
            "n_subpops": str(len(sub_dirs)),
            "n_up": str(n_up),
            "n_down": str(n_down),
            "consensus_direction": _sign_consensus(all_signs, fallback="mixed"),
            "reticular_dir": sub_dirs.get("Sec.Ret", ""),
            "proinf_dir": sub_dirs.get("Pro-inf", ""),
            "papillary_dir": sub_dirs.get("Sec.Pap", ""),
            "mesenchymal_dir": sub_dirs.get("Mes", ""),
            "subpops_detail": detail,
            "max_abs_logfc": f"{rec['max_abs_logfc']:.4f}",
            "min_padj": f"{min_padj:.3e}" if min_padj is not None else "",
            "bonferroni_sig": "1" if (min_padj is not None and min_padj < 0.05) else "0",
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "reticular_genes": sum(1 for r in rows_out if r["reticular_dir"]),
        "proinf_genes": sum(1 for r in rows_out if r["proinf_dir"]),
        "papillary_genes": sum(1 for r in rows_out if r["papillary_dir"]),
        "mesenchymal_genes": sum(1 for r in rows_out if r["mesenchymal_dir"]),
        "bonferroni_sig": sum(1 for r in rows_out if r["bonferroni_sig"] == "1"),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def update_manifest(
    heart_rows: int,
    heart_sha: str,
    heart_stats: dict,
    adipose_rows: int,
    adipose_sha: str,
    adipose_stats: dict,
    skin_rows: int,
    skin_sha: str,
    skin_stats: dict,
) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    today = dt.date.today().isoformat()
    manifest["heart_single_cell_aging"] = {
        "title": "Human heart single-nucleus RNA-seq and ATAC-seq aging atlas (primary cohort and 6-study meta-analysis)",
        "publisher": "Communications Biology (Read et al. 2024; University of Washington / HuBMAP)",
        "build": "Communications Biology 2024 (SD2, SD5, SD11)",
        "release_date": "2024-08-26",
        "retrieved": today,
        "url": "https://doi.org/10.1038/s42003-024-06582-y",
        "archive_url": HEART_SD2_URL,
        "file": "heart_single_cell_aging.tsv",
        "sha256": heart_sha,
        "rows": heart_rows,
        "citation": "Read et al. (2024), Single-cell analysis of chromatin and expression reveals age- and sex-associated alterations in the human heart (Communications Biology 7:1052)",
        "doi": "10.1038/s42003-024-06582-y",
        "pmid": "39187646",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{heart_rows} HALO core aging genes with age-associated cardiac snRNA-seq DEGs or snATAC-seq TF motif "
            f"enrichment at FDR <= 0.1 ({heart_stats['primary_snrna']} primary snRNA SD2, {heart_stats['meta_snrna']} "
            f"6-study 74-donor meta-analysis SD11, {heart_stats['snatac_motif']} snATAC motif TFs SD5; "
            f"{heart_stats['cardiomyocyte_genes']} cardiomyocyte, {heart_stats['fibroblast_genes']} fibroblast, "
            f"{heart_stats['vascular_genes']} vascular, {heart_stats['immune_genes']} immune)."
        ),
    }
    manifest["adipose_single_cell_aging"] = {
        "title": "Human abdominal subcutaneous white adipose tissue single-nucleus RNA-seq aging atlas",
        "publisher": "Aging Cell (Whytock et al. 2024; AdventHealth Translational Research Institute)",
        "build": "Aging Cell 2024 (Sup Tables 3 & 6)",
        "release_date": "2024-08-14",
        "retrieved": today,
        "url": "https://doi.org/10.1111/acel.14287",
        "archive_url": ADIPOSE_URL,
        "file": "adipose_single_cell_aging.tsv",
        "sha256": adipose_sha,
        "rows": adipose_rows,
        "citation": "Whytock et al. (2024), Aging human abdominal subcutaneous white adipose tissue at single cell resolution (Aging Cell 23:e14287)",
        "doi": "10.1111/acel.14287",
        "pmid": "39141531",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{adipose_rows} HALO core aging genes with Older vs Younger snRNA-seq DEGs (p_val_adj < 0.05) across "
            f"6 human adipose cell clusters from Figshare 10.6084/m9.figshare.25155653.v1 "
            f"({adipose_stats['preadipocyte_genes']} pre-adipocytes, {adipose_stats['adipocyte_genes']} mature adipocytes, "
            f"{adipose_stats['stem_genes']} stem, {adipose_stats['vascular_genes']} vascular, "
            f"{adipose_stats['macrophage_genes']} macrophage; {adipose_stats['whr_correlated']} positively correlated with WHR)."
        ),
    }
    manifest["skin_single_cell_aging"] = {
        "title": "Human skin dermal fibroblast single-cell RNA-seq aging atlas",
        "publisher": "Communications Biology (Sole-Boldo et al. 2020; DKFZ Heidelberg)",
        "build": "Communications Biology 2020 (SD5)",
        "release_date": "2020-04-23",
        "retrieved": today,
        "url": "https://doi.org/10.1038/s42003-020-0922-4",
        "archive_url": SKIN_URL,
        "file": "skin_single_cell_aging.tsv",
        "sha256": skin_sha,
        "rows": skin_rows,
        "citation": "Sole-Boldo et al. (2020), Single-cell transcriptomes of the human skin reveal age-related loss of fibroblast priming (Communications Biology 3:188)",
        "doi": "10.1038/s42003-020-0922-4",
        "pmid": "32327715",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{skin_rows} HALO core aging genes with age-related differential expression across 4 human dermal "
            f"fibroblast subpopulations ({skin_stats['reticular_genes']} secretory-reticular, "
            f"{skin_stats['proinf_genes']} pro-inflammatory, {skin_stats['papillary_genes']} secretory-papillary, "
            f"{skin_stats['mesenchymal_genes']} mesenchymal; {skin_stats['bonferroni_sig']} Bonferroni p_val_adj < 0.05)."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    halo_genes = _load_halo_genes()
    h_path, h_rows, h_sha, h_stats = build_heart_sc_tsv(halo_genes)
    a_path, a_rows, a_sha, a_stats = build_adipose_sc_tsv(halo_genes)
    s_path, s_rows, s_sha, s_stats = build_skin_sc_tsv(halo_genes)
    update_manifest(h_rows, h_sha, h_stats, a_rows, a_sha, a_stats, s_rows, s_sha, s_stats)
    print(f"Wrote {h_path.name}: {h_rows} rows, sha256={h_sha[:12]}, stats={h_stats}")
    print(f"Wrote {a_path.name}: {a_rows} rows, sha256={a_sha[:12]}, stats={a_stats}")
    print(f"Wrote {s_path.name}: {s_rows} rows, sha256={s_sha[:12]}, stats={s_stats}")


if __name__ == "__main__":
    main()
