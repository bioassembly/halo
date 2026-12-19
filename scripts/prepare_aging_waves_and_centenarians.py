"""Prepare Shen 2024 nonlinear aging waves and Delhaes 2026 SWISS100 centenarian plasma proteomics.

Strictly open-license (CC BY 4.0) primary human datasets joined to HALO's 1,060
human aging genes by exact NCBI Gene ID, canonical HGNC symbol, or reviewed UniProt ID:

1. Shen et al. (2024, Nature Aging, DOI 10.1038/s43587-024-00692-2, CC BY 4.0):
   "Nonlinear dynamics of multi-omics profiles during human aging"
   - Source workbook: 43587_2024_692_MOESM3_ESM.xlsx (Springer Nature static-content ESM)
   - Sheets used:
     * `Clustering of all molecules` (transcriptome, proteomics, cytokine trajectory clusters 1-11)
     * `Pathways4crests` (exact Entrez gene IDs participating in Crest 1 [Age ~44] and Crest 2 [Age ~60])
   - Output: `data/sources/nonlinear_aging_waves.tsv`

2. Delhaes et al. (2026, Aging Cell, DOI 10.1111/acel.70409; Zenodo 10.5281/zenodo.18403090, CC BY 4.0):
   "Plasma Proteome Profiling of Centenarians Across Switzerland Reveals Key Youth-Associated Proteins"
   - Source workbooks: SWISS100_Table_S2_2_SITES.xlsx (primary 2-site Olink Explore, 723 proteins)
     and SWISS100_Table_S6_3_SITES.xlsx (3-site replication, 592 proteins)
   - Contrasts: Geriatric (80-90y hospitalized) vs Healthy (30-60y), Centenarian (100+y) vs Healthy,
     and Centenarian vs Geriatric.
   - Output: `data/sources/centenarian_proteome.tsv`

Usage:
    .venv/bin/python scripts/prepare_aging_waves_and_centenarians.py \
        --shen-xlsx /path/to/shen2024_nonlinear_aging.xlsx \
        --swiss-s2 /path/to/SWISS100_Table_S2_2_SITES.xlsx \
        --swiss-s6 /path/to/SWISS100_Table_S6_3_SITES.xlsx
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES_DIR = ROOT / "data" / "sources"
MANIFEST_PATH = SOURCES_DIR / "manifest.json"

SHEN_URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs43587-024-00692-2/MediaObjects/43587_2024_692_MOESM3_ESM.xlsx"
SWISS_S2_URL = "https://zenodo.org/api/records/18403090/files/SWISS100_Table_S2_2_SITES.xlsx/content"
SWISS_S6_URL = "https://zenodo.org/api/records/18403090/files/SWISS100_Table_S6_3_SITES.xlsx/content"

# Paper-verified trajectory labels from Shen et al. (2024, Nature Aging, Fig. 2c & Results)
CLUSTER_PATTERNS = {
    2: "rapid_rise_60",
    5: "rapid_rise_60",
    4: "rapid_drop_60",
    11: "rise_to_50_decline_56",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_downloaded(path: Path, url: str) -> Path:
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(url, headers={"User-Agent": "HALO/1.0 (https://github.com/bioassembly/halo)"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            path.write_bytes(resp.read())
    return path


def read_xlsx_sheets(path: Path) -> dict[str, list[list[str]]]:
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    out: dict[str, list[list[str]]] = {}
    with zipfile.ZipFile(path) as zf:
        wb_xml = ET.fromstring(zf.read("xl/workbook.xml"))
        sheets = [(s.attrib["name"], i + 1) for i, s in enumerate(wb_xml.findall(".//m:sheet", ns))]
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            ss_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in ss_root.findall(".//m:si", ns):
                shared_strings.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
        for name, idx in sheets:
            sp = f"xl/worksheets/sheet{idx}.xml"
            if sp not in zf.namelist():
                continue
            root = ET.fromstring(zf.read(sp))
            rows: list[list[str]] = []
            for r in root.findall(".//m:sheetData/m:row", ns):
                vals: list[str] = []
                for c in r.findall("m:c", ns):
                    v = c.find("m:v", ns)
                    if v is None:
                        vals.append("")
                    elif c.attrib.get("t") == "s":
                        vals.append(shared_strings[int(v.text or "0")])
                    else:
                        vals.append(v.text or "")
                rows.append(vals)
            out[name] = rows
    return out


def load_halo_maps() -> tuple[dict[str, tuple[str, str]], dict[str, str], dict[str, tuple[str, str]]]:
    sym_to_halo: dict[str, tuple[str, str]] = {}
    ent_to_sym: dict[str, str] = {}
    with (SOURCES_DIR / "opentargets_validation.tsv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ent = r["entrez"].strip()
            sym = r["symbol"].strip()
            sym_to_halo[sym.upper()] = (ent, sym)
            ent_to_sym[ent] = sym
    uniprot_to_halo: dict[str, tuple[str, str]] = {}
    with (SOURCES_DIR / "structural_druggability.tsv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            up = r["uniprot_id"].strip().upper()
            if up:
                uniprot_to_halo[up] = (r["entrez"].strip(), r["symbol"].strip())
    return sym_to_halo, ent_to_sym, uniprot_to_halo


def build_shen_waves(
    shen_path: Path,
    sym_to_halo: dict[str, tuple[str, str]],
    ent_to_sym: dict[str, str],
) -> list[dict[str, str]]:
    sheets = read_xlsx_sheets(shen_path)
    cl_by_ent: dict[str, list[tuple[str, int, float]]] = {}
    for row in sheets["Clustering of all molecules"][1:]:
        if len(row) < 3 or "_" not in row[0]:
            continue
        pref, raw_sym = row[0].split("_", 1)
        if pref not in ("transcriptome", "proteomics", "cytokine"):
            continue
        hit = sym_to_halo.get(raw_sym.strip().upper())
        if not hit:
            continue
        ent, _ = hit
        try:
            cl = int(float(row[2]))
            mem = float(row[1])
        except ValueError:
            continue
        cl_by_ent.setdefault(ent, []).append((pref, cl, mem))

    crest1: set[str] = set()
    crest2: set[str] = set()
    cur_sec = ""
    for row in sheets["Pathways4crests"]:
        if len(row) == 1 and row[0].strip():
            cur_sec = row[0].strip()
        elif len(row) >= 6 and row[0].strip() != "module_annotation":
            for gid in str(row[5]).split("/"):
                gid = gid.strip()
                if gid in ent_to_sym:
                    if "Crest 1" in cur_sec:
                        crest1.add(gid)
                    if "Crest 2" in cur_sec:
                        crest2.add(gid)

    layer_priority = {"proteomics": 0, "cytokine": 1, "transcriptome": 2}
    all_ents = sorted(set(cl_by_ent) | crest1 | crest2, key=lambda e: ent_to_sym[e])
    out: list[dict[str, str]] = []
    for ent in all_ents:
        sym = ent_to_sym[ent]
        recs = cl_by_ent.get(ent, [])
        # Prefer transcriptome when choosing canonical trajectory cluster if higher membership, else priority order
        recs_sorted = sorted(recs, key=lambda r: (-r[2], layer_priority.get(r[0], 9), r[1]))
        omics = sorted({r[0] for r in recs}, key=lambda x: layer_priority.get(x, 9))
        all_clusters = [f"{r[0]}:{r[1]}" for r in sorted(recs, key=lambda r: (layer_priority.get(r[0], 9), r[1]))]
        if recs_sorted:
            # Prefer a canonical Fig 2c cluster if present across layers with strong membership >= 0.5
            named = [r for r in recs_sorted if r[1] in CLUSTER_PATTERNS and r[2] >= 0.5]
            primary = named[0] if named else recs_sorted[0]
            prim_cl = str(primary[1])
            prim_mem = f"{primary[2]:.3f}"
            pattern = CLUSTER_PATTERNS.get(primary[1], "nonlinear_other")
        else:
            prim_cl = ""
            prim_mem = ""
            pattern = "crest_only"

        in_c1 = ent in crest1
        in_c2 = ent in crest2
        if in_c1 and in_c2:
            wclass = "both_44_and_60"
        elif in_c1:
            wclass = "crest_44_only"
        elif in_c2:
            wclass = "crest_60_only"
        else:
            wclass = "clustered_only"

        out.append({
            "entrez": ent,
            "symbol": sym,
            "omics_layers": "|".join(omics),
            "primary_cluster": prim_cl,
            "primary_membership": prim_mem,
            "all_clusters": "|".join(all_clusters),
            "trajectory_pattern": pattern,
            "crest_44": "YES" if in_c1 else "NO",
            "crest_60": "YES" if in_c2 else "NO",
            "wave_class": wclass,
        })
    return out


def _parse_swiss_workbook(
    path: Path,
    sym_to_halo: dict[str, tuple[str, str]],
    uniprot_to_halo: dict[str, tuple[str, str]],
) -> dict[str, dict]:
    sheets = read_xlsx_sheets(path)
    matched: dict[str, dict] = {}
    for sname, srows in sheets.items():
        if not srows:
            continue
        hdr = srows[0]
        ci = {h: i for i, h in enumerate(hdr)}
        if "Centenarian - Healthy" in sname:
            key = "ch"
        elif "Centenarian - Geriatric" in sname:
            key = "cg"
        elif "Geriatric - Healthy" in sname:
            key = "gh"
        else:
            continue
        for row in srows[1:]:
            if not row or len(row) < len(hdr):
                continue
            off = len(row) - len(hdr)
            assay = row[ci["Assay"] + off].strip().upper()
            up = row[ci["UniProt"] + off].strip().upper()
            panel = row[ci["Panel"] + off].strip()
            hit = sym_to_halo.get(assay)
            if not hit:
                for token in re.split(r"[_;,| ]+", up):
                    if token in uniprot_to_halo:
                        hit = uniprot_to_halo[token]
                        break
            if not hit:
                continue
            ent, sym = hit
            try:
                lfc = float(row[ci["log2FoldChange"] + off])
                padj = float(row[ci["Adjusted_pval"] + off])
            except ValueError:
                continue
            sig = row[ci["Threshold"] + off].strip().lower() == "significant"
            rec = matched.setdefault(
                ent,
                {"entrez": ent, "symbol": sym, "olink_assay": assay, "uniprot_id": up, "panel": panel},
            )
            rec[key] = (lfc, padj, sig)
    return matched


def _classify_centenarian(rec: dict) -> str:
    gh_lfc, _, gh_sig = rec.get("gh", (0.0, 1.0, False))
    ch_lfc, _, ch_sig = rec.get("ch", (0.0, 1.0, False))
    cg_lfc, _, cg_sig = rec.get("cg", (0.0, 1.0, False))
    if gh_sig and (not ch_sig or (cg_sig and gh_lfc * cg_lfc < 0)):
        return "youth_preserved"
    if cg_sig and ch_sig and (not gh_sig or gh_lfc * cg_lfc > 0):
        return "centenarian_extreme"
    if gh_sig and ch_sig:
        return "shared_geriatric_aging"
    if ch_sig or cg_sig:
        return "centenarian_only"
    return "age_invariant"


def build_swiss_centenarians(
    s2_path: Path,
    s6_path: Path,
    sym_to_halo: dict[str, tuple[str, str]],
    uniprot_to_halo: dict[str, tuple[str, str]],
) -> list[dict[str, str]]:
    s2 = _parse_swiss_workbook(s2_path, sym_to_halo, uniprot_to_halo)
    s6 = _parse_swiss_workbook(s6_path, sym_to_halo, uniprot_to_halo)
    out: list[dict[str, str]] = []
    for ent in sorted(s2, key=lambda e: s2[e]["symbol"]):
        rec = s2[ent]
        cls2 = _classify_centenarian(rec)
        cls6 = _classify_centenarian(s6[ent]) if ent in s6 else ""
        replicated = "YES" if (cls6 and cls6 == cls2) else "NO"
        gh = rec.get("gh", (0.0, 1.0, False))
        ch = rec.get("ch", (0.0, 1.0, False))
        cg = rec.get("cg", (0.0, 1.0, False))
        out.append({
            "entrez": ent,
            "symbol": rec["symbol"],
            "olink_assay": rec["olink_assay"],
            "uniprot_id": rec["uniprot_id"],
            "panel": rec["panel"],
            "gh_log2fc": f"{gh[0]:.4f}",
            "gh_padj": f"{gh[1]:.3e}",
            "gh_sig": "YES" if gh[2] else "NO",
            "ch_log2fc": f"{ch[0]:.4f}",
            "ch_padj": f"{ch[1]:.3e}",
            "ch_sig": "YES" if ch[2] else "NO",
            "cg_log2fc": f"{cg[0]:.4f}",
            "cg_padj": f"{cg[1]:.3e}",
            "cg_sig": "YES" if cg[2] else "NO",
            "replicated_3sites": replicated,
            "centenarian_class": cls2,
        })
    return out


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def update_manifest(shen_path: Path, shen_rows: list[dict], swiss_path: Path, swiss_rows: list[dict]) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest["nonlinear_aging_waves"] = {
        "title": "Nonlinear human multi-omic aging waves (Age ~44 & ~60 crests and longitudinal trajectory clusters)",
        "publisher": "Nature Aging (Shen et al. 2024; Stanford University)",
        "build": "Nature Aging 2024",
        "release_date": "2024-08-14",
        "retrieved": "2026-12-19",
        "url": "https://doi.org/10.1038/s43587-024-00692-2",
        "archive_url": SHEN_URL,
        "file": shen_path.name,
        "sha256": sha256_file(shen_path),
        "rows": len(shen_rows),
        "citation": "Shen et al. (2024), Nonlinear dynamics of multi-omics profiles during human aging (Nature Aging 4:1619-1634)",
        "doi": "10.1038/s43587-024-00692-2",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            "668 of 1,060 HALO human aging genes mapped to longitudinal multi-omic nonlinear trajectory clusters "
            "(665 genes across transcriptome, proteomics, and cytokines; Clusters 1-11 including Fig. 2c "
            "age-60 rapid-rise Clusters 2/5 and rapid-drop Cluster 4) and published Crest 1 (Age ~44, 469 genes) "
            "and Crest 2 (Age ~60, 280 genes; 212 in both crests) pathway sets."
        ),
    }
    manifest["centenarian_proteome"] = {
        "title": "SWISS100 human centenarian plasma proteome (Centenarians vs. Geriatric 80-90y vs. Healthy 30-60y)",
        "publisher": "Aging Cell / SWISS100 Consortium (Delhaes et al. 2026; University of Geneva)",
        "build": "Aging Cell 2026 (SWISS100)",
        "release_date": "2026-01-24",
        "retrieved": "2026-12-19",
        "url": "https://doi.org/10.1111/acel.70409",
        "archive_url": "https://zenodo.org/records/18403090",
        "file": swiss_path.name,
        "sha256": sha256_file(swiss_path),
        "rows": len(swiss_rows),
        "citation": "Delhaes et al. (2026), Plasma Proteome Profiling of Centenarians Across Switzerland Reveals Key Youth-Associated Proteins (Aging Cell 25:e70409; Zenodo 10.5281/zenodo.18403090)",
        "doi": "10.1111/acel.70409",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            "78 of 1,060 HALO human aging plasma proteins quantified by Olink Explore across Swiss Centenarians (100+ y), "
            "Geriatric hospitalized adults (80-90 y), and Healthy adults (30-60 y) in SWISS100 Table S2 (2 sites) "
            "with 3-site replication flags from Table S6: separates youth-preserved centenarian proteins (22, including "
            "IL1A, IL1RN, DPP4, EIF4EBP1, IKBKG) from universal geriatric aging markers (39, including GDF15, IL6, PLA2G2A) "
            "and centenarian-extreme shifts (5)."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--shen-xlsx", type=Path, required=True)
    parser.add_argument("--swiss-s2", type=Path, required=True)
    parser.add_argument("--swiss-s6", type=Path, required=True)
    args = parser.parse_args()

    shen_xlsx = ensure_downloaded(args.shen_xlsx, SHEN_URL)
    swiss_s2 = ensure_downloaded(args.swiss_s2, SWISS_S2_URL)
    swiss_s6 = ensure_downloaded(args.swiss_s6, SWISS_S6_URL)

    sym_to_halo, ent_to_sym, uniprot_to_halo = load_halo_maps()
    shen_rows = build_shen_waves(shen_xlsx, sym_to_halo, ent_to_sym)
    swiss_rows = build_swiss_centenarians(swiss_s2, swiss_s6, sym_to_halo, uniprot_to_halo)

    shen_out = SOURCES_DIR / "nonlinear_aging_waves.tsv"
    swiss_out = SOURCES_DIR / "centenarian_proteome.tsv"
    write_tsv(shen_out, shen_rows)
    write_tsv(swiss_out, swiss_rows)
    update_manifest(shen_out, shen_rows, swiss_out, swiss_rows)

    from collections import Counter
    print("Wrote", shen_out, "rows:", len(shen_rows), "wave_class:", dict(Counter(r["wave_class"] for r in shen_rows)), "patterns:", dict(Counter(r["trajectory_pattern"] for r in shen_rows)))
    print("Wrote", swiss_out, "rows:", len(swiss_rows), "classes:", dict(Counter(r["centenarian_class"] for r in swiss_rows)), "replicated_3sites:", sum(r["replicated_3sites"] == "YES" for r in swiss_rows))


if __name__ == "__main__":
    main()
