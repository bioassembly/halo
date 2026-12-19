"""Prepare HALO open-license TSVs for:
1. Basisty et al. (2020, PLOS Biology, CC0 1.0) SASP Atlas proteomic secretome & exosome cargo
   across primary human fibroblasts (IR, RAS, ATV) and renal epithelial cells.
2. Gabitto et al. (2024, Nature Neuroscience, CC BY 4.0) SEA-AD aged-brain multimodal atlas:
   vulnerable Sst/Pvalb interneuron supertypes (ST7) and curated AD pathology modules (ST6).

Pure Python standard library; updates data/sources/manifest.json with SHA-256 and exact row counts.
"""
from __future__ import annotations

import csv
import datetime as dt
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
SCRATCH_DEFAULT = Path(
    "/home/evernest/.gemini/antigravity-cli/brain/da4353b7-9bec-4ad3-bd43-e527ab3c845d/scratch"
)

BASISTY_URL = (
    "https://journals.plos.org/plosbiology/article/file?type=supplementary&"
    "id=10.1371/journal.pbio.3000599.s007"
)
GABITTO_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41593-024-01774-5/MediaObjects/41593_2024_1774_MOESM3_ESM.xlsx"
)

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"

BASISTY_SHEETS = [
    ("IR SASP", "ir_fib", True),
    ("RAS SASP", "ras_fib", True),
    ("ATV SASP", "atv_fib", True),
    ("IR Epithelial SASP", "ir_epi", True),
    ("IR Exosome SASP", "ir_exo", True),
    ("RAS Exosome SASP", "ras_exo", True),
    ("RAS SASP (Day 4)", "ras_day4", False),
    ("ATV SASP (Day 9)", "atv_day9", False),
]

GABITTO_MODULES = {
    "Microglia plaque induced genes",
    "Interferon stimulated genes",
    "GWAS",
    "Electron transport chain components",
    "Remyelination",
    "Axonal guidance",
}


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


def _fmt_num(val: float | None, digits: int = 3) -> str:
    return f"{val:.{digits}f}" if val is not None else ""


def build_basisty_sasp_tsv(halo_genes: set[str]) -> tuple[Path, int, str, dict]:
    xlsx = _download_if_needed(BASISTY_URL, "basisty_2020_s007.xlsx")
    sheets = _read_xlsx_sheets(xlsx, {sh for sh, _, _ in BASISTY_SHEETS})

    by_gene: dict[str, dict] = {}
    for sh_name, key, _ in BASISTY_SHEETS:
        rows = sheets.get(sh_name) or []
        if len(rows) < 4:
            continue
        hdr = [h.strip() for h in rows[2]]
        g_idx = hdr.index("Genes") if "Genes" in hdr else -1
        u_idx = hdr.index("UniProtIds") if "UniProtIds" in hdr else -1
        lfc_idx = hdr.index("AVG Log2 Ratio") if "AVG Log2 Ratio" in hdr else -1
        q_idx = hdr.index("Qvalue") if "Qvalue" in hdr else -1
        if min(g_idx, lfc_idx, q_idx) < 0:
            continue

        for r in rows[3:]:
            if len(r) <= max(g_idx, lfc_idx, q_idx):
                continue
            try:
                lfc = float(r[lfc_idx])
                qval = float(r[q_idx])
            except ValueError:
                continue
            if not (qval < 0.05):
                continue
            uniprot = r[u_idx].strip().split(";")[0].strip() if (u_idx >= 0 and len(r) > u_idx) else ""
            for tok in re.split(r"[;,/ ]+", r[g_idx]):
                sym = tok.strip().upper()
                if sym not in halo_genes:
                    continue
                rec = by_gene.get(sym)
                if rec is None:
                    rec = {
                        "uniprot_id": uniprot,
                        "conds": {},
                    }
                    by_gene[sym] = rec
                elif not rec["uniprot_id"] and uniprot:
                    rec["uniprot_id"] = uniprot
                prev = rec["conds"].get(key)
                if prev is None or qval < prev[1] or (qval == prev[1] and abs(lfc) > abs(prev[0])):
                    rec["conds"][key] = (lfc, qval)

    out_path = SOURCES_DIR / "sasp_secretome_proteomics.tsv"
    fieldnames = [
        "gene_symbol",
        "uniprot_id",
        "n_sig_conditions",
        "n_up_conditions",
        "n_down_conditions",
        "ir_fib_log2fc",
        "ras_fib_log2fc",
        "atv_fib_log2fc",
        "ir_epi_log2fc",
        "ir_exo_log2fc",
        "ras_exo_log2fc",
        "max_up_log2fc",
        "min_qvalue",
        "core_sasp_3inducers",
        "exosome_cargo",
        "exosome_up",
        "sasp_class",
        "conditions_up",
        "source_doi",
    ]
    rows_out: list[dict] = []
    for sym in sorted(by_gene):
        rec = by_gene[sym]
        conds: dict[str, tuple[float, float]] = rec["conds"]
        up_keys = [k for _, k, _ in BASISTY_SHEETS if k in conds and conds[k][0] > 0]
        down_keys = [k for _, k, _ in BASISTY_SHEETS if k in conds and conds[k][0] < 0]
        ir_fib = conds["ir_fib"][0] if "ir_fib" in conds else None
        ras_fib = conds["ras_fib"][0] if "ras_fib" in conds else None
        atv_fib = conds["atv_fib"][0] if "atv_fib" in conds else None
        ir_epi = conds["ir_epi"][0] if "ir_epi" in conds else None
        ir_exo = conds["ir_exo"][0] if "ir_exo" in conds else None
        ras_exo = conds["ras_exo"][0] if "ras_exo" in conds else None
        core3 = bool(
            ir_fib is not None and ir_fib > 0
            and ras_fib is not None and ras_fib > 0
            and atv_fib is not None and atv_fib > 0
        )
        exo_cargo = bool(ir_exo is not None or ras_exo is not None)
        exo_up = bool((ir_exo is not None and ir_exo > 0) or (ras_exo is not None and ras_exo > 0))
        if core3:
            sasp_class = "core_soluble_sasp"
        elif exo_up:
            sasp_class = "exosome_sasp"
        elif up_keys:
            sasp_class = "inducer_specific_sasp"
        else:
            sasp_class = "senescence_depleted"
        up_vals = [conds[k][0] for k in up_keys]
        max_up = max(up_vals) if up_vals else None
        min_q = min(v[1] for v in conds.values())

        rows_out.append({
            "gene_symbol": sym,
            "uniprot_id": rec["uniprot_id"],
            "n_sig_conditions": str(len(conds)),
            "n_up_conditions": str(len(up_keys)),
            "n_down_conditions": str(len(down_keys)),
            "ir_fib_log2fc": _fmt_num(ir_fib, 3),
            "ras_fib_log2fc": _fmt_num(ras_fib, 3),
            "atv_fib_log2fc": _fmt_num(atv_fib, 3),
            "ir_epi_log2fc": _fmt_num(ir_epi, 3),
            "ir_exo_log2fc": _fmt_num(ir_exo, 3),
            "ras_exo_log2fc": _fmt_num(ras_exo, 3),
            "max_up_log2fc": _fmt_num(max_up, 3),
            "min_qvalue": f"{min_q:.3e}",
            "core_sasp_3inducers": "1" if core3 else "0",
            "exosome_cargo": "1" if exo_cargo else "0",
            "exosome_up": "1" if exo_up else "0",
            "sasp_class": sasp_class,
            "conditions_up": ";".join(up_keys),
            "source_doi": "10.1371/journal.pbio.3000599",
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "up_any": sum(1 for r in rows_out if int(r["n_up_conditions"]) > 0),
        "core_sasp": sum(1 for r in rows_out if r["core_sasp_3inducers"] == "1"),
        "exosome_up": sum(1 for r in rows_out if r["exosome_up"] == "1"),
        "depleted": sum(1 for r in rows_out if r["sasp_class"] == "senescence_depleted"),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def build_gabitto_seaad_tsv(halo_genes: set[str]) -> tuple[Path, int, str, dict]:
    xlsx = _download_if_needed(GABITTO_URL, "gabitto_2024_MOESM3_ESM.xlsx")
    sheets = _read_xlsx_sheets(xlsx, {"ST6", "ST7"})

    mod_map: dict[str, set[str]] = {}
    for r in (sheets.get("ST6") or [])[1:]:
        if len(r) < 2:
            continue
        mod = r[0].strip()
        if mod not in GABITTO_MODULES:
            continue
        sym = r[1].strip().upper()
        if sym in halo_genes:
            mod_map.setdefault(sym, set()).add(mod)

    st7_map: dict[str, tuple[float, float]] = {}
    for r in (sheets.get("ST7") or [])[1:]:
        if len(r) < 3:
            continue
        sym = r[0].strip().upper()
        if sym not in halo_genes:
            continue
        try:
            sst = float(r[1])
            pvalb = float(r[2])
        except ValueError:
            continue
        st7_map[sym] = (sst, pvalb)

    keep_genes = sorted(
        sym for sym in halo_genes
        if sym in mod_map or (sym in st7_map and (abs(st7_map[sym][0]) >= 2.0 or abs(st7_map[sym][1]) >= 2.0))
    )

    out_path = SOURCES_DIR / "brain_vulnerable_neurons.tsv"
    fieldnames = [
        "gene_symbol",
        "sst_enrichment",
        "pvalb_enrichment",
        "max_abs_enrichment",
        "neuron_vulnerability",
        "pathology_modules",
        "is_microglia_plaque",
        "is_interferon_brain",
        "is_ad_gwas",
        "source_doi",
    ]
    rows_out: list[dict] = []
    for sym in keep_genes:
        mods = sorted(mod_map.get(sym) or ())
        sst, pvalb = st7_map.get(sym, (None, None))
        if sst is not None and pvalb is not None:
            max_abs = max(abs(sst), abs(pvalb))
            if (sst >= 2.0 and pvalb <= -2.0) or (pvalb >= 2.0 and sst <= -2.0):
                vuln = "discordant_interneuron"
            elif sst >= 2.0 and pvalb >= 2.0:
                vuln = "dual_enriched"
            elif sst <= -2.0 and pvalb <= -2.0:
                vuln = "dual_depleted"
            elif sst >= 2.0 or pvalb >= 2.0:
                vuln = "sst_or_pvalb_enriched"
            elif sst <= -2.0 or pvalb <= -2.0:
                vuln = "sst_or_pvalb_depleted"
            else:
                vuln = "pathology_module_only"
        else:
            max_abs = 0.0
            vuln = "pathology_module_only"

        rows_out.append({
            "gene_symbol": sym,
            "sst_enrichment": _fmt_num(sst, 3),
            "pvalb_enrichment": _fmt_num(pvalb, 3),
            "max_abs_enrichment": f"{max_abs:.3f}",
            "neuron_vulnerability": vuln,
            "pathology_modules": ";".join(mods),
            "is_microglia_plaque": "1" if "Microglia plaque induced genes" in mods else "0",
            "is_interferon_brain": "1" if "Interferon stimulated genes" in mods else "0",
            "is_ad_gwas": "1" if "GWAS" in mods else "0",
            "source_doi": "10.1038/s41593-024-01774-5",
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "dual_enriched": sum(1 for r in rows_out if r["neuron_vulnerability"] == "dual_enriched"),
        "dual_depleted": sum(1 for r in rows_out if r["neuron_vulnerability"] == "dual_depleted"),
        "microglia_plaque": sum(1 for r in rows_out if r["is_microglia_plaque"] == "1"),
        "interferon_brain": sum(1 for r in rows_out if r["is_interferon_brain"] == "1"),
        "ad_gwas": sum(1 for r in rows_out if r["is_ad_gwas"] == "1"),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def update_manifest(
    bas_rows: int,
    bas_sha: str,
    bas_stats: dict,
    gab_rows: int,
    gab_sha: str,
    gab_stats: dict,
) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    today = dt.date.today().isoformat()
    manifest["sasp_secretome_proteomics"] = {
        "title": "SASP Atlas proteomic senescence-associated secretomes and exosome cargo (primary human cells)",
        "publisher": "PLOS Biology (Basisty et al. 2020; Buck Institute)",
        "build": "PLOS Biology 2020 (S1 Table)",
        "release_date": "2020-01-16",
        "retrieved": today,
        "url": "https://doi.org/10.1371/journal.pbio.3000599",
        "archive_url": BASISTY_URL,
        "file": "sasp_secretome_proteomics.tsv",
        "sha256": bas_sha,
        "rows": bas_rows,
        "citation": "Basisty et al. (2020), A proteomic atlas of senescence-associated secretomes for aging biomarker development (PLOS Biology 18:e3000599)",
        "doi": "10.1371/journal.pbio.3000599",
        "pmid": "31945054",
        "license": "CC0 1.0",
        "license_url": "https://creativecommons.org/publicdomain/zero/1.0/",
        "selection": (
            f"{bas_rows} HALO core aging genes detected at q < 0.05 in mass-spectrometry secretomes and exosome cargo "
            f"across IR/RAS/ATV-induced primary human fibroblasts and renal epithelial cells "
            f"({bas_stats['up_any']} upregulated in >=1 condition, {bas_stats['core_sasp']} core soluble SASP shared across all 3 fibroblast inducers, "
            f"{bas_stats['exosome_up']} exosome SASP cargo upregulated, {bas_stats['depleted']} senescence-depleted)."
        ),
    }
    manifest["brain_vulnerable_neurons"] = {
        "title": "SEA-AD aged human brain vulnerable interneuron supertypes and pathology gene modules",
        "publisher": "Nature Neuroscience (Gabitto et al. 2024; Allen Institute / UW)",
        "build": "Nature Neuroscience 2024 (SEA-AD)",
        "release_date": "2024-10-14",
        "retrieved": today,
        "url": "https://doi.org/10.1038/s41593-024-01774-5",
        "archive_url": GABITTO_URL,
        "file": "brain_vulnerable_neurons.tsv",
        "sha256": gab_sha,
        "rows": gab_rows,
        "citation": "Gabitto et al. (2024), Integrated multimodal cell atlas of Alzheimer's disease (Nature Neuroscience 27:2366-2383)",
        "doi": "10.1038/s41593-024-01774-5",
        "pmid": "39402379",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{gab_rows} HALO core aging genes mapped to SEA-AD human cortical pathology (ST6 curated modules and ST7 "
            f"vulnerable Sst/Pvalb interneuron enrichments |enrichment| >= 2.0: {gab_stats['dual_enriched']} dual-enriched, "
            f"{gab_stats['dual_depleted']} dual-depleted, {gab_stats['microglia_plaque']} microglia plaque-induced, "
            f"{gab_stats['interferon_brain']} interferon-stimulated, {gab_stats['ad_gwas']} AD GWAS)."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    halo_genes = _load_halo_genes()
    bas_path, bas_rows, bas_sha, bas_stats = build_basisty_sasp_tsv(halo_genes)
    gab_path, gab_rows, gab_sha, gab_stats = build_gabitto_seaad_tsv(halo_genes)
    update_manifest(bas_rows, bas_sha, bas_stats, gab_rows, gab_sha, gab_stats)
    print(f"Wrote {bas_path.name}: {bas_rows} rows, sha256={bas_sha[:12]}, stats={bas_stats}")
    print(f"Wrote {gab_path.name}: {gab_rows} rows, sha256={gab_sha[:12]}, stats={gab_stats}")


if __name__ == "__main__":
    main()
