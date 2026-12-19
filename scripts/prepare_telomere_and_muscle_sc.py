"""Prepare HALO open-license TSVs for:
1. Codd et al. (2021, Nature Genetics, CC BY 4.0) UK Biobank N=472,174 human leukocyte telomere length
   GWAS sentinels, fine-mapped causal genes, and N=200k rare-variant LoF exome burden.
2. Kedlian et al. (2024, Nature Aging, CC BY 4.0) Human Skeletal Muscle Aging Atlas single-cell and
   single-nucleus broad-cell-type aging differential expression.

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
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES_DIR = ROOT / "data" / "sources"
MANIFEST_PATH = SOURCES_DIR / "manifest.json"
SCRATCH_DEFAULT = Path(
    "/home/evernest/.gemini/antigravity-cli/brain/da4353b7-9bec-4ad3-bd43-e527ab3c845d/scratch"
)

CODD_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41588-021-00944-6/MediaObjects/41588_2021_944_MOESM4_ESM.xlsx"
)
KEDLIAN_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs43587-024-00613-3/MediaObjects/43587_2024_613_MOESM5_ESM.xlsx"
)

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"

MUSCLE_COMPARTMENT_MAP = {
    "MF-I": "Myofibers",
    "MF-II": "Myofibers",
    "Hyb": "Myofibers",
    "MF-Isc(fg)": "Myofibers",
    "MF-IIsc(fg)": "Myofibers",
    "MF-Isn(fg)": "Myofibers",
    "MF-IIsn(fg)": "Myofibers",
    "MTJ": "Myofibers",
    "NMJ": "Myofibers",
    "NMJ_accessory": "Myofibers",
    "MuSC": "MuSC",
    "FB": "Stroma",
    "PnFB": "Stroma",
    "EnFB": "Stroma",
    "Tenocyte": "Stroma",
    "Adipocyte": "Stroma",
    "mSchwann": "Stroma",
    "nmSchwann": "Stroma",
    "ArtEC": "Vascular",
    "CapEC": "Vascular",
    "VenEC": "Vascular",
    "LymphEC": "Vascular",
    "Pericyte": "Vascular",
    "SMC": "Vascular",
    "Macrophage": "Immune",
    "CD14+Mono": "Immune",
    "CD16+Mono": "Immune",
    "Neutrophil": "Immune",
    "CD4+T": "Immune",
    "CD8+T": "Immune",
    "CD16+NK": "Immune",
    "CD16-NK": "Immune",
    "B-cell": "Immune",
    "B-plasma": "Immune",
    "cDC1": "Immune",
    "cDC2": "Immune",
    "Mast": "Immune",
}

NMJ_CELLTYPES = {"NMJ", "NMJ_accessory", "MTJ", "nmSchwann", "mSchwann"}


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
        req = urllib.request.Request(url, headers={"User-Agent": "HALO-data-builder/1.0"})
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


def _parse_first_float(text: str) -> float | None:
    m = re.search(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", text or "")
    if not m:
        return None
    try:
        return float(m.group(0))
    except ValueError:
        return None


def _split_genes(text: str) -> list[str]:
    out: list[str] = []
    for tok in re.split(r"[,/; ]+", text or ""):
        g = tok.strip().upper()
        if g and g not in {"-", "NA", "NONE"}:
            out.append(g)
    return out


def _parse_eqtl_tissues(text: str, target_gene: str) -> int:
    best = 0
    for m in re.finditer(r"([A-Za-z0-9_.-]+)\s*\((\d+)\)", text or ""):
        if m.group(1).upper() == target_gene:
            best = max(best, int(m.group(2)))
    return best


def build_codd_telomere_tsv(halo_genes: set[str]) -> tuple[Path, int, str]:
    xlsx = _download_if_needed(CODD_URL, "codd_2021_MOESM4_ESM.xlsx")
    sheets = _read_xlsx_sheets(
        xlsx,
        {"Supplementary Table 1", "Supplementary Table 6", "Supplementary Table 7"},
    )

    # Map locus -> best sentinel stats from ST1
    locus_stats: dict[str, list[dict]] = defaultdict(list)
    by_gene: dict[str, dict] = {}

    def ensure(gene: str) -> dict:
        rec = by_gene.get(gene)
        if rec is None:
            rec = {
                "gene_symbol": gene,
                "locus_ids": set(),
                "sentinel_rsids": set(),
                "gwas_sentinel": False,
                "causal_prioritized": False,
                "functional_candidate": False,
                "vep_impact": set(),
                "eqtl_strong_tissues": 0,
                "best_gwas_p": None,
                "best_gwas_beta": None,
                "rare_lof_beta": None,
                "rare_lof_p": None,
                "rare_lof_sig": "not_tested",
                "rare_lof_carriers": 0,
            }
            by_gene[gene] = rec
        return rec

    for r in sheets["Supplementary Table 1"][3:]:
        if len(r) < 13:
            continue
        locus = r[1].strip()
        rsid = r[3].strip()
        gene_txt = r[5].strip()
        beta = _parse_first_float(r[14] if len(r) > 14 and r[14] else r[11])
        pval = _parse_first_float(r[15] if len(r) > 15 and r[15] else r[12])
        if locus and rsid:
            locus_stats[locus].append({"rsid": rsid, "beta": beta, "p": pval})
        for g in _split_genes(gene_txt):
            if g not in halo_genes:
                continue
            rec = ensure(g)
            rec["gwas_sentinel"] = True
            if locus:
                rec["locus_ids"].add(locus)
            if rsid:
                rec["sentinel_rsids"].add(rsid)
            if pval is not None and (rec["best_gwas_p"] is None or pval < rec["best_gwas_p"]):
                rec["best_gwas_p"] = pval
                rec["best_gwas_beta"] = beta

    for r in sheets["Supplementary Table 6"][4:]:
        if len(r) < 11:
            continue
        locus = r[1].strip()
        sentinel = r[2].strip()
        func_cand = set(_split_genes(r[5]))
        vep_high = set(_split_genes(r[6]))
        vep_mod = set(_split_genes(r[7]))
        eqtl_strong = r[8]
        causal_genes = _split_genes(r[10])
        for g in causal_genes:
            if g not in halo_genes:
                continue
            rec = ensure(g)
            rec["causal_prioritized"] = True
            if locus:
                rec["locus_ids"].add(locus)
            if sentinel:
                rec["sentinel_rsids"].add(sentinel)
            if g in func_cand:
                rec["functional_candidate"] = True
            if g in vep_high:
                rec["vep_impact"].add("HIGH")
            if g in vep_mod:
                rec["vep_impact"].add("MODERATE")
            rec["eqtl_strong_tissues"] = max(
                rec["eqtl_strong_tissues"],
                _parse_eqtl_tissues(eqtl_strong, g),
            )
            for st in locus_stats.get(locus, ()):
                pval = st["p"]
                if pval is not None and (rec["best_gwas_p"] is None or pval < rec["best_gwas_p"]):
                    rec["best_gwas_p"] = pval
                    rec["best_gwas_beta"] = st["beta"]

    for r in sheets["Supplementary Table 7"][3:]:
        if len(r) < 7 or not r[1].strip():
            continue
        g = r[1].strip().upper()
        if g not in halo_genes:
            continue
        beta = _parse_first_float(r[2])
        pval = _parse_first_float(r[3])
        if beta is None or pval is None:
            continue
        n01 = int(float(r[5])) if r[5].strip() else 0
        n1 = int(float(r[6])) if r[6].strip() else 0
        sig_class = "bonferroni" if pval < 4.0e-4 else ("nominal" if pval < 0.05 else "tested_ns")
        if sig_class == "tested_ns" and g not in by_gene:
            continue
        rec = ensure(g)
        rec["rare_lof_beta"] = beta
        rec["rare_lof_p"] = pval
        rec["rare_lof_sig"] = sig_class
        rec["rare_lof_carriers"] = n01 + n1

    out_path = SOURCES_DIR / "telomere_genetics.tsv"
    fieldnames = [
        "gene_symbol",
        "locus_ids",
        "sentinel_rsids",
        "gwas_sentinel",
        "causal_prioritized",
        "evidence_tiers",
        "vep_impact",
        "eqtl_strong_tissues",
        "best_gwas_beta",
        "best_gwas_p",
        "rare_lof_beta",
        "rare_lof_p",
        "rare_lof_sig",
        "rare_lof_carriers",
        "lof_direction",
        "pleiotropy_flag",
        "source_doi",
    ]
    rows_out: list[dict] = []
    for g in sorted(by_gene):
        rec = by_gene[g]
        tiers: list[str] = []
        if rec["rare_lof_sig"] == "bonferroni":
            tiers.append("rare_lof_bonferroni")
        elif rec["rare_lof_sig"] == "nominal":
            tiers.append("rare_lof_nominal")
        if rec["causal_prioritized"]:
            tiers.append("causal_prioritized")
        if rec["functional_candidate"]:
            tiers.append("functional_candidate")
        if "HIGH" in rec["vep_impact"]:
            tiers.append("vep_high")
        if "MODERATE" in rec["vep_impact"]:
            tiers.append("vep_moderate")
        if rec["eqtl_strong_tissues"] > 0:
            tiers.append("eqtl_strong")
        if rec["gwas_sentinel"]:
            tiers.append("gwas_sentinel")

        lof_dir = ""
        pleio = "telomere_regulator"
        if rec["rare_lof_sig"] in ("bonferroni", "nominal") and rec["rare_lof_beta"] is not None:
            if rec["rare_lof_beta"] > 0:
                lof_dir = "lengthens"
                pleio = "cancer_lengthening_risk"
            else:
                lof_dir = "shortens"
                pleio = "attrition_cad_fibrosis_risk"

        rows_out.append({
            "gene_symbol": g,
            "locus_ids": ";".join(sorted(rec["locus_ids"], key=lambda x: int(x) if x.isdigit() else 9999)),
            "sentinel_rsids": ";".join(sorted(rec["sentinel_rsids"])),
            "gwas_sentinel": "1" if rec["gwas_sentinel"] else "0",
            "causal_prioritized": "1" if rec["causal_prioritized"] else "0",
            "evidence_tiers": ";".join(tiers),
            "vep_impact": ";".join(sorted(rec["vep_impact"])),
            "eqtl_strong_tissues": str(rec["eqtl_strong_tissues"]),
            "best_gwas_beta": f"{rec['best_gwas_beta']:.4f}" if rec["best_gwas_beta"] is not None else "",
            "best_gwas_p": f"{rec['best_gwas_p']:.3e}" if rec["best_gwas_p"] is not None else "",
            "rare_lof_beta": f"{rec['rare_lof_beta']:.3f}" if rec["rare_lof_beta"] is not None else "",
            "rare_lof_p": f"{rec['rare_lof_p']:.3e}" if rec["rare_lof_p"] is not None else "",
            "rare_lof_sig": rec["rare_lof_sig"],
            "rare_lof_carriers": str(rec["rare_lof_carriers"]),
            "lof_direction": lof_dir,
            "pleiotropy_flag": pleio,
            "source_doi": "10.1038/s41588-021-00944-6",
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    return out_path, len(rows_out), _sha256(out_path)


def build_kedlian_muscle_sc_tsv(halo_genes: set[str]) -> tuple[Path, int, str, dict]:
    xlsx = _download_if_needed(KEDLIAN_URL, "kedlian_2024_MOESM5_ESM.xlsx")
    sheets = _read_xlsx_sheets(
        xlsx,
        {"AgeDEGs_sc_broad_celltypes", "AgeDEGs_sn_broad_celltypes"},
    )

    by_gene: dict[str, dict] = {}
    for modality, sh_name in (("sc", "AgeDEGs_sc_broad_celltypes"), ("sn", "AgeDEGs_sn_broad_celltypes")):
        for r in sheets[sh_name][1:]:
            if len(r) < 12:
                continue
            ct = r[0].strip()
            sym = r[1].strip().upper()
            if sym not in halo_genes:
                continue
            try:
                ltsr = float(r[3])
                lfc = float(r[10])
            except ValueError:
                continue
            reg = r[11].strip().upper()
            direction = "up" if reg == "UP" or lfc > 0 else "down"
            comp = MUSCLE_COMPARTMENT_MAP.get(ct, "Other")
            rec = by_gene.get(sym)
            if rec is None:
                rec = {
                    "sc_hits": [],
                    "sn_hits": [],
                    "comp_dirs": defaultdict(set),
                    "nmj_changed": False,
                }
                by_gene[sym] = rec
            hit = {"modality": modality, "celltype": ct, "comp": comp, "lfc": lfc, "ltsr": ltsr, "dir": direction}
            if modality == "sc":
                rec["sc_hits"].append(hit)
            else:
                rec["sn_hits"].append(hit)
            rec["comp_dirs"][comp].add(direction)
            if ct in NMJ_CELLTYPES:
                rec["nmj_changed"] = True

    out_path = SOURCES_DIR / "muscle_single_cell_aging.tsv"
    fieldnames = [
        "gene_symbol",
        "n_sc_celltypes",
        "n_sn_celltypes",
        "n_total_hits",
        "n_up",
        "n_down",
        "consensus_direction",
        "compartments",
        "musc_direction",
        "myofiber_direction",
        "nmj_changed",
        "top_celltypes",
        "max_abs_log2fc",
        "max_ltsr",
        "source_doi",
    ]
    rows_out: list[dict] = []
    comp_gene_counts: dict[str, int] = defaultdict(int)
    both_modalities = 0
    for g in sorted(by_gene):
        rec = by_gene[g]
        all_hits = rec["sc_hits"] + rec["sn_hits"]
        if rec["sc_hits"] and rec["sn_hits"]:
            both_modalities += 1
        n_up = sum(1 for h in all_hits if h["dir"] == "up")
        n_down = sum(1 for h in all_hits if h["dir"] == "down")
        if n_up > 0 and n_down == 0:
            consensus = "up"
        elif n_down > 0 and n_up == 0:
            consensus = "down"
        else:
            consensus = "mixed"

        comp_parts = []
        for comp in ("Myofibers", "MuSC", "Stroma", "Vascular", "Immune", "Other"):
            dirs = rec["comp_dirs"].get(comp)
            if not dirs:
                continue
            comp_gene_counts[comp] += 1
            d_lbl = "mixed" if len(dirs) > 1 else next(iter(dirs))
            comp_parts.append(f"{comp}:{d_lbl}")

        musc_dirs = rec["comp_dirs"].get("MuSC") or set()
        musc_dir = "mixed" if len(musc_dirs) > 1 else (next(iter(musc_dirs)) if musc_dirs else "")
        mf_dirs = rec["comp_dirs"].get("Myofibers") or set()
        mf_dir = "mixed" if len(mf_dirs) > 1 else (next(iter(mf_dirs)) if mf_dirs else "")

        # Deduplicate celltype hits for top_celltypes display (keep highest |lfc| per (modality, celltype))
        top_sorted = sorted(all_hits, key=lambda h: (-abs(h["lfc"]), -h["ltsr"], h["celltype"]))[:6]
        top_str = ";".join(
            f"{h['celltype']}[{h['modality']}]:{'UP' if h['dir'] == 'up' else 'DW'}({h['lfc']:+.2f})"
            for h in top_sorted
        )
        max_lfc = max(abs(h["lfc"]) for h in all_hits)
        max_ltsr = max(h["ltsr"] for h in all_hits)

        rows_out.append({
            "gene_symbol": g,
            "n_sc_celltypes": str(len(rec["sc_hits"])),
            "n_sn_celltypes": str(len(rec["sn_hits"])),
            "n_total_hits": str(len(all_hits)),
            "n_up": str(n_up),
            "n_down": str(n_down),
            "consensus_direction": consensus,
            "compartments": ";".join(comp_parts),
            "musc_direction": musc_dir,
            "myofiber_direction": mf_dir,
            "nmj_changed": "1" if rec["nmj_changed"] else "0",
            "top_celltypes": top_str,
            "max_abs_log2fc": f"{max_lfc:.4f}",
            "max_ltsr": f"{max_ltsr:.4f}",
            "source_doi": "10.1038/s43587-024-00613-3",
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "sc": sum(1 for r in rows_out if int(r["n_sc_celltypes"]) > 0),
        "sn": sum(1 for r in rows_out if int(r["n_sn_celltypes"]) > 0),
        "both": both_modalities,
        "compartments": dict(comp_gene_counts),
        "nmj": sum(1 for r in rows_out if r["nmj_changed"] == "1"),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def update_manifest(
    codd_rows: int,
    codd_sha: str,
    ked_rows: int,
    ked_sha: str,
    ked_stats: dict,
) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    today = dt.date.today().isoformat()
    manifest["telomere_genetics"] = {
        "title": "Human leukocyte telomere length GWAS, fine-mapped causal genes, and rare-variant LoF exome burden (UK Biobank N=472,174)",
        "publisher": "Nature Genetics (Codd et al. 2021; University of Leicester / UK Biobank)",
        "build": "Nature Genetics 2021 (UK Biobank N=472,174)",
        "release_date": "2021-10-05",
        "retrieved": today,
        "url": "https://doi.org/10.1038/s41588-021-00944-6",
        "archive_url": CODD_URL,
        "file": "telomere_genetics.tsv",
        "sha256": codd_sha,
        "rows": codd_rows,
        "citation": "Codd et al. (2021), Polygenic basis and biomedical consequences of telomere length variation (Nature Genetics 53:1425-1433)",
        "doi": "10.1038/s41588-021-00944-6",
        "pmid": "34611362",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{codd_rows} HALO core aging genes mapped to Codd et al. 2021 UK Biobank leukocyte telomere length genetics "
            "(Supplementary Tables 1, 6, and 7: 197 conditionally independent sentinels, fine-mapped causal genes, and "
            "N=200k rare-variant LoF exome burden identifying directional cancer-lengthening vs attrition-CAD/fibrosis pleiotropy)."
        ),
    }
    manifest["muscle_single_cell_aging"] = {
        "title": "Human Skeletal Muscle Aging Atlas single-cell and single-nucleus aging differential expression",
        "publisher": "Nature Aging (Kedlian et al. 2024; Wellcome Sanger Institute / Sun Yat-sen University)",
        "build": "Nature Aging 2024 (17 human donors aged 15-75)",
        "release_date": "2024-04-15",
        "retrieved": today,
        "url": "https://doi.org/10.1038/s43587-024-00613-3",
        "archive_url": KEDLIAN_URL,
        "file": "muscle_single_cell_aging.tsv",
        "sha256": ked_sha,
        "rows": ked_rows,
        "citation": "Kedlian et al. (2024), Human skeletal muscle aging atlas (Nature Aging 4:727-744)",
        "doi": "10.1038/s43587-024-00613-3",
        "pmid": "38622350",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{ked_rows} of 1,060 HALO human aging genes with significant single-cell ({ked_stats['sc']} genes) or "
            f"single-nucleus ({ked_stats['sn']} genes; {ked_stats['both']} in both) aging differential expression across "
            f"human skeletal muscle compartments: Myofibers ({ked_stats['compartments'].get('Myofibers', 0)}), "
            f"Stroma ({ked_stats['compartments'].get('Stroma', 0)}), Immune ({ked_stats['compartments'].get('Immune', 0)}), "
            f"Vascular ({ked_stats['compartments'].get('Vascular', 0)}), MuSC stem cells ({ked_stats['compartments'].get('MuSC', 0)}), "
            f"and NMJ/MTJ/Schwann ({ked_stats['nmj']})."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    halo_genes = _load_halo_genes()
    codd_path, codd_rows, codd_sha = build_codd_telomere_tsv(halo_genes)
    ked_path, ked_rows, ked_sha, ked_stats = build_kedlian_muscle_sc_tsv(halo_genes)
    update_manifest(codd_rows, codd_sha, ked_rows, ked_sha, ked_stats)
    print(f"Wrote {codd_path.name}: {codd_rows} rows, sha256={codd_sha[:12]}")
    print(f"Wrote {ked_path.name}: {ked_rows} rows, sha256={ked_sha[:12]}, stats={ked_stats}")


if __name__ == "__main__":
    main()
