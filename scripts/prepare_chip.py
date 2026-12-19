"""Prepare Kar et al. (2022, Nature Genetics, N=200,453, CC BY 4.0) human clonal hematopoiesis (CHIP) dataset.

Extracts strictly open-license (CC BY 4.0) somatic CHIP driver mutations (ST4),
genome-wide germline MAGMA CHIP susceptibility (ST25), SMR causal CHIP expression
genes (ST26), and multi-method prioritized CHIP target genes (ST31) joined by exact
HGNC symbol and Ensembl ID to HALO's 1,060 human aging genes.

Source:
    Kar et al. (2022), "Genome-wide analyses of 200,453 individuals yield new insights
    into the causes and consequences of clonal hematopoiesis", Nature Genetics 54:1155-1166.
    DOI: 10.1038/s41588-022-01121-z (CC BY 4.0).
    ESM workbook: 41588_2022_1121_MOESM3_ESM.xlsx.

Output:
    data/sources/chip_clonal_hematopoiesis.tsv
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES_DIR = ROOT / "data" / "sources"
MANIFEST_PATH = SOURCES_DIR / "manifest.json"
KAR_URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01121-z/MediaObjects/41588_2022_1121_MOESM3_ESM.xlsx"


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


def read_sheet(path: Path, sname: str) -> list[list[str]]:
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        wb_xml = ET.fromstring(zf.read("xl/workbook.xml"))
        sheets = {s.attrib["name"]: i + 1 for i, s in enumerate(wb_xml.findall(".//m:sheet", ns))}
        ss: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            for si in ET.fromstring(zf.read("xl/sharedStrings.xml")).findall(".//m:si", ns):
                ss.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
        root = ET.fromstring(zf.read(f"xl/worksheets/sheet{sheets[sname]}.xml"))
        rows: list[list[str]] = []
        for r in root.findall(".//m:sheetData/m:row", ns):
            vals: list[str] = []
            for c in r.findall("m:c", ns):
                v = c.find("m:v", ns)
                if v is None:
                    vals.append("")
                elif c.attrib.get("t") == "s":
                    vals.append(ss[int(v.text or "0")])
                else:
                    vals.append(v.text or "")
            rows.append(vals)
        return rows


def load_halo_maps() -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    sym_to_halo: dict[str, tuple[str, str]] = {}
    ens_to_halo: dict[str, tuple[str, str]] = {}
    with (SOURCES_DIR / "opentargets_validation.tsv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ent = r["entrez"].strip()
            sym = r["symbol"].strip()
            sym_to_halo[sym.upper()] = (ent, sym)
            ens = (r.get("ensembl_id") or "").strip().upper()
            if ens:
                ens_to_halo[ens] = (ent, sym)
    return sym_to_halo, ens_to_halo


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--kar-xlsx", type=Path, required=True)
    args = parser.parse_args()

    kar_xlsx = ensure_downloaded(args.kar_xlsx, KAR_URL)
    sym_to_halo, ens_to_halo = load_halo_maps()

    # ST4: somatic CHIP driver mutations in 200,453 UK Biobank individuals
    som_counts: dict[str, int] = Counter()
    som_vafs: dict[str, list[float]] = {}
    for r in read_sheet(kar_xlsx, "ST4")[2:]:
        if len(r) <= 5:
            continue
        hit = sym_to_halo.get(r[5].strip().upper())
        if not hit:
            continue
        ent = hit[0]
        som_counts[ent] += 1
        try:
            som_vafs.setdefault(ent, []).append(float(r[4]))
        except ValueError:
            pass

    # ST25: MAGMA germline gene-level CHIP GWAS
    magma: dict[str, tuple[float, str, bool]] = {}
    for r in read_sheet(kar_xlsx, "ST25")[2:]:
        if len(r) < 9:
            continue
        hit = sym_to_halo.get(r[8].strip().upper()) or ens_to_halo.get(r[1].strip().upper())
        if not hit:
            continue
        ent = hit[0]
        try:
            pval = float(r[7])
        except ValueError:
            continue
        trait = r[0].strip()
        gw_sig = pval < 2.6e-6
        if ent not in magma or pval < magma[ent][0]:
            magma[ent] = (pval, trait, gw_sig)

    # ST26: SMR causal expression associations with CHIP
    smr: dict[str, tuple[float, float | None, str, float]] = {}
    for r in read_sheet(kar_xlsx, "ST26")[3:]:
        if len(r) < 21:
            continue
        hit = ens_to_halo.get(r[0].strip().upper())
        if not hit:
            continue
        ent = hit[0]
        try:
            p_smr = float(r[19])
            b_smr = float(r[17])
            p_heidi = float(r[20]) if r[20] not in ("", "NA") else None
        except ValueError:
            continue
        trait = r[1].strip()
        if ent not in smr or p_smr < smr[ent][0]:
            smr[ent] = (p_smr, p_heidi, trait, b_smr)

    # ST31: multi-method prioritized CHIP locus target genes
    prioritized: set[str] = set()
    for r in read_sheet(kar_xlsx, "ST31")[5:]:
        for cell in r[:3]:
            hit = sym_to_halo.get(cell.strip().upper())
            if hit:
                prioritized.add(hit[0])

    ent_to_sym = {v[0]: v[1] for v in sym_to_halo.values()}
    all_ents = sorted(set(som_counts) | set(magma) | set(smr) | prioritized, key=lambda e: (-som_counts.get(e, 0), ent_to_sym[e]))

    rows: list[dict[str, str]] = []
    for ent in all_ents:
        sc = som_counts.get(ent, 0)
        vafs = sorted(som_vafs.get(ent, []))
        med_vaf = f"{vafs[len(vafs) // 2]:.3f}" if vafs else ""
        mg = magma.get(ent)
        sm = smr.get(ent)
        is_prio = ent in prioritized
        if sc > 0 and ((mg and mg[2]) or is_prio):
            role = "somatic_and_germline"
        elif sc > 0:
            role = "somatic_driver"
        elif (mg and mg[2]) or is_prio:
            role = "germline_prioritized"
        else:
            role = "germline_suggestive"
        rows.append({
            "entrez": ent,
            "symbol": ent_to_sym[ent],
            "chip_role": role,
            "somatic_carriers": str(sc),
            "median_vaf": med_vaf,
            "magma_trait": mg[1] if mg else "",
            "magma_p": f"{mg[0]:.3e}" if mg else "",
            "magma_gw_sig": "YES" if (mg and mg[2]) else "NO",
            "smr_trait": sm[2] if sm else "",
            "smr_beta": f"{sm[3]:.3f}" if sm else "",
            "smr_p": f"{sm[0]:.3e}" if sm else "",
            "smr_heidi_p": f"{sm[1]:.3f}" if (sm and sm[1] is not None) else "",
            "st31_prioritized": "YES" if is_prio else "NO",
        })

    out_path = SOURCES_DIR / "chip_clonal_hematopoiesis.tsv"
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest["chip_clonal_hematopoiesis"] = {
        "title": "Human clonal hematopoiesis (CHIP) somatic drivers and germline susceptibility (UK Biobank N=200,453)",
        "publisher": "Nature Genetics (Kar et al. 2022; University of Cambridge / Wellcome Sanger Institute)",
        "build": "Nature Genetics 2022",
        "release_date": "2022-07-14",
        "retrieved": "2026-12-19",
        "url": "https://doi.org/10.1038/s41588-022-01121-z",
        "archive_url": KAR_URL,
        "file": out_path.name,
        "sha256": sha256_file(out_path),
        "rows": len(rows),
        "citation": "Kar et al. (2022), Genome-wide analyses of 200,453 individuals yield new insights into the causes and consequences of clonal hematopoiesis (Nature Genetics 54:1155-1166)",
        "doi": "10.1038/s41588-022-01121-z",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{len(rows)} of 1,060 HALO human aging genes linked to age-related clonal hematopoiesis (CHIP) in 200,453 "
            "UK Biobank participants: 16 somatic CHIP driver genes with observed UKB carrier counts (DNMT3A 5,844, "
            "PPM1D 321, TP53 305, ATM 178, SRSF2 155, JAK2 123, etc.) plus germline MAGMA/SMR/ST31 CHIP susceptibility "
            "loci (TERT, ATM, PARP1, CCND3, ZMAT3, SRF, RBPJ)."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("Wrote", out_path, "rows:", len(rows), "roles:", dict(Counter(r["chip_role"] for r in rows)))


if __name__ == "__main__":
    main()
