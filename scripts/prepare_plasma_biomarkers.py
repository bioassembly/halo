"""Prepare SHA-256-verified human plasma proteomic aging biomarkers slice.

Combines two open-access CC BY 4.0 human plasma proteomics aging benchmarks:
1. Oh et al. (2023, Nature, DOI 10.1038/s41586-023-06802-1, PMID 38057571, CC BY 4.0):
   - ST3: SomaScan v4 plasma protein annotation (exact NCBI EntrezGeneID mapping)
   - ST5 / ST7: 11 organ-specific human plasma aging clocks + conventional/organismal clocks
   - ST25: Linear regression of plasma protein levels with age and sex across 3,774 healthy humans (4 cohorts)
2. Argentieri et al. (2024, Nature Medicine, DOI 10.1038/s41591-024-03164-7, PMID 39117878, CC BY 4.0):
   - TS1: 204 UK Biobank Olink Explore ProtAge mortality-predictive plasma aging proteins
   - TS2: Top 20 ProtAge20 core mortality clock plasma proteins

Uses only Python stdlib (streaming zipfile + xml.etree.ElementTree.iterparse) so large
workbooks parse cleanly in low memory. Writes data/sources/plasma_biomarkers.tsv.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OUT_PATH = SOURCES / "plasma_biomarkers.tsv"

OH_2023_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06802-1"
    "/MediaObjects/41586_2023_6802_MOESM5_ESM.xlsx"
)
ARGENTIERI_2024_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-024-03164-7"
    "/MediaObjects/41591_2024_3164_MOESM3_ESM.xlsx"
)

NS_M = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
NS_REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def load_halo_genes() -> tuple[dict[str, str], dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    """Return (by_entrez, by_symbol, by_alias) for HALO's 1,060 human aging genes."""
    by_entrez: dict[str, str] = {}
    by_sym: dict[str, tuple[str, str]] = {}
    with (SOURCES / "genage_human.csv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            sym = row["symbol"].strip()
            entrez = row["entrez gene id"].strip()
            if sym and entrez:
                by_entrez[entrez] = sym
                by_sym[sym.upper()] = (sym, entrez)
    with (SOURCES / "cellage3.tsv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sym = row["Gene symbol"].strip()
            entrez = row["Entrez ID"].strip()
            if sym and entrez and entrez not in by_entrez:
                by_entrez[entrez] = sym
                by_sym.setdefault(sym.upper(), (sym, entrez))

    by_alias: dict[str, tuple[str, str]] = {}
    syn_path = ROOT / "data" / "seed" / "synonyms.json"
    if syn_path.exists():
        raw = json.loads(syn_path.read_text(encoding="utf-8"))
        for canonical, aliases in raw.get("genes", {}).items():
            hit = by_sym.get(canonical.upper())
            if not hit:
                continue
            for alias in aliases:
                by_alias.setdefault(alias.upper(), hit)
    return by_entrez, by_sym, by_alias


def open_xlsx(path: Path) -> tuple[zipfile.ZipFile, dict[str, str], list[str]]:
    z = zipfile.ZipFile(path)
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    rel_map = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
    sst: list[str] = []
    if "xl/sharedStrings.xml" in z.namelist():
        with z.open("xl/sharedStrings.xml") as sf:
            for _, el in ET.iterparse(sf, events=("end",)):
                if el.tag == NS_M + "si":
                    sst.append("".join(t.text or "" for t in el.iter(NS_M + "t")))
                    el.clear()
    sheets: dict[str, str] = {}
    for sh in wb.findall(f".//{NS_M}sheet"):
        name = sh.attrib["name"]
        target = rel_map[sh.attrib[NS_REL + "id"]].lstrip("/")
        if not target.startswith("xl/"):
            target = "xl/" + target
        sheets[name] = target
    return z, sheets, sst


def stream_rows(z: zipfile.ZipFile, target: str, sst: list[str]) -> list[list[str]]:
    rows: list[list[str]] = []
    with z.open(target) as sf:
        for _, el in ET.iterparse(sf, events=("end",)):
            if el.tag == NS_M + "row":
                vals: list[str] = []
                for c in el.findall(NS_M + "c"):
                    ctype = c.attrib.get("t")
                    v = c.find(NS_M + "v")
                    if v is None:
                        is_el = c.find(NS_M + "is")
                        vals.append(
                            "".join(x.text or "" for x in is_el.iter(NS_M + "t")).strip()
                            if is_el is not None
                            else ""
                        )
                    elif ctype == "s":
                        vals.append(sst[int(v.text or "0")].strip())
                    else:
                        vals.append((v.text or "").strip())
                rows.append(vals)
                el.clear()
    return rows


def download_to(url: str, dest: Path) -> Path:
    req = urllib.request.Request(url, headers={"User-Agent": "HALO-prepare-plasma-biomarkers/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        dest.write_bytes(resp.read())
    return dest


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--oh-xlsx", type=Path, default=None, help="Optional local path to Oh 2023 MOESM5 xlsx")
    parser.add_argument(
        "--argentieri-xlsx", type=Path, default=None, help="Optional local path to Argentieri 2024 MOESM3 xlsx"
    )
    args = parser.parse_args()

    cache_dir = ROOT / ".cache"
    cache_dir.mkdir(exist_ok=True)
    oh_path = args.oh_xlsx or (cache_dir / "oh2023_moesm5.xlsx")
    arg_path = args.argentieri_xlsx or (cache_dir / "argentieri2024_moesm3.xlsx")
    if not oh_path.exists():
        download_to(OH_2023_URL, oh_path)
    if not arg_path.exists():
        download_to(ARGENTIERI_2024_URL, arg_path)

    oh_sha = sha256_file(oh_path)
    arg_sha = sha256_file(arg_path)

    by_entrez, by_sym, by_alias = load_halo_genes()

    # 1. Parse Oh et al. 2023 (Nature, CC BY 4.0)
    z_oh, sheets_oh, sst_oh = open_xlsx(oh_path)
    st3 = stream_rows(z_oh, sheets_oh["ST3"], sst_oh)
    soma_meta: dict[str, tuple[str, str, str]] = {}  # somamer -> (entrez, symbol, uniprot)
    for r in st3[1:]:
        if len(r) < 8:
            continue
        soma = r[0]
        uniprot = r[6].split()[0] if r[6] else ""
        for eid in r[7].replace("|", " ").replace(";", " ").split():
            if eid in by_entrez:
                soma_meta[soma] = (eid, by_entrez[eid], uniprot)
                break

    # Organ-enriched plasma clock inputs (ST5)
    st5 = stream_rows(z_oh, sheets_oh["ST5"], sst_oh)
    st5_header = st5[0]
    organ_enriched: dict[str, set[str]] = {}
    for r in st5[1:]:
        for idx, organ in enumerate(st5_header):
            if idx < len(r) and r[idx] in soma_meta:
                if organ not in ("Conventional", "Organismal"):
                    organ_enriched.setdefault(soma_meta[r[idx]][0], set()).add(organ)

    # Elastic-net organ clock coefficients (ST7)
    st7 = stream_rows(z_oh, sheets_oh["ST7"], sst_oh)
    organ_coef: dict[str, tuple[str, float]] = {}  # entrez -> (organ, mean_coef)
    conv_coef: dict[str, float] = {}
    for r in st7[1:]:
        if len(r) < 5 or r[1] not in soma_meta:
            continue
        organ = r[0]
        try:
            coef = float(r[2])
        except ValueError:
            continue
        if abs(coef) < 1e-4:
            continue
        eid = soma_meta[r[1]][0]
        if organ == "Conventional":
            if eid not in conv_coef or abs(coef) > abs(conv_coef[eid]):
                conv_coef[eid] = coef
        elif organ != "Organismal":
            prev = organ_coef.get(eid)
            if prev is None or abs(coef) > abs(prev[1]):
                organ_coef[eid] = (organ, coef)

    # Linear regression with age & sex across 3,774 healthy humans (ST25)
    st25 = stream_rows(z_oh, sheets_oh["ST25"], sst_oh)
    oh_records: dict[str, dict] = {}
    for r in st25[1:]:
        if len(r) < 7 or r[0] not in soma_meta:
            continue
        eid, sym, uniprot = soma_meta[r[0]]
        try:
            age_beta = float(r[1])
            age_pval = float(r[2])
            age_qval = float(r[3])
            sex_beta = float(r[4])
            sex_qval = float(r[6])
        except ValueError:
            continue
        prev = oh_records.get(eid)
        # Keep the most significant SomaScan assay when multiple aptamers target the same gene
        if prev is None or age_qval < prev["age_qval"] or (
            age_qval == prev["age_qval"] and abs(age_beta) > abs(prev["age_beta"])
        ):
            oh_records[eid] = {
                "entrez_id": eid,
                "symbol": sym,
                "uniprot": uniprot,
                "age_beta": age_beta,
                "age_pval": age_pval,
                "age_qval": age_qval,
                "sex_f_beta": sex_beta,
                "sex_f_qval": sex_qval,
            }
    z_oh.close()

    # 2. Parse Argentieri et al. 2024 (Nature Medicine, CC BY 4.0)
    z_arg, sheets_arg, sst_arg = open_xlsx(arg_path)
    protage_ids: dict[str, tuple[str, str]] = {}  # entrez -> (symbol, uniprot)
    protage20_ids: set[str] = set()
    for sheet_name, is_20 in (("TS1. ProtAge APs", False), ("TS2. ProtAge20 APs", True)):
        rows = stream_rows(z_arg, sheets_arg[sheet_name], sst_arg)
        for r in rows[1:]:
            if not r or not r[0].strip():
                continue
            key = r[0].strip().upper()
            uniprot = r[2].strip() if len(r) > 2 else ""
            hit = by_sym.get(key) or by_alias.get(key)
            if hit:
                sym, eid = hit
                protage_ids[eid] = (sym, uniprot)
                if is_20:
                    protage20_ids.add(eid)
    z_arg.close()

    # 3. Merge into one deterministic TSV
    all_ids = sorted(set(oh_records) | set(protage_ids), key=lambda eid: by_entrez[eid])
    out_rows = []
    counts = {
        "total": 0,
        "increases": 0,
        "decreases": 0,
        "invariant": 0,
        "protage_only": 0,
        "organ_clock": 0,
        "protage": 0,
        "protage20": 0,
    }
    for eid in all_ids:
        oh = oh_records.get(eid)
        in_protage = eid in protage_ids
        in_protage20 = eid in protage20_ids
        uniprot = (oh["uniprot"] if oh and oh["uniprot"] else "") or (protage_ids[eid][1] if in_protage else "")

        if oh:
            if oh["age_qval"] < 0.05:
                direction = "increases" if oh["age_beta"] > 0 else "decreases"
            else:
                direction = "invariant"
        else:
            direction = "protage_only"

        org = ""
        org_coef = ""
        if eid in organ_coef:
            org, cval = organ_coef[eid]
            org_coef = f"{cval:.4f}"
        elif eid in organ_enriched:
            org = sorted(organ_enriched[eid])[0]

        sources = []
        if oh:
            sources.append("Oh2023")
        if in_protage:
            sources.append("Argentieri2024")

        counts["total"] += 1
        counts[direction] += 1
        if org:
            counts["organ_clock"] += 1
        if in_protage:
            counts["protage"] += 1
        if in_protage20:
            counts["protage20"] += 1

        out_rows.append(
            [
                eid,
                by_entrez[eid],
                uniprot,
                direction,
                f"{oh['age_beta']:.6f}" if oh else "",
                f"{oh['age_pval']:.3e}" if oh else "",
                f"{oh['age_qval']:.3e}" if oh else "",
                f"{oh['sex_f_beta']:.6f}" if oh else "",
                f"{oh['sex_f_qval']:.3e}" if oh else "",
                org,
                org_coef,
                f"{conv_coef[eid]:.4f}" if eid in conv_coef else "",
                "1" if in_protage else "0",
                "1" if in_protage20 else "0",
                ";".join(sources),
            ]
        )

    header = [
        "entrez_id",
        "symbol",
        "uniprot",
        "age_direction",
        "age_beta",
        "age_pval",
        "age_qval",
        "sex_f_beta",
        "sex_f_qval",
        "organ_clock",
        "organ_clock_coef",
        "conventional_clock_coef",
        "protage",
        "protage20",
        "sources",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(out_rows)

    out_sha = sha256_file(OUT_PATH)
    print(f"Wrote {OUT_PATH} ({len(out_rows)} rows, sha256={out_sha})")
    print(f"Oh 2023 archive sha256:        {oh_sha}")
    print(f"Argentieri 2024 archive sha256:{arg_sha}")
    print("Counts:", json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
