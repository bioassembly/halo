#!/usr/bin/env python3
"""Prepare HALO's human UK Biobank Pharma Proteomics (Sun et al. 2023 Nature, N=54,219, CC BY 4.0) table.

Extracts N=54,219 human plasma age/sex/BMI associations (ST5), human Age*Sex
sex-dimorphic aging interactions (ST6), genome-wide significant primary cis-pQTL
genetic instruments (ST10), cis-pQTL SNP heritability (ST19), and cis-pQTL to
GTEx tissue eQTL colocalization PP.H4 (ST26) matched to HALO's 1,060 human genes
by exact UniProtKB accession or HGNC symbol.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

SUN2023_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06592-6/"
    "MediaObjects/41586_2023_6592_MOESM3_ESM.xlsx"
)
NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"


def _col_index(cell_ref: str) -> int:
    col = 0
    for ch in cell_ref:
        if ch.isalpha():
            col = col * 26 + (ord(ch.upper()) - ord("A") + 1)
        else:
            break
    return col - 1


def _read_sheets(xlsx_path: Path, wanted: set[str]) -> dict[str, list[list[str]]]:
    out: dict[str, list[list[str]]] = {}
    with zipfile.ZipFile(xlsx_path) as zf:
        ss: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall(f"{{{NS_MAIN}}}si"):
                ss.append("".join(t.text or "" for t in si.iter(f"{{{NS_MAIN}}}t")))
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        for sh in wb.findall(f".//{{{NS_MAIN}}}sheet"):
            name = sh.attrib["name"]
            if name not in wanted:
                continue
            rid = sh.attrib[f"{{{NS_REL}}}id"]
            target = "xl/" + rid_to_target[rid].lstrip("/")
            if target.startswith("xl/xl/"):
                target = target[3:]
            rows: list[list[str]] = []
            with zf.open(target) as sf:
                for _ev, elem in ET.iterparse(sf, events=("end",)):
                    if elem.tag != f"{{{NS_MAIN}}}row":
                        continue
                    vals: list[str] = []
                    for c in elem:
                        idx = _col_index(c.attrib.get("r", ""))
                        while len(vals) <= idx:
                            vals.append("")
                        t = c.attrib.get("t")
                        v = c.find(f"{{{NS_MAIN}}}v")
                        if v is None or v.text is None:
                            vals[idx] = ""
                        elif t == "s":
                            vals[idx] = ss[int(v.text)]
                        else:
                            vals[idx] = v.text
                    rows.append(vals)
                    elem.clear()
            out[name] = rows
    return out


def _f(val: str) -> float | None:
    s = (val or "").strip()
    if not s or s.upper() in ("NA", "NAN", "NULL", "-"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _load_halo_maps(root: Path) -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    by_sym: dict[str, tuple[str, str]] = {}
    by_uniprot: dict[str, tuple[str, str]] = {}
    with (root / "data/sources/opentargets_targets.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            entrez = r["entrez"].strip()
            sym = r["symbol"].strip()
            by_sym[sym.upper()] = (entrez, sym)
    with (root / "data/sources/structural_druggability.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            u = (r.get("uniprot_id") or "").strip().upper()
            if u:
                by_uniprot[u] = (r["entrez"].strip(), r["symbol"].strip())
    return by_sym, by_uniprot


def _match_ukb_protein(
    protein_id: str,
    by_sym: dict[str, tuple[str, str]],
    by_uniprot: dict[str, tuple[str, str]],
    fallback_uniprot: str = "",
) -> tuple[str, str] | None:
    parts = (protein_id or "").split(":")
    sym_raw = parts[0].strip() if parts else ""
    uni_raw = (parts[1].strip() if len(parts) > 1 else fallback_uniprot).upper()
    for u in uni_raw.replace("_", ";").split(";"):
        u = u.strip()
        if u and u in by_uniprot:
            return by_uniprot[u]
    for s in sym_raw.replace("_", ";").split(";"):
        s = s.strip().upper()
        if s and s in by_sym:
            return by_sym[s]
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="Path to local Sun 2023 MOESM3 xlsx")
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/sources/ukb_pqtl_proteomics.tsv"),
        help="Output TSV path",
    )
    args = parser.parse_args()
    root = Path(__file__).resolve().parent.parent
    xlsx_path = args.input
    if not xlsx_path or not xlsx_path.is_file():
        cache = root / ".cache/sun2023_ukbppp.xlsx"
        cache.parent.mkdir(parents=True, exist_ok=True)
        if not cache.is_file():
            req = urllib.request.Request(SUN2023_URL, headers={"User-Agent": "HALO-builder/1.0"})
            with urllib.request.urlopen(req, timeout=90) as r:
                cache.write_bytes(r.read())
        xlsx_path = cache

    archive_sha = hashlib.sha256(xlsx_path.read_bytes()).hexdigest()
    by_sym, by_uniprot = _load_halo_maps(root)
    sheets = _read_sheets(xlsx_path, {"ST5", "ST6", "ST10", "ST19", "ST26"})

    records: dict[str, dict] = {}

    def ensure(entrez: str, sym: str, ukb_id: str) -> dict:
        rec = records.get(entrez)
        if rec is None:
            rec = {
                "entrez": entrez,
                "symbol": sym,
                "ukb_protein_id": ukb_id,
                "age_beta": None,
                "age_log10p": None,
                "sex_male_beta": None,
                "sex_log10p": None,
                "bmi_beta": None,
                "age_sex_beta": None,
                "age_sex_log10p": None,
                "cis_pqtl_rsid": "",
                "cis_pqtl_beta": None,
                "cis_pqtl_log10p": None,
                "cis_h2": None,
                "total_h2": None,
                "gtex_coloc_count": 0,
                "gtex_coloc_max_pph4": None,
                "gtex_coloc_tissues": [],
                "gtex_coloc_concordant": "",
            }
            records[entrez] = rec
        return rec

    # ST5: Age (cols 2,3,4), Sex male (5,6,7), BMI (8,9,10)
    for row in sheets["ST5"][4:]:
        if len(row) < 11:
            continue
        hit = _match_ukb_protein(row[0], by_sym, by_uniprot)
        if not hit:
            continue
        rec = ensure(hit[0], hit[1], row[0].strip())
        ab, alp = _f(row[2]), _f(row[4])
        if alp is not None and (rec["age_log10p"] is None or alp > rec["age_log10p"]):
            rec["age_beta"] = ab
            rec["age_log10p"] = alp
            rec["sex_male_beta"] = _f(row[5])
            rec["sex_log10p"] = _f(row[7])
            rec["bmi_beta"] = _f(row[8])
            rec["ukb_protein_id"] = row[0].strip()

    # ST6: Age*Sex interaction (cols 5,6,7)
    for row in sheets["ST6"][4:]:
        if len(row) < 8:
            continue
        hit = _match_ukb_protein(row[0], by_sym, by_uniprot)
        if not hit:
            continue
        rec = ensure(hit[0], hit[1], row[0].strip())
        asb, aslp = _f(row[5]), _f(row[7])
        if aslp is not None and (rec["age_sex_log10p"] is None or aslp > rec["age_sex_log10p"]):
            rec["age_sex_beta"] = asb
            rec["age_sex_log10p"] = aslp

    # ST10: Combined cohort significant pQTLs (p < 1.7e-11); keep strongest primary cis-pQTL
    for row in sheets["ST10"][4:]:
        if len(row) < 18 or row[16].strip().lower() != "cis":
            continue
        hit = _match_ukb_protein(row[7], by_sym, by_uniprot, fallback_uniprot=row[9])
        if not hit:
            continue
        rec = ensure(hit[0], hit[1], row[7].strip())
        lp = _f(row[14])
        beta = _f(row[12])
        rsid = row[10].strip()
        if lp is not None and (rec["cis_pqtl_log10p"] is None or lp > rec["cis_pqtl_log10p"]):
            rec["cis_pqtl_rsid"] = rsid
            rec["cis_pqtl_beta"] = beta
            rec["cis_pqtl_log10p"] = lp

    # ST19: Heritability (col 1 = cis_pQTL_h2, col 5 = total_h2)
    for row in sheets["ST19"][3:]:
        if len(row) < 6:
            continue
        hit = _match_ukb_protein(row[0], by_sym, by_uniprot)
        if not hit:
            continue
        rec = ensure(hit[0], hit[1], row[0].strip())
        ch2 = _f(row[1])
        th2 = _f(row[5])
        if ch2 is not None and (rec["cis_h2"] is None or ch2 > rec["cis_h2"]):
            rec["cis_h2"] = ch2
            rec["total_h2"] = th2

    # ST26: cis-pQTL <-> GTEx eQTL colocalization
    for row in sheets["ST26"][3:]:
        if len(row) < 9:
            continue
        hit = _match_ukb_protein(row[0], by_sym, by_uniprot)
        if not hit:
            continue
        rec = ensure(hit[0], hit[1], row[0].strip())
        p_dir = row[2].strip()
        try:
            coloc_n = int(float(row[4]))
        except ValueError:
            coloc_n = 0
        tissues = [t.strip() for t in row[5].split(",") if t.strip()]
        e_dirs = [d.strip() for d in row[6].split(",") if d.strip()]
        pph4s = [x for x in (_f(v) for v in row[8].split(",")) if x is not None]
        max_pph4 = max(pph4s) if pph4s else None
        if coloc_n > rec["gtex_coloc_count"] or (
            max_pph4 is not None and (rec["gtex_coloc_max_pph4"] is None or max_pph4 > rec["gtex_coloc_max_pph4"])
        ):
            rec["gtex_coloc_count"] = coloc_n
            rec["gtex_coloc_max_pph4"] = max_pph4
            rec["gtex_coloc_tissues"] = tissues[:4]
            if p_dir in ("+", "-") and e_dirs:
                same = sum(1 for d in e_dirs if d == p_dir)
                opp = sum(1 for d in e_dirs if d in ("+", "-") and d != p_dir)
                rec["gtex_coloc_concordant"] = "concordant" if same > 0 and opp == 0 else "discordant" if opp > 0 and same == 0 else "mixed"

    # Sort deterministically by Entrez numeric ID
    ordered = sorted(records.values(), key=lambda r: int(r["entrez"]))
    out_path = root / args.out if not args.out.is_absolute() else args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "entrez", "symbol", "ukb_protein_id",
        "age_beta", "age_log10p", "sex_male_beta", "sex_log10p", "bmi_beta",
        "age_sex_beta", "age_sex_log10p", "sex_dimorphic",
        "cis_pqtl_rsid", "cis_pqtl_beta", "cis_pqtl_log10p",
        "cis_h2", "total_h2",
        "gtex_coloc_count", "gtex_coloc_max_pph4", "gtex_coloc_tissues", "gtex_coloc_concordant",
    ]

    def fmt(v: float | None, nd: int = 4) -> str:
        return "" if v is None else f"{v:.{nd}f}"

    with out_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in ordered:
            sex_dim = "YES" if (r["age_sex_log10p"] is not None and r["age_sex_log10p"] >= 4.77) else "NO"
            w.writerow({
                "entrez": r["entrez"],
                "symbol": r["symbol"],
                "ukb_protein_id": r["ukb_protein_id"],
                "age_beta": fmt(r["age_beta"], 4),
                "age_log10p": fmt(r["age_log10p"], 2),
                "sex_male_beta": fmt(r["sex_male_beta"], 4),
                "sex_log10p": fmt(r["sex_log10p"], 2),
                "bmi_beta": fmt(r["bmi_beta"], 4),
                "age_sex_beta": fmt(r["age_sex_beta"], 4),
                "age_sex_log10p": fmt(r["age_sex_log10p"], 2),
                "sex_dimorphic": sex_dim,
                "cis_pqtl_rsid": r["cis_pqtl_rsid"],
                "cis_pqtl_beta": fmt(r["cis_pqtl_beta"], 4),
                "cis_pqtl_log10p": fmt(r["cis_pqtl_log10p"], 2),
                "cis_h2": fmt(r["cis_h2"], 4),
                "total_h2": fmt(r["total_h2"], 4),
                "gtex_coloc_count": r["gtex_coloc_count"] if r["gtex_coloc_count"] > 0 else "",
                "gtex_coloc_max_pph4": fmt(r["gtex_coloc_max_pph4"], 4),
                "gtex_coloc_tissues": "|".join(r["gtex_coloc_tissues"]),
                "gtex_coloc_concordant": r["gtex_coloc_concordant"],
            })

    out_sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    cis_n = sum(1 for r in ordered if r["cis_pqtl_rsid"])
    coloc_n = sum(1 for r in ordered if r["gtex_coloc_max_pph4"] is not None and r["gtex_coloc_max_pph4"] >= 0.8)
    sex_n = sum(1 for r in ordered if r["age_sex_log10p"] is not None and r["age_sex_log10p"] >= 4.77)
    age_n = sum(1 for r in ordered if r["age_beta"] is not None and r["age_log10p"] is not None and r["age_log10p"] >= 4.77)
    print(f"Wrote {out_path} ({len(ordered)} rows)")
    print(f"  archive_sha256={archive_sha}")
    print(f"  file_sha256   ={out_sha}")
    print(f"  cis-pQTL={cis_n} | GTEx coloc(PP.H4>=0.8)={coloc_n} | Age*Sex dimorphic={sex_n} | UKB age sig={age_n}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
