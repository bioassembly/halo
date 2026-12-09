"""Prepare SHA-256-verified SenMayo (Saul et al., 2022, Nature Communications, CC BY 4.0) human SASP benchmark slice.

Downloads Supplementary Data 1 directly from Nature Communications (CC BY 4.0),
parses the official 'human' sheet using only Python stdlib (zipfile + ElementTree),
maps exact matches to HALO's 1,060 human aging genes (checking canonical symbols and
curated aliases/synonyms), and writes data/sources/senmayo_human.tsv.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OUT_PATH = SOURCES / "senmayo_human.tsv"

SENMAYO_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-32552-1"
    "/MediaObjects/41467_2022_32552_MOESM4_ESM.xlsx"
)
# Verified official HGNC alias mappings for legacy symbols in SenMayo Supplementary Data 1
HGNC_RENAMES = {
    "CTGF": "CCN2",
    "WISP1": "CCN4",
    "IL8": "CXCL8",
    "MIF": "MIF",
    "SERPINE1": "SERPINE1",
}


def load_halo_genes() -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    """Return (by_symbol, by_alias) mapping upper-case symbol -> (canonical_symbol, entrez_id)."""
    by_sym: dict[str, tuple[str, str]] = {}
    with (SOURCES / "genage_human.csv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            sym = row["symbol"].strip()
            entrez = row["entrez gene id"].strip()
            if sym and entrez:
                by_sym[sym.upper()] = (sym, entrez)
    with (SOURCES / "cellage3.tsv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sym = row["Gene symbol"].strip()
            entrez = row["Entrez ID"].strip()
            if sym and entrez and sym.upper() not in by_sym:
                by_sym[sym.upper()] = (sym, entrez)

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
    return by_sym, by_alias


def parse_xlsx_sheet1(data: bytes) -> list[list[str]]:
    z = zipfile.ZipFile(io.BytesIO(data))
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    shared: list[str] = []
    if "xl/sharedStrings.xml" in z.namelist():
        root = ET.fromstring(z.read("xl/sharedStrings.xml"))
        for si in root.findall("s:si", ns):
            shared.append("".join(t.text or "" for t in si.iter(f"{{{ns['s']}}}t")))
    sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    rows: list[list[str]] = []
    for row in sheet.findall(".//s:sheetData/s:row", ns):
        vals: list[str] = []
        for cell in row.findall("s:c", ns):
            ctype = cell.attrib.get("t")
            v = cell.find("s:v", ns)
            if v is None or v.text is None:
                vals.append("")
            elif ctype == "s":
                vals.append(shared[int(v.text)].strip())
            else:
                vals.append(v.text.strip())
        if any(vals):
            rows.append(vals)
    return rows


def main() -> None:
    req = urllib.request.Request(SENMAYO_URL, headers={"User-Agent": "HALO-prepare-senmayo/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        archive_bytes = resp.read()
    archive_sha = hashlib.sha256(archive_bytes).hexdigest()

    raw_rows = parse_xlsx_sheet1(archive_bytes)
    header = raw_rows[0]
    assert header[:4] == ["Gene(human)", "Classification", "State", "Reference"], f"Unexpected header: {header}"

    by_sym, by_alias = load_halo_genes()
    out_rows = []
    seen = set()
    matched = 0
    for row in raw_rows[1:]:
        padded = row + [""] * (4 - len(row))
        src_sym = padded[0].strip()
        if not src_sym or src_sym.upper() in seen:
            continue
        seen.add(src_sym.upper())
        classification = padded[1].strip()
        state = padded[2].strip()
        ref = padded[3].strip()

        key = src_sym.upper()
        hit = by_sym.get(key) or by_sym.get(HGNC_RENAMES.get(key, "")) or by_alias.get(key)
        halo_sym = hit[0] if hit else ""
        halo_entrez = hit[1] if hit else ""
        if hit:
            matched += 1
        out_rows.append({
            "senmayo_symbol": src_sym,
            "halo_symbol": halo_sym,
            "ncbi_gene_id": halo_entrez,
            "classification": classification,
            "state": state,
            "reference_ids": ref,
        })

    out_rows.sort(key=lambda r: r["senmayo_symbol"])
    with OUT_PATH.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["senmayo_symbol", "halo_symbol", "ncbi_gene_id", "classification", "state", "reference_ids"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(out_rows)

    file_sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    print(f"archive_sha256={archive_sha}")
    print(f"file_sha256={file_sha}")
    print(f"total_rows={len(out_rows)} halo_matched={matched}")
    from collections import Counter
    print("states:", Counter(r["state"] for r in out_rows))
    print("halo_matched_states:", Counter(r["state"] for r in out_rows if r["ncbi_gene_id"]))
    print("sample_matched:", [(r["senmayo_symbol"], r["halo_symbol"], r["state"]) for r in out_rows if r["ncbi_gene_id"]][:15])


if __name__ == "__main__":
    main()
