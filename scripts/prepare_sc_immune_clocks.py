"""Prepare Li et al. (Nature Aging 2025, CC BY 4.0) single-cell human immune aging clocks TSV.

Downloads and parses Supplementary Table 1 (`43587_2025_819_MOESM2_ESM.xlsx`) from:
Li et al. (2025), Single-cell immune aging clocks reveal inter-individual heterogeneity
during infection and vaccination, Nature Aging, DOI: 10.1038/s43587-025-00819-z (CC BY 4.0).

Extracts signed elastic-net aging-clock coefficients across all five primary human
circulating immune lineages (B, NK, MONO, CD8T, CD4T) restricted to HALO's 1,060 atlas genes.

Writes: `data/sources/sc_immune_clocks.tsv` and updates `data/sources/manifest.json`.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
MANIFEST_PATH = SOURCES / "manifest.json"
OUT_PATH = SOURCES / "sc_immune_clocks.tsv"

SOURCE_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs43587-025-00819-z/MediaObjects/"
    "43587_2025_819_MOESM2_ESM.xlsx"
)
NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS = {"s": NS_MAIN}

# Exact 4-column block offsets (coef, ensembl, gene, blank) verified in Supplementary Table 1.
LINEAGE_OFFSETS = (
    ("B", 0),
    ("NK", 4),
    ("MONO", 8),
    ("CD8T", 12),
    ("CD4T", 16),
)


def _fetch_bytes(url: str, cache_path: Path | None = None) -> bytes:
    if cache_path is not None and cache_path.is_file():
        return cache_path.read_bytes()
    req = urllib.request.Request(url, headers={"User-Agent": "HALO-DataPipeline/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        data = resp.read()
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_bytes(data)
    return data


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _col_index(ref: str) -> int:
    letters = "".join(ch for ch in ref if ch.isalpha())
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx - 1


def _load_halo_genes() -> dict[str, tuple[str, str]]:
    out: dict[str, tuple[str, str]] = {}
    with (SOURCES / "opentargets_targets.tsv").open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sym = (row.get("symbol") or "").strip()
            entrez = (row.get("entrez") or "").strip()
            if sym and entrez:
                out[sym.upper()] = (entrez, sym)
    return out


def build_sc_immune_clocks(cache_dir: Path | None) -> tuple[int, dict[str, int]]:
    halo_genes = _load_halo_genes()
    cache_path = (cache_dir / "nataging2025_scclock.xlsx") if cache_dir else None
    raw = _fetch_bytes(SOURCE_URL, cache_path)

    with zipfile.ZipFile(io.BytesIO(raw)) as zf:
        strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sroot.findall("s:si", NS):
                strings.append("".join(t.text or "" for t in si.findall(".//s:t", NS)))
        sheet_xml = ET.fromstring(zf.read("xl/worksheets/sheet1.xml"))

    all_rows = sheet_xml.findall(".//s:sheetData/s:row", NS)
    if len(all_rows) < 5:
        raise RuntimeError("Unexpected sheet1.xml layout in Li 2025 workbook")

    def parse_row(row_el) -> list[str]:
        cells: dict[int, str] = {}
        for c in row_el.findall("s:c", NS):
            ci = _col_index(c.attrib.get("r", "A1"))
            tp = c.attrib.get("t")
            v = c.find("s:v", NS)
            cells[ci] = "" if v is None else (strings[int(v.text or "0")] if tp == "s" else (v.text or ""))
        return [cells.get(i, "") for i in range(20)]

    # Verify lineage headers on row index 1
    hdr = parse_row(all_rows[1])
    for lin, off in LINEAGE_OFFSETS:
        if hdr[off].strip().upper() != lin:
            raise RuntimeError(f"Expected lineage '{lin}' at col {off}, got {hdr[off]!r}")

    by_gene: dict[str, dict[str, float]] = {}
    for row_el in all_rows[3:]:
        vals = parse_row(row_el)
        for lin, off in LINEAGE_OFFSETS:
            coef_s = vals[off].strip()
            sym_u = vals[off + 2].strip().upper()
            if not coef_s or sym_u not in halo_genes:
                continue
            try:
                coef = float(coef_s)
            except ValueError:
                continue
            if coef == 0.0:
                continue
            by_gene.setdefault(sym_u, {})[lin] = coef

    out_rows: list[dict[str, str]] = []
    stats = {"genes": 0, "multi_lineage": 0, "accelerates": 0, "youthful": 0, "divergent": 0}
    for sym_u, weights in sorted(by_gene.items()):
        entrez, sym = halo_genes[sym_u]
        pos = any(v > 0 for v in weights.values())
        neg = any(v < 0 for v in weights.values())
        if pos and neg:
            direction = "lineage_divergent"
            stats["divergent"] += 1
        elif pos:
            direction = "accelerates_immune_age"
            stats["accelerates"] += 1
        else:
            direction = "youthful_immune"
            stats["youthful"] += 1
        if len(weights) >= 2:
            stats["multi_lineage"] += 1
        stats["genes"] += 1
        dominant_lin, dominant_coef = max(weights.items(), key=lambda kv: abs(kv[1]))
        lin_order = [lin for lin, _ in LINEAGE_OFFSETS if lin in weights]
        out_rows.append(
            {
                "entrez": entrez,
                "symbol": sym,
                "lineage_count": str(len(weights)),
                "lineages": "|".join(lin_order),
                "direction": direction,
                "dominant_lineage": dominant_lin,
                "dominant_coef": f"{dominant_coef:.4f}",
                "b_coef": f"{weights['B']:.4f}" if "B" in weights else "",
                "nk_coef": f"{weights['NK']:.4f}" if "NK" in weights else "",
                "mono_coef": f"{weights['MONO']:.4f}" if "MONO" in weights else "",
                "cd8t_coef": f"{weights['CD8T']:.4f}" if "CD8T" in weights else "",
                "cd4t_coef": f"{weights['CD4T']:.4f}" if "CD4T" in weights else "",
            }
        )

    out_rows.sort(key=lambda r: (-int(r["lineage_count"]), -abs(float(r["dominant_coef"])), r["symbol"]))
    fieldnames = [
        "entrez", "symbol", "lineage_count", "lineages", "direction",
        "dominant_lineage", "dominant_coef", "b_coef", "nk_coef",
        "mono_coef", "cd8t_coef", "cd4t_coef",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)
    return len(out_rows), stats


def update_manifest(rows: int, stats: dict[str, int]) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest["sc_immune_clocks"] = {
        "title": "Human single-cell immune aging clock elastic-net gene weights (5 circulating lineages)",
        "publisher": "Nature Aging (Li et al. 2025; HZI / Radboudumc)",
        "build": "Nature Aging 2025",
        "release_date": "2025-03-05",
        "retrieved": date.today().isoformat(),
        "url": "https://doi.org/10.1038/s43587-025-00819-z",
        "archive_url": SOURCE_URL,
        "file": OUT_PATH.name,
        "sha256": _sha256_file(OUT_PATH),
        "rows": rows,
        "citation": (
            "Li et al. (2025), Single-cell immune aging clocks reveal inter-individual "
            "heterogeneity during infection and vaccination (Nature Aging 5:664-678)"
        ),
        "doi": "10.1038/s43587-025-00819-z",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{rows} of 1,060 HALO human aging genes with non-zero elastic-net single-cell "
            f"immune aging clock coefficients across B cells, NK cells, monocytes, CD8+ T cells, "
            f"and CD4+ T cells ({stats['multi_lineage']} multi-lineage, {stats['accelerates']} "
            f"age-accelerating, {stats['youthful']} youthful, {stats['divergent']} lineage-divergent)."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Prepare Li 2025 single-cell immune aging clocks TSV.")
    parser.add_argument("--cache-dir", type=Path, default=None)
    args = parser.parse_args()
    rows, stats = build_sc_immune_clocks(args.cache_dir)
    print(f"Wrote {OUT_PATH} ({rows} rows): {stats}")
    update_manifest(rows, stats)
    print(f"Updated {MANIFEST_PATH} with sc_immune_clocks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
