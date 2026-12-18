"""Prepare CC BY 4.0 human intervention datasets for HALO.

Downloads and parses two peer-reviewed, open-license (CC BY 4.0) human
interventional perturbation resources restricted to HALO's 1,060 atlas genes:

1. MetaMEx human skeletal-muscle exercise & physical inactivity meta-analysis
   (Pillon et al., Nature Communications 2020, DOI 10.1038/s41467-019-13869-w,
   CC BY 4.0; Source Data MOESM6 sheet Fig2E-I, 66 human clinical cohorts).
   Output: `data/sources/metamex_exercise.tsv`

2. Maturation Phase Transient Reprogramming (OSKM) in human fibroblasts
   (Gill et al., eLife 2022, DOI 10.7554/eLife.71624, CC BY 4.0;
   Supplementary File 3 `elife-71624-supp3-v2.xlsx`).
   Output: `data/sources/mptr_reprogramming.tsv`

Uses only the Python standard library (zero external dependencies) and updates
`data/sources/manifest.json` with exact SHA-256 digests and row counts.

Usage:
    python3 scripts/prepare_human_interventions.py
    python3 scripts/prepare_human_interventions.py --cache-dir /path/to/cache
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
METAMEX_OUT = SOURCES / "metamex_exercise.tsv"
MPTR_OUT = SOURCES / "mptr_reprogramming.tsv"

METAMEX_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-019-13869-w/MediaObjects/"
    "41467_2019_13869_MOESM6_ESM.xlsx"
)
MPTR_URL = "https://cdn.elifesciences.org/articles/71624/elife-71624-supp3-v2.xlsx"

NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS = {"s": NS_MAIN, "r": NS_REL}

FDR_CUTOFF = 0.05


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


def _read_xlsx_sheets(xlsx_bytes: bytes, wanted_sheets: set[str] | None = None) -> dict[str, list[list[str]]]:
    result: dict[str, list[list[str]]] = {}
    with zipfile.ZipFile(io.BytesIO(xlsx_bytes)) as zf:
        strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sroot.findall("s:si", NS):
                strings.append("".join(t.text or "" for t in si.findall(".//s:t", NS)))

        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rel_map = {el.attrib["Id"]: el.attrib["Target"] for el in rels}

        for sh in wb.findall(".//s:sheet", NS):
            name = sh.attrib["name"]
            if wanted_sheets is not None and name not in wanted_sheets:
                continue
            rid = sh.attrib[f"{{{NS_REL}}}id"]
            target = rel_map[rid].lstrip("/")
            if not target.startswith("xl/"):
                target = "xl/" + target
            if target not in zf.namelist():
                continue
            root = ET.fromstring(zf.read(target))
            rows: list[list[str]] = []
            max_cols = 0
            for row_el in root.findall(".//s:sheetData/s:row", NS):
                cells: dict[int, str] = {}
                for c in row_el.findall("s:c", NS):
                    ci = _col_index(c.attrib.get("r", "A1"))
                    tp = c.attrib.get("t")
                    v = c.find("s:v", NS)
                    if v is None:
                        is_el = c.find("s:is", NS)
                        val = "".join(t.text or "" for t in is_el.findall(".//s:t", NS)) if is_el is not None else ""
                    elif tp == "s":
                        val = strings[int(v.text or "0")]
                    else:
                        val = v.text or ""
                    cells[ci] = val
                if cells:
                    max_cols = max(max_cols, max(cells.keys()) + 1)
                    rows.append([cells.get(i, "") for i in range(max_cols)])
            result[name] = rows
    return result


def _load_halo_symbols() -> dict[str, tuple[str, str]]:
    """Return upper-case symbol -> (entrez, canonical symbol) for HALO's exact 1,060 atlas genes."""
    canonical: dict[str, tuple[str, str]] = {}
    ot_path = SOURCES / "opentargets_targets.tsv"
    with ot_path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sym = (row.get("symbol") or "").strip()
            entrez = (row.get("entrez") or "").strip()
            if sym and entrez:
                canonical[sym.upper()] = (entrez, sym)
    return canonical


def _load_gtex_muscle_aging() -> dict[str, str]:
    """Return upper-case symbol -> GTEx v8 skeletal muscle aging direction ('up' or 'down')."""
    out: dict[str, str] = {}
    p = SOURCES / "tissue_aging_degs.tsv"
    if not p.is_file():
        return out
    with p.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("organ") != "muscle":
                continue
            sym = (row.get("symbol") or "").strip().upper()
            d = (row.get("direction") or "").strip().lower()
            if sym and d.startswith("up"):
                out[sym] = "up"
            elif sym and d.startswith("down"):
                out[sym] = "down"
    return out


def _fmt_float(val: str, digits: int = 4) -> str:
    try:
        num = float(val)
    except (TypeError, ValueError):
        return ""
    if num != num:  # NaN
        return ""
    return f"{num:.{digits}f}"


def _fmt_pval(val: str) -> str:
    try:
        num = float(val)
    except (TypeError, ValueError):
        return ""
    if num != num:
        return ""
    return f"{num:.3e}" if num < 0.001 else f"{num:.4f}"


def _parse_float(val: str) -> float | None:
    try:
        num = float(val)
        return None if num != num else num
    except (TypeError, ValueError):
        return None


def build_metamex(
    halo_symbols: dict[str, tuple[str, str]],
    muscle_aging: dict[str, str],
    cache_dir: Path | None,
) -> tuple[int, dict[str, int]]:
    cache_path = (cache_dir / "metamex_moesm6.xlsx") if cache_dir else None
    raw = _fetch_bytes(METAMEX_URL, cache_path)
    sheets = _read_xlsx_sheets(raw, wanted_sheets={"Fig2E-I"})
    rows = sheets.get("Fig2E-I", [])
    if not rows:
        raise RuntimeError("MetaMEx sheet Fig2E-I not found in MOESM6_ESM.xlsx")

    header = rows[0]
    hidx = {name: i for i, name in enumerate(header)}
    modalities = ("TR", "TA", "AA", "AR", "IN")
    for mod in modalities:
        if f"estimate_{mod}" not in hidx or f"adj.pval_{mod}" not in hidx:
            raise RuntimeError(f"Missing expected MetaMEx columns for modality {mod}")

    out_rows: list[dict[str, str]] = []
    stats = {"total": 0, "tr_sig": 0, "ta_sig": 0, "aa_sig": 0, "ar_sig": 0, "in_sig": 0}
    seen: set[str] = set()

    for r in rows[1:]:
        if not r:
            continue
        sym_raw = (r[0] or "").strip().upper()
        if sym_raw not in halo_symbols or sym_raw in seen:
            continue
        seen.add(sym_raw)
        entrez, sym = halo_symbols[sym_raw]

        def get_col(col: str) -> str:
            ci = hidx[col]
            return r[ci] if ci < len(r) else ""

        vals: dict[str, tuple[float | None, float | None]] = {}
        sig_mods: list[str] = []
        for mod in modalities:
            est = _parse_float(get_col(f"estimate_{mod}"))
            fdr = _parse_float(get_col(f"adj.pval_{mod}"))
            vals[mod] = (est, fdr)
            if est is not None and fdr is not None and fdr < FDR_CUTOFF:
                stats[f"{mod.lower()}_sig"] += 1
                direction = "up" if est > 0 else "down"
                sig_mods.append(f"{mod}:{direction}")

        # Compare significant exercise / inactivity responses against GTEx v8 muscle aging
        m_dir = muscle_aging.get(sym_raw, "")
        reverses_ex = False
        reinforces_ex = False
        mimics_inact = False
        reverses_inact = False
        if m_dir:
            for ex_mod in ("TR", "TA", "AA", "AR"):
                est, fdr = vals[ex_mod]
                if est is not None and fdr is not None and fdr < FDR_CUTOFF:
                    d = "up" if est > 0 else "down"
                    if d != m_dir:
                        reverses_ex = True
                    else:
                        reinforces_ex = True
            est_in, fdr_in = vals["IN"]
            if est_in is not None and fdr_in is not None and fdr_in < FDR_CUTOFF:
                d_in = "up" if est_in > 0 else "down"
                if d_in == m_dir:
                    mimics_inact = True
                else:
                    reverses_inact = True

        if reverses_ex and mimics_inact:
            aging_relation = "reversed_by_exercise_and_mimicked_by_inactivity"
        elif reverses_ex and not reinforces_ex:
            aging_relation = "reversed_by_exercise"
        elif mimics_inact:
            aging_relation = "mimicked_by_inactivity"
        elif reinforces_ex and not reverses_ex:
            aging_relation = "same_direction_as_aging"
        elif reverses_ex and reinforces_ex:
            aging_relation = "mixed_exercise_response"
        elif reverses_inact:
            aging_relation = "opposite_to_inactivity"
        else:
            aging_relation = ""

        out_rows.append(
            {
                "entrez": entrez,
                "symbol": sym,
                "tr_logfc": _fmt_float(get_col("estimate_TR")),
                "tr_fdr": _fmt_pval(get_col("adj.pval_TR")),
                "ta_logfc": _fmt_float(get_col("estimate_TA")),
                "ta_fdr": _fmt_pval(get_col("adj.pval_TA")),
                "aa_logfc": _fmt_float(get_col("estimate_AA")),
                "aa_fdr": _fmt_pval(get_col("adj.pval_AA")),
                "ar_logfc": _fmt_float(get_col("estimate_AR")),
                "ar_fdr": _fmt_pval(get_col("adj.pval_AR")),
                "in_logfc": _fmt_float(get_col("estimate_IN")),
                "in_fdr": _fmt_pval(get_col("adj.pval_IN")),
                "sig_modalities": "|".join(sig_mods),
                "gtex_muscle_aging": m_dir,
                "aging_relation": aging_relation,
            }
        )

    out_rows.sort(key=lambda item: item["symbol"])
    stats["total"] = len(out_rows)
    fieldnames = [
        "entrez",
        "symbol",
        "tr_logfc",
        "tr_fdr",
        "ta_logfc",
        "ta_fdr",
        "aa_logfc",
        "aa_fdr",
        "ar_logfc",
        "ar_fdr",
        "in_logfc",
        "in_fdr",
        "sig_modalities",
        "gtex_muscle_aging",
        "aging_relation",
    ]
    with METAMEX_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)
    return len(out_rows), stats


def build_mptr(
    halo_symbols: dict[str, tuple[str, str]],
    cache_dir: Path | None,
) -> tuple[int, dict[str, int]]:
    cache_path = (cache_dir / "gill2022_supp3.xlsx") if cache_dir else None
    raw = _fetch_bytes(MPTR_URL, cache_path)
    sheets = _read_xlsx_sheets(
        raw,
        wanted_sheets={
            "Temporarily downregulated",
            "Temporarily upregulated",
            "Persistently expressed",
        },
    )
    sheet_map = {
        "Temporarily downregulated": ("temp_down", "Temporarily downregulated during OSKM maturation phase"),
        "Temporarily upregulated": ("temp_up", "Temporarily upregulated during OSKM maturation phase"),
        "Persistently expressed": ("persistent", "Persistently expressed fibroblast identity gene during OSKM"),
    }
    by_sym: dict[str, dict[str, str]] = {}
    counts: dict[str, int] = {"temp_down": 0, "temp_up": 0, "persistent": 0}

    for sheet_name, (state_code, state_label) in sheet_map.items():
        rows = sheets.get(sheet_name, [])
        for r in rows[1:]:
            if not r:
                continue
            sym_raw = (r[0] or "").strip().upper()
            if sym_raw not in halo_symbols:
                continue
            entrez, sym = halo_symbols[sym_raw]
            ens = (r[1] if len(r) > 1 else "").strip()
            if sym not in by_sym:
                by_sym[sym] = {
                    "entrez": entrez,
                    "symbol": sym,
                    "ensembl_id": ens,
                    "mptr_state": state_code,
                    "state_label": state_label,
                }
                counts[state_code] += 1

    out_rows = [by_sym[k] for k in sorted(by_sym)]
    with MPTR_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["entrez", "symbol", "ensembl_id", "mptr_state", "state_label"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(out_rows)
    return len(out_rows), counts


def update_manifest(metamex_rows: int, mptr_rows: int) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    today = date.today().isoformat()
    manifest["metamex_exercise"] = {
        "title": "MetaMEx human skeletal-muscle exercise and physical inactivity meta-analysis",
        "publisher": "Nature Communications (Pillon et al. 2020; 66 human skeletal-muscle trials)",
        "build": "MetaMEx v1 (2020)",
        "release_date": "2020-01-24",
        "retrieved": today,
        "url": "https://doi.org/10.1038/s41467-019-13869-w",
        "archive_url": METAMEX_URL,
        "file": METAMEX_OUT.name,
        "sha256": _sha256_file(METAMEX_OUT),
        "rows": metamex_rows,
        "citation": (
            "Pillon et al. (2020), Transcriptomic profiling of skeletal muscle adaptations "
            "to exercise and inactivity (Nature Communications 11:470)"
        ),
        "doi": "10.1038/s41467-019-13869-w",
        "pmid": "31980607",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            "1,052 of 1,060 HALO human aging genes matched to MetaMEx random-effects meta-analysis "
            "across 66 human skeletal-muscle trials: chronic resistance training (260 genes FDR < 0.05), "
            "chronic aerobic training (31), acute aerobic (155), acute resistance (231), and "
            "physical inactivity / bed-rest disuse (159), aligned to GTEx v8 muscle aging DEGs."
        ),
    }
    manifest["mptr_reprogramming"] = {
        "title": "Human fibroblast Maturation Phase Transient Reprogramming (OSKM) gene states",
        "publisher": "eLife (Gill et al. 2022; Babraham Institute)",
        "build": "eLife 2022 v2",
        "release_date": "2022-04-08",
        "retrieved": today,
        "url": "https://doi.org/10.7554/eLife.71624",
        "archive_url": MPTR_URL,
        "file": MPTR_OUT.name,
        "sha256": _sha256_file(MPTR_OUT),
        "rows": mptr_rows,
        "citation": (
            "Gill et al. (2022), Multi-omic rejuvenation of human cells by maturation phase "
            "transient reprogramming (eLife 11:e71624)"
        ),
        "doi": "10.7554/eLife.71624",
        "pmid": "35390271",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            "254 of 1,060 HALO human aging genes modulated during OSKM Maturation Phase Transient "
            "Reprogramming in human dermal fibroblasts: 176 temporarily downregulated, 60 temporarily "
            "upregulated, and 18 persistently expressed fibroblast identity genes."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Prepare CC BY 4.0 human intervention TSVs for HALO.")
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Optional directory to reuse already downloaded publisher workbooks.",
    )
    args = parser.parse_args()

    halo_symbols = _load_halo_symbols()
    muscle_aging = _load_gtex_muscle_aging()
    print(f"Loaded {len(halo_symbols)} HALO gene symbols and {len(muscle_aging)} GTEx muscle aging DEGs.")

    mm_rows, mm_stats = build_metamex(halo_symbols, muscle_aging, args.cache_dir)
    print(f"Wrote {METAMEX_OUT} ({mm_rows} rows): {mm_stats}")

    mp_rows, mp_stats = build_mptr(halo_symbols, args.cache_dir)
    print(f"Wrote {MPTR_OUT} ({mp_rows} rows): {mp_stats}")

    update_manifest(mm_rows, mp_rows)
    print(f"Updated {MANIFEST_PATH} with metamex_exercise and mptr_reprogramming.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
