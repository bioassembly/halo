"""Prepare SenePy 2025 human single-cell senescence and B3DB blood-brain barrier TSVs.

1. SenePy (Sanborn et al., Nature Communications 2025, DOI 10.1038/s41467-025-57047-7,
   CC BY 4.0): 45 primary human organ cell-type senescence signatures (Supplementary Data 4)
   joined with the Universal Human SenePy signature (Supplementary Data 9), restricted to
   HALO's exact 1,060 atlas genes.
   Output: `data/sources/senepy_single_cell.tsv`

2. B3DB (Meng et al., Scientific Data 2021, DOI 10.1038/s41597-021-01069-5, CC0 1.0):
   Experimental blood-brain barrier permeability (`BBB+` / `BBB-`, `logBB`, reliability
   group A-D) matched across HALO's clinical drugs, SIGNOR chemical modulators, LINCS L1000
   compounds, and DrugAge compounds.
   Output: `data/sources/drug_bbb_permeability.tsv`

Uses only the Python standard library and updates `data/sources/manifest.json`.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
MANIFEST_PATH = SOURCES / "manifest.json"
SENEPY_OUT = SOURCES / "senepy_single_cell.tsv"
BBB_OUT = SOURCES / "drug_bbb_permeability.tsv"

SENEPY_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-025-57047-7/MediaObjects/"
    "41467_2025_57047_MOESM3_ESM.xlsx"
)
B3DB_MAIN_URL = "https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_classification.tsv"
B3DB_EXT_URL = "https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_classification_external.tsv"

NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS = {"s": NS_MAIN, "r": NS_REL}

_SALT_RE = re.compile(
    r"\s+(?:anhydrous|hydrochloride|dihydrochloride|mesylate|dimesylate|maleate|sodium|disodium|"
    r"potassium|sulfate|citrate|carbonate|fumarate|tartrate|tosylate|calcium|acetate|benzoate|"
    r"phosphate|pamoate|pidolate|propanediol|l-proline|hemifumarate|succinate|malate|besylate|"
    r"bromide|chloride|nitrate|gluconate|lactate|oxalate|triflate|tromethamine|olamine|meglumine|"
    r"monohydrate|dihydrate|trihydrate|hydrate|hemihydrate|valerate|propionate|dipropionate|"
    r"palmitate|stearate|esylate|estolate|xinafoate|furoate|acetonide)$",
    re.IGNORECASE,
)

_SYNONYMS = {
    "sirolimus": "rapamycin",
    "rapamycin": "sirolimus",
    "acetylsalicylic acid": "aspirin",
    "aspirin": "acetylsalicylic acid",
    "acetaminophen": "paracetamol",
    "paracetamol": "acetaminophen",
    "epinephrine": "adrenaline",
    "valproic acid": "valproate",
    "cyclosporine": "cyclosporin a",
    "ciclosporin": "cyclosporin a",
    "estradiol": "17-beta-estradiol",
    "17-alpha-estradiol": "estradiol",
    "albuterol": "salbutamol",
    "glyburide": "glibenclamide",
    "furosemide": "frusemide",
    "meperidine": "pethidine",
    "amphotericin b": "amphotericin",
    "all-trans retinoic acid": "tretinoin",
    "tretinoin": "retinoic acid",
}


def _fetch_bytes(url: str, cache_path: Path | None = None) -> bytes:
    if cache_path is not None and cache_path.is_file():
        return cache_path.read_bytes()
    req = urllib.request.Request(url, headers={"User-Agent": "HALO-DataPipeline/1.0"})
    with urllib.request.urlopen(req, timeout=90) as resp:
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


def _canonical_key(raw: str) -> str:
    k = raw.strip().lower()
    for _ in range(2):
        nxt = _SALT_RE.sub("", k).strip()
        if nxt == k or len(nxt) < 4:
            break
        k = nxt
    return k


def _col_index(ref: str) -> int:
    letters = "".join(ch for ch in ref if ch.isalpha())
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx - 1


def _read_xlsx_sheets(xlsx_bytes: bytes, wanted: set[str]) -> dict[str, list[list[str]]]:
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
            if name not in wanted:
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


def _load_halo_genes() -> dict[str, tuple[str, str]]:
    out: dict[str, tuple[str, str]] = {}
    with (SOURCES / "opentargets_targets.tsv").open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sym = (row.get("symbol") or "").strip()
            entrez = (row.get("entrez") or "").strip()
            if sym and entrez:
                out[sym.upper()] = (entrez, sym)
    return out


def build_senepy(halo_genes: dict[str, tuple[str, str]], cache_dir: Path | None) -> tuple[int, dict[str, int]]:
    cache_path = (cache_dir / "senepy_moesm3.xlsx") if cache_dir else None
    raw = _fetch_bytes(SENEPY_URL, cache_path)
    sheets = _read_xlsx_sheets(raw, {"Supplementary Data 4", "Supplementary Data 9"})
    s4 = sheets.get("Supplementary Data 4", [])
    s9 = sheets.get("Supplementary Data 9", [])
    if len(s4) < 3:
        raise RuntimeError("SenePy Supplementary Data 4 missing expected rows")

    # Parse Universal Human SenePy signature (Supp Data 9: [idx, Gene, Count, p_value, q_value])
    universal_q: dict[str, str] = {}
    for row in s9:
        if len(row) >= 5 and row[1] and row[1] != "Gene" and not row[0].startswith("#"):
            sym_u = row[1].strip().upper()
            try:
                qv = float(row[4])
                universal_q[sym_u] = f"{qv:.3e}" if qv < 0.001 else f"{qv:.4f}"
            except ValueError:
                continue

    # Header row is row index 1 (row 0 is comment '#Genes of every individual human cell signature...')
    header = s4[1]
    cell_cols = [c.strip() for c in header[1:]]

    out_rows: list[dict[str, str]] = []
    seen: set[str] = set()
    stats = {"genes": 0, "universal": 0, "hippocampus": 0, "multi_tissue": 0}
    for row in s4[2:]:
        if not row:
            continue
        sym_u = (row[0] or "").strip().upper()
        if sym_u not in halo_genes or sym_u in seen:
            continue
        seen.add(sym_u)
        entrez, sym = halo_genes[sym_u]
        hits: list[str] = []
        tissues: set[str] = set()
        for ci, col_name in enumerate(cell_cols, start=1):
            val = row[ci] if ci < len(row) else ""
            if val in ("1", "1.0"):
                hits.append(col_name)
                tissue = col_name.split(".", 1)[0].strip().lower()
                if tissue:
                    tissues.add(tissue)
        if not hits:
            continue
        hits.sort()
        tissue_list = sorted(tissues)
        hippo = "hippocampus" in tissues
        univ_q = universal_q.get(sym_u, "")
        is_univ = bool(univ_q)
        stats["genes"] += 1
        if is_univ:
            stats["universal"] += 1
        if hippo:
            stats["hippocampus"] += 1
        if len(tissue_list) >= 2:
            stats["multi_tissue"] += 1
        out_rows.append(
            {
                "entrez": entrez,
                "symbol": sym,
                "cell_type_count": str(len(hits)),
                "tissue_count": str(len(tissue_list)),
                "tissues": "|".join(tissue_list),
                "cell_types": "|".join(hits),
                "hippocampus_senescent": "YES" if hippo else "NO",
                "universal_human": "YES" if is_univ else "NO",
                "universal_qval": univ_q,
            }
        )

    out_rows.sort(key=lambda r: (-int(r["cell_type_count"]), r["symbol"]))
    fieldnames = [
        "entrez",
        "symbol",
        "cell_type_count",
        "tissue_count",
        "tissues",
        "cell_types",
        "hippocampus_senescent",
        "universal_human",
        "universal_qval",
    ]
    with SENEPY_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)
    return len(out_rows), stats


def _collect_halo_compounds() -> dict[str, tuple[str, set[str]]]:
    """Return canonical_key -> (display_name, all lookup aliases) across all HALO drug catalogs."""
    catalog: dict[str, tuple[str, set[str]]] = {}

    def add(name: str, extra_aliases: list[str] | None = None) -> None:
        clean = (name or "").strip()
        if not clean:
            return
        ck = _canonical_key(clean)
        if not ck:
            return
        if ck not in catalog:
            catalog[ck] = (clean, set())
        aliases = catalog[ck][1]
        aliases.add(ck)
        aliases.add(clean.lower())
        if ck in _SYNONYMS:
            aliases.add(_SYNONYMS[ck])
        for a in extra_aliases or ():
            a_low = a.strip().lower()
            if a_low:
                aliases.add(a_low)
                aliases.add(_canonical_key(a_low))
                if a_low in _SYNONYMS:
                    aliases.add(_SYNONYMS[a_low])

    # 1. Open Targets drug pharmacovigilance (1,117 HALO compounds)
    pv_path = SOURCES / "drug_pharmacovigilance.tsv"
    if pv_path.is_file():
        with pv_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                add(row["halo_compound"], [row["compound_key"]])

    # 2. LINCS L1000 matched drugs (587 compounds)
    lincs_path = SOURCES / "lincs_l1000_drugs.tsv"
    if lincs_path.is_file():
        with lincs_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                alts = [x for x in (row.get("alt_keys") or "").split("|") if x]
                add(row["halo_compound"], [row["compound_key"], row["lincs_name"], *alts])

    # 3. DrugAge 5 compounds
    da_path = SOURCES / "drugage.csv"
    if da_path.is_file():
        with da_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                add(row.get("compound_name") or "")

    # 4. Seed compound synonyms
    syn_path = ROOT / "data" / "seed" / "synonyms.json"
    if syn_path.is_file():
        syns = json.loads(syn_path.read_text(encoding="utf-8")).get("synonyms", [])
        for entry in syns:
            if entry.get("type") != "Compound":
                continue
            can = entry.get("canonical") or ""
            variants = entry.get("variants") or []
            ck = _canonical_key(can)
            if ck in catalog:
                for v in variants:
                    catalog[ck][1].add(v.strip().lower())
                    catalog[ck][1].add(_canonical_key(v))
            else:
                for v in variants:
                    vk = _canonical_key(v)
                    if vk in catalog:
                        catalog[vk][1].add(can.strip().lower())
                        catalog[vk][1].add(ck)
                        for v2 in variants:
                            catalog[vk][1].add(v2.strip().lower())
                        break
    return catalog


def build_bbb(cache_dir: Path | None) -> tuple[int, dict[str, int]]:
    main_raw = _fetch_bytes(B3DB_MAIN_URL, (cache_dir / "B3DB_classification.tsv") if cache_dir else None)
    ext_raw = _fetch_bytes(B3DB_EXT_URL, (cache_dir / "B3DB_classification_external.tsv") if cache_dir else None)

    group_rank = {"A": 0, "B": 1, "C": 2, "D": 3, "": 4}
    b3_index: dict[str, dict[str, str]] = {}

    def ingest_tsv(raw_bytes: bytes, source_tag: str) -> None:
        for row in csv.DictReader(io.StringIO(raw_bytes.decode("utf-8", errors="replace")), delimiter="\t"):
            cls = (row.get("BBB+/BBB-") or "").strip()
            if cls not in ("BBB+", "BBB-"):
                continue
            grp = (row.get("group") or "").strip()
            logbb = (row.get("logBB") or "").strip()
            rec = {
                "b3db_name": (row.get("compound_name") or row.get("IUPAC_name") or "").strip(),
                "pubchem_cid": (row.get("CID") or "").strip().split(".")[0],
                "bbb_class": cls,
                "logbb": logbb,
                "group": grp or ("EXT" if source_tag == "ext" else ""),
                "threshold": (row.get("threshold") or "").strip(),
            }
            for col in ("compound_name", "IUPAC_name"):
                nm = (row.get(col) or "").strip()
                if not nm:
                    continue
                for k in (nm.lower(), _canonical_key(nm)):
                    if not k:
                        continue
                    prev = b3_index.get(k)
                    if prev is None or (
                        group_rank.get(rec["group"], 5),
                        not bool(rec["logbb"]),
                    ) < (
                        group_rank.get(prev["group"], 5),
                        not bool(prev["logbb"]),
                    ):
                        b3_index[k] = rec

    ingest_tsv(main_raw, "main")
    ingest_tsv(ext_raw, "ext")

    catalog = _collect_halo_compounds()
    out_rows: list[dict[str, str]] = []
    stats = {"total": 0, "bbb_plus": 0, "bbb_minus": 0, "with_logbb": 0}
    for ck, (display, aliases) in sorted(catalog.items()):
        hit = None
        for cand in [ck, display.lower(), *sorted(aliases)]:
            if cand in b3_index:
                hit = b3_index[cand]
                break
        if not hit:
            continue
        logbb_fmt = ""
        if hit["logbb"]:
            try:
                logbb_fmt = f"{float(hit['logbb']):.2f}"
                stats["with_logbb"] += 1
            except ValueError:
                logbb_fmt = ""
        stats["total"] += 1
        if hit["bbb_class"] == "BBB+":
            stats["bbb_plus"] += 1
        else:
            stats["bbb_minus"] += 1
        out_rows.append(
            {
                "compound_key": ck,
                "halo_compound": display,
                "b3db_name": hit["b3db_name"],
                "pubchem_cid": hit["pubchem_cid"],
                "bbb_class": hit["bbb_class"],
                "logbb": logbb_fmt,
                "group": hit["group"],
                "threshold": hit["threshold"],
            }
        )

    fieldnames = [
        "compound_key",
        "halo_compound",
        "b3db_name",
        "pubchem_cid",
        "bbb_class",
        "logbb",
        "group",
        "threshold",
    ]
    with BBB_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)
    return len(out_rows), stats


def update_manifest(senepy_rows: int, senepy_stats: dict[str, int], bbb_rows: int, bbb_stats: dict[str, int]) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    today = date.today().isoformat()
    manifest["senepy_single_cell"] = {
        "title": "SenePy in-vivo human single-cell cellular senescence signatures across 45 primary cell types",
        "publisher": "Nature Communications (Sanborn et al. 2025; University of Illinois Chicago)",
        "build": "SenePy 2025 (Nature Communications)",
        "release_date": "2025-02-22",
        "retrieved": today,
        "url": "https://doi.org/10.1038/s41467-025-57047-7",
        "archive_url": SENEPY_URL,
        "file": SENEPY_OUT.name,
        "sha256": _sha256_file(SENEPY_OUT),
        "rows": senepy_rows,
        "citation": (
            "Sanborn et al. (2025), Unveiling the cell-type-specific landscape of cellular "
            "senescence through single-cell transcriptomics using SenePy (Nature Communications 16:1870)"
        ),
        "doi": "10.1038/s41467-025-57047-7",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "selection": (
            f"{senepy_rows} of 1,060 HALO human aging genes present in >=1 of 45 primary in-vivo human "
            f"cell-type senescence signatures from SenePy Supplementary Data 4 and Universal Human SenePy "
            f"Supplementary Data 9 ({senepy_stats['universal']} universal human senescence genes, "
            f"{senepy_stats['hippocampus']} hippocampus senescent genes, {senepy_stats['multi_tissue']} multi-tissue)."
        ),
    }
    manifest["drug_bbb_permeability"] = {
        "title": "B3DB experimental blood-brain barrier permeability (BBB+/BBB- and logBB) for HALO compounds",
        "publisher": "Scientific Data / Nature Portfolio (Meng et al. 2021; B3DB v1)",
        "build": "B3DB v1 (2021)",
        "release_date": "2021-10-29",
        "retrieved": today,
        "url": "https://doi.org/10.1038/s41597-021-01069-5",
        "archive_url": B3DB_MAIN_URL,
        "file": BBB_OUT.name,
        "sha256": _sha256_file(BBB_OUT),
        "rows": bbb_rows,
        "citation": (
            "Meng et al. (2021), A curated diverse molecular database of blood-brain barrier "
            "permeability with chemical descriptors (Scientific Data 8:284)"
        ),
        "doi": "10.1038/s41597-021-01069-5",
        "license": "CC0 1.0",
        "license_url": "https://creativecommons.org/publicdomain/zero/1.0/",
        "selection": (
            f"{bbb_rows} HALO clinical, SIGNOR, LINCS L1000, and DrugAge compounds matched to "
            f"experimental B3DB blood-brain barrier permeability ({bbb_stats['bbb_plus']} BBB+ CNS-penetrant, "
            f"{bbb_stats['bbb_minus']} BBB- peripherally restricted, {bbb_stats['with_logbb']} with numerical logBB)."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Prepare SenePy 2025 and B3DB TSVs for HALO.")
    parser.add_argument("--cache-dir", type=Path, default=None)
    args = parser.parse_args()

    halo_genes = _load_halo_genes()
    sp_rows, sp_stats = build_senepy(halo_genes, args.cache_dir)
    print(f"Wrote {SENEPY_OUT} ({sp_rows} rows): {sp_stats}")

    bbb_rows, bbb_stats = build_bbb(args.cache_dir)
    print(f"Wrote {BBB_OUT} ({bbb_rows} rows): {bbb_stats}")

    update_manifest(sp_rows, sp_stats, bbb_rows, bbb_stats)
    print(f"Updated {MANIFEST_PATH} with senepy_single_cell and drug_bbb_permeability.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
