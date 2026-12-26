#!/usr/bin/env python3
"""Ingest ENCODE4 experimental CRISPRi enhancer-to-gene perturbation ground truth (GRCh38, MIT).

Produces:
  data/sources/dna_crispri_enhancers.tsv (64th pinned HALO open-license source, MIT License)
  Wet-lab CRISPRi enhancer perturbation measurements targeting HALO aging genes across 5 human
  cell types (K562, HCT116, WTC11, GM12878, Jurkat) and 9 pooled/single-cell CRISPRi studies
  (Gasperini 2019, Nasser 2021, Schraivogel 2020, Fulco 2019, Morris 2023, Xie 2019, Klann 2021,
  ENCODE4 DC-TAP-seq K562 & WTC11), cross-linked to HALO ENCODE4 rE2G 3D enhancers and cCREs.

Upstream source:
  Engreitz Lab / ENCODE4 Consortium CRISPR enhancer-gene benchmark (GRCh38, MIT License)
  https://github.com/EngreitzLab/CRISPR_comparison (resources/crispr_data/)
  Gschwind et al. (2023/2025), doi:10.1101/2023.11.09.563812; ENCODE Portal ENCSR998YDI.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
CACHE_DIR = ROOT / ".cache" / "encode_crispri"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OUT_TSV = SOURCES / "dna_crispri_enhancers.tsv"
MANIFEST_PATH = SOURCES / "manifest.json"

BENCHMARK_FILES: list[tuple[str, str]] = [
    (
        "training_K562",
        "https://raw.githubusercontent.com/EngreitzLab/CRISPR_comparison/main/resources/crispr_data/"
        "EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz",
    ),
    (
        "heldout_5_cell_types",
        "https://raw.githubusercontent.com/EngreitzLab/CRISPR_comparison/main/resources/crispr_data/"
        "EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz",
    ),
]


def fetch_cached_gz(split: str, url: str) -> str:
    dest = CACHE_DIR / f"{split}.GRCh38.tsv.gz"
    if not dest.is_file() or dest.stat().st_size < 10_000:
        print(f"Downloading ENCODE4 CRISPRi benchmark ({split})...")
        req = urllib.request.Request(url, headers={"User-Agent": "HALO-Research/1.5"})
        with urllib.request.urlopen(req, timeout=45) as resp:
            dest.write_bytes(resp.read())
    return gzip.decompress(dest.read_bytes()).decode("utf-8", "replace")


def load_halo_genes() -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    by_sym: dict[str, tuple[str, str]] = {}
    by_ens: dict[str, tuple[str, str]] = {}
    with (SOURCES / "gene_dna_architecture.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ent = (row.get("entrez") or "").strip()
            sym = (row.get("gene_symbol") or "").strip()
            ens = (row.get("ensembl_id") or "").strip().split(".")[0]
            if ent and sym:
                by_sym[sym.upper()] = (ent, sym)
                if ens:
                    by_ens[ens] = (ent, sym)
    return by_sym, by_ens


def load_re2g_intervals() -> dict[tuple[str, str], list[tuple[int, int, str, str]]]:
    """Map (entrez, chrom_bare) -> [(start_bp, end_bp, enhancer_id, active_organs)]."""
    by_key: dict[tuple[str, str], list[tuple[int, int, str, str]]] = defaultdict(list)
    with (SOURCES / "dna_3d_enhancer_links.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            c = (row["chromosome"] or "").strip().removeprefix("chr")
            by_key[(row["entrez"], c)].append(
                (int(row["start_bp"]), int(row["end_bp"]), row["enhancer_id"], row["active_organs"])
            )
    return by_key


def load_ccre_intervals() -> dict[str, list[tuple[int, int, str]]]:
    by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with (SOURCES / "dna_regulatory_ccres.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = (row.get("chromosome") or "").strip().removeprefix("chr")
            if chrom:
                by_chr[chrom].append((int(row["start_bp"]), int(row["end_bp"]), (row.get("accession") or "").strip()))
    return by_chr


def safe_float(val: str) -> float | None:
    s = (val or "").strip()
    if not s or s.upper() == "NA":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def main() -> None:
    by_sym, by_ens = load_halo_genes()
    re2g_by_key = load_re2g_intervals()
    ccres_by_chr = load_ccre_intervals()

    dedup: dict[tuple[str, str, int, int, str, str], dict] = {}
    cell_counts: Counter[str] = Counter()
    dataset_counts: Counter[str] = Counter()

    for split, url in BENCHMARK_FILES:
        txt = fetch_cached_gz(split, url)
        for row in csv.DictReader(io.StringIO(txt), delimiter="\t"):
            sym_raw = (row.get("measuredGeneSymbol") or "").strip().upper()
            ens_raw = (row.get("measuredGeneEnsemblId") or "").strip().split(".")[0]
            hit = by_sym.get(sym_raw) or by_ens.get(ens_raw)
            if not hit:
                continue
            ent, sym = hit
            chrom = (row.get("chrom") or "").strip().removeprefix("chr")
            start_bp = int(float(row["chromStart"]))
            end_bp = int(float(row["chromEnd"]))
            cell_type = (row.get("CellType") or "").strip()
            dataset = (row.get("Dataset") or "").strip()
            reference = (row.get("Reference") or "").strip().rstrip(" from")
            if not reference or reference.endswith("from"):
                reference = dataset
            effect = safe_float(row.get("EffectSize", ""))
            padj = safe_float(row.get("pValueAdjusted", ""))
            sig = 1 if (row.get("Significant") or "").strip().upper() == "TRUE" else 0
            regulated = 1 if (row.get("Regulated") or "").strip().upper() == "TRUE" else 0
            dist_raw = safe_float(row.get("distanceToTSS", ""))
            dist_bp = int(round(dist_raw)) if dist_raw is not None else 0
            chrom_cat = (row.get("elementChromatinCategory") or "").strip()
            power25 = safe_float(row.get("PowerAtEffectSize25", ""))

            # Overlap with HALO ENCODE4 rE2G 3D enhancers (pad +-250 bp for element boundary jitter)
            re2g_hits: list[str] = []
            re2g_organs: set[str] = set()
            for r_start, r_end, r_id, r_org in re2g_by_key.get((ent, chrom), []):
                if r_start - 250 <= end_bp and start_bp <= r_end + 250:
                    re2g_hits.append(r_id)
                    for o in r_org.split(","):
                        if o:
                            re2g_organs.add(o)

            ccre_hit = ""
            for c_start, c_end, c_acc in ccres_by_chr.get(chrom, []):
                if c_start - 150 <= end_bp and start_bp <= c_end + 150:
                    ccre_hit = c_acc
                    break

            effect_pct = round(effect * 100.0, 2) if effect is not None else ""
            rec = {
                "entrez": ent,
                "gene_symbol": sym,
                "chromosome": chrom,
                "start_bp": start_bp,
                "end_bp": end_bp,
                "cell_type": cell_type,
                "dataset": dataset,
                "reference": reference,
                "benchmark_split": split,
                "effect_size_pct": effect_pct,
                "p_adj": f"{padj:.3e}" if padj is not None else "",
                "significant": sig,
                "regulated": regulated,
                "distance_to_tss_bp": dist_bp,
                "power_at_25pct": round(power25, 3) if power25 is not None else "",
                "chromatin_category": chrom_cat,
                "overlapping_re2g_id": ";".join(sorted(set(re2g_hits))[:3]),
                "overlapping_re2g_organs": ",".join(sorted(re2g_organs)),
                "overlapping_ccre": ccre_hit,
            }
            key = (ent, chrom, start_bp, end_bp, cell_type, dataset)
            prev = dedup.get(key)
            if prev is None or (rec["regulated"], rec["significant"]) > (prev["regulated"], prev["significant"]):
                dedup[key] = rec

    rows = sorted(
        dedup.values(),
        key=lambda r: (
            int(r["entrez"]),
            -r["regulated"],
            -r["significant"],
            -(abs(float(r["effect_size_pct"])) if r["effect_size_pct"] != "" else 0.0),
            r["start_bp"],
        ),
    )

    for r in rows:
        cell_counts[r["cell_type"]] += 1
        dataset_counts[r["dataset"]] += 1

    fieldnames = [
        "entrez", "gene_symbol", "chromosome", "start_bp", "end_bp",
        "cell_type", "dataset", "reference", "benchmark_split",
        "effect_size_pct", "p_adj", "significant", "regulated",
        "distance_to_tss_bp", "power_at_25pct", "chromatin_category",
        "overlapping_re2g_id", "overlapping_re2g_organs", "overlapping_ccre",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    unique_genes = len({r["entrez"] for r in rows})
    reg_rows = sum(1 for r in rows if r["regulated"] == 1)
    sig_rows = sum(1 for r in rows if r["significant"] == 1)
    reg_genes = len({r["entrez"] for r in rows if r["regulated"] == 1 or r["significant"] == 1})
    re2g_linked = sum(1 for r in rows if r["overlapping_re2g_id"])
    reg_re2g_linked = sum(1 for r in rows if (r["regulated"] == 1 or r["significant"] == 1) and r["overlapping_re2g_id"])

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest["dna_crispri_enhancers"] = {
        "title": "ENCODE4 Experimental CRISPRi Enhancer Perturbation Ground Truth (GRCh38)",
        "file": "dna_crispri_enhancers.tsv",
        "rows": len(rows),
        "build": "ENCODE4_CRISPR_Comparison_GRCh38",
        "release_date": "2025-01",
        "license": "MIT",
        "license_url": "https://github.com/EngreitzLab/CRISPR_comparison/blob/main/LICENSE",
        "url": "https://github.com/EngreitzLab/CRISPR_comparison/tree/main/resources/crispr_data",
        "doi": "10.1101/2023.11.09.563812",
        "pmids": [],
        "citation": (
            "Gschwind et al. (2023/2025) / ENCODE4 Consortium CRISPR enhancer-gene benchmark "
            "(EngreitzLab/CRISPR_comparison, MIT License; harmonizing Gasperini et al. 2019, "
            "Nasser et al. 2021, Schraivogel et al. 2020, Fulco et al. 2019, Morris et al. 2023, "
            "and ENCODE4 DC-TAP-seq; ENCODE ENCSR998YDI, doi:10.1101/2023.11.09.563812)."
        ),
        "sha256": sha,
        "notes": (
            f"{len(rows):,} experimentally CRISPRi-perturbed human enhancer-to-gene pairs across {unique_genes} HALO genes "
            f"and {len(cell_counts)} cell types ({dict(cell_counts)}); "
            f"{sig_rows} statistically significant ({reg_rows} positive regulated) enhancers across {reg_genes} HALO genes; "
            f"{re2g_linked} overlap HALO ENCODE4 rE2G 3D enhancers ({reg_re2g_linked} wet-lab positive 3D loops)."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(
        f"Wrote {len(rows):,} ENCODE4 CRISPRi enhancer perturbations across {unique_genes} HALO genes "
        f"({sig_rows} significant, {reg_rows} regulated across {reg_genes} genes; "
        f"{re2g_linked} linked to HALO rE2G 3D enhancers, {reg_re2g_linked} wet-lab positive 3D loops)"
    )
    print(f"Pinned dna_crispri_enhancers in manifest.json (sha256={sha[:12]})")


if __name__ == "__main__":
    main()
