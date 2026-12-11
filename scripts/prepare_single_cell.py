"""Prepare Human Protein Atlas 26.0 (CC BY 4.0) single-cell cell-type expression for HALO.

Downloads (or reads cached) `rna_single_cell_type.tsv.zip` from the Human Protein Atlas
(155 primary human single-cell types, normalized counts per million nCPM, CC BY 4.0) and
maps exact Ensembl Gene IDs to HALO's 1,060 aging genes, computing:
  - Log2 Yanai Tau single-cell specificity index (0 = ubiquitous, 1 = strictly specific)
  - Breadth classification (cell_type_specific, lineage_enriched, broad, not_detected)
  - Dominant aging cell lineage (immune, stromal_fibroblast, vascular, neural,
    cardiac_muscle, metabolic_hepatic, pulmonary, renal, stem_progenitor, epithelial_other)
  - Top 5 primary human cell types with nCPM
  - Ten canonical geroscience cell-type nCPM profiles (fibroblasts, macrophages, t_cells,
    vascular_endothelial, microglia, brain_neurons, cardiomyocytes, hepatocytes,
    adipocytes, alveolar_t2)

Writes: data/sources/single_cell_expression.tsv
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
import urllib.request
import zipfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OT_FILE = SOURCES / "opentargets_targets.tsv"
OUT_PATH = SOURCES / "single_cell_expression.tsv"
HPA_URL = "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"

LINEAGE_MAP: dict[str, str] = {
    # Immune / inflammaging
    "macrophages": "immune",
    "monocytes": "immune",
    "monocyte progenitors": "immune",
    "kupffer cells": "immune",
    "hofbauer cells": "immune",
    "t-cells": "immune",
    "thymocytes": "immune",
    "b-cells": "immune",
    "plasma cells": "immune",
    "nk-cells": "immune",
    "innate lymphoid cells": "immune",
    "neutrophils": "immune",
    "neutrophil progenitors": "immune",
    "basophils": "immune",
    "mast cells": "immune",
    "cdcs": "immune",
    "pdcs": "immune",
    # Stromal / fibroblast (core senescence / SASP)
    "fibroblasts": "stromal_fibroblast",
    "hepatic stellate cells": "stromal_fibroblast",
    "fibro-adipogenic progenitors": "stromal_fibroblast",
    "endometrial stromal cells": "stromal_fibroblast",
    "ovarian stromal cells": "stromal_fibroblast",
    "decidual stromal cells": "stromal_fibroblast",
    "pericytes": "stromal_fibroblast",
    # Vascular / endothelial
    "vascular endothelial cells": "vascular",
    "lymphatic endothelial cells": "vascular",
    "vascular smooth muscle cells": "vascular",
    "smooth muscle cells": "vascular",
    # Neural / CNS
    "microglia": "neural",
    "brain excitatory neurons": "neural",
    "brain inhibitory neurons": "neural",
    "other brain neurons": "neural",
    "astrocytes": "neural",
    "bergmann glia": "neural",
    "oligodendrocytes": "neural",
    "oligodendrocyte progenitor cells": "neural",
    "ependymal cells": "neural",
    "schwann cells": "neural",
    # Cardiac / skeletal muscle
    "cardiomyocytes": "cardiac_muscle",
    "myonuclei": "cardiac_muscle",
    "myosatellite cells": "cardiac_muscle",
    # Metabolic / hepatic / adipose / islet
    "hepatocytes": "metabolic_hepatic",
    "cholangiocytes": "metabolic_hepatic",
    "adipocytes": "metabolic_hepatic",
    "pancreatic islet cells": "metabolic_hepatic",
    # Pulmonary / alveolar
    "alveolar cells type 1": "pulmonary",
    "alveolar cells type 2": "pulmonary",
    "transitional alveolar cells": "pulmonary",
    "respiratory basal cells": "pulmonary",
    "respiratory ciliated cells": "pulmonary",
    "respiratory secretory cells": "pulmonary",
    # Renal
    "podocytes": "renal",
    "proximal tubule cells": "renal",
    "distal convoluted tubule cells": "renal",
    "loop of henle epithelial cells": "renal",
    "renal collecting duct principal cells": "renal",
    "renal collecting duct intercalated cells": "renal",
    "renal connecting tubule cells": "renal",
    # Stem / progenitor
    "hematopoietic stem cells": "stem_progenitor",
    "bone marrow mscs": "stem_progenitor",
    "enteric stem cells": "stem_progenitor",
    "gastric progenitor cells": "stem_progenitor",
    "pituitary stem cells": "stem_progenitor",
}

CANONICAL_CELLS = (
    ("fibroblasts", ("fibroblasts",)),
    ("macrophages", ("macrophages",)),
    ("t_cells", ("t-cells",)),
    ("vascular_endothelial", ("vascular endothelial cells",)),
    ("microglia", ("microglia",)),
    ("brain_neurons", ("brain excitatory neurons", "brain inhibitory neurons", "other brain neurons")),
    ("cardiomyocytes", ("cardiomyocytes",)),
    ("hepatocytes", ("hepatocytes",)),
    ("adipocytes", ("adipocytes",)),
    ("alveolar_t2", ("alveolar cells type 2",)),
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def compute_tau(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    logs = [math.log2(max(0.0, v) + 1.0) for v in values]
    peak = max(logs)
    if peak <= 0.0:
        return 0.0
    return sum(1.0 - (x / peak) for x in logs) / (len(logs) - 1)


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare HPA 26.0 single-cell cell-type expression for HALO.")
    parser.add_argument(
        "--archive",
        type=Path,
        default=Path("/tmp/hpa_rna_single_cell_type.tsv.zip"),
        help="Path to cached or downloaded rna_single_cell_type.tsv.zip.",
    )
    args = parser.parse_args()

    if not args.archive.exists():
        args.archive.parent.mkdir(parents=True, exist_ok=True)
        print(f"Downloading {HPA_URL} -> {args.archive}")
        req = urllib.request.Request(HPA_URL, headers={"User-Agent": "HALO-Aging-Atlas/1.0"})
        with urllib.request.urlopen(req, timeout=120) as resp, args.archive.open("wb") as out:
            out.write(resp.read())

    print(f"Archive SHA-256: {sha256_file(args.archive)}")

    ot_by_ens: dict[str, tuple[str, str]] = {}
    with OT_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ot_by_ens[row["ensembl_id"]] = (row["entrez"], row["symbol"])

    by_ens: dict[str, dict[str, float]] = defaultdict(dict)
    all_cell_types: set[str] = set()
    with zipfile.ZipFile(args.archive) as zf:
        member = zf.namelist()[0]
        with zf.open(member) as raw:
            reader = csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8"), delimiter="\t")
            for row in reader:
                ct = (row.get("Cell type") or "").strip().lower()
                if ct:
                    all_cell_types.add(ct)
                ens = (row.get("Gene") or "").strip()
                if ens not in ot_by_ens:
                    continue
                try:
                    val = float(row.get("nCPM") or "0")
                except ValueError:
                    val = 0.0
                by_ens[ens][ct] = val

    total_types = len(all_cell_types)
    out_rows: list[dict[str, str]] = []
    breadth_counts = {"cell_type_specific": 0, "lineage_enriched": 0, "broad": 0, "not_detected": 0}
    lineage_counts: dict[str, int] = defaultdict(int)

    for ens, (entrez, symbol) in sorted(ot_by_ens.items(), key=lambda item: (item[1][1], int(item[1][0]))):
        cmap = by_ens.get(ens)
        if not cmap:
            continue
        vals = [cmap.get(ct, 0.0) for ct in all_cell_types]
        peak = max(vals) if vals else 0.0
        tau = compute_tau(vals)
        detected = sum(1 for v in vals if v >= 5.0)
        if peak < 1.0:
            breadth = "not_detected"
        elif tau >= 0.85 or detected <= 10:
            breadth = "cell_type_specific"
        elif tau >= 0.65:
            breadth = "lineage_enriched"
        else:
            breadth = "broad"
        breadth_counts[breadth] += 1

        ranked = sorted(cmap.items(), key=lambda x: (-x[1], x[0]))
        top_ct, top_val = ranked[0]
        dom_lineage = LINEAGE_MAP.get(top_ct, "epithelial_other") if top_val >= 1.0 else "not_detected"
        lineage_counts[dom_lineage] += 1
        top5 = ";;".join(f"{ct}[{val:.1f}]" for ct, val in ranked[:5] if val > 0)

        canonical_vals = {}
        for col, keys in CANONICAL_CELLS:
            canonical_vals[col] = max((cmap.get(k, 0.0) for k in keys), default=0.0)

        row_out = {
            "entrez": entrez,
            "symbol": symbol,
            "ensembl_id": ens,
            "tau": f"{tau:.3f}",
            "breadth": breadth,
            "detected_cell_types": str(detected),
            "total_cell_types": str(total_types),
            "dominant_lineage": dom_lineage,
            "top_cell_type": top_ct if top_val > 0 else "",
            "top_ncpm": f"{top_val:.1f}",
            "top_5_cells": top5,
        }
        for col, _ in CANONICAL_CELLS:
            row_out[col] = f"{canonical_vals[col]:.1f}"
        out_rows.append(row_out)

    fieldnames = [
        "entrez", "symbol", "ensembl_id", "tau", "breadth",
        "detected_cell_types", "total_cell_types", "dominant_lineage",
        "top_cell_type", "top_ncpm", "top_5_cells",
        *(col for col, _ in CANONICAL_CELLS),
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"Wrote {len(out_rows)} HALO genes across {total_types} human cell types to {OUT_PATH}")
    print(f"SHA-256: {sha256_file(OUT_PATH)}")
    print("Breadth:", breadth_counts)
    print("Dominant lineages:", dict(sorted(lineage_counts.items(), key=lambda x: -x[1])))


if __name__ == "__main__":
    main()
