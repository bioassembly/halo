"""Prepare NIH GTEx v8 cross-tissue human aging DEG signatures for HALO's 1,060 genes.

Downloads (or reads cached) Ma'ayan Lab / Enrichr `GTEx_Aging_Signatures_2021` GMT library
derived from NIH GTEx v8 human post-mortem tissues across 5 chronological age-decade contrasts
(20-29 vs 30-39, 40-49, 50-59, 60-69, 70-79), verifies SHA-256 checksum, maps GTEx tissues
to HALO's 10 canonical human aging organ systems, and writes consensus per-(organ, gene)
aging directions.

Citations:
- GTEx Consortium (2020), The GTEx Consortium atlas of genetic regulatory effects across
  human tissues, Science 369:1318-1330, doi:10.1126/science.aaz1776
- Xie et al. (2021), Gene Set Knowledge Discovery with Enrichr, Current Protocols 1:e90,
  doi:10.1002/cpz1.90

Writes: data/sources/tissue_aging_degs.tsv
"""
from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
import os
from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
OT_FILE = SOURCES / "opentargets_targets.tsv"
OUT_PATH = SOURCES / "tissue_aging_degs.tsv"

ARCHIVE_URL = (
    "https://maayanlab.cloud/Enrichr/geneSetLibrary"
    "?mode=text&libraryName=GTEx_Aging_Signatures_2021"
)
EXPECTED_ARCHIVE_SHA256 = "64fa9063ce3596a86a3f0d1d5ec5fe2a291624cc5d21a54a0c38290ee43e0b2a"

ORGANS = (
    "brain",
    "heart",
    "vascular",
    "lung",
    "liver",
    "kidney",
    "muscle",
    "adipose",
    "immune",
    "skin",
)

# Exact organ alignment with scripts/prepare_tissue_expression.py.
GTEX_TISSUE_TO_ORGAN = {
    "Brain": "brain",
    "Nerve": "brain",
    "Heart": "heart",
    "BloodVessel": "vascular",
    "Lung": "lung",
    "Liver": "liver",
    "Kidney": "kidney",
    "Muscle": "muscle",
    "AdiposeTissue": "adipose",
    "Blood": "immune",
    "Spleen": "immune",
    "Skin": "skin",
}

DECADE_ORDER = ("30-39", "40-49", "50-59", "60-69", "70-79")
LATE_DECADES = frozenset({"60-69", "70-79"})


def load_gmt_bytes() -> bytes:
    local_override = os.environ.get("HALO_GTEX_AGING_GMT")
    if local_override:
        raw = Path(local_override).read_bytes()
    else:
        req = urllib.request.Request(
            ARCHIVE_URL,
            headers={"User-Agent": "HALO-prepare-tissue-aging/1.0"},
        )
        with urllib.request.urlopen(req, timeout=90) as resp:
            raw = resp.read()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != EXPECTED_ARCHIVE_SHA256:
        raise RuntimeError(
            f"GTEx_Aging_Signatures_2021 SHA-256 mismatch: expected {EXPECTED_ARCHIVE_SHA256}, got {actual_sha}"
        )
    return raw


def load_halo_genes() -> dict[str, tuple[str, str]]:
    genes: dict[str, tuple[str, str]] = {}
    with OT_FILE.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sym = row["symbol"].strip()
            entrez = row["entrez"].strip()
            if sym and entrez:
                genes[sym.upper()] = (entrez, sym)
    return genes


def main() -> None:
    raw = load_gmt_bytes()
    halo_genes = load_halo_genes()

    # Track per (organ, symbol) contrast evidence
    acc: dict[tuple[str, str], dict] = defaultdict(
        lambda: {
            "up": 0,
            "down": 0,
            "late_up": 0,
            "late_down": 0,
            "decades": set(),
            "tissues": set(),
        }
    )

    for line in raw.decode("utf-8", errors="replace").splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        toks = parts[0].strip().split()
        # Expected format: GTEx <Tissue> 20-29 vs <Decade> <Up|Down>
        if len(toks) != 6 or toks[0] != "GTEx":
            continue
        tissue, decade, raw_dir = toks[1], toks[4], toks[5].lower()
        organ = GTEX_TISSUE_TO_ORGAN.get(tissue)
        if not organ or raw_dir not in ("up", "down"):
            continue
        for token in parts[2:]:
            gu = token.strip().upper()
            if gu not in halo_genes:
                continue
            _, sym = halo_genes[gu]
            rec = acc[(organ, sym)]
            rec[raw_dir] += 1
            if decade in LATE_DECADES:
                rec[f"late_{raw_dir}"] += 1
            rec["decades"].add(f"{decade}:{raw_dir}")
            rec["tissues"].add(tissue)

    out_rows: list[dict] = []
    for (organ, sym), rec in acc.items():
        entrez, canonical_sym = halo_genes[sym.upper()]
        up_n = rec["up"]
        dn_n = rec["down"]
        if up_n > dn_n:
            direction = "up_with_age"
        elif dn_n > up_n:
            direction = "down_with_age"
        else:
            direction = "mixed"

        lu, ld = rec["late_up"], rec["late_down"]
        if lu == 0 and ld == 0:
            late_dir = "none"
        elif lu > ld:
            late_dir = "up_with_age"
        elif ld > lu:
            late_dir = "down_with_age"
        else:
            late_dir = "mixed"

        def _dec_sort_key(item: str) -> tuple[int, str]:
            dec, d = item.split(":", 1)
            idx = DECADE_ORDER.index(dec) if dec in DECADE_ORDER else 99
            return (idx, d)

        out_rows.append({
            "organ": organ,
            "entrez": entrez,
            "symbol": canonical_sym,
            "direction": direction,
            "up_contrasts": up_n,
            "down_contrasts": dn_n,
            "late_life_direction": late_dir,
            "decades": "|".join(sorted(rec["decades"], key=_dec_sort_key)),
            "gtex_tissues": "|".join(sorted(rec["tissues"])),
        })

    organ_rank = {o: i for i, o in enumerate(ORGANS)}
    out_rows.sort(key=lambda r: (organ_rank[r["organ"]], r["symbol"], int(r["entrez"])))

    fields = [
        "organ",
        "entrez",
        "symbol",
        "direction",
        "up_contrasts",
        "down_contrasts",
        "late_life_direction",
        "decades",
        "gtex_tissues",
    ]
    with OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    sha = hashlib.sha256(OUT_PATH.read_bytes()).hexdigest()
    unique_genes = {r["symbol"] for r in out_rows}
    by_gene: dict[str, set[str]] = defaultdict(set)
    for r in out_rows:
        if r["direction"] in ("up_with_age", "down_with_age"):
            by_gene[r["symbol"]].add(r["direction"])
    discordant = sorted(g for g, dirs in by_gene.items() if len(dirs) == 2)

    print(f"Wrote {len(out_rows)} GTEx cross-tissue aging rows across {len(unique_genes)} HALO genes to {OUT_PATH}")
    print(f"SHA256: {sha}")
    print(f"Cross-organ discordant genes (up in one organ, down in another): {len(discordant)} e.g. {discordant[:12]}")
    for org in ORGANS:
        sub = [r for r in out_rows if r["organ"] == org]
        up = sum(1 for r in sub if r["direction"] == "up_with_age")
        dn = sum(1 for r in sub if r["direction"] == "down_with_age")
        mx = sum(1 for r in sub if r["direction"] == "mixed")
        print(f"  {org:10s}: {len(sub):3d} genes (up={up:2d}, down={dn:2d}, mixed={mx:2d})")


if __name__ == "__main__":
    main()
