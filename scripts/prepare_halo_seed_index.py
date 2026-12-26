#!/usr/bin/env python3
"""Build expanded 12-nt PAM-proximal SpCas9 seed collision index across ALL 3,329 cached GRCh38 HALO regulatory windows.

Combines three cached GRCh38 Ensembl sequence caches (zero network calls):
  1. .cache/epigenetic_grch38_seq_cache.json (1,787 aging CpG & ENCODE V3 cCRE windows)
  2. .cache/organ_enhancer_grch38_seq_cache.json (1,457 single-organ 3D enhancer windows)
  3. .cache/ying2024/damage_cpg_grch38_seqs.json (85 Ying 2024 DamAge CpG windows)

Writes frontend/src/data/haloSeedIndex.ts mapping every 12-nt SpCas9 seed upstream of an NGG PAM
that appears across >= 2 distinct HALO aging genes to those colliding gene symbols.
"""
from __future__ import annotations

import csv
import json
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
CACHE = ROOT / ".cache"
OUT_TS = ROOT / "frontend" / "src" / "data" / "haloSeedIndex.ts"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def scan_seeds(seq: str, sym: str, seed_to_genes: dict[str, set[str]]) -> None:
    s = seq.upper()
    for strand_seq in (s, revcomp(s)):
        for m in re.finditer(r"(?=([ACGT]{12})[ACGT]GG)", strand_seq):
            seed_to_genes[m.group(1)].add(sym)


def main() -> None:
    seed_to_genes: dict[str, set[str]] = defaultdict(set)
    windows_scanned = 0

    # 1. Aging CpG & ENCODE V3 cCRE windows (1,787)
    epi_cache_path = CACHE / "epigenetic_grch38_seq_cache.json"
    if epi_cache_path.is_file():
        epi_cache: dict[str, str] = json.loads(epi_cache_path.read_text(encoding="utf-8"))
        seq_by_mid: dict[tuple[str, int], str] = {}
        for k, val in epi_cache.items():
            m = re.match(r"^([^:]+):(\d+)\.\.(\d+):", k)
            if m:
                c = m.group(1).removeprefix("chr")
                seq_by_mid[(c, (int(m.group(2)) + int(m.group(3))) // 2)] = val
        with (SOURCES / "dna_epigenetic_guides.tsv").open(encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                c = row["chromosome"].removeprefix("chr")
                seq = seq_by_mid.get((c, int(row["target_center_bp"])))
                if seq:
                    scan_seeds(seq, row["gene_symbol"], seed_to_genes)
                    windows_scanned += 1

    # 2. Single-organ 3D enhancer windows (1,457)
    org_cache_path = CACHE / "organ_enhancer_grch38_seq_cache.json"
    if org_cache_path.is_file():
        org_cache: dict[str, str] = json.loads(org_cache_path.read_text(encoding="utf-8"))
        org_by_mid: dict[tuple[str, int], str] = {}
        for k, val in org_cache.items():
            m = re.match(r"^([^:]+):(\d+)\.\.(\d+):", k)
            if m:
                c = m.group(1).removeprefix("chr")
                org_by_mid[(c, (int(m.group(2)) + int(m.group(3))) // 2)] = val
        with (SOURCES / "dna_organ_enhancer_guides.tsv").open(encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                c = row["chromosome"].removeprefix("chr")
                seq = org_by_mid.get((c, int(row["enhancer_center_bp"])))
                if seq:
                    scan_seeds(seq, row["gene_symbol"], seed_to_genes)
                    windows_scanned += 1

    # 3. Ying 2024 DamAge causal CpG windows (85)
    dam_cache_path = CACHE / "ying2024" / "damage_cpg_grch38_seqs.json"
    if dam_cache_path.is_file():
        dam_cache: dict[str, str] = json.loads(dam_cache_path.read_text(encoding="utf-8"))
        dam_by_mid: dict[tuple[str, int], str] = {}
        for k, val in dam_cache.items():
            m = re.match(r"^([^:]+):(\d+)\.\.(\d+):", k)
            if m:
                c = m.group(1).removeprefix("chr")
                dam_by_mid[(c, (int(m.group(2)) + int(m.group(3))) // 2)] = val
        with (SOURCES / "dna_causal_cpg_clocks.tsv").open(encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                sym = (row.get("halo_symbol") or "").strip()
                if not sym or not (row.get("pos_bp") or "").isdigit():
                    continue
                c = row["chromosome"].removeprefix("chr")
                seq = dam_by_mid.get((c, int(row["pos_bp"])))
                if seq:
                    scan_seeds(seq, sym, seed_to_genes)
                    windows_scanned += 1

    shared = {seed: sorted(genes)[:5] for seed, genes in seed_to_genes.items() if len(genes) >= 2}
    OUT_TS.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "/**\n"
        f" * 12-nt PAM-proximal SpCas9 seed collision index across {windows_scanned:,} GRCh38 HALO aging regulatory windows\n"
        " * (aging CpGs, ENCODE SCREEN V3 cCREs, single-organ 3D enhancers, and Ying 2024 DamAge CpGs).\n"
        " * Maps 12-nt seeds occurring upstream of NGG PAMs in >=2 distinct HALO aging genes to those gene symbols.\n"
        " */\n"
        f"export const HALO_SHARED_SEEDS: Record<string, string[]> = {json.dumps(shared, separators=(',', ':'), sort_keys=True)};\n"
    )
    OUT_TS.write_text(header, encoding="utf-8")
    print(
        f"Scanned {windows_scanned:,} GRCh38 regulatory windows -> "
        f"{len(shared):,} multi-gene 12-nt SpCas9 seed collisions written to {OUT_TS} ({OUT_TS.stat().st_size:,} bytes)"
    )


if __name__ == "__main__":
    main()
