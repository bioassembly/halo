#!/usr/bin/env python3
"""Scan HALO's 1,787 GRCh38 aging CpGs and ENCODE V3 cCREs with official JASPAR 2024 CORE human PFMs.

Produces:
  1. data/sources/dna_tf_motifs.tsv (60th pinned HALO open-license source, CC BY 4.0)
     High-confidence GRCh38-verified JASPAR 2024 TF binding motifs overlapping
     HALO aging CpGs, ENCODE V3 promoters/enhancers, and epigenetic CRISPR guides.
  2. frontend/src/data/jasparAgingPfms.ts
     Compact client-side bundle of 32 flagship human aging/rejuvenation JASPAR 2024 PFMs
     for real-time motif creation/disruption scoring in the Live Guide Designer.

Upstream source:
  JASPAR 2024 CORE vertebrates non-redundant PFMs (CC BY 4.0)
  Rauluseviciute et al., Nucleic Acids Res. 2024 (doi:10.1093/nar/gkad1059)
  https://jaspar2024.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import urllib.request
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
CACHE_DIR = ROOT / ".cache"
CACHE_DIR.mkdir(exist_ok=True)

JASPAR_URL = (
    "https://jaspar2024.elixir.no/download/data/2024/CORE/"
    "JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt"
)
JASPAR_CACHE = CACHE_DIR / "JASPAR2024_CORE_vertebrates_nr.jaspar"
SEQ_CACHE = CACHE_DIR / "epigenetic_grch38_seq_cache.json"

OUT_TSV = SOURCES / "dna_tf_motifs.tsv"
OUT_TS_PFMS = ROOT / "frontend" / "src" / "data" / "jasparAgingPfms.ts"
MANIFEST_PATH = SOURCES / "manifest.json"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Role classification for human aging biology interpretability
TF_ROLES = {
    "TP53": "tumor_suppressor_dna_damage",
    "TP63": "tumor_suppressor_dna_damage",
    "TP73": "tumor_suppressor_dna_damage",
    "FOXO3": "longevity_stress_defense",
    "FOXO1": "longevity_stress_defense",
    "FOXO4": "longevity_stress_defense",
    "NFE2L2": "longevity_stress_defense",
    "NRF1": "longevity_stress_defense",
    "HSF1": "longevity_stress_defense",
    "TFEB": "longevity_stress_defense",
    "PPARA": "longevity_stress_defense",
    "PPARG": "longevity_stress_defense",
    "JUN": "senescence_ap1_sasp",
    "FOS": "senescence_ap1_sasp",
    "FOSL1": "senescence_ap1_sasp",
    "FOSL2": "senescence_ap1_sasp",
    "JUNB": "senescence_ap1_sasp",
    "JUND": "senescence_ap1_sasp",
    "ATF3": "senescence_ap1_sasp",
    "NFKB1": "inflammation_sasp",
    "NFKB2": "inflammation_sasp",
    "RELA": "inflammation_sasp",
    "REL": "inflammation_sasp",
    "STAT3": "inflammation_sasp",
    "STAT1": "inflammation_sasp",
    "CEBPB": "inflammation_sasp",
    "CEBPA": "inflammation_sasp",
    "IRF1": "inflammation_sasp",
    "IRF3": "inflammation_sasp",
    "IRF7": "inflammation_sasp",
    "POU5F1": "reprogramming_pioneer",
    "SOX2": "reprogramming_pioneer",
    "KLF4": "reprogramming_pioneer",
    "MYC": "reprogramming_pioneer",
    "SOX4": "reprogramming_pioneer",
    "NANOG": "reprogramming_pioneer",
    "CTCF": "chromatin_boundary",
    "YY1": "chromatin_boundary",
    "REST": "chromatin_boundary",
    "CLOCK": "circadian_metabolic",
    "ARNTL": "circadian_metabolic",
    "HIF1A": "circadian_metabolic",
    "EPAS1": "circadian_metabolic",
    "ETS1": "cell_cycle_senescence",
    "E2F1": "cell_cycle_senescence",
    "E2F3": "cell_cycle_senescence",
    "SP1": "cell_cycle_senescence",
    "EGR1": "cell_cycle_senescence",
    "GATA4": "cell_cycle_senescence",
    "SMAD3": "cell_cycle_senescence",
    "SRF": "cell_cycle_senescence",
    "ESR1": "hormone_sex_dimorphism",
    "AR": "hormone_sex_dimorphism",
}

# 32 flagship aging/rejuvenation JASPAR 2024 motifs for browser real-time motif disruption
CLIENT_FLAGSHIP_NAMES = {
    "TP53", "FOXO3", "FOXO1", "JUN::FOS", "JUN", "NFKB1", "RELA", "STAT3",
    "CEBPB", "NFE2L2", "CTCF", "ETS1", "SP1", "KLF4", "SOX2", "POU5F1",
    "MYC", "E2F1", "HIF1A", "HSF1", "YY1", "SRF", "SMAD3", "ESR1",
    "AR", "PPARG", "ATF3", "IRF1", "REST", "NRF1", "CLOCK", "TFEB",
    "SOX4", "GATA4", "CREB1", "EGR1",
}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def fetch_jaspar_nr() -> str:
    if JASPAR_CACHE.is_file() and JASPAR_CACHE.stat().st_size > 100_000:
        return JASPAR_CACHE.read_text(encoding="utf-8")
    req = urllib.request.Request(JASPAR_URL, headers={"User-Agent": "HALO-Research/1.5"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read().decode("utf-8")
    JASPAR_CACHE.write_text(raw, encoding="utf-8")
    return raw


def parse_jaspar_pfms(raw: str) -> list[dict]:
    """Parse JASPAR multi-matrix format into dicts with exact A/C/G/T count columns."""
    blocks = re.split(r"(?m)^>", raw)
    out: list[dict] = []
    for blk in blocks:
        blk = blk.strip()
        if not blk:
            continue
        lines = [ln.strip() for ln in blk.splitlines() if ln.strip()]
        if len(lines) < 5:
            continue
        header_parts = lines[0].split(None, 1)
        matrix_id = header_parts[0].strip()
        tf_name = header_parts[1].strip() if len(header_parts) > 1 else matrix_id
        rows: dict[str, list[float]] = {}
        for ln in lines[1:5]:
            m = re.match(r"^([ACGT])\s*\[\s*(.*?)\s*\]$", ln)
            if not m:
                continue
            base = m.group(1)
            vals = [float(x) for x in m.group(2).split()]
            rows[base] = vals
        if len(rows) != 4:
            continue
        width = len(rows["A"])
        if width < 6 or any(len(rows[b]) != width for b in "ACGT"):
            continue
        out.append({"matrix_id": matrix_id, "name": tf_name, "width": width, "pfm": rows})
    return out


def build_pwm(pfm: dict[str, list[float]]) -> tuple[list[tuple[float, float, float, float]], list[float], float, float, float]:
    """Build standard JASPAR log-odds PWM (base-2) with pseudocount=0.8, suffix-max bounds, min/max, and total IC."""
    width = len(pfm["A"])
    pwm: list[tuple[float, float, float, float]] = []
    col_max: list[float] = []
    min_s = 0.0
    max_s = 0.0
    total_ic = 0.0
    pseudo = 0.8
    for pos in range(width):
        col = [pfm[b][pos] for b in "ACGT"]
        n = sum(col)
        probs = [(c + pseudo * 0.25) / (n + pseudo) for c in col]
        ic = 2.0 + sum(p * math.log2(p) for p in probs if p > 0)
        total_ic += ic
        scores = (
            math.log2(probs[0] / 0.25),
            math.log2(probs[1] / 0.25),
            math.log2(probs[2] / 0.25),
            math.log2(probs[3] / 0.25),
        )
        pwm.append(scores)
        cmax = max(scores)
        col_max.append(cmax)
        min_s += min(scores)
        max_s += cmax
    # suffix_max[j] = maximum possible score achievable from positions j+1 .. width-1
    suffix_max = [0.0] * width
    acc = 0.0
    for j in range(width - 1, -1, -1):
        suffix_max[j] = acc
        acc += col_max[j]
    return pwm, suffix_max, min_s, max_s, total_ic


def classify_tf(tf_name: str, halo_syms: set[str]) -> tuple[str, str]:
    """Return (primary_halo_symbol, biological_role) for a JASPAR TF matrix name."""
    parts = [p.split("(")[0].strip().upper() for p in tf_name.split("::")]
    halo_hits = [p for p in parts if p in halo_syms]
    primary_halo = halo_hits[0] if halo_hits else ""
    role = "aging_tf"
    for p in parts:
        if p in TF_ROLES:
            role = TF_ROLES[p]
            break
    return primary_halo, role


def scan_all_targets_numpy(
    targets: list[dict],
    compiled_pwms: list[dict],
    rel_cutoff: float = 0.88,
    max_dist_bp: int = 75,
    half_win: int = 90,
) -> list[list[dict]]:
    """Exact vectorized NumPy PWM scan across both strands of all GRCh38 target windows."""
    n_targets = len(targets)
    win_len = 2 * half_win + 1  # 181 bp centered at target_center_bp
    lut = np.full(256, 4, dtype=np.uint8)
    lut[ord("A")] = 0
    lut[ord("C")] = 1
    lut[ord("G")] = 2
    lut[ord("T")] = 3

    arr_p = np.full((n_targets, win_len), 4, dtype=np.uint8)
    slices_p: list[str] = []
    slices_m: list[str] = []
    slice_starts: list[int] = []

    for idx, t in enumerate(targets):
        seq_u = t["seq"].upper()
        w_start = t["win_start"]
        center = t["center_bp"]
        s_start = center - half_win
        slice_starts.append(s_start)

        # Extract exact [center - half_win .. center + half_win] padded with 'N' if needed
        chars = ["N"] * win_len
        src_a = max(0, s_start - w_start)
        dst_a = max(0, w_start - s_start)
        copy_n = min(len(seq_u) - src_a, win_len - dst_a)
        if copy_n > 0:
            sub = seq_u[src_a : src_a + copy_n]
            chars[dst_a : dst_a + copy_n] = list(sub)
        sub_full = "".join(chars)
        slices_p.append(sub_full)
        slices_m.append(revcomp(sub_full))
        arr_p[idx] = lut[np.frombuffer(sub_full.encode("ascii"), dtype=np.uint8)]

    # Exact reverse-complement integer array: A(0)<->T(3), C(1)<->G(2), N(4)->N(4)
    comp_lut = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
    arr_m = comp_lut[arr_p[:, ::-1]]

    per_target_hits: list[list[dict]] = [[] for _ in range(n_targets)]

    for m in compiled_pwms:
        w = m["width"]
        if win_len < w:
            continue
        span_s = m["span_s"]
        if span_s <= 0:
            continue
        min_s = m["min_s"]
        abs_thresh = min_s + rel_cutoff * span_s

        pwm_np = np.full((w, 5), -1e6, dtype=np.float32)
        for j, tup in enumerate(m["pwm"]):
            pwm_np[j, :4] = tup

        n_pos = win_len - w + 1
        # Valid start indices on '+' strand whose motif center lies within +-max_dist_bp of half_win
        pos_idx = np.arange(n_pos, dtype=np.int32)
        centers_p = pos_idx + (w - 1) // 2
        valid_p = np.abs(centers_p - half_win) <= max_dist_bp
        # On '-' strand, start index i maps to g_end = s_start + (win_len - 1 - i), g_start = g_end - w + 1
        # so midpoint offset from s_start is (win_len - 1 - i) - (w - 1) // 2
        centers_m = (win_len - 1 - pos_idx) - (w - 1) // 2
        valid_m = np.abs(centers_m - half_win) <= max_dist_bp

        scores_p = np.zeros((n_targets, n_pos), dtype=np.float32)
        scores_m = np.zeros((n_targets, n_pos), dtype=np.float32)
        for j in range(w):
            col = pwm_np[j]
            scores_p += col[arr_p[:, j : j + n_pos]]
            scores_m += col[arr_m[:, j : j + n_pos]]

        scores_p[:, ~valid_p] = -1e9
        scores_m[:, ~valid_m] = -1e9

        best_i_p = np.argmax(scores_p, axis=1)
        best_s_p = scores_p[np.arange(n_targets), best_i_p]
        best_i_m = np.argmax(scores_m, axis=1)
        best_s_m = scores_m[np.arange(n_targets), best_i_m]

        use_p = best_s_p >= best_s_m
        best_s = np.where(use_p, best_s_p, best_s_m)
        hit_targets = np.nonzero(best_s >= abs_thresh)[0]

        for ti in hit_targets.tolist():
            t = targets[ti]
            s_start = slice_starts[ti]
            center = t["center_bp"]
            is_plus = bool(use_p[ti])
            if is_plus:
                i_hit = int(best_i_p[ti])
                g_start = s_start + i_hit
                g_end = g_start + w - 1
                strand = "+"
                matched = slices_p[ti][i_hit : i_hit + w]
            else:
                i_hit = int(best_i_m[ti])
                g_end = s_start + (win_len - 1 - i_hit)
                g_start = g_end - w + 1
                strand = "-"
                matched = slices_m[ti][i_hit : i_hit + w]

            rel = (float(best_s[ti]) - min_s) / span_s
            m_center = (g_start + g_end) // 2
            overlaps_cpg = int(
                t["target_kind"] == "aging_cpg" and g_start <= center + 1 and g_end >= center
            )
            overlaps_guide = int(
                t["guide_start"] > 0 and g_start <= t["guide_end"] and g_end >= t["guide_start"]
            )
            per_target_hits[ti].append({
                "matrix_id": m["matrix_id"],
                "tf_name": m["name"],
                "tf_halo_symbol": m["halo_sym"],
                "tf_role": m["role"],
                "strand": strand,
                "motif_start_bp": g_start,
                "motif_end_bp": g_end,
                "rel_center_bp": m_center - center,
                "rel_score": round(rel, 4),
                "ic_bits": round(m["ic"], 1),
                "matched_seq": matched,
                "overlaps_cpg": overlaps_cpg,
                "overlaps_guide": overlaps_guide,
            })

    # Rank and deduplicate up to top 6 distinct TFs per target
    final_hits: list[list[dict]] = []
    for hits in per_target_hits:
        hits.sort(
            key=lambda h: (
                -h["overlaps_cpg"],
                -h["overlaps_guide"],
                -h["rel_score"],
                -h["ic_bits"],
                abs(h["rel_center_bp"]),
            )
        )
        selected: list[dict] = []
        seen_tf: set[str] = set()
        for h in hits:
            tf_key = h["tf_name"].split("(")[0].upper()
            if tf_key in seen_tf:
                continue
            seen_tf.add(tf_key)
            selected.append(h)
            if len(selected) >= 6:
                break
        final_hits.append(selected)
    return final_hits


def export_client_pfms(matrices: list[dict]) -> None:
    """Write compact 32-TF JASPAR 2024 PFM table for live browser motif disruption scoring."""
    picked: list[dict] = []
    seen: set[str] = set()
    # Match exact uppercase names first (prefer clean canonical non-var2 entries)
    sorted_mats = sorted(matrices, key=lambda x: ("(var." in x["name"], x["matrix_id"]))
    for m in sorted_mats:
        base_name = m["name"].split("(")[0].strip().upper()
        if base_name in CLIENT_FLAGSHIP_NAMES and base_name not in seen:
            seen.add(base_name)
            picked.append({
                "id": m["matrix_id"],
                "name": base_name,
                "role": m["role"],
                "ic": round(m["ic"], 1),
                "pfm": [
                    [int(round(v)) for v in m["pfm"]["A"]],
                    [int(round(v)) for v in m["pfm"]["C"]],
                    [int(round(v)) for v in m["pfm"]["G"]],
                    [int(round(v)) for v in m["pfm"]["T"]],
                ],
            })
    picked.sort(key=lambda x: x["name"])
    OUT_TS_PFMS.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "/**\n"
        " * Flagship human aging & rejuvenation transcription factor PFMs from JASPAR 2024 CORE (CC BY 4.0).\n"
        " * Source: Rauluseviciute et al., Nucleic Acids Res. 2024 (doi:10.1093/nar/gkad1059).\n"
        " * Rows in pfm are [A, C, G, T] nucleotide counts per motif position.\n"
        " */\n"
        "export interface JasparPfmEntry {\n"
        "  id: string;\n"
        "  name: string;\n"
        "  role: string;\n"
        "  ic: number;\n"
        "  pfm: [number[], number[], number[], number[]];\n"
        "}\n\n"
        f"export const JASPAR_AGING_PFMS: JasparPfmEntry[] = {json.dumps(picked, separators=(',', ':'))};\n"
    )
    OUT_TS_PFMS.write_text(header, encoding="utf-8")
    print(f"Wrote {len(picked)} flagship JASPAR 2024 PFMs to {OUT_TS_PFMS} ({OUT_TS_PFMS.stat().st_size:,} bytes)")


def main() -> None:
    if not SEQ_CACHE.is_file():
        raise FileNotFoundError(
            f"Missing GRCh38 window cache {SEQ_CACHE}; run prepare_epigenetic_guides_and_regimes.py first."
        )

    # Load HALO 1,060 symbols
    with (SOURCES / "gene_dna_architecture.tsv").open(encoding="utf-8") as f:
        halo_syms = {r["gene_symbol"].upper() for r in csv.DictReader(f, delimiter="\t")}

    # Load 1,787 epigenetic/enhancer guides
    with (SOURCES / "dna_epigenetic_guides.tsv").open(encoding="utf-8") as f:
        epi_guides = list(csv.DictReader(f, delimiter="\t"))

    seq_cache: dict[str, str] = json.loads(SEQ_CACHE.read_text(encoding="utf-8"))
    # Index cached GRCh38 sequences by (chrom, midpoint) -> (win_start, seq)
    seq_by_mid: dict[tuple[str, int], tuple[int, str]] = {}
    for k, seq_val in seq_cache.items():
        m = re.match(r"^([^:]+):(\d+)\.\.(\d+):", k)
        if not m:
            continue
        c_k, s_k, e_k = m.group(1), int(m.group(2)), int(m.group(3))
        seq_by_mid[(c_k, (s_k + e_k) // 2)] = (s_k, seq_val)

    raw_jaspar = fetch_jaspar_nr()
    all_mats = parse_jaspar_pfms(raw_jaspar)

    compiled: list[dict] = []
    for m in all_mats:
        parts = [p.split("(")[0].strip().upper() for p in m["name"].split("::")]
        is_relevant = any(p in halo_syms for p in parts) or any(p in ("CTCF", "POU5F1", "SOX2", "NANOG") for p in parts)
        if not is_relevant:
            continue
        pwm, suffix_max, min_s, max_s, ic = build_pwm(m["pfm"])
        # Require >= 8.5 bits information content so short low-specificity motifs don't spam results
        if ic < 8.5:
            continue
        halo_sym, role = classify_tf(m["name"], halo_syms)
        compiled.append({
            **m,
            "pwm": pwm,
            "suffix_max": suffix_max,
            "min_s": min_s,
            "max_s": max_s,
            "span_s": max_s - min_s,
            "ic": ic,
            "halo_sym": halo_sym,
            "role": role,
        })

    print(f"Compiled {len(compiled)} high-IC (>=8.5 bits) JASPAR 2024 aging/rejuvenation human PFMs")
    export_client_pfms(compiled)

    targets_batch: list[dict] = []
    for g in epi_guides:
        chrom = g["chromosome"]
        center_bp = int(g["target_center_bp"])
        hit_seq = seq_by_mid.get((chrom, center_bp))
        if not hit_seq:
            continue
        win_start, seq = hit_seq

        cut_bp = int(g["cut_pos_bp"])
        g_strand = g["guide_strand"]
        if g_strand == "+":
            guide_start = cut_bp - 16
            guide_end = cut_bp + 3
        else:
            guide_start = cut_bp - 3
            guide_end = cut_bp + 16
        targets_batch.append({
            "g": g,
            "chrom": chrom,
            "center_bp": center_bp,
            "win_start": win_start,
            "seq": seq,
            "target_kind": g["target_kind"],
            "guide_start": guide_start,
            "guide_end": guide_end,
        })

    all_hits = scan_all_targets_numpy(
        targets=targets_batch,
        compiled_pwms=compiled,
        rel_cutoff=0.88,
        max_dist_bp=75,
    )

    out_rows: list[dict] = []
    targets_with_hits = 0
    cpg_overlap_total = 0
    guide_overlap_total = 0
    tf_counts: Counter[str] = Counter()

    for t, hits in zip(targets_batch, all_hits):
        g = t["g"]
        chrom = t["chrom"]
        if hits:
            targets_with_hits += 1
        for h in hits:
            cpg_overlap_total += h["overlaps_cpg"]
            guide_overlap_total += h["overlaps_guide"]
            tf_counts[h["tf_name"].split("(")[0].upper()] += 1
            out_rows.append({
                "entrez": g["entrez"],
                "gene_symbol": g["gene_symbol"],
                "target_id": g["target_id"],
                "target_kind": g["target_kind"],
                "element_class": g["element_class"],
                "chromosome": chrom,
                "matrix_id": h["matrix_id"],
                "tf_name": h["tf_name"],
                "tf_halo_symbol": h["tf_halo_symbol"],
                "tf_role": h["tf_role"],
                "strand": h["strand"],
                "motif_start_bp": h["motif_start_bp"],
                "motif_end_bp": h["motif_end_bp"],
                "rel_center_bp": h["rel_center_bp"],
                "rel_score": f"{h['rel_score']:.4f}",
                "ic_bits": f"{h['ic_bits']:.1f}",
                "matched_seq": h["matched_seq"],
                "overlaps_cpg": h["overlaps_cpg"],
                "overlaps_guide": h["overlaps_guide"],
            })

    fieldnames = [
        "entrez", "gene_symbol", "target_id", "target_kind", "element_class", "chromosome",
        "matrix_id", "tf_name", "tf_halo_symbol", "tf_role", "strand",
        "motif_start_bp", "motif_end_bp", "rel_center_bp", "rel_score", "ic_bits",
        "matched_seq", "overlaps_cpg", "overlaps_guide",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    unique_genes = len({r["entrez"] for r in out_rows})
    unique_tfs = len({r["matrix_id"] for r in out_rows})

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest["dna_tf_motifs"] = {
        "title": "JASPAR 2024 Aging Transcription Factor Binding Motifs across GRCh38 CpGs & ENCODE cCREs",
        "file": "dna_tf_motifs.tsv",
        "rows": len(out_rows),
        "build": "JASPAR2024_CORE_GRCh38",
        "release_date": "2024-01",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "url": "https://jaspar2024.elixir.no/download/",
        "doi": "10.1093/nar/gkad1059",
        "pmids": ["37962376"],
        "citation": "Rauluseviciute et al. (2024), Nucleic Acids Res. 52(D1):D174-D182 (JASPAR 2024 CORE human PFMs, CC BY 4.0) scanned across HALO Ensembl GRCh38 aging CpG and ENCODE V3 cCRE windows.",
        "sha256": sha,
        "notes": (
            f"{len(out_rows):,} high-confidence (rel_score>=0.88, IC>=8.5 bits) GRCh38 TF binding motifs across "
            f"{targets_with_hits:,}/{len(epi_guides):,} aging CpGs & ENCODE cCREs ({unique_genes} HALO genes, "
            f"{unique_tfs} JASPAR 2024 matrices); {cpg_overlap_total:,} directly span aging CpG dinucleotides "
            f"and {guide_overlap_total:,} overlap HALO sequence-verified epigenetic CRISPR guides."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(
        f"Wrote {len(out_rows):,} TF motif hits across {targets_with_hits:,}/{len(epi_guides):,} targets "
        f"({unique_genes} genes, {unique_tfs} matrices, {cpg_overlap_total:,} CpG-spanning, {guide_overlap_total:,} guide-overlapping)"
    )
    print("Top 12 binding aging TFs:", tf_counts.most_common(12))
    print(f"Pinned dna_tf_motifs in manifest.json (sha256={sha[:12]})")


if __name__ == "__main__":
    main()
