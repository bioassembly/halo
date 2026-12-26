#!/usr/bin/env python3
"""Ingest official ENCODE4 ENCODE-rE2G 3D enhancer-to-gene maps across 7 adult human organs (CC BY 4.0).

Produces:
  1. data/sources/dna_3d_enhancer_links.tsv (61st pinned HALO open-license source, CC BY 4.0)
     Unified GRCh38 3D distal enhancer-to-gene regulatory loops across 7 primary adult human organs
     (Brain DLPFC, Heart Left Ventricle, Skeletal Muscle Gastrocnemius, Omental Adipose,
     Suprapubic Skin, Immune Spleen, and Adult Liver), with organ specificity, ENCODE-rE2G scores,
     Hi-C 3D contact, ABC scores, and genome-wide 3D bystander gene collision audits.
  2. frontend/src/data/haloSeedIndex.ts
     Compact 12-nt PAM-proximal SpCas9 seed index across HALO's 1,787 GRCh38 aging CpG & cCRE
     windows for real-time off-target seed collision checks in the Live Guide Designer.

Upstream source:
  ENCODE4 Consortium / Engreitz Lab ENCODE-rE2G thresholded element-gene links (GRCh38, CC BY 4.0)
  Gschwind et al. (2023), bioRxiv doi:10.1101/2023.11.09.563812; ENCODE Portal (encodeproject.org)
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
CACHE_DIR = ROOT / ".cache" / "encode_re2g"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OUT_TSV = SOURCES / "dna_3d_enhancer_links.tsv"
OUT_SEED_TS = ROOT / "frontend" / "src" / "data" / "haloSeedIndex.ts"
MANIFEST_PATH = SOURCES / "manifest.json"
SEQ_CACHE = ROOT / ".cache" / "epigenetic_grch38_seq_cache.json"

# 7 official released ENCODE4 GRCh38 adult human primary organ ENCODE-rE2G thresholded BED.gz files (CC BY 4.0)
ORGAN_FILES: list[tuple[str, str, str, str]] = [
    ("brain", "Dorsolateral prefrontal cortex", "ENCSR581UQX", "ENCFF293UNU"),
    ("heart", "Heart left ventricle", "ENCSR860BVJ", "ENCFF288BXT"),
    ("muscle", "Skeletal muscle (gastrocnemius)", "ENCSR157MXU", "ENCFF902UNK"),
    ("adipose", "Omental adipose tissue", "ENCSR264LDY", "ENCFF501WVN"),
    ("skin", "Suprapubic skin", "ENCSR478AZK", "ENCFF953AAS"),
    ("immune", "Spleen (immune)", "ENCSR426ZDZ", "ENCFF347JFG"),
    ("liver", "Adult liver", "ENCSR731BRS", "ENCFF167GAJ"),
]

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def fetch_organ_bed(organ: str, encff: str) -> Path:
    dest = CACHE_DIR / f"{organ}_{encff}.bed.gz"
    if dest.is_file() and dest.stat().st_size > 1_000_000:
        return dest
    url = f"https://www.encodeproject.org/files/{encff}/@@download/{encff}.bed.gz"
    print(f"Downloading ENCODE-rE2G {organ} ({encff})...")
    req = urllib.request.Request(url, headers={"User-Agent": "HALO-Research/1.5"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        data = resp.read()
    dest.write_bytes(data)
    return dest


def load_halo_genes() -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]], set[str]]:
    """Return (by_ensembl, by_symbol, essential_or_cancer_syms)."""
    by_ens: dict[str, tuple[str, str]] = {}
    by_sym: dict[str, tuple[str, str]] = {}
    with (SOURCES / "gene_dna_architecture.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ent = (row.get("entrez") or "").strip()
            sym = (row.get("gene_symbol") or "").strip()
            ens = (row.get("ensembl_id") or "").strip().split(".")[0]
            if ent and sym:
                by_sym[sym.upper()] = (ent, sym)
                if ens:
                    by_ens[ens] = (ent, sym)

    essential_syms: set[str] = set()
    with (SOURCES / "genomic_regimes.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("is_essential") == "1" or row.get("is_cancer_driver") == "1":
                essential_syms.add((row.get("symbol") or "").strip().upper())
    return by_ens, by_sym, essential_syms


def load_ccre_intervals() -> dict[str, list[tuple[int, int, str]]]:
    """Load HALO ENCODE SCREEN V3 cCRE intervals per chromosome for cross-linking."""
    by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with (SOURCES / "dna_regulatory_ccres.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = (row.get("chromosome") or "").strip()
            if not chrom:
                continue
            by_chr[chrom].append((
                int(row["start_bp"]),
                int(row["end_bp"]),
                (row.get("ccre_accession") or "").strip(),
            ))
    for chrom in by_chr:
        by_chr[chrom].sort()
    return by_chr


def build_halo_seed_index() -> None:
    """Build compact 12-nt PAM-proximal SpCas9 seed index across HALO's 1,787 GRCh38 windows."""
    if not SEQ_CACHE.is_file():
        return
    with (SOURCES / "dna_epigenetic_guides.tsv").open(encoding="utf-8") as f:
        epi_guides = list(csv.DictReader(f, delimiter="\t"))

    seq_cache: dict[str, str] = json.loads(SEQ_CACHE.read_text(encoding="utf-8"))
    seq_by_mid: dict[tuple[str, int], str] = {}
    for k, seq_val in seq_cache.items():
        m = re.match(r"^([^:]+):(\d+)\.\.(\d+):", k)
        if m:
            seq_by_mid[(m.group(1), (int(m.group(2)) + int(m.group(3))) // 2)] = seq_val.upper()

    # Map each 12-nt seed immediately upstream of an NGG PAM -> set of HALO gene symbols
    seed_to_genes: dict[str, set[str]] = defaultdict(set)
    for g in epi_guides:
        sym = g["gene_symbol"]
        seq = seq_by_mid.get((g["chromosome"], int(g["target_center_bp"])))
        if not seq:
            continue
        for strand_seq in (seq, revcomp(seq)):
            for m in re.finditer(r"(?=([ACGT]{12})[ACGT]GG)", strand_seq):
                seed_to_genes[m.group(1)].add(sym)

    # Keep only seeds shared across >= 2 distinct HALO aging regulatory genes (collision hotspots)
    shared = {seed: sorted(genes)[:5] for seed, genes in seed_to_genes.items() if len(genes) >= 2}
    OUT_SEED_TS.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "/**\n"
        " * 12-nt PAM-proximal SpCas9 seed collision index across HALO's 1,787 GRCh38 aging CpG & ENCODE cCRE windows.\n"
        " * Maps 12-nt seeds occurring upstream of NGG PAMs in >=2 distinct HALO aging genes to those gene symbols.\n"
        " */\n"
        f"export const HALO_SHARED_SEEDS: Record<string, string[]> = {json.dumps(shared, separators=(',', ':'), sort_keys=True)};\n"
    )
    OUT_SEED_TS.write_text(header, encoding="utf-8")
    print(f"Wrote {len(shared):,} multi-gene 12-nt SpCas9 seed collisions to {OUT_SEED_TS} ({OUT_SEED_TS.stat().st_size:,} bytes)")


def main() -> None:
    by_ens, by_sym, essential_syms = load_halo_genes()
    ccres_by_chr = load_ccre_intervals()

    # Collect every distal thresholded enhancer link across all 7 human organs
    # Store tuples per chromosome: (start, end, organ, target_sym, target_ens, tss, score, abc, contact, enh_class)
    raw_by_chr: dict[str, list[tuple]] = defaultdict(list)
    total_raw_links = 0

    for organ, _label, _encsr, encff in ORGAN_FILES:
        bed_path = fetch_organ_bed(organ, encff)
        organ_links = 0
        with gzip.open(bed_path, "rt", encoding="utf-8") as fh:
            header_line = fh.readline().lstrip("#").rstrip("\n")
            cols = header_line.split("\t")
            col_idx = {c: i for i, c in enumerate(cols)}
            i_chr = col_idx["chr"]
            i_start = col_idx["start"]
            i_end = col_idx["end"]
            i_cls = col_idx["class"]
            i_gene = col_idx["TargetGene"]
            i_ens = col_idx["TargetGeneEnsemblID"]
            i_tss = col_idx["TargetGeneTSS"]
            i_self = col_idx["isSelfPromoter"]
            i_contact = col_idx["3DContact.Feature"]
            i_abc = col_idx["ABC.Score.Feature"]
            i_score = col_idx["Score"]

            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= i_score:
                    continue
                if parts[i_self].upper() == "TRUE":
                    continue
                chrom = parts[i_chr].replace("chr", "")
                if chrom not in {str(x) for x in range(1, 23)} | {"X", "Y"}:
                    continue
                start = int(parts[i_start])
                end = int(parts[i_end])
                target_sym = parts[i_gene].strip()
                target_ens = parts[i_ens].strip().split(".")[0]
                tss = int(float(parts[i_tss]))
                score = float(parts[i_score])
                abc = float(parts[i_abc])
                contact = float(parts[i_contact])
                enh_class = parts[i_cls].strip()
                raw_by_chr[chrom].append((start, end, organ, target_sym, target_ens, tss, score, abc, contact, enh_class))
                organ_links += 1
        total_raw_links += organ_links
        print(f"  Parsed {organ:8s} ({encff}): {organ_links:,} distal 3D enhancer-gene links")

    print(f"Total genome-wide distal ENCODE-rE2G links across 7 human organs: {total_raw_links:,}")

    # Sweep-line merge overlapping enhancers (within 250 bp gap) across the 7 organs per chromosome
    # so we accurately count (a) how many organs activate each enhancer->gene loop AND
    # (b) all genome-wide 3D bystander genes looped by that exact same enhancer locus.
    candidates_by_entrez: dict[str, list[dict]] = defaultdict(list)

    for chrom, recs in raw_by_chr.items():
        recs.sort(key=lambda r: (r[0], r[1]))
        ccre_list = ccres_by_chr.get(chrom, [])
        ccre_ptr = 0
        n_ccres = len(ccre_list)

        n = len(recs)
        idx = 0
        while idx < n:
            c_start = recs[idx][0]
            c_end = recs[idx][1]
            cluster = [recs[idx]]
            idx += 1
            while idx < n and recs[idx][0] <= c_end + 250:
                if recs[idx][1] > c_end:
                    c_end = recs[idx][1]
                cluster.append(recs[idx])
                idx += 1

            # Check if this enhancer cluster targets any HALO aging gene
            halo_targets: dict[str, list[tuple]] = defaultdict(list)
            all_target_syms: set[str] = set()
            for r in cluster:
                t_sym = r[3]
                t_ens = r[4]
                all_target_syms.add(t_sym.upper())
                hit = by_ens.get(t_ens) or by_sym.get(t_sym.upper())
                if hit:
                    halo_targets[hit[0]].append((hit[1], r))

            if not halo_targets:
                continue

            # Find overlapping ENCODE V3 cCRE if present
            while ccre_ptr < n_ccres and ccre_list[ccre_ptr][1] < c_start:
                ccre_ptr += 1
            ov_ccres: list[str] = []
            scan_p = ccre_ptr
            while scan_p < n_ccres and ccre_list[scan_p][0] <= c_end:
                if ccre_list[scan_p][1] >= c_start:
                    ov_ccres.append(ccre_list[scan_p][2])
                scan_p += 1
            ccre_str = ";".join(ov_ccres[:3])

            enh_center = (c_start + c_end) // 2
            enh_id = f"chr{chrom}:{c_start}-{c_end}"

            for ent, items in halo_targets.items():
                halo_sym = items[0][0]
                organ_best: dict[str, tuple[float, float, float]] = {}
                tss_bp = items[0][1][5]
                enh_class = items[0][1][9]
                for _hs, r in items:
                    org = r[2]
                    sc, abc, cont = r[6], r[7], r[8]
                    prev = organ_best.get(org)
                    if prev is None or sc > prev[0]:
                        organ_best[org] = (sc, abc, cont)
                    tss_bp = r[5]

                active_organs = sorted(organ_best.keys())
                organ_count = len(active_organs)
                max_score = max(v[0] for v in organ_best.values())
                max_abc = max(v[1] for v in organ_best.values())
                max_contact = max(v[2] for v in organ_best.values())
                organ_scores = ";".join(f"{o}:{organ_best[o][0]:.3f}" for o in active_organs)

                # All OTHER human genes looped by this exact enhancer across the 7 organs
                bystanders = sorted(s for s in all_target_syms if s != halo_sym.upper())
                bystander_count = len(bystanders)
                bystander_ess = sorted(s for s in bystanders if s in essential_syms)

                if organ_count == 1 and bystander_count == 0:
                    spec_cls = "organ_specific_clean"
                elif organ_count == 1:
                    spec_cls = "organ_specific_shared_enhancer"
                elif organ_count <= 3 and bystander_count == 0:
                    spec_cls = "multi_organ_clean"
                else:
                    spec_cls = "broad_or_pleiotropic"

                candidates_by_entrez[ent].append({
                    "entrez": ent,
                    "gene_symbol": halo_sym,
                    "enhancer_id": enh_id,
                    "chromosome": chrom,
                    "start_bp": c_start,
                    "end_bp": c_end,
                    "enhancer_class": enh_class,
                    "dist_to_tss_bp": enh_center - tss_bp,
                    "active_organs": ";".join(active_organs),
                    "organ_count": organ_count,
                    "max_re2g_score": round(max_score, 4),
                    "max_abc_score": round(max_abc, 4),
                    "max_3d_contact": round(max_contact, 5),
                    "organ_scores": organ_scores,
                    "bystander_count": bystander_count,
                    "bystander_genes": ";".join(bystanders[:8]),
                    "bystander_essential": ";".join(bystander_ess[:5]),
                    "overlapping_ccre": ccre_str,
                    "specificity_class": spec_cls,
                })

    # Select up to top 10 highest-value 3D enhancers per HALO gene:
    # guarantee representation of clean organ-specific enhancers across distinct organs + strongest rE2G loops
    out_rows: list[dict] = []
    for ent in sorted(candidates_by_entrez.keys(), key=lambda x: int(x)):
        items = candidates_by_entrez[ent]
        items.sort(
            key=lambda x: (
                0 if x["specificity_class"] == "organ_specific_clean" else (1 if x["organ_count"] == 1 else (2 if x["bystander_count"] == 0 else 3)),
                -x["max_re2g_score"],
                abs(x["dist_to_tss_bp"]),
            )
        )
        picked: list[dict] = []
        seen_ids: set[str] = set()
        # First pass: pick top clean organ-specific enhancer per distinct organ (up to 7)
        seen_single_org: set[str] = set()
        for it in items:
            if it["specificity_class"] == "organ_specific_clean" and it["active_organs"] not in seen_single_org:
                picked.append(it)
                seen_ids.add(it["enhancer_id"])
                seen_single_org.add(it["active_organs"])
        # Second pass: fill up to 10 with top overall rE2G score enhancers
        by_score = sorted(items, key=lambda x: (-x["max_re2g_score"], x["bystander_count"], abs(x["dist_to_tss_bp"])))
        for it in by_score:
            if len(picked) >= 10:
                break
            if it["enhancer_id"] not in seen_ids:
                picked.append(it)
                seen_ids.add(it["enhancer_id"])
        # Final display order: clean organ-specific first, then score desc
        picked.sort(key=lambda x: (0 if x["specificity_class"] == "organ_specific_clean" else 1, -x["max_re2g_score"]))
        out_rows.extend(picked)

    fieldnames = [
        "entrez", "gene_symbol", "enhancer_id", "chromosome", "start_bp", "end_bp",
        "enhancer_class", "dist_to_tss_bp", "active_organs", "organ_count",
        "max_re2g_score", "max_abc_score", "max_3d_contact", "organ_scores",
        "bystander_count", "bystander_genes", "bystander_essential",
        "overlapping_ccre", "specificity_class",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    unique_genes = len({r["entrez"] for r in out_rows})
    clean_org = sum(1 for r in out_rows if r["specificity_class"] == "organ_specific_clean")
    genes_with_clean_org = len({r["entrez"] for r in out_rows if r["specificity_class"] == "organ_specific_clean"})
    zero_byst = sum(1 for r in out_rows if r["bystander_count"] == 0)
    with_ess_byst = sum(1 for r in out_rows if r["bystander_essential"])

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest["dna_3d_enhancer_links"] = {
        "title": "ENCODE4 rE2G 3D Tissue-Specific Enhancer-to-Gene Regulatory Links across 7 Adult Human Organs",
        "file": "dna_3d_enhancer_links.tsv",
        "rows": len(out_rows),
        "build": "ENCODE4_rE2G_GRCh38_7organs",
        "release_date": "2024-06",
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "url": "https://www.encodeproject.org/search/?type=Annotation&annotation_type=element+gene+regulatory+interaction+predictions",
        "doi": "10.1101/2023.11.09.563812",
        "pmids": [],
        "citation": (
            "ENCODE4 Consortium / Gschwind et al. (2023), bioRxiv doi:10.1101/2023.11.09.563812 "
            "(ENCODE-rE2G GRCh38 thresholded element-gene links, CC BY 4.0: Brain ENCSR581UQX/ENCFF293UNU, "
            "Heart ENCSR860BVJ/ENCFF288BXT, Muscle ENCSR157MXU/ENCFF902UNK, Adipose ENCSR264LDY/ENCFF501WVN, "
            "Skin ENCSR478AZK/ENCFF953AAS, Immune Spleen ENCSR426ZDZ/ENCFF347JFG, Liver ENCSR731BRS/ENCFF167GAJ)."
        ),
        "sha256": sha,
        "notes": (
            f"{len(out_rows):,} GRCh38 3D distal enhancer-to-gene links across {unique_genes} HALO genes and "
            f"7 adult human organs (Brain, Heart, Muscle, Adipose, Skin, Immune, Liver); "
            f"{clean_org:,} clean 1-organ-specific bystander-free enhancers across {genes_with_clean_org} genes, "
            f"{zero_byst:,} zero-bystander enhancers total, and {with_ess_byst:,} enhancers flagged for essential/cancer bystander collisions."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(
        f"Wrote {len(out_rows):,} ENCODE-rE2G 3D enhancer links across {unique_genes} HALO genes "
        f"({clean_org:,} clean 1-organ-specific across {genes_with_clean_org} genes, "
        f"{zero_byst:,} zero-bystander, {with_ess_byst:,} essential-bystander flagged)"
    )
    print(f"Pinned dna_3d_enhancer_links in manifest.json (sha256={sha[:12]})")

    build_halo_seed_index()


if __name__ == "__main__":
    main()
