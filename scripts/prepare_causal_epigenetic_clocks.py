#!/usr/bin/env python3
"""Ingest Ying et al. (2024 Nature Aging) EWMR causal epigenetic clock CpGs (DamAge, AdaptAge, CausAge)
mapped to exact GRCh38 coordinates + GENCODE v36 genes, with GRCh38 dCas9-TET1 / CRISPRoff guides
for HALO aging-gene DamAge CpGs.

Produces:
  1. data/sources/dna_causal_cpg_clocks.tsv (63rd pinned HALO open-license source, BSD-3-Clause)
  2. frontend/src/data/yingCausalClocks.ts (compact client-side browser calculator + CpG lookup)

Upstream sources:
  - bio-learn/biolearn (New BSD 3-Clause License): YingDamAge.csv, YingAdaptAge.csv, YingCausAge.csv
    Ying et al. (2024), Nature Aging 4:231-246 (doi:10.1038/s43587-023-00557-0)
  - Zhou Lab InfiniumAnnotationV1 HM450.hg38.manifest.gencode.v36.tsv.gz (MIT License)
    Zhou et al. (2017), Nucleic Acids Res. 45(4):e22 (doi:10.1093/nar/gkw967)
  - Ensembl GRCh38 REST DNA sequences (CC BY 4.0) for HALO-gene DamAge CRISPR guides
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import time
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
CACHE_DIR = ROOT / ".cache" / "ying2024"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OUT_TSV = SOURCES / "dna_causal_cpg_clocks.tsv"
OUT_TS = ROOT / "frontend" / "src" / "data" / "yingCausalClocks.ts"
MANIFEST_PATH = SOURCES / "manifest.json"
SEQ_CACHE_PATH = CACHE_DIR / "damage_cpg_grch38_seqs.json"

BIOLEARN_BASE = "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data"
HM450_URL = "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/HM450/HM450.hg38.manifest.gencode.v36.tsv.gz"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def bsmbi_oligos(spacer: str) -> tuple[str, str]:
    s = spacer.upper()
    fwd = f"CACCG{s}" if not s.startswith("G") else f"CACC{s}"
    rc = revcomp(s)
    rev = f"AAAC{rc}C" if not s.startswith("G") else f"AAAC{rc}"
    return fwd, rev


def ensure_file(path: Path, url: str) -> Path:
    if path.is_file() and path.stat().st_size > 1000:
        return path
    req = urllib.request.Request(url, headers={"User-Agent": "HALO-Research/1.5"})
    path.write_bytes(urllib.request.urlopen(req, timeout=60).read())
    return path


def load_clock_csv(path: Path) -> tuple[float, dict[str, float]]:
    intercept = 0.0
    coefs: dict[str, float] = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        next(reader, None)
        for row in reader:
            if len(row) < 2:
                continue
            probe = row[0].strip()
            val = float(row[1].strip())
            if probe.lower() in ("intercept", "(intercept)"):
                intercept = val
            elif probe:
                coefs[probe] = val
    return intercept, coefs


def fetch_grch38_batch(regions: list[str], cache: dict[str, str]) -> None:
    missing = [r for r in regions if r not in cache]
    if not missing:
        return
    print(f"Fetching {len(missing)} GRCh38 DamAge CpG windows from Ensembl REST...")
    for start in range(0, len(missing), 45):
        chunk = missing[start : start + 45]
        req = urllib.request.Request(
            "https://rest.ensembl.org/sequence/region/human",
            data=json.dumps({"regions": chunk}).encode("utf-8"),
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "HALO-Research/1.5",
            },
        )
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req, timeout=40) as resp:
                    items = json.loads(resp.read().decode("utf-8"))
                for item in items:
                    q = item.get("query")
                    seq = (item.get("seq") or "").upper()
                    if q and seq:
                        cache[q] = seq
                break
            except Exception as exc:
                if attempt == 3:
                    print(f"  WARN batch {start}: {exc}")
                else:
                    time.sleep(1.2 * (attempt + 1))
        time.sleep(0.15)
    SEQ_CACHE_PATH.write_text(json.dumps(cache), encoding="utf-8")


def design_cpg_guide(seq: str, win_start: int, cpg_pos: int) -> dict | None:
    """Design best SpCas9 NGG (fallback NG) dCas9-TET1/CRISPRoff guide within +-80 bp of CpG."""
    seq_u = seq.upper()
    best: dict | None = None
    for pam_mode in ("SpCas9_NGG", "SpCas9_NG"):
        for i in range(0, len(seq_u) - 22):
            cands: list[tuple[str, str, str, int]] = []
            pam_p = seq_u[i + 20 : i + 23]
            if (pam_mode == "SpCas9_NGG" and pam_p[1:] == "GG") or (pam_mode == "SpCas9_NG" and pam_p[1] == "G"):
                cands.append((seq_u[i : i + 20], pam_p, "+", win_start + i + 17))
            pam_m = seq_u[i : i + 3]
            if (pam_mode == "SpCas9_NGG" and pam_m[:2] == "CC") or (pam_mode == "SpCas9_NG" and pam_m[1] == "C"):
                cands.append((revcomp(seq_u[i + 3 : i + 23]), revcomp(pam_m), "-", win_start + i + 6))
            for spacer, pam, strand, cut_bp in cands:
                if any(c not in "ACGT" for c in spacer):
                    continue
                dist = abs(cut_bp - cpg_pos)
                if dist > 80:
                    continue
                gc = 100.0 * sum(1 for c in spacer if c in "GC") / 20.0
                score = 100.0 - (0.0 if pam_mode == "SpCas9_NGG" else 10.0)
                if gc < 40 or gc > 70:
                    score -= min(20.0, abs(gc - 55.0) * 0.7)
                else:
                    score -= abs(gc - 55.0) * 0.15
                if "TTTT" in spacer:
                    score -= 24.0
                if spacer[-1] == "G":
                    score += 3.0
                score -= min(18.0, dist * 0.15)
                if best is None or score > best["score"]:
                    fwd, rev = bsmbi_oligos(spacer)
                    best = {
                        "spacer": spacer,
                        "pam": pam,
                        "strand": strand,
                        "score": round(score, 1),
                        "oligo_fwd": fwd,
                        "oligo_rev": rev,
                    }
        if best is not None:
            break
    return best


def main() -> None:
    dam_path = ensure_file(CACHE_DIR / "YingDamAge.csv", f"{BIOLEARN_BASE}/YingDamAge.csv")
    adapt_path = ensure_file(CACHE_DIR / "YingAdaptAge.csv", f"{BIOLEARN_BASE}/YingAdaptAge.csv")
    caus_path = ensure_file(CACHE_DIR / "YingCausAge.csv", f"{BIOLEARN_BASE}/YingCausAge.csv")
    hm450_path = ensure_file(CACHE_DIR / "HM450.hg38.manifest.gencode.v36.tsv.gz", HM450_URL)

    dam_int, dam_coefs = load_clock_csv(dam_path)
    adapt_int, adapt_coefs = load_clock_csv(adapt_path)
    caus_int, caus_coefs = load_clock_csv(caus_path)

    all_probes = sorted(set(dam_coefs) | set(adapt_coefs) | set(caus_coefs))
    probe_set = set(all_probes)
    print(
        f"Loaded Ying 2024 clocks: DamAge={len(dam_coefs)}, AdaptAge={len(adapt_coefs)}, "
        f"CausAge={len(caus_coefs)}, Unique={len(all_probes)}"
    )

    # Load HALO 1,060 genes
    halo_by_sym: dict[str, tuple[str, str]] = {}
    with (SOURCES / "gene_dna_architecture.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sym = (r.get("gene_symbol") or "").strip()
            ent = (r.get("entrez") or "").strip()
            if sym and ent:
                halo_by_sym[sym.upper()] = (ent, sym)

    # Map every clock probe to exact GRCh38 coordinates + GENCODE v36 gene via Zhou Lab HM450 manifest
    anno: dict[str, dict] = {}
    with gzip.open(hm450_path, "rt", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            pid = parts[idx["probeID"]]
            if pid not in probe_set:
                continue
            chrom = parts[idx["CpG_chrm"]].replace("chr", "")
            beg = parts[idx["CpG_beg"]]
            pos = int(beg) + 1 if beg.isdigit() else 0  # BED 0-based start -> 1-based GRCh38 CpG C
            strand = parts[idx["probe_strand"]]
            genes_raw = parts[idx["genesUniq"]]
            genes = [g.strip() for g in genes_raw.split(";") if g.strip() and g.strip() != "NA"]
            dists_raw = parts[idx["distToTSS"]]
            dists = [d.strip() for d in dists_raw.split(";") if d.strip() and d.strip() != "NA"]
            # Prefer a HALO aging gene if multiple genes overlap; else closest gene
            halo_hit = None
            for g in genes:
                if g.upper() in halo_by_sym:
                    halo_hit = halo_by_sym[g.upper()]
                    break
            primary_gene = halo_hit[1] if halo_hit else (genes[0] if genes else "")
            dist_tss = ""
            if dists:
                nums = [int(d) for d in dists if re.match(r"^-?\d+$", d)]
                if nums:
                    dist_tss = str(min(nums, key=abs))
            cgi_pos = parts[idx["CGIposition"]] if "CGIposition" in idx else ""
            if cgi_pos == "NA":
                cgi_pos = ""
            anno[pid] = {
                "chrom": chrom if chrom != "NA" else "",
                "pos": pos,
                "strand": strand if strand != "NA" else "",
                "gene": primary_gene,
                "halo_entrez": halo_hit[0] if halo_hit else "",
                "halo_symbol": halo_hit[1] if halo_hit else "",
                "dist_tss": dist_tss,
                "cgi": cgi_pos,
            }

    # Fetch GRCh38 sequences for HALO-gene DamAge CpGs to design dCas9-TET1 / CRISPRoff guides
    halo_dam_regions: dict[str, tuple[str, int, int]] = {}
    for pid in all_probes:
        if pid not in dam_coefs:
            continue
        info = anno.get(pid)
        if not info or not info["halo_entrez"] or not info["chrom"] or info["pos"] <= 0:
            continue
        w_start = max(1, info["pos"] - 110)
        w_end = info["pos"] + 110
        reg = f"{info['chrom']}:{w_start}..{w_end}:1"
        halo_dam_regions[pid] = (reg, w_start, info["pos"])

    seq_cache: dict[str, str] = json.loads(SEQ_CACHE_PATH.read_text(encoding="utf-8")) if SEQ_CACHE_PATH.is_file() else {}
    fetch_grch38_batch(sorted({v[0] for v in halo_dam_regions.values()}), seq_cache)

    out_rows: list[dict] = []
    client_rows: list[list] = []
    class_counts: Counter[str] = Counter()
    halo_genes_dam: set[str] = set()
    halo_genes_adapt: set[str] = set()
    halo_genes_any: set[str] = set()
    guides_designed = 0

    for pid in all_probes:
        dc = dam_coefs.get(pid)
        ac = adapt_coefs.get(pid)
        cc = caus_coefs.get(pid)
        in_dam = dc is not None
        in_adapt = ac is not None
        in_caus = cc is not None

        if in_dam and in_adapt:
            c_cls = "mixed_causal"
        elif in_dam and in_caus:
            c_cls = "damaging_and_causage"
        elif in_dam:
            c_cls = "damaging_only"
        elif in_adapt and in_caus:
            c_cls = "adaptive_and_causage"
        elif in_adapt:
            c_cls = "adaptive_only"
        else:
            c_cls = "causage_only"
        class_counts[c_cls] += 1

        if in_dam and not in_adapt:
            edit_dir = (
                "dCas9-TET1 demethylate (reduces DamAge)"
                if (dc or 0.0) > 0
                else "CRISPRoff / dCas9-DNMT3A methylate (reduces DamAge)"
            )
        elif in_adapt and not in_dam:
            edit_dir = "Adaptive protective methylation (caution: reversing may strip adaptation)"
        elif in_dam and in_adapt:
            edit_dir = "Dual DamAge + AdaptAge site (context-dependent)"
        else:
            edit_dir = (
                "CausAge hyper-methylation site"
                if (cc or 0.0) > 0
                else "CausAge hypo-methylation site"
            )

        info = anno.get(pid, {
            "chrom": "", "pos": 0, "strand": "", "gene": "",
            "halo_entrez": "", "halo_symbol": "", "dist_tss": "", "cgi": "",
        })
        if info["halo_entrez"]:
            halo_genes_any.add(info["halo_symbol"])
            if in_dam:
                halo_genes_dam.add(info["halo_symbol"])
            if in_adapt:
                halo_genes_adapt.add(info["halo_symbol"])

        g_sp = g_pam = g_st = g_fwd = g_rev = ""
        if pid in halo_dam_regions:
            reg, w_start, cpg_pos = halo_dam_regions[pid]
            seq = seq_cache.get(reg)
            if seq:
                gd = design_cpg_guide(seq, w_start, cpg_pos)
                if gd:
                    g_sp = gd["spacer"]
                    g_pam = gd["pam"]
                    g_st = gd["strand"]
                    g_fwd = gd["oligo_fwd"]
                    g_rev = gd["oligo_rev"]
                    guides_designed += 1

        out_rows.append({
            "probe_id": pid,
            "chromosome": info["chrom"],
            "pos_bp": info["pos"] if info["pos"] > 0 else "",
            "strand": info["strand"],
            "cpg_island": info["cgi"],
            "dist_to_tss_bp": info["dist_tss"],
            "gene_symbol": info["gene"],
            "halo_entrez": info["halo_entrez"],
            "halo_symbol": info["halo_symbol"],
            "causal_class": c_cls,
            "damage_coef": f"{dc:.6f}" if dc is not None else "",
            "adapt_coef": f"{ac:.6f}" if ac is not None else "",
            "causage_coef": f"{cc:.6f}" if cc is not None else "",
            "epigenetic_edit_direction": edit_dir,
            "guide_spacer": g_sp,
            "guide_pam": g_pam,
            "guide_strand": g_st,
            "oligo_bsmbi_fwd": g_fwd,
            "oligo_bsmbi_rev": g_rev,
        })

        # Compact browser tuple: [probe_id, dam, adapt, caus, gene, halo_sym, chr, pos, spacer, pam]
        client_rows.append([
            pid,
            round(dc, 5) if dc is not None else None,
            round(ac, 5) if ac is not None else None,
            round(cc, 5) if cc is not None else None,
            info["gene"],
            info["halo_symbol"],
            info["chrom"],
            info["pos"],
            g_sp,
            g_pam,
        ])

    fieldnames = [
        "probe_id", "chromosome", "pos_bp", "strand", "cpg_island", "dist_to_tss_bp",
        "gene_symbol", "halo_entrez", "halo_symbol", "causal_class",
        "damage_coef", "adapt_coef", "causage_coef", "epigenetic_edit_direction",
        "guide_spacer", "guide_pam", "guide_strand", "oligo_bsmbi_fwd", "oligo_bsmbi_rev",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    manifest["dna_causal_cpg_clocks"] = {
        "title": "Ying 2024 EWMR Causal Epigenetic Clocks (DamAge vs. AdaptAge vs. CausAge) on GRCh38",
        "file": "dna_causal_cpg_clocks.tsv",
        "rows": len(out_rows),
        "build": "Ying2024_Biolearn_GRCh38",
        "release_date": "2024-01",
        "license": "BSD-3-Clause (biolearn) / MIT (Zhou Lab HM450 GRCh38)",
        "license_url": "https://github.com/bio-learn/biolearn/blob/master/LICENSE",
        "url": "https://github.com/bio-learn/biolearn",
        "doi": "10.1038/s43587-023-00557-0",
        "pmids": ["38243142"],
        "citation": (
            "Ying et al. (2024), Nature Aging 4:231-246 (doi:10.1038/s43587-023-00557-0; "
            "clock weights via bio-learn/biolearn, New BSD License) mapped to GRCh38 + GENCODE v36 "
            "via Zhou Lab InfiniumAnnotationV1 HM450 manifest (doi:10.1093/nar/gkw967, MIT License)."
        ),
        "sha256": sha,
        "notes": (
            f"{len(out_rows):,} unique EWMR causal human epigenetic clock CpGs "
            f"(DamAge={len(dam_coefs):,}, AdaptAge={len(adapt_coefs):,}, CausAge={len(caus_coefs):,}); "
            f"{len(halo_genes_any)} HALO aging genes directly harbored ({len(halo_genes_dam)} DamAge, "
            f"{len(halo_genes_adapt)} AdaptAge) with {guides_designed} GRCh38 sequence-verified DamAge CRISPR guides."
        ),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Emit compact client-side bundle for live browser DamAge / AdaptAge / CausAge calculator & CpG annotator
    OUT_TS.parent.mkdir(parents=True, exist_ok=True)
    ts_payload = {
        "intercepts": {
            "damage": round(dam_int, 6),
            "adapt": round(adapt_int, 6),
            "causage": round(caus_int, 6),
        },
        "probes": client_rows,
    }
    ts_text = (
        "/**\n"
        " * Ying et al. (2024 Nature Aging, doi:10.1038/s43587-023-00557-0) EWMR Causal Epigenetic Clocks\n"
        " * (DamAge, AdaptAge, CausAge) from bio-learn/biolearn (New BSD License), mapped to GRCh38.\n"
        " * Tuple schema: [probeId, damCoef, adaptCoef, causCoef, gene, haloSym, chr, pos, spacer, pam].\n"
        " */\n"
        "export type YingClockProbeTuple = [\n"
        "  string,\n"
        "  number | null,\n"
        "  number | null,\n"
        "  number | null,\n"
        "  string,\n"
        "  string,\n"
        "  string,\n"
        "  number,\n"
        "  string,\n"
        "  string,\n"
        "];\n\n"
        "export const YING_CAUSAL_CLOCKS: {\n"
        "  intercepts: { damage: number; adapt: number; causage: number };\n"
        "  probes: YingClockProbeTuple[];\n"
        f"}} = {json.dumps(ts_payload, separators=(',', ':'))};\n"
    )
    OUT_TS.write_text(ts_text, encoding="utf-8")

    print(
        f"Wrote {len(out_rows):,} GRCh38 causal clock CpGs ({dict(class_counts)}); "
        f"HALO overlap: {len(halo_genes_any)} genes ({len(halo_genes_dam)} DamAge, {len(halo_genes_adapt)} AdaptAge), "
        f"{guides_designed} DamAge CRISPR guides designed"
    )
    print(f"Wrote client clock bundle {OUT_TS} ({OUT_TS.stat().st_size:,} bytes)")
    print(f"Pinned dna_causal_cpg_clocks in manifest.json (sha256={sha[:12]})")


if __name__ == "__main__":
    main()
