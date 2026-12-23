#!/usr/bin/env python3
"""Build pinned GRCh38 ENCODE cCRE regulatory elements and base/prime-editor guide designs.

Outputs (strictly open-licensed, deterministic, pinned in data/sources/manifest.json):
1. data/sources/dna_regulatory_ccres.tsv
   - Source: ENCODE SCREEN Registry V3 GRCh38 cCREs (Moore et al., Nature 2020; CC BY 4.0)
   - Maps promoter-like (PLS), proximal enhancer (pELS), distal enhancer (dELS),
     CTCF-only, and DNase-H3K4me3 regulatory elements within +-10 kb of each HALO gene,
     tagging direct overlaps with HALO ClinVar variants, LongevityMap alleles, and aging CpGs.
2. data/sources/dna_guide_designs.tsv
   - Source: GRCh38 human reference genome via Ensembl REST (Public Domain) crossed with
     HALO locus-verified ClinVar pathogenic variants and LongevityMap longevity alleles.
   - Computes real 20-nt protospacer guides, PAMs (SpCas9 NGG and SpCas9-NG), editing-window
     position (nt 4-8), bystander editable-base counts in window, GC%, Pol III TTTT avoidance,
     and canonical NGG Prime Editing nick-to-edit distances.
"""

from __future__ import annotations

import bisect
import csv
import hashlib
import json
import time
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"
CACHE = ROOT / ".cache"

ENCODE_V3_URL = "https://downloads.wenglab.org/V3/GRCh38-cCREs.bed"
ENSEMBL_SEQ_URL = "https://rest.ensembl.org/sequence/region/human"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def gc_pct(spacer: str) -> float:
    s = spacer.upper()
    if not s:
        return 0.0
    return round(100.0 * sum(1 for c in s if c in ("G", "C")) / len(s), 1)


def normalize_ccre_class(raw: str) -> str:
    # ENCODE V3 column 6 examples: "PLS,CTCF-bound", "pELS", "dELS,CTCF-bound", "CTCF-only,CTCF-bound", "DNase-H3K4me3"
    primary = raw.split(",")[0].strip()
    if primary in {"PLS", "pELS", "dELS", "CTCF-only", "DNase-H3K4me3"}:
        return primary
    return primary or "other"


def download_encode_bed() -> Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    dest = CACHE / "GRCh38-cCREs-V3.bed"
    if dest.exists() and dest.stat().st_size > 50_000_000:
        print(f"Using cached ENCODE V3 BED: {dest} ({dest.stat().st_size:,} bytes)")
        return dest
    print(f"Downloading {ENCODE_V3_URL} ...")
    req = urllib.request.Request(ENCODE_V3_URL, headers={"User-Agent": "HALO-aging-atlas/1.5"})
    with urllib.request.urlopen(req, timeout=120) as resp, dest.open("wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    print(f"Downloaded ENCODE V3 BED: {dest.stat().st_size:,} bytes")
    return dest


def load_loci() -> dict[str, dict]:
    loci: dict[str, dict] = {}
    with (SOURCES / "gene_exon_loci.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            raw_chr = row["chromosome"].strip()
            bed_chr = raw_chr if raw_chr.startswith("chr") else ("chrM" if raw_chr == "MT" else f"chr{raw_chr}")
            loci[row["gene_symbol"]] = {
                "gene_symbol": row["gene_symbol"],
                "entrez": row["entrez"],
                "chrom": bed_chr,
                "chromosome": raw_chr,
                "strand": row["strand"],
                "tx_start": int(row["tx_start"]),
                "tx_end": int(row["tx_end"]),
                "tss": int(row["tss_bp"]),
            }
    return loci


def load_markers() -> list[dict]:
    rows: list[dict] = []
    with (SOURCES / "dna_variants_and_cpgs.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rows.append(row)
    return rows


def build_regulatory_ccres(loci: dict[str, dict], markers: list[dict]) -> list[dict]:
    bed_path = download_encode_bed()

    # Group HALO genes by chromosome with +-10 kb regulatory padding
    pad = 10_000
    genes_by_chrom: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for sym, loc in loci.items():
        genes_by_chrom[loc["chrom"]].append((max(1, loc["tx_start"] - pad), loc["tx_end"] + pad, sym))
    for chrom in genes_by_chrom:
        genes_by_chrom[chrom].sort()

    # Build marker positions per gene for overlap tagging
    markers_by_gene: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    for m in markers:
        pos = int(m["pos_bp"])
        markers_by_gene[m["gene_symbol"]].append((pos, m["variant_id"], m["record_type"]))

    # Precompute prefix max ends per chromosome for fast interval sweep
    chrom_starts: dict[str, list[int]] = {}
    chrom_prefix_max: dict[str, list[int]] = {}
    for chrom, gl in genes_by_chrom.items():
        chrom_starts[chrom] = [g[0] for g in gl]
        pmax: list[int] = []
        cur = 0
        for _, end, _ in gl:
            if end > cur:
                cur = end
            pmax.append(cur)
        chrom_prefix_max[chrom] = pmax

    hits_by_gene: dict[str, list[dict]] = defaultdict(list)
    total_bed = 0
    with bed_path.open(encoding="utf-8") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            total_bed += 1
            chrom = parts[0]
            gl = genes_by_chrom.get(chrom)
            if not gl:
                continue
            # BED is 0-based half-open -> convert to 1-based closed
            start = int(parts[1]) + 1
            end = int(parts[2])
            acc = parts[4] if parts[4].startswith("EH38") else parts[3]
            raw_cls = parts[5]
            ccre_cls = normalize_ccre_class(raw_cls)
            ctcf_bound = "CTCF-bound" in raw_cls

            # Find candidate genes whose padded start <= end
            idx = bisect.bisect_right(chrom_starts[chrom], end)
            j = idx - 1
            while j >= 0 and chrom_prefix_max[chrom][j] >= start:
                g_start, g_end, sym = gl[j]
                if g_end >= start and g_start <= end:
                    loc = loci[sym]
                    mid = (start + end) // 2
                    rel_tss = (mid - loc["tss"]) if loc["strand"] == "+" else (loc["tss"] - mid)
                    ov_ids: list[str] = []
                    for mpos, mid_id, _mtype in markers_by_gene.get(sym, ()):
                        if start <= mpos <= end:
                            ov_ids.append(mid_id)
                    hits_by_gene[sym].append({
                        "entrez": loc["entrez"],
                        "gene_symbol": sym,
                        "accession": acc,
                        "ccre_class": ccre_cls,
                        "ctcf_bound": "1" if ctcf_bound else "0",
                        "chromosome": loc["chromosome"],
                        "start_bp": start,
                        "end_bp": end,
                        "rel_to_tss_bp": rel_tss,
                        "overlaps_marker_count": len(ov_ids),
                        "overlapping_markers": "|".join(ov_ids[:6]),
                    })
                j -= 1

    print(f"Scanned {total_bed:,} ENCODE V3 GRCh38 cCREs across {len(loci)} HALO genes.")

    # Prioritize elements per gene so every gene retains ALL PLS, ALL marker-overlapping cCREs,
    # and the most relevant proximal/distal enhancers & CTCF insulators (max 24 per gene)
    class_rank = {"PLS": 0, "pELS": 1, "dELS": 2, "CTCF-only": 3, "DNase-H3K4me3": 4}
    out_rows: list[dict] = []
    for sym in sorted(loci):
        gene_hits = hits_by_gene.get(sym, [])
        if not gene_hits:
            continue
        must_keep = [
            h for h in gene_hits
            if h["ccre_class"] == "PLS" or h["overlaps_marker_count"] > 0
        ]
        must_ids = {h["accession"] for h in must_keep}
        rest = [h for h in gene_hits if h["accession"] not in must_ids]
        rest.sort(key=lambda h: (class_rank.get(h["ccre_class"], 9), abs(h["rel_to_tss_bp"]), h["start_bp"]))
        cap = max(24, len(must_keep))
        kept = must_keep + rest[: max(0, cap - len(must_keep))]
        kept.sort(key=lambda h: (h["start_bp"], h["end_bp"]))
        out_rows.extend(kept)

    out_path = SOURCES / "dna_regulatory_ccres.tsv"
    fieldnames = [
        "entrez",
        "gene_symbol",
        "accession",
        "ccre_class",
        "ctcf_bound",
        "chromosome",
        "start_bp",
        "end_bp",
        "rel_to_tss_bp",
        "overlaps_marker_count",
        "overlapping_markers",
    ]
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    cov_genes = len({r["gene_symbol"] for r in out_rows})
    ov_ccres = sum(1 for r in out_rows if r["overlaps_marker_count"] > 0)
    pls_n = sum(1 for r in out_rows if r["ccre_class"] == "PLS")
    pels_n = sum(1 for r in out_rows if r["ccre_class"] == "pELS")
    dels_n = sum(1 for r in out_rows if r["ccre_class"] == "dELS")
    ctcf_n = sum(1 for r in out_rows if r["ccre_class"] == "CTCF-only")
    print(
        f"Wrote {len(out_rows):,} ENCODE cCREs across {cov_genes} HALO genes "
        f"(PLS={pls_n}, pELS={pels_n}, dELS={dels_n}, CTCF={ctcf_n}, marker_overlaps={ov_ccres})."
    )
    return out_rows


def fetch_grch38_windows(variants: list[dict]) -> dict[str, str]:
    CACHE.mkdir(parents=True, exist_ok=True)
    cache_path = CACHE / "grch38_variant_windows_61bp.json"
    seq_cache: dict[str, str] = {}
    if cache_path.exists():
        seq_cache = json.loads(cache_path.read_text(encoding="utf-8"))

    # Build unique genomic window keys: "1:156138583..156138643:1" (61 bp centered on pos)
    needed: list[str] = []
    seen: set[str] = set()
    for v in variants:
        chrom = v["chromosome"].removeprefix("chr")
        if chrom == "M":
            chrom = "MT"
        pos = int(v["pos_bp"])
        start = max(1, pos - 30)
        end = pos + 30
        key = f"{chrom}:{start}..{end}:1"
        if key not in seq_cache and key not in seen:
            seen.add(key)
            needed.append(key)

    print(f"GRCh38 sequence windows: {len(seq_cache)} cached, {len(needed)} to fetch from Ensembl REST.")
    batch_size = 50
    for i in range(0, len(needed), batch_size):
        batch = needed[i : i + batch_size]
        payload = json.dumps({"regions": batch}).encode("utf-8")
        for attempt in range(4):
            req = urllib.request.Request(
                ENSEMBL_SEQ_URL,
                data=payload,
                headers={
                    "Content-Type": "application/json",
                    "Accept": "application/json",
                    "User-Agent": "HALO-aging-atlas/1.5",
                },
            )
            try:
                with urllib.request.urlopen(req, timeout=45) as resp:
                    items = json.loads(resp.read().decode("utf-8"))
                for item in items:
                    q = item.get("query") or ""
                    s = (item.get("seq") or "").upper()
                    if q and len(s) == 61:
                        seq_cache[q] = s
                break
            except urllib.error.HTTPError as exc:
                retry_after = float(exc.headers.get("Retry-After", "2") or "2")
                print(f"  Batch {i // batch_size + 1} HTTP {exc.code}, sleeping {retry_after}s...")
                time.sleep(max(1.5, retry_after))
            except Exception as exc:
                print(f"  Batch {i // batch_size + 1} error {exc}, retry {attempt + 1}...")
                time.sleep(2.0 * (attempt + 1))

        if (i // batch_size + 1) % 20 == 0 or i + batch_size >= len(needed):
            cache_path.write_text(json.dumps(seq_cache), encoding="utf-8")
            print(f"  Fetched {min(i + batch_size, len(needed))}/{len(needed)} windows (cache={len(seq_cache)})")
        time.sleep(0.15)

    return seq_cache


def _scan_base_editor_guides(
    template_plus: str,
    target_idx: int,
    target_strand: str,
    editable_base: str,
) -> list[dict]:
    """Scan a 61 bp template for ABE/CBE 20-nt guides with target inside window [4..8] (or [3..9]).

    template_plus: 61 bp 5'->3' sequence on + strand (target at target_idx = 30).
    target_strand: '+' or '-' (the protospacer / non-target strand containing editable_base).
    editable_base: 'A' for ABE or 'C' for CBE.
    """
    if target_strand == "+":
        seq = template_plus
        idx = target_idx
    else:
        seq = revcomp(template_plus)
        idx = len(template_plus) - 1 - target_idx

    if seq[idx] != editable_base:
        return []

    candidates: list[dict] = []
    # 1-based position p in 20-nt protospacer: spacer starts at idx - (p - 1)
    # 3-nt PAM is immediately 3' of spacer at [spacer_start + 20 : spacer_start + 23]
    for edit_pos in range(3, 10):
        s_start = idx - (edit_pos - 1)
        s_end = s_start + 20
        p_end = s_end + 3
        if s_start < 0 or p_end > len(seq):
            continue
        spacer = seq[s_start:s_end]
        pam = seq[s_end:p_end]
        if "N" in spacer or "N" in pam:
            continue
        is_ngg = pam[1:3] == "GG"
        is_ng = pam[1] == "G"
        if not is_ng:
            continue

        # Count bystander editable bases inside canonical core window nt 4..8 (indices 3..7)
        bystander_positions = [
            pos1
            for pos1 in range(4, 9)
            if pos1 != edit_pos and spacer[pos1 - 1] == editable_base
        ]
        has_poly_t = "TTTT" in spacer
        gc = gc_pct(spacer)
        in_core = 4 <= edit_pos <= 8
        in_peak = 5 <= edit_pos <= 7

        # Lower rank tuple = better wet-lab candidate
        rank = (
            0 if is_ngg else 1,            # Canonical SpCas9 NGG strongly preferred over SpCas9-NG
            0 if in_core else 1,           # Core window nt 4-8 preferred over extended nt 3,9
            1 if has_poly_t else 0,        # Avoid U6 Pol III terminator TTTT
            len(bystander_positions),      # Zero bystanders preferred
            0 if in_peak else 1,           # Peak activity nt 5-7 preferred
            abs(gc - 55.0),                # Balanced GC%
        )
        candidates.append({
            "spacer": spacer,
            "pam": pam,
            "cas_enzyme": "SpCas9 (NGG)" if is_ngg else "SpCas9-NG (NG)",
            "pam_class": "NGG" if is_ngg else "NG",
            "guide_strand": target_strand,
            "edit_pos": edit_pos,
            "bystander_count": len(bystander_positions),
            "bystander_positions": ",".join(str(p) for p in bystander_positions),
            "gc_pct": gc,
            "poly_t": has_poly_t,
            "rank": rank,
        })

    candidates.sort(key=lambda c: c["rank"])
    return candidates


def _scan_prime_editor_guides(template_plus: str, target_idx: int) -> list[dict]:
    """Scan both strands of a 61 bp template for canonical SpCas9 NGG pegRNA nick sites.

    SpCas9 nicks 3 bp upstream of the PAM (between nt 17 and 18 of the 20-nt protospacer).
    For Prime Editing, the edit should lie 3' (downstream) of the nick on the nicked strand,
    with nick-to-edit distance 1..25 bp (smaller distance = shorter, higher-efficiency RTT).
    """
    candidates: list[dict] = []
    for strand in ("+", "-"):
        if strand == "+":
            seq = template_plus
            idx = target_idx
        else:
            seq = revcomp(template_plus)
            idx = len(template_plus) - 1 - target_idx

        for s_start in range(0, len(seq) - 23 + 1):
            s_end = s_start + 20
            pam = seq[s_end : s_end + 3]
            if pam[1:3] != "GG":
                continue
            spacer = seq[s_start:s_end]
            if "N" in spacer or "N" in pam:
                continue
            # Nick occurs after index s_start + 16 (between nt 17 [idx s_start+16] and nt 18 [idx s_start+17])
            # Distance 1 means edit is at index s_start + 17 (first base 3' of nick)
            nick_to_edit = idx - (s_start + 16)
            if not (1 <= nick_to_edit <= 25):
                continue
            has_poly_t = "TTTT" in spacer
            gc = gc_pct(spacer)
            # Optimal PE nick distance is 1..12 bp (edit disrupts PAM or seed when 1..6 bp!)
            disrupts_pam = 4 <= nick_to_edit <= 6
            rank = (
                1 if has_poly_t else 0,
                0 if disrupts_pam else 1,
                0 if nick_to_edit <= 12 else 1,
                nick_to_edit,
                abs(gc - 55.0),
            )
            candidates.append({
                "spacer": spacer,
                "pam": pam,
                "cas_enzyme": "PE (SpCas9 NGG)",
                "pam_class": "NGG",
                "guide_strand": strand,
                "nick_to_edit_bp": nick_to_edit,
                "gc_pct": gc,
                "poly_t": has_poly_t,
                "rank": rank,
            })

    candidates.sort(key=lambda c: c["rank"])
    return candidates


def build_guide_designs(markers: list[dict]) -> list[dict]:
    variants = [m for m in markers if m["record_type"] in ("clinvar_pathogenic", "longevity_variant")]
    seq_cache = fetch_grch38_windows(variants)

    out_rows: list[dict] = []
    ref_match = 0
    ref_mismatch = 0
    be_ngg = 0
    be_ng = 0
    be_zero_bystander = 0
    pe_ngg = 0

    for v in variants:
        chrom = v["chromosome"].removeprefix("chr")
        if chrom == "M":
            chrom = "MT"
        pos = int(v["pos_bp"])
        key = f"{chrom}:{max(1, pos - 30)}..{pos + 30}:1"
        ref_seq = seq_cache.get(key)
        if not ref_seq or len(ref_seq) != 61:
            continue

        ref = (v["ref_allele"] or "").upper()
        alt = (v["alt_allele"] or "").upper()
        is_snv = len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT" and ref != alt

        if is_snv:
            if ref_seq[30] == ref:
                ref_match += 1
            else:
                ref_mismatch += 1
                # Skip SNVs whose recorded ref does not match GRCh38 center nucleotide
                continue

        # Determine editing goal and template sequence
        is_clinvar = v["record_type"] == "clinvar_pathogenic"
        edit_goal = "revert_pathogenic" if is_clinvar else "install_allele"
        # For ClinVar reversion, editor binds the patient's mutant allele (alt -> ref)
        # For LongevityMap allele installation, editor binds the GRCh38 reference allele (ref -> alt)
        if is_snv:
            src_base = alt if is_clinvar else ref
            dst_base = ref if is_clinvar else alt
            template = (ref_seq[:30] + alt + ref_seq[31:]) if is_clinvar else ref_seq
        else:
            src_base = ""
            dst_base = ""
            template = ref_seq

        be_editor = ""
        be_strand = ""
        editable_base = ""
        if src_base == "A" and dst_base == "G":
            be_editor, be_strand, editable_base = "ABE", "+", "A"
        elif src_base == "T" and dst_base == "C":
            be_editor, be_strand, editable_base = "ABE", "-", "A"
        elif src_base == "C" and dst_base == "T":
            be_editor, be_strand, editable_base = "CBE", "+", "C"
        elif src_base == "G" and dst_base == "A":
            be_editor, be_strand, editable_base = "CBE", "-", "C"

        be_guides = (
            _scan_base_editor_guides(template, 30, be_strand, editable_base)
            if be_editor
            else []
        )
        pe_guides = _scan_prime_editor_guides(template, 30)

        best_be = be_guides[0] if be_guides else None
        best_pe = pe_guides[0] if pe_guides else None

        if best_be:
            if best_be["pam_class"] == "NGG":
                be_ngg += 1
            else:
                be_ng += 1
            if best_be["bystander_count"] == 0:
                be_zero_bystander += 1
            design_mode = f"{be_editor}_{best_be['pam_class']}"
            spacer = best_be["spacer"]
            pam = best_be["pam"]
            cas_enzyme = best_be["cas_enzyme"]
            guide_strand = best_be["guide_strand"]
            edit_pos = str(best_be["edit_pos"])
            bystander_count = str(best_be["bystander_count"])
            bystander_pos = best_be["bystander_positions"]
            nick_dist = ""
            gc = f"{best_be['gc_pct']:.1f}"
            poly_t = "1" if best_be["poly_t"] else "0"
            n_candidates = len(be_guides)
        elif best_pe:
            pe_ngg += 1
            design_mode = "PE_NGG"
            spacer = best_pe["spacer"]
            pam = best_pe["pam"]
            cas_enzyme = best_pe["cas_enzyme"]
            guide_strand = best_pe["guide_strand"]
            edit_pos = ""
            bystander_count = "0"
            bystander_pos = ""
            nick_dist = str(best_pe["nick_to_edit_bp"])
            gc = f"{best_pe['gc_pct']:.1f}"
            poly_t = "1" if best_pe["poly_t"] else "0"
            n_candidates = len(pe_guides)
        else:
            design_mode = "no_canonical_pam"
            spacer = ""
            pam = ""
            cas_enzyme = ""
            guide_strand = ""
            edit_pos = ""
            bystander_count = ""
            bystander_pos = ""
            nick_dist = ""
            gc = ""
            poly_t = "0"
            n_candidates = 0

        # Keep a compact 31 bp local GRCh38 context centered on pos (15 bp left + base + 15 bp right)
        context_31bp = template[15:46]

        out_rows.append({
            "entrez": v["entrez"],
            "gene_symbol": v["gene_symbol"],
            "variant_id": v["variant_id"],
            "record_type": v["record_type"],
            "chromosome": v["chromosome"],
            "pos_bp": str(pos),
            "ref_allele": ref,
            "alt_allele": alt,
            "edit_goal": edit_goal,
            "design_mode": design_mode,
            "cas_enzyme": cas_enzyme,
            "guide_strand": guide_strand,
            "spacer_20nt": spacer,
            "pam": pam,
            "edit_window_pos": edit_pos,
            "bystander_count": bystander_count,
            "bystander_positions": bystander_pos,
            "pe_nick_distance_bp": nick_dist,
            "gc_pct": gc,
            "has_poly_t": poly_t,
            "candidate_guides": str(n_candidates),
            "context_31bp": context_31bp,
        })

    out_path = SOURCES / "dna_guide_designs.tsv"
    fieldnames = [
        "entrez",
        "gene_symbol",
        "variant_id",
        "record_type",
        "chromosome",
        "pos_bp",
        "ref_allele",
        "alt_allele",
        "edit_goal",
        "design_mode",
        "cas_enzyme",
        "guide_strand",
        "spacer_20nt",
        "pam",
        "edit_window_pos",
        "bystander_count",
        "bystander_positions",
        "pe_nick_distance_bp",
        "gc_pct",
        "has_poly_t",
        "candidate_guides",
        "context_31bp",
    ]
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    print(
        f"Wrote {len(out_rows):,} GRCh38 guide designs "
        f"(ref_match={ref_match}, ref_mismatch={ref_mismatch}; "
        f"BE_NGG={be_ngg}, BE_NG={be_ng}, BE_0_bystander={be_zero_bystander}, PE_NGG={pe_ngg})."
    )
    # Spot-check LMNA progeria ClinVar:14500 (c.1824C>T)
    for r in out_rows:
        if r["variant_id"] == "ClinVar:14500":
            print("Spot-check LMNA progeria ClinVar:14500:", r)
    return out_rows


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    loci = load_loci()
    markers = load_markers()
    build_regulatory_ccres(loci, markers)
    build_guide_designs(markers)
    for name in ("dna_regulatory_ccres.tsv", "dna_guide_designs.tsv"):
        p = SOURCES / name
        n = sum(1 for _ in p.open(encoding="utf-8")) - 1
        print(f"  {name}: rows={n:,} sha256={sha256_file(p)}")


if __name__ == "__main__":
    main()
