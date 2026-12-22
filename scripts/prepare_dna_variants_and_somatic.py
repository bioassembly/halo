"""Build pinned open-license GRCh38 exon loci, variant/CpG sites, and pan-tissue somatic clone maps for HALO.

Generates three deterministic, SHA-256-pinnable TSVs under data/sources/:

1. data/sources/gene_exon_loci.tsv
   - NCBI RefSeq GRCh38 canonical transcript exons, TSS, and CDS bounds via MyGene.info v3
     (Public Domain RefSeq / CC0 metadata) for all 1,060 HALO genes, paired with complete
     per-gene NCBI ClinVar GRCh38 (>=1-star Pathogenic / Likely pathogenic) chemical
     editability counts (ABE-compatible, CBE-compatible, prime/short-indel, structural/large).

2. data/sources/dna_variants_and_cpgs.tsv
   - Exact GRCh38 nucleotide-level markers for HALO's interactive Gene-Locus Track:
     * NCBI ClinVar (Public Domain): curated/top-review GRCh38 Pathogenic/Likely pathogenic
       variants per HALO gene with strictly factual base/prime edit chemistry tags.
     * HAGR LongevityMap build 3 (CC BY 3.0) + NCBI dbSNP GRCh38 via MyVariant.info v1
       (Public Domain): significant human longevity variants with exact GRCh38 coordinates
       and SnpEff consequences.
     * Bernabeu et al. (2023, Genome Medicine, CC BY 4.0) & Horvath (2013, Genome Biology,
       CC BY 2.0) lifted via official UCSC hg19ToHg38 / hg18ToHg38 chains (Public Domain):
       all mortality CpGs, Horvath clock CpGs, cAge clock CpGs, and top linear aging CpGs
       with exact TSS/exon region classification for epigenetic-editing targeting.

3. data/sources/pan_tissue_somatic_clones.tsv
   - Six normal aging human tissues strictly verified CC BY 4.0 via Crossref + Europe PMC:
     * Blood (Kar et al. 2022 Nature Genetics UKB CHIP + Lawson et al. 2025 Nature dNdScv)
     * Oral epithelium (Lawson et al. 2025 Nature, doi:10.1038/s41586-025-09584-w)
     * Esophagus (Abby et al. 2023 Nature Genetics, doi:10.1038/s41588-022-01280-z)
     * Stomach lining (Coorens et al. 2025 Nature, doi:10.1038/s41586-025-08708-6)
     * Bladder urothelium (Calvet et al. 2025 Nature, doi:10.1038/s41586-025-09521-x)
     * Male germline / sperm (Neville et al. 2025 Nature, doi:10.1038/s41586-025-09448-3)
"""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "data" / "sources"

OUT_EXONS = SOURCES / "gene_exon_loci.tsv"
OUT_SITES = SOURCES / "dna_variants_and_cpgs.tsv"
OUT_SOMATIC = SOURCES / "pan_tissue_somatic_clones.tsv"

CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
HG19_CHAIN_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
HG18_CHAIN_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz"
BERNABEU_URL = (
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-023-01161-y/"
    "MediaObjects/13073_2023_1161_MOESM4_ESM.xlsx"
)
HORVATH_URL = (
    "https://static-content.springer.com/esm/art%3A10.1186%2Fgb-2013-14-10-r115/"
    "MediaObjects/13059_2013_3156_MOESM3_ESM.csv"
)
LAWSON_MOESM5_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09584-w/"
    "MediaObjects/41586_2025_9584_MOESM5_ESM.xlsx"
)
ABBY_MOESM4_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01280-z/"
    "MediaObjects/41588_2022_1280_MOESM4_ESM.xlsx"
)
CALVET_MOESM4_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09521-x/"
    "MediaObjects/41586_2025_9521_MOESM4_ESM.xlsx"
)
NEVILLE_MOESM3_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09448-3/"
    "MediaObjects/41586_2025_9448_MOESM3_ESM.xlsx"
)

XNS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
NS = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
UA = "HALO-prepare/1.6 (https://github.com/bioassembly/halo)"

REVIEW_STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
}

PROGEROID_KEYWORDS = (
    "progeria",
    "progeroid",
    "hutchinson",
    "werner",
    "bloom",
    "cockayne",
    "xeroderma",
    "ataxia-telangiectasia",
    "fanconi",
    "dyskeratosis",
    "rothmund",
    "nijmegen",
    "li-fraumeni",
    "alzheimer",
    "cardiovascular",
)


def _fetch_bytes(cache_path: Path, url: str) -> bytes:
    if cache_path.is_file() and cache_path.stat().st_size > 1000:
        return cache_path.read_bytes()
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    data = urllib.request.urlopen(req, timeout=90).read()
    cache_path.write_bytes(data)
    return data


def _http_json(url: str, payload: dict | list | None = None, retries: int = 4):
    headers = {"Accept": "application/json", "User-Agent": UA}
    data = None
    method = "GET"
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json"
        method = "POST"
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers, method=method)
            with urllib.request.urlopen(req, timeout=60) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            if exc.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise
        except Exception:
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise
    return {}


def _read_xlsx_sheet(xlsx_path: Path, sheet_name: str) -> list[list[str]]:
    with zipfile.ZipFile(xlsx_path) as zf:
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        r2t = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        sst: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sst = [
                "".join(t.text or "" for t in si.iter(f"{XNS}t"))
                for si in ET.fromstring(zf.read("xl/sharedStrings.xml")).findall("x:si", NS)
            ]
        for sh in wb.findall(".//x:sheet", NS):
            if sh.attrib["name"] != sheet_name:
                continue
            rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            tgt = "xl/" + r2t[rid].lstrip("/")
            if tgt.startswith("xl/xl/"):
                tgt = tgt[3:]
            rows: list[list[str]] = []
            with zf.open(tgt) as sf:
                for _, elem in ET.iterparse(sf, events=("end",)):
                    if elem.tag == f"{XNS}row":
                        vals: list[str] = []
                        for c in elem:
                            t = c.attrib.get("t")
                            v = c.find(f"{XNS}v")
                            if v is None:
                                is_el = c.find(f"{XNS}is")
                                vals.append("".join(x.text or "" for x in is_el.iter()) if is_el is not None else "")
                            elif t == "s":
                                vals.append(sst[int(v.text)])
                            else:
                                vals.append(v.text or "")
                        if any(vals):
                            rows.append(vals)
                        elem.clear()
            return rows
    raise KeyError(f"Sheet {sheet_name!r} not found in {xlsx_path}")


class UcscChainLiftOver:
    """Pure-stdlib UCSC over.chain.gz coordinate lifter (1-based genomic coordinates)."""

    def __init__(self, gz_bytes: bytes) -> None:
        # Map tName -> list of (tStart0, tEnd0, score, qName, qSize, qStrand, qStart0)
        blocks_by_chr: dict[str, list[tuple[int, int, int, str, int, str, int]]] = defaultdict(list)
        t_name = ""
        t_pos = 0
        q_name = ""
        q_size = 0
        q_strand = "+"
        q_pos = 0
        score = 0
        for raw_line in gzip.decompress(gz_bytes).decode("utf-8", errors="replace").splitlines():
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("chain "):
                parts = line.split()
                score = int(parts[1])
                t_name = parts[2]
                t_pos = int(parts[5])
                q_name = parts[7]
                q_size = int(parts[8])
                q_strand = parts[9]
                q_pos = int(parts[10])
            else:
                parts = line.split()
                size = int(parts[0])
                blocks_by_chr[t_name].append((t_pos, t_pos + size, score, q_name, q_size, q_strand, q_pos))
                if len(parts) == 3:
                    t_pos += size + int(parts[1])
                    q_pos += size + int(parts[2])
        self._blocks: dict[str, list[tuple[int, int, int, str, int, str, int]]] = {}
        self._starts: dict[str, list[int]] = {}
        for ch, blks in blocks_by_chr.items():
            # Sort by start, preferring higher chain score for overlaps
            blks.sort(key=lambda b: (b[0], -b[2]))
            self._blocks[ch] = blks
            self._starts[ch] = [b[0] for b in blks]

    def lift_1based(self, chrom: str, pos_1based: int) -> tuple[str, int] | None:
        ch = chrom if chrom.startswith("chr") else f"chr{chrom}"
        blks = self._blocks.get(ch)
        if not blks:
            return None
        pos0 = pos_1based - 1
        starts = self._starts[ch]
        idx = bisect_right(starts, pos0)
        best = None
        # Scan backward a small window to capture overlapping blocks with highest score
        for i in range(max(0, idx - 25), idx):
            ts, te, sc, qn, qsz, qst, qs = blks[i]
            if ts <= pos0 < te:
                if best is None or sc > best[0]:
                    offset = pos0 - ts
                    if qst == "+":
                        q0 = qs + offset
                    else:
                        q0 = qsz - (qs + offset + 1)
                    best = (sc, qn.replace("chr", ""), q0 + 1)
        if best is None:
            return None
        return best[1], best[2]


def _load_halo_arch() -> dict[str, dict]:
    by_entrez: dict[str, dict] = {}
    with (SOURCES / "gene_dna_architecture.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ent = row["entrez"].strip()
            if ent:
                by_entrez[ent] = row
    return by_entrez


def _pick_best_refseq_exon_record(
    exons_list: list[dict],
    target_chrom: str,
    target_cds_bp: int | None,
    arch_start: int,
    arch_end: int,
) -> dict | None:
    if not exons_list:
        return None
    on_chr = [e for e in exons_list if str(e.get("chr") or "") == target_chrom and e.get("position")]
    pool = on_chr or [e for e in exons_list if e.get("position") and len(str(e.get("chr") or "")) <= 2] or exons_list

    def _score(rec: dict) -> tuple:
        tx = str(rec.get("transcript") or "")
        is_nm = 0 if tx.startswith("NM_") else (1 if tx.startswith("NR_") else 2)
        ts = int(rec.get("txstart") or 0) + 1
        te = int(rec.get("txend") or 0)
        # Strictly prefer transcripts overlapping the authoritative Ensembl gene span (avoids paralogs like CBS/GTF2H2)
        overlaps_arch = 0
        readthrough_pen = 0
        if arch_start and arch_end and ts and te:
            if te < arch_start or ts > arch_end:
                overlaps_arch = 1
            else:
                over_l = max(0, arch_start - ts)
                over_r = max(0, te - arch_end)
                if over_l + over_r > 10_000:
                    readthrough_pen = 1
        cs = int(rec.get("cdsstart") or 0)
        ce = int(rec.get("cdsend") or 0)
        cds_len = 0
        if cs and ce and ce > cs:
            for a, b in rec.get("position") or []:
                ov = min(b, ce) - max(a, cs)
                if ov > 0:
                    cds_len += ov
        diff = abs(cds_len - target_cds_bp) if (target_cds_bp and cds_len) else 999999
        return (overlaps_arch, readthrough_pen, is_nm, diff, -len(rec.get("position") or []), tx)

    return min(pool, key=_score)


def _fetch_refseq_exons(arch_by_entrez: dict[str, dict], cache_dir: Path) -> dict[str, dict]:
    cache_file = cache_dir / "refseq_exons_grch38_v2.json"
    if cache_file.is_file() and cache_file.stat().st_size > 10000:
        return json.loads(cache_file.read_text(encoding="utf-8"))

    all_entrez = sorted(arch_by_entrez, key=int)
    raw_by_ent: dict[str, dict] = {}
    print(f"Fetching GRCh38 exons for {len(all_entrez)} HALO genes via MyGene.info v3 (RefSeq GRCh38)...", flush=True)
    for i in range(0, len(all_entrez), 500):
        chunk = all_entrez[i : i + 500]
        res = _http_json(
            "https://mygene.info/v3/gene",
            {"ids": chunk, "fields": "symbol,exons,genomic_pos"},
        )
        for item in res or []:
            q = str(item.get("query") or "")
            if q and not item.get("notfound"):
                raw_by_ent[q] = item

    loci: dict[str, dict] = {}
    for ent, row in arch_by_entrez.items():
        chrom = (row.get("chromosome") or "").strip()
        strand = (row.get("strand") or "+").strip()
        g_start = int(row["start_bp"]) if (row.get("start_bp") or "").isdigit() else 0
        g_end = int(row["end_bp"]) if (row.get("end_bp") or "").isdigit() else 0
        target_cds = int(row["cds_bp"]) if (row.get("cds_bp") or "").isdigit() else None
        mg = raw_by_ent.get(ent) or {}
        ex_list = mg.get("exons") or []
        if isinstance(ex_list, dict):
            ex_list = [ex_list]
        best = _pick_best_refseq_exon_record(ex_list, chrom, target_cds, g_start, g_end)
        if best and best.get("position"):
            # RefSeq exon positions in MyGene are 0-based start, 1-based end -> convert to 1-based inclusive
            exons = sorted((int(a) + 1, int(b)) for a, b in best["position"])
            tx_start = int(best.get("txstart") or exons[0][0] - 1) + 1
            tx_end = int(best.get("txend") or exons[-1][1])
            st_num = int(best.get("strand") or (1 if strand == "+" else -1))
            strand = "+" if st_num >= 0 else "-"
            tss = tx_start if strand == "+" else tx_end
            cs = int(best.get("cdsstart") or 0)
            ce = int(best.get("cdsend") or 0)
            cds_start = cs + 1 if cs and ce and ce > cs else None
            cds_end = ce if cs and ce and ce > cs else None
            tx_id = str(best.get("transcript") or row.get("canonical_transcript") or "").strip()
            chrom = str(best.get("chr") or chrom)
        else:
            exons = [(g_start, g_end)] if g_start and g_end else []
            tx_start, tx_end = g_start, g_end
            tss = tx_start if strand == "+" else tx_end
            cds_start, cds_end = None, None
            tx_id = (row.get("canonical_transcript") or "").strip()

        loci[ent] = {
            "entrez": ent,
            "gene_symbol": row["gene_symbol"].strip(),
            "transcript_id": tx_id,
            "chromosome": chrom,
            "strand": strand,
            "tx_start": tx_start,
            "tx_end": tx_end,
            "tss_bp": tss,
            "cds_start": cds_start,
            "cds_end": cds_end,
            "exons": exons,
        }

    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps(loci), encoding="utf-8")
    return loci


def _classify_clinvar_edit(ref: str, alt: str, var_type: str, span_bp: int) -> str:
    """Strictly factual molecular chemistry of reverting pathogenic Alt back to GRCh38 Ref."""
    r = (ref or "").strip().upper()
    a = (alt or "").strip().upper()
    vt = (var_type or "").strip().lower()
    if len(r) == 1 and len(a) == 1 and r in "ACGT" and a in "ACGT" and r != a:
        # Pathogenic C>T or G>A reverts via T>C / A>G (Adenine Base Editor, ABE)
        if (r == "C" and a == "T") or (r == "G" and a == "A"):
            return "abe_compatible"
        # Pathogenic T>C or A>G reverts via C>T / G>A (Cytosine Base Editor, CBE)
        if (r == "T" and a == "C") or (r == "A" and a == "G"):
            return "cbe_compatible"
        return "prime_edit_short"
    if "copy number" in vt or "structural" in vt or "complex" in vt or span_bp > 50 or max(len(r), len(a)) > 50:
        return "structural_large"
    return "prime_edit_short"


def _classify_region(pos: int, locus: dict | None, is_cpg: bool = False) -> str:
    if not locus or not pos:
        return "distal"
    tss = locus.get("tss_bp") or 0
    # For epigenetic CpGs, +-2 kb around TSS (TSS1500/TSS200/5'UTR/1stExon) is the functional promoter island
    if is_cpg and tss and abs(pos - tss) <= 2000:
        return "promoter_2kb"
    cds_s = locus.get("cds_start")
    cds_e = locus.get("cds_end")
    for es, ee in locus.get("exons") or []:
        if es <= pos <= ee:
            if cds_s and cds_e and cds_s <= pos <= cds_e:
                return "cds_exon"
            return "promoter_2kb" if (tss and abs(pos - tss) <= 2000) else "exon_or_utr"
    if tss and abs(pos - tss) <= 2000:
        return "promoter_2kb"
    ts = locus.get("tx_start") or 0
    te = locus.get("tx_end") or 0
    if ts and te and ts <= pos <= te:
        return "intron"
    return "distal"


def _parse_hgvs_short(name: str) -> str:
    m_c = re.search(r"(c\.[^\s()]+)", name)
    m_p = re.search(r"\((p\.[^)]+)\)", name)
    parts = [p for p in (m_c.group(1) if m_c else "", m_p.group(1) if m_p else "") if p]
    if parts:
        return " ".join(parts)[:64]
    return name[:64]


def _stream_clinvar_halo(
    arch_by_entrez: dict[str, dict],
    loci: dict[str, dict],
    cache_dir: Path,
) -> tuple[dict[str, dict[str, int]], list[dict]]:
    cache_file = cache_dir / "clinvar_halo_grch38.json"
    if cache_file.is_file() and cache_file.stat().st_size > 10000:
        cached = json.loads(cache_file.read_text(encoding="utf-8"))
        return cached["counts"], cached["variants"]

    halo_entrez = set(arch_by_entrez)
    counts: dict[str, dict[str, int]] = {
        e: {"total": 0, "abe": 0, "cbe": 0, "prime": 0, "structural": 0}
        for e in halo_entrez
    }
    by_gene: dict[str, list[dict]] = defaultdict(list)

    print("Streaming NCBI ClinVar variant_summary.txt.gz (GRCh38, Public Domain)...", flush=True)
    req = urllib.request.Request(CLINVAR_URL, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=300) as resp:
        with gzip.GzipFile(fileobj=resp) as gz:
            hdr_line = gz.readline().decode("utf-8", errors="replace").rstrip("\r\n")
            hdr = {col: idx for idx, col in enumerate(hdr_line.split("\t"))}
            i_asm = hdr["Assembly"]
            i_ent = hdr["GeneID"]
            i_sig = hdr["ClinicalSignificance"]
            i_rev = hdr["ReviewStatus"]
            i_chr = hdr["Chromosome"]
            i_sta = hdr["Start"]
            i_stp = hdr["Stop"]
            i_rvcf = hdr.get("ReferenceAlleleVCF", hdr["ReferenceAllele"])
            i_avcf = hdr.get("AlternateAlleleVCF", hdr["AlternateAllele"])
            i_ref = hdr["ReferenceAllele"]
            i_alt = hdr["AlternateAllele"]
            i_typ = hdr["Type"]
            i_phn = hdr["PhenotypeList"]
            i_nam = hdr["Name"]
            i_rs = hdr["RS# (dbSNP)"]
            i_vid = hdr["VariationID"]
            n_cols = len(hdr)

            for raw_line in gz:
                # Fast C-level byte prefilter: skip ~97% of rows before UTF-8 decode / split
                if b"\tGRCh38\t" not in raw_line or b"athogenic" not in raw_line:
                    continue
                cols = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("\t")
                if len(cols) < n_cols or cols[i_asm] != "GRCh38":
                    continue
                ent = cols[i_ent].strip()
                if ent not in halo_entrez:
                    continue
                sig = cols[i_sig].strip().lower()
                if "pathogenic" not in sig or "conflict" in sig or "benign" in sig or "uncertain" in sig:
                    continue
                rev = cols[i_rev].strip().lower()
                stars = REVIEW_STARS.get(rev, 0)
                if stars < 1:
                    continue
                chrom = cols[i_chr].strip()
                start_s = cols[i_sta].strip()
                stop_s = cols[i_stp].strip()
                if not start_s.isdigit():
                    continue
                pos_bp = int(start_s)
                end_bp = int(stop_s) if stop_s.isdigit() else pos_bp
                ref = cols[i_rvcf].strip()
                alt = cols[i_avcf].strip()
                if ref in ("", "na", "-"):
                    ref = cols[i_ref].strip()
                if alt in ("", "na", "-"):
                    alt = cols[i_alt].strip()
                vtype = cols[i_typ].strip()
                edit_cls = _classify_clinvar_edit(ref, alt, vtype, abs(end_bp - pos_bp))

                c = counts[ent]
                c["total"] += 1
                if edit_cls == "abe_compatible":
                    c["abe"] += 1
                elif edit_cls == "cbe_compatible":
                    c["cbe"] += 1
                elif edit_cls == "prime_edit_short":
                    c["prime"] += 1
                else:
                    c["structural"] += 1

                pheno_raw = cols[i_phn].strip()
                phenos = [
                    p.strip()
                    for p in re.split(r"[|;]", pheno_raw)
                    if p.strip() and p.strip().lower() not in ("not provided", "not specified", "see cases")
                ]
                cond = "; ".join(dict.fromkeys(phenos[:2]))[:110] or "Pathogenic variant"
                cond_low = cond.lower()
                is_progeroid_hit = any(kw in cond_low for kw in PROGEROID_KEYWORDS)
                name = cols[i_nam].strip()
                is_hgps = ent == "4000" and "c.1824C>T" in name
                rs_raw = cols[i_rs].strip()
                rsid = f"rs{rs_raw}" if rs_raw.isdigit() and rs_raw != "-1" else ""
                vcv = cols[i_vid].strip()
                if stars >= 2 or is_progeroid_hit or is_hgps or len(by_gene[ent]) < 60:
                    by_gene[ent].append({
                        "entrez": ent,
                        "gene_symbol": arch_by_entrez[ent]["gene_symbol"].strip(),
                        "record_type": "clinvar_pathogenic",
                        "variant_id": f"ClinVar:{vcv}",
                        "rsid": rsid,
                        "chromosome": chrom,
                        "pos_bp": pos_bp,
                        "end_bp": end_bp,
                        "ref_allele": ref[:16],
                        "alt_allele": alt[:16],
                        "hgvs_or_label": _parse_hgvs_short(name),
                        "edit_class": edit_cls,
                        "region_class": _classify_region(pos_bp, loci.get(ent)),
                        "evidence_tier": f"{stars}_star",
                        "detail": cond,
                        "source": "ClinVar",
                        "pmid_or_doi": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{vcv}/",
                        "_rank": (
                            0 if is_hgps else 1,
                            0 if is_progeroid_hit else 1,
                            -stars,
                            0 if edit_cls in ("abe_compatible", "cbe_compatible") else 1,
                            pos_bp,
                        ),
                    })

    selected: list[dict] = []
    for ent in sorted(by_gene, key=int):
        cands = sorted(by_gene[ent], key=lambda x: x["_rank"])
        picked: list[dict] = []
        seen_pos: set[tuple[int, str, str]] = set()
        for item in cands:
            key = (item["pos_bp"], item["ref_allele"], item["alt_allele"])
            if key in seen_pos:
                continue
            seen_pos.add(key)
            picked.append(item)
            if len(picked) >= 8:
                break
        for target_cls in ("abe_compatible", "cbe_compatible", "prime_edit_short"):
            have = sum(1 for x in picked if x["edit_class"] == target_cls)
            for item in cands:
                if len(picked) >= 12 or have >= 2:
                    break
                if item["edit_class"] != target_cls:
                    continue
                key = (item["pos_bp"], item["ref_allele"], item["alt_allele"])
                if key in seen_pos:
                    continue
                seen_pos.add(key)
                picked.append(item)
                have += 1
        for item in cands:
            if len(picked) >= 12:
                break
            key = (item["pos_bp"], item["ref_allele"], item["alt_allele"])
            if key in seen_pos:
                continue
            seen_pos.add(key)
            picked.append(item)
        for item in picked:
            item.pop("_rank", None)
        selected.extend(picked)

    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps({"counts": counts, "variants": selected}), encoding="utf-8")
    return counts, selected


def _build_longevitymap_sites(
    arch_by_entrez: dict[str, dict],
    loci: dict[str, dict],
    cache_dir: Path,
) -> list[dict]:
    sym_to_ent = {r["gene_symbol"].strip().upper(): (e, r["gene_symbol"].strip()) for e, r in arch_by_entrez.items()}
    rs_meta: dict[str, dict] = {}
    with (SOURCES / "longevitymap.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if (row.get("Association") or "").strip().lower() != "significant":
                continue
            genes = [g.strip().upper() for g in re.split(r"[,;\s]+", row.get("Gene(s)") or "") if g.strip().upper() in sym_to_ent]
            if not genes:
                continue
            rsids = re.findall(r"rs\d+", row.get("Variant(s)") or "")
            pop = (row.get("Population") or "").strip()
            pmid = (row.get("PubMed") or "").strip()
            for rs in rsids:
                rec = rs_meta.setdefault(rs, {"genes": set(), "pops": set(), "pmids": set()})
                rec["genes"].update(genes)
                if pop:
                    rec["pops"].add(pop)
                if pmid.isdigit():
                    rec["pmids"].add(pmid)

    cache_file = cache_dir / "myvariant_longevitymap_hg38.json"
    if cache_file.is_file() and cache_file.stat().st_size > 1000:
        var_map = json.loads(cache_file.read_text(encoding="utf-8"))
    else:
        var_map: dict[str, dict] = {}
        all_rs = sorted(rs_meta)
        print(f"Mapping {len(all_rs)} LongevityMap significant rsIDs to GRCh38 via MyVariant.info v1...", flush=True)
        for i in range(0, len(all_rs), 250):
            chunk = all_rs[i : i + 250]
            res = _http_json(
                "https://myvariant.info/v1/query?assembly=hg38",
                {
                    "q": chunk,
                    "scopes": "dbsnp.rsid",
                    "fields": "dbsnp.chrom,dbsnp.hg38,dbsnp.ref,dbsnp.alt,dbsnp.rsid,snpeff.ann.effect",
                },
            )
            for item in res or []:
                q = str(item.get("query") or "")
                db = item.get("dbsnp")
                if not q or not isinstance(db, dict) or not db.get("hg38"):
                    continue
                # Keep first/highest-score match per rsID
                if q not in var_map:
                    var_map[q] = item
        cache_file.write_text(json.dumps(var_map), encoding="utf-8")

    out: list[dict] = []
    for rs, meta in sorted(rs_meta.items()):
        item = var_map.get(rs)
        if not item:
            continue
        db = item.get("dbsnp") or {}
        hg38 = db.get("hg38") or {}
        if isinstance(hg38, list):
            hg38 = hg38[0] if hg38 else {}
        if not hg38.get("start"):
            continue
        chrom = str(db.get("chrom") or "").replace("chr", "")
        pos_bp = int(hg38["start"])
        end_bp = int(hg38.get("end") or pos_bp)
        ref = str(db.get("ref") or "")[:16]
        alt_raw = db.get("alt")
        alt = (",".join(alt_raw) if isinstance(alt_raw, list) else str(alt_raw or ""))[:16]
        ann = (item.get("snpeff") or {}).get("ann")
        if isinstance(ann, list) and ann:
            eff = str(ann[0].get("effect") or "variant")
        elif isinstance(ann, dict):
            eff = str(ann.get("effect") or "variant")
        else:
            eff = "variant"
        conseq = eff.split("&")[0].replace("_", " ")
        pops = ", ".join(sorted(meta["pops"])[:3])
        pmids = ";".join(sorted(meta["pmids"], key=int)[:3])
        for g_up in sorted(meta["genes"]):
            ent, sym = sym_to_ent[g_up]
            loc = loci.get(ent)
            if loc and loc.get("chromosome") and str(loc["chromosome"]) != chrom:
                continue
            out.append({
                "entrez": ent,
                "gene_symbol": sym,
                "record_type": "longevity_variant",
                "variant_id": rs,
                "rsid": rs,
                "chromosome": chrom,
                "pos_bp": pos_bp,
                "end_bp": end_bp,
                "ref_allele": ref,
                "alt_allele": alt,
                "hgvs_or_label": conseq,
                "edit_class": "human_longevity_allele",
                "region_class": _classify_region(pos_bp, loc),
                "evidence_tier": "significant",
                "detail": f"LongevityMap significant ({pops})" if pops else "LongevityMap significant",
                "source": "LongevityMap",
                "pmid_or_doi": f"PMID:{pmids}" if pmids else "10.1093/nar/gkt1155",
            })
    return out


def _build_cpg_sites(
    arch_by_entrez: dict[str, dict],
    loci: dict[str, dict],
    cache_dir: Path,
) -> list[dict]:
    sym_to_ent = {r["gene_symbol"].strip().upper(): (e, r["gene_symbol"].strip()) for e, r in arch_by_entrez.items()}
    bern_path = cache_dir / "bernabeu2023.xlsx"
    horv_path = cache_dir / "horvath2013.csv"
    hg19_chain_path = cache_dir / "hg19ToHg38.over.chain.gz"
    hg18_chain_path = cache_dir / "hg18ToHg38.over.chain.gz"
    _fetch_bytes(bern_path, BERNABEU_URL)
    _fetch_bytes(horv_path, HORVATH_URL)
    hg19_bytes = _fetch_bytes(hg19_chain_path, HG19_CHAIN_URL)
    hg18_bytes = _fetch_bytes(hg18_chain_path, HG18_CHAIN_URL)

    lift_hg19 = UcscChainLiftOver(hg19_bytes)
    lift_hg18 = UcscChainLiftOver(hg18_bytes)
    # Verify exact single-bp parity against Ensembl Assembly Map landmarks
    assert lift_hg19.lift_1based("6", 11044877) == ("6", 11044644), "hg19->hg38 ELOVL2 verification failed"
    assert lift_hg18.lift_1based("15", 72282407) == ("15", 74203013), "hg18->hg38 STRA6 verification failed"

    raw_cpgs: list[dict] = []
    with horv_path.open(encoding="latin-1") as fh:
        next(fh)
        next(fh)
        for row in csv.DictReader(fh):
            cpg = (row.get("CpGmarker") or "").strip()
            if not cpg.startswith("cg"):
                continue
            eid = (row.get("Gene_ID") or "").strip()
            sym = (row.get("Symbol") or "").strip().upper()
            matched = None
            if eid in arch_by_entrez:
                matched = (eid, arch_by_entrez[eid]["gene_symbol"].strip())
            elif sym in sym_to_ent:
                matched = sym_to_ent[sym]
            if not matched:
                continue
            chrom = (row.get("Chr") or "").strip()
            pos_s = (row.get("MapInfo") or "").strip()
            coef_s = (row.get("CoefficientTraining") or "").strip()
            if not chrom or not pos_s.isdigit():
                continue
            coef = float(coef_s)
            asm = "hg18" if str(row.get("GenomeBuild") or "").strip() == "36" else "hg19"
            raw_cpgs.append({
                "entrez": matched[0],
                "gene_symbol": matched[1],
                "cpg": cpg,
                "asm": asm,
                "chrom": chrom,
                "pos": int(pos_s),
                "direction": "hyper" if coef >= 0 else "hypo",
                "tier": "horvath_clock",
                "label": f"Horvath 353-CpG clock ({coef:+.3f})",
                "detail": f"Pan-tissue clock weight {coef:+.4f}",
                "source": "Horvath2013",
                "doi": "10.1186/gb-2013-14-10-r115",
            })

    s1 = _read_xlsx_sheet(bern_path, "S1")
    s4 = _read_xlsx_sheet(bern_path, "S4")
    s8 = _read_xlsx_sheet(bern_path, "S8")
    cage_set = {r[0].split("_")[0] for r in s8[2:] if r and r[0].startswith("cg")}

    seen_gene_cpg: set[tuple[str, str]] = {(r["entrez"], r["cpg"]) for r in raw_cpgs}
    for r in s4[2:]:
        if len(r) < 8 or not r[0].startswith("cg"):
            continue
        cpg, chrom, pos_s = r[0].strip(), r[1].strip(), r[2].strip()
        if not pos_s.replace(".", "", 1).isdigit():
            continue
        pos = int(float(pos_s))
        lhr = float(r[4])
        hr = float(r[7])
        for g in {x.strip().upper() for x in r[3].split(";") if x.strip().upper() in sym_to_ent}:
            ent, sym = sym_to_ent[g]
            if (ent, cpg) in seen_gene_cpg:
                continue
            seen_gene_cpg.add((ent, cpg))
            raw_cpgs.append({
                "entrez": ent,
                "gene_symbol": sym,
                "cpg": cpg,
                "asm": "hg19",
                "chrom": chrom,
                "pos": pos,
                "direction": "hyper" if lhr >= 0 else "hypo",
                "tier": "mortality_ewas",
                "label": f"Mortality EWAS (HR={hr:.2f})",
                "detail": f"All-cause mortality HR={hr:.2f}, logHR={lhr:+.3f} (N=18,413)",
                "source": "Bernabeu2023",
                "doi": "10.1186/s13073-023-01161-y",
            })

    lin_by_gene: dict[str, list[tuple[str, str, int, float]]] = defaultdict(list)
    for r in s1[2:]:
        if len(r) < 5 or not r[0].startswith("cg"):
            continue
        cpg, chrom, pos_s = r[0].strip(), r[1].strip(), r[2].strip()
        if not pos_s.replace(".", "", 1).isdigit():
            continue
        pos = int(float(pos_s))
        beta = float(r[4])
        for g in {x.strip().upper() for x in r[3].split(";") if x.strip().upper() in sym_to_ent}:
            lin_by_gene[g].append((cpg, chrom, pos, beta))

    for g, items in sorted(lin_by_gene.items()):
        ent, sym = sym_to_ent[g]
        items.sort(key=lambda x: -abs(x[3]))
        picked = list(items[:3]) + [x for x in items[3:] if x[0] in cage_set]
        for cpg, chrom, pos, beta in picked:
            if (ent, cpg) in seen_gene_cpg:
                continue
            seen_gene_cpg.add((ent, cpg))
            in_cage = cpg in cage_set
            raw_cpgs.append({
                "entrez": ent,
                "gene_symbol": sym,
                "cpg": cpg,
                "asm": "hg19",
                "chrom": chrom,
                "pos": pos,
                "direction": "hyper" if beta >= 0 else "hypo",
                "tier": "cage_clock" if in_cage else "linear_age_ewas",
                "label": f"{'cAge clock + age EWAS' if in_cage else 'Age EWAS'} (beta={beta:+.2f})",
                "detail": f"{'Hypermethylated' if beta >= 0 else 'Hypomethylated'} with age, beta={beta:+.2f} (N=18,413)",
                "source": "Bernabeu2023",
                "doi": "10.1186/s13073-023-01161-y",
            })

    out: list[dict] = []
    for r in raw_cpgs:
        mapped = lift_hg18.lift_1based(r["chrom"], r["pos"]) if r["asm"] == "hg18" else lift_hg19.lift_1based(r["chrom"], r["pos"])
        if not mapped:
            continue
        chrom38, pos38 = mapped
        loc = loci.get(r["entrez"])
        if loc and loc.get("chromosome") and str(loc["chromosome"]) != chrom38:
            continue
        out.append({
            "entrez": r["entrez"],
            "gene_symbol": r["gene_symbol"],
            "record_type": "aging_cpg",
            "variant_id": r["cpg"],
            "rsid": "",
            "chromosome": chrom38,
            "pos_bp": pos38,
            "end_bp": pos38 + 1,
            "ref_allele": "C",
            "alt_allele": "5mC",
            "hgvs_or_label": r["label"],
            "edit_class": "epigenetic_cpg_hyper" if r["direction"] == "hyper" else "epigenetic_cpg_hypo",
            "region_class": _classify_region(pos38, loc),
            "evidence_tier": r["tier"],
            "detail": r["detail"],
            "source": r["source"],
            "pmid_or_doi": r["doi"],
        })
    return out


def _float_safe(val: str) -> float | None:
    s = (val or "").strip()
    if not s or s.upper() in ("NA", "NAN", "INF", "-INF"):
        return None
    if s.startswith("<"):
        s = s[1:]
    try:
        return float(s)
    except ValueError:
        return None


def _build_pan_tissue_somatic(arch_by_entrez: dict[str, dict], cache_dir: Path) -> list[dict]:
    sym_to_ent = {r["gene_symbol"].strip().upper(): (e, r["gene_symbol"].strip()) for e, r in arch_by_entrez.items()}
    rows: list[dict] = []

    lawson_path = cache_dir / "lawson2025_moesm5.xlsx"
    abby_path = cache_dir / "abby2023_esophagus_moesm4.xlsx"
    calvet_path = cache_dir / "calvet2025_bladder_moesm4.xlsx"
    neville_path = cache_dir / "neville2025_sperm_moesm3.xlsx"
    _fetch_bytes(lawson_path, LAWSON_MOESM5_URL)
    _fetch_bytes(abby_path, ABBY_MOESM4_URL)
    _fetch_bytes(calvet_path, CALVET_MOESM4_URL)
    _fetch_bytes(neville_path, NEVILLE_MOESM3_URL)

    # 1. Blood: Kar 2022 UKB CHIP + Lawson 2025 dNdScv_output_blood
    chip_by_sym: dict[str, dict] = {}
    with (SOURCES / "chip_clonal_hematopoiesis.tsv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            carriers = int(r["somatic_carriers"]) if (r.get("somatic_carriers") or "").isdigit() else 0
            if carriers > 0:
                chip_by_sym[r["symbol"].strip().upper()] = {
                    "carriers": carriers,
                    "vaf": r.get("median_vaf", "").strip(),
                }
    lawson_blood_rows = _read_xlsx_sheet(lawson_path, "dNdScv_output_blood")
    lb_idx = {h: i for i, h in enumerate(lawson_blood_rows[0])}
    lawson_blood: dict[str, dict] = {}
    for r in lawson_blood_rows[1:]:
        g = (r[0] or "").strip().upper()
        if g not in sym_to_ent:
            continue
        n_mis = int(float(r[lb_idx["n_mis"]] or 0))
        n_non = int(float(r[lb_idx["n_non"]] or 0))
        n_spl = int(float(r[lb_idx["n_spl"]] or 0))
        n_ind = int(float(r[lb_idx["n_ind"]] or 0))
        tot = n_mis + n_non + n_spl + n_ind
        qpos = _float_safe(r[lb_idx["qglobalpos_cv"]])
        wmax = max(
            _float_safe(r[lb_idx["wmis_cv"]]) or 0.0,
            _float_safe(r[lb_idx["wnon_cv"]]) or 0.0,
            _float_safe(r[lb_idx["wind_cv"]]) or 0.0,
        )
        if tot > 0 and ((qpos is not None and qpos < 0.05) or g in chip_by_sym):
            lawson_blood[g] = {"tot": tot, "q": qpos, "w": wmax}

    for g in sorted(set(chip_by_sym) | set(lawson_blood)):
        if g not in sym_to_ent:
            continue
        ent, sym = sym_to_ent[g]
        ch = chip_by_sym.get(g)
        lb = lawson_blood.get(g)
        study_parts, dois, notes = [], [], []
        if ch:
            study_parts.append("Kar 2022 UKB CHIP")
            dois.append("10.1038/s41588-022-01121-z")
            notes.append(f"{ch['carriers']:,} UKB CHIP carriers" + (f" (VAF {ch['vaf']})" if ch["vaf"] else ""))
        if lb:
            study_parts.append("Lawson 2025")
            dois.append("10.1038/s41586-025-09584-w")
            notes.append(f"{lb['tot']:,} nonsyn/indel muts (max dN/dS {lb['w']:.1f})")
        pos_sel = int(bool((ch and ch["carriers"] >= 10) or (lb and lb["q"] is not None and lb["q"] < 0.05)))
        rows.append({
            "entrez": ent,
            "gene_symbol": sym,
            "tissue": "blood",
            "tissue_label": "Blood (CHIP / HSCs)",
            "study": " + ".join(study_parts),
            "doi": ";".join(dois),
            "license": "CC BY 4.0",
            "mut_count": lb["tot"] if lb else ch["carriers"],
            "donor_or_carrier_count": ch["carriers"] if ch else "",
            "dnds_omega": f"{lb['w']:.2f}" if lb else "",
            "q_value": f"{lb['q']:.3e}" if (lb and lb["q"] is not None) else "",
            "positively_selected": pos_sel,
            "notes": "; ".join(notes),
        })

    # 2. Oral epithelium: Lawson 2025 Nature
    oral_rows = _read_xlsx_sheet(lawson_path, "dNdScv_output_oral_epithelium")
    oh = {h: i for i, h in enumerate(oral_rows[0])}
    for r in oral_rows[1:]:
        g = (r[0] or "").strip().upper()
        if g not in sym_to_ent:
            continue
        qpos = _float_safe(r[oh["qglobalpos_cv"]])
        if qpos is None or qpos >= 0.05:
            continue
        ent, sym = sym_to_ent[g]
        n_mis = int(float(r[oh["n_mis"]] or 0))
        n_non = int(float(r[oh["n_non"]] or 0))
        n_spl = int(float(r[oh["n_spl"]] or 0))
        n_ind = int(float(r[oh["n_ind"]] or 0))
        tot = n_mis + n_non + n_spl + n_ind
        wmis = _float_safe(r[oh["wmis_cv"]]) or 0.0
        wnon = _float_safe(r[oh["wnon_cv"]]) or 0.0
        wind = _float_safe(r[oh["wind_cv"]]) or 0.0
        rows.append({
            "entrez": ent,
            "gene_symbol": sym,
            "tissue": "oral_epithelium",
            "tissue_label": "Oral epithelium",
            "study": "Lawson 2025",
            "doi": "10.1038/s41586-025-09584-w",
            "license": "CC BY 4.0",
            "mut_count": tot,
            "donor_or_carrier_count": "",
            "dnds_omega": f"{max(wmis, wnon, wind):.2f}",
            "q_value": f"{qpos:.3e}",
            "positively_selected": 1,
            "notes": f"{n_mis:,} mis, {n_non + n_spl:,} trunc, {n_ind:,} indel (wmis={wmis:.1f}, wnon={wnon:.1f})",
        })

    # 3. Esophagus: Abby 2023 Nature Genetics
    abby_rows = _read_xlsx_sheet(abby_path, "Sup Table 3")
    ah_idx = next(i for i, r in enumerate(abby_rows) if r and r[0] == "gene_name")
    ah = {h: i for i, h in enumerate(abby_rows[ah_idx])}
    for r in abby_rows[ah_idx + 1 :]:
        if not r:
            continue
        g = (r[0] or "").strip().upper()
        if g not in sym_to_ent:
            continue
        n_mis = int(float(r[ah["n_mis"]] or 0))
        n_non = int(float(r[ah["n_non"]] or 0))
        n_spl = int(float(r[ah["n_spl"]] or 0))
        n_ind = int(float(r[ah["n_ind"]] or 0))
        tot = n_mis + n_non + n_spl + n_ind
        qval = _float_safe(r[ah["qglobal_cv"]])
        if tot < 2 and not (qval is not None and qval < 0.05):
            continue
        ent, sym = sym_to_ent[g]
        wmax = max(
            _float_safe(r[ah["wmis_cv"]]) or 0.0,
            _float_safe(r[ah["wnon_cv"]]) or 0.0,
            _float_safe(r[ah["wind_cv"]]) or 0.0,
        )
        rows.append({
            "entrez": ent,
            "gene_symbol": sym,
            "tissue": "esophagus",
            "tissue_label": "Esophagus",
            "study": "Abby 2023",
            "doi": "10.1038/s41588-022-01280-z",
            "license": "CC BY 4.0",
            "mut_count": tot,
            "donor_or_carrier_count": 6,
            "dnds_omega": f"{wmax:.2f}" if wmax > 0 else "",
            "q_value": f"{qval:.3e}" if qval is not None else "",
            "positively_selected": int(qval is not None and qval < 0.05),
            "notes": f"{n_mis} mis, {n_non + n_spl} trunc, {n_ind} indel (6 human donors, 86 biopsies)",
        })

    # 4. Stomach lining: Coorens 2025 Nature
    with (SOURCES / "somatic_tissue_mutations.tsv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = r["gene_symbol"].strip().upper()
            if g not in sym_to_ent:
                continue
            ent, sym = sym_to_ent[g]
            muts = int(r["somatic_mut_count"])
            donors = int(r["donor_count"])
            mtypes = r.get("mutation_types", "").strip()
            rows.append({
                "entrez": ent,
                "gene_symbol": sym,
                "tissue": "stomach",
                "tissue_label": "Stomach lining",
                "study": "Coorens 2025",
                "doi": "10.1038/s41586-025-08708-6",
                "license": "CC BY 4.0",
                "mut_count": muts,
                "donor_or_carrier_count": donors,
                "dnds_omega": "",
                "q_value": "",
                "positively_selected": int(donors >= 3),
                "notes": f"{muts} muts across {donors} normal donors ({mtypes})",
            })

    # 5. Bladder urothelium: Calvet 2025 Nature
    c5 = _read_xlsx_sheet(calvet_path, "Table S5")
    c6 = _read_xlsx_sheet(calvet_path, "Table S6")
    c5_hdr = [h.strip() for h in c5[1]]
    bl_counts: dict[str, tuple[int, int]] = {}
    for col_i, col_name in enumerate(c5_hdr):
        if col_i == 0 or not col_name:
            continue
        g_norm = "TERT" if col_name.upper().startswith("TERT") else col_name.upper()
        if g_norm not in sym_to_ent:
            continue
        tot_m, n_samp = 0, 0
        for row in c5[2:]:
            if col_i < len(row):
                v = _float_safe(row[col_i])
                if v and v > 0:
                    tot_m += int(round(v))
                    n_samp += 1
        bl_counts[g_norm] = (tot_m, n_samp)

    c6_map: dict[str, dict] = {}
    for row in c6[2:]:
        if not row:
            continue
        g = (row[0] or "").strip().upper()
        if g not in sym_to_ent:
            continue
        wmis = _float_safe(row[1]) or 0.0
        pmis = _float_safe(row[2])
        wtr = _float_safe(row[3]) or 0.0
        ptr = _float_safe(row[4])
        pfml = _float_safe(row[6])
        p3d = _float_safe(row[8])
        min_p = min([p for p in (pmis, ptr, pfml, p3d) if p is not None], default=1.0)
        c6_map[g] = {"wmis": wmis, "wtr": wtr, "min_p": min_p}

    for g in sorted(set(bl_counts) | set(c6_map)):
        ent, sym = sym_to_ent[g]
        tot_m, n_samp = bl_counts.get(g, (0, 0))
        sel = c6_map.get(g)
        if tot_m == 0 and not sel:
            continue
        wmax = max(sel["wmis"], sel["wtr"]) if sel else 0.0
        pos_sel = int(bool((sel and sel["min_p"] < 1e-3 and wmax > 1.2) or (g == "TERT" and tot_m >= 50)))
        note_bits = []
        if g == "TERT":
            note_bits.append(f"TERT promoter: {tot_m:,} muts across {n_samp} bladder samples")
        else:
            if tot_m:
                note_bits.append(f"{tot_m:,} muts across {n_samp} normal bladder samples")
            if sel:
                note_bits.append(f"omega_mis={sel['wmis']:.2f}, omega_trunc={sel['wtr']:.2f}")
        rows.append({
            "entrez": ent,
            "gene_symbol": sym,
            "tissue": "bladder",
            "tissue_label": "Bladder urothelium",
            "study": "Calvet 2025",
            "doi": "10.1038/s41586-025-09521-x",
            "license": "CC BY 4.0",
            "mut_count": tot_m,
            "donor_or_carrier_count": n_samp if n_samp else "",
            "dnds_omega": f"{wmax:.2f}" if wmax > 0 else "",
            "q_value": f"{sel['min_p']:.3e}" if sel else "",
            "positively_selected": pos_sel,
            "notes": "; ".join(note_bits),
        })

    # 6. Male germline / sperm: Neville 2025 Nature
    n5 = _read_xlsx_sheet(neville_path, "SupTable5_dndsGeneSignificance")
    n6 = _read_xlsx_sheet(neville_path, "SupTable6_dndsGeneRHsignificanc")
    sperm_best: dict[str, dict] = {}
    for tag, tbl in (("exome", n5), ("restricted", n6)):
        hdr = {h: i for i, h in enumerate(tbl[1])}
        for r in tbl[2:]:
            if not r:
                continue
            g = (r[0] or "").strip().upper()
            if g not in sym_to_ent:
                continue
            q = _float_safe(r[hdr["qglobal_cv"]])
            if q is None or q >= 0.05:
                continue
            n_mis = int(float(r[hdr["n_mis"]] or 0))
            n_non = int(float(r[hdr["n_non"]] or 0))
            n_spl = int(float(r[hdr["n_spl"]] or 0))
            n_ind = int(float(r[hdr["n_ind"]] or 0))
            tot = n_mis + n_non + n_spl + n_ind
            wmax = max(
                _float_safe(r[hdr["wmis_cv"]]) or 0.0,
                _float_safe(r[hdr["wnon_cv"]]) or 0.0,
                _float_safe(r[hdr["wind_cv"]]) or 0.0,
            )
            prev = sperm_best.get(g)
            if not prev or q < prev["q"]:
                sperm_best[g] = {"tot": tot, "mis": n_mis, "trunc": n_non + n_spl, "ind": n_ind, "w": wmax, "q": q, "tag": tag}

    for g, rec in sorted(sperm_best.items()):
        ent, sym = sym_to_ent[g]
        rows.append({
            "entrez": ent,
            "gene_symbol": sym,
            "tissue": "male_germline",
            "tissue_label": "Male germline (sperm)",
            "study": "Neville 2025",
            "doi": "10.1038/s41586-025-09448-3",
            "license": "CC BY 4.0",
            "mut_count": rec["tot"],
            "donor_or_carrier_count": 75,
            "dnds_omega": f"{rec['w']:.2f}",
            "q_value": f"{rec['q']:.3e}",
            "positively_selected": 1,
            "notes": f"{rec['mis']} mis, {rec['trunc']} trunc, {rec['ind']} indel (max dN/dS {rec['w']:.1f}, {rec['tag']} test)",
        })

    rows.sort(key=lambda r: (r["gene_symbol"], r["tissue"]))
    return rows


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _within_gene_locus(
    pos_bp: int,
    end_bp: int,
    arch_row: dict | None,
    locus: dict | None,
    pad_bp: int,
    max_span_bp: int | None = None,
) -> bool:
    """Return True only when a variant/CpG genuinely sits within the gene's GRCh38 locus (+-pad_bp)."""
    if not locus or not pos_bp:
        return False
    ts = int(locus.get("tx_start") or 0)
    te = int(locus.get("tx_end") or 0)
    if arch_row:
        a_s = int(arch_row["start_bp"]) if (arch_row.get("start_bp") or "").isdigit() else ts
        a_e = int(arch_row["end_bp"]) if (arch_row.get("end_bp") or "").isdigit() else te
        gs = min(ts, a_s) if (ts and a_s) else (ts or a_s)
        ge = max(te, a_e) if (te and a_e) else (te or a_e)
    else:
        gs, ge = ts, te
    if not gs or not ge:
        return False
    if max_span_bp is not None and abs(end_bp - pos_bp) > max_span_bp:
        return False
    return (gs - pad_bp) <= pos_bp <= (ge + pad_bp)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path, default=ROOT / ".cache" / "dna_audit")
    args = parser.parse_args()

    arch = _load_halo_arch()
    print(f"Loaded {len(arch)} HALO genes from gene_dna_architecture.tsv", flush=True)

    loci = _fetch_refseq_exons(arch, args.cache_dir)
    avg_ex = sum(len(v["exons"]) for v in loci.values()) / len(loci)
    print(f"Mapped GRCh38 exons for {len(loci)} genes (avg {avg_ex:.1f} exons/gene)", flush=True)

    clinvar_counts, raw_clinvar_sites = _stream_clinvar_halo(arch, loci, args.cache_dir)
    clinvar_sites = []
    for s in raw_clinvar_sites:
        ent = s["entrez"]
        if not _within_gene_locus(int(s["pos_bp"]), int(s["end_bp"]), arch.get(ent), loci.get(ent), pad_bp=10_000, max_span_bp=250_000):
            continue
        s = dict(s)
        s["region_class"] = _classify_region(int(s["pos_bp"]), loci.get(ent))
        clinvar_sites.append(s)
    print(
        f"ClinVar GRCh38 >=1-star pathogenic totals: {sum(c['total'] for c in clinvar_counts.values()):,} variants "
        f"across {sum(1 for c in clinvar_counts.values() if c['total'] > 0)} genes; selected {len(clinvar_sites):,} locus-verified markers",
        flush=True,
    )

    raw_lm_sites = _build_longevitymap_sites(arch, loci, args.cache_dir)
    lm_sites = []
    for s in raw_lm_sites:
        ent = s["entrez"]
        if not _within_gene_locus(int(s["pos_bp"]), int(s["end_bp"]), arch.get(ent), loci.get(ent), pad_bp=50_000):
            continue
        s = dict(s)
        s["region_class"] = _classify_region(int(s["pos_bp"]), loci.get(ent))
        lm_sites.append(s)
    print(f"LongevityMap GRCh38 locus-verified markers: {len(lm_sites):,} across {len({r['entrez'] for r in lm_sites})} genes", flush=True)

    raw_cpg_sites = _build_cpg_sites(arch, loci, args.cache_dir)
    cpg_sites = []
    for s in raw_cpg_sites:
        ent = s["entrez"]
        if not _within_gene_locus(int(s["pos_bp"]), int(s["end_bp"]), arch.get(ent), loci.get(ent), pad_bp=50_000):
            continue
        s = dict(s)
        s["region_class"] = _classify_region(int(s["pos_bp"]), loci.get(ent), is_cpg=True)
        cpg_sites.append(s)
    print(f"Aging & mortality GRCh38 locus-verified CpG markers: {len(cpg_sites):,} across {len({r['entrez'] for r in cpg_sites})} genes", flush=True)

    somatic_rows = _build_pan_tissue_somatic(arch, args.cache_dir)
    print(
        f"Pan-tissue normal human somatic rows: {len(somatic_rows):,} across "
        f"{len({r['gene_symbol'] for r in somatic_rows})} genes and {len({r['tissue'] for r in somatic_rows})} tissues",
        flush=True,
    )

    exon_fields = [
        "entrez", "gene_symbol", "transcript_id", "chromosome", "strand",
        "tx_start", "tx_end", "tss_bp", "cds_start", "cds_end", "exon_count",
        "clinvar_path_total", "clinvar_abe", "clinvar_cbe", "clinvar_prime", "clinvar_structural",
        "exons",
    ]
    with OUT_EXONS.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=exon_fields, delimiter="\t")
        w.writeheader()
        for ent in sorted(loci, key=int):
            loc = loci[ent]
            cv = clinvar_counts.get(ent, {"total": 0, "abe": 0, "cbe": 0, "prime": 0, "structural": 0})
            w.writerow({
                "entrez": ent,
                "gene_symbol": loc["gene_symbol"],
                "transcript_id": loc["transcript_id"],
                "chromosome": loc["chromosome"],
                "strand": loc["strand"],
                "tx_start": loc["tx_start"],
                "tx_end": loc["tx_end"],
                "tss_bp": loc["tss_bp"],
                "cds_start": loc["cds_start"] if loc["cds_start"] is not None else "",
                "cds_end": loc["cds_end"] if loc["cds_end"] is not None else "",
                "exon_count": len(loc["exons"]),
                "clinvar_path_total": cv["total"],
                "clinvar_abe": cv["abe"],
                "clinvar_cbe": cv["cbe"],
                "clinvar_prime": cv["prime"],
                "clinvar_structural": cv["structural"],
                "exons": ";".join(f"{a}-{b}" for a, b in loc["exons"]),
            })

    all_sites = clinvar_sites + lm_sites + cpg_sites
    all_sites.sort(key=lambda r: (int(r["entrez"]), r["record_type"], int(r["pos_bp"]), r["variant_id"]))
    site_fields = [
        "entrez", "gene_symbol", "record_type", "variant_id", "rsid", "chromosome",
        "pos_bp", "end_bp", "ref_allele", "alt_allele", "hgvs_or_label", "edit_class",
        "region_class", "evidence_tier", "detail", "source", "pmid_or_doi",
    ]
    with OUT_SITES.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=site_fields, delimiter="\t")
        w.writeheader()
        w.writerows(all_sites)

    somatic_fields = [
        "entrez", "gene_symbol", "tissue", "tissue_label", "study", "doi", "license",
        "mut_count", "donor_or_carrier_count", "dnds_omega", "q_value", "positively_selected", "notes",
    ]
    with OUT_SOMATIC.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=somatic_fields, delimiter="\t")
        w.writeheader()
        w.writerows(somatic_rows)

    print("\n=== OUTPUT SHA-256 SUMMARY ===", flush=True)
    for p in (OUT_EXONS, OUT_SITES, OUT_SOMATIC):
        print(f"{p.name:34s} | {p.stat().st_size:9,d} bytes | sha256={_sha256(p)}", flush=True)


if __name__ == "__main__":
    main()
