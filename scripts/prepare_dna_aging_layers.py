"""Prepare HALO open-license DNA & genome aging TSVs across all 4 DNA pillars:
1. gene_dna_architecture.tsv (Ensembl GRCh38 + UniProtKB Swiss-Prot + Reactome 98 CC0 + ClinVar Public Domain):
   Exact human chromosome locus, canonical CDS length (bp), AAV/CRISPR delivery fit,
   DNA repair / chromatin / telomere / mtDNA crew roles, and premature-aging (progeroid) syndromes
   for all 1,060 HALO genes.
2. mtdna_genetics.tsv (Chong et al. 2022 eLife CC BY 4.0 + Gupta et al. 2023 Nature CC BY 4.0):
   Nuclear genetic control of human mitochondrial DNA copy number (UKB N=395,781 GWAS + N=147,740 ExWAS)
   and mtDNA heteroplasmy (UKB N=295,150).
3. somatic_tissue_mutations.tsv (Coorens et al. 2025 Nature CC BY 4.0):
   Somatic driver mutations accumulating in normal aging human gastric epithelium (29 HALO genes).
4. mammal_somatic_rates.tsv (Cagan et al. 2022 Nature CC BY 4.0):
   Somatic DNA mutation rates per year vs lifespan across 15+ mammalian species.
5. transient_reprogramming.tsv (Sarkar et al. 2020 Nature Communications CC BY 4.0):
   Transient non-integrative mRNA nuclear reprogramming (OSKMLN) in aged primary human fibroblasts
   and endothelial cells (128 HALO genes).
6. mammal_longevity_evolution.tsv (Kowalczyk et al. 2020 eLife CC BY 4.0):
   Pan-mammalian DNA evolutionary rate correlations across 61 species for long-lived large (3L)
   and exceptionally long-lived (ELL) mammals (146 HALO genes at p < 0.05).

Pure Python standard library; updates data/sources/manifest.json with SHA-256 and exact row counts.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import time
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES_DIR = ROOT / "data" / "sources"
MANIFEST_PATH = SOURCES_DIR / "manifest.json"
REACTOME_PATHWAYS = ROOT / "frontend" / "src" / "data" / "reactome-pathways.json"
SCRATCH_DEFAULT = Path(
    "/home/evernest/.gemini/antigravity-cli/brain/da4353b7-9bec-4ad3-bd43-e527ab3c845d/scratch"
)

CHONG_EXWAS_URL = "https://cdn.elifesciences.org/articles/70382/elife-70382-fig4-data1-v2.xlsx"
CHONG_SUPP2_URL = "https://cdn.elifesciences.org/articles/70382/elife-70382-supp2-v2.xlsx"
GUPTA_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41586-023-06426-5/MediaObjects/41586_2023_6426_MOESM3_ESM.xlsx"
)
COORENS_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41586-025-08708-6/MediaObjects/41586_2025_8708_MOESM1_ESM.xlsx"
)
CAGAN_RATES_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41586-022-04618-z/MediaObjects/41586_2022_4618_MOESM6_ESM.xlsx"
)
CAGAN_LIFE_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41586-022-04618-z/MediaObjects/41586_2022_4618_MOESM9_ESM.xlsx"
)
SARKAR_BASE = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-020-15174-3/MediaObjects/"
)
SARKAR_SD5_URL = SARKAR_BASE + "41467_2020_15174_MOESM9_ESM.xlsx"
SARKAR_SD6_URL = SARKAR_BASE + "41467_2020_15174_MOESM10_ESM.xlsx"
SARKAR_SD9_URL = SARKAR_BASE + "41467_2020_15174_MOESM13_ESM.xlsx"
SARKAR_SD10_URL = SARKAR_BASE + "41467_2020_15174_MOESM14_ESM.xlsx"
KOWALCZYK_URL = "https://cdn.elifesciences.org/articles/51089/elife-51089-supp4-v1.xlsx"

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"

# Exact Reactome 98 (CC0 1.0) pathway IDs -> plain-English DNA crew buckets
REACTOME_DNA_CREWS: dict[str, set[str]] = {
    "double_strand_break": {
        "R-HSA-5693532",  # DNA Double-Strand Break Repair
        "R-HSA-5693606",  # DNA Double Strand Break Response
        "R-HSA-5693538",  # Homology Directed Repair
        "R-HSA-5685942",  # HDR through HRR
        "R-HSA-5693567",  # HDR through HRR or SSA
    },
    "nucleotide_excision": {
        "R-HSA-5696398",  # Nucleotide Excision Repair
        "R-HSA-5696399",  # GG-NER
        "R-HSA-6781827",  # TC-NER
    },
    "base_excision": {
        "R-HSA-73884",    # Base Excision Repair
        "R-HSA-73929",    # BER AP Site Formation
        "R-HSA-5651801",  # PCNA-Dependent Long Patch BER
        "R-HSA-110362",   # POLB-Dependent Long Patch BER
        "R-HSA-73942",    # DNA Damage Reversal
    },
    "mismatch_and_crosslink": {
        "R-HSA-5358508",  # Mismatch Repair
        "R-HSA-6783310",  # Fanconi Anemia Pathway
    },
    "damage_bypass_checkpoint": {
        "R-HSA-73893",    # DNA Damage Bypass
        "R-HSA-69615",    # G1/S DNA Damage Checkpoints
        "R-HSA-69473",    # G2/M DNA damage checkpoint
        "R-HSA-69563",    # p53-Dependent G1 DNA Damage Response
    },
    "dna_repair_general": {
        "R-HSA-73894",    # DNA Repair
    },
    "telomere_maintenance": {
        "R-HSA-157579",   # Telomere Maintenance
        "R-HSA-180786",   # Extension of Telomeres
        "R-HSA-171319",   # Telomere Extension By Telomerase
        "R-HSA-171306",   # Packaging Of Telomere Ends
        "R-HSA-9670095",  # Inhibition of DNA recombination at telomere
        "R-HSA-2559586",  # DNA Damage/Telomere Stress Induced Senescence
    },
    "chromatin_remodeling": {
        "R-HSA-4839726",  # Chromatin organization
        "R-HSA-3247509",  # Chromatin modifying enzymes
        "R-HSA-9932444",  # ATP-dependent chromatin remodelers
        "R-HSA-9932451",  # SWI/SNF chromatin remodelers
        "R-HSA-9937848",  # CHD chromatin remodelers
        "R-HSA-3214847",  # HATs
        "R-HSA-3214815",  # HDACs
        "R-HSA-3214842",  # HDMs
        "R-HSA-3214841",  # PKMTs
        "R-HSA-3214858",  # RMTs
        "R-HSA-2559584",  # SAHF
    },
    "mitochondrial_biogenesis": {
        "R-HSA-1592230",  # Mitochondrial biogenesis
        "R-HSA-2151201",  # Transcriptional activation of mitochondrial biogenesis
    },
}

PROGEROID_PATTERNS: list[tuple[str, str]] = [
    ("hutchinson-gilford", "Hutchinson-Gilford progeria"),
    ("restrictive dermopathy", "Restrictive dermopathy / laminopathy"),
    ("mandibuloacral dysplasia", "Mandibuloacral dysplasia (progeroid)"),
    ("werner", "Werner syndrome"),
    ("bloom", "Bloom syndrome"),
    ("cockayne", "Cockayne syndrome"),
    ("xeroderma pigmentosum", "Xeroderma pigmentosum"),
    ("trichothiodystrophy", "Trichothiodystrophy"),
    ("ataxia-telangiectasia", "Ataxia-telangiectasia"),
    ("fanconi anemia", "Fanconi anemia"),
    ("rothmund-thomson", "Rothmund-Thomson syndrome"),
    ("dyskeratosis congenita", "Dyskeratosis congenita (telomere disorder)"),
    ("li-fraumeni", "Li-Fraumeni syndrome"),
    ("lynch syndrome", "Lynch syndrome (mismatch repair)"),
    ("progeroid", "Progeroid syndrome"),
    ("progeria", "Progeria"),
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _download_if_needed(url: str, filename: str) -> Path:
    cache_dir = SCRATCH_DEFAULT if SCRATCH_DEFAULT.exists() else ROOT / ".cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / filename
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "HALO-DNA-builder/1.5"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            dest.write_bytes(resp.read())
    return dest


def _read_xlsx_sheets(path: Path, wanted: set[str] | None = None) -> dict[str, list[list[str]]]:
    with zipfile.ZipFile(path) as zf:
        ss: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall(f"{NS}si"):
                ss.append("".join(t.text or "" for t in si.iter(f"{NS}t")))
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rmap = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        out: dict[str, list[list[str]]] = {}
        for sh in wb.iter(f"{NS}sheet"):
            name = sh.attrib["name"]
            if wanted is not None and name not in wanted:
                continue
            tgt = "xl/" + rmap[sh.attrib[f"{REL}id"]].lstrip("/")
            if tgt.startswith("xl/xl/"):
                tgt = tgt[3:]
            rows: list[list[str]] = []
            with zf.open(tgt) as f:
                for _, elem in ET.iterparse(f, events=("end",)):
                    if elem.tag == f"{NS}row":
                        row: dict[int, str] = {}
                        for c in elem.findall(f"{NS}c"):
                            ref = c.attrib.get("r", "")
                            col = "".join(ch for ch in ref if ch.isalpha())
                            idx = 0
                            for ch in col:
                                idx = idx * 26 + (ord(ch) - 64)
                            t = c.attrib.get("t")
                            v = c.find(f"{NS}v")
                            if t == "s" and v is not None and v.text is not None:
                                val = ss[int(v.text)]
                            elif t == "inlineStr":
                                val = "".join(x.text or "" for x in c.iter(f"{NS}t"))
                            elif v is not None and v.text is not None:
                                val = v.text
                            else:
                                val = ""
                            row[idx - 1] = val
                        if row:
                            mx = max(row) + 1
                            rows.append([row.get(i, "") for i in range(mx)])
                        elem.clear()
            out[name] = rows
        return out


def _load_halo_genes() -> tuple[dict[str, dict], set[str]]:
    """Return mapping symbol_upper -> {entrez, symbol, ensembl_id, protein_aa} and symbol set."""
    by_sym: dict[str, dict] = {}
    with (SOURCES_DIR / "opentargets_targets.tsv").open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sym = (row.get("symbol") or "").strip()
            if not sym:
                continue
            by_sym[sym.upper()] = {
                "entrez": (row.get("entrez") or "").strip(),
                "symbol": sym,
                "ensembl_id": (row.get("ensembl_id") or "").strip(),
                "protein_aa": None,
            }
    with (SOURCES_DIR / "structural_druggability.tsv").open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sym = (row.get("symbol") or "").strip().upper()
            if sym in by_sym:
                raw = (row.get("protein_length") or "").strip()
                if raw:
                    try:
                        by_sym[sym]["protein_aa"] = int(float(raw))
                    except ValueError:
                        pass
    return by_sym, set(by_sym.keys())


def _fetch_ensembl_grch38(genes_by_sym: dict[str, dict]) -> dict[str, dict]:
    cache_dir = SCRATCH_DEFAULT if SCRATCH_DEFAULT.exists() else ROOT / ".cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / "ensembl_grch38_halo_1060.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text(encoding="utf-8"))

    eids = sorted({g["ensembl_id"] for g in genes_by_sym.values() if g["ensembl_id"]})
    by_eid: dict[str, dict] = {}
    for start in range(0, len(eids), 200):
        batch = eids[start : start + 200]
        req = urllib.request.Request(
            "https://rest.ensembl.org/lookup/id",
            data=json.dumps({"ids": batch}).encode("utf-8"),
            headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "HALO/1.5"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            chunk = json.loads(resp.read().decode("utf-8"))
        for k, v in chunk.items():
            if isinstance(v, dict):
                by_eid[k] = v
        time.sleep(0.15)

    # Fallback symbol lookup for any gene missing Ensembl ID or lookup hit
    missing_syms = [
        g["symbol"]
        for g in genes_by_sym.values()
        if not g["ensembl_id"] or g["ensembl_id"] not in by_eid
    ]
    by_sym_fallback: dict[str, dict] = {}
    if missing_syms:
        req = urllib.request.Request(
            "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
            data=json.dumps({"symbols": missing_syms}).encode("utf-8"),
            headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "HALO/1.5"},
        )
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                chunk = json.loads(resp.read().decode("utf-8"))
            for k, v in chunk.items():
                if isinstance(v, dict):
                    by_sym_fallback[k.upper()] = v
        except Exception:
            pass

    out: dict[str, dict] = {}
    for sym_up, g in genes_by_sym.items():
        obj = by_eid.get(g["ensembl_id"]) or by_sym_fallback.get(sym_up)
        if obj:
            out[sym_up] = {
                "ensembl_id": obj.get("id") or g["ensembl_id"],
                "chromosome": str(obj.get("seq_region_name") or ""),
                "start_bp": int(obj["start"]) if obj.get("start") is not None else None,
                "end_bp": int(obj["end"]) if obj.get("end") is not None else None,
                "strand": "+" if obj.get("strand") == 1 else ("-" if obj.get("strand") == -1 else ""),
                "biotype": str(obj.get("biotype") or ""),
                "canonical_transcript": str(obj.get("canonical_transcript") or ""),
            }
    cache_file.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def build_gene_dna_architecture_tsv(genes_by_sym: dict[str, dict]) -> tuple[Path, int, str, dict]:
    ens_map = _fetch_ensembl_grch38(genes_by_sym)

    # Reactome 98 (CC0 1.0) DNA repair / chromatin / telomere / mtDNA crews by Entrez
    rp = json.loads(REACTOME_PATHWAYS.read_text(encoding="utf-8"))
    pw_to_entrez: dict[str, set[str]] = {
        pw["id"]: set(pw.get("genes", {}).keys()) for pw in rp.get("pathways", [])
    }
    entrez_crews: dict[str, set[str]] = defaultdict(set)
    for crew, pw_ids in REACTOME_DNA_CREWS.items():
        for pid in pw_ids:
            for ent in pw_to_entrez.get(pid, ()):
                entrez_crews[ent].add(crew)

    # ClinVar (Public Domain) progeroid / genome-instability syndromes
    progeroid_by_sym: dict[str, set[str]] = defaultdict(set)
    with (SOURCES_DIR / "clinvar_genes.tsv").open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sym = (row.get("symbol") or "").strip().upper()
            dname = (row.get("disease_name") or "").lower()
            for pat, label in PROGEROID_PATTERNS:
                if pat in dname:
                    progeroid_by_sym[sym].add(label)

    out_path = SOURCES_DIR / "gene_dna_architecture.tsv"
    fieldnames = [
        "entrez",
        "gene_symbol",
        "ensembl_id",
        "chromosome",
        "start_bp",
        "end_bp",
        "strand",
        "genomic_kb",
        "biotype",
        "canonical_transcript",
        "protein_aa",
        "cds_bp",
        "aav_fit",
        "dna_crews",
        "is_dna_repair",
        "is_chromatin",
        "is_telomere_crew",
        "is_mito_biogenesis",
        "progeroid_syndromes",
    ]
    repair_crew_keys = {
        "double_strand_break",
        "nucleotide_excision",
        "base_excision",
        "mismatch_and_crosslink",
        "damage_bypass_checkpoint",
        "dna_repair_general",
    }

    rows_out: list[dict] = []
    for sym_up in sorted(genes_by_sym):
        g = genes_by_sym[sym_up]
        ens = ens_map.get(sym_up) or {}
        start_bp = ens.get("start_bp")
        end_bp = ens.get("end_bp")
        genomic_kb = round((end_bp - start_bp + 1) / 1000.0, 2) if (start_bp and end_bp) else None
        biotype = ens.get("biotype") or ("protein_coding" if g["protein_aa"] else "")
        aa = g["protein_aa"]
        cds_bp = (aa * 3 + 3) if aa else None
        if cds_bp is not None:
            if cds_bp <= 3300:
                aav_fit = "single_aav"
            elif cds_bp <= 4000:
                aav_fit = "tight_single_aav"
            elif cds_bp <= 7500:
                aav_fit = "dual_aav_or_mrna"
            else:
                aav_fit = "crispr_only"
        elif biotype and biotype != "protein_coding":
            aav_fit = "ncrna_compact"
        else:
            aav_fit = "unknown"

        crews = sorted(entrez_crews.get(g["entrez"], set()))
        # Drop dna_repair_general if a more specific repair pathway is already listed
        if len([c for c in crews if c in repair_crew_keys and c != "dna_repair_general"]) > 0 and "dna_repair_general" in crews:
            crews.remove("dna_repair_general")
        is_repair = any(c in repair_crew_keys for c in entrez_crews.get(g["entrez"], set()))
        is_chrom = "chromatin_remodeling" in crews
        is_telo = "telomere_maintenance" in crews
        is_mito = "mitochondrial_biogenesis" in crews
        progs = sorted(progeroid_by_sym.get(sym_up, set()))

        rows_out.append({
            "entrez": g["entrez"],
            "gene_symbol": g["symbol"],
            "ensembl_id": ens.get("ensembl_id") or g["ensembl_id"],
            "chromosome": ens.get("chromosome") or "",
            "start_bp": str(start_bp) if start_bp is not None else "",
            "end_bp": str(end_bp) if end_bp is not None else "",
            "strand": ens.get("strand") or "",
            "genomic_kb": f"{genomic_kb:.2f}" if genomic_kb is not None else "",
            "biotype": biotype,
            "canonical_transcript": ens.get("canonical_transcript") or "",
            "protein_aa": str(aa) if aa is not None else "",
            "cds_bp": str(cds_bp) if cds_bp is not None else "",
            "aav_fit": aav_fit,
            "dna_crews": ";".join(crews),
            "is_dna_repair": "1" if is_repair else "0",
            "is_chromatin": "1" if is_chrom else "0",
            "is_telomere_crew": "1" if is_telo else "0",
            "is_mito_biogenesis": "1" if is_mito else "0",
            "progeroid_syndromes": ";".join(progs),
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "mapped_grch38": sum(1 for r in rows_out if r["chromosome"]),
        "single_aav": sum(1 for r in rows_out if r["aav_fit"] == "single_aav"),
        "tight_single_aav": sum(1 for r in rows_out if r["aav_fit"] == "tight_single_aav"),
        "dual_aav_or_mrna": sum(1 for r in rows_out if r["aav_fit"] == "dual_aav_or_mrna"),
        "crispr_only": sum(1 for r in rows_out if r["aav_fit"] == "crispr_only"),
        "dna_repair": sum(1 for r in rows_out if r["is_dna_repair"] == "1"),
        "chromatin": sum(1 for r in rows_out if r["is_chromatin"] == "1"),
        "telomere_crew": sum(1 for r in rows_out if r["is_telomere_crew"] == "1"),
        "mito_biogenesis": sum(1 for r in rows_out if r["is_mito_biogenesis"] == "1"),
        "progeroid": sum(1 for r in rows_out if r["progeroid_syndromes"]),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def build_mtdna_genetics_tsv(halo_syms: set[str]) -> tuple[Path, int, str, dict]:
    exwas_path = _download_if_needed(CHONG_EXWAS_URL, "chong_2022_mtdna_exwas.xlsx")
    supp2_path = _download_if_needed(CHONG_SUPP2_URL, "chong_2022_mtdna_supp2.xlsx")
    gupta_path = _download_if_needed(GUPTA_URL, "gupta_2023_mtdna_moesm3.xlsx")

    exwas_rows = _read_xlsx_sheets(exwas_path, {"Sheet1"})["Sheet1"]
    supp2 = _read_xlsx_sheets(supp2_path, {"S2. Table 6"})
    gupta = _read_xlsx_sheets(gupta_path, {"Table 4", "Table 7"})

    records: dict[str, dict] = {}

    def _get(sym: str) -> dict:
        rec = records.get(sym)
        if rec is None:
            rec = {
                "in_chong_gwas": False,
                "in_chong_exwas": False,
                "in_gupta_heteroplasmy": False,
                "exwas_carriers": None,
                "exwas_beta": None,
                "exwas_p": None,
                "gwas_p": None,
                "gupta_traits": set(),
            }
            records[sym] = rec
        return rec

    for r in exwas_rows[1:]:
        if len(r) < 9:
            continue
        sym = r[1].strip().upper()
        if sym not in halo_syms:
            continue
        try:
            carriers = int(float(r[2]))
            beta = float(r[4])
            pval = float(r[8])
        except ValueError:
            continue
        if pval < 0.05:
            rec = _get(sym)
            rec["in_chong_exwas"] = True
            rec["exwas_carriers"] = carriers
            rec["exwas_beta"] = beta
            rec["exwas_p"] = pval

    for r in (supp2.get("S2. Table 6") or [])[1:]:
        if len(r) < 6:
            continue
        sym = r[5].strip().upper()
        if sym not in halo_syms:
            continue
        rec = _get(sym)
        rec["in_chong_gwas"] = True
        try:
            gp = float(r[3])
            if rec["gwas_p"] is None or gp < rec["gwas_p"]:
                rec["gwas_p"] = gp
        except ValueError:
            pass

    for r in (gupta.get("Table 4") or [])[2:]:
        if len(r) < 6:
            continue
        sym = r[5].strip().upper()
        if sym in halo_syms:
            rec = _get(sym)
            rec["in_gupta_heteroplasmy"] = True
            rec["gupta_traits"].add(r[3].strip() or "mtcn_eqtl")

    for r in (gupta.get("Table 7") or [])[2:]:
        if len(r) < 8:
            continue
        sym = r[0].strip().upper()
        if sym in halo_syms:
            rec = _get(sym)
            rec["in_gupta_heteroplasmy"] = True
            rec["gupta_traits"].add(r[7].strip() or "heteroplasmy_rvas")

    out_path = SOURCES_DIR / "mtdna_genetics.tsv"
    fieldnames = [
        "gene_symbol",
        "in_chong_gwas",
        "in_chong_exwas",
        "in_gupta_heteroplasmy",
        "exwas_carriers",
        "exwas_beta",
        "exwas_p",
        "gwas_p",
        "mtdna_effect",
        "gupta_traits",
    ]
    rows_out: list[dict] = []
    for sym in sorted(records):
        rec = records[sym]
        if rec["exwas_beta"] is not None:
            eff = "lof_increases_mtdna_cn" if rec["exwas_beta"] > 0 else "lof_decreases_mtdna_cn"
        else:
            eff = "gwas_or_heteroplasmy_locus"
        rows_out.append({
            "gene_symbol": sym,
            "in_chong_gwas": "1" if rec["in_chong_gwas"] else "0",
            "in_chong_exwas": "1" if rec["in_chong_exwas"] else "0",
            "in_gupta_heteroplasmy": "1" if rec["in_gupta_heteroplasmy"] else "0",
            "exwas_carriers": str(rec["exwas_carriers"]) if rec["exwas_carriers"] is not None else "",
            "exwas_beta": f"{rec['exwas_beta']:+.4f}" if rec["exwas_beta"] is not None else "",
            "exwas_p": f"{rec['exwas_p']:.3e}" if rec["exwas_p"] is not None else "",
            "gwas_p": f"{rec['gwas_p']:.3e}" if rec["gwas_p"] is not None else "",
            "mtdna_effect": eff,
            "gupta_traits": ";".join(sorted(rec["gupta_traits"])),
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "chong_gwas": sum(1 for r in rows_out if r["in_chong_gwas"] == "1"),
        "chong_exwas": sum(1 for r in rows_out if r["in_chong_exwas"] == "1"),
        "gupta_heteroplasmy": sum(1 for r in rows_out if r["in_gupta_heteroplasmy"] == "1"),
        "lof_increases": sum(1 for r in rows_out if r["mtdna_effect"] == "lof_increases_mtdna_cn"),
        "lof_decreases": sum(1 for r in rows_out if r["mtdna_effect"] == "lof_decreases_mtdna_cn"),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def build_somatic_tissue_mutations_tsv(halo_syms: set[str]) -> tuple[Path, int, str, dict]:
    xlsx = _download_if_needed(COORENS_URL, "coorens_2025_gastric_somatic.xlsx")
    sheets = _read_xlsx_sheets(xlsx, {"Supplementary Table 6 - Drivers", "Supplementary Table 7 - Panel"})
    panel = {
        r[0].strip().upper()
        for r in (sheets.get("Supplementary Table 7 - Panel") or [])[1:]
        if r and r[0].strip().upper() in halo_syms
    }
    st6 = sheets.get("Supplementary Table 6 - Drivers") or []
    hdr = st6[0]
    g_idx = hdr.index("Gene")
    d_idx = hdr.index("Donor")
    t_idx = hdr.index("Type")

    muts: Counter[str] = Counter()
    donors: dict[str, set[str]] = defaultdict(set)
    mtypes: dict[str, Counter[str]] = defaultdict(Counter)
    for r in st6[1:]:
        if len(r) <= max(g_idx, d_idx, t_idx):
            continue
        sym = r[g_idx].strip().upper()
        if sym not in halo_syms:
            continue
        muts[sym] += 1
        donors[sym].add(r[d_idx].strip())
        mtypes[sym][r[t_idx].strip()] += 1

    out_path = SOURCES_DIR / "somatic_tissue_mutations.tsv"
    fieldnames = [
        "gene_symbol",
        "organ",
        "in_targeted_panel",
        "somatic_mut_count",
        "donor_count",
        "mutation_types",
    ]
    rows_out: list[dict] = []
    for sym in sorted(muts):
        mt = ";".join(f"{k}:{v}" for k, v in sorted(mtypes[sym].items()))
        rows_out.append({
            "gene_symbol": sym,
            "organ": "normal_gastric_epithelium",
            "in_targeted_panel": "1" if sym in panel else "0",
            "somatic_mut_count": str(muts[sym]),
            "donor_count": str(len(donors[sym])),
            "mutation_types": mt,
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "total_mutations": sum(muts.values()),
        "recurrent_multi_donor": sum(1 for s in muts if len(donors[s]) >= 2),
        "panel_halo_tested": len(panel),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def build_mammal_somatic_rates_tsv() -> tuple[Path, int, str, dict]:
    rates_xlsx = _download_if_needed(CAGAN_RATES_URL, "cagan_2022_rates_moesm6.xlsx")
    life_xlsx = _download_if_needed(CAGAN_LIFE_URL, "cagan_2022_lifespan_moesm9.xlsx")

    rates_rows = next(iter(_read_xlsx_sheets(rates_xlsx).values()))
    life_rows = next(iter(_read_xlsx_sheets(life_xlsx).values()))

    life_map: dict[str, dict] = {}
    for r in life_rows[1:]:
        if not r or not r[0].strip():
            continue
        sp = r[0].strip()
        def _f(idx: int) -> float | None:
            if idx >= len(r):
                return None
            raw = r[idx].strip()
            if not raw or raw.upper() == "NA":
                return None
            try:
                return float(raw)
            except ValueError:
                return None
        life_map[sp.lower()] = {
            "adult_mass_g": _f(1),
            "max_longevity_yr": _f(5),
            "lifespan_80_yr": _f(8),
        }

    out_path = SOURCES_DIR / "mammal_somatic_rates.tsv"
    fieldnames = [
        "species",
        "sbs_per_genome_per_year",
        "adult_mass_g",
        "max_longevity_yr",
        "lifespan_80_yr",
        "end_of_lifespan_burden",
    ]
    rows_out: list[dict] = []
    for r in rates_rows[1:]:
        if len(r) < 2 or not r[0].strip():
            continue
        sp = r[0].strip()
        try:
            rate = float(r[1])
        except ValueError:
            continue
        lm = life_map.get(sp.lower()) or {}
        l80 = lm.get("lifespan_80_yr")
        max_l = lm.get("max_longevity_yr")
        mass = lm.get("adult_mass_g")
        burden = round(rate * l80) if l80 else None
        rows_out.append({
            "species": sp,
            "sbs_per_genome_per_year": f"{rate:.2f}",
            "adult_mass_g": f"{mass:.1f}" if mass is not None else "",
            "max_longevity_yr": f"{max_l:.1f}" if max_l is not None else "",
            "lifespan_80_yr": f"{l80:.2f}" if l80 is not None else "",
            "end_of_lifespan_burden": str(burden) if burden is not None else "",
        })
    rows_out.sort(key=lambda x: float(x["sbs_per_genome_per_year"]))

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    human_r = next((float(r["sbs_per_genome_per_year"]) for r in rows_out if r["species"].lower() == "human"), None)
    mouse_r = next((float(r["sbs_per_genome_per_year"]) for r in rows_out if r["species"].lower() == "mouse"), None)
    stats = {
        "species_count": len(rows_out),
        "human_rate": human_r,
        "mouse_rate": mouse_r,
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def build_transient_reprogramming_tsv(halo_syms: set[str]) -> tuple[Path, int, str, dict]:
    sd5_p = _download_if_needed(SARKAR_SD5_URL, "sarkar_2020_sd5_fib.xlsx")
    sd6_p = _download_if_needed(SARKAR_SD6_URL, "sarkar_2020_sd6_endo.xlsx")
    sd9_p = _download_if_needed(SARKAR_SD9_URL, "sarkar_2020_sd9_fib_ov.xlsx")
    sd10_p = _download_if_needed(SARKAR_SD10_URL, "sarkar_2020_sd10_endo_ov.xlsx")

    sd5 = next(iter(_read_xlsx_sheets(sd5_p).values()))
    sd6 = next(iter(_read_xlsx_sheets(sd6_p).values()))
    sd9 = next(iter(_read_xlsx_sheets(sd9_p).values()))
    sd10 = next(iter(_read_xlsx_sheets(sd10_p).values()))

    fib_ov = {r[0].strip().upper() for r in sd9[2:] if r and r[0].strip().upper() in halo_syms}
    endo_ov = {r[0].strip().upper() for r in sd10[2:] if r and r[0].strip().upper() in halo_syms}

    records: dict[str, dict] = {}

    def _get(sym: str) -> dict:
        rec = records.get(sym)
        if rec is None:
            rec = {
                "fib_ratio": None,
                "fib_p": None,
                "fib_ov": sym in fib_ov,
                "endo_ratio": None,
                "endo_p": None,
                "endo_ov": sym in endo_ov,
            }
            records[sym] = rec
        return rec

    for rows, rk, pk in ((sd5, "fib_ratio", "fib_p"), (sd6, "endo_ratio", "endo_p")):
        for r in rows[2:]:
            if len(r) < 3:
                continue
            sym = r[0].strip().upper()
            if sym not in halo_syms:
                continue
            try:
                ratio = float(r[1])
                pval = float(r[2])
            except ValueError:
                continue
            rec = _get(sym)
            rec[rk] = ratio
            rec[pk] = pval

    out_path = SOURCES_DIR / "transient_reprogramming.tsv"
    fieldnames = [
        "gene_symbol",
        "cell_types",
        "fibroblast_ratio",
        "fibroblast_p",
        "fibroblast_rejuv_overlap",
        "endothelial_ratio",
        "endothelial_p",
        "endothelial_rejuv_overlap",
        "reprog_direction",
    ]
    rows_out: list[dict] = []
    for sym in sorted(records):
        rec = records[sym]
        has_f = rec["fib_ratio"] is not None
        has_e = rec["endo_ratio"] is not None
        ct = "both" if (has_f and has_e) else ("fibroblast" if has_f else "endothelial")
        signs = set()
        if rec["fib_ratio"] is not None:
            signs.add("up" if rec["fib_ratio"] > 1.0 else "down")
        if rec["endo_ratio"] is not None:
            signs.add("up" if rec["endo_ratio"] > 1.0 else "down")
        direction = "up" if signs == {"up"} else ("down" if signs == {"down"} else "mixed")
        rows_out.append({
            "gene_symbol": sym,
            "cell_types": ct,
            "fibroblast_ratio": f"{rec['fib_ratio']:.3f}" if rec["fib_ratio"] is not None else "",
            "fibroblast_p": f"{rec['fib_p']:.3e}" if rec["fib_p"] is not None else "",
            "fibroblast_rejuv_overlap": "1" if rec["fib_ov"] else "0",
            "endothelial_ratio": f"{rec['endo_ratio']:.3f}" if rec["endo_ratio"] is not None else "",
            "endothelial_p": f"{rec['endo_p']:.3e}" if rec["endo_p"] is not None else "",
            "endothelial_rejuv_overlap": "1" if rec["endo_ov"] else "0",
            "reprog_direction": direction,
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "fibroblast": sum(1 for r in rows_out if r["fibroblast_ratio"]),
        "endothelial": sum(1 for r in rows_out if r["endothelial_ratio"]),
        "both_celltypes": sum(1 for r in rows_out if r["cell_types"] == "both"),
        "rejuv_overlap": sum(
            1 for r in rows_out if r["fibroblast_rejuv_overlap"] == "1" or r["endothelial_rejuv_overlap"] == "1"
        ),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def build_mammal_longevity_evolution_tsv(halo_syms: set[str]) -> tuple[Path, int, str, dict]:
    xlsx = _download_if_needed(KOWALCZYK_URL, "kowalczyk_2020_supp4.xlsx")
    sheets = _read_xlsx_sheets(xlsx)

    records: dict[str, dict] = {}
    for sname, rows in sheets.items():
        is_3l = "3L" in sname
        for r in rows[1:]:
            if len(r) < 5:
                continue
            sym = r[0].strip().upper()
            if sym not in halo_syms:
                continue
            try:
                rho = float(r[1])
                pval = float(r[3])
                padj = float(r[4])
            except ValueError:
                continue
            if not (pval < 0.05):
                continue
            rec = records.setdefault(
                sym,
                {
                    "rho_3l": None,
                    "p_3l": None,
                    "padj_3l": None,
                    "dir_3l": "",
                    "rho_ell": None,
                    "p_ell": None,
                    "padj_ell": None,
                    "dir_ell": "",
                },
            )
            direction = "constrained" if rho < 0 else "accelerated"
            if is_3l:
                if rec["p_3l"] is None or pval < rec["p_3l"]:
                    rec["rho_3l"] = rho
                    rec["p_3l"] = pval
                    rec["padj_3l"] = padj
                    rec["dir_3l"] = direction
            else:
                if rec["p_ell"] is None or pval < rec["p_ell"]:
                    rec["rho_ell"] = rho
                    rec["p_ell"] = pval
                    rec["padj_ell"] = padj
                    rec["dir_ell"] = direction

    out_path = SOURCES_DIR / "mammal_longevity_evolution.tsv"
    fieldnames = [
        "gene_symbol",
        "rho_3l",
        "p_3l",
        "padj_3l",
        "dir_3l",
        "rho_ell",
        "p_ell",
        "padj_ell",
        "dir_ell",
        "evolution_class",
        "min_p",
    ]
    rows_out: list[dict] = []
    for sym in sorted(records):
        rec = records[sym]
        dirs = {d for d in (rec["dir_3l"], rec["dir_ell"]) if d}
        if rec["dir_3l"] and rec["dir_ell"]:
            eclass = "dual_longevity_signal"
        elif dirs == {"constrained"}:
            eclass = "constrained_long_lived"
        else:
            eclass = "accelerated_long_lived"
        min_p = min(p for p in (rec["p_3l"], rec["p_ell"]) if p is not None)
        rows_out.append({
            "gene_symbol": sym,
            "rho_3l": f"{rec['rho_3l']:+.4f}" if rec["rho_3l"] is not None else "",
            "p_3l": f"{rec['p_3l']:.3e}" if rec["p_3l"] is not None else "",
            "padj_3l": f"{rec['padj_3l']:.4f}" if rec["padj_3l"] is not None else "",
            "dir_3l": rec["dir_3l"],
            "rho_ell": f"{rec['rho_ell']:+.4f}" if rec["rho_ell"] is not None else "",
            "p_ell": f"{rec['p_ell']:.3e}" if rec["p_ell"] is not None else "",
            "padj_ell": f"{rec['padj_ell']:.4f}" if rec["padj_ell"] is not None else "",
            "dir_ell": rec["dir_ell"],
            "evolution_class": eclass,
            "min_p": f"{min_p:.3e}",
        })

    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    stats = {
        "total": len(rows_out),
        "constrained": sum(1 for r in rows_out if r["dir_3l"] == "constrained" or r["dir_ell"] == "constrained"),
        "accelerated": sum(1 for r in rows_out if r["dir_3l"] == "accelerated" or r["dir_ell"] == "accelerated"),
        "dual_signal": sum(1 for r in rows_out if r["evolution_class"] == "dual_longevity_signal"),
        "p_lt_001": sum(1 for r in rows_out if float(r["min_p"]) < 0.01),
    }
    return out_path, len(rows_out), _sha256(out_path), stats


def update_manifest(entries: dict[str, dict]) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    for k, v in entries.items():
        manifest[k] = v
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    today = dt.date.today().isoformat()
    genes_by_sym, halo_syms = _load_halo_genes()

    arch_p, arch_n, arch_sha, arch_st = build_gene_dna_architecture_tsv(genes_by_sym)
    mt_p, mt_n, mt_sha, mt_st = build_mtdna_genetics_tsv(halo_syms)
    som_p, som_n, som_sha, som_st = build_somatic_tissue_mutations_tsv(halo_syms)
    cag_p, cag_n, cag_sha, cag_st = build_mammal_somatic_rates_tsv()
    sar_p, sar_n, sar_sha, sar_st = build_transient_reprogramming_tsv(halo_syms)
    kow_p, kow_n, kow_sha, kow_st = build_mammal_longevity_evolution_tsv(halo_syms)

    update_manifest({
        "gene_dna_architecture": {
            "title": "Human GRCh38 gene architecture, AAV delivery fit, Reactome DNA repair crews and ClinVar progeroid syndromes",
            "publisher": "Ensembl GRCh38 / UniProtKB / Reactome 98 / NCBI ClinVar",
            "build": "Ensembl GRCh38 + Reactome 98 + ClinVar 2026",
            "release_date": today,
            "retrieved": today,
            "url": "https://rest.ensembl.org/",
            "file": "gene_dna_architecture.tsv",
            "sha256": arch_sha,
            "rows": arch_n,
            "citation": "Harrison et al. (2024), Ensembl 2024 (Nucleic Acids Research 52:D891-D899); Milacic et al. (2024), Reactome; Landrum et al. (2020), ClinVar",
            "doi": "10.1093/nar/gkad1049",
            "pmid": "37953337",
            "license": "CC BY 4.0",
            "license_url": "https://creativecommons.org/licenses/by/4.0/",
            "selection": (
                f"All {arch_n} HALO genes mapped to GRCh38 locus ({arch_st['mapped_grch38']} mapped), canonical CDS length "
                f"and AAV delivery fit ({arch_st['single_aav']} single AAV <=3.3 kb, {arch_st['tight_single_aav']} tight AAV, "
                f"{arch_st['dual_aav_or_mrna']} dual-AAV/mRNA, {arch_st['crispr_only']} CRISPR-only), Reactome 98 DNA crews "
                f"({arch_st['dna_repair']} DNA repair, {arch_st['chromatin']} chromatin remodeling, {arch_st['telomere_crew']} telomere, "
                f"{arch_st['mito_biogenesis']} mitochondrial biogenesis), and {arch_st['progeroid']} ClinVar progeroid / genome-instability syndrome genes."
            ),
        },
        "mtdna_genetics": {
            "title": "Nuclear genetic control of human mitochondrial DNA copy number and heteroplasmy (UK Biobank)",
            "publisher": "eLife (Chong et al. 2022) & Nature (Gupta et al. 2023)",
            "build": "Chong 2022 (UKB N=395k/147k) + Gupta 2023 (UKB N=295k)",
            "release_date": "2023-08-16",
            "retrieved": today,
            "url": "https://doi.org/10.7554/eLife.70382",
            "archive_url": CHONG_EXWAS_URL,
            "file": "mtdna_genetics.tsv",
            "sha256": mt_sha,
            "rows": mt_n,
            "citation": "Chong et al. (2022), GWAS and ExWAS of blood mitochondrial DNA copy number identifies 71 loci and highlights a potential causal role in dementia (eLife 11:e70382); Gupta et al. (2023), Nuclear genetic control of mtDNA copy number and heteroplasmy in humans (Nature 620:839-848)",
            "doi": "10.7554/eLife.70382",
            "pmid": "35023831",
            "license": "CC BY 4.0",
            "license_url": "https://creativecommons.org/licenses/by/4.0/",
            "selection": (
                f"{mt_n} HALO aging genes with human nuclear genetic control of mitochondrial DNA: "
                f"{mt_st['chong_gwas']} Chong 2022 GWAS/DEPICT loci, {mt_st['chong_exwas']} UKB N=147,740 ExWAS genes at p < 0.05 "
                f"({mt_st['lof_increases']} LoF increases mtDNA-CN, {mt_st['lof_decreases']} LoF decreases mtDNA-CN), "
                f"and {mt_st['gupta_heteroplasmy']} Gupta 2023 UKB N=295,150 heteroplasmy/eQTL genes."
            ),
        },
        "somatic_tissue_mutations": {
            "title": "Somatic driver mutations accumulating in normal aging human gastric epithelium",
            "publisher": "Nature (Coorens et al. 2025; Wellcome Sanger Institute)",
            "build": "Nature 2025 (ST6 Drivers & ST7 Panel)",
            "release_date": "2025-03-19",
            "retrieved": today,
            "url": "https://doi.org/10.1038/s41586-025-08708-6",
            "archive_url": COORENS_URL,
            "file": "somatic_tissue_mutations.tsv",
            "sha256": som_sha,
            "rows": som_n,
            "citation": "Coorens et al. (2025), The somatic mutation landscape of normal gastric epithelium (Nature 640:418-426)",
            "doi": "10.1038/s41586-025-08708-6",
            "pmid": "40108450",
            "license": "CC BY 4.0",
            "license_url": "https://creativecommons.org/licenses/by/4.0/",
            "selection": (
                f"{som_n} HALO genes with somatic driver mutations in normal aging human stomach glands "
                f"({som_st['total_mutations']} total mutations, {som_st['recurrent_multi_donor']} recurrent across >=2 donors, "
                f"of {som_st['panel_halo_tested']} HALO genes on the targeted sequencing panel)."
            ),
        },
        "mammal_somatic_rates": {
            "title": "Somatic DNA mutation rates scaling inversely with lifespan across mammals (non-human + human comparative)",
            "publisher": "Nature (Cagan et al. 2022; Wellcome Sanger Institute)",
            "build": "Nature 2022 (ST3 Rates & ST6 Lifespan)",
            "release_date": "2022-04-13",
            "retrieved": today,
            "url": "https://doi.org/10.1038/s41586-022-04618-z",
            "archive_url": CAGAN_RATES_URL,
            "file": "mammal_somatic_rates.tsv",
            "sha256": cag_sha,
            "rows": cag_n,
            "citation": "Cagan et al. (2022), Somatic mutation rates scale with lifespan across mammals (Nature 604:517-524)",
            "doi": "10.1038/s41586-022-04618-z",
            "pmid": "35418684",
            "license": "CC BY 4.0",
            "license_url": "https://creativecommons.org/licenses/by/4.0/",
            "selection": (
                f"{cag_n} mammalian species with colonic-crypt somatic DNA mutation rates (SBS/genome/year) "
                f"and end-of-lifespan somatic mutation burden (Human {cag_st['human_rate']}/yr vs Mouse {cag_st['mouse_rate']}/yr)."
            ),
        },
        "transient_reprogramming": {
            "title": "Transient non-integrative mRNA nuclear reprogramming (OSKMLN) in aged human fibroblasts and endothelial cells",
            "publisher": "Nature Communications (Sarkar et al. 2020; Stanford University)",
            "build": "Nature Communications 2020 (SD5, SD6, SD9, SD10)",
            "release_date": "2020-03-24",
            "retrieved": today,
            "url": "https://doi.org/10.1038/s41467-020-15174-3",
            "archive_url": SARKAR_SD5_URL,
            "file": "transient_reprogramming.tsv",
            "sha256": sar_sha,
            "rows": sar_n,
            "citation": "Sarkar et al. (2020), Transient non-integrative expression of nuclear reprogramming factors promotes multifaceted amelioration of aging in human cells (Nature Communications 11:1545)",
            "doi": "10.1038/s41467-020-15174-3",
            "pmid": "32210226",
            "license": "CC BY 4.0",
            "license_url": "https://creativecommons.org/licenses/by/4.0/",
            "selection": (
                f"{sar_n} HALO genes shifted by transient mRNA reprogramming in aged primary human cells "
                f"({sar_st['fibroblast']} fibroblasts, {sar_st['endothelial']} endothelial cells, "
                f"{sar_st['both_celltypes']} in both, {sar_st['rejuv_overlap']} in Young-vs-Aged rejuvenation overlap)."
            ),
        },
        "mammal_longevity_evolution": {
            "title": "Pan-mammalian DNA evolutionary rate correlations with extended lifespan across 61 mammals (comparative non-human)",
            "publisher": "eLife (Kowalczyk et al. 2020; University of Pittsburgh)",
            "build": "eLife 2020 (RERconverge 61 mammals, Supp4)",
            "release_date": "2020-02-11",
            "retrieved": today,
            "url": "https://doi.org/10.7554/eLife.51089",
            "archive_url": KOWALCZYK_URL,
            "file": "mammal_longevity_evolution.tsv",
            "sha256": kow_sha,
            "rows": kow_n,
            "citation": "Kowalczyk et al. (2020), Pan-mammalian analysis of molecular constraints underlying extended lifespan (eLife 9:e51089)",
            "doi": "10.7554/eLife.51089",
            "pmid": "32043462",
            "license": "CC BY 4.0",
            "license_url": "https://creativecommons.org/licenses/by/4.0/",
            "selection": (
                f"{kow_n} HALO genes showing significant mammalian DNA evolutionary rate correlation (p < 0.05) "
                f"with long-lived large (3L) or exceptionally long-lived (ELL) lifespan across 61 mammals "
                f"({kow_st['constrained']} tighter purifying DNA constraint, {kow_st['accelerated']} accelerated adaptation, "
                f"{kow_st['dual_signal']} dual 3L+ELL signal, {kow_st['p_lt_001']} at p < 0.01)."
            ),
        },
    })

    for name, n, sha, st in (
        (arch_p.name, arch_n, arch_sha, arch_st),
        (mt_p.name, mt_n, mt_sha, mt_st),
        (som_p.name, som_n, som_sha, som_st),
        (cag_p.name, cag_n, cag_sha, cag_st),
        (sar_p.name, sar_n, sar_sha, sar_st),
        (kow_p.name, kow_n, kow_sha, kow_st),
    ):
        print(f"Wrote {name:32s}: rows={n:4d}, sha256={sha[:12]}, stats={st}")


if __name__ == "__main__":
    main()
