"""Cross-source joins across GenAge, CellAge, CellSignatures, LongevityMap, DrugAge, BioGRID, Reactome and SIGNOR."""
from __future__ import annotations

from collections import Counter, defaultdict, deque
import csv
from functools import lru_cache
import io
import json
import math
import re
import threading

from backend.app.core import persistence
from backend.app.services.exporter import study_pairs
from backend.app.services.normalizer import entity_aliases
from backend.app.services.seed_loader import ROOT, source_manifest, source_rows
from halo_aging.stress_test import stress_test_target

ATLAS_DATA = ROOT / "frontend/src/data"
SYNONYMS_FILE = ROOT / "data/seed/synonyms.json"
CROSS_SOURCE_TABLES = (
    "opposing-reaction-pairs",
    "senescence-gap-candidates",
    "switchpoint-reactions",
    "process-bridges",
    "causal-interactions",
    "chemical-modulators",
    "target-profiles",
    "feedback-loops",
    "causal-paradoxes",
    "clinical-tractability",
    "senmayo-sasp",
    "age-disease-proxies",
    "compound-hallmark-screen",
    "mouse-knockouts",
    "tissue-expression",
    "clinical-indications",
    "plasma-biomarkers",
    "clinical-trials",
    "causal-aging-genetics",
    "nia-itp-outcomes",
    "drug-moa",
    "single-cell-expression",
    "structural-druggability",
    "gendr-dietary-restriction",
    "human-aging-transcriptomics",
    "epigenetic-methylation",
    "clinical-drugs",
    "ukb-pqtl-proteomics",
    "perturbseq-crispri",
    "tissue-aging-degs",
    "lincs-l1000-drugs",
    "drug-pharmacovigilance",
    "metamex-exercise",
    "mptr-reprogramming",
    "senepy-single-cell",
    "drug-bbb-permeability",
    "sc-immune-clocks",
    "nonlinear-aging-waves",
    "centenarian-proteome",
    "chip-clonal-hematopoiesis",
    "drug-senolytic-ground-truth",
    "multi-ancestry-organ-clocks",
    "telomere-genetics",
    "muscle-single-cell-aging",
    "sasp-secretome-proteomics",
    "brain-vulnerable-neurons",
    "heart-single-cell-aging",
    "adipose-single-cell-aging",
    "skin-single-cell-aging",
    "gene-dna-architecture",
    "gene-exon-loci",
    "dna-variants-and-cpgs",
    "dna-regulatory-ccres",
    "dna-guide-designs",
    "genomic-regimes",
    "dna-epigenetic-guides",
    "dna-tf-motifs",
    "dna-3d-enhancer-links",
    "dna-organ-enhancer-guides",
    "dna-causal-cpg-clocks",
    "dna-crispri-enhancers",
    "human-aging-splicing",
    "mtdna-genetics",
    "somatic-tissue-mutations",
    "pan-tissue-somatic-clones",
    "mammal-somatic-rates",
    "transient-reprogramming",
    "mammal-longevity-evolution",
)
_CACHE_LOCK = threading.Lock()
_CACHE_KEY: tuple | None = None
_CACHE_VALUE: tuple[dict, bytes] | None = None


def cached_cross_source(db) -> tuple[dict, bytes]:
    """Compute cross_source_index once per public graph state and reuse compact JSON bytes."""
    global _CACHE_KEY, _CACHE_VALUE
    key = persistence.cache_stamp()
    with _CACHE_LOCK:
        if _CACHE_KEY == key and _CACHE_VALUE is not None:
            return _CACHE_VALUE
        data = cross_source_index(*db.graph())
        raw = json.dumps(data, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
        _CACHE_KEY = key
        _CACHE_VALUE = (data, raw)
        return _CACHE_VALUE


@lru_cache(maxsize=1)
def _reactome_bundle():
    pathways = json.loads((ATLAS_DATA / "reactome-pathways.json").read_text(encoding="utf-8"))
    reactions = json.loads((ATLAS_DATA / "reactome-reactions.json").read_text(encoding="utf-8"))
    gene_events = json.loads((ATLAS_DATA / "reactome-gene-events.json").read_text(encoding="utf-8"))
    figures = json.loads((ATLAS_DATA / "reactome-figures.json").read_text(encoding="utf-8"))
    papers = json.loads((ATLAS_DATA / "cellage-papers.json").read_text(encoding="utf-8"))
    return pathways, reactions, gene_events, figures, papers


@lru_cache(maxsize=1)
def _compound_canon_map() -> dict[str, str]:
    synonyms = json.loads(SYNONYMS_FILE.read_text(encoding="utf-8"))["synonyms"]
    mapping: dict[str, str] = {}
    for entry in synonyms:
        if entry.get("type") != "Compound":
            continue
        canonical = entry["canonical"].strip().casefold()
        mapping[canonical] = canonical
        for variant in entry.get("variants", []):
            mapping[variant.strip().casefold()] = canonical
    return mapping


def _signor_polarity(effect: str) -> str:
    low = effect.strip().lower()
    if low.startswith("up-regulates"):
        return "activates"
    if low.startswith("down-regulates"):
        return "inhibits"
    return "unknown"


def _collapse_polarity(polarities: set[str]) -> str:
    signed = polarities & {"activates", "inhibits"}
    if signed == {"activates", "inhibits"}:
        return "mixed"
    if len(signed) == 1:
        return next(iter(signed))
    return "unknown"


@lru_cache(maxsize=1)
def _drugage_index() -> dict[str, dict]:
    manifest = source_manifest()
    meta = manifest.get("drugage")
    if not meta:
        return {}
    canon = _compound_canon_map()
    grouped: dict[str, list[dict]] = defaultdict(list)
    for row in source_rows(meta, ","):
        name = (row.get("compound_name") or "").strip()
        if not name:
            continue
        key = canon.get(name.casefold(), name.casefold())
        grouped[key].append(row)

    summary: dict[str, dict] = {}
    for key, rows in grouped.items():
        changes = []
        sig_pos = 0
        species: set[str] = set()
        pmids: set[str] = set()
        itp_cohorts = 0
        itp_sig_pos = 0
        itp_sig_neg = 0
        itp_male_changes: list[float] = []
        itp_female_changes: list[float] = []
        for row in rows:
            sp = (row.get("species") or "").strip()
            if sp:
                species.add(sp)
            is_itp = (row.get("ITP") or "").strip().lower() == "yes"
            pmid = (row.get("pubmed_id") or "").strip()
            if pmid.isdigit():
                pmids.add(pmid)
            raw_pct = (row.get("avg_lifespan_change_percent") or "").strip()
            pct = None
            if raw_pct:
                try:
                    pct = float(raw_pct)
                except ValueError:
                    pct = None
            if pct is not None:
                changes.append(pct)
            sig_flag = (row.get("avg_lifespan_significance") or "").strip().upper()
            if sig_flag == "S" and pct is not None and pct > 0:
                sig_pos += 1
            if is_itp:
                itp_cohorts += 1
                if sig_flag == "S" and pct is not None:
                    if pct > 0:
                        itp_sig_pos += 1
                    elif pct < 0:
                        itp_sig_neg += 1
                sex = (row.get("gender") or "").strip().lower()
                if pct is not None:
                    if sex.startswith("m"):
                        itp_male_changes.append(pct)
                    elif sex.startswith("f"):
                        itp_female_changes.append(pct)
        itp_verdict = None
        if itp_cohorts > 0:
            if itp_sig_pos > 0 and itp_sig_neg > 0:
                itp_verdict = "sex_dimorphic"
            elif itp_sig_pos > 0:
                itp_verdict = "positive"
            elif itp_sig_neg > 0:
                itp_verdict = "decreased"
            else:
                itp_verdict = "non_significant"
        summary[key] = {
            "name": rows[0]["compound_name"].strip(),
            "assays": len(rows),
            "significant_increases": sig_pos,
            "max_avg_change_percent": round(max(changes), 1) if changes else None,
            "species": sorted(species),
            "itp": itp_cohorts > 0,
            "itp_cohorts": itp_cohorts,
            "itp_sig_increases": itp_sig_pos,
            "itp_sig_decreases": itp_sig_neg,
            "itp_male_best_pct": round(max(itp_male_changes), 1) if itp_male_changes else None,
            "itp_female_best_pct": round(max(itp_female_changes), 1) if itp_female_changes else None,
            "itp_verdict": itp_verdict,
            "pmids": sorted(pmids, key=int)[:5],
        }
    return summary


@lru_cache(maxsize=1)
def _nia_itp_outcomes() -> list[dict]:
    """Summarize all 54 multi-site NIA ITP UM-HET3 mouse cohorts flagged inside DrugAge 5 (CC BY 3.0)."""
    manifest = source_manifest()
    meta = manifest.get("drugage")
    if not meta:
        return []
    grouped: dict[str, list[dict]] = defaultdict(list)
    for row in source_rows(meta, ","):
        if (row.get("ITP") or "").strip().lower() != "yes":
            continue
        name = (row.get("compound_name") or "").strip()
        if name:
            grouped[name].append(row)

    order = {"positive": 0, "sex_dimorphic": 1, "non_significant": 2, "decreased": 3}
    out: list[dict] = []
    for name, rows in grouped.items():
        sig_pos = 0
        sig_neg = 0
        male_pcts: list[float] = []
        female_pcts: list[float] = []
        all_pcts: list[float] = []
        pmids: set[str] = set()
        for row in rows:
            pmid = (row.get("pubmed_id") or "").strip()
            if pmid.isdigit():
                pmids.add(pmid)
            raw_pct = (row.get("avg_lifespan_change_percent") or "").strip()
            pct = None
            if raw_pct:
                try:
                    pct = float(raw_pct)
                except ValueError:
                    pct = None
            if pct is not None:
                all_pcts.append(pct)
                sex = (row.get("gender") or "").strip().lower()
                if sex.startswith("m"):
                    male_pcts.append(pct)
                elif sex.startswith("f"):
                    female_pcts.append(pct)
            if (row.get("avg_lifespan_significance") or "").strip().upper() == "S" and pct is not None:
                if pct > 0:
                    sig_pos += 1
                elif pct < 0:
                    sig_neg += 1
        if sig_pos > 0 and sig_neg > 0:
            verdict = "sex_dimorphic"
        elif sig_pos > 0:
            verdict = "positive"
        elif sig_neg > 0:
            verdict = "decreased"
        else:
            verdict = "non_significant"
        out.append({
            "compound": name,
            "verdict": verdict,
            "cohorts": len(rows),
            "sig_increases": sig_pos,
            "sig_decreases": sig_neg,
            "male_best_pct": round(max(male_pcts), 1) if male_pcts else None,
            "female_best_pct": round(max(female_pcts), 1) if female_pcts else None,
            "max_pct": round(max(all_pcts), 1) if all_pcts else None,
            "pmids": sorted(pmids, key=int),
        })
    out.sort(key=lambda r: (order.get(r["verdict"], 9), -(r["max_pct"] if r["max_pct"] is not None else -999), r["compound"]))
    return out


@lru_cache(maxsize=1)
def _longevitymap_by_symbol() -> dict[str, dict]:
    manifest = source_manifest()
    meta = manifest.get("longevitymap")
    if not meta:
        return {}
    grouped: dict[str, list[dict]] = defaultdict(list)
    for row in source_rows(meta, ","):
        raw_genes = (row.get("Gene(s)") or "").strip()
        if not raw_genes:
            continue
        for token in raw_genes.split(","):
            sym = token.strip().upper()
            if sym:
                grouped[sym].append(row)

    out: dict[str, dict] = {}
    for sym, rows in grouped.items():
        sig = 0
        non_sig = 0
        pops: set[str] = set()
        pmids: set[str] = set()
        for r in rows:
            assoc = (r.get("Association") or "").strip().lower()
            if assoc == "significant":
                sig += 1
            elif assoc == "non-significant":
                non_sig += 1
            pop = (r.get("Population") or "").strip()
            if pop:
                pops.add(pop)
            pmid = (r.get("PubMed") or "").strip()
            if pmid.isdigit():
                pmids.add(pmid)
        out[sym] = {
            "studies": len(rows),
            "significant": sig,
            "non_significant": non_sig,
            "populations": sorted(pops)[:6],
            "pmids": sorted(pmids, key=int)[:5],
        }
    return out


@lru_cache(maxsize=1)
def _cellage_signatures_by_entrez() -> dict[str, dict]:
    manifest = source_manifest()
    meta = manifest.get("cellage_signatures")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, ";"):
        entrez = (row.get("entrez_id") or "").strip()
        if not entrez:
            continue
        over = int((row.get("ovevrexp") or "0").strip() or 0)
        under = int((row.get("underexp") or "0").strip() or 0)
        direction = "overexpressed" if over >= under else "underexpressed"
        try:
            pval = float((row.get("p_value") or "1").strip())
        except ValueError:
            pval = 1.0
        out[entrez] = {
            "direction": direction,
            "overexpressed": over,
            "underexpressed": under,
            "p_value": pval,
        }
    return out


@lru_cache(maxsize=1)
def _clinvar_by_entrez() -> dict[str, list[dict]]:
    manifest = source_manifest()
    meta = manifest.get("clinvar")
    if not meta:
        return {}
    grouped: dict[str, list[dict]] = defaultdict(list)
    for row in source_rows(meta, "\t"):
        grouped[row["entrez"]].append({
            "disease": row["disease_name"],
            "concept_id": row["concept_id"],
            "mim": row["disease_mim"],
        })
    return grouped


@lru_cache(maxsize=1)
def _opentargets_by_entrez() -> dict[str, dict]:
    manifest = source_manifest()
    meta = manifest.get("opentargets")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        sm = [x for x in row["sm_tractability"].split("|") if x]
        ab = [x for x in row["ab_tractability"].split("|") if x]
        pr = [x for x in row["protac_tractability"].split("|") if x]
        raw_drugs = row["top_clinical_drugs"]
        parsed_drugs = []
        if raw_drugs:
            for m in re.finditer(r"([^|]+?)\[([^|\]]+)\|([^\]]+)\]", raw_drugs):
                parsed_drugs.append({"name": m.group(1), "stage": m.group(2), "id": m.group(3)})
        safety = [x for x in row["safety_events"].split("|") if x]
        ess = True if row["is_essential"] == "YES" else (False if row["is_essential"] == "NO" else None)
        out[row["entrez"]] = {
            "ensembl_id": row["ensembl_id"],
            "is_essential": ess,
            "sm_tractable": bool(sm),
            "ab_tractable": bool(ab),
            "protac_tractable": bool(pr),
            "sm_buckets": sm[:3],
            "max_clinical_stage": row["max_clinical_stage"] or None,
            "clinical_drug_count": int(row["clinical_drug_count"] or 0),
            "top_drugs": parsed_drugs[:5],
            "safety_liability_count": int(row["safety_liability_count"] or 0),
            "safety_events": safety[:5],
        }
    return out


@lru_cache(maxsize=1)
def _senmayo_data() -> tuple[dict[str, dict], list[dict]]:
    manifest = source_manifest()
    meta = manifest.get("senmayo")
    if not meta:
        return {}, []
    by_entrez: dict[str, dict] = {}
    panel: list[dict] = []
    for row in source_rows(meta, "\t"):
        entry = {
            "symbol": row["senmayo_symbol"],
            "halo_symbol": row["halo_symbol"] or None,
            "entrez": row["ncbi_gene_id"] or None,
            "classification": row["classification"],
            "state": row["state"],
        }
        panel.append(entry)
        if row["ncbi_gene_id"]:
            by_entrez[row["ncbi_gene_id"]] = {
                "classification": row["classification"],
                "state": row["state"],
            }
    return by_entrez, panel


@lru_cache(maxsize=1)
def _age_disease_proxies_data() -> tuple[dict[str, list[dict]], list[dict], list[dict]]:
    manifest = source_manifest()
    meta = manifest.get("age_disease_proxies")
    if not meta:
        return {}, [], []
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    by_disease: dict[str, dict] = {}
    all_rows: list[dict] = []
    for row in source_rows(meta, "\t"):
        g_score = round(float(row["genetic_score"]), 3) if row["genetic_score"] else None
        c_score = round(float(row["clinical_score"]), 3) if row["clinical_score"] else None
        did = row["disease_id"]
        dname = row["disease_name"]
        dcat = row["disease_category"]
        entry = {
            "id": did,
            "name": dname,
            "g": g_score,
            "c": c_score,
            "sources": [s for s in row["evidence_sources"].split("|") if s],
        }
        by_entrez[row["entrez"]].append(entry)
        all_rows.append({
            "entrez": row["entrez"],
            "symbol": row["symbol"],
            "ensembl_id": row["ensembl_id"],
            "disease_id": did,
            "disease_name": dname,
            "disease_category": dcat,
            "genetic_score": g_score,
            "clinical_score": c_score,
            "evidence_sources": entry["sources"],
        })
        meta_d = by_disease.setdefault(did, {
            "id": did,
            "name": dname,
            "category": dcat,
            "gene_count": 0,
            "genetic_count": 0,
            "clinical_count": 0,
        })
        meta_d["gene_count"] += 1
        if g_score is not None:
            meta_d["genetic_count"] += 1
        if c_score is not None:
            meta_d["clinical_count"] += 1
    for rows in by_entrez.values():
        rows.sort(key=lambda r: (-(max(r["c"] or 0.0, r["g"] or 0.0)), r["name"]))
    diseases = sorted(by_disease.values(), key=lambda d: (-d["gene_count"], d["name"]))
    return dict(by_entrez), diseases, all_rows


@lru_cache(maxsize=1)
def _opentargets_validation_by_entrez() -> dict[str, dict]:
    manifest = source_manifest()
    meta = manifest.get("opentargets_validation")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "gnomad_loeuf": round(float(row["gnomad_loeuf"]), 3) if row["gnomad_loeuf"] else None,
            "hq_probes": [x for x in row["hq_probes"].split("|") if x],
            "is_secreted": row["is_secreted"] == "YES",
            "is_membrane": row["is_membrane"] == "YES",
            "is_cancer_driver": row["is_cancer_driver"] == "YES",
            "tissue_specificity": round(float(row["tissue_specificity"]), 3) if row["tissue_specificity"] else None,
            "mouse_ortholog_pct": round(float(row["mouse_ortholog_pct"]), 1) if row["mouse_ortholog_pct"] else None,
            "subcellular_locations": [x for x in row["subcellular_locations"].split("|") if x],
        }
    return out


@lru_cache(maxsize=1)
def _mouse_knockouts_by_entrez() -> dict[str, dict]:
    """Load strictly non-human mammalian mouse knockout phenotypes (IMPC/MGI via Open Targets 26.09)."""
    manifest = source_manifest()
    meta = manifest.get("mouse_knockouts")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "phenotype_count": int(row["phenotype_count"]),
            "model_count": int(row["model_count"]),
            "has_mortality_aging": row["has_mortality_aging"] == "YES",
            "developmental_lethal": row["developmental_lethal"] == "YES",
            "lifespan_extended": row["lifespan_extended"] == "YES",
            "premature_aging_or_short_life": row["premature_aging_or_short_life"] == "YES",
            "organ_systems": [x for x in row["organ_systems"].split("|") if x],
            "aging_lifespan_phenotypes": [x for x in row["aging_lifespan_phenotypes"].split("|") if x],
            "lethality_phenotypes": [x for x in row["lethality_phenotypes"].split("|") if x],
            "top_phenotypes": [x for x in row["top_phenotypes"].split("|") if x],
        }
    return out


_TISSUE_ORGANS = (
    "brain", "heart", "vascular", "lung", "liver",
    "kidney", "muscle", "adipose", "immune", "skin",
)


@lru_cache(maxsize=1)
def _tissue_expression_by_entrez() -> dict[str, dict]:
    """Load GTEx human baseline organ TPM across 10 aging organ systems (Open Targets 26.09, CC0)."""
    manifest = source_manifest()
    meta = manifest.get("tissue_expression")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "breadth": row["breadth"],
            "expressed_organs": int(row["expressed_organs"]),
            "top_organ": row["top_organ"] or None,
            "top_organ_tpm": round(float(row["top_organ_tpm"]), 2),
            "enriched_organs": [x for x in row["enriched_organs"].split("|") if x],
            "organs": {org: round(float(row[f"{org}_tpm"]), 2) for org in _TISSUE_ORGANS},
        }
    return out


@lru_cache(maxsize=1)
def _clinical_indications_by_entrez() -> dict[str, dict]:
    """Load non-oncology vs oncology-only clinical trial scope (Open Targets 26.09 / ChEMBL, CC0)."""
    manifest = source_manifest()
    meta = manifest.get("clinical_indications")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "indication_scope": row["indication_scope"],
            "non_oncology_max_stage": row["non_oncology_max_stage"] or None,
            "non_oncology_drug_count": int(row["non_oncology_drug_count"]),
            "oncology_only_drug_count": int(row["oncology_only_drug_count"]),
            "non_oncology_areas": [x for x in row["non_oncology_areas"].split("|") if x],
            "top_non_oncology_drugs": [x for x in row["top_non_oncology_drugs"].split("|") if x],
        }
    return out


@lru_cache(maxsize=1)
def _plasma_biomarkers_by_entrez() -> dict[str, dict]:
    """Load CC BY 4.0 human plasma aging trajectories (Oh 2023 Nature + Argentieri 2024 Nat Med)."""
    manifest = source_manifest()
    meta = manifest.get("plasma_biomarkers")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez_id"]] = {
            "direction": row["age_direction"],
            "age_beta": float(row["age_beta"]) if row["age_beta"] else None,
            "age_qval": float(row["age_qval"]) if row["age_qval"] else None,
            "organ_clock": row["organ_clock"] or None,
            "organ_clock_coef": float(row["organ_clock_coef"]) if row["organ_clock_coef"] else None,
            "protage": row["protage"] == "1",
            "protage20": row["protage20"] == "1",
            "sources": [x for x in row["sources"].split(";") if x],
        }
    return out


def _parse_sample_ncts(raw: str) -> list[dict]:
    out: list[dict] = []
    for item in (raw or "").split(";;"):
        if not item or "[" not in item or not item.endswith("]"):
            continue
        nct, rest = item.split("[", 1)
        parts = rest[:-1].split("|", 4)
        if len(parts) < 5:
            continue
        out.append({
            "nct": nct,
            "status": parts[0],
            "phase": parts[1],
            "scope": parts[2],
            "drug": parts[3],
            "title": parts[4],
        })
    return out


def _parse_why_stopped(raw: str) -> list[dict]:
    out: list[dict] = []
    for item in (raw or "").split(";;"):
        if not item or "[" not in item or "]: " not in item:
            continue
        head, reason = item.split("]: ", 1)
        if "[" not in head:
            continue
        nct, meta = head.split("[", 1)
        parts = meta.split("|", 1)
        out.append({
            "nct": nct,
            "category": parts[0],
            "drug": parts[1] if len(parts) > 1 else "",
            "reason": reason,
        })
    return out


@lru_cache(maxsize=1)
def _clinical_trials_by_entrez() -> dict[str, dict]:
    """Load ClinicalTrials.gov v2 (Public Domain) interventional aging/age-disease trial outcomes."""
    manifest = source_manifest()
    meta = manifest.get("clinical_trials")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "matched_drugs": [x for x in row["matched_drugs"].split("|") if x],
            "total_trials": int(row["total_trials"]),
            "aging_specific_trials": int(row["aging_specific_trials"]),
            "active_trials": int(row["active_trials"]),
            "completed_trials": int(row["completed_trials"]),
            "stopped_trials": int(row["stopped_trials"]),
            "safety_stopped": int(row["safety_stopped"]),
            "efficacy_stopped": int(row["efficacy_stopped"]),
            "enrollment_or_funding_stopped": int(row["enrollment_or_funding_stopped"]),
            "max_phase": row["max_phase"] or None,
            "sample_ncts": _parse_sample_ncts(row["sample_ncts"]),
            "why_stopped_samples": _parse_why_stopped(row["why_stopped_samples"]),
        }
    return out


@lru_cache(maxsize=1)
def _causal_aging_genetics_by_entrez() -> dict[str, dict]:
    """Load CC BY 4.0 human causal aging genetics (Timmers 2020 SMR, McCartney 2021 clocks, Morseburg 2025 UKB)."""
    manifest = source_manifest()
    meta = manifest.get("causal_aging_genetics")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "tier": row["evidence_tier"],
            "study_count": int(row["study_count"]),
            "smr_mode": row["smr_mode"] or None,
            "smr_z": float(row["smr_z"]) if row["smr_z"] else None,
            "smr_p": float(row["smr_p"]) if row["smr_p"] else None,
            "smr_fdr": float(row["smr_fdr"]) if row["smr_fdr"] else None,
            "heidi_p": float(row["heidi_p"]) if row["heidi_p"] else None,
            "smr_direction": row["smr_direction"] or None,
            "smr_tissues": [x for x in row["smr_tissues"].split("|") if x],
            "age_expr_dir": row["age_expr_dir"] or None,
            "age_shift_role": row["age_shift_role"] or None,
            "epigenetic_clocks": [x for x in row["epigenetic_clocks"].split("|") if x],
            "epigenetic_best_p": float(row["epigenetic_best_p"]) if row["epigenetic_best_p"] else None,
            "epigenetic_mqtl_pph4": float(row["epigenetic_mqtl_pph4"]) if row["epigenetic_mqtl_pph4"] else None,
            "proteomic_g2g_rank": int(row["proteomic_g2g_rank"]) if row["proteomic_g2g_rank"] else None,
            "proteomic_g2g_score": float(row["proteomic_g2g_score"]) if row["proteomic_g2g_score"] else None,
            "proteomic_g2g_signal": row["proteomic_g2g_signal"] or None,
            "proteomic_g2g_qtl": [x for x in row["proteomic_g2g_qtl"].split("|") if x],
            "exwas_beta": float(row["exwas_beta"]) if row["exwas_beta"] else None,
            "exwas_p": float(row["exwas_p"]) if row["exwas_p"] else None,
            "exwas_mask": row["exwas_mask"] or None,
        }
    return out


def _parse_moa_drugs(raw: str) -> list[dict]:
    out: list[dict] = []
    for item in (raw or "").split(";;"):
        if not item or "[" not in item or not item.endswith("]"):
            continue
        name, rest = item.split("[", 1)
        parts = rest[:-1].split("|", 1)
        out.append({
            "name": name,
            "action": parts[0],
            "stage": parts[1] if len(parts) > 1 else "",
        })
    return out


@lru_cache(maxsize=1)
def _drug_moa_by_entrez() -> dict[str, dict]:
    """Load Open Targets 26.09 / ChEMBL (CC0 1.0) clinical drug mechanism-of-action directionality."""
    manifest = source_manifest()
    meta = manifest.get("drug_moa")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "direction": row["moa_direction"],
            "inhibitor_count": int(row["inhibitor_count"]),
            "agonist_count": int(row["agonist_count"]),
            "other_count": int(row["other_moa_count"]),
            "action_types": [x for x in row["action_types"].split("|") if x],
            "top_inhibitors": _parse_moa_drugs(row["top_inhibitors"]),
            "top_agonists": _parse_moa_drugs(row["top_agonists"]),
        }
    return out


def _annotate_moa_alignment(moa: dict | None, pb: dict | None, cg: dict | None, cellage_effect: str | None) -> dict | None:
    if not moa:
        return None
    d = moa["direction"]
    has_inh = d in ("inhibitor_only", "bidirectional")
    has_act = d in ("agonist_only", "bidirectional")

    smr_alignment = None
    if cg and cg.get("smr_direction"):
        want_inh = cg["smr_direction"] == "damaging_higher_expr"
        if d == "bidirectional":
            smr_alignment = "bidirectional_choice"
        elif (want_inh and has_inh) or (not want_inh and has_act):
            smr_alignment = "concordant"
        elif has_inh or has_act:
            smr_alignment = "discordant"

    plasma_alignment = None
    if pb and pb.get("direction") in ("increases", "decreases"):
        want_inh = pb["direction"] == "increases"
        if d == "bidirectional":
            plasma_alignment = "bidirectional_choice"
        elif (want_inh and has_inh) or (not want_inh and has_act):
            plasma_alignment = "counter_aging"
        elif has_inh or has_act:
            plasma_alignment = "pro_aging_caution"

    senescence_alignment = None
    if cellage_effect in ("Induces", "Inhibits"):
        want_inh = cellage_effect == "Induces"
        if d == "bidirectional":
            senescence_alignment = "bidirectional_choice"
        elif (want_inh and has_inh) or (not want_inh and has_act):
            senescence_alignment = "anti_senescence_aligned"
        elif has_inh or has_act:
            senescence_alignment = "pro_senescence_caution"

    return {
        **moa,
        "smr_alignment": smr_alignment,
        "plasma_alignment": plasma_alignment,
        "senescence_alignment": senescence_alignment,
    }


_SINGLE_CELL_CANONICAL = (
    "fibroblasts",
    "macrophages",
    "t_cells",
    "vascular_endothelial",
    "microglia",
    "brain_neurons",
    "cardiomyocytes",
    "hepatocytes",
    "adipocytes",
    "alveolar_t2",
)


def _parse_top_cells(raw: str) -> list[dict]:
    out: list[dict] = []
    for item in (raw or "").split(";;"):
        if not item or "[" not in item or not item.endswith("]"):
            continue
        cell, val = item.split("[", 1)
        try:
            ncpm = float(val[:-1])
        except ValueError:
            ncpm = 0.0
        out.append({"cell": cell, "ncpm": ncpm})
    return out


@lru_cache(maxsize=1)
def _single_cell_by_entrez() -> dict[str, dict]:
    """Load Human Protein Atlas 26.0 (CC BY 4.0) single-cell cell-type expression across 155 cell types."""
    manifest = source_manifest()
    meta = manifest.get("single_cell_expression")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        cells = {col: float(row[col]) for col in _SINGLE_CELL_CANONICAL}
        out[row["entrez"]] = {
            "tau": float(row["tau"]),
            "breadth": row["breadth"],
            "detected_cell_types": int(row["detected_cell_types"]),
            "total_cell_types": int(row["total_cell_types"]),
            "dominant_lineage": row["dominant_lineage"],
            "top_cell_type": row["top_cell_type"] or None,
            "top_ncpm": float(row["top_ncpm"]),
            "top_cells": _parse_top_cells(row["top_5_cells"]),
            "cells": cells,
        }
    return out


@lru_cache(maxsize=1)
def _structural_druggability_by_entrez() -> dict[str, dict]:
    """Load UniProtKB Swiss-Prot + AlphaFold DB v6 (CC BY 4.0) 3D structural metrics."""
    manifest = source_manifest()
    meta = manifest.get("structural_druggability")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "uniprot_id": row["uniprot_id"],
            "protein_length": int(row["protein_length"]),
            "protein_class": row["protein_class"],
            "pdb_count": int(row["pdb_count"]),
            "alphafold_id": row["alphafold_id"] or None,
            "alphafold_version": int(row["alphafold_version"]) if row["alphafold_version"] else None,
            "mean_plddt": float(row["mean_plddt"]) if row["mean_plddt"] else None,
            "very_high_pct": float(row["very_high_pct"]) if row["very_high_pct"] else None,
            "confident_pct": float(row["confident_pct"]) if row["confident_pct"] else None,
            "low_pct": float(row["low_pct"]) if row["low_pct"] else None,
            "disordered_pct": float(row["disordered_pct"]) if row["disordered_pct"] else None,
            "structural_class": row["structural_class"],
        }
    return out


@lru_cache(maxsize=1)
def _gendr_by_entrez() -> dict[str, dict]:
    """Load HAGR GenDR Build 4 (CC BY 3.0) non-human dietary restriction orthologs."""
    manifest = source_manifest()
    meta = manifest.get("gendr_dietary_restriction")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        out[row["entrez"]] = {
            "species_count": int(row["species_count"]),
            "record_count": int(row["record_count"]),
            "species": [s for s in row["species"].split("|") if s],
            "model_genes": [g for g in row["model_genes"].split("|") if g],
        }
    return out


@lru_cache(maxsize=1)
def _aging_transcriptomics_by_entrez() -> dict[str, dict]:
    """Load Peters 2015 (N=14,983 blood/brain/immune) + Yamamoto 2022 (GTEx V8 27 tissues) CC BY 4.0 aging mRNA."""
    manifest = source_manifest()
    meta = manifest.get("human_aging_transcriptomics")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        top_tissues: list[dict] = []
        for item in row["gtex_top_tissues"].split("|"):
            if ":" not in item:
                continue
            tname, r2s = item.rsplit(":", 1)
            try:
                top_tissues.append({"tissue": tname, "age_r2": float(r2s)})
            except ValueError:
                continue
        out[row["entrez"]] = {
            "blood_direction": row["blood_direction"] or None,
            "blood_meta_z": float(row["blood_meta_z"]) if row["blood_meta_z"] else None,
            "blood_meta_p": float(row["blood_meta_p"]) if row["blood_meta_p"] else None,
            "brain_direction": row["brain_direction"] or None,
            "brain_regions": [r for r in row["brain_regions"].split("|") if r],
            "immune_subsets": [s for s in row["immune_subsets"].split("|") if s],
            "gtex_age_tissue_count": int(row["gtex_age_tissue_count"]),
            "gtex_max_age_r2": float(row["gtex_max_age_r2"]) if row["gtex_max_age_r2"] else None,
            "gtex_top_tissues": top_tissues,
            "age_heteroscedasticity": row["age_heteroscedasticity"] == "YES",
            "het_tissues": [t for t in row["het_tissues"].split("|") if t],
        }
    return out


def _annotate_aging_transcriptomics(tx: dict | None, plasma: dict | None) -> dict | None:
    """Attach blood-mRNA vs circulating-plasma-protein directional concordance."""
    if not tx:
        return None
    concordance: str | None = None
    bd = tx.get("blood_direction")
    pd = plasma.get("direction") if plasma else None
    if bd == "replicated_up" and pd == "increases":
        concordance = "concordant_up"
    elif bd == "replicated_down" and pd == "decreases":
        concordance = "concordant_down"
    elif (bd == "replicated_up" and pd == "decreases") or (bd == "replicated_down" and pd == "increases"):
        concordance = "discordant"
    return {**tx, "plasma_mrna_concordance": concordance}


@lru_cache(maxsize=1)
def _epigenetic_methylation_by_entrez() -> dict[str, dict]:
    """Load Bernabeu 2023 (N=18,413 EWAS/mortality/cAge, CC BY 4.0) + Horvath 2013 (CC BY 2.0) CpG annotations."""
    manifest = source_manifest()
    meta = manifest.get("epigenetic_methylation")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        horvath_probes: list[dict] = []
        for item in row["horvath_cpgs"].split("|"):
            if ":" not in item:
                continue
            cpg, coef_s = item.split(":", 1)
            try:
                horvath_probes.append({"cpg": cpg, "coef": float(coef_s)})
            except ValueError:
                continue
        out[row["entrez"]] = {
            "tier": row["epigenetic_tier"],
            "linear_age_cpgs": int(row["linear_age_cpgs"]),
            "linear_direction": row["linear_direction"] or None,
            "top_linear_cpg": row["top_linear_cpg"] or None,
            "nonlinear_age_cpgs": int(row["nonlinear_age_cpgs"]),
            "top_nonlinear_cpg": row["top_nonlinear_cpg"] or None,
            "mortality_cpgs": int(row["mortality_cpgs"]),
            "top_mortality_cpg": row["top_mortality_cpg"] or None,
            "mortality_max_abs_loghr": float(row["mortality_max_abs_loghr"]) if row["mortality_max_abs_loghr"] else None,
            "horvath_cpgs": horvath_probes,
            "cage_clock_count": int(row["cage_clock_count"]),
            "cage_clock_cpgs": [c for c in row["cage_clock_cpgs"].split("|") if c],
        }
    return out


@lru_cache(maxsize=1)
def _ukb_pqtl_by_entrez() -> dict[str, dict]:
    """Load Sun et al. (2023 Nature, N=54,219, CC BY 4.0) UKB-PPP cis-pQTL, GTEx coloc and Age*Sex metrics."""
    manifest = source_manifest()
    meta = manifest.get("ukb_pqtl_proteomics")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        age_beta = float(row["age_beta"]) if row["age_beta"] else None
        age_log10p = float(row["age_log10p"]) if row["age_log10p"] else None
        age_dir = None
        if age_beta is not None and age_log10p is not None and age_log10p >= 4.77:
            age_dir = "increases" if age_beta > 0 else ("decreases" if age_beta < 0 else None)
        raw_rsid = (row["cis_pqtl_rsid"] or "").strip()
        rsid = None if raw_rsid in ("", "-") else raw_rsid
        cis_log10p = float(row["cis_pqtl_log10p"]) if row["cis_pqtl_log10p"] else None
        out[row["entrez"]] = {
            "ukb_protein_id": row["ukb_protein_id"],
            "age_beta": age_beta,
            "age_log10p": age_log10p,
            "age_direction": age_dir,
            "sex_male_beta": float(row["sex_male_beta"]) if row["sex_male_beta"] else None,
            "sex_log10p": float(row["sex_log10p"]) if row["sex_log10p"] else None,
            "bmi_beta": float(row["bmi_beta"]) if row["bmi_beta"] else None,
            "age_sex_beta": float(row["age_sex_beta"]) if row["age_sex_beta"] else None,
            "age_sex_log10p": float(row["age_sex_log10p"]) if row["age_sex_log10p"] else None,
            "sex_dimorphic": row["sex_dimorphic"] == "YES",
            "cis_pqtl_rsid": rsid,
            "cis_pqtl_beta": float(row["cis_pqtl_beta"]) if row["cis_pqtl_beta"] else None,
            "cis_pqtl_log10p": cis_log10p,
            "has_cis_pqtl": cis_log10p is not None,
            "cis_h2": float(row["cis_h2"]) if row["cis_h2"] else None,
            "total_h2": float(row["total_h2"]) if row["total_h2"] else None,
            "gtex_coloc_count": int(row["gtex_coloc_count"]) if row["gtex_coloc_count"] else 0,
            "gtex_coloc_max_pph4": float(row["gtex_coloc_max_pph4"]) if row["gtex_coloc_max_pph4"] else None,
            "gtex_coloc_tissues": [t for t in row["gtex_coloc_tissues"].split("|") if t],
            "gtex_coloc_concordant": row["gtex_coloc_concordant"] or None,
        }
    return out


@lru_cache(maxsize=1)
def _perturbseq_by_entrez() -> dict[str, dict]:
    """Load Replogle et al. (2022 Cell, CC BY 4.0) empirical human CRISPRi Perturb-seq knockdown metrics."""
    manifest = source_manifest()
    meta = manifest.get("perturbseq_crispri")
    if not meta:
        return {}
    out: dict[str, dict] = {}
    for row in source_rows(meta, "\t"):
        def _parse_hits(raw: str) -> list[dict]:
            items: list[dict] = []
            for part in (raw or "").split("|"):
                if ":" not in part:
                    continue
                s, z_s = part.split(":", 1)
                try:
                    items.append({"symbol": s, "z": float(z_s)})
                except ValueError:
                    continue
            return items

        sm_down = int(row["senmayo_down"])
        sm_up = int(row["senmayo_up"])
        sig_tested = int(row["signor_tested"])
        sig_conc = int(row["signor_concordant"])
        sig_disc = int(row["signor_discordant"])
        energy_p = float(row["energy_test_p"]) if row["energy_test_p"] else None
        de_cnt = int(row["de_gene_count"])
        out[row["entrez"]] = {
            "cell_lines": [c for c in row["cell_lines"].split("|") if c],
            "primary_cell_line": row["primary_cell_line"],
            "has_rpe1_non_cancer": row["has_rpe1_non_cancer"] == "YES",
            "cells_filtered": int(row["cells_filtered"]),
            "on_target_fold_expr": float(row["on_target_fold_expr"]) if row["on_target_fold_expr"] else None,
            "energy_test_p": energy_p,
            "de_gene_count": de_cnt,
            "strong_transcriptome_hit": bool(energy_p is not None and energy_p < 0.01 and de_cnt >= 10),
            "aging_genes_shifted": int(row["aging_genes_shifted"]),
            "senmayo_down": sm_down,
            "senmayo_up": sm_up,
            "senmayo_net_suppression": sm_down - sm_up,
            "cellage_induces_down": int(row["cellage_induces_down"]),
            "cellage_induces_up": int(row["cellage_induces_up"]),
            "cellage_inhibits_down": int(row["cellage_inhibits_down"]),
            "cellage_inhibits_up": int(row["cellage_inhibits_up"]),
            "signor_tested": sig_tested,
            "signor_concordant": sig_conc,
            "signor_discordant": sig_disc,
            "top_down_aging": _parse_hits(row["top_down_aging"]),
            "top_up_aging": _parse_hits(row["top_up_aging"]),
        }
    return out


_GTEX_AGING_ORGANS = (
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


@lru_cache(maxsize=1)
def _tissue_aging_degs_data() -> tuple[dict[str, dict], dict[str, dict], list[dict]]:
    """Load NIH GTEx v8 cross-tissue human aging DEG signatures across 10 organ systems."""
    manifest = source_manifest()
    meta = manifest.get("tissue_aging_degs")
    organ_sigs: dict[str, dict] = {
        o: {"up": [], "down": [], "mixed": [], "late_up": [], "late_down": []}
        for o in _GTEX_AGING_ORGANS
    }
    if not meta:
        return {}, organ_sigs, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez_acc: dict[str, dict[str, list[str]]] = defaultdict(
        lambda: {"up_organs": [], "down_organs": [], "mixed_organs": []}
    )
    for row in raw_rows:
        org = row["organ"].strip()
        entrez = row["entrez"].strip()
        sym = row["symbol"].strip()
        direction = row["direction"].strip()
        late_dir = row["late_life_direction"].strip()
        if org in organ_sigs:
            if direction == "up_with_age":
                organ_sigs[org]["up"].append(sym)
                by_entrez_acc[entrez]["up_organs"].append(org)
            elif direction == "down_with_age":
                organ_sigs[org]["down"].append(sym)
                by_entrez_acc[entrez]["down_organs"].append(org)
            else:
                organ_sigs[org]["mixed"].append(sym)
                by_entrez_acc[entrez]["mixed_organs"].append(org)
            if late_dir == "up_with_age":
                organ_sigs[org]["late_up"].append(sym)
            elif late_dir == "down_with_age":
                organ_sigs[org]["late_down"].append(sym)

    for sig in organ_sigs.values():
        for k in sig:
            sig[k] = sorted(set(sig[k]))

    by_entrez: dict[str, dict] = {}
    for entrez, acc in by_entrez_acc.items():
        up_o = sorted(set(acc["up_organs"]))
        dn_o = sorted(set(acc["down_organs"]))
        mx_o = sorted(set(acc["mixed_organs"]))
        by_entrez[entrez] = {
            "up_organs": up_o,
            "down_organs": dn_o,
            "mixed_organs": mx_o,
            "organ_count": len(set(up_o) | set(dn_o) | set(mx_o)),
            "discordant": bool(up_o and dn_o),
        }
    return by_entrez, organ_sigs, raw_rows


@lru_cache(maxsize=1)
def _lincs_l1000_data() -> tuple[dict[str, dict], list[dict]]:
    """Load NIH LINCS L1000 consensus human cell-line perturbation signatures matched to HALO compounds."""
    manifest = source_manifest()
    meta = manifest.get("lincs_l1000_drugs")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_key: dict[str, dict] = {}
    for row in raw_rows:
        key = row["compound_key"].strip()
        organ_scores: dict[str, int] = {}
        for part in (row.get("gtex_organ_scores") or "").split("|"):
            if ":" not in part:
                continue
            org, val = part.split(":", 1)
            try:
                organ_scores[org] = int(val)
            except ValueError:
                continue
        by_key[key] = {
            "compound_key": key,
            "alt_keys": [k for k in (row.get("alt_keys") or "").split("|") if k],
            "halo_compound": row["halo_compound"],
            "lincs_name": row["lincs_name"],
            "catalog_sources": [s for s in (row.get("catalog_sources") or "").split("|") if s],
            "max_stage": row["max_stage"] or None,
            "up_genes": [g for g in (row.get("up_genes") or "").split("|") if g],
            "down_genes": [g for g in (row.get("down_genes") or "").split("|") if g],
            "senmayo_down": int(row["senmayo_down"]),
            "senmayo_up": int(row["senmayo_up"]),
            "senmayo_net": int(row["senmayo_net"]),
            "organ_scores": organ_scores,
            "reverses_organs": [o for o in (row.get("reverses_organs") or "").split("|") if o],
            "aggravates_organs": [o for o in (row.get("aggravates_organs") or "").split("|") if o],
        }
    return by_key, raw_rows


@lru_cache(maxsize=1)
def _drug_pharmacovigilance_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Open Targets 26.09 / ChEMBL drug warnings, FDA FAERS signals, and PGx records."""
    manifest = source_manifest()
    meta = manifest.get("drug_pharmacovigilance")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_key: dict[str, dict] = {}
    for row in raw_rows:
        key = row["compound_key"].strip()
        faers_events = []
        for item in (row.get("top_faers_events") or "").split("|"):
            if ":" not in item:
                continue
            nm, llr_s = item.rsplit(":", 1)
            try:
                faers_events.append({"name": nm, "llr": int(llr_s)})
            except ValueError:
                continue
        by_key[key] = {
            "compound_key": key,
            "chembl_id": row["chembl_id"],
            "drug_type": row["drug_type"] or None,
            "max_stage": row["max_stage"] or None,
            "withdrawn": row["withdrawn"] == "YES",
            "black_box_warning": row["black_box_warning"] == "YES",
            "warning_count": int(row["warning_count"] or 0),
            "toxicity_classes": [t for t in (row.get("toxicity_classes") or "").split("|") if t],
            "warning_summary": row.get("warning_summary") or None,
            "faers_total_signals": int(row["faers_total_signals"] or 0),
            "top_faers_events": faers_events,
            "pgx_variant_count": int(row["pgx_variant_count"] or 0),
            "pgx_genes": [g for g in (row.get("pgx_genes") or "").split("|") if g],
        }
    return by_key, raw_rows


_PV_SYNONYMS = {
    "sirolimus": "rapamycin",
    "rapamycin": "sirolimus",
    "acetylsalicylic acid": "aspirin",
    "aspirin": "acetylsalicylic acid",
}

_PK_ADME_PREFIXES = (
    "CYP", "UGT", "SLCO", "SLC", "ABCB", "ABCG", "ABCC", "NAT",
    "TPMT", "DPYD", "NUDT15", "COMT", "VKORC1", "G6PD", "CES",
    "SULT", "FMO", "GST", "NR1I2", "POR",
)


@lru_cache(maxsize=1)
def _metamex_exercise_data() -> tuple[dict[str, dict], list[dict], dict[str, set[str]]]:
    """Load MetaMEx CC BY 4.0 human skeletal-muscle exercise & inactivity meta-analysis."""
    manifest = source_manifest()
    meta = manifest.get("metamex_exercise")
    if not meta:
        return {}, [], {"tr_up": set(), "tr_down": set(), "ta_up": set(), "ta_down": set(), "in_up": set(), "in_down": set()}
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    sets: dict[str, set[str]] = {
        "tr_up": set(), "tr_down": set(),
        "ta_up": set(), "ta_down": set(),
        "in_up": set(), "in_down": set(),
    }
    for row in raw_rows:
        entrez = (row.get("entrez") or "").strip()
        sym = (row.get("symbol") or "").strip().upper()
        if not entrez or not sym:
            continue
        sig_mods: dict[str, dict] = {}
        for mod in ("tr", "ta", "aa", "ar", "in"):
            lfc_s = (row.get(f"{mod}_logfc") or "").strip()
            fdr_s = (row.get(f"{mod}_fdr") or "").strip()
            if not lfc_s or not fdr_s:
                continue
            try:
                lfc = float(lfc_s)
                fdr = float(fdr_s)
            except ValueError:
                continue
            if fdr < 0.05:
                sig_mods[mod] = {"logfc": round(lfc, 3), "fdr": fdr}
                if mod in ("tr", "ta", "in"):
                    sets[f"{mod}_{'up' if lfc > 0 else 'down'}"].add(sym)
        if sig_mods:
            by_entrez[entrez] = {
                "modalities": sig_mods,
                "gtex_muscle_aging": (row.get("gtex_muscle_aging") or "").strip() or None,
                "aging_relation": (row.get("aging_relation") or "").strip() or None,
            }
    return by_entrez, raw_rows, sets


@lru_cache(maxsize=1)
def _mptr_reprogramming_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Gill et al. (eLife 2022, CC BY 4.0) human fibroblast OSKM transient reprogramming states."""
    manifest = source_manifest()
    meta = manifest.get("mptr_reprogramming")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        entrez = (row.get("entrez") or "").strip()
        if not entrez:
            continue
        by_entrez[entrez] = {
            "state": (row.get("mptr_state") or "").strip(),
            "label": (row.get("state_label") or "").strip(),
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _senepy_single_cell_data() -> tuple[dict[str, dict], list[dict]]:
    """Load SenePy 2025 (Sanborn et al., Nature Communications, CC BY 4.0) human single-cell senescence."""
    manifest = source_manifest()
    meta = manifest.get("senepy_single_cell")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        entrez = (row.get("entrez") or "").strip()
        if not entrez:
            continue
        q_raw = (row.get("universal_qval") or "").strip()
        qval = None
        if q_raw:
            try:
                qval = float(q_raw)
            except ValueError:
                qval = None
        by_entrez[entrez] = {
            "cell_type_count": int(row["cell_type_count"]),
            "tissue_count": int(row["tissue_count"]),
            "tissues": [t for t in (row.get("tissues") or "").split("|") if t],
            "cell_types": [c for c in (row.get("cell_types") or "").split("|") if c][:15],
            "hippocampus_senescent": row.get("hippocampus_senescent") == "YES",
            "universal_human": row.get("universal_human") == "YES",
            "universal_qval": qval,
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _drug_bbb_data() -> tuple[dict[str, dict], list[dict]]:
    """Load B3DB (Meng et al., Scientific Data 2021, CC0 1.0) experimental BBB permeability."""
    manifest = source_manifest()
    meta = manifest.get("drug_bbb_permeability")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_key: dict[str, dict] = {}
    for row in raw_rows:
        key = (row.get("compound_key") or "").strip()
        if not key:
            continue
        logbb_s = (row.get("logbb") or "").strip()
        logbb = None
        if logbb_s:
            try:
                logbb = float(logbb_s)
            except ValueError:
                logbb = None
        by_key[key] = {
            "compound_key": key,
            "b3db_name": row.get("b3db_name") or "",
            "pubchem_cid": row.get("pubchem_cid") or None,
            "bbb_class": row["bbb_class"],
            "logbb": logbb,
            "group": row.get("group") or None,
        }
    return by_key, raw_rows


def _lookup_bbb(idx: dict, compound_name: str) -> dict | None:
    bbb_map = idx.get("drug_bbb") or {}
    key = _canonical_compound_key(compound_name)
    if key in bbb_map:
        return bbb_map[key]
    alt = _PV_SYNONYMS.get(key)
    if alt and alt in bbb_map:
        return bbb_map[alt]
    return None


@lru_cache(maxsize=1)
def _sc_immune_clocks_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Li et al. (Nature Aging 2025, CC BY 4.0) single-cell human immune aging clocks."""
    manifest = source_manifest()
    meta = manifest.get("sc_immune_clocks")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        entrez = (row.get("entrez") or "").strip()
        if not entrez:
            continue
        weights: dict[str, float] = {}
        for lin, col in (("B", "b_coef"), ("NK", "nk_coef"), ("MONO", "mono_coef"), ("CD8T", "cd8t_coef"), ("CD4T", "cd4t_coef")):
            val_s = (row.get(col) or "").strip()
            if val_s:
                try:
                    weights[lin] = round(float(val_s), 3)
                except ValueError:
                    pass
        by_entrez[entrez] = {
            "lineage_count": int(row["lineage_count"]),
            "lineages": [x for x in (row.get("lineages") or "").split("|") if x],
            "direction": row["direction"],
            "dominant_lineage": row["dominant_lineage"],
            "dominant_coef": round(float(row["dominant_coef"]), 3),
            "weights": weights,
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _nonlinear_aging_waves_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Shen et al. (Nature Aging 2024, CC BY 4.0) nonlinear aging waves (Age ~44 & ~60)."""
    manifest = source_manifest()
    meta = manifest.get("nonlinear_aging_waves")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        entrez = (row.get("entrez") or "").strip()
        if not entrez:
            continue
        prim_cl = int(row["primary_cluster"]) if (row.get("primary_cluster") or "").strip() else None
        prim_mem = round(float(row["primary_membership"]), 3) if (row.get("primary_membership") or "").strip() else None
        by_entrez[entrez] = {
            "omics_layers": [x for x in (row.get("omics_layers") or "").split("|") if x],
            "primary_cluster": prim_cl,
            "primary_membership": prim_mem,
            "all_clusters": [x for x in (row.get("all_clusters") or "").split("|") if x],
            "trajectory_pattern": row["trajectory_pattern"],
            "crest_44": row.get("crest_44") == "YES",
            "crest_60": row.get("crest_60") == "YES",
            "wave_class": row["wave_class"],
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _centenarian_proteome_data() -> tuple[dict[str, dict], list[dict]]:
    """Load SWISS100 centenarian plasma proteome (Delhaes et al., Aging Cell 2026, CC BY 4.0)."""
    manifest = source_manifest()
    meta = manifest.get("centenarian_proteome")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        entrez = (row.get("entrez") or "").strip()
        if not entrez:
            continue
        by_entrez[entrez] = {
            "olink_assay": row["olink_assay"],
            "uniprot_id": row["uniprot_id"],
            "panel": row["panel"],
            "gh_log2fc": round(float(row["gh_log2fc"]), 3),
            "gh_padj": float(row["gh_padj"]),
            "gh_sig": row.get("gh_sig") == "YES",
            "ch_log2fc": round(float(row["ch_log2fc"]), 3),
            "ch_padj": float(row["ch_padj"]),
            "ch_sig": row.get("ch_sig") == "YES",
            "cg_log2fc": round(float(row["cg_log2fc"]), 3),
            "cg_padj": float(row["cg_padj"]),
            "cg_sig": row.get("cg_sig") == "YES",
            "replicated_3sites": row.get("replicated_3sites") == "YES",
            "centenarian_class": row["centenarian_class"],
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _chip_clonal_hematopoiesis_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Kar et al. (Nature Genetics 2022, N=200,453, CC BY 4.0) clonal hematopoiesis (CHIP)."""
    manifest = source_manifest()
    meta = manifest.get("chip_clonal_hematopoiesis")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        entrez = (row.get("entrez") or "").strip()
        if not entrez:
            continue
        by_entrez[entrez] = {
            "chip_role": row["chip_role"],
            "somatic_carriers": int(row["somatic_carriers"]),
            "median_vaf": round(float(row["median_vaf"]), 3) if (row.get("median_vaf") or "").strip() else None,
            "magma_trait": row.get("magma_trait") or None,
            "magma_p": float(row["magma_p"]) if (row.get("magma_p") or "").strip() else None,
            "magma_gw_sig": row.get("magma_gw_sig") == "YES",
            "smr_trait": row.get("smr_trait") or None,
            "smr_beta": round(float(row["smr_beta"]), 3) if (row.get("smr_beta") or "").strip() else None,
            "smr_p": float(row["smr_p"]) if (row.get("smr_p") or "").strip() else None,
            "st31_prioritized": row.get("st31_prioritized") == "YES",
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _drug_senolytic_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Smer-Barreto et al. (Nature Communications 2023, CC BY 4.0) experimental senolytic ground truth."""
    manifest = source_manifest()
    meta = manifest.get("drug_senolytic_ground_truth")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_key: dict[str, dict] = {}
    for row in raw_rows:
        ck = (row.get("compound_key") or "").strip().lower()
        if not ck:
            continue
        by_key[ck] = {
            "source_name": row["source_name"],
            "senolytic_class": row["senolytic_class"],
            "is_senolytic": row.get("senolytic_label") == "1",
            "evidence_source": row.get("evidence_source") or "",
            "library": row.get("library") or "",
        }
    return by_key, raw_rows


@lru_cache(maxsize=1)
def _multi_ancestry_organ_clocks_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Wang et al. (Nature Aging 2026, N=48,393 UKB/CKB/NHS, CC BY 4.0) multi-ancestry organ clocks."""
    manifest = source_manifest()
    meta = manifest.get("multi_ancestry_organ_clocks")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        entrez = (row.get("entrez") or "").strip()
        if not entrez:
            continue
        c_orgs = [x for x in (row.get("clock_organs") or "").split("|") if x]
        cohorts = [x for x in (row.get("cohorts_measured") or "").split("|") if x]
        by_entrez[entrez] = {
            "organ_enrichment": row.get("organ_enrichment") or "",
            "in_organ_clock": row.get("in_organ_clock") == "YES",
            "in_organismal_clock": row.get("in_organismal_clock") == "YES",
            "clock_organs": c_orgs,
            "pc1_organ": row.get("pc1_organ") or None,
            "pc1_ukb": round(float(row["pc1_ukb"]), 4) if (row.get("pc1_ukb") or "").strip() else None,
            "pc1_ckb": round(float(row["pc1_ckb"]), 4) if (row.get("pc1_ckb") or "").strip() else None,
            "pc1_nhs": round(float(row["pc1_nhs"]), 4) if (row.get("pc1_nhs") or "").strip() else None,
            "cohorts_measured": cohorts,
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _telomere_genetics_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Codd et al. (Nature Genetics 2021, UK Biobank N=472,174, CC BY 4.0) leukocyte telomere genetics."""
    manifest = source_manifest()
    meta = manifest.get("telomere_genetics")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        by_symbol[sym] = {
            "locus_ids": [x for x in (row.get("locus_ids") or "").split(";") if x],
            "sentinel_rsids": [x for x in (row.get("sentinel_rsids") or "").split(";") if x],
            "gwas_sentinel": row.get("gwas_sentinel") == "1",
            "causal_prioritized": row.get("causal_prioritized") == "1",
            "evidence_tiers": [x for x in (row.get("evidence_tiers") or "").split(";") if x],
            "vep_impact": [x for x in (row.get("vep_impact") or "").split(";") if x],
            "eqtl_strong_tissues": int(row["eqtl_strong_tissues"]) if (row.get("eqtl_strong_tissues") or "").strip() else 0,
            "best_gwas_beta": round(float(row["best_gwas_beta"]), 4) if (row.get("best_gwas_beta") or "").strip() else None,
            "best_gwas_p": float(row["best_gwas_p"]) if (row.get("best_gwas_p") or "").strip() else None,
            "rare_lof_beta": round(float(row["rare_lof_beta"]), 3) if (row.get("rare_lof_beta") or "").strip() else None,
            "rare_lof_p": float(row["rare_lof_p"]) if (row.get("rare_lof_p") or "").strip() else None,
            "rare_lof_sig": row.get("rare_lof_sig") or "not_tested",
            "rare_lof_carriers": int(row["rare_lof_carriers"]) if (row.get("rare_lof_carriers") or "").strip() else 0,
            "lof_direction": row.get("lof_direction") or None,
            "pleiotropy_flag": row.get("pleiotropy_flag") or "telomere_regulator",
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _muscle_single_cell_aging_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Kedlian et al. (Nature Aging 2024, CC BY 4.0) Human Skeletal Muscle Aging Atlas sc/snRNA-seq DEGs."""
    manifest = source_manifest()
    meta = manifest.get("muscle_single_cell_aging")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        comps: dict[str, str] = {}
        for part in (row.get("compartments") or "").split(";"):
            if ":" in part:
                k, v = part.split(":", 1)
                comps[k.strip()] = v.strip()
        by_symbol[sym] = {
            "n_sc_celltypes": int(row.get("n_sc_celltypes") or 0),
            "n_sn_celltypes": int(row.get("n_sn_celltypes") or 0),
            "n_total_hits": int(row.get("n_total_hits") or 0),
            "n_up": int(row.get("n_up") or 0),
            "n_down": int(row.get("n_down") or 0),
            "consensus_direction": row.get("consensus_direction") or "mixed",
            "compartments": comps,
            "musc_direction": row.get("musc_direction") or None,
            "myofiber_direction": row.get("myofiber_direction") or None,
            "nmj_changed": row.get("nmj_changed") == "1",
            "top_celltypes": [x for x in (row.get("top_celltypes") or "").split(";") if x],
            "max_abs_log2fc": round(float(row["max_abs_log2fc"]), 4) if (row.get("max_abs_log2fc") or "").strip() else 0.0,
            "max_ltsr": round(float(row["max_ltsr"]), 4) if (row.get("max_ltsr") or "").strip() else 0.0,
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _sasp_secretome_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Basisty et al. (PLOS Biology 2020, CC0 1.0) SASP Atlas proteomic secretome & exosome cargo."""
    manifest = source_manifest()
    meta = manifest.get("sasp_secretome_proteomics")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        def _opt_f(k: str) -> float | None:
            raw = (row.get(k) or "").strip()
            return round(float(raw), 3) if raw else None
        by_symbol[sym] = {
            "uniprot_id": row.get("uniprot_id") or "",
            "n_sig_conditions": int(row.get("n_sig_conditions") or 0),
            "n_up_conditions": int(row.get("n_up_conditions") or 0),
            "n_down_conditions": int(row.get("n_down_conditions") or 0),
            "ir_fib_log2fc": _opt_f("ir_fib_log2fc"),
            "ras_fib_log2fc": _opt_f("ras_fib_log2fc"),
            "atv_fib_log2fc": _opt_f("atv_fib_log2fc"),
            "ir_epi_log2fc": _opt_f("ir_epi_log2fc"),
            "ir_exo_log2fc": _opt_f("ir_exo_log2fc"),
            "ras_exo_log2fc": _opt_f("ras_exo_log2fc"),
            "max_up_log2fc": _opt_f("max_up_log2fc"),
            "min_qvalue": float(row["min_qvalue"]) if (row.get("min_qvalue") or "").strip() else None,
            "core_sasp_3inducers": row.get("core_sasp_3inducers") == "1",
            "exosome_cargo": row.get("exosome_cargo") == "1",
            "exosome_up": row.get("exosome_up") == "1",
            "sasp_class": row.get("sasp_class") or "inducer_specific_sasp",
            "conditions_up": [x for x in (row.get("conditions_up") or "").split(";") if x],
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _brain_vulnerable_neurons_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Gabitto et al. (Nature Neuroscience 2024, CC BY 4.0) SEA-AD aged-brain vulnerable neurons & modules."""
    manifest = source_manifest()
    meta = manifest.get("brain_vulnerable_neurons")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        def _opt_f(k: str) -> float | None:
            raw = (row.get(k) or "").strip()
            return round(float(raw), 3) if raw else None
        by_symbol[sym] = {
            "sst_enrichment": _opt_f("sst_enrichment"),
            "pvalb_enrichment": _opt_f("pvalb_enrichment"),
            "max_abs_enrichment": round(float(row["max_abs_enrichment"]), 3) if (row.get("max_abs_enrichment") or "").strip() else 0.0,
            "neuron_vulnerability": row.get("neuron_vulnerability") or "pathology_module_only",
            "pathology_modules": [x for x in (row.get("pathology_modules") or "").split(";") if x],
            "is_microglia_plaque": row.get("is_microglia_plaque") == "1",
            "is_interferon_brain": row.get("is_interferon_brain") == "1",
            "is_ad_gwas": row.get("is_ad_gwas") == "1",
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _heart_single_cell_aging_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Read et al. (Communications Biology 2024, CC BY 4.0) human heart snRNA+snATAC aging."""
    manifest = source_manifest()
    meta = manifest.get("heart_single_cell_aging")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        comps: dict[str, str] = {}
        for part in (row.get("compartments") or "").split(";"):
            if ":" in part:
                k, v = part.split(":", 1)
                comps[k.strip()] = v.strip()
        by_symbol[sym] = {
            "in_primary_snrna": row.get("in_primary_snrna") == "1",
            "in_meta_snrna": row.get("in_meta_snrna") == "1",
            "in_snatac_motif": row.get("in_snatac_motif") == "1",
            "n_celltypes_rna": int(row.get("n_celltypes_rna") or 0),
            "n_celltypes_atac": int(row.get("n_celltypes_atac") or 0),
            "consensus_direction": row.get("consensus_direction") or "mixed",
            "cardiomyocyte_dir": row.get("cardiomyocyte_dir") or None,
            "fibroblast_dir": row.get("fibroblast_dir") or None,
            "vascular_dir": row.get("vascular_dir") or None,
            "immune_dir": row.get("immune_dir") or None,
            "compartments": comps,
            "top_celltypes": [x for x in (row.get("top_celltypes") or "").split(";") if x],
            "max_abs_coef_rna": round(float(row["max_abs_coef_rna"]), 4) if (row.get("max_abs_coef_rna") or "").strip() else None,
            "min_qval": float(row["min_qval"]) if (row.get("min_qval") or "").strip() else None,
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _adipose_single_cell_aging_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Whytock et al. (Aging Cell 2024, CC BY 4.0) human subcutaneous WAT snRNA aging."""
    manifest = source_manifest()
    meta = manifest.get("adipose_single_cell_aging")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        detail: dict[str, str] = {}
        for part in (row.get("celltypes_detail") or "").split(";"):
            if ":" in part:
                k, v = part.split(":", 1)
                detail[k.strip()] = v.strip()
        by_symbol[sym] = {
            "n_celltypes": int(row.get("n_celltypes") or 0),
            "n_up": int(row.get("n_up") or 0),
            "n_down": int(row.get("n_down") or 0),
            "consensus_direction": row.get("consensus_direction") or "mixed",
            "preadipocyte_dir": row.get("preadipocyte_dir") or None,
            "adipocyte_dir": row.get("adipocyte_dir") or None,
            "stem_dir": row.get("stem_dir") or None,
            "vascular_dir": row.get("vascular_dir") or None,
            "macrophage_dir": row.get("macrophage_dir") or None,
            "celltypes_detail": detail,
            "max_abs_log2fc": round(float(row["max_abs_log2fc"]), 4) if (row.get("max_abs_log2fc") or "").strip() else 0.0,
            "min_padj": float(row["min_padj"]) if (row.get("min_padj") or "").strip() else None,
            "whr_correlated": row.get("whr_correlated") == "1",
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _skin_single_cell_aging_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Sole-Boldo et al. (Communications Biology 2020, CC BY 4.0) human dermal fibroblast scRNA aging."""
    manifest = source_manifest()
    meta = manifest.get("skin_single_cell_aging")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        detail: dict[str, str] = {}
        for part in (row.get("subpops_detail") or "").split(";"):
            if ":" in part:
                k, v = part.split(":", 1)
                detail[k.strip()] = v.strip()
        by_symbol[sym] = {
            "n_subpops": int(row.get("n_subpops") or 0),
            "n_up": int(row.get("n_up") or 0),
            "n_down": int(row.get("n_down") or 0),
            "consensus_direction": row.get("consensus_direction") or "mixed",
            "reticular_dir": row.get("reticular_dir") or None,
            "proinf_dir": row.get("proinf_dir") or None,
            "papillary_dir": row.get("papillary_dir") or None,
            "mesenchymal_dir": row.get("mesenchymal_dir") or None,
            "subpops_detail": detail,
            "max_abs_logfc": round(float(row["max_abs_logfc"]), 4) if (row.get("max_abs_logfc") or "").strip() else 0.0,
            "min_padj": float(row["min_padj"]) if (row.get("min_padj") or "").strip() else None,
            "bonferroni_sig": row.get("bonferroni_sig") == "1",
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _gene_dna_architecture_data() -> tuple[dict[str, dict], list[dict]]:
    """Load GRCh38 locus, AAV coding-size fit, Reactome 98 DNA crews, and ClinVar progeroid syndromes."""
    manifest = source_manifest()
    meta = manifest.get("gene_dna_architecture")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        crews = [c.strip() for c in (row.get("dna_crews") or "").split(";") if c.strip()]
        progeroid = [p.strip() for p in (row.get("progeroid_syndromes") or "").split(";") if p.strip()]
        by_entrez[ent] = {
            "ensembl_id": (row.get("ensembl_id") or "").strip() or None,
            "chromosome": (row.get("chromosome") or "").strip() or None,
            "start_bp": int(row["start_bp"]) if (row.get("start_bp") or "").strip().isdigit() else None,
            "end_bp": int(row["end_bp"]) if (row.get("end_bp") or "").strip().isdigit() else None,
            "strand": (row.get("strand") or "").strip() or None,
            "genomic_kb": round(float(row["genomic_kb"]), 2) if (row.get("genomic_kb") or "").strip() else None,
            "biotype": (row.get("biotype") or "").strip() or "protein_coding",
            "canonical_transcript": (row.get("canonical_transcript") or "").strip() or None,
            "protein_aa": int(row["protein_aa"]) if (row.get("protein_aa") or "").strip().isdigit() else None,
            "cds_bp": int(row["cds_bp"]) if (row.get("cds_bp") or "").strip().isdigit() else None,
            "aav_fit": (row.get("aav_fit") or "").strip() or "unknown",
            "dna_crews": crews,
            "is_dna_repair": row.get("is_dna_repair") == "1",
            "is_chromatin": row.get("is_chromatin") == "1",
            "is_telomere_crew": row.get("is_telomere_crew") == "1",
            "is_mito_biogenesis": row.get("is_mito_biogenesis") == "1",
            "progeroid_syndromes": progeroid,
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _gene_exon_loci_data() -> tuple[dict[str, dict], list[dict]]:
    """Load GRCh38 canonical RefSeq exon intervals and ClinVar editability totals."""
    manifest = source_manifest()
    meta = manifest.get("gene_exon_loci")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        exons: list[list[int]] = []
        for pair in (row.get("exons") or "").split(";"):
            if "-" in pair:
                a, b = pair.split("-", 1)
                if a.isdigit() and b.isdigit():
                    exons.append([int(a), int(b)])
        by_entrez[ent] = {
            "symbol": (row.get("gene_symbol") or "").strip(),
            "transcript_id": (row.get("transcript_id") or "").strip(),
            "chromosome": (row.get("chromosome") or "").strip(),
            "strand": (row.get("strand") or "+").strip(),
            "tx_start": int(row["tx_start"]) if (row.get("tx_start") or "").isdigit() else 0,
            "tx_end": int(row["tx_end"]) if (row.get("tx_end") or "").isdigit() else 0,
            "tss_bp": int(row["tss_bp"]) if (row.get("tss_bp") or "").isdigit() else 0,
            "cds_start": int(row["cds_start"]) if (row.get("cds_start") or "").isdigit() else None,
            "cds_end": int(row["cds_end"]) if (row.get("cds_end") or "").isdigit() else None,
            "exon_count": int(row.get("exon_count") or len(exons)),
            "clinvar_path_total": int(row.get("clinvar_path_total") or 0),
            "clinvar_abe": int(row.get("clinvar_abe") or 0),
            "clinvar_cbe": int(row.get("clinvar_cbe") or 0),
            "clinvar_prime": int(row.get("clinvar_prime") or 0),
            "clinvar_structural": int(row.get("clinvar_structural") or 0),
            "exons": exons,
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _dna_variants_and_cpgs_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load exact GRCh38 ClinVar pathogenic variants, LongevityMap alleles, and aging CpGs."""
    manifest = source_manifest()
    meta = manifest.get("dna_variants_and_cpgs")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        by_entrez[ent].append({
            "type": (row.get("record_type") or "").strip(),
            "id": (row.get("variant_id") or "").strip(),
            "rsid": (row.get("rsid") or "").strip(),
            "pos": int(row["pos_bp"]) if (row.get("pos_bp") or "").isdigit() else 0,
            "end": int(row["end_bp"]) if (row.get("end_bp") or "").isdigit() else 0,
            "ref": (row.get("ref_allele") or "").strip(),
            "alt": (row.get("alt_allele") or "").strip(),
            "label": (row.get("hgvs_or_label") or "").strip(),
            "edit_class": (row.get("edit_class") or "").strip(),
            "region": (row.get("region_class") or "distal").strip(),
            "tier": (row.get("evidence_tier") or "").strip(),
            "detail": (row.get("detail") or "").strip(),
            "source": (row.get("source") or "").strip(),
            "ref_link": (row.get("pmid_or_doi") or "").strip(),
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def _pan_tissue_somatic_clones_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load 6-tissue verified CC BY 4.0 normal aging human somatic clonal selection records."""
    manifest = source_manifest()
    meta = manifest.get("pan_tissue_somatic_clones")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        dc_raw = (row.get("donor_or_carrier_count") or "").strip()
        om_raw = (row.get("dnds_omega") or "").strip()
        qv_raw = (row.get("q_value") or "").strip()
        by_entrez[ent].append({
            "tissue": (row.get("tissue") or "").strip(),
            "tissue_label": (row.get("tissue_label") or "").strip(),
            "study": (row.get("study") or "").strip(),
            "doi": (row.get("doi") or "").strip(),
            "mut_count": int(row["mut_count"]) if (row.get("mut_count") or "").isdigit() else 0,
            "donor_or_carrier_count": int(dc_raw) if dc_raw.isdigit() else None,
            "dnds_omega": round(float(om_raw), 2) if om_raw else None,
            "q_value": float(qv_raw) if qv_raw else None,
            "positively_selected": row.get("positively_selected") == "1",
            "notes": (row.get("notes") or "").strip(),
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def _dna_regulatory_ccres_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load ENCODE SCREEN V3 GRCh38 cis-regulatory elements (PLS, pELS, dELS, CTCF) per HALO gene."""
    manifest = source_manifest()
    meta = manifest.get("dna_regulatory_ccres")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        ov_raw = (row.get("overlapping_markers") or "").strip()
        by_entrez[ent].append({
            "acc": (row.get("accession") or "").strip(),
            "cls": (row.get("ccre_class") or "").strip(),
            "ctcf": row.get("ctcf_bound") == "1",
            "start": int(row["start_bp"]) if (row.get("start_bp") or "").isdigit() else 0,
            "end": int(row["end_bp"]) if (row.get("end_bp") or "").isdigit() else 0,
            "rel_tss": int(row["rel_to_tss_bp"]) if (row.get("rel_to_tss_bp") or "").lstrip("-").isdigit() else 0,
            "ov": [x for x in ov_raw.split("|") if x] if ov_raw else [],
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def _dna_guide_designs_data() -> tuple[dict[tuple[str, str], dict], list[dict]]:
    """Load GRCh38 sequence-verified ABE/CBE/PE guide designs keyed by (entrez, variant_id)."""
    manifest = source_manifest()
    meta = manifest.get("dna_guide_designs")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_key: dict[tuple[str, str], dict] = {}
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        vid = (row.get("variant_id") or "").strip()
        if not ent or not vid:
            continue
        mode = (row.get("design_mode") or "").strip()
        wp = (row.get("edit_window_pos") or "").strip()
        bc = (row.get("bystander_count") or "").strip()
        nd = (row.get("pe_nick_distance_bp") or "").strip()
        gc_raw = (row.get("gc_pct") or "").strip()
        nc_raw = (row.get("candidate_guides") or "").strip()
        by_key[(ent, vid)] = {
            "goal": (row.get("edit_goal") or "").strip(),
            "mode": mode,
            "cas": (row.get("cas_enzyme") or "").strip(),
            "strand": (row.get("guide_strand") or "").strip(),
            "spacer": (row.get("spacer_20nt") or "").strip(),
            "pam": (row.get("pam") or "").strip(),
            "win_pos": int(wp) if wp.isdigit() else None,
            "bystanders": int(bc) if bc.isdigit() else None,
            "bystander_pos": [int(x) for x in (row.get("bystander_positions") or "").split(",") if x.isdigit()],
            "pe_nick": int(nd) if nd.isdigit() else None,
            "gc": float(gc_raw) if gc_raw else None,
            "poly_t": row.get("has_poly_t") == "1",
            "n_guides": int(nc_raw) if nc_raw.isdigit() else 0,
            "ctx": (row.get("context_31bp") or "").strip(),
        }
    return by_key, raw_rows


@lru_cache(maxsize=1)
def _genomic_regimes_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Constraint-Plasticity genomic regimes and uncapped ENCODE V3 cCRE counts keyed by entrez."""
    manifest = source_manifest()
    meta = manifest.get("genomic_regimes")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, dict] = {}
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        loeuf_raw = (row.get("gnomad_loeuf") or "").strip()
        by_entrez[ent] = {
            "regime": (row.get("regime") or "").strip(),
            "loeuf": float(loeuf_raw) if loeuf_raw else None,
            "ccre_uncapped": int(row.get("ccre_total_uncapped") or 0),
            "ccre_pls": int(row.get("ccre_pls") or 0),
            "ccre_pels": int(row.get("ccre_pels") or 0),
            "ccre_dels": int(row.get("ccre_dels") or 0),
            "ccre_ctcf": int(row.get("ccre_ctcf") or 0),
            "ccre_density_10kb": float(row.get("ccre_density_10kb") or 0.0),
            "in_closed_loop": row.get("in_closed_loop") == "1",
            "somatic_tissues": int(row.get("somatic_tissue_count") or 0),
            "is_cancer_driver": row.get("is_cancer_driver") == "1",
            "is_essential": row.get("is_essential") == "1",
            "reprog_any": row.get("reprog_any") == "1",
            "reprog_consensus": row.get("reprog_consensus") == "1",
            "crispri_sasp": (row.get("crispri_sasp_class") or "untested").strip(),
            "single_aav": row.get("single_aav_fit") == "1",
            "score": int(row.get("rejuvenation_score") or 0),
        }
    return by_entrez, raw_rows


@lru_cache(maxsize=1)
def _dna_epigenetic_guides_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load GRCh38 sequence-verified epigenetic & cis-regulatory sgRNAs keyed by entrez."""
    manifest = source_manifest()
    meta = manifest.get("dna_epigenetic_guides")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        by_entrez[ent].append({
            "target_id": (row.get("target_id") or "").strip(),
            "target_kind": (row.get("target_kind") or "").strip(),
            "element_class": (row.get("element_class") or "").strip(),
            "center_bp": int(row.get("target_center_bp") or 0),
            "modality": (row.get("modality") or "").strip(),
            "goal": (row.get("edit_goal") or "").strip(),
            "pam_class": (row.get("pam_class") or "").strip(),
            "strand": (row.get("guide_strand") or "").strip(),
            "spacer": (row.get("spacer_20nt") or "").strip(),
            "pam": (row.get("pam") or "").strip(),
            "cut_pos_bp": int(row.get("cut_pos_bp") or 0),
            "dist_bp": int(row.get("dist_to_target_bp") or 0),
            "gc": float(row.get("gc_pct") or 0.0),
            "poly_t": row.get("has_poly_t") == "1",
            "score": float(row.get("guide_score") or 0.0),
            "n_guides": int(row.get("candidate_guides") or 0),
            "oligo_fwd": (row.get("oligo_bsmbi_fwd") or "").strip(),
            "oligo_rev": (row.get("oligo_bsmbi_rev") or "").strip(),
            "annotation": (row.get("annotation") or "").strip(),
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def _dna_tf_motifs_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load JASPAR 2024 aging TF motifs across GRCh38 aging CpGs & ENCODE cCREs keyed by entrez."""
    manifest = source_manifest()
    meta = manifest.get("dna_tf_motifs")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        by_entrez[ent].append({
            "target_id": (row.get("target_id") or "").strip(),
            "matrix_id": (row.get("matrix_id") or "").strip(),
            "tf": (row.get("tf_name") or "").strip(),
            "halo_sym": (row.get("tf_halo_symbol") or "").strip(),
            "role": (row.get("tf_role") or "").strip(),
            "strand": (row.get("strand") or "").strip(),
            "rel_bp": int(row.get("rel_center_bp") or 0),
            "score": round(float(row.get("rel_score") or 0.0), 4),
            "seq": (row.get("matched_seq") or "").strip(),
            "ov_cpg": row.get("overlaps_cpg") == "1",
            "ov_guide": row.get("overlaps_guide") == "1",
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def _dna_3d_enhancer_links_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load ENCODE4 ENCODE-rE2G 3D organ-specific enhancer-to-gene links keyed by entrez."""
    manifest = source_manifest()
    meta = manifest.get("dna_3d_enhancer_links")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        organs = [x.strip() for x in (row.get("active_organs") or "").split(";") if x.strip()]
        byst = [x.strip() for x in (row.get("bystander_genes") or "").split(";") if x.strip()]
        byst_ess = [x.strip() for x in (row.get("bystander_essential") or "").split(";") if x.strip()]
        ccres = [x.strip() for x in (row.get("overlapping_ccre") or "").split(";") if x.strip()]
        by_entrez[ent].append({
            "id": (row.get("enhancer_id") or "").strip(),
            "start": int(row.get("start_bp") or 0),
            "end": int(row.get("end_bp") or 0),
            "cls": (row.get("enhancer_class") or "").strip(),
            "dist_tss": int(row.get("dist_to_tss_bp") or 0),
            "organs": organs,
            "score": round(float(row.get("max_re2g_score") or 0.0), 4),
            "abc": round(float(row.get("max_abc_score") or 0.0), 4),
            "contact": round(float(row.get("max_3d_contact") or 0.0), 5),
            "byst_n": int(row.get("bystander_count") or 0),
            "byst": byst[:6],
            "byst_ess": byst_ess,
            "ccre": ccres,
            "spec": (row.get("specificity_class") or "").strip(),
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def _dna_organ_enhancer_guides_data() -> tuple[dict[tuple[str, str], dict], list[dict]]:
    """Load GRCh38 sequence-verified CRISPR guides + BsmBI oligos for clean 1-organ 3D enhancers."""
    manifest = source_manifest()
    meta = manifest.get("dna_organ_enhancer_guides")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_key: dict[tuple[str, str], dict] = {}
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        eid = (row.get("enhancer_id") or "").strip()
        if not ent or not eid:
            continue
        by_key[(ent, eid)] = {
            "organ": (row.get("organ") or "").strip(),
            "pam_class": (row.get("pam_class") or "").strip(),
            "strand": (row.get("guide_strand") or "").strip(),
            "spacer": (row.get("spacer_20nt") or "").strip(),
            "pam": (row.get("pam") or "").strip(),
            "cut_bp": int(row.get("cut_pos_bp") or 0),
            "dist_bp": int(row.get("dist_to_center_bp") or 0),
            "gc": float(row.get("gc_pct") or 0.0),
            "poly_t": row.get("has_poly_t") == "1",
            "seed_clean": row.get("seed_clean") == "1",
            "score": float(row.get("guide_score") or 0.0),
            "n_guides": int(row.get("candidate_guides") or 0),
            "oligo_fwd": (row.get("oligo_bsmbi_fwd") or "").strip(),
            "oligo_rev": (row.get("oligo_bsmbi_rev") or "").strip(),
            "tfs": [x.strip() for x in (row.get("top_jaspar_tfs") or "").split(";") if x.strip()],
        }
    return by_key, raw_rows


@lru_cache(maxsize=1)
def _dna_causal_cpg_clocks_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load Ying 2024 EWMR causal epigenetic clock CpGs (DamAge, AdaptAge, CausAge) keyed by HALO entrez."""
    manifest = source_manifest()
    meta = manifest.get("dna_causal_cpg_clocks")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("halo_entrez") or "").strip()
        if not ent:
            continue
        dc = row.get("damage_coef") or ""
        ac = row.get("adapt_coef") or ""
        cc = row.get("causage_coef") or ""
        by_entrez[ent].append({
            "probe": (row.get("probe_id") or "").strip(),
            "pos": int(row["pos_bp"]) if (row.get("pos_bp") or "").isdigit() else 0,
            "cls": (row.get("causal_class") or "").strip(),
            "dam": round(float(dc), 4) if dc else None,
            "adapt": round(float(ac), 4) if ac else None,
            "caus": round(float(cc), 4) if cc else None,
            "dir": (row.get("epigenetic_edit_direction") or "").strip(),
            "spacer": (row.get("guide_spacer") or "").strip(),
            "pam": (row.get("guide_pam") or "").strip(),
            "oligo_fwd": (row.get("oligo_bsmbi_fwd") or "").strip(),
            "oligo_rev": (row.get("oligo_bsmbi_rev") or "").strip(),
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def _dna_crispri_enhancers_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load ENCODE4 experimental CRISPRi enhancer-to-gene perturbation ground truth keyed by HALO entrez."""
    manifest = source_manifest()
    meta = manifest.get("dna_crispri_enhancers")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        eff_raw = (row.get("effect_size_pct") or "").strip()
        by_entrez[ent].append({
            "start": int(row["start_bp"]),
            "end": int(row["end_bp"]),
            "cell": (row.get("cell_type") or "").strip(),
            "ds": (row.get("dataset") or "").strip(),
            "ref": (row.get("reference") or "").strip(),
            "eff": round(float(eff_raw), 1) if eff_raw else None,
            "padj": (row.get("p_adj") or "").strip(),
            "sig": row.get("significant") == "1",
            "reg": row.get("regulated") == "1",
            "dist": int(row["distance_to_tss_bp"]) if (row.get("distance_to_tss_bp") or "").lstrip("-").isdigit() else 0,
            "re2g": [x for x in (row.get("overlapping_re2g_id") or "").split(";") if x],
            "ccre": (row.get("overlapping_ccre") or "").strip(),
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def _human_aging_splicing_data() -> tuple[dict[str, list[dict]], list[dict]]:
    """Load GTEx v8 age-altered alternative splicing events (García-Pérez 2023 Cell Genomics) keyed by HALO entrez."""
    manifest = source_manifest()
    meta = manifest.get("human_aging_splicing")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_entrez: dict[str, list[dict]] = defaultdict(list)
    for row in raw_rows:
        ent = (row.get("entrez") or "").strip()
        if not ent:
            continue
        by_entrez[ent].append({
            "ev": (row.get("event_id") or "").strip(),
            "type": (row.get("event_type") or "").strip(),
            "label": (row.get("event_label") or "").strip(),
            "start": int(row["start_bp"]) if (row.get("start_bp") or "").isdigit() else 0,
            "end": int(row["end_bp"]) if (row.get("end_bp") or "").isdigit() else 0,
            "n_ds": int(row["age_altered_tissues"]) if (row.get("age_altered_tissues") or "").isdigit() else 0,
            "n_in": int(row["spliced_in_tissues"]) if (row.get("spliced_in_tissues") or "").isdigit() else 0,
            "n_out": int(row["spliced_out_tissues"]) if (row.get("spliced_out_tissues") or "").isdigit() else 0,
            "n_as": int(row["tissues_alternatively_spliced"]) if (row.get("tissues_alternatively_spliced") or "").isdigit() else 0,
            "dir": (row.get("direction_with_age") or "").strip(),
        })
    return dict(by_entrez), raw_rows


@lru_cache(maxsize=1)
def dna_loci_index() -> dict[str, dict]:
    """Build compact symbol-keyed GRCh38 exon + variant/CpG + ENCODE cCRE + guide + epigenetic + TF motif + 3D enhancer + CRISPRi + splicing map."""
    loci_map, _ = _gene_exon_loci_data()
    sites_map, _ = _dna_variants_and_cpgs_data()
    ccres_map, _ = _dna_regulatory_ccres_data()
    guides_map, _ = _dna_guide_designs_data()
    epi_map, _ = _dna_epigenetic_guides_data()
    tf_map, _ = _dna_tf_motifs_data()
    enh3d_map, _ = _dna_3d_enhancer_links_data()
    org_guide_map, _ = _dna_organ_enhancer_guides_data()
    causal_cpg_map, _ = _dna_causal_cpg_clocks_data()
    crispri_map, _ = _dna_crispri_enhancers_data()
    splicing_map, _ = _human_aging_splicing_data()
    out: dict[str, dict] = {}
    type_order = {"clinvar_pathogenic": 0, "longevity_variant": 1, "aging_cpg": 2}
    for ent, loc in loci_map.items():
        sym = loc["symbol"]
        if not sym:
            continue
        raw_sites = list(sites_map.get(ent) or [])
        sites: list[dict] = []
        for s in raw_sites:
            g = guides_map.get((ent, s["id"]))
            sites.append({**s, "guide": g} if g else dict(s))
        sites.sort(
            key=lambda s: (
                0 if (sym == "LMNA" and "c.1824C>T" in s["label"]) else 1,
                type_order.get(s["type"], 9),
                0 if s["region"] == "promoter_2kb" else 1,
                s["pos"],
                s["id"],
            )
        )
        out[sym] = {
            "transcript_id": loc["transcript_id"],
            "chromosome": loc["chromosome"],
            "strand": loc["strand"],
            "tx_start": loc["tx_start"],
            "tx_end": loc["tx_end"],
            "tss_bp": loc["tss_bp"],
            "cds_start": loc["cds_start"],
            "cds_end": loc["cds_end"],
            "exon_count": loc["exon_count"],
            "exons": loc["exons"],
            "clinvar_path_total": loc["clinvar_path_total"],
            "clinvar_abe": loc["clinvar_abe"],
            "clinvar_cbe": loc["clinvar_cbe"],
            "clinvar_prime": loc["clinvar_prime"],
            "clinvar_structural": loc["clinvar_structural"],
            "sites": sites,
            "ccres": ccres_map.get(ent, []),
            "epigenetic_guides": epi_map.get(ent, []),
            "tf_motifs": tf_map.get(ent, []),
            "enhancer_links_3d": [
                {**enh, "guide": org_guide_map[(ent, enh["id"])]}
                if (ent, enh["id"]) in org_guide_map
                else dict(enh)
                for enh in (enh3d_map.get(ent) or [])
            ],
            "causal_cpgs": causal_cpg_map.get(ent, []),
            "crispri_enhancers": [
                h for h in (crispri_map.get(ent) or []) if h["reg"] or h["sig"]
            ] + [
                h for h in (crispri_map.get(ent) or []) if not (h["reg"] or h["sig"])
            ][:6],
            "aging_splicing": splicing_map.get(ent, []),
        }
    return out


@lru_cache(maxsize=1)
def _mtdna_genetics_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Chong 2022 eLife & Gupta 2023 Nature (CC BY 4.0) nuclear genetic control of human mtDNA."""
    manifest = source_manifest()
    meta = manifest.get("mtdna_genetics")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        traits = [t.strip() for t in (row.get("gupta_traits") or "").split(";") if t.strip()]
        by_symbol[sym] = {
            "in_chong_gwas": row.get("in_chong_gwas") == "1",
            "in_chong_exwas": row.get("in_chong_exwas") == "1",
            "in_gupta_heteroplasmy": row.get("in_gupta_heteroplasmy") == "1",
            "exwas_carriers": int(row["exwas_carriers"]) if (row.get("exwas_carriers") or "").strip().isdigit() else None,
            "exwas_beta": round(float(row["exwas_beta"]), 4) if (row.get("exwas_beta") or "").strip() else None,
            "exwas_p": float(row["exwas_p"]) if (row.get("exwas_p") or "").strip() else None,
            "gwas_p": float(row["gwas_p"]) if (row.get("gwas_p") or "").strip() else None,
            "mtdna_effect": (row.get("mtdna_effect") or "").strip() or "gwas_or_heteroplasmy_locus",
            "gupta_traits": traits,
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _somatic_tissue_mutations_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Coorens et al. (Nature 2025, CC BY 4.0) normal human aging gastric epithelium somatic mutations."""
    manifest = source_manifest()
    meta = manifest.get("somatic_tissue_mutations")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        mtypes: dict[str, int] = {}
        for part in (row.get("mutation_types") or "").split(";"):
            if ":" in part:
                k, v = part.split(":", 1)
                if v.strip().isdigit():
                    mtypes[k.strip()] = int(v.strip())
        by_symbol[sym] = {
            "organ": (row.get("organ") or "").strip() or "normal_gastric_epithelium",
            "in_targeted_panel": row.get("in_targeted_panel") == "1",
            "somatic_mut_count": int(row.get("somatic_mut_count") or 0),
            "donor_count": int(row.get("donor_count") or 0),
            "mutation_types": mtypes,
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _mammal_somatic_rates_data() -> tuple[list[dict], list[dict]]:
    """Load Cagan et al. (Nature 2022, CC BY 4.0) cross-mammal somatic DNA mutation rates."""
    manifest = source_manifest()
    meta = manifest.get("mammal_somatic_rates")
    if not meta:
        return [], []
    raw_rows = list(source_rows(meta, "\t"))
    parsed: list[dict] = []
    for row in raw_rows:
        sp = (row.get("species") or "").strip()
        if not sp:
            continue
        parsed.append({
            "species": sp,
            "sbs_per_genome_per_year": round(float(row["sbs_per_genome_per_year"]), 2) if (row.get("sbs_per_genome_per_year") or "").strip() else 0.0,
            "adult_mass_g": round(float(row["adult_mass_g"]), 1) if (row.get("adult_mass_g") or "").strip() else None,
            "max_longevity_yr": round(float(row["max_longevity_yr"]), 1) if (row.get("max_longevity_yr") or "").strip() else None,
            "lifespan_80_yr": round(float(row["lifespan_80_yr"]), 2) if (row.get("lifespan_80_yr") or "").strip() else None,
            "end_of_lifespan_burden": int(round(float(row["end_of_lifespan_burden"]))) if (row.get("end_of_lifespan_burden") or "").strip() else None,
        })
    parsed.sort(key=lambda r: r["sbs_per_genome_per_year"])
    return parsed, raw_rows


@lru_cache(maxsize=1)
def _transient_reprogramming_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Sarkar et al. (Nature Communications 2020, CC BY 4.0) transient human OSKMLN cell reset."""
    manifest = source_manifest()
    meta = manifest.get("transient_reprogramming")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        raw_ct = (row.get("cell_types") or "").strip().lower()
        if raw_ct == "both":
            cts = ["fibroblast", "endothelial"]
        else:
            cts = [c.strip() for c in raw_ct.split(";") if c.strip()]
        by_symbol[sym] = {
            "cell_types": cts,
            "fibroblast_ratio": round(float(row["fibroblast_ratio"]), 3) if (row.get("fibroblast_ratio") or "").strip() else None,
            "fibroblast_p": float(row["fibroblast_p"]) if (row.get("fibroblast_p") or "").strip() else None,
            "fibroblast_rejuv_overlap": row.get("fibroblast_rejuv_overlap") == "1",
            "endothelial_ratio": round(float(row["endothelial_ratio"]), 3) if (row.get("endothelial_ratio") or "").strip() else None,
            "endothelial_p": float(row["endothelial_p"]) if (row.get("endothelial_p") or "").strip() else None,
            "endothelial_rejuv_overlap": row.get("endothelial_rejuv_overlap") == "1",
            "reprog_direction": (row.get("reprog_direction") or "").strip() or "mixed",
        }
    return by_symbol, raw_rows


@lru_cache(maxsize=1)
def _mammal_longevity_evolution_data() -> tuple[dict[str, dict], list[dict]]:
    """Load Kowalczyk et al. (eLife 2020, CC BY 4.0) 61-mammal longevity DNA evolutionary rates."""
    manifest = source_manifest()
    meta = manifest.get("mammal_longevity_evolution")
    if not meta:
        return {}, []
    raw_rows = list(source_rows(meta, "\t"))
    by_symbol: dict[str, dict] = {}
    for row in raw_rows:
        sym = (row.get("gene_symbol") or "").strip().upper()
        if not sym:
            continue
        by_symbol[sym] = {
            "rho_3l": round(float(row["rho_3l"]), 4) if (row.get("rho_3l") or "").strip() else None,
            "p_3l": float(row["p_3l"]) if (row.get("p_3l") or "").strip() else None,
            "padj_3l": round(float(row["padj_3l"]), 4) if (row.get("padj_3l") or "").strip() else None,
            "dir_3l": (row.get("dir_3l") or "").strip() or None,
            "rho_ell": round(float(row["rho_ell"]), 4) if (row.get("rho_ell") or "").strip() else None,
            "p_ell": float(row["p_ell"]) if (row.get("p_ell") or "").strip() else None,
            "padj_ell": round(float(row["padj_ell"]), 4) if (row.get("padj_ell") or "").strip() else None,
            "dir_ell": (row.get("dir_ell") or "").strip() or None,
            "evolution_class": (row.get("evolution_class") or "").strip() or "constrained_long_lived",
            "min_p": float(row["min_p"]) if (row.get("min_p") or "").strip() else None,
        }
    return by_symbol, raw_rows


def _compute_exercise_concordance(lincs_rec: dict, mm_sets: dict[str, set[str]]) -> dict:
    up_set = set(lincs_rec["up_genes"])
    dn_set = set(lincs_rec["down_genes"])
    tr_conc = len(up_set & mm_sets["tr_up"]) + len(dn_set & mm_sets["tr_down"])
    tr_disc = len(up_set & mm_sets["tr_down"]) + len(dn_set & mm_sets["tr_up"])
    tr_net = tr_conc - tr_disc
    in_rev = len(up_set & mm_sets["in_down"]) + len(dn_set & mm_sets["in_up"])
    in_mim = len(up_set & mm_sets["in_up"]) + len(dn_set & mm_sets["in_down"])
    in_net = in_rev - in_mim
    if in_net <= -4:
        flag = "disuse_mimetic"
    elif (tr_net >= 6 and in_net >= 0) or (in_net >= 5 and tr_net >= 0):
        flag = "exercise_mimetic"
    elif tr_net <= -6:
        flag = "opposes_training"
    else:
        flag = "neutral"
    return {
        "tr_concordant": tr_conc,
        "tr_discordant": tr_disc,
        "tr_net": tr_net,
        "in_reverses": in_rev,
        "in_mimics": in_mim,
        "in_net": in_net,
        "flag": flag,
    }


def _lookup_pv(idx: dict, compound_name: str) -> dict | None:
    pv_map = idx.get("drug_pharmacovigilance") or {}
    key = _canonical_compound_key(compound_name)
    if key in pv_map:
        return pv_map[key]
    alt = _PV_SYNONYMS.get(key)
    if alt and alt in pv_map:
        return pv_map[alt]
    return None


def _shared_faers(pv_a: dict | None, pv_b: dict | None) -> list[str]:
    if not pv_a or not pv_b:
        return []
    set_a = {e["name"].lower(): e["name"] for e in (pv_a.get("top_faers_events") or ())}
    set_b = {e["name"].lower() for e in (pv_b.get("top_faers_events") or ())}
    return sorted(set_a[k] for k in (set(set_a) & set_b))


def _shared_pk_genes(pv_a: dict | None, pv_b: dict | None) -> list[str]:
    if not pv_a or not pv_b:
        return []
    pk_a = {g for g in (pv_a.get("pgx_genes") or ()) if g.startswith(_PK_ADME_PREFIXES)}
    pk_b = {g for g in (pv_b.get("pgx_genes") or ()) if g.startswith(_PK_ADME_PREFIXES)}
    return sorted(pk_a & pk_b)


def _compact_pv(pv: dict | None) -> dict | None:
    if not pv:
        return None
    return {
        "chembl_id": pv["chembl_id"],
        "withdrawn": pv["withdrawn"],
        "black_box_warning": pv["black_box_warning"],
        "toxicity_classes": pv["toxicity_classes"][:4],
        "faers_total_signals": pv["faers_total_signals"],
        "top_faers_events": pv["top_faers_events"][:5],
        "pgx_variant_count": pv["pgx_variant_count"],
        "pgx_genes": pv["pgx_genes"][:10],
    }


def _build_lincs_lookup(idx: dict) -> dict[str, dict]:
    lookup: dict[str, dict] = {}
    for key, rec in (idx.get("lincs_l1000_drugs") or {}).items():
        lookup[key] = rec
        for alt in rec.get("alt_keys") or ():
            lookup[alt] = rec
        lk = _canonical_compound_key(rec["lincs_name"])
        lookup.setdefault(lk, rec)
    return lookup


def _score_lincs_bidirectional(lincs_rec: dict, up_syms: set[str], down_syms: set[str]) -> dict:
    up_set = set(lincs_rec["up_genes"])
    dn_set = set(lincs_rec["down_genes"])
    rev_up = sorted(up_syms & dn_set)
    rev_dn = sorted(down_syms & up_set)
    agg_up = sorted(up_syms & up_set)
    agg_dn = sorted(down_syms & dn_set)
    tot_rev = len(rev_up) + len(rev_dn)
    tot_agg = len(agg_up) + len(agg_dn)
    net = tot_rev - tot_agg
    if net >= 2 or (tot_rev >= 2 and tot_agg == 0):
        conc = "confirmed"
    elif net <= -2:
        conc = "divergent"
    elif tot_rev + tot_agg > 0:
        conc = "mixed"
    else:
        conc = "no_overlap"
    return {
        "lincs_name": lincs_rec["lincs_name"],
        "reverses_up": rev_up,
        "reverses_down": rev_dn,
        "aggravates_up": agg_up,
        "aggravates_down": agg_dn,
        "total_reversed": tot_rev,
        "total_aggravated": tot_agg,
        "net_reversal": net,
        "senmayo_net": lincs_rec["senmayo_net"],
        "reverses_organs": lincs_rec["reverses_organs"],
        "aggravates_organs": lincs_rec["aggravates_organs"],
        "concordance": conc,
    }


def _compute_organ_aging_profile(state_by_sym: dict[str, str], organ_sigs: dict[str, dict]) -> list[dict]:
    out: list[dict] = []
    for org in _GTEX_AGING_ORGANS:
        sig = organ_sigs.get(org)
        if not sig:
            continue
        rev: list[str] = []
        agg: list[str] = []
        for sym in sig.get("up", ()):
            st = state_by_sym.get(sym)
            if st == "decreased":
                rev.append(sym)
            elif st == "increased":
                agg.append(sym)
        for sym in sig.get("down", ()):
            st = state_by_sym.get(sym)
            if st == "increased":
                rev.append(sym)
            elif st == "decreased":
                agg.append(sym)
        if not rev and not agg:
            continue
        rev.sort()
        agg.sort()
        out.append({
            "organ": org,
            "reversed": len(rev),
            "aggravated": len(agg),
            "net": len(rev) - len(agg),
            "reversed_genes": rev[:8],
            "aggravated_genes": agg[:8],
        })
    out.sort(key=lambda r: (-r["net"], -r["reversed"], r["organ"]))
    return out


@lru_cache(maxsize=1)
def _signor_rows() -> tuple[list[dict], list[dict]]:
    manifest = source_manifest()
    meta = manifest.get("signor")
    if not meta:
        return [], []
    ppi: list[dict] = []
    chem: list[dict] = []
    for row in source_rows(meta, "\t"):
        if row["type_a"] == "protein":
            ppi.append(row)
        else:
            chem.append(row)
    return ppi, chem


_STAGE_RANK = {
    "APPROVAL": 7,
    "PHASE_4": 6,
    "PHASE_3": 5,
    "PHASE_2_3": 4,
    "PHASE_2": 3,
    "PHASE_1_2": 2,
    "PHASE_1": 1,
}

_CRITICAL_CELL_TYPES = (
    ("platelets", "Platelets"),
    ("cardiomyocytes", "Cardiomyocytes"),
    ("brain_neurons", "Brain neurons"),
    ("hepatocytes", "Hepatocytes"),
)


def _format_drugage(da: dict | None) -> dict | None:
    if not da:
        return None
    return {
        "name": da["name"],
        "assays": da["assays"],
        "significant_increases": da["significant_increases"],
        "max_avg_change_percent": da["max_avg_change_percent"],
        "species": da["species"],
        "itp": da["itp"],
        "itp_cohorts": da["itp_cohorts"],
        "itp_sig_increases": da["itp_sig_increases"],
        "itp_sig_decreases": da["itp_sig_decreases"],
        "itp_male_best_pct": da["itp_male_best_pct"],
        "itp_female_best_pct": da["itp_female_best_pct"],
        "itp_verdict": da["itp_verdict"],
    }


def _build_clinical_drugs(
    entities: dict,
    entrez_to_eid: dict[str, str],
) -> list[dict]:
    """Build directional clinical drug registry from Open Targets / ChEMBL MoA, tractability and indication sources."""
    manifest = source_manifest()
    moa_meta = manifest.get("drug_moa")
    if not moa_meta:
        return []

    chembl_by_name: dict[str, str] = {}
    ot_meta = manifest.get("opentargets")
    if ot_meta:
        for row in source_rows(ot_meta, "\t"):
            raw_drugs = row.get("top_clinical_drugs") or ""
            if not raw_drugs:
                continue
            for m in re.finditer(r"([^|]+?)\[([^|\]]+)\|([^\]]+)\]", raw_drugs):
                nm = m.group(1).strip().upper()
                if nm and nm not in chembl_by_name:
                    chembl_by_name[nm] = m.group(3).strip()

    non_onc_drugs: set[str] = set()
    onc_only_drugs: set[str] = set()
    ci_meta = manifest.get("clinical_indications")
    if ci_meta:
        for row in source_rows(ci_meta, "\t"):
            for item in (row.get("top_non_oncology_drugs") or "").split("|"):
                item = item.strip()
                if not item:
                    continue
                m = re.match(r"^(.+?)\(([^)]+)\)$", item)
                non_onc_drugs.add((m.group(1) if m else item).strip().upper())
            for item in (row.get("top_oncology_only_drugs") or "").split("|"):
                item = item.strip()
                if not item:
                    continue
                m = re.match(r"^(.+?)\(([^)]+)\)$", item)
                onc_only_drugs.add((m.group(1) if m else item).strip().upper())

    drugage = _drugage_index()
    canon = _compound_canon_map()

    grouped: dict[str, list[dict]] = defaultdict(list)
    seen_target_keys: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for row in source_rows(moa_meta, "\t"):
        entrez = row["entrez"]
        gid = entrez_to_eid.get(entrez)
        if not gid:
            continue
        sym = entities[gid]["label"]
        for col, polarity in (("top_inhibitors", "inhibits"), ("top_agonists", "activates")):
            for item in _parse_moa_drugs(row.get(col, "")):
                nm_upper = item["name"].strip().upper()
                if not nm_upper:
                    continue
                tkey = (entrez, polarity)
                if tkey in seen_target_keys[nm_upper]:
                    continue
                seen_target_keys[nm_upper].add(tkey)
                grouped[nm_upper].append({
                    "gene_id": gid,
                    "symbol": sym,
                    "entrez": entrez,
                    "polarity": polarity,
                    "action_type": item["action"],
                    "stage": item["stage"],
                })

    clinical_drugs: list[dict] = []
    for nm_upper, targets in grouped.items():
        targets.sort(key=lambda t: (t["symbol"], t["entrez"], t["polarity"]))
        max_stage = max(
            (t["stage"] for t in targets),
            key=lambda s: (_STAGE_RANK.get(s, 0), s),
        )
        if nm_upper in non_onc_drugs:
            scope = "non_oncology_approved" if max_stage in ("APPROVAL", "PHASE_4") else "non_oncology_clinical"
        elif nm_upper in onc_only_drugs:
            scope = "oncology_only"
        else:
            scope = "unspecified"
        non_oncology = scope in ("non_oncology_approved", "non_oncology_clinical")
        comp_key = canon.get(nm_upper.casefold(), nm_upper.casefold())
        clinical_drugs.append({
            "compound": nm_upper,
            "chembl_id": chembl_by_name.get(nm_upper, ""),
            "max_stage": max_stage,
            "indication_scope": scope,
            "non_oncology": non_oncology,
            "drugage": _format_drugage(drugage.get(comp_key)),
            "targets": targets,
        })

    clinical_drugs.sort(
        key=lambda r: (
            not r["non_oncology"],
            -_STAGE_RANK.get(r["max_stage"], 0),
            -len(r["targets"]),
            r["compound"],
        )
    )
    return clinical_drugs


def _build_signor_layers(
    entities: dict,
    entrez_to_eid: dict[str, str],
    biogrid_pairs: dict[tuple[str, str], dict],
    cellage_effect: dict[str, str | None],
) -> tuple[list[dict], list[dict]]:
    ppi_rows, chem_rows = _signor_rows()
    drugage = _drugage_index()
    canon = _compound_canon_map()

    grouped_ppi: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in ppi_rows:
        ea, eb = row["entrez_a"], row["entrez_b"]
        if ea in entrez_to_eid and eb in entrez_to_eid and ea != eb:
            grouped_ppi[(ea, eb)].append(row)

    causal_interactions = []
    for (ea, eb), rows in grouped_ppi.items():
        id_a, id_b = entrez_to_eid[ea], entrez_to_eid[eb]
        sym_a, sym_b = entities[id_a]["label"], entities[id_b]["label"]
        polarities = {_signor_polarity(r["effect"]) for r in rows}
        effects = sorted({r["effect"] for r in rows if r["effect"]})
        mechanisms = sorted({r["mechanism"] for r in rows if r["mechanism"]})
        residues = sorted({r["residue"] for r in rows if r["residue"]})
        pmids = sorted({r["pmid"] for r in rows if r["pmid"]}, key=int)
        signor_ids = sorted({r["signor_id"] for r in rows if r["signor_id"]})
        direct = any(r["direct"] == "YES" for r in rows)
        bg = biogrid_pairs.get((min(id_a, id_b), max(id_a, id_b)))
        causal_interactions.append({
            "from": sym_a,
            "to": sym_b,
            "from_id": id_a,
            "to_id": id_b,
            "from_entrez": ea,
            "to_entrez": eb,
            "polarity": _collapse_polarity(polarities),
            "effects": effects,
            "mechanisms": mechanisms,
            "residues": residues,
            "direct": direct,
            "records": len(rows),
            "pmids": pmids,
            "signor_ids": signor_ids,
            "in_biogrid": bool(bg),
            "biogrid_relation_id": bg["id"] if bg else None,
            "senescence_effects": [cellage_effect.get(id_a), cellage_effect.get(id_b)],
        })
    causal_interactions.sort(
        key=lambda r: (not r["direct"], -len(r["pmids"]), -r["records"], r["from"], r["to"])
    )

    grouped_chem: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in chem_rows:
        eb = row["entrez_b"]
        if eb not in entrez_to_eid:
            continue
        comp_key = canon.get(row["entity_a"].casefold(), row["entity_a"].casefold())
        grouped_chem[(comp_key, eb)].append(row)

    chemical_modulators = []
    for (comp_key, eb), rows in grouped_chem.items():
        gid = entrez_to_eid[eb]
        polarities = {_signor_polarity(r["effect"]) for r in rows}
        effects = sorted({r["effect"] for r in rows if r["effect"]})
        mechanisms = sorted({r["mechanism"] for r in rows if r["mechanism"]})
        pmids = sorted({r["pmid"] for r in rows if r["pmid"]}, key=int)
        direct = any(r["direct"] == "YES" for r in rows)
        da = drugage.get(comp_key)
        chemical_modulators.append({
            "compound": rows[0]["entity_a"],
            "db": rows[0]["db_a"],
            "compound_id": rows[0]["id_a"],
            "gene": entities[gid]["label"],
            "gene_id": gid,
            "entrez": eb,
            "polarity": _collapse_polarity(polarities),
            "effects": effects,
            "mechanisms": mechanisms,
            "direct": direct,
            "records": len(rows),
            "pmids": pmids,
            "drugage": _format_drugage(da),
        })
    chemical_modulators.sort(
        key=lambda r: (r["drugage"] is None, not r["direct"], -len(r["pmids"]), r["compound"].casefold(), r["gene"])
    )
    return causal_interactions, chemical_modulators


def _collapse(values: set[str]) -> str | None:
    if not values:
        return None
    if len(values) == 1:
        return next(iter(values))
    return "Mixed"


def _context_match(c_a: str | None, c_b: str | None) -> str:
    if c_a == "No" and c_b == "No":
        return "both_non_cancer"
    if c_a == "Yes" and c_b == "Yes":
        return "both_cancer"
    if c_a in ("Yes", "No", "Mixed") and c_b in ("Yes", "No", "Mixed"):
        return "mixed"
    return "incomplete"


def _pair_category(eff_a: str | None, eff_b: str | None, has_genage_a: bool, has_genage_b: bool) -> str:
    if eff_a and eff_b:
        if {eff_a, eff_b} == {"Induces", "Inhibits"}:
            return "opposing"
        if eff_a == eff_b and eff_a in ("Induces", "Inhibits"):
            return "concordant"
        return "unclear"
    if (eff_a and has_genage_b) or (eff_b and has_genage_a):
        return "genage_gap"
    if has_genage_a and has_genage_b:
        return "genage_pair"
    return "unclear"


def _event_locations(reactions: dict) -> dict[str, dict]:
    by_event: dict[str, dict] = {}
    for diagram_id in sorted(reactions):
        for row in reactions[diagram_id]:
            event_id = row.get("reactome")
            if event_id and event_id not in by_event:
                entry = {
                    "id": event_id,
                    "name": row["name"],
                    "diagram": diagram_id,
                    "glyph": row["glyph"],
                }
                for key in ("catalysts", "stimulators", "inhibitors"):
                    if row.get(key):
                        entry[key] = row[key]
                by_event[event_id] = entry
    return by_event


def _extract_layers(entities: dict, relations: list[dict]):
    genes = {eid: e for eid, e in entities.items() if e["type"] == "Gene"}
    entrez_to_eid = {e["ids"]["entrez"]: eid for eid, e in genes.items() if e.get("ids", {}).get("entrez")}

    genage_basis: dict[str, str] = {}
    genage_url: dict[str, str] = {}
    cellage_rows: dict[str, list[dict]] = defaultdict(list)
    biogrid_pairs: dict[tuple[str, str], dict] = {}
    biogrid_adj: dict[str, set[str]] = defaultdict(set)

    for rel in relations:
        method = rel.get("extraction_method")
        if method == "genage_release":
            ev = rel["evidence"][0]
            genage_basis[rel["from"]] = ev.get("inclusion_basis", "")
            genage_url[rel["from"]] = ev.get("url", "")
        elif method == "cellage_release":
            for ev in rel["evidence"]:
                cellage_rows[rel["from"]].append({"relation_id": rel["id"], **ev})
        elif method == "biogrid_release":
            a, b = sorted((rel["from"], rel["to"]))
            biogrid_pairs[(a, b)] = rel
            biogrid_adj[a].add(b)
            biogrid_adj[b].add(a)

    return genes, entrez_to_eid, genage_basis, genage_url, cellage_rows, biogrid_pairs, biogrid_adj


def cross_source_index(entities: dict, relations: list[dict]) -> dict:
    """Join GenAge, CellAge, BioGRID and Reactome by NCBI Gene ID and PMID."""
    pathways_data, reactions_data, gene_events_data, figures_data, _ = _reactome_bundle()
    manifest = source_manifest()
    genes, entrez_to_eid, genage_basis, _, cellage_rows, biogrid_pairs, biogrid_adj = _extract_layers(
        entities, relations
    )

    pathway_names = {pw["id"]: pw["name"] for pw in pathways_data["pathways"]}
    processes = sorted(
        [{"id": pid, "name": pathway_names[pid]} for pid in pathways_data["topics"]],
        key=lambda row: row["name"],
    )

    gene_processes: dict[str, set[str]] = defaultdict(set)
    for pw in pathways_data["pathways"]:
        for entrez in pw["genes"]:
            eid = entrez_to_eid.get(entrez)
            if eid:
                gene_processes[eid].update(pw["topics"])

    event_info = _event_locations(reactions_data)
    event_genes: dict[str, set[str]] = defaultdict(set)
    gene_reaction_count: Counter[str] = Counter()
    for event_id, assigned in gene_events_data["events"].items():
        for entrez in assigned:
            eid = entrez_to_eid.get(entrez)
            if eid:
                event_genes[event_id].add(eid)
                gene_reaction_count[eid] += 1

    gene_profiles: dict[str, dict] = {}
    cellage_effect: dict[str, str | None] = {}
    cellage_cancer: dict[str, str | None] = {}
    cellage_pmids: dict[str, set[str]] = defaultdict(set)

    for eid, gene in sorted(genes.items(), key=lambda item: item[1]["label"]):
        entrez = gene.get("ids", {}).get("entrez")
        if not entrez:
            continue
        obs = cellage_rows.get(eid, [])
        eff = _collapse({row["reported_effect"] for row in obs if row.get("reported_effect")})
        cancer = _collapse({row["cancer_cell"] for row in obs if row.get("cancer_cell")})
        types = sorted({row["senescence_type"] for row in obs if row.get("senescence_type")})
        cellage_effect[eid] = eff
        cellage_cancer[eid] = cancer
        for row in obs:
            if row.get("pmid"):
                cellage_pmids[eid].add(row["pmid"])
        gene_profiles[entrez] = {
            "id": eid,
            "symbol": gene["label"],
            "genage_basis": genage_basis.get(eid),
            "cellage_effect": eff,
            "cellage_cancer": cancer,
            "cellage_types": types,
            "processes": sorted(gene_processes.get(eid, set())),
            "reaction_count": gene_reaction_count[eid],
            "biogrid_partners": len(biogrid_adj.get(eid, set())),
        }

    shared_reactions_by_pair: dict[tuple[str, str], set[str]] = defaultdict(set)
    for event_id, members in event_genes.items():
        ordered = sorted(members)
        for i, first in enumerate(ordered):
            for second in ordered[i + 1 :]:
                shared_reactions_by_pair[(first, second)].add(event_id)

    reaction_pairs = []
    used_events: set[str] = set()
    for pair_key, event_ids in shared_reactions_by_pair.items():
        rel = biogrid_pairs.get(pair_key)
        if not rel:
            continue
        a, b = sorted(pair_key, key=lambda eid: entities[eid]["label"])
        ea, eb = cellage_effect.get(a), cellage_effect.get(b)
        ca, cb = cellage_cancer.get(a), cellage_cancer.get(b)
        evidence = rel["evidence"]
        pmids = {row["pmid"] for row in evidence if row.get("pmid")}
        shared_pmids = sorted(pmids & (cellage_pmids.get(a, set()) | cellage_pmids.get(b, set())))
        methods = sorted({row["experimental_method"] for row in evidence if row.get("experimental_method")})
        low_tp = sum("Low Throughput" in (row.get("throughput") or "") for row in evidence)
        rxns = [ev for ev in sorted(event_ids) if ev in event_info]
        used_events.update(rxns)
        reaction_pairs.append({
            "relation_id": rel["id"],
            "genes": [entities[a]["label"], entities[b]["label"]],
            "entrez": [entities[a]["ids"]["entrez"], entities[b]["ids"]["entrez"]],
            "category": _pair_category(ea, eb, a in genage_basis, b in genage_basis),
            "effects": [ea, eb],
            "cancer_cells": [ca, cb],
            "context_match": _context_match(ca, cb),
            "assays": len(evidence),
            "papers": len(pmids),
            "low_throughput_assays": low_tp,
            "methods": methods,
            "reaction_count": len(rxns),
            "shared_reactions": rxns,
            "shared_pmids": shared_pmids,
        })
    reaction_pairs.sort(key=lambda row: (-row["papers"], -row["reaction_count"], row["genes"]))

    gap_candidates = []
    for eid in sorted(genage_basis):
        if eid in cellage_rows:
            continue
        co_partners = []
        total_ind, total_inh, total_cellage = 0, 0, 0
        shared_rxns_all: set[str] = set()
        for partner in sorted(biogrid_adj.get(eid, set()), key=lambda other: entities[other]["label"]):
            eff = cellage_effect.get(partner)
            if not eff:
                continue
            total_cellage += 1
            if eff == "Induces":
                total_ind += 1
            elif eff == "Inhibits":
                total_inh += 1
            key = (min(eid, partner), max(eid, partner))
            rxns = shared_reactions_by_pair.get(key)
            if rxns:
                shared_rxns_all.update(rxns)
                rel = biogrid_pairs[key]
                papers = len({row["pmid"] for row in rel["evidence"] if row.get("pmid")})
                co_partners.append({
                    "symbol": entities[partner]["label"],
                    "effect": eff,
                    "papers": papers,
                    "reactions": len(rxns),
                })
        if not co_partners:
            continue
        co_partners.sort(key=lambda row: (-row["reactions"], -row["papers"], row["symbol"]))
        gap_candidates.append({
            "id": eid,
            "symbol": entities[eid]["label"],
            "entrez": entities[eid]["ids"]["entrez"],
            "inclusion_basis": genage_basis[eid],
            "co_reaction_count": len(shared_rxns_all),
            "co_reaction_partners": co_partners,
            "total_cellage_partners": total_cellage,
            "inducing_partners": total_ind,
            "inhibiting_partners": total_inh,
            "processes": sorted(gene_processes.get(eid, set())),
        })
    gap_candidates.sort(
        key=lambda row: (
            -len(row["co_reaction_partners"]),
            -row["co_reaction_count"],
            -row["total_cellage_partners"],
            row["symbol"],
        )
    )

    switchpoint_reactions = []
    for event_id, members in event_genes.items():
        if event_id not in event_info:
            continue
        ind_ids = sorted((eid for eid in members if cellage_effect.get(eid) == "Induces"),
                         key=lambda eid: entities[eid]["label"])
        inh_ids = sorted((eid for eid in members if cellage_effect.get(eid) == "Inhibits"),
                         key=lambda eid: entities[eid]["label"])
        if not (ind_ids and inh_ids):
            continue
        unc = sorted(entities[eid]["label"] for eid in members if cellage_effect.get(eid) == "Unclear")
        ga_only = sorted(
            entities[eid]["label"] for eid in members if eid in genage_basis and not cellage_effect.get(eid)
        )
        opposing_bg = sum(
            (min(u, v), max(u, v)) in biogrid_pairs for u in ind_ids for v in inh_ids
        )
        info = event_info[event_id]
        switchpoint_reactions.append({
            "id": event_id,
            "name": info["name"],
            "diagram": info["diagram"],
            "glyph": info["glyph"],
            "induces": [entities[eid]["label"] for eid in ind_ids],
            "inhibits": [entities[eid]["label"] for eid in inh_ids],
            "unclear": unc,
            "genage_only": ga_only,
            "biogrid_opposing_pairs": opposing_bg,
        })
    switchpoint_reactions.sort(
        key=lambda row: (
            -row["biogrid_opposing_pairs"],
            -(len(row["induces"]) + len(row["inhibits"])),
            row["name"],
        )
    )

    process_bridges = []
    for pair_key, rel in biogrid_pairs.items():
        a, b = sorted(pair_key, key=lambda eid: entities[eid]["label"])
        pa, pb = gene_processes.get(a, set()), gene_processes.get(b, set())
        if not pa or not pb or (pa & pb):
            continue
        evidence = rel["evidence"]
        papers = len({row["pmid"] for row in evidence if row.get("pmid")})
        process_bridges.append({
            "relation_id": rel["id"],
            "genes": [entities[a]["label"], entities[b]["label"]],
            "processes": [sorted(pa), sorted(pb)],
            "effects": [cellage_effect.get(a), cellage_effect.get(b)],
            "assays": len(evidence),
            "papers": papers,
        })
    process_bridges.sort(key=lambda row: (-row["papers"], -row["assays"], row["genes"]))
    causal_interactions, chemical_modulators = _build_signor_layers(
        entities, entrez_to_eid, biogrid_pairs, cellage_effect
    )
    clinical_drugs = _build_clinical_drugs(entities, entrez_to_eid)

    longevitymap = _longevitymap_by_symbol()
    cell_sigs = _cellage_signatures_by_entrez()
    clinvar_map = _clinvar_by_entrez()
    ot_map = _opentargets_by_entrez()
    ot_val_map = _opentargets_validation_by_entrez()
    clin_ind_map = _clinical_indications_by_entrez()
    mouse_ko_map = _mouse_knockouts_by_entrez()
    tissue_map = _tissue_expression_by_entrez()
    plasma_map = _plasma_biomarkers_by_entrez()
    trials_map = _clinical_trials_by_entrez()
    causal_gen_map = _causal_aging_genetics_by_entrez()
    drug_moa_map = _drug_moa_by_entrez()
    single_cell_map = _single_cell_by_entrez()
    structure_map = _structural_druggability_by_entrez()
    gendr_map = _gendr_by_entrez()
    tx_map = _aging_transcriptomics_by_entrez()
    epi_map = _epigenetic_methylation_by_entrez()
    ukb_pqtl_map = _ukb_pqtl_by_entrez()
    perturbseq_map = _perturbseq_by_entrez()
    tissue_aging_map, organ_aging_sigs, tissue_aging_raw = _tissue_aging_degs_data()
    raw_lincs_map, _ = _lincs_l1000_data()
    drug_pv_map, _ = _drug_pharmacovigilance_data()
    metamex_map, metamex_raw, metamex_sets = _metamex_exercise_data()
    mptr_map, mptr_raw = _mptr_reprogramming_data()
    senepy_map, senepy_raw = _senepy_single_cell_data()
    drug_bbb_map, _ = _drug_bbb_data()
    sc_immune_map, sc_immune_raw = _sc_immune_clocks_data()
    aging_wave_map, aging_wave_raw = _nonlinear_aging_waves_data()
    centenarian_map, centenarian_raw = _centenarian_proteome_data()
    chip_map, chip_raw = _chip_clonal_hematopoiesis_data()
    drug_senolytic_map, drug_senolytic_raw = _drug_senolytic_data()
    multi_clock_map, multi_clock_raw = _multi_ancestry_organ_clocks_data()
    telomere_map, telomere_raw = _telomere_genetics_data()
    muscle_sc_map, muscle_sc_raw = _muscle_single_cell_aging_data()
    sasp_sec_map, sasp_sec_raw = _sasp_secretome_data()
    seaad_map, seaad_raw = _brain_vulnerable_neurons_data()
    heart_sc_map, heart_sc_raw = _heart_single_cell_aging_data()
    adipose_sc_map, adipose_sc_raw = _adipose_single_cell_aging_data()
    skin_sc_map, skin_sc_raw = _skin_single_cell_aging_data()
    dna_arch_map, dna_arch_raw = _gene_dna_architecture_data()
    exon_loci_map, exon_loci_raw = _gene_exon_loci_data()
    dna_sites_map, dna_sites_raw = _dna_variants_and_cpgs_data()
    dna_ccres_map, dna_ccres_raw = _dna_regulatory_ccres_data()
    dna_guides_map, dna_guides_raw = _dna_guide_designs_data()
    genomic_regimes_map, genomic_regimes_raw = _genomic_regimes_data()
    dna_epi_guides_map, dna_epi_guides_raw = _dna_epigenetic_guides_data()
    dna_tf_motifs_map, dna_tf_motifs_raw = _dna_tf_motifs_data()
    dna_3d_enh_map, dna_3d_enh_raw = _dna_3d_enhancer_links_data()
    dna_org_enh_guides_map, dna_org_enh_guides_raw = _dna_organ_enhancer_guides_data()
    dna_causal_cpg_map, dna_causal_cpg_raw = _dna_causal_cpg_clocks_data()
    dna_crispri_map, dna_crispri_raw = _dna_crispri_enhancers_data()
    aging_splicing_map, aging_splicing_raw = _human_aging_splicing_data()
    pan_somatic_map, pan_somatic_raw = _pan_tissue_somatic_clones_data()
    mtdna_map, mtdna_raw = _mtdna_genetics_data()
    somatic_tissue_map, somatic_tissue_raw = _somatic_tissue_mutations_data()
    mammal_rates_rows, mammal_rates_raw = _mammal_somatic_rates_data()
    transient_reprog_map, transient_reprog_raw = _transient_reprogramming_data()
    mammal_evo_map, mammal_evo_raw = _mammal_longevity_evolution_data()
    lincs_map = {
        k: {**v, "exercise_concordance": _compute_exercise_concordance(v, metamex_sets)}
        for k, v in raw_lincs_map.items()
    }
    senmayo_by_entrez, senmayo_panel = _senmayo_data()
    disease_by_entrez, age_diseases, _ = _age_disease_proxies_data()
    causal_out_counts: Counter[str] = Counter()
    causal_in_counts: Counter[str] = Counter()
    for edge in causal_interactions:
        causal_out_counts[edge["from_entrez"]] += 1
        causal_in_counts[edge["to_entrez"]] += 1

    switchpoint_by_sym: Counter[str] = Counter()
    for rxn in switchpoint_reactions:
        for sym in set(rxn["induces"] + rxn["inhibits"] + rxn["unclear"] + rxn["genage_only"]):
            switchpoint_by_sym[sym] += 1

    chem_counts: Counter[str] = Counter()
    drugage_genes: set[str] = set()
    for chem in chemical_modulators:
        chem_counts[chem["entrez"]] += 1
        if chem["drugage"] is not None:
            drugage_genes.add(chem["entrez"])

    for entrez, prof in gene_profiles.items():
        lm = longevitymap.get(prof["symbol"].upper())
        sig = cell_sigs.get(entrez)
        cv = clinvar_map.get(entrez, [])
        ot = ot_map.get(entrez)
        sm = senmayo_by_entrez.get(entrez)
        c_out = causal_out_counts[entrez]
        c_in = causal_in_counts[entrez]
        sw = switchpoint_by_sym[prof["symbol"]]
        ch = chem_counts[entrez]
        has_da = entrez in drugage_genes
        has_clin_drug = bool(ot and ot["clinical_drug_count"] > 0)
        layer_count = sum([
            bool(prof["genage_basis"]),
            bool(prof["cellage_effect"]),
            bool(sig),
            bool(sm),
            bool(lm and lm["significant"] > 0),
            bool(c_out + c_in > 0),
            bool(prof["processes"]),
            bool(ch > 0),
            has_clin_drug,
            bool(cv),
        ])
        prof["longevitymap"] = lm
        prof["expression_signature"] = sig
        prof["senmayo"] = sm
        dis_list = disease_by_entrez.get(entrez, [])
        prof["age_diseases"] = [{"id": d["id"], "name": d["name"], "g": d["g"], "c": d["c"]} for d in dis_list]
        prof["age_disease_count"] = len(dis_list)
        prof["causal_out"] = c_out
        prof["causal_in"] = c_in
        prof["switchpoint_count"] = sw
        prof["chemical_count"] = ch
        prof["has_drugage"] = has_da
        prof["clinical"] = (
            {
                **ot,
                **(ot_val_map.get(entrez) or {}),
                **(clin_ind_map.get(entrez) or {}),
                "clinvar_count": len(cv),
                "clinvar_diseases": [d["disease"] for d in cv[:5]],
            }
            if ot else None
        )
        prof["mouse_ko"] = mouse_ko_map.get(entrez)
        prof["tissue_expression"] = tissue_map.get(entrez)
        prof["plasma_biomarker"] = plasma_map.get(entrez)
        prof["clinical_trials"] = trials_map.get(entrez)
        prof["causal_genetics"] = causal_gen_map.get(entrez)
        prof["drug_moa"] = _annotate_moa_alignment(
            drug_moa_map.get(entrez),
            prof["plasma_biomarker"],
            prof["causal_genetics"],
            prof["cellage_effect"],
        )
        prof["single_cell"] = single_cell_map.get(entrez)
        prof["structure"] = structure_map.get(entrez)
        prof["gendr"] = gendr_map.get(entrez)
        prof["aging_transcriptomics"] = _annotate_aging_transcriptomics(tx_map.get(entrez), prof["plasma_biomarker"])
        prof["epigenetic_methylation"] = epi_map.get(entrez)
        prof["ukb_pqtl"] = ukb_pqtl_map.get(entrez)
        prof["perturbseq"] = perturbseq_map.get(entrez)
        prof["tissue_aging"] = tissue_aging_map.get(entrez)
        mm_entry = metamex_map.get(entrez)
        mp_entry = mptr_map.get(entrez)
        prof["human_interventions"] = (
            {
                "metamex": mm_entry,
                "mptr_state": mp_entry["state"] if mp_entry else None,
            }
            if (mm_entry or mp_entry)
            else None
        )
        prof["senepy"] = senepy_map.get(entrez)
        prof["sc_immune_clock"] = sc_immune_map.get(entrez)
        prof["aging_wave"] = aging_wave_map.get(entrez)
        prof["centenarian_proteome"] = centenarian_map.get(entrez)
        prof["chip"] = chip_map.get(entrez)
        prof["multi_ancestry_clock"] = multi_clock_map.get(entrez)
        prof["telomere_genetics"] = telomere_map.get(prof["symbol"].upper())
        prof["muscle_sc"] = muscle_sc_map.get(prof["symbol"].upper())
        prof["sasp_secretome"] = sasp_sec_map.get(prof["symbol"].upper())
        prof["brain_seaad"] = seaad_map.get(prof["symbol"].upper())
        sym_up = prof["symbol"].upper()
        prof["heart_sc"] = heart_sc_map.get(sym_up)
        prof["adipose_sc"] = adipose_sc_map.get(sym_up)
        prof["skin_sc"] = skin_sc_map.get(sym_up)
        sc_organs = [
            name for name, flag in (
                ("adipose", prof["adipose_sc"]),
                ("brain", prof["brain_seaad"]),
                ("heart", prof["heart_sc"]),
                ("immune", prof["sc_immune_clock"]),
                ("muscle", prof["muscle_sc"]),
                ("skin", prof["skin_sc"]),
            ) if flag
        ]
        prof["sc_organs"] = sc_organs
        prof["sc_organ_count"] = len(sc_organs)
        prof["dna_arch"] = dna_arch_map.get(entrez)
        ex_loc = exon_loci_map.get(entrez)
        g_sites = dna_sites_map.get(entrez) or []
        prof["dna_locus_summary"] = (
            {
                "transcript_id": ex_loc["transcript_id"],
                "tss_bp": ex_loc["tss_bp"],
                "exon_count": ex_loc["exon_count"],
                "clinvar_path_total": ex_loc["clinvar_path_total"],
                "clinvar_abe": ex_loc["clinvar_abe"],
                "clinvar_cbe": ex_loc["clinvar_cbe"],
                "clinvar_prime": ex_loc["clinvar_prime"],
                "clinvar_structural": ex_loc["clinvar_structural"],
                "longevity_variants": sum(1 for s in g_sites if s["type"] == "longevity_variant"),
                "aging_cpgs": sum(1 for s in g_sites if s["type"] == "aging_cpg"),
                "promoter_cpgs": sum(1 for s in g_sites if s["type"] == "aging_cpg" and s["region"] == "promoter_2kb"),
            }
            if ex_loc else None
        )
        prof["mtdna_genetics"] = mtdna_map.get(sym_up)
        prof["somatic_tissue"] = somatic_tissue_map.get(sym_up)
        prof["pan_tissue_somatic"] = pan_somatic_map.get(entrez)
        prof["transient_reprogramming"] = transient_reprog_map.get(sym_up)
        prof["mammal_evolution"] = mammal_evo_map.get(sym_up)
        prof["genomic_regime"] = genomic_regimes_map.get(entrez)
        prof["epigenetic_guide_count"] = len(dna_epi_guides_map.get(entrez) or [])
        g_motifs = dna_tf_motifs_map.get(entrez) or []
        prof["tf_motif_count"] = len(g_motifs)
        top_tfs: list[str] = []
        seen_tfs: set[str] = set()
        for mh in g_motifs:
            tname = mh["tf"].split("(")[0].strip().upper()
            if tname and tname not in seen_tfs:
                seen_tfs.add(tname)
                top_tfs.append(tname)
                if len(top_tfs) >= 5:
                    break
        prof["top_tf_motifs"] = top_tfs
        g_enh3d = dna_3d_enh_map.get(entrez) or []
        prof["enhancer_3d_count"] = len(g_enh3d)
        prof["clean_organ_enhancers"] = sorted({
            o
            for e in g_enh3d
            if e["spec"] == "organ_specific_clean"
            for o in e["organs"]
        })
        g_ccpg = dna_causal_cpg_map.get(entrez) or []
        prof["causal_cpg_summary"] = (
            {
                "damage_count": sum(1 for x in g_ccpg if x["dam"] is not None),
                "adapt_count": sum(1 for x in g_ccpg if x["adapt"] is not None),
                "causage_count": sum(1 for x in g_ccpg if x["caus"] is not None),
                "probes": [x["probe"] for x in g_ccpg[:6]],
            }
            if g_ccpg
            else None
        )
        g_crispri = dna_crispri_map.get(entrez) or []
        g_crispri_pos = [x for x in g_crispri if x["reg"] or x["sig"]]
        prof["crispri_enhancer_summary"] = (
            {
                "tested": len(g_crispri),
                "positive": len(g_crispri_pos),
                "re2g_validated": sum(1 for x in g_crispri_pos if x["re2g"]),
                "best_effect_pct": min(
                    (x["eff"] for x in g_crispri_pos if x["eff"] is not None),
                    key=lambda v: -abs(v),
                    default=None,
                ),
                "cells": sorted({x["cell"] for x in (g_crispri_pos or g_crispri) if x["cell"]})[:4],
            }
            if g_crispri
            else None
        )
        g_splice = aging_splicing_map.get(entrez) or []
        if g_splice:
            sp_in = sum(x["n_in"] for x in g_splice)
            sp_out = sum(x["n_out"] for x in g_splice)
            sp_dir = "spliced_in" if sp_in > 0 and sp_out == 0 else ("spliced_out" if sp_out > 0 and sp_in == 0 else "mixed")
            prof["aging_splicing_summary"] = {
                "events": len(g_splice),
                "max_tissues": max(x["n_ds"] for x in g_splice),
                "multi_tissue": sum(1 for x in g_splice if x["n_ds"] >= 2),
                "types": sorted({x["type"] for x in g_splice if x["type"]}),
                "direction": sp_dir,
            }
        else:
            prof["aging_splicing_summary"] = None
        prof["layer_count"] = layer_count

    return {
        "sources": {
            "genage": {"build": manifest["genage"]["build"]},
            "cellage": {"build": manifest["cellage"]["build"]},
            "cellage_signatures": {
                "build": manifest["cellage_signatures"]["build"],
                "license": manifest["cellage_signatures"]["license"],
            },
            "longevitymap": {
                "build": manifest["longevitymap"]["build"],
                "license": manifest["longevitymap"]["license"],
            },
            "biogrid": {"release": manifest["biogrid"]["build"]},
            "reactome": {
                "release": pathways_data["release"],
                "diagrams": len(figures_data["figures"]),
            },
            "signor": {
                "release": manifest["signor"]["build"],
                "license": manifest["signor"]["license"],
            },
            "drugage": {
                "build": manifest["drugage"]["build"],
                "license": manifest["drugage"]["license"],
            },
            "clinvar": {
                "build": manifest["clinvar"]["build"],
                "license": manifest["clinvar"]["license"],
            },
            "opentargets": {
                "release": manifest["opentargets"]["build"],
                "license": manifest["opentargets"]["license"],
            },
            "senmayo": {
                "release": manifest["senmayo"]["build"],
                "license": manifest["senmayo"]["license"],
                "total_genes": len(senmayo_panel),
                "atlas_matched": len(senmayo_by_entrez),
            },
            "age_disease_proxies": {
                "release": manifest["age_disease_proxies"]["build"],
                "license": manifest["age_disease_proxies"]["license"],
                "diseases": len(age_diseases),
                "genes": len(disease_by_entrez),
                "rows": manifest["age_disease_proxies"]["rows"],
            },
            "mouse_knockouts": {
                "release": manifest["mouse_knockouts"]["build"],
                "license": manifest["mouse_knockouts"]["license"],
                "genes": len(mouse_ko_map),
            },
            "tissue_expression": {
                "release": manifest["tissue_expression"]["build"],
                "license": manifest["tissue_expression"]["license"],
                "genes": len(tissue_map),
            },
            "clinical_indications": {
                "release": manifest["clinical_indications"]["build"],
                "license": manifest["clinical_indications"]["license"],
                "genes": len(clin_ind_map),
            },
            "plasma_biomarkers": {
                "release": manifest["plasma_biomarkers"]["build"],
                "license": manifest["plasma_biomarkers"]["license"],
                "genes": len(plasma_map),
                "age_associated": sum(1 for v in plasma_map.values() if v["direction"] in ("increases", "decreases", "protage_only")),
                "organ_clock": sum(1 for v in plasma_map.values() if v["organ_clock"]),
                "protage": sum(1 for v in plasma_map.values() if v["protage"]),
            },
            "clinical_trials": {
                "release": manifest["clinical_trials"]["build"],
                "license": manifest["clinical_trials"]["license"],
                "genes": len(trials_map),
                "aging_specific_genes": sum(1 for v in trials_map.values() if v["aging_specific_trials"] > 0),
                "stopped_genes": sum(1 for v in trials_map.values() if v["stopped_trials"] > 0),
                "safety_stopped_genes": sum(1 for v in trials_map.values() if v["safety_stopped"] > 0),
                "efficacy_stopped_genes": sum(1 for v in trials_map.values() if v["efficacy_stopped"] > 0),
            },
            "causal_aging_genetics": {
                "release": manifest["causal_aging_genetics"]["build"],
                "license": manifest["causal_aging_genetics"]["license"],
                "genes": len(causal_gen_map),
                "causal_mr": sum(1 for v in causal_gen_map.values() if v["tier"] == "causal_mr"),
                "gwas_coloc": sum(1 for v in causal_gen_map.values() if v["tier"] == "gwas_coloc"),
                "exploratory_exwas": sum(1 for v in causal_gen_map.values() if v["tier"] == "exploratory_exwas"),
                "damaging_shifts": sum(1 for v in causal_gen_map.values() if v["age_shift_role"] == "damaging_shift"),
                "adaptive_shifts": sum(1 for v in causal_gen_map.values() if v["age_shift_role"] == "adaptive_shift"),
            },
            "nia_itp": {
                "compounds": len(_nia_itp_outcomes()),
                "cohorts": sum(r["cohorts"] for r in _nia_itp_outcomes()),
                "positive": sum(1 for r in _nia_itp_outcomes() if r["verdict"] == "positive"),
                "sex_dimorphic": sum(1 for r in _nia_itp_outcomes() if r["verdict"] == "sex_dimorphic"),
                "non_significant": sum(1 for r in _nia_itp_outcomes() if r["verdict"] == "non_significant"),
                "decreased": sum(1 for r in _nia_itp_outcomes() if r["verdict"] == "decreased"),
            },
            "drug_moa": {
                "release": manifest["drug_moa"]["build"],
                "license": manifest["drug_moa"]["license"],
                "genes": len(drug_moa_map),
                "inhibitor_only": sum(1 for v in drug_moa_map.values() if v["direction"] == "inhibitor_only"),
                "agonist_only": sum(1 for v in drug_moa_map.values() if v["direction"] == "agonist_only"),
                "bidirectional": sum(1 for v in drug_moa_map.values() if v["direction"] == "bidirectional"),
            },
            "single_cell_expression": {
                "release": manifest["single_cell_expression"]["build"],
                "license": manifest["single_cell_expression"]["license"],
                "genes": len(single_cell_map),
                "cell_types": 155,
                "cell_type_specific": sum(1 for v in single_cell_map.values() if v["breadth"] == "cell_type_specific"),
                "lineage_enriched": sum(1 for v in single_cell_map.values() if v["breadth"] == "lineage_enriched"),
                "broad": sum(1 for v in single_cell_map.values() if v["breadth"] == "broad"),
            },
            "structural_druggability": {
                "release": manifest["structural_druggability"]["build"],
                "license": manifest["structural_druggability"]["license"],
                "genes": len(structure_map),
                "well_ordered": sum(1 for v in structure_map.values() if v["structural_class"] == "well_ordered"),
                "mixed_domain": sum(1 for v in structure_map.values() if v["structural_class"] == "mixed_domain"),
                "highly_disordered": sum(1 for v in structure_map.values() if v["structural_class"] == "highly_disordered"),
                "with_pdb": sum(1 for v in structure_map.values() if v["pdb_count"] > 0),
            },
            "gendr_dietary_restriction": {
                "build": manifest["gendr_dietary_restriction"]["build"],
                "license": manifest["gendr_dietary_restriction"]["license"],
                "genes": len(gendr_map),
            },
            "human_aging_transcriptomics": {
                "release": manifest["human_aging_transcriptomics"]["build"],
                "license": manifest["human_aging_transcriptomics"]["license"],
                "genes": len(tx_map),
                "blood_replicated": sum(1 for v in tx_map.values() if v["blood_direction"]),
                "blood_up": sum(1 for v in tx_map.values() if v["blood_direction"] == "replicated_up"),
                "blood_down": sum(1 for v in tx_map.values() if v["blood_direction"] == "replicated_down"),
                "brain_replicated": sum(1 for v in tx_map.values() if v["brain_direction"]),
                "gtex_multi_tissue": sum(1 for v in tx_map.values() if v["gtex_age_tissue_count"] >= 3),
                "heteroscedastic": sum(1 for v in tx_map.values() if v["age_heteroscedasticity"]),
                "plasma_discordant": sum(
                    1 for p in gene_profiles.values()
                    if (p.get("aging_transcriptomics") or {}).get("plasma_mrna_concordance") == "discordant"
                ),
            },
            "epigenetic_methylation": {
                "release": manifest["epigenetic_methylation"]["build"],
                "license": manifest["epigenetic_methylation"]["license"],
                "genes": len(epi_map),
                "mortality_ewas": sum(1 for v in epi_map.values() if v["mortality_cpgs"] > 0),
                "horvath_clock": sum(1 for v in epi_map.values() if v["horvath_cpgs"]),
                "cage_clock": sum(1 for v in epi_map.values() if v["cage_clock_count"] > 0),
                "linear_age_ewas": sum(1 for v in epi_map.values() if v["linear_age_cpgs"] > 0),
                "nonlinear_age_ewas": sum(1 for v in epi_map.values() if v["nonlinear_age_cpgs"] > 0),
            },
            "ukb_pqtl_proteomics": {
                "release": manifest["ukb_pqtl_proteomics"]["build"],
                "license": manifest["ukb_pqtl_proteomics"]["license"],
                "genes": len(ukb_pqtl_map),
                "cis_pqtl": sum(1 for v in ukb_pqtl_map.values() if v["has_cis_pqtl"]),
                "gtex_coloc": sum(1 for v in ukb_pqtl_map.values() if v["gtex_coloc_count"] > 0),
                "sex_dimorphic": sum(1 for v in ukb_pqtl_map.values() if v["sex_dimorphic"]),
                "age_significant": sum(1 for v in ukb_pqtl_map.values() if v["age_direction"]),
            },
            "perturbseq_crispri": {
                "release": manifest["perturbseq_crispri"]["build"],
                "license": manifest["perturbseq_crispri"]["license"],
                "genes": len(perturbseq_map),
                "rpe1_non_cancer": sum(1 for v in perturbseq_map.values() if v["has_rpe1_non_cancer"]),
                "strong_hits": sum(1 for v in perturbseq_map.values() if v["strong_transcriptome_hit"]),
                "sasp_net_suppressors": sum(1 for v in perturbseq_map.values() if v["senmayo_net_suppression"] > 0),
                "signor_tested_edges": sum(v["signor_tested"] for v in perturbseq_map.values()),
                "signor_concordant_edges": sum(v["signor_concordant"] for v in perturbseq_map.values()),
            },
            "tissue_aging_degs": {
                "release": manifest["tissue_aging_degs"]["build"],
                "license": manifest["tissue_aging_degs"]["license"],
                "rows": len(tissue_aging_raw),
                "genes": len(tissue_aging_map),
                "organs": len(organ_aging_sigs),
                "discordant_genes": sum(1 for v in tissue_aging_map.values() if v["discordant"]),
            },
            "lincs_l1000_drugs": {
                "release": manifest["lincs_l1000_drugs"]["build"],
                "license": manifest["lincs_l1000_drugs"]["license"],
                "compounds": len(lincs_map),
                "clinical_drugs": sum(1 for v in lincs_map.values() if "clinical" in v["catalog_sources"]),
                "signor_modulators": sum(1 for v in lincs_map.values() if "signor" in v["catalog_sources"]),
                "drugage_compounds": sum(1 for v in lincs_map.values() if "drugage" in v["catalog_sources"]),
                "cross_organ_tradeoffs": sum(1 for v in lincs_map.values() if v["reverses_organs"] and v["aggravates_organs"]),
            },
            "drug_pharmacovigilance": {
                "release": manifest["drug_pharmacovigilance"]["build"],
                "license": manifest["drug_pharmacovigilance"]["license"],
                "compounds": len(drug_pv_map),
                "withdrawn": sum(1 for v in drug_pv_map.values() if v["withdrawn"]),
                "black_box_warning": sum(1 for v in drug_pv_map.values() if v["black_box_warning"]),
                "with_faers": sum(1 for v in drug_pv_map.values() if v["faers_total_signals"] > 0),
                "with_pgx": sum(1 for v in drug_pv_map.values() if v["pgx_variant_count"] > 0),
            },
            "metamex_exercise": {
                "release": manifest["metamex_exercise"]["build"],
                "license": manifest["metamex_exercise"]["license"],
                "genes": len(metamex_raw),
                "significant_genes": len(metamex_map),
                "tr_sig": len(metamex_sets["tr_up"]) + len(metamex_sets["tr_down"]),
                "ta_sig": len(metamex_sets["ta_up"]) + len(metamex_sets["ta_down"]),
                "in_sig": len(metamex_sets["in_up"]) + len(metamex_sets["in_down"]),
                "exercise_mimetic_drugs": sum(
                    1 for v in lincs_map.values() if v["exercise_concordance"]["flag"] == "exercise_mimetic"
                ),
                "disuse_mimetic_drugs": sum(
                    1 for v in lincs_map.values() if v["exercise_concordance"]["flag"] == "disuse_mimetic"
                ),
            },
            "mptr_reprogramming": {
                "release": manifest["mptr_reprogramming"]["build"],
                "license": manifest["mptr_reprogramming"]["license"],
                "genes": len(mptr_raw),
                "temp_down": sum(1 for v in mptr_map.values() if v["state"] == "temp_down"),
                "temp_up": sum(1 for v in mptr_map.values() if v["state"] == "temp_up"),
                "persistent": sum(1 for v in mptr_map.values() if v["state"] == "persistent"),
            },
            "senepy_single_cell": {
                "release": manifest["senepy_single_cell"]["build"],
                "license": manifest["senepy_single_cell"]["license"],
                "genes": len(senepy_raw),
                "universal_human": sum(1 for v in senepy_map.values() if v["universal_human"]),
                "hippocampus_senescent": sum(1 for v in senepy_map.values() if v["hippocampus_senescent"]),
                "multi_tissue": sum(1 for v in senepy_map.values() if v["tissue_count"] >= 2),
            },
            "drug_bbb_permeability": {
                "release": manifest["drug_bbb_permeability"]["build"],
                "license": manifest["drug_bbb_permeability"]["license"],
                "compounds": len(drug_bbb_map),
                "bbb_plus": sum(1 for v in drug_bbb_map.values() if v["bbb_class"] == "BBB+"),
                "bbb_minus": sum(1 for v in drug_bbb_map.values() if v["bbb_class"] == "BBB-"),
                "with_logbb": sum(1 for v in drug_bbb_map.values() if v["logbb"] is not None),
            },
            "sc_immune_clocks": {
                "release": manifest["sc_immune_clocks"]["build"],
                "license": manifest["sc_immune_clocks"]["license"],
                "genes": len(sc_immune_raw),
                "multi_lineage": sum(1 for v in sc_immune_map.values() if v["lineage_count"] >= 2),
                "accelerates": sum(1 for v in sc_immune_map.values() if v["direction"] == "accelerates_immune_age"),
                "youthful": sum(1 for v in sc_immune_map.values() if v["direction"] == "youthful_immune"),
                "divergent": sum(1 for v in sc_immune_map.values() if v["direction"] == "lineage_divergent"),
            },
            "nonlinear_aging_waves": {
                "release": manifest["nonlinear_aging_waves"]["build"],
                "license": manifest["nonlinear_aging_waves"]["license"],
                "genes": len(aging_wave_raw),
                "crest_44": sum(1 for v in aging_wave_map.values() if v["crest_44"]),
                "crest_60": sum(1 for v in aging_wave_map.values() if v["crest_60"]),
                "both_crests": sum(1 for v in aging_wave_map.values() if v["wave_class"] == "both_44_and_60"),
                "rapid_rise_60": sum(1 for v in aging_wave_map.values() if v["trajectory_pattern"] == "rapid_rise_60"),
                "rapid_drop_60": sum(1 for v in aging_wave_map.values() if v["trajectory_pattern"] == "rapid_drop_60"),
            },
            "centenarian_proteome": {
                "release": manifest["centenarian_proteome"]["build"],
                "license": manifest["centenarian_proteome"]["license"],
                "genes": len(centenarian_raw),
                "youth_preserved": sum(1 for v in centenarian_map.values() if v["centenarian_class"] == "youth_preserved"),
                "shared_geriatric_aging": sum(1 for v in centenarian_map.values() if v["centenarian_class"] == "shared_geriatric_aging"),
                "centenarian_extreme": sum(1 for v in centenarian_map.values() if v["centenarian_class"] == "centenarian_extreme"),
                "replicated_3sites": sum(1 for v in centenarian_map.values() if v["replicated_3sites"]),
            },
            "chip_clonal_hematopoiesis": {
                "release": manifest["chip_clonal_hematopoiesis"]["build"],
                "license": manifest["chip_clonal_hematopoiesis"]["license"],
                "genes": len(chip_raw),
                "somatic_drivers": sum(1 for v in chip_map.values() if v["somatic_carriers"] > 0),
                "germline_gw_sig": sum(1 for v in chip_map.values() if v["magma_gw_sig"] or v["st31_prioritized"]),
            },
            "drug_senolytic_ground_truth": {
                "release": manifest["drug_senolytic_ground_truth"]["build"],
                "license": manifest["drug_senolytic_ground_truth"]["license"],
                "compounds": len(drug_senolytic_raw),
                "peer_reviewed": sum(1 for v in drug_senolytic_map.values() if v["senolytic_class"] == "peer_reviewed_senolytic"),
                "patent_claimed": sum(1 for v in drug_senolytic_map.values() if v["senolytic_class"] == "patent_claim_senolytic"),
                "screened_negatives": sum(1 for v in drug_senolytic_map.values() if v["senolytic_class"] == "screened_negative"),
            },
            "multi_ancestry_organ_clocks": {
                "release": manifest["multi_ancestry_organ_clocks"]["build"],
                "license": manifest["multi_ancestry_organ_clocks"]["license"],
                "genes": len(multi_clock_raw),
                "organ_clock_proteins": sum(1 for v in multi_clock_map.values() if v["in_organ_clock"]),
                "organismal_clock_proteins": sum(1 for v in multi_clock_map.values() if v["in_organismal_clock"]),
                "any_clock_proteins": sum(1 for v in multi_clock_map.values() if v["in_organ_clock"] or v["in_organismal_clock"]),
                "cross_ancestry_pc1": sum(1 for v in multi_clock_map.values() if len(v["cohorts_measured"]) == 3),
            },
            "telomere_genetics": {
                "release": manifest["telomere_genetics"]["build"],
                "license": manifest["telomere_genetics"]["license"],
                "genes": len(telomere_raw),
                "causal_prioritized": sum(1 for v in telomere_map.values() if v["causal_prioritized"]),
                "rare_lof_sig": sum(1 for v in telomere_map.values() if v["rare_lof_sig"] in ("bonferroni", "nominal")),
                "cancer_lengthening": sum(1 for v in telomere_map.values() if v["pleiotropy_flag"] == "cancer_lengthening_risk"),
                "attrition_shortening": sum(1 for v in telomere_map.values() if v["pleiotropy_flag"] == "attrition_cad_fibrosis_risk"),
            },
            "muscle_single_cell_aging": {
                "release": manifest["muscle_single_cell_aging"]["build"],
                "license": manifest["muscle_single_cell_aging"]["license"],
                "genes": len(muscle_sc_raw),
                "sc_genes": sum(1 for v in muscle_sc_map.values() if v["n_sc_celltypes"] > 0),
                "sn_genes": sum(1 for v in muscle_sc_map.values() if v["n_sn_celltypes"] > 0),
                "musc_genes": sum(1 for v in muscle_sc_map.values() if v["musc_direction"]),
                "myofiber_genes": sum(1 for v in muscle_sc_map.values() if v["myofiber_direction"]),
                "nmj_genes": sum(1 for v in muscle_sc_map.values() if v["nmj_changed"]),
            },
            "sasp_secretome_proteomics": {
                "release": manifest["sasp_secretome_proteomics"]["build"],
                "license": manifest["sasp_secretome_proteomics"]["license"],
                "genes": len(sasp_sec_raw),
                "up_any": sum(1 for v in sasp_sec_map.values() if v["n_up_conditions"] > 0),
                "core_sasp": sum(1 for v in sasp_sec_map.values() if v["core_sasp_3inducers"]),
                "exosome_up": sum(1 for v in sasp_sec_map.values() if v["exosome_up"]),
                "depleted": sum(1 for v in sasp_sec_map.values() if v["sasp_class"] == "senescence_depleted"),
            },
            "brain_vulnerable_neurons": {
                "release": manifest["brain_vulnerable_neurons"]["build"],
                "license": manifest["brain_vulnerable_neurons"]["license"],
                "genes": len(seaad_raw),
                "dual_enriched": sum(1 for v in seaad_map.values() if v["neuron_vulnerability"] == "dual_enriched"),
                "dual_depleted": sum(1 for v in seaad_map.values() if v["neuron_vulnerability"] == "dual_depleted"),
                "microglia_plaque": sum(1 for v in seaad_map.values() if v["is_microglia_plaque"]),
                "interferon_brain": sum(1 for v in seaad_map.values() if v["is_interferon_brain"]),
                "ad_gwas": sum(1 for v in seaad_map.values() if v["is_ad_gwas"]),
            },
            "heart_single_cell_aging": {
                "release": manifest["heart_single_cell_aging"]["build"],
                "license": manifest["heart_single_cell_aging"]["license"],
                "genes": len(heart_sc_raw),
                "primary_snrna": sum(1 for v in heart_sc_map.values() if v["in_primary_snrna"]),
                "meta_snrna": sum(1 for v in heart_sc_map.values() if v["in_meta_snrna"]),
                "snatac_motif": sum(1 for v in heart_sc_map.values() if v["in_snatac_motif"]),
                "cardiomyocyte_genes": sum(1 for v in heart_sc_map.values() if v["cardiomyocyte_dir"]),
                "fibroblast_genes": sum(1 for v in heart_sc_map.values() if v["fibroblast_dir"]),
                "vascular_genes": sum(1 for v in heart_sc_map.values() if v["vascular_dir"]),
                "immune_genes": sum(1 for v in heart_sc_map.values() if v["immune_dir"]),
            },
            "adipose_single_cell_aging": {
                "release": manifest["adipose_single_cell_aging"]["build"],
                "license": manifest["adipose_single_cell_aging"]["license"],
                "genes": len(adipose_sc_raw),
                "preadipocyte_genes": sum(1 for v in adipose_sc_map.values() if v["preadipocyte_dir"]),
                "adipocyte_genes": sum(1 for v in adipose_sc_map.values() if v["adipocyte_dir"]),
                "stem_genes": sum(1 for v in adipose_sc_map.values() if v["stem_dir"]),
                "vascular_genes": sum(1 for v in adipose_sc_map.values() if v["vascular_dir"]),
                "macrophage_genes": sum(1 for v in adipose_sc_map.values() if v["macrophage_dir"]),
                "whr_correlated": sum(1 for v in adipose_sc_map.values() if v["whr_correlated"]),
            },
            "skin_single_cell_aging": {
                "release": manifest["skin_single_cell_aging"]["build"],
                "license": manifest["skin_single_cell_aging"]["license"],
                "genes": len(skin_sc_raw),
                "reticular_genes": sum(1 for v in skin_sc_map.values() if v["reticular_dir"]),
                "proinf_genes": sum(1 for v in skin_sc_map.values() if v["proinf_dir"]),
                "papillary_genes": sum(1 for v in skin_sc_map.values() if v["papillary_dir"]),
                "mesenchymal_genes": sum(1 for v in skin_sc_map.values() if v["mesenchymal_dir"]),
                "bonferroni_sig": sum(1 for v in skin_sc_map.values() if v["bonferroni_sig"]),
            },
            "gene_dna_architecture": {
                "release": manifest["gene_dna_architecture"]["build"],
                "license": manifest["gene_dna_architecture"]["license"],
                "genes": len(dna_arch_raw),
                "single_aav": sum(1 for v in dna_arch_map.values() if v["aav_fit"] == "single_aav"),
                "tight_single_aav": sum(1 for v in dna_arch_map.values() if v["aav_fit"] == "tight_single_aav"),
                "dual_aav_or_mrna": sum(1 for v in dna_arch_map.values() if v["aav_fit"] == "dual_aav_or_mrna"),
                "crispr_only": sum(1 for v in dna_arch_map.values() if v["aav_fit"] == "crispr_only"),
                "dna_repair": sum(1 for v in dna_arch_map.values() if v["is_dna_repair"]),
                "chromatin": sum(1 for v in dna_arch_map.values() if v["is_chromatin"]),
                "telomere_crew": sum(1 for v in dna_arch_map.values() if v["is_telomere_crew"]),
                "mito_biogenesis": sum(1 for v in dna_arch_map.values() if v["is_mito_biogenesis"]),
                "progeroid": sum(1 for v in dna_arch_map.values() if v["progeroid_syndromes"]),
            },
            "gene_exon_loci": {
                "release": manifest["gene_exon_loci"]["build"],
                "license": manifest["gene_exon_loci"]["license"],
                "genes": len(exon_loci_raw),
                "clinvar_genes": sum(1 for v in exon_loci_map.values() if v["clinvar_path_total"] > 0),
                "clinvar_total": sum(v["clinvar_path_total"] for v in exon_loci_map.values()),
                "clinvar_abe": sum(v["clinvar_abe"] for v in exon_loci_map.values()),
                "clinvar_cbe": sum(v["clinvar_cbe"] for v in exon_loci_map.values()),
                "clinvar_prime": sum(v["clinvar_prime"] for v in exon_loci_map.values()),
            },
            "dna_variants_and_cpgs": {
                "release": manifest["dna_variants_and_cpgs"]["build"],
                "license": manifest["dna_variants_and_cpgs"]["license"],
                "markers": len(dna_sites_raw),
                "clinvar_markers": sum(1 for r in dna_sites_raw if r["record_type"] == "clinvar_pathogenic"),
                "longevity_markers": sum(1 for r in dna_sites_raw if r["record_type"] == "longevity_variant"),
                "cpg_markers": sum(1 for r in dna_sites_raw if r["record_type"] == "aging_cpg"),
                "promoter_cpgs": sum(1 for r in dna_sites_raw if r["record_type"] == "aging_cpg" and r["region_class"] == "promoter_2kb"),
            },
            "dna_regulatory_ccres": {
                "release": manifest["dna_regulatory_ccres"]["build"],
                "license": manifest["dna_regulatory_ccres"]["license"],
                "elements": len(dna_ccres_raw),
                "genes": len(dna_ccres_map),
                "pls_promoters": sum(1 for r in dna_ccres_raw if r["ccre_class"] == "PLS"),
                "enhancers": sum(1 for r in dna_ccres_raw if r["ccre_class"] in ("pELS", "dELS")),
                "marker_overlaps": sum(1 for r in dna_ccres_raw if int(r.get("overlaps_marker_count") or "0") > 0),
            },
            "dna_guide_designs": {
                "release": manifest["dna_guide_designs"]["build"],
                "license": manifest["dna_guide_designs"]["license"],
                "variants": len(dna_guides_raw),
                "be_ngg": sum(1 for r in dna_guides_raw if r["design_mode"] in ("ABE_NGG", "CBE_NGG")),
                "be_ng": sum(1 for r in dna_guides_raw if r["design_mode"] in ("ABE_NG", "CBE_NG")),
                "be_zero_bystander": sum(
                    1
                    for r in dna_guides_raw
                    if r["design_mode"].startswith(("ABE_", "CBE_")) and r.get("bystander_count") == "0"
                ),
                "pe_ngg": sum(1 for r in dna_guides_raw if r["design_mode"] == "PE_NGG"),
            },
            "genomic_regimes": {
                "release": manifest["genomic_regimes"]["build"],
                "license": manifest["genomic_regimes"]["license"],
                "genes": len(genomic_regimes_raw),
                "safe_editable": sum(1 for r in genomic_regimes_raw if r["regime"] == "safe_editable"),
                "locked_clonal": sum(1 for r in genomic_regimes_raw if r["regime"] == "locked_clonal"),
                "essential_hub": sum(1 for r in genomic_regimes_raw if r["regime"] == "essential_hub"),
                "peripheral": sum(1 for r in genomic_regimes_raw if r["regime"] == "peripheral"),
                "uncapped_ccres_total": sum(int(r.get("ccre_total_uncapped") or 0) for r in genomic_regimes_raw),
            },
            "dna_epigenetic_guides": {
                "release": manifest["dna_epigenetic_guides"]["build"],
                "license": manifest["dna_epigenetic_guides"]["license"],
                "guides": len(dna_epi_guides_raw),
                "genes": len(dna_epi_guides_map),
                "cpg_guides": sum(1 for r in dna_epi_guides_raw if r["target_kind"] == "aging_cpg"),
                "ccre_guides": sum(1 for r in dna_epi_guides_raw if r["target_kind"] == "encode_ccre"),
                "spcas9_ngg": sum(1 for r in dna_epi_guides_raw if r["pam_class"] == "SpCas9_NGG"),
            },
            "dna_tf_motifs": {
                "release": manifest["dna_tf_motifs"]["build"],
                "license": manifest["dna_tf_motifs"]["license"],
                "hits": len(dna_tf_motifs_raw),
                "genes": len(dna_tf_motifs_map),
                "matrices": len({r["matrix_id"] for r in dna_tf_motifs_raw}),
                "cpg_spanning": sum(1 for r in dna_tf_motifs_raw if r["overlaps_cpg"] == "1"),
                "guide_overlapping": sum(1 for r in dna_tf_motifs_raw if r["overlaps_guide"] == "1"),
            },
            "dna_3d_enhancer_links": {
                "release": manifest["dna_3d_enhancer_links"]["build"],
                "license": manifest["dna_3d_enhancer_links"]["license"],
                "links": len(dna_3d_enh_raw),
                "genes": len(dna_3d_enh_map),
                "organs": 7,
                "organ_specific_clean": sum(1 for r in dna_3d_enh_raw if r["specificity_class"] == "organ_specific_clean"),
                "genes_with_clean_organ": len({r["entrez"] for r in dna_3d_enh_raw if r["specificity_class"] == "organ_specific_clean"}),
                "zero_bystander": sum(1 for r in dna_3d_enh_raw if r["bystander_count"] == "0"),
                "essential_bystander_flagged": sum(1 for r in dna_3d_enh_raw if r["bystander_essential"]),
            },
            "dna_organ_enhancer_guides": {
                "release": manifest["dna_organ_enhancer_guides"]["build"],
                "license": manifest["dna_organ_enhancer_guides"]["license"],
                "guides": len(dna_org_enh_guides_raw),
                "genes": len({r["entrez"] for r in dna_org_enh_guides_raw}),
                "spcas9_ngg": sum(1 for r in dna_org_enh_guides_raw if r["pam_class"] == "SpCas9_NGG"),
                "seed_clean": sum(1 for r in dna_org_enh_guides_raw if r["seed_clean"] == "1"),
                "organs": len({r["organ"] for r in dna_org_enh_guides_raw}),
                "mapped_pairs": len(dna_org_enh_guides_map),
            },
            "dna_causal_cpg_clocks": {
                "release": manifest["dna_causal_cpg_clocks"]["build"],
                "license": manifest["dna_causal_cpg_clocks"]["license"],
                "probes": len(dna_causal_cpg_raw),
                "damage_probes": sum(1 for r in dna_causal_cpg_raw if r["damage_coef"]),
                "adapt_probes": sum(1 for r in dna_causal_cpg_raw if r["adapt_coef"]),
                "causage_probes": sum(1 for r in dna_causal_cpg_raw if r["causage_coef"]),
                "halo_genes": len(dna_causal_cpg_map),
                "damage_guides": sum(1 for r in dna_causal_cpg_raw if r["guide_spacer"]),
            },
            "dna_crispri_enhancers": {
                "release": manifest["dna_crispri_enhancers"]["build"],
                "license": manifest["dna_crispri_enhancers"]["license"],
                "perturbations": len(dna_crispri_raw),
                "genes": len(dna_crispri_map),
                "positive_enhancers": sum(1 for r in dna_crispri_raw if r["regulated"] == "1" or r["significant"] == "1"),
                "positive_genes": len({r["entrez"] for r in dna_crispri_raw if r["regulated"] == "1" or r["significant"] == "1"}),
                "re2g_validated": sum(1 for r in dna_crispri_raw if (r["regulated"] == "1" or r["significant"] == "1") and r["overlapping_re2g_id"]),
                "cell_types": len({r["cell_type"] for r in dna_crispri_raw if r["cell_type"]}),
            },
            "human_aging_splicing": {
                "release": manifest["human_aging_splicing"]["build"],
                "license": manifest["human_aging_splicing"]["license"],
                "events": len(aging_splicing_raw),
                "genes": len(aging_splicing_map),
                "multi_tissue": sum(1 for r in aging_splicing_raw if int(r["age_altered_tissues"]) >= 2),
                "skipped_exons": sum(1 for r in aging_splicing_raw if r["event_type"] == "SE"),
                "retained_introns": sum(1 for r in aging_splicing_raw if r["event_type"] == "RI"),
            },
            "pan_tissue_somatic_clones": {
                "release": manifest["pan_tissue_somatic_clones"]["build"],
                "license": manifest["pan_tissue_somatic_clones"]["license"],
                "rows": len(pan_somatic_raw),
                "genes": len(pan_somatic_map),
                "tissues": len({r["tissue"] for r in pan_somatic_raw}),
                "multi_tissue_genes": sum(1 for lst in pan_somatic_map.values() if len(lst) >= 2),
                "positively_selected_genes": sum(1 for lst in pan_somatic_map.values() if any(x["positively_selected"] for x in lst)),
            },
            "mtdna_genetics": {
                "release": manifest["mtdna_genetics"]["build"],
                "license": manifest["mtdna_genetics"]["license"],
                "genes": len(mtdna_raw),
                "chong_gwas": sum(1 for v in mtdna_map.values() if v["in_chong_gwas"]),
                "chong_exwas": sum(1 for v in mtdna_map.values() if v["in_chong_exwas"]),
                "gupta_heteroplasmy": sum(1 for v in mtdna_map.values() if v["in_gupta_heteroplasmy"]),
                "lof_increases": sum(1 for v in mtdna_map.values() if v["mtdna_effect"] == "lof_increases_mtdna_cn"),
                "lof_decreases": sum(1 for v in mtdna_map.values() if v["mtdna_effect"] == "lof_decreases_mtdna_cn"),
            },
            "somatic_tissue_mutations": {
                "release": manifest["somatic_tissue_mutations"]["build"],
                "license": manifest["somatic_tissue_mutations"]["license"],
                "genes": len(somatic_tissue_raw),
                "total_mutations": sum(v["somatic_mut_count"] for v in somatic_tissue_map.values()),
                "recurrent_multi_donor": sum(1 for v in somatic_tissue_map.values() if v["donor_count"] >= 2),
            },
            "mammal_somatic_rates": {
                "release": manifest["mammal_somatic_rates"]["build"],
                "license": manifest["mammal_somatic_rates"]["license"],
                "species": len(mammal_rates_raw),
                "human_rate": next((r["sbs_per_genome_per_year"] for r in mammal_rates_rows if r["species"] == "Human"), None),
                "mouse_rate": next((r["sbs_per_genome_per_year"] for r in mammal_rates_rows if r["species"] == "Mouse"), None),
            },
            "transient_reprogramming": {
                "release": manifest["transient_reprogramming"]["build"],
                "license": manifest["transient_reprogramming"]["license"],
                "genes": len(transient_reprog_raw),
                "fibroblast": sum(1 for v in transient_reprog_map.values() if "fibroblast" in v["cell_types"]),
                "endothelial": sum(1 for v in transient_reprog_map.values() if "endothelial" in v["cell_types"]),
                "both_celltypes": sum(1 for v in transient_reprog_map.values() if len(v["cell_types"]) >= 2),
                "consensus_with_gill": sum(
                    1 for p in gene_profiles.values()
                    if p.get("transient_reprogramming") and (p.get("human_interventions") or {}).get("mptr_state")
                ),
            },
            "mammal_longevity_evolution": {
                "release": manifest["mammal_longevity_evolution"]["build"],
                "license": manifest["mammal_longevity_evolution"]["license"],
                "genes": len(mammal_evo_raw),
                "constrained": sum(1 for v in mammal_evo_map.values() if v["evolution_class"] == "constrained_long_lived"),
                "accelerated": sum(1 for v in mammal_evo_map.values() if v["evolution_class"] == "accelerated_long_lived"),
                "dual_signal": sum(1 for v in mammal_evo_map.values() if v["evolution_class"] == "dual_longevity_signal"),
            },
        },
        "summary": {
            "pan_organ_single_cell": {
                "organs_profiled": 6,
                "covered_genes": sum(1 for p in gene_profiles.values() if p["sc_organ_count"] >= 1),
                "multi_organ_4plus": sum(1 for p in gene_profiles.values() if p["sc_organ_count"] >= 4),
                "multi_organ_5plus": sum(1 for p in gene_profiles.values() if p["sc_organ_count"] >= 5),
                "all_6_organs": sum(1 for p in gene_profiles.values() if p["sc_organ_count"] == 6),
            },
            "dna_summary": {
                "single_aav_genes": sum(1 for p in gene_profiles.values() if (p.get("dna_arch") or {}).get("aav_fit") == "single_aav"),
                "dna_repair_genes": sum(1 for p in gene_profiles.values() if (p.get("dna_arch") or {}).get("is_dna_repair")),
                "progeroid_genes": sum(1 for p in gene_profiles.values() if (p.get("dna_arch") or {}).get("progeroid_syndromes")),
                "mtdna_genes": len(mtdna_raw),
                "somatic_stomach_genes": len(somatic_tissue_raw),
                "pan_tissue_somatic_genes": len(pan_somatic_map),
                "multi_tissue_somatic_genes": sum(1 for lst in pan_somatic_map.values() if len(lst) >= 2),
                "base_editable_clinvar_genes": sum(
                    1 for v in exon_loci_map.values() if (v["clinvar_abe"] + v["clinvar_cbe"]) > 0
                ),
                "promoter_cpg_genes": sum(
                    1 for p in gene_profiles.values() if ((p.get("dna_locus_summary") or {}).get("promoter_cpgs") or 0) > 0
                ),
                "consensus_reset_genes": sum(
                    1 for p in gene_profiles.values()
                    if p.get("transient_reprogramming") and (p.get("human_interventions") or {}).get("mptr_state")
                ),
                "mammal_evolution_genes": len(mammal_evo_raw),
                "mammal_somatic_species": len(mammal_rates_rows),
            },
        },
        "processes": processes,
        "age_diseases": age_diseases,
        "reactions": {
            ev: {k: v for k, v in event_info[ev].items() if k != "id"}
            for ev in sorted(used_events)
        },
        "gene_profiles": gene_profiles,
        "senmayo_panel": senmayo_panel,
        "reaction_pairs": reaction_pairs,
        "gap_candidates": gap_candidates,
        "switchpoint_reactions": switchpoint_reactions,
        "process_bridges": process_bridges,
        "causal_interactions": causal_interactions,
        "chemical_modulators": chemical_modulators,
        "clinical_drugs": clinical_drugs,
        "nia_itp_outcomes": _nia_itp_outcomes(),
        "organ_aging_signatures": organ_aging_sigs,
        "lincs_l1000_drugs": lincs_map,
        "drug_pharmacovigilance": drug_pv_map,
        "drug_bbb": drug_bbb_map,
        "drug_senolytics": drug_senolytic_map,
        "mammal_somatic_rates": mammal_rates_rows,
    }


def consecutive_reactions_for_pair(entrez_a: str, entrez_b: str, sym_a: str, sym_b: str) -> list[dict]:
    """Find directed diagram product->input steps connecting two distinct genes."""
    _, reactions_data, gene_events_data, figures_data, _ = _reactome_bundle()
    events = gene_events_data["events"]
    seen: set[tuple[str, str, str, str]] = set()
    links = []
    for diagram_id in sorted(reactions_data):
        rows = reactions_data[diagram_id]
        by_glyph = {row["glyph"]: row for row in rows}
        diagram_name = figures_data["figures"][diagram_id]["name"]
        for upstream in rows:
            ev1 = upstream.get("reactome")
            if not ev1:
                continue
            g1 = events.get(ev1, {})
            for step in upstream.get("productUses", []):
                downstream = by_glyph.get(step["reactionGlyph"])
                if not downstream:
                    continue
                ev2 = downstream.get("reactome")
                if not ev2 or ev1 == ev2:
                    continue
                g2 = events.get(ev2, {})
                for src_id, src_sym, dst_id, dst_sym in (
                    (entrez_a, sym_a, entrez_b, sym_b),
                    (entrez_b, sym_b, entrez_a, sym_a),
                ):
                    if src_id in g1 and dst_id in g2 and src_id not in g2 and dst_id not in g1:
                        key = (diagram_id, upstream["glyph"], downstream["glyph"], step["participant"])
                        if key in seen:
                            continue
                        seen.add(key)
                        links.append({
                            "diagram": diagram_id,
                            "diagram_name": diagram_name,
                            "from_reaction": ev1,
                            "from_name": upstream["name"],
                            "from_glyph": upstream["glyph"],
                            "from_gene": src_sym,
                            "participant": step["participant"],
                            "to_reaction": ev2,
                            "to_name": downstream["name"],
                            "to_glyph": downstream["glyph"],
                            "to_gene": dst_sym,
                        })
    links.sort(key=lambda row: (row["diagram_name"], row["from_name"], row["to_name"], row["participant"]))
    return links


def resolve_gene_entity(entities: dict, term: str) -> dict | None:
    """Resolve a human atlas gene by symbol, entity ID, NCBI Gene ID, or unique alias."""
    needle = term.strip().casefold()
    if not needle:
        return None
    genes = [e for e in entities.values() if e["type"] == "Gene"]
    for gene in genes:
        if needle in {
            gene["label"].casefold(),
            gene["id"].casefold(),
            str(gene.get("ids", {}).get("entrez", "")).casefold(),
        }:
            return gene
    alias_hits = [
        gene for gene in genes
        if needle in {a.casefold() for a in gene.get("aliases", [])}
        or needle in {a.casefold() for a in entity_aliases(gene["label"], "Gene")}
    ]
    return alias_hits[0] if len(alias_hits) == 1 else None


def _net_path_polarity(steps: list[dict]) -> str:
    sign = 1
    for step in steps:
        pol = step["polarity"]
        if pol == "activates":
            continue
        if pol == "inhibits":
            sign = -sign
        elif pol == "mixed":
            return "mixed"
        else:
            return "unknown"
    return "activates" if sign > 0 else "inhibits"


def shortest_causal_paths(
    causal_interactions: list[dict],
    source_id: str,
    target_id: str,
    max_hops: int = 3,
    max_paths: int = 6,
) -> list[dict]:
    """Find shortest directed SIGNOR causal paths from source_id to target_id (up to max_hops)."""
    adj: dict[str, list[dict]] = defaultdict(list)
    for edge in causal_interactions:
        adj[edge["from_id"]].append(edge)

    queue: deque[tuple[str, list[dict]]] = deque([(source_id, [])])
    found: list[list[dict]] = []
    shortest_len: int | None = None
    best_depth: dict[str, int] = {source_id: 0}

    while queue:
        node, path = queue.popleft()
        depth = len(path)
        if shortest_len is not None and depth >= shortest_len:
            continue
        if depth >= max_hops:
            continue
        visited = {source_id} | {step["to_id"] for step in path}
        for edge in adj.get(node, ()):
            nxt = edge["to_id"]
            if nxt in visited:
                continue
            next_path = [*path, edge]
            if nxt == target_id:
                shortest_len = len(next_path)
                found.append(next_path)
                continue
            prev_depth = best_depth.get(nxt)
            if prev_depth is None or depth + 1 <= prev_depth:
                best_depth[nxt] = depth + 1
                queue.append((nxt, next_path))

    def rank(steps: list[dict]):
        direct_all = all(s["direct"] for s in steps)
        min_pmids = min(len(s["pmids"]) for s in steps)
        total_pmids = sum(len(s["pmids"]) for s in steps)
        nodes = [steps[0]["from"]] + [s["to"] for s in steps]
        return (not direct_all, -min_pmids, -total_pmids, nodes)

    found.sort(key=rank)
    out = []
    for steps in found[:max_paths]:
        out.append({
            "hops": len(steps),
            "nodes": [steps[0]["from"]] + [s["to"] for s in steps],
            "net_effect": _net_path_polarity(steps),
            "steps": [
                {
                    "from": s["from"],
                    "to": s["to"],
                    "polarity": s["polarity"],
                    "mechanisms": s["mechanisms"],
                    "residues": s["residues"],
                    "direct": s["direct"],
                    "pmids": s["pmids"][:3],
                }
                for s in steps
            ],
        })
    return out


def _fisher_right_tail(overlap: int, set_size: int, query_size: int, universe: int) -> float:
    """Exact right-tailed hypergeometric (Fisher exact) p-value using integer combinations."""
    if overlap <= 0 or set_size <= 0 or query_size <= 0 or universe <= 0:
        return 1.0
    max_k = min(set_size, query_size)
    denom = math.comb(universe, query_size)
    num = sum(
        math.comb(set_size, k) * math.comb(universe - set_size, query_size - k)
        for k in range(overlap, max_k + 1)
    )
    return min(1.0, num / denom)


def _bh_fdr(p_values: list[float]) -> list[float]:
    """Benjamini-Hochberg adjusted q-values preserving input order."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(p_values), key=lambda kv: kv[1])
    adjusted = [1.0] * m
    running = 1.0
    for rank_rev, (orig_idx, pval) in enumerate(reversed(indexed)):
        rank = m - rank_rev
        running = min(running, pval * m / rank)
        adjusted[orig_idx] = min(1.0, running)
    return adjusted


_ENRICH_HUMAN_ORGANS: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    ("brain", "Brain", ("brain",)),
    ("immune", "Immune & blood", ("immune",)),
    ("vascular", "Vascular & artery", ("artery",)),
    ("heart", "Heart", ("heart",)),
    ("liver", "Liver", ("liver",)),
    ("kidney", "Kidney", ("kidney",)),
    ("lung", "Lung", ("lung",)),
    ("muscle", "Skeletal muscle", ("muscle",)),
    ("adipose", "Adipose", ("adipose",)),
    ("skin", "Skin", ()),
)

_ENRICH_CRITICAL_CELLS: tuple[tuple[str, str], ...] = (
    ("platelets", "Platelets"),
    ("cardiomyocytes", "Cardiomyocytes"),
    ("brain_neurons", "Brain neurons"),
    ("hepatocytes", "Hepatocytes"),
)


def _clinical_stage_rank(stage: str | None) -> int:
    return {
        "APPROVAL": 4,
        "PHASE_4": 4,
        "PHASE_3": 3,
        "PHASE_2_3": 2,
        "PHASE_2": 2,
        "PHASE_1_2": 1,
        "PHASE_1": 1,
    }.get(stage or "", 0)


_SALT_SUFFIX_RE = re.compile(
    r"\s+(?:anhydrous|hydrochloride|dihydrochloride|mesylate|dimesylate|maleate|sodium|disodium|"
    r"potassium|sulfate|citrate|carbonate|fumarate|tartrate|tosylate|calcium|acetate|benzoate|"
    r"phosphate|pamoate|pidolate|propanediol|l-proline|hemifumarate|succinate|malate|besylate|"
    r"bromide|chloride|nitrate|gluconate|lactate|oxalate|triflate|tromethamine|olamine|meglumine)$",
    re.IGNORECASE,
)


def _canonical_compound_key(raw: str) -> str:
    k = raw.strip().lower()
    for _ in range(2):
        nxt = _SALT_SUFFIX_RE.sub("", k).strip()
        if nxt == k or len(nxt) < 4:
            break
        k = nxt
    return k


def _build_unified_compound_catalog(idx: dict) -> list[dict]:
    by_key: dict[str, dict] = {}
    for cd in idx.get("clinical_drugs", []):
        directional = [t for t in cd.get("targets", []) if t.get("polarity") in ("activates", "inhibits")]
        if not directional:
            continue
        key = _canonical_compound_key(cd["compound"])
        existing = by_key.get(key)
        if existing is not None:
            if (
                _clinical_stage_rank(cd.get("max_stage")) > _clinical_stage_rank(existing["max_stage"])
                or (
                    _clinical_stage_rank(cd.get("max_stage")) == _clinical_stage_rank(existing["max_stage"])
                    and len(cd["compound"]) < len(existing["compound"])
                )
            ):
                existing["compound"] = cd["compound"]
                existing["compound_id"] = cd["chembl_id"]
                existing["max_stage"] = cd.get("max_stage")
            if cd.get("non_oncology"):
                existing["non_oncology"] = True
            if not existing["drugage"] and cd.get("drugage"):
                existing["drugage"] = cd.get("drugage")
            seen = {(t["gene_id"], t["polarity"]) for t in existing["targets"]}
            for t in directional:
                if (t["gene_id"], t["polarity"]) not in seen:
                    seen.add((t["gene_id"], t["polarity"]))
                    existing["targets"].append({
                        "gene_id": t["gene_id"],
                        "symbol": t["symbol"],
                        "polarity": t["polarity"],
                    })
            continue
        by_key[key] = {
            "compound": cd["compound"],
            "db": "ChEMBL",
            "compound_id": cd["chembl_id"],
            "is_clinical": True,
            "max_stage": cd.get("max_stage"),
            "non_oncology": bool(cd.get("non_oncology")),
            "drugage": cd.get("drugage"),
            "targets": [
                {"gene_id": t["gene_id"], "symbol": t["symbol"], "polarity": t["polarity"]}
                for t in directional
            ],
        }

    signor_by_name: dict[str, list[dict]] = defaultdict(list)
    for m in idx.get("chemical_modulators", []):
        signor_by_name[m["compound"]].append(m)

    for cname, mods in signor_by_name.items():
        key = _canonical_compound_key(cname)
        existing = by_key.get(key)
        if existing is not None:
            seen = {(t["gene_id"], t["polarity"]) for t in existing["targets"]}
            for m in mods:
                if m["polarity"] in ("activates", "inhibits") and (m["gene_id"], m["polarity"]) not in seen:
                    seen.add((m["gene_id"], m["polarity"]))
                    existing["targets"].append({
                        "gene_id": m["gene_id"],
                        "symbol": m["gene"],
                        "polarity": m["polarity"],
                    })
            if not existing["drugage"] and mods[0].get("drugage"):
                existing["drugage"] = mods[0]["drugage"]
        else:
            by_key[key] = {
                "compound": cname,
                "db": mods[0]["db"],
                "compound_id": mods[0]["compound_id"],
                "is_clinical": False,
                "max_stage": None,
                "non_oncology": False,
                "drugage": mods[0].get("drugage"),
                "targets": [
                    {"gene_id": m["gene_id"], "symbol": m["gene"], "polarity": m["polarity"]}
                    for m in mods
                ],
            }
    return list(by_key.values())


def _slice_compound_hits(rows: list[dict], top_clinical: int, top_research: int) -> list[dict]:
    clin = [r for r in rows if r["is_clinical"]]
    head = clin[:top_clinical]
    seen = {r["compound"] for r in head}
    extra_safe = [r for r in clin if r["safety_risk"] != "high" and r["compound"] not in seen][:15]
    research = [r for r in rows if not r["is_clinical"]][:top_research]
    return head + extra_safe + research


def _assess_compound_safety(targets: list[dict], prof_by_id: dict[str, dict]) -> dict:
    high_flags: list[str] = []
    mod_flags: list[str] = []
    suppresses = False
    induces = False
    for t in targets:
        prof = prof_by_id.get(t["gene_id"])
        if not prof:
            continue
        sym = prof["symbol"]
        sc_cells = (prof.get("single_cell") or {}).get("cells") or {}
        for cell_key, cell_label in _ENRICH_CRITICAL_CELLS:
            ncpm = float(sc_cells.get(cell_key) or 0.0)
            if ncpm >= 50.0:
                high_flags.append(f"{cell_label} {round(ncpm)} nCPM ({sym})")
            elif ncpm >= 15.0:
                mod_flags.append(f"{cell_label} {round(ncpm)} nCPM ({sym})")
        if int((prof.get("clinical_trials") or {}).get("safety_stopped") or 0) > 0:
            high_flags.append(f"Safety-stopped trial ({sym})")
        clin = prof.get("clinical") or {}
        if t.get("polarity") == "inhibits" and clin.get("is_essential") is True:
            mod_flags.append(f"Essential gene ({sym})")
        if int(clin.get("safety_liability_count") or 0) > 0:
            mod_flags.append(f"OT safety flag ({sym})")
        if t.get("polarity") == "inhibits":
            sasp_net = (prof.get("perturbseq") or {}).get("senmayo_net_suppression")
            if isinstance(sasp_net, (int, float)):
                if sasp_net > 0:
                    suppresses = True
                elif sasp_net < 0:
                    induces = True

    flags = list(dict.fromkeys(high_flags + mod_flags))[:4]
    if high_flags or len(mod_flags) >= 2:
        risk = "high"
    elif len(mod_flags) == 1:
        risk = "moderate"
    else:
        risk = "low"
    crispri = "suppresses" if suppresses else ("induces" if induces else None)
    return {"safety_risk": risk, "safety_flags": flags, "crispri_sasp": crispri}


def enrich_gene_set(entities: dict, relations: list[dict], terms: list[str]) -> dict:
    """Compute Fisher exact + BH-FDR aging, senescence and pathway enrichment on HALO's 1,060-gene atlas."""
    cleaned: list[str] = []
    seen_terms: set[str] = set()
    for raw in terms:
        for token in re.split(r"[\s,;\t]+", raw.strip()):
            tok = token.strip()
            if tok and tok.casefold() not in seen_terms:
                seen_terms.add(tok.casefold())
                cleaned.append(tok)

    matched_entities: dict[str, dict] = {}
    unmatched: list[str] = []
    for token in cleaned:
        gene = resolve_gene_entity(entities, token)
        if gene:
            matched_entities[gene["id"]] = gene
        else:
            unmatched.append(token)

    idx = cross_source_index(entities, relations)
    profiles = idx["gene_profiles"]
    universe = len(profiles)
    matched_entrez = {g["ids"]["entrez"] for g in matched_entities.values() if g.get("ids", {}).get("entrez")}
    matched_ids = set(matched_entities)
    q_size = len(matched_entrez)

    matched_list = sorted(
        (profiles[e] for e in matched_entrez if e in profiles),
        key=lambda row: row["symbol"],
    )

    def _enrich_groups(groups: list[tuple[str, str, set[str]]]) -> list[dict]:
        rows = []
        for gid, label, bg_set in groups:
            overlap_ids = sorted(matched_entrez & bg_set, key=lambda e: profiles[e]["symbol"])
            k = len(overlap_ids)
            m = len(bg_set)
            expected = (q_size * m / universe) if universe and q_size else 0.0
            fold = round(k / expected, 2) if expected > 0 else 0.0
            pval = _fisher_right_tail(k, m, q_size, universe) if q_size and k else 1.0
            rows.append({
                "id": gid,
                "name": label,
                "overlap": k,
                "background": m,
                "fold_enrichment": fold,
                "p_value": pval,
                "genes": [profiles[e]["symbol"] for e in overlap_ids],
            })
        qvals = _bh_fdr([r["p_value"] for r in rows])
        for row, qv in zip(rows, qvals):
            row["fdr"] = qv
        rows.sort(key=lambda r: (r["p_value"], -r["overlap"], r["name"]))
        return rows

    # 1. Senescence & GenAge category balance
    senescence_groups = [
        ("induces", "Induces cellular senescence (CellAge)", {e for e, p in profiles.items() if p["cellage_effect"] == "Induces"}),
        ("inhibits", "Inhibits cellular senescence (CellAge)", {e for e, p in profiles.items() if p["cellage_effect"] == "Inhibits"}),
        ("unclear", "Unclear senescence effect (CellAge)", {e for e, p in profiles.items() if p["cellage_effect"] in ("Unclear", "Mixed")}),
        ("non_cancer", "Tested in non-cancer cells (CellAge)", {e for e, p in profiles.items() if p["cellage_cancer"] == "No"}),
        ("cancer", "Tested in cancer cells (CellAge)", {e for e, p in profiles.items() if p["cellage_cancer"] == "Yes"}),
        ("genage", "Listed in GenAge Human", {e for e, p in profiles.items() if p["genage_basis"]}),
        ("genage_only", "GenAge Human without CellAge record", {e for e, p in profiles.items() if p["genage_basis"] and not p["cellage_effect"]}),
        ("senmayo", "SenMayo in-vivo SASP signature (Saul et al., 2022)", {e for e, p in profiles.items() if p.get("senmayo")}),
    ]
    senescence_enrichment = _enrich_groups(senescence_groups)

    # 2. GenAge inclusion basis tags
    basis_sets: dict[str, set[str]] = defaultdict(set)
    for entrez, prof in profiles.items():
        if prof["genage_basis"]:
            for tag in prof["genage_basis"].split(","):
                clean = tag.strip()
                if clean:
                    basis_sets[clean].add(entrez)
    genage_basis_enrichment = _enrich_groups(
        [(tag, f"GenAge basis: {tag}", members) for tag, members in sorted(basis_sets.items())]
    )

    # 3. 14 Reactome aging processes
    proc_sets: dict[str, set[str]] = defaultdict(set)
    for entrez, prof in profiles.items():
        for pid in prof["processes"]:
            proc_sets[pid].add(entrez)
    process_enrichment = _enrich_groups(
        [(p["id"], p["name"], proc_sets[p["id"]]) for p in idx["processes"]]
    )

    # 3b. 10 human aging organs (GTEx enriched organs + Oh 2023 organ plasma clocks)
    organ_enrichment = _enrich_groups([
        (
            org_key,
            org_label,
            {
                e for e, p in profiles.items()
                if org_key in ((p.get("tissue_expression") or {}).get("enriched_organs") or ())
                or ((p.get("plasma_biomarker") or {}).get("organ_clock") or "").lower() in org_clocks
            },
        )
        for org_key, org_label, org_clocks in _ENRICH_HUMAN_ORGANS
    ])

    # 4. Opposing-senescence Reactome switchpoint reactions hit
    matched_syms = {p["symbol"] for p in matched_list}
    switchpoints_hit = []
    for rxn in idx["switchpoint_reactions"]:
        members = rxn["induces"] + rxn["inhibits"] + rxn["unclear"] + rxn["genage_only"]
        hits = sorted(matched_syms & set(members))
        if not hits:
            continue
        switchpoints_hit.append({
            "id": rxn["id"],
            "name": rxn["name"],
            "diagram": rxn["diagram"],
            "glyph": rxn["glyph"],
            "matched_genes": hits,
            "matched_induces": sorted(matched_syms & set(rxn["induces"])),
            "matched_inhibits": sorted(matched_syms & set(rxn["inhibits"])),
            "total_induces": len(rxn["induces"]),
            "total_inhibits": len(rxn["inhibits"]),
        })
    switchpoints_hit.sort(
        key=lambda r: (
            -(len(r["matched_induces"]) > 0 and len(r["matched_inhibits"]) > 0),
            -len(r["matched_genes"]),
            r["name"],
        )
    )

    # 5. GenAge-only gap candidates inside the query
    gap_hits = [row for row in idx["gap_candidates"] if row["entrez"] in matched_entrez]

    # 6. Induced causal (SIGNOR) and physical (BioGRID) subnetworks inside the query
    internal_causal = [
        edge for edge in idx["causal_interactions"]
        if edge["from_id"] in matched_ids and edge["to_id"] in matched_ids
    ]
    internal_physical = []
    for rel in relations:
        if rel.get("extraction_method") != "biogrid_release":
            continue
        if rel["from"] in matched_ids and rel["to"] in matched_ids:
            pmids = {ev["pmid"] for ev in rel["evidence"] if ev.get("pmid")}
            internal_physical.append({
                "relation_id": rel["id"],
                "genes": sorted([entities[rel["from"]]["label"], entities[rel["to"]]["label"]]),
                "assays": len(rel["evidence"]),
                "papers": len(pmids),
            })
    internal_physical.sort(key=lambda r: (-r["papers"], -r["assays"], r["genes"]))

    # 7. Chemical modulators (SIGNOR + DrugAge) targeting matched genes
    chemical_hits = [
        row for row in idx["chemical_modulators"]
        if row["gene_id"] in matched_ids
    ]

    # 8. Upstream SIGNOR 1-hop master regulators & 2-hop compound directional reversibility
    reg_map: dict[tuple[str, str], dict[str, list[str]]] = defaultdict(lambda: {"activates": [], "inhibits": [], "mixed": []})
    adj: dict[str, list[dict]] = defaultdict(list)
    for edge in idx["causal_interactions"]:
        adj[edge["from_id"]].append(edge)
        if edge["to_id"] in matched_ids:
            bucket = edge["polarity"] if edge["polarity"] in ("activates", "inhibits") else "mixed"
            reg_map[(edge["from"], edge["from_id"])][bucket].append(edge["to"])

    upstream_regulators = []
    for (reg_sym, reg_id), buckets in reg_map.items():
        act = sorted(set(buckets["activates"]))
        inh = sorted(set(buckets["inhibits"]))
        mix = sorted(set(buckets["mixed"]))
        tot = len(act) + len(inh) + len(mix)
        if tot < 2 and q_size >= 4:
            continue
        upstream_regulators.append({
            "symbol": reg_sym,
            "id": reg_id,
            "in_query": reg_id in matched_ids,
            "total_hits": tot,
            "activates_genes": act,
            "inhibits_genes": inh,
            "mixed_genes": mix,
        })
    upstream_regulators.sort(key=lambda r: (-r["total_hits"], -len(r["activates_genes"]), r["symbol"]))

    by_id_sym = {p["id"]: p["symbol"] for p in profiles.values()}
    prof_by_id = {p["id"]: p for p in profiles.values()}
    catalog = _build_unified_compound_catalog(idx)
    lincs_lookup = _build_lincs_lookup(idx)
    matched_sym_set = {by_id_sym[i] for i in matched_ids if i in by_id_sym}

    repurposing_compounds = []
    if q_size >= 2:
        for entry in catalog:
            targets = entry["targets"]
            seed_ids = {t["gene_id"] for t in targets}
            st_map = {t["gene_id"]: _state_label({_edge_sign(t["polarity"])}) for t in targets}
            rs: dict[str, set[int]] = defaultdict(set)
            hop1: set[str] = set()
            for t in targets:
                s0 = _edge_sign(t["polarity"])
                for e in adj.get(t["gene_id"], ()):
                    if e["to_id"] not in seed_ids:
                        hop1.add(e["to_id"])
                        rs[e["to_id"]].add(s0 * _edge_sign(e["polarity"]))
            for nid in hop1:
                for e in adj.get(nid, ()):
                    if e["to_id"] not in seed_ids and e["to_id"] not in hop1:
                        es = _edge_sign(e["polarity"])
                        for ns in rs[nid]:
                            rs[e["to_id"]].add(ns * es)
            for nid, signs in rs.items():
                st_map[nid] = _state_label(signs)
            dec = sorted(by_id_sym[i] for i in matched_ids if st_map.get(i) == "decreased")
            inc = sorted(by_id_sym[i] for i in matched_ids if st_map.get(i) == "increased")
            conf = sorted(by_id_sym[i] for i in matched_ids if st_map.get(i) == "conflicting")
            if len(dec) + len(inc) < 2:
                continue
            safety = _assess_compound_safety(targets, prof_by_id)
            pv_rec = _lookup_pv(idx, entry["compound"])
            if pv_rec and pv_rec["withdrawn"]:
                safety["safety_risk"] = "high"
                safety["safety_flags"] = ["Market withdrawn"] + safety["safety_flags"][:3]
            elif pv_rec and pv_rec["black_box_warning"] and "FDA black-box warning" not in safety["safety_flags"]:
                if safety["safety_risk"] == "low":
                    safety["safety_risk"] = "moderate"
                safety["safety_flags"] = ["FDA black-box warning"] + safety["safety_flags"][:3]
            lincs_rec = lincs_lookup.get(_canonical_compound_key(entry["compound"]))
            lincs_info = None
            if lincs_rec:
                l_dn = sorted(matched_sym_set & set(lincs_rec["down_genes"]))
                l_up = sorted(matched_sym_set & set(lincs_rec["up_genes"]))
                l_net = len(l_dn) - len(l_up)
                l_conc = (
                    "confirmed"
                    if l_net >= 2 or (len(l_dn) >= 2 and len(l_up) == 0)
                    else ("divergent" if l_net <= -2 else ("mixed" if (l_dn or l_up) else "no_overlap"))
                )
                lincs_info = {
                    "lincs_name": lincs_rec["lincs_name"],
                    "down_in_query": l_dn,
                    "up_in_query": l_up,
                    "net_suppression": l_net,
                    "senmayo_net": lincs_rec["senmayo_net"],
                    "reverses_organs": lincs_rec["reverses_organs"],
                    "aggravates_organs": lincs_rec["aggravates_organs"],
                    "concordance": l_conc,
                }
            repurposing_compounds.append({
                "compound": entry["compound"],
                "db": entry["db"],
                "compound_id": entry["compound_id"],
                "is_clinical": entry["is_clinical"],
                "max_stage": entry["max_stage"],
                "non_oncology": entry["non_oncology"],
                "drugage": entry["drugage"],
                "targets": [{"symbol": t["symbol"], "polarity": t["polarity"]} for t in targets],
                "decreased_genes": dec,
                "increased_genes": inc,
                "conflicting_genes": conf,
                "total_directional": len(dec) + len(inc),
                "lincs": lincs_info,
                "pv": _compact_pv(pv_rec),
                **safety,
            })
        repurposing_compounds.sort(
            key=lambda r: (
                -len(r["decreased_genes"]),
                -r["total_directional"],
                -_clinical_stage_rank(r["max_stage"]),
                not bool(r["drugage"]),
                r["compound"],
            )
        )

    # 9. Full 125-gene SenMayo in-vivo SASP benchmark overlap (including SASP markers outside GenAge/CellAge)
    raw_upper = {tok.strip().upper() for tok in cleaned if tok.strip()}
    matched_syms_upper = {s.upper() for s in matched_syms}
    sm_atlas_hits = []
    sm_external_hits = []
    for entry in idx.get("senmayo_panel", []):
        sym_up = entry["symbol"].upper()
        halo_up = (entry["halo_symbol"] or "").upper()
        in_input = sym_up in raw_upper or (halo_up and halo_up in matched_syms_upper) or (entry["entrez"] and entry["entrez"] in matched_entrez)
        if not in_input:
            continue
        if entry["entrez"] and entry["entrez"] in profiles:
            sm_atlas_hits.append({
                "symbol": entry["halo_symbol"] or entry["symbol"],
                "id": profiles[entry["entrez"]]["id"],
                "state": entry["state"],
                "classification": entry["classification"],
                "cellage_effect": profiles[entry["entrez"]]["cellage_effect"],
                "clinical_stage": (profiles[entry["entrez"]].get("clinical") or {}).get("max_clinical_stage"),
            })
        else:
            sm_external_hits.append({
                "symbol": entry["symbol"],
                "state": entry["state"],
                "classification": entry["classification"],
            })

    # 10. Human intervention benchmark enrichment (MetaMEx exercise/inactivity + Gill 2022 OSKM)
    human_intervention_alignment = []
    for iv_id, iv_label, iv_cond in (
        ("metamex_tr", "Human resistance training (MetaMEx TR, FDR < 0.05)", lambda p: "tr" in (((p.get("human_interventions") or {}).get("metamex") or {}).get("modalities") or {})),
        ("metamex_ta", "Human endurance training (MetaMEx TA, FDR < 0.05)", lambda p: "ta" in (((p.get("human_interventions") or {}).get("metamex") or {}).get("modalities") or {})),
        ("metamex_in", "Human physical inactivity / bed rest (MetaMEx IN, FDR < 0.05)", lambda p: "in" in (((p.get("human_interventions") or {}).get("metamex") or {}).get("modalities") or {})),
        ("mptr_oskm", "Human OSKM partial reprogramming (Gill 2022 eLife)", lambda p: bool((p.get("human_interventions") or {}).get("mptr_state"))),
    ):
        bg_set = {e for e, p in profiles.items() if iv_cond(p)}
        ov_ids = matched_entrez & bg_set
        ov_syms = sorted(profiles[e]["symbol"] for e in ov_ids)
        pv = _fisher_right_tail(len(ov_ids), len(bg_set), q_size, universe)
        human_intervention_alignment.append({
            "id": iv_id,
            "label": iv_label,
            "overlap": len(ov_ids),
            "background": len(bg_set),
            "p_value": round(pv, 6),
            "genes": ov_syms[:12],
        })

    # 11. Single-cell senescence (SenePy 2025), immune clocks (Li 2025), aging waves (Shen 2024) & centenarians (SWISS100)
    sc_wave_raw = []
    for sw_id, sw_label, sw_cond in (
        ("senepy_universal", "Universal human single-cell senescence (SenePy 2025)", lambda p: bool((p.get("senepy") or {}).get("universal_human"))),
        ("senepy_hippocampus", "Human hippocampus senescent cells (SenePy 2025)", lambda p: bool((p.get("senepy") or {}).get("hippocampus_senescent"))),
        ("senepy_multi_tissue", "Multi-tissue in-vivo senescence (SenePy 2025)", lambda p: ((p.get("senepy") or {}).get("tissue_count") or 0) >= 2),
        ("sc_immune_multi", "Multi-lineage single-cell immune clocks (Li 2025)", lambda p: ((p.get("sc_immune_clock") or {}).get("lineage_count") or 0) >= 2),
        ("sc_immune_divergent", "Lineage-divergent immune clock genes (Li 2025)", lambda p: (p.get("sc_immune_clock") or {}).get("direction") == "lineage_divergent"),
        ("shen_crest_44", "Age ~44 mid-life aging wave (Shen 2024 Crest 1)", lambda p: bool((p.get("aging_wave") or {}).get("crest_44"))),
        ("shen_crest_60", "Age ~60 late-life aging wave (Shen 2024 Crest 2)", lambda p: bool((p.get("aging_wave") or {}).get("crest_60"))),
        ("shen_rapid_rise_60", "Age-60 rapid-rise clusters 2 & 5 (Shen 2024)", lambda p: (p.get("aging_wave") or {}).get("trajectory_pattern") == "rapid_rise_60"),
        ("centenarian_youth", "Youth-preserved in 100+y centenarians (SWISS100)", lambda p: (p.get("centenarian_proteome") or {}).get("centenarian_class") == "youth_preserved"),
        ("codd_telomere", "Causal human telomere length genetics (Codd 2021 N=472k)", lambda p: bool(p.get("telomere_genetics"))),
        ("kedlian_musc", "Human MuSC muscle stem cell aging (Kedlian 2024)", lambda p: bool((p.get("muscle_sc") or {}).get("musc_direction"))),
        ("kedlian_myofibers", "Human skeletal myofiber aging (Kedlian 2024)", lambda p: bool((p.get("muscle_sc") or {}).get("myofiber_direction"))),
        ("kedlian_nmj", "Human muscle NMJ / Schwann aging (Kedlian 2024)", lambda p: bool((p.get("muscle_sc") or {}).get("nmj_changed"))),
        ("basisty_core_sasp", "Core secreted SASP proteins across IR/RAS/ATV (Basisty 2020)", lambda p: bool((p.get("sasp_secretome") or {}).get("core_sasp_3inducers"))),
        ("basisty_exosome_sasp", "Exosome SASP cargo upregulated (Basisty 2020)", lambda p: bool((p.get("sasp_secretome") or {}).get("exosome_up"))),
        ("seaad_vulnerable_neurons", "SEA-AD vulnerable Sst/Pvalb brain neurons (Gabitto 2024)", lambda p: (p.get("brain_seaad") or {}).get("neuron_vulnerability") in ("dual_enriched", "dual_depleted", "sst_or_pvalb_enriched", "sst_or_pvalb_depleted", "discordant_interneuron")),
        ("heart_sc_aging", "Heart snRNA+snATAC aging (Read 2024)", lambda p: bool(p.get("heart_sc"))),
        ("adipose_sc_aging", "Adipose snRNA aging (Whytock 2024)", lambda p: bool(p.get("adipose_sc"))),
        ("skin_sc_aging", "Skin fibroblast scRNA aging (Sole-Boldo 2020)", lambda p: bool(p.get("skin_sc"))),
        ("pan_organ_sc_4plus", "Pan-organ single-cell aging (4+ of 6 organs)", lambda p: (p.get("sc_organ_count") or 0) >= 4),
        ("dna_repair_crew", "Human DNA repair crew (Reactome 98)", lambda p: bool((p.get("dna_arch") or {}).get("is_dna_repair"))),
        ("clinvar_base_editable", "ClinVar base-editable aging loci (ABE / CBE GRCh38)", lambda p: ((p.get("dna_locus_summary") or {}).get("clinvar_abe") or 0) + ((p.get("dna_locus_summary") or {}).get("clinvar_cbe") or 0) > 0),
        ("promoter_aging_cpg", "Promoter aging / mortality CpG sites (+-2 kb TSS)", lambda p: ((p.get("dna_locus_summary") or {}).get("promoter_cpgs") or 0) > 0),
        ("pan_tissue_somatic_driver", "Pan-tissue normal human somatic clone drivers (2+ tissues)", lambda p: len(p.get("pan_tissue_somatic") or []) >= 2),
        ("mtdna_nuclear_control", "Nuclear control of mitochondrial DNA (Chong 2022 / Gupta 2023)", lambda p: bool(p.get("mtdna_genetics"))),
        ("consensus_cell_reset", "Consensus human cell reset (Sarkar 2020 + Gill 2022)", lambda p: bool(p.get("transient_reprogramming") and (p.get("human_interventions") or {}).get("mptr_state"))),
        ("mammal_longevity_dna", "Long-lived mammal DNA constraint (Kowalczyk 2020, 61 mammals)", lambda p: bool((p.get("mammal_evolution") or {}).get("evolution_class") in ("constrained_long_lived", "dual_longevity_signal"))),
    ):
        bg_set = {e for e, p in profiles.items() if sw_cond(p)}
        ov_ids = matched_entrez & bg_set
        ov_syms = sorted(profiles[e]["symbol"] for e in ov_ids)
        pv = _fisher_right_tail(len(ov_ids), len(bg_set), q_size, universe)
        expected = round(q_size * len(bg_set) / universe, 2) if universe else 0.0
        sc_wave_raw.append({
            "id": sw_id,
            "label": sw_label,
            "overlap": len(ov_ids),
            "background": len(bg_set),
            "expected": expected,
            "fold_enrichment": round(len(ov_ids) / expected, 2) if expected > 0 else 0.0,
            "p_value": round(pv, 8),
            "genes": ov_syms[:12],
        })
    sw_fdrs = _bh_fdr([r["p_value"] for r in sc_wave_raw])
    for row, fdr in zip(sc_wave_raw, sw_fdrs):
        row["fdr"] = round(fdr, 8)
    sc_wave_raw.sort(key=lambda r: (r["p_value"], -r["overlap"], r["id"]))

    return {
        "background": {
            "universe_size": universe,
            "description": "Conditional on HALO's 1,060 human aging and cellular senescence atlas genes (exact one-sided Fisher test with Benjamini-Hochberg FDR).",
        },
        "sources": idx["sources"],
        "input_count": len(cleaned),
        "matched_count": q_size,
        "matched_genes": matched_list,
        "unmatched_terms": unmatched,
        "senescence_enrichment": senescence_enrichment,
        "genage_basis_enrichment": genage_basis_enrichment,
        "process_enrichment": process_enrichment,
        "organ_enrichment": organ_enrichment,
        "human_intervention_alignment": human_intervention_alignment,
        "single_cell_and_wave_enrichment": sc_wave_raw,
        "switchpoint_reactions": switchpoints_hit[:30],
        "gap_candidates_hit": gap_hits,
        "internal_causal_edges": internal_causal,
        "internal_physical_pairs": internal_physical,
        "chemical_modulators": chemical_hits,
        "upstream_regulators": upstream_regulators[:15],
        "repurposing_compounds": _slice_compound_hits(repurposing_compounds, 25, 15),
        "senmayo_benchmark": {
            "panel_size": len(idx.get("senmayo_panel", [])),
            "atlas_panel_overlap": sum(1 for e in idx.get("senmayo_panel", []) if e["entrez"]),
            "total_matched": len(sm_atlas_hits) + len(sm_external_hits),
            "atlas_matched": sm_atlas_hits,
            "external_sasp_matched": sm_external_hits,
        },
    }


def compare_pair(entities: dict, relations: list[dict], term_a: str, term_b: str) -> dict:
    """Build a multi-layer comparison report for two human atlas genes."""
    gene_a = resolve_gene_entity(entities, term_a)
    gene_b = resolve_gene_entity(entities, term_b)
    missing = [t for t, g in ((term_a, gene_a), (term_b, gene_b)) if not g]
    if missing:
        raise LookupError("No unique atlas gene matches: " + ", ".join(missing))
    assert gene_a and gene_b
    if gene_a["id"] == gene_b["id"]:
        raise ValueError(f"Both entries refer to {gene_a['label']}. Choose a different second gene.")

    pathways_data, reactions_data, gene_events_data, figures_data, papers_data = _reactome_bundle()
    manifest = source_manifest()
    _, entrez_to_eid, genage_basis, genage_url, cellage_rows, biogrid_pairs, biogrid_adj = _extract_layers(
        entities, relations
    )
    cellage_eff_map = {
        eid: _collapse({row["reported_effect"] for row in rows if row.get("reported_effect")})
        for eid, rows in cellage_rows.items()
    }
    causal_all, chem_all = _build_signor_layers(entities, entrez_to_eid, biogrid_pairs, cellage_eff_map)
    pathway_names = {pw["id"]: pw["name"] for pw in pathways_data["pathways"]}

    def gene_processes(entrez: str) -> list[dict]:
        found = set()
        for pw in pathways_data["pathways"]:
            if entrez in pw["genes"]:
                found.update(pw["topics"])
        return [{"id": pid, "name": pathway_names[pid]} for pid in sorted(found, key=lambda p: pathway_names[p])]

    ent_a, ent_b = gene_a["ids"]["entrez"], gene_b["ids"]["entrez"]
    pair_rel = biogrid_pairs.get((min(gene_a["id"], gene_b["id"]), max(gene_a["id"], gene_b["id"])))
    studies = [row for row in study_pairs(entities, relations) if pair_rel and row["relation_id"] == pair_rel["id"]]

    # Shared Reactome reactions
    shared_rxns = []
    event_occs: dict[str, list[dict]] = defaultdict(list)
    for diag_id in sorted(reactions_data):
        for row in reactions_data[diag_id]:
            ev = row.get("reactome")
            if ev:
                event_occs[ev].append({
                    "diagram": diag_id,
                    "diagram_name": figures_data["figures"][diag_id]["name"],
                    "glyph": row["glyph"],
                    "name": row["name"],
                })
    for ev_id, assigned in sorted(gene_events_data["events"].items()):
        if ent_a in assigned and ent_b in assigned and ev_id in event_occs:
            occs = event_occs[ev_id]
            shared_rxns.append({
                "id": ev_id,
                "name": occs[0]["name"],
                "url": f"https://reactome.org/content/detail/{ev_id}",
                "assignments": {ent_a: assigned[ent_a], ent_b: assigned[ent_b]},
                "occurrences": [
                    {"diagram": o["diagram"], "diagram_name": o["diagram_name"], "glyph": o["glyph"]}
                    for o in occs
                ],
            })
    shared_rxns.sort(key=lambda row: row["name"])

    obs_a, obs_b = cellage_rows.get(gene_a["id"], []), cellage_rows.get(gene_b["id"], [])
    eff_a = _collapse({row["reported_effect"] for row in obs_a if row.get("reported_effect")})
    eff_b = _collapse({row["reported_effect"] for row in obs_b if row.get("reported_effect")})
    c_a = _collapse({row["cancer_cell"] for row in obs_a if row.get("cancer_cell")})
    c_b = _collapse({row["cancer_cell"] for row in obs_b if row.get("cancer_cell")})
    pmids = sorted({row["pmid"] for row in obs_a + obs_b if row.get("pmid")})

    procs_a, procs_b = gene_processes(ent_a), gene_processes(ent_b)
    ids_a, ids_b = {p["id"] for p in procs_a}, {p["id"] for p in procs_b}

    mutual_ids = sorted(biogrid_adj.get(gene_a["id"], set()) & biogrid_adj.get(gene_b["id"], set()),
                        key=lambda eid: entities[eid]["label"])
    assay_methods = Counter(
        row["experimental_method"] for row in (pair_rel["evidence"] if pair_rel else [])
        if row.get("experimental_method")
    )

    direct_causal = [
        edge for edge in causal_all
        if {edge["from_id"], edge["to_id"]} == {gene_a["id"], gene_b["id"]}
    ]
    paths_ab = shortest_causal_paths(causal_all, gene_a["id"], gene_b["id"], max_hops=3, max_paths=5)
    paths_ba = shortest_causal_paths(causal_all, gene_b["id"], gene_a["id"], max_hops=3, max_paths=5)
    pair_chemicals = [
        row for row in chem_all
        if row["gene_id"] in (gene_a["id"], gene_b["id"])
    ]

    lm_map = _longevitymap_by_symbol()
    sig_map = _cellage_signatures_by_entrez()

    return {
        "organism": "Homo sapiens",
        "sources": {
            "genage": {"build": manifest["genage"]["build"], "url": manifest["genage"]["url"]},
            "biogrid": {"release": manifest["biogrid"]["build"], "url": manifest["biogrid"]["archive_url"]},
            "cellage": {"build": manifest["cellage"]["build"], "url": manifest["cellage"]["url"]},
            "cellage_signatures": {"build": manifest["cellage_signatures"]["build"], "url": manifest["cellage_signatures"]["url"]},
            "longevitymap": {"build": manifest["longevitymap"]["build"], "url": manifest["longevitymap"]["url"]},
            "reactome": {
                "release": pathways_data["release"],
                "diagram_count": len(figures_data["figures"]),
                "assignments": gene_events_data["source"],
            },
            "signor": {
                "release": manifest["signor"]["build"],
                "url": manifest["signor"]["url"],
                "license": manifest["signor"]["license"],
            },
            "drugage": {
                "build": manifest["drugage"]["build"],
                "url": manifest["drugage"]["url"],
                "license": manifest["drugage"]["license"],
            },
        },
        "genes": [
            {
                "id": gene_a["id"],
                "symbol": gene_a["label"],
                "ncbi_gene_id": ent_a,
                "genage": (
                    {"inclusion_basis": genage_basis[gene_a["id"]], "url": genage_url[gene_a["id"]]}
                    if gene_a["id"] in genage_basis else None
                ),
                "longevitymap": lm_map.get(gene_a["label"].upper()),
                "expression_signature": sig_map.get(ent_a),
                "processes": procs_a,
                "observations": obs_a,
            },
            {
                "id": gene_b["id"],
                "symbol": gene_b["label"],
                "ncbi_gene_id": ent_b,
                "genage": (
                    {"inclusion_basis": genage_basis[gene_b["id"]], "url": genage_url[gene_b["id"]]}
                    if gene_b["id"] in genage_basis else None
                ),
                "longevitymap": lm_map.get(gene_b["label"].upper()),
                "expression_signature": sig_map.get(ent_b),
                "processes": procs_b,
                "observations": obs_b,
            },
        ],
        "senescence_alignment": {
            "category": _pair_category(eff_a, eff_b, gene_a["id"] in genage_basis, gene_b["id"] in genage_basis),
            "effects": [eff_a, eff_b],
            "cancer_cells": [c_a, c_b],
            "context_match": _context_match(c_a, c_b),
        },
        "process_membership": {
            "shared": [p for p in procs_a if p["id"] in ids_b],
            "distinct_bridge": bool(ids_a and ids_b and not (ids_a & ids_b)),
        },
        "cellage_papers": {pmid: papers_data[pmid] for pmid in pmids if pmid in papers_data},
        "physical_association": (
            {
                "relation_id": pair_rel["id"],
                "from": pair_rel["from"],
                "to": pair_rel["to"],
                "symmetric": True,
                "assay_methods": dict(sorted(assay_methods.items(), key=lambda kv: (-kv[1], kv[0]))),
                "low_throughput_assays": sum(
                    "Low Throughput" in (row.get("throughput") or "") for row in pair_rel["evidence"]
                ),
                "assays": pair_rel["evidence"],
            }
            if pair_rel else None
        ),
        "mutual_physical_partners": [
            {"id": eid, "symbol": entities[eid]["label"]} for eid in mutual_ids
        ],
        "papers_in_both_sources": studies,
        "shared_reactions": shared_rxns,
        "consecutive_reactions": consecutive_reactions_for_pair(ent_a, ent_b, gene_a["label"], gene_b["label"]),
        "causal_interactions": direct_causal,
        "causal_paths": {
            "a_to_b": paths_ab,
            "b_to_a": paths_ba,
        },
        "chemical_modulators": pair_chemicals,
    }


def cross_source_tsv(payload: dict, table: str) -> str:
    """Serialize one analytical cross-source table as TSV."""
    if table not in CROSS_SOURCE_TABLES:
        raise KeyError(table)
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    proc_names = {p["id"]: p["name"] for p in payload["processes"]}

    if table == "opposing-reaction-pairs":
        writer.writerow([
            "gene_a", "gene_b", "entrez_a", "entrez_b", "effect_a", "effect_b",
            "cancer_cell_a", "cancer_cell_b", "context_match", "biogrid_relation_id",
            "biogrid_assays", "biogrid_papers", "low_throughput_assays", "experimental_methods",
            "shared_reaction_count", "shared_reaction_ids", "shared_pmids",
        ])
        for row in payload["reaction_pairs"]:
            if row["category"] != "opposing":
                continue
            writer.writerow([
                row["genes"][0], row["genes"][1], row["entrez"][0], row["entrez"][1],
                row["effects"][0] or "", row["effects"][1] or "",
                row["cancer_cells"][0] or "", row["cancer_cells"][1] or "",
                row["context_match"], row["relation_id"], row["assays"], row["papers"],
                row["low_throughput_assays"], "|".join(row["methods"]),
                row["reaction_count"], "|".join(row["shared_reactions"]),
                "|".join(row["shared_pmids"]),
            ])
    elif table == "senescence-gap-candidates":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "genage_inclusion_basis", "co_reaction_cellage_partner_count",
            "shared_reaction_count", "total_cellage_biogrid_partners", "inducing_partners",
            "inhibiting_partners", "co_reaction_cellage_partners", "reactome_processes",
        ])
        for row in payload["gap_candidates"]:
            writer.writerow([
                row["symbol"], row["entrez"], row["inclusion_basis"], len(row["co_reaction_partners"]),
                row["co_reaction_count"], row["total_cellage_partners"], row["inducing_partners"],
                row["inhibiting_partners"],
                "|".join(f"{p['symbol']}({p['effect']})" for p in row["co_reaction_partners"]),
                "|".join(proc_names.get(pid, pid) for pid in row["processes"]),
            ])
    elif table == "switchpoint-reactions":
        writer.writerow([
            "reactome_event_id", "reaction_name", "diagram_id", "glyph_id",
            "induces_count", "inhibits_count", "biogrid_opposing_pairs",
            "inducing_genes", "inhibiting_genes", "unclear_genes", "genage_only_genes",
        ])
        for row in payload["switchpoint_reactions"]:
            writer.writerow([
                row["id"], row["name"], row["diagram"], row["glyph"],
                len(row["induces"]), len(row["inhibits"]), row["biogrid_opposing_pairs"],
                "|".join(row["induces"]), "|".join(row["inhibits"]),
                "|".join(row["unclear"]), "|".join(row["genage_only"]),
            ])
    elif table == "process-bridges":
        writer.writerow([
            "gene_a", "gene_b", "processes_a", "processes_b", "effect_a", "effect_b",
            "biogrid_relation_id", "biogrid_assays", "biogrid_papers",
        ])
        for row in payload["process_bridges"]:
            writer.writerow([
                row["genes"][0], row["genes"][1],
                "|".join(proc_names.get(pid, pid) for pid in row["processes"][0]),
                "|".join(proc_names.get(pid, pid) for pid in row["processes"][1]),
                row["effects"][0] or "", row["effects"][1] or "",
                row["relation_id"], row["assays"], row["papers"],
            ])
    elif table == "causal-interactions":
        writer.writerow([
            "from_gene", "to_gene", "from_entrez", "to_entrez", "polarity",
            "signor_effects", "mechanisms", "residues", "direct", "records",
            "pmids", "signor_ids", "in_biogrid", "biogrid_relation_id",
            "from_cellage_effect", "to_cellage_effect",
        ])
        for row in payload["causal_interactions"]:
            writer.writerow([
                row["from"], row["to"], row["from_entrez"], row["to_entrez"], row["polarity"],
                "|".join(row["effects"]), "|".join(row["mechanisms"]), "|".join(row["residues"]),
                "YES" if row["direct"] else "NO", row["records"],
                "|".join(row["pmids"]), "|".join(row["signor_ids"]),
                "YES" if row["in_biogrid"] else "NO", row["biogrid_relation_id"] or "",
                row["senescence_effects"][0] or "", row["senescence_effects"][1] or "",
            ])
    elif table == "chemical-modulators":
        writer.writerow([
            "compound", "compound_db", "compound_id", "target_gene", "target_entrez",
            "polarity", "signor_effects", "mechanisms", "direct", "records", "pmids",
            "drugage_name", "drugage_assays", "drugage_sig_increases",
            "drugage_max_avg_change_percent", "drugage_species", "drugage_itp",
        ])
        for row in payload["chemical_modulators"]:
            da = row["drugage"] or {}
            writer.writerow([
                row["compound"], row["db"], row["compound_id"], row["gene"], row["entrez"],
                row["polarity"], "|".join(row["effects"]), "|".join(row["mechanisms"]),
                "YES" if row["direct"] else "NO", row["records"], "|".join(row["pmids"]),
                da.get("name", ""), da.get("assays", ""), da.get("significant_increases", ""),
                da.get("max_avg_change_percent", "") if da.get("max_avg_change_percent") is not None else "",
                "|".join(da.get("species", [])),
                "YES" if da.get("itp") else ("NO" if da else ""),
            ])
    elif table == "target-profiles":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "layer_count", "genage_basis",
            "cellage_effect", "cellage_cancer", "senescence_expression",
            "senescence_expression_p", "longevitymap_significant", "longevitymap_studies",
            "signor_causal_out", "signor_causal_in", "biogrid_partners",
            "reaction_count", "switchpoint_count", "chemical_modulators",
            "has_drugage_modulator", "reactome_processes",
        ])
        ordered = sorted(
            payload["gene_profiles"].items(),
            key=lambda kv: (
                -kv[1]["layer_count"],
                -(kv[1]["causal_out"] + kv[1]["causal_in"]),
                -kv[1]["biogrid_partners"],
                kv[1]["symbol"],
            ),
        )
        for entrez, prof in ordered:
            sig = prof.get("expression_signature") or {}
            lm = prof.get("longevitymap") or {}
            writer.writerow([
                prof["symbol"], entrez, prof["layer_count"], prof["genage_basis"] or "",
                prof["cellage_effect"] or "", prof["cellage_cancer"] or "",
                sig.get("direction", ""), sig.get("p_value", ""),
                lm.get("significant", 0), lm.get("studies", 0),
                prof["causal_out"], prof["causal_in"], prof["biogrid_partners"],
                prof["reaction_count"], prof["switchpoint_count"], prof["chemical_count"],
                "YES" if prof["has_drugage"] else "NO",
                "|".join(proc_names.get(pid, pid) for pid in prof["processes"]),
            ])
    elif table == "feedback-loops":
        ct = hallmark_crosstalk(payload)
        writer.writerow([
            "length", "loop_type", "nodes", "cross_process", "processes", "steps", "pmids",
        ])
        for loop in ct["feedback_loops"]:
            writer.writerow([
                loop["length"],
                loop["loop_type"],
                " -> ".join(loop["nodes"]),
                "YES" if loop["cross_process"] else "NO",
                "|".join(proc_names.get(pid, pid) for pid in loop["processes"]),
                " ; ".join(f"{s['from']} {s['polarity']} {s['to']}" for s in loop["steps"]),
                "|".join(sorted({p for s in loop["steps"] for p in s["pmids"]}, key=int)),
            ])
    elif table == "causal-paradoxes":
        ct = hallmark_crosstalk(payload)
        writer.writerow([
            "paradox_type", "from_gene", "to_gene", "signor_polarity", "from_cellage_effect",
            "to_cellage_effect", "from_cancer_cell", "to_cancer_cell", "context_match",
            "direct", "mechanisms", "residues", "pmids", "in_biogrid",
        ])
        for row in ct["causal_paradoxes"]:
            writer.writerow([
                row["paradox_type"], row["from"], row["to"], row["polarity"],
                row["effects"][0], row["effects"][1],
                row["cancer_cells"][0] or "", row["cancer_cells"][1] or "",
                row["context_match"], "YES" if row["direct"] else "NO",
                "|".join(row["mechanisms"]), "|".join(row["residues"]),
                "|".join(row["pmids"]), "YES" if row["in_biogrid"] else "NO",
            ])
    elif table == "clinical-tractability":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "ensembl_id", "max_clinical_stage", "clinical_drug_count",
            "top_clinical_drugs", "sm_tractable", "ab_tractable", "protac_tractable",
            "depmap_essential", "safety_liability_count", "safety_events",
            "clinvar_disease_count", "clinvar_diseases",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda kv: kv[1]["symbol"]):
            clin = prof.get("clinical") or {}
            writer.writerow([
                prof["symbol"], entrez, clin.get("ensembl_id", ""),
                clin.get("max_clinical_stage") or "", clin.get("clinical_drug_count", 0),
                "|".join(f"{d['name']}({d['stage']})" for d in clin.get("top_drugs", [])),
                "YES" if clin.get("sm_tractable") else "NO",
                "YES" if clin.get("ab_tractable") else "NO",
                "YES" if clin.get("protac_tractable") else "NO",
                "YES" if clin.get("is_essential") is True else ("NO" if clin.get("is_essential") is False else ""),
                clin.get("safety_liability_count", 0),
                "|".join(clin.get("safety_events", [])),
                clin.get("clinvar_count", 0),
                "|".join(clin.get("clinvar_diseases", [])),
            ])
    elif table == "senmayo-sasp":
        writer.writerow([
            "senmayo_symbol", "in_halo_atlas", "halo_symbol", "ncbi_gene_id", "state",
            "classification", "cellage_effect", "genage_basis", "signor_causal_degree",
            "max_clinical_stage", "depmap_essential", "longevitymap_significant",
        ])
        for entry in payload.get("senmayo_panel", []):
            entrez = entry["entrez"]
            prof = payload["gene_profiles"].get(entrez) if entrez else None
            clin = (prof.get("clinical") or {}) if prof else {}
            lm = (prof.get("longevitymap") or {}) if prof else {}
            writer.writerow([
                entry["symbol"],
                "YES" if prof else "NO",
                prof["symbol"] if prof else "",
                entrez or "",
                entry["state"],
                entry["classification"],
                prof["cellage_effect"] or "" if prof else "",
                prof["genage_basis"] or "" if prof else "",
                (prof["causal_out"] + prof["causal_in"]) if prof else 0,
                clin.get("max_clinical_stage") or "",
                "YES" if clin.get("is_essential") is True else ("NO" if clin.get("is_essential") is False else ""),
                lm.get("significant", 0),
            ])
    elif table == "age-disease-proxies":
        _, _, proxy_rows = _age_disease_proxies_data()
        writer.writerow([
            "disease_id", "disease_name", "disease_category", "gene_symbol", "ncbi_gene_id",
            "ensembl_id", "genetic_score", "clinical_score", "evidence_sources",
            "cellage_effect", "genage_basis", "depmap_essential", "max_clinical_stage",
            "reactome_processes",
        ])
        for row in proxy_rows:
            prof = payload["gene_profiles"].get(row["entrez"]) or {}
            clin = prof.get("clinical") or {}
            writer.writerow([
                row["disease_id"], row["disease_name"], row["disease_category"],
                row["symbol"], row["entrez"], row["ensembl_id"],
                row["genetic_score"] if row["genetic_score"] is not None else "",
                row["clinical_score"] if row["clinical_score"] is not None else "",
                "|".join(row["evidence_sources"]),
                prof.get("cellage_effect") or "",
                prof.get("genage_basis") or "",
                "YES" if clin.get("is_essential") is True else ("NO" if clin.get("is_essential") is False else ""),
                clin.get("max_clinical_stage") or "",
                "|".join(proc_names.get(pid, pid) for pid in prof.get("processes", [])),
            ])
    elif table == "compound-hallmark-screen":
        screen = screen_compounds(payload, depth=2, limit=500)
        writer.writerow([
            "compound", "compound_db", "compound_id", "direct_targets", "reached_genes",
            "hallmarks_reached", "increased", "decreased", "conflicting", "feedback_loops",
            "senescence_anti_shift", "senescence_pro_shift", "senmayo_down", "senmayo_up",
            "drugage_name", "drugage_sig_increases", "drugage_assays",
        ])
        for row in screen["rows"]:
            da = row["drugage"] or {}
            writer.writerow([
                row["compound"], row["db"], row["compound_id"],
                "|".join(f"{t['symbol']}:{t['polarity']}" for t in row["targets"]),
                row["reached_genes"], row["hallmarks_reached"],
                row["increased"], row["decreased"], row["conflicting"], row["feedback_loops"],
                row["senescence_anti"], row["senescence_pro"],
                row["senmayo_down"], row["senmayo_up"],
                da.get("name", ""), da.get("significant_increases", ""), da.get("assays", ""),
            ])
    elif table == "mouse-knockouts":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "mouse_ortholog_pct", "phenotype_count", "model_count",
            "developmental_lethal", "lifespan_extended", "premature_aging_or_short_life",
            "has_mortality_aging", "organ_systems", "aging_lifespan_phenotypes",
            "lethality_phenotypes", "top_phenotypes",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            mko = prof.get("mouse_ko")
            if not mko:
                continue
            clin = prof.get("clinical") or {}
            writer.writerow([
                prof["symbol"], entrez,
                clin.get("mouse_ortholog_pct") if clin.get("mouse_ortholog_pct") is not None else "",
                mko["phenotype_count"], mko["model_count"],
                "YES" if mko["developmental_lethal"] else "NO",
                "YES" if mko["lifespan_extended"] else "NO",
                "YES" if mko["premature_aging_or_short_life"] else "NO",
                "YES" if mko["has_mortality_aging"] else "NO",
                "|".join(mko["organ_systems"]),
                "|".join(mko["aging_lifespan_phenotypes"]),
                "|".join(mko["lethality_phenotypes"]),
                "|".join(mko["top_phenotypes"]),
            ])
    elif table == "tissue-expression":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "breadth", "expressed_organs",
            "top_organ", "top_organ_tpm", "enriched_organs",
            *(f"{org}_tpm" for org in _TISSUE_ORGANS),
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            te = prof.get("tissue_expression")
            if not te:
                continue
            writer.writerow([
                prof["symbol"], entrez, te["breadth"], te["expressed_organs"],
                te["top_organ"] or "", te["top_organ_tpm"], "|".join(te["enriched_organs"]),
                *(te["organs"][org] for org in _TISSUE_ORGANS),
            ])
    elif table == "clinical-indications":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "indication_scope", "non_oncology_max_stage",
            "non_oncology_drug_count", "oncology_only_drug_count",
            "non_oncology_areas", "top_non_oncology_drugs",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            clin = prof.get("clinical") or {}
            scope = clin.get("indication_scope")
            if not scope:
                continue
            writer.writerow([
                prof["symbol"], entrez, scope, clin.get("non_oncology_max_stage") or "",
                clin.get("non_oncology_drug_count", 0), clin.get("oncology_only_drug_count", 0),
                "|".join(clin.get("non_oncology_areas", [])),
                "|".join(clin.get("top_non_oncology_drugs", [])),
            ])
    elif table == "plasma-biomarkers":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "age_direction", "age_beta", "age_qval",
            "organ_clock", "organ_clock_coef", "protage", "protage20", "sources",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            pb = prof.get("plasma_biomarker")
            if not pb:
                continue
            writer.writerow([
                prof["symbol"], entrez, pb["direction"],
                f"{pb['age_beta']:.6f}" if pb["age_beta"] is not None else "",
                f"{pb['age_qval']:.3e}" if pb["age_qval"] is not None else "",
                pb["organ_clock"] or "",
                f"{pb['organ_clock_coef']:.4f}" if pb["organ_clock_coef"] is not None else "",
                "YES" if pb["protage"] else "NO",
                "YES" if pb["protage20"] else "NO",
                "|".join(pb["sources"]),
            ])
    elif table == "clinical-trials":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "matched_drugs", "total_trials", "aging_specific_trials",
            "active_trials", "completed_trials", "stopped_trials", "safety_stopped",
            "efficacy_stopped", "enrollment_or_funding_stopped", "max_phase",
            "sample_nct_ids", "why_stopped_samples",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            ct = prof.get("clinical_trials")
            if not ct:
                continue
            writer.writerow([
                prof["symbol"], entrez, "|".join(ct["matched_drugs"]),
                ct["total_trials"], ct["aging_specific_trials"], ct["active_trials"],
                ct["completed_trials"], ct["stopped_trials"], ct["safety_stopped"],
                ct["efficacy_stopped"], ct["enrollment_or_funding_stopped"],
                ct["max_phase"] or "",
                "|".join(s["nct"] for s in ct["sample_ncts"]),
                "|".join(f"{w['nct']}({w['category']}): {w['reason']}" for w in ct["why_stopped_samples"]),
            ])
    elif table == "causal-aging-genetics":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "evidence_tier", "study_count",
            "smr_mode", "smr_z", "smr_fdr", "heidi_p", "smr_direction", "age_expr_dir", "age_shift_role",
            "epigenetic_clocks", "epigenetic_best_p", "epigenetic_mqtl_pph4",
            "proteomic_g2g_rank", "proteomic_g2g_score", "proteomic_g2g_qtl",
            "exwas_beta", "exwas_p", "exwas_mask",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            cg = prof.get("causal_genetics")
            if not cg:
                continue
            writer.writerow([
                prof["symbol"], entrez, cg["tier"], cg["study_count"],
                cg["smr_mode"] or "",
                f"{cg['smr_z']:.3f}" if cg["smr_z"] is not None else "",
                f"{cg['smr_fdr']:.4f}" if cg["smr_fdr"] is not None else "",
                f"{cg['heidi_p']:.4f}" if cg["heidi_p"] is not None else "",
                cg["smr_direction"] or "", cg["age_expr_dir"] or "", cg["age_shift_role"] or "",
                "|".join(cg["epigenetic_clocks"]),
                f"{cg['epigenetic_best_p']:.2e}" if cg["epigenetic_best_p"] is not None else "",
                f"{cg['epigenetic_mqtl_pph4']:.3f}" if cg["epigenetic_mqtl_pph4"] is not None else "",
                cg["proteomic_g2g_rank"] if cg["proteomic_g2g_rank"] is not None else "",
                f"{cg['proteomic_g2g_score']:.2f}" if cg["proteomic_g2g_score"] is not None else "",
                "|".join(cg["proteomic_g2g_qtl"]),
                f"{cg['exwas_beta']:.3f}" if cg["exwas_beta"] is not None else "",
                f"{cg['exwas_p']:.2e}" if cg["exwas_p"] is not None else "",
                cg["exwas_mask"] or "",
            ])
    elif table == "nia-itp-outcomes":
        # Cross-link each ITP compound to matched HALO SIGNOR or Open Targets gene targets
        canon = _compound_canon_map()
        signor_targets: dict[str, set[str]] = defaultdict(set)
        for ch in payload["chemical_modulators"]:
            k = canon.get(ch["compound"].casefold(), ch["compound"].casefold())
            signor_targets[k].add(ch["gene"])
        ot_targets: dict[str, set[str]] = defaultdict(set)
        for prof in payload["gene_profiles"].values():
            clin = prof.get("clinical") or {}
            for d in clin.get("top_drugs", []):
                dn = d["name"].casefold()
                ot_targets[canon.get(dn, dn)].add(prof["symbol"])
        aliases = {"rapamycin": "sirolimus", "nordihydroguaiaretic acid": "masoprocol"}
        writer.writerow([
            "compound", "verdict", "um_het3_cohorts", "sig_increases", "sig_decreases",
            "female_best_pct", "male_best_pct", "matched_halo_genes", "pmids",
        ])
        for row in _nia_itp_outcomes():
            cl = row["compound"].casefold().replace("\u2010", "-")
            keys = {cl, canon.get(cl, cl), aliases.get(cl, cl)}
            genes = sorted({g for k in keys for g in (signor_targets.get(k, set()) | ot_targets.get(k, set()))})
            writer.writerow([
                row["compound"], row["verdict"], row["cohorts"], row["sig_increases"], row["sig_decreases"],
                f"{row['female_best_pct']:+.1f}" if row["female_best_pct"] is not None else "",
                f"{row['male_best_pct']:+.1f}" if row["male_best_pct"] is not None else "",
                "|".join(genes), "|".join(row["pmids"]),
            ])
    elif table == "drug-moa":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "moa_direction", "inhibitor_count", "agonist_count",
            "other_count", "action_types", "plasma_alignment", "smr_alignment", "senescence_alignment",
            "top_inhibitors", "top_agonists",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            dm = prof.get("drug_moa")
            if not dm:
                continue
            writer.writerow([
                prof["symbol"], entrez, dm["direction"], dm["inhibitor_count"], dm["agonist_count"],
                dm["other_count"], "|".join(dm["action_types"]),
                dm.get("plasma_alignment") or "", dm.get("smr_alignment") or "", dm.get("senescence_alignment") or "",
                "|".join(f"{d['name']}({d['action']})" for d in dm["top_inhibitors"]),
                "|".join(f"{d['name']}({d['action']})" for d in dm["top_agonists"]),
            ])
    elif table == "single-cell-expression":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "tau", "breadth", "detected_cell_types", "total_cell_types",
            "dominant_lineage", "top_cell_type", "top_ncpm",
            *(f"{c}_ncpm" for c in _SINGLE_CELL_CANONICAL),
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            sc = prof.get("single_cell")
            if not sc:
                continue
            writer.writerow([
                prof["symbol"], entrez, f"{sc['tau']:.3f}", sc["breadth"],
                sc["detected_cell_types"], sc["total_cell_types"], sc["dominant_lineage"],
                sc["top_cell_type"] or "", f"{sc['top_ncpm']:.1f}",
                *(f"{sc['cells'][c]:.1f}" for c in _SINGLE_CELL_CANONICAL),
            ])
    elif table == "structural-druggability":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "uniprot_id", "protein_length", "protein_class",
            "pdb_count", "alphafold_id", "alphafold_version", "mean_plddt",
            "very_high_pct", "confident_pct", "low_pct", "disordered_pct", "structural_class",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            st = prof.get("structure")
            if not st:
                continue
            writer.writerow([
                prof["symbol"], entrez, st["uniprot_id"], st["protein_length"], st["protein_class"],
                st["pdb_count"], st["alphafold_id"] or "", st["alphafold_version"] or "",
                f"{st['mean_plddt']:.2f}" if st["mean_plddt"] is not None else "",
                f"{st['very_high_pct']:.3f}" if st["very_high_pct"] is not None else "",
                f"{st['confident_pct']:.3f}" if st["confident_pct"] is not None else "",
                f"{st['low_pct']:.3f}" if st["low_pct"] is not None else "",
                f"{st['disordered_pct']:.3f}" if st["disordered_pct"] is not None else "",
                st["structural_class"],
            ])
    elif table == "gendr-dietary-restriction":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "species_count", "record_count", "species", "model_genes",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            gd = prof.get("gendr")
            if not gd:
                continue
            writer.writerow([
                prof["symbol"], entrez, gd["species_count"], gd["record_count"],
                "|".join(gd["species"]), "|".join(gd["model_genes"]),
            ])
    elif table == "human-aging-transcriptomics":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "blood_direction", "blood_meta_z", "blood_meta_p",
            "brain_direction", "brain_regions", "immune_subsets",
            "gtex_age_tissue_count", "gtex_max_age_r2", "gtex_top_tissues",
            "age_heteroscedasticity", "het_tissues", "plasma_mrna_concordance",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            tx = prof.get("aging_transcriptomics")
            if not tx:
                continue
            writer.writerow([
                prof["symbol"], entrez, tx["blood_direction"] or "",
                f"{tx['blood_meta_z']:.3f}" if tx["blood_meta_z"] is not None else "",
                f"{tx['blood_meta_p']:.3e}" if tx["blood_meta_p"] is not None else "",
                tx["brain_direction"] or "",
                "|".join(tx["brain_regions"]),
                "|".join(tx["immune_subsets"]),
                tx["gtex_age_tissue_count"],
                f"{tx['gtex_max_age_r2']:.4f}" if tx["gtex_max_age_r2"] is not None else "",
                "|".join(f"{t['tissue']}:{t['age_r2']:.3f}" for t in tx["gtex_top_tissues"]),
                "YES" if tx["age_heteroscedasticity"] else "NO",
                "|".join(tx["het_tissues"]),
                tx["plasma_mrna_concordance"] or "",
            ])
    elif table == "epigenetic-methylation":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "epigenetic_tier",
            "linear_age_cpgs", "linear_direction", "top_linear_cpg",
            "nonlinear_age_cpgs", "top_nonlinear_cpg",
            "mortality_cpgs", "top_mortality_cpg", "mortality_max_abs_loghr",
            "horvath_cpgs", "cage_clock_count", "cage_clock_cpgs",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            ep = prof.get("epigenetic_methylation")
            if not ep:
                continue
            writer.writerow([
                prof["symbol"], entrez, ep["tier"],
                ep["linear_age_cpgs"], ep["linear_direction"] or "", ep["top_linear_cpg"] or "",
                ep["nonlinear_age_cpgs"], ep["top_nonlinear_cpg"] or "",
                ep["mortality_cpgs"], ep["top_mortality_cpg"] or "",
                f"{ep['mortality_max_abs_loghr']:.4f}" if ep["mortality_max_abs_loghr"] is not None else "",
                "|".join(f"{h['cpg']}:{h['coef']:+.4f}" for h in ep["horvath_cpgs"]),
                ep["cage_clock_count"], "|".join(ep["cage_clock_cpgs"]),
            ])
    elif table == "clinical-drugs":
        writer.writerow([
            "compound", "chembl_id", "max_stage", "indication_scope", "non_oncology",
            "target_count", "targets", "target_entrez_ids",
            "drugage_name", "drugage_assays", "drugage_sig_increases",
            "drugage_max_avg_change_percent", "drugage_itp_verdict",
        ])
        for row in payload.get("clinical_drugs", []):
            da = row["drugage"] or {}
            writer.writerow([
                row["compound"],
                row["chembl_id"],
                row["max_stage"],
                row["indication_scope"],
                "YES" if row["non_oncology"] else "NO",
                len(row["targets"]),
                "|".join(f"{t['symbol']}:{t['polarity']}:{t['action_type']}:{t['stage']}" for t in row["targets"]),
                "|".join(t["entrez"] for t in row["targets"]),
                da.get("name", ""),
                da.get("assays", ""),
                da.get("significant_increases", ""),
                da.get("max_avg_change_percent", "") if da.get("max_avg_change_percent") is not None else "",
                da.get("itp_verdict") or "",
            ])
    elif table == "ukb-pqtl-proteomics":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "ukb_protein_id",
            "age_beta", "age_log10p", "age_direction",
            "sex_male_beta", "sex_log10p", "bmi_beta",
            "age_sex_beta", "age_sex_log10p", "sex_dimorphic",
            "cis_pqtl_rsid", "cis_pqtl_beta", "cis_pqtl_log10p",
            "cis_h2", "total_h2",
            "gtex_coloc_count", "gtex_coloc_max_pph4", "gtex_coloc_tissues", "gtex_coloc_concordant",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            ukb = prof.get("ukb_pqtl")
            if not ukb:
                continue
            writer.writerow([
                prof["symbol"], entrez, ukb["ukb_protein_id"],
                f"{ukb['age_beta']:.4f}" if ukb["age_beta"] is not None else "",
                f"{ukb['age_log10p']:.2f}" if ukb["age_log10p"] is not None else "",
                ukb["age_direction"] or "",
                f"{ukb['sex_male_beta']:.4f}" if ukb["sex_male_beta"] is not None else "",
                f"{ukb['sex_log10p']:.2f}" if ukb["sex_log10p"] is not None else "",
                f"{ukb['bmi_beta']:.4f}" if ukb["bmi_beta"] is not None else "",
                f"{ukb['age_sex_beta']:.4f}" if ukb["age_sex_beta"] is not None else "",
                f"{ukb['age_sex_log10p']:.2f}" if ukb["age_sex_log10p"] is not None else "",
                "YES" if ukb["sex_dimorphic"] else "NO",
                ukb["cis_pqtl_rsid"] or "",
                f"{ukb['cis_pqtl_beta']:.4f}" if ukb["cis_pqtl_beta"] is not None else "",
                f"{ukb['cis_pqtl_log10p']:.2f}" if ukb["cis_pqtl_log10p"] is not None else "",
                f"{ukb['cis_h2']:.4f}" if ukb["cis_h2"] is not None else "",
                f"{ukb['total_h2']:.4f}" if ukb["total_h2"] is not None else "",
                ukb["gtex_coloc_count"] or "",
                f"{ukb['gtex_coloc_max_pph4']:.4f}" if ukb["gtex_coloc_max_pph4"] is not None else "",
                "|".join(ukb["gtex_coloc_tissues"]),
                ukb["gtex_coloc_concordant"] or "",
            ])
    elif table == "perturbseq-crispri":
        writer.writerow([
            "gene_symbol", "ncbi_gene_id", "cell_lines", "primary_cell_line", "has_rpe1_non_cancer",
            "cells_filtered", "on_target_fold_expr", "energy_test_p", "de_gene_count",
            "aging_genes_shifted", "senmayo_down", "senmayo_up",
            "cellage_induces_down", "cellage_induces_up",
            "cellage_inhibits_down", "cellage_inhibits_up",
            "signor_tested", "signor_concordant", "signor_discordant",
            "top_down_aging", "top_up_aging",
        ])
        for entrez, prof in sorted(payload["gene_profiles"].items(), key=lambda item: item[1]["symbol"]):
            ps = prof.get("perturbseq")
            if not ps:
                continue
            writer.writerow([
                prof["symbol"], entrez, "|".join(ps["cell_lines"]), ps["primary_cell_line"],
                "YES" if ps["has_rpe1_non_cancer"] else "NO",
                ps["cells_filtered"],
                f"{ps['on_target_fold_expr']:.3f}" if ps["on_target_fold_expr"] is not None else "",
                f"{ps['energy_test_p']:.4g}" if ps["energy_test_p"] is not None else "",
                ps["de_gene_count"], ps["aging_genes_shifted"],
                ps["senmayo_down"], ps["senmayo_up"],
                ps["cellage_induces_down"], ps["cellage_induces_up"],
                ps["cellage_inhibits_down"], ps["cellage_inhibits_up"],
                ps["signor_tested"], ps["signor_concordant"], ps["signor_discordant"],
                "|".join(f"{h['symbol']}:{h['z']:+.2f}" for h in ps["top_down_aging"]),
                "|".join(f"{h['symbol']}:{h['z']:+.2f}" for h in ps["top_up_aging"]),
            ])
    elif table == "tissue-aging-degs":
        _, _, raw_rows = _tissue_aging_degs_data()
        writer.writerow([
            "organ", "ncbi_gene_id", "gene_symbol", "direction",
            "up_contrasts", "down_contrasts", "late_life_direction",
            "decades", "gtex_tissues",
        ])
        for r in raw_rows:
            writer.writerow([
                r["organ"], r["entrez"], r["symbol"], r["direction"],
                r["up_contrasts"], r["down_contrasts"], r["late_life_direction"],
                r["decades"], r["gtex_tissues"],
            ])
    elif table == "lincs-l1000-drugs":
        _, raw_rows = _lincs_l1000_data()
        writer.writerow([
            "compound_key", "halo_compound", "lincs_name", "catalog_sources", "max_stage",
            "up_count", "down_count", "senmayo_down", "senmayo_up", "senmayo_net",
            "gtex_organ_scores", "reverses_organs", "aggravates_organs",
            "up_genes", "down_genes",
        ])
        for r in raw_rows:
            writer.writerow([
                r["compound_key"], r["halo_compound"], r["lincs_name"],
                r["catalog_sources"], r["max_stage"],
                r["up_count"], r["down_count"],
                r["senmayo_down"], r["senmayo_up"], r["senmayo_net"],
                r["gtex_organ_scores"], r["reverses_organs"], r["aggravates_organs"],
                r["up_genes"], r["down_genes"],
            ])
    elif table == "drug-pharmacovigilance":
        _, raw_rows = _drug_pharmacovigilance_data()
        writer.writerow([
            "compound_key", "halo_compound", "chembl_id", "drug_type", "max_stage",
            "withdrawn", "black_box_warning", "warning_count", "toxicity_classes",
            "warning_summary", "faers_total_signals", "top_faers_events",
            "pgx_variant_count", "pgx_genes",
        ])
        for r in raw_rows:
            writer.writerow([
                r["compound_key"], r["halo_compound"], r["chembl_id"], r["drug_type"], r["max_stage"],
                r["withdrawn"], r["black_box_warning"], r["warning_count"], r["toxicity_classes"],
                r["warning_summary"], r["faers_total_signals"], r["top_faers_events"],
                r["pgx_variant_count"], r["pgx_genes"],
            ])
    elif table == "metamex-exercise":
        _, raw_rows, _ = _metamex_exercise_data()
        writer.writerow([
            "entrez", "symbol",
            "tr_logfc", "tr_fdr", "ta_logfc", "ta_fdr",
            "aa_logfc", "aa_fdr", "ar_logfc", "ar_fdr",
            "in_logfc", "in_fdr", "sig_modalities",
            "gtex_muscle_aging", "aging_relation",
        ])
        for r in raw_rows:
            writer.writerow([
                r["entrez"], r["symbol"],
                r["tr_logfc"], r["tr_fdr"], r["ta_logfc"], r["ta_fdr"],
                r["aa_logfc"], r["aa_fdr"], r["ar_logfc"], r["ar_fdr"],
                r["in_logfc"], r["in_fdr"], r["sig_modalities"],
                r["gtex_muscle_aging"], r["aging_relation"],
            ])
    elif table == "mptr-reprogramming":
        _, raw_rows = _mptr_reprogramming_data()
        writer.writerow(["entrez", "symbol", "ensembl_id", "mptr_state", "state_label"])
        for r in raw_rows:
            writer.writerow([r["entrez"], r["symbol"], r["ensembl_id"], r["mptr_state"], r["state_label"]])
    elif table == "senepy-single-cell":
        _, raw_rows = _senepy_single_cell_data()
        writer.writerow([
            "entrez", "symbol", "cell_type_count", "tissue_count", "tissues",
            "cell_types", "hippocampus_senescent", "universal_human", "universal_qval",
        ])
        for r in raw_rows:
            writer.writerow([
                r["entrez"], r["symbol"], r["cell_type_count"], r["tissue_count"], r["tissues"],
                r["cell_types"], r["hippocampus_senescent"], r["universal_human"], r["universal_qval"],
            ])
    elif table == "drug-bbb-permeability":
        _, raw_rows = _drug_bbb_data()
        writer.writerow([
            "compound_key", "halo_compound", "b3db_name", "pubchem_cid",
            "bbb_class", "logbb", "group", "threshold",
        ])
        for r in raw_rows:
            writer.writerow([
                r["compound_key"], r["halo_compound"], r["b3db_name"], r["pubchem_cid"],
                r["bbb_class"], r["logbb"], r["group"], r["threshold"],
            ])
    elif table == "sc-immune-clocks":
        _, raw_rows = _sc_immune_clocks_data()
        writer.writerow([
            "entrez", "symbol", "lineage_count", "lineages", "direction",
            "dominant_lineage", "dominant_coef", "b_coef", "nk_coef",
            "mono_coef", "cd8t_coef", "cd4t_coef",
        ])
        for r in raw_rows:
            writer.writerow([
                r["entrez"], r["symbol"], r["lineage_count"], r["lineages"], r["direction"],
                r["dominant_lineage"], r["dominant_coef"], r["b_coef"], r["nk_coef"],
                r["mono_coef"], r["cd8t_coef"], r["cd4t_coef"],
            ])
    elif table == "nonlinear-aging-waves":
        _, raw_rows = _nonlinear_aging_waves_data()
        writer.writerow([
            "entrez", "symbol", "omics_layers", "primary_cluster", "primary_membership",
            "all_clusters", "trajectory_pattern", "crest_44", "crest_60", "wave_class",
        ])
        for r in raw_rows:
            writer.writerow([
                r["entrez"], r["symbol"], r["omics_layers"], r["primary_cluster"],
                r["primary_membership"], r["all_clusters"], r["trajectory_pattern"],
                r["crest_44"], r["crest_60"], r["wave_class"],
            ])
    elif table == "centenarian-proteome":
        _, raw_rows = _centenarian_proteome_data()
        writer.writerow([
            "entrez", "symbol", "olink_assay", "uniprot_id", "panel",
            "gh_log2fc", "gh_padj", "gh_sig", "ch_log2fc", "ch_padj", "ch_sig",
            "cg_log2fc", "cg_padj", "cg_sig", "replicated_3sites", "centenarian_class",
        ])
        for r in raw_rows:
            writer.writerow([
                r["entrez"], r["symbol"], r["olink_assay"], r["uniprot_id"], r["panel"],
                r["gh_log2fc"], r["gh_padj"], r["gh_sig"], r["ch_log2fc"], r["ch_padj"], r["ch_sig"],
                r["cg_log2fc"], r["cg_padj"], r["cg_sig"], r["replicated_3sites"], r["centenarian_class"],
            ])
    elif table == "chip-clonal-hematopoiesis":
        _, raw_rows = _chip_clonal_hematopoiesis_data()
        writer.writerow([
            "entrez", "symbol", "chip_role", "somatic_carriers", "median_vaf",
            "magma_trait", "magma_p", "magma_gw_sig", "smr_trait", "smr_beta",
            "smr_p", "smr_heidi_p", "st31_prioritized",
        ])
        for r in raw_rows:
            writer.writerow([
                r["entrez"], r["symbol"], r["chip_role"], r["somatic_carriers"], r["median_vaf"],
                r["magma_trait"], r["magma_p"], r["magma_gw_sig"], r["smr_trait"], r["smr_beta"],
                r["smr_p"], r["smr_heidi_p"], r["st31_prioritized"],
            ])
    elif table == "drug-senolytic-ground-truth":
        _, raw_rows = _drug_senolytic_data()
        writer.writerow([
            "compound_key", "source_name", "senolytic_class", "senolytic_label",
            "evidence_source", "library", "smiles",
        ])
        for r in raw_rows:
            writer.writerow([
                r["compound_key"], r["source_name"], r["senolytic_class"], r["senolytic_label"],
                r["evidence_source"], r["library"], r["smiles"],
            ])
    elif table == "multi-ancestry-organ-clocks":
        _, raw_rows = _multi_ancestry_organ_clocks_data()
        writer.writerow([
            "entrez", "symbol", "organ_enrichment", "in_organ_clock", "in_organismal_clock",
            "clock_organs", "pc1_organ", "pc1_ukb", "pc1_ckb", "pc1_nhs", "cohorts_measured",
        ])
        for r in raw_rows:
            writer.writerow([
                r["entrez"], r["symbol"], r["organ_enrichment"], r["in_organ_clock"], r["in_organismal_clock"],
                r["clock_organs"], r["pc1_organ"], r["pc1_ukb"], r["pc1_ckb"], r["pc1_nhs"], r["cohorts_measured"],
            ])
    elif table == "telomere-genetics":
        _, raw_rows = _telomere_genetics_data()
        writer.writerow([
            "gene_symbol", "locus_ids", "sentinel_rsids", "gwas_sentinel", "causal_prioritized",
            "evidence_tiers", "vep_impact", "eqtl_strong_tissues", "best_gwas_beta", "best_gwas_p",
            "rare_lof_beta", "rare_lof_p", "rare_lof_sig", "rare_lof_carriers",
            "lof_direction", "pleiotropy_flag", "source_doi",
        ])
        for r in raw_rows:
            writer.writerow([
                r["gene_symbol"], r["locus_ids"], r["sentinel_rsids"], r["gwas_sentinel"], r["causal_prioritized"],
                r["evidence_tiers"], r["vep_impact"], r["eqtl_strong_tissues"], r["best_gwas_beta"], r["best_gwas_p"],
                r["rare_lof_beta"], r["rare_lof_p"], r["rare_lof_sig"], r["rare_lof_carriers"],
                r["lof_direction"], r["pleiotropy_flag"], r["source_doi"],
            ])
    elif table == "muscle-single-cell-aging":
        _, raw_rows = _muscle_single_cell_aging_data()
        writer.writerow([
            "gene_symbol", "n_sc_celltypes", "n_sn_celltypes", "n_total_hits", "n_up", "n_down",
            "consensus_direction", "compartments", "musc_direction", "myofiber_direction",
            "nmj_changed", "top_celltypes", "max_abs_log2fc", "max_ltsr", "source_doi",
        ])
        for r in raw_rows:
            writer.writerow([
                r["gene_symbol"], r["n_sc_celltypes"], r["n_sn_celltypes"], r["n_total_hits"], r["n_up"], r["n_down"],
                r["consensus_direction"], r["compartments"], r["musc_direction"], r["myofiber_direction"],
                r["nmj_changed"], r["top_celltypes"], r["max_abs_log2fc"], r["max_ltsr"], r["source_doi"],
            ])
    elif table == "sasp-secretome-proteomics":
        _, raw_rows = _sasp_secretome_data()
        writer.writerow([
            "gene_symbol", "uniprot_id", "n_sig_conditions", "n_up_conditions", "n_down_conditions",
            "ir_fib_log2fc", "ras_fib_log2fc", "atv_fib_log2fc", "ir_epi_log2fc", "ir_exo_log2fc",
            "ras_exo_log2fc", "max_up_log2fc", "min_qvalue", "core_sasp_3inducers", "exosome_cargo",
            "exosome_up", "sasp_class", "conditions_up", "source_doi",
        ])
        for r in raw_rows:
            writer.writerow([
                r["gene_symbol"], r["uniprot_id"], r["n_sig_conditions"], r["n_up_conditions"], r["n_down_conditions"],
                r["ir_fib_log2fc"], r["ras_fib_log2fc"], r["atv_fib_log2fc"], r["ir_epi_log2fc"], r["ir_exo_log2fc"],
                r["ras_exo_log2fc"], r["max_up_log2fc"], r["min_qvalue"], r["core_sasp_3inducers"], r["exosome_cargo"],
                r["exosome_up"], r["sasp_class"], r["conditions_up"], r["source_doi"],
            ])
    elif table == "brain-vulnerable-neurons":
        _, raw_rows = _brain_vulnerable_neurons_data()
        writer.writerow([
            "gene_symbol", "sst_enrichment", "pvalb_enrichment", "max_abs_enrichment",
            "neuron_vulnerability", "pathology_modules", "is_microglia_plaque",
            "is_interferon_brain", "is_ad_gwas", "source_doi",
        ])
        for r in raw_rows:
            writer.writerow([
                r["gene_symbol"], r["sst_enrichment"], r["pvalb_enrichment"], r["max_abs_enrichment"],
                r["neuron_vulnerability"], r["pathology_modules"], r["is_microglia_plaque"],
                r["is_interferon_brain"], r["is_ad_gwas"], r["source_doi"],
            ])
    elif table == "heart-single-cell-aging":
        _, raw_rows = _heart_single_cell_aging_data()
        cols = [
            "gene_symbol", "in_primary_snrna", "in_meta_snrna", "in_snatac_motif",
            "n_celltypes_rna", "n_celltypes_atac", "consensus_direction",
            "cardiomyocyte_dir", "fibroblast_dir", "vascular_dir", "immune_dir",
            "compartments", "top_celltypes", "max_abs_coef_rna", "min_qval",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "adipose-single-cell-aging":
        _, raw_rows = _adipose_single_cell_aging_data()
        cols = [
            "gene_symbol", "n_celltypes", "n_up", "n_down", "consensus_direction",
            "preadipocyte_dir", "adipocyte_dir", "stem_dir", "vascular_dir",
            "macrophage_dir", "celltypes_detail", "max_abs_log2fc", "min_padj",
            "whr_correlated",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "skin-single-cell-aging":
        _, raw_rows = _skin_single_cell_aging_data()
        cols = [
            "gene_symbol", "n_subpops", "n_up", "n_down", "consensus_direction",
            "reticular_dir", "proinf_dir", "papillary_dir", "mesenchymal_dir",
            "subpops_detail", "max_abs_logfc", "min_padj", "bonferroni_sig",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "gene-dna-architecture":
        _, raw_rows = _gene_dna_architecture_data()
        cols = [
            "entrez", "gene_symbol", "ensembl_id", "chromosome", "start_bp", "end_bp",
            "strand", "genomic_kb", "biotype", "canonical_transcript", "protein_aa",
            "cds_bp", "aav_fit", "dna_crews", "is_dna_repair", "is_chromatin",
            "is_telomere_crew", "is_mito_biogenesis", "progeroid_syndromes",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "gene-exon-loci":
        _, raw_rows = _gene_exon_loci_data()
        cols = [
            "entrez", "gene_symbol", "transcript_id", "chromosome", "strand",
            "tx_start", "tx_end", "tss_bp", "cds_start", "cds_end", "exon_count",
            "clinvar_path_total", "clinvar_abe", "clinvar_cbe", "clinvar_prime",
            "clinvar_structural", "exons",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-variants-and-cpgs":
        _, raw_rows = _dna_variants_and_cpgs_data()
        cols = [
            "entrez", "gene_symbol", "record_type", "variant_id", "rsid", "chromosome",
            "pos_bp", "end_bp", "ref_allele", "alt_allele", "hgvs_or_label", "edit_class",
            "region_class", "evidence_tier", "detail", "source", "pmid_or_doi",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-regulatory-ccres":
        _, raw_rows = _dna_regulatory_ccres_data()
        cols = [
            "entrez", "gene_symbol", "accession", "ccre_class", "ctcf_bound", "chromosome",
            "start_bp", "end_bp", "rel_to_tss_bp", "overlaps_marker_count", "overlapping_markers",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-guide-designs":
        _, raw_rows = _dna_guide_designs_data()
        cols = [
            "entrez", "gene_symbol", "variant_id", "record_type", "chromosome", "pos_bp",
            "ref_allele", "alt_allele", "edit_goal", "design_mode", "cas_enzyme", "guide_strand",
            "spacer_20nt", "pam", "edit_window_pos", "bystander_count", "bystander_positions",
            "pe_nick_distance_bp", "gc_pct", "has_poly_t", "candidate_guides", "context_31bp",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "genomic-regimes":
        _, raw_rows = _genomic_regimes_data()
        cols = [
            "entrez", "symbol", "regime", "gnomad_loeuf", "ccre_total_uncapped", "ccre_pls",
            "ccre_pels", "ccre_dels", "ccre_ctcf", "ccre_density_10kb", "sc_organ_count",
            "in_closed_loop", "somatic_tissue_count", "is_cancer_driver", "is_essential",
            "reprog_any", "reprog_consensus", "crispri_sasp_class", "cds_bp", "single_aav_fit",
            "rejuvenation_score",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-epigenetic-guides":
        _, raw_rows = _dna_epigenetic_guides_data()
        cols = [
            "entrez", "gene_symbol", "target_id", "target_kind", "element_class", "chromosome",
            "target_center_bp", "modality", "edit_goal", "pam_class", "guide_strand",
            "spacer_20nt", "pam", "cut_pos_bp", "dist_to_target_bp", "gc_pct", "has_poly_t",
            "guide_score", "candidate_guides", "oligo_bsmbi_fwd", "oligo_bsmbi_rev", "annotation",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-tf-motifs":
        _, raw_rows = _dna_tf_motifs_data()
        cols = [
            "entrez", "gene_symbol", "target_id", "target_kind", "element_class", "chromosome",
            "matrix_id", "tf_name", "tf_halo_symbol", "tf_role", "strand",
            "motif_start_bp", "motif_end_bp", "rel_center_bp", "rel_score", "ic_bits",
            "matched_seq", "overlaps_cpg", "overlaps_guide",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-3d-enhancer-links":
        _, raw_rows = _dna_3d_enhancer_links_data()
        cols = [
            "entrez", "gene_symbol", "enhancer_id", "chromosome", "start_bp", "end_bp",
            "enhancer_class", "dist_to_tss_bp", "active_organs", "organ_count",
            "max_re2g_score", "max_abc_score", "max_3d_contact", "organ_scores",
            "bystander_count", "bystander_genes", "bystander_essential",
            "overlapping_ccre", "specificity_class",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-organ-enhancer-guides":
        _, raw_rows = _dna_organ_enhancer_guides_data()
        cols = [
            "entrez", "gene_symbol", "enhancer_id", "organ", "chromosome", "enhancer_center_bp",
            "dist_to_tss_bp", "re2g_score", "modality", "pam_class", "guide_strand",
            "spacer_20nt", "pam", "cut_pos_bp", "dist_to_center_bp", "gc_pct",
            "has_poly_t", "seed_clean", "guide_score", "candidate_guides",
            "oligo_bsmbi_fwd", "oligo_bsmbi_rev", "top_jaspar_tfs",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-causal-cpg-clocks":
        _, raw_rows = _dna_causal_cpg_clocks_data()
        cols = [
            "probe_id", "chromosome", "pos_bp", "strand", "cpg_island", "dist_to_tss_bp",
            "gene_symbol", "halo_entrez", "halo_symbol", "causal_class",
            "damage_coef", "adapt_coef", "causage_coef", "epigenetic_edit_direction",
            "guide_spacer", "guide_pam", "guide_strand", "oligo_bsmbi_fwd", "oligo_bsmbi_rev",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "dna-crispri-enhancers":
        _, raw_rows = _dna_crispri_enhancers_data()
        cols = [
            "entrez", "gene_symbol", "chromosome", "start_bp", "end_bp",
            "cell_type", "dataset", "reference", "benchmark_split",
            "effect_size_pct", "p_adj", "significant", "regulated",
            "distance_to_tss_bp", "power_at_25pct", "chromatin_category",
            "overlapping_re2g_id", "overlapping_re2g_organs", "overlapping_ccre",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "human-aging-splicing":
        _, raw_rows = _human_aging_splicing_data()
        cols = [
            "entrez", "gene_symbol", "ensembl_id", "event_id", "event_type", "event_label",
            "chromosome", "start_bp", "end_bp", "strand",
            "age_altered_tissues", "spliced_in_tissues", "spliced_out_tissues",
            "tissues_alternatively_spliced", "direction_with_age",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "pan-tissue-somatic-clones":
        _, raw_rows = _pan_tissue_somatic_clones_data()
        cols = [
            "entrez", "gene_symbol", "tissue", "tissue_label", "study", "doi", "license",
            "mut_count", "donor_or_carrier_count", "dnds_omega", "q_value",
            "positively_selected", "notes",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "mtdna-genetics":
        _, raw_rows = _mtdna_genetics_data()
        cols = [
            "gene_symbol", "in_chong_gwas", "in_chong_exwas", "in_gupta_heteroplasmy",
            "exwas_carriers", "exwas_beta", "exwas_p", "gwas_p", "mtdna_effect", "gupta_traits",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "somatic-tissue-mutations":
        _, raw_rows = _somatic_tissue_mutations_data()
        cols = [
            "gene_symbol", "organ", "in_targeted_panel", "somatic_mut_count",
            "donor_count", "mutation_types",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "mammal-somatic-rates":
        _, raw_rows = _mammal_somatic_rates_data()
        cols = [
            "species", "sbs_per_genome_per_year", "adult_mass_g",
            "max_longevity_yr", "lifespan_80_yr", "end_of_lifespan_burden",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "transient-reprogramming":
        _, raw_rows = _transient_reprogramming_data()
        cols = [
            "gene_symbol", "cell_types", "fibroblast_ratio", "fibroblast_p",
            "fibroblast_rejuv_overlap", "endothelial_ratio", "endothelial_p",
            "endothelial_rejuv_overlap", "reprog_direction",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    elif table == "mammal-longevity-evolution":
        _, raw_rows = _mammal_longevity_evolution_data()
        cols = [
            "gene_symbol", "rho_3l", "p_3l", "padj_3l", "dir_3l",
            "rho_ell", "p_ell", "padj_ell", "dir_ell", "evolution_class", "min_p",
        ]
        writer.writerow(cols)
        for r in raw_rows:
            writer.writerow([r[c] for c in cols])
    return buf.getvalue()


def filter_targets(
    payload: dict,
    *,
    q: str = "",
    longevitymap: str = "",
    cellage_effect: str = "",
    non_cancer_only: bool = False,
    expression: str = "",
    senmayo: str = "",
    disease: str = "",
    process: str = "",
    clinical_stage: str = "",
    non_essential_only: bool = False,
    no_safety_flags: bool = False,
    exclude_cancer_drivers: bool = False,
    has_hq_probe: bool = False,
    compartment: str = "",
    has_clinvar: bool = False,
    has_causal: bool = False,
    has_switchpoint: bool = False,
    has_chemical: bool = False,
    has_drugage: bool = False,
    mouse_ko: str = "",
    organ: str = "",
    plasma: str = "",
    trials: str = "",
    causal_genetics: str = "",
    moa: str = "",
    single_cell: str = "",
    structure: str = "",
    has_gendr: bool = False,
    transcriptomics: str = "",
    methylation: str = "",
    pqtl: str = "",
    perturbseq: str = "",
    senepy: str = "",
    interventions: str = "",
    sc_immune: str = "",
    aging_wave: str = "",
    centenarian: str = "",
    chip: str = "",
    telomere: str = "",
    muscle_sc: str = "",
    sasp_secretome: str = "",
    brain_seaad: str = "",
    organ_sc: str = "",
    dna_layer: str = "",
    sort: str = "layers",
    limit: int = 50,
    offset: int = 0,
) -> dict:
    """Filter and sort all 1,060 HALO human aging targets using transparent, source-verified criteria."""
    needle = q.strip().casefold()
    rows = []
    for entrez, prof in payload["gene_profiles"].items():
        lm = prof.get("longevitymap")
        sig = prof.get("expression_signature")
        clin = prof.get("clinical") or {}
        if longevitymap == "significant" and not (lm and lm["significant"] > 0):
            continue
        if longevitymap == "any" and not lm:
            continue
        if cellage_effect == "genage_only":
            if not (prof["genage_basis"] and not prof["cellage_effect"]):
                continue
        elif cellage_effect and prof["cellage_effect"] != cellage_effect:
            continue
        if non_cancer_only and prof["cellage_cancer"] != "No":
            continue
        if expression and (not sig or sig["direction"] != expression):
            continue
        sm = prof.get("senmayo")
        if senmayo == "any" and not sm:
            continue
        if senmayo in ("Secreted", "Transmembrane", "Intracellular") and (not sm or sm["state"] != senmayo):
            continue
        age_dis = prof.get("age_diseases") or []
        if disease == "multi3" and len(age_dis) < 3:
            continue
        if disease == "any" and not age_dis:
            continue
        if disease and disease not in ("multi3", "any") and not any(d["id"] == disease for d in age_dis):
            continue
        if process and process not in prof["processes"]:
            continue
        if clinical_stage == "approved" and clin.get("max_clinical_stage") != "APPROVAL":
            continue
        if clinical_stage == "clinical" and not (clin.get("clinical_drug_count", 0) > 0):
            continue
        if clinical_stage == "sm_tractable" and not clin.get("sm_tractable"):
            continue
        if clinical_stage == "ab_tractable" and not clin.get("ab_tractable"):
            continue
        if clinical_stage == "non_oncology_approved" and clin.get("indication_scope") != "non_oncology_approved":
            continue
        if clinical_stage == "non_oncology_clinical" and clin.get("indication_scope") not in ("non_oncology_approved", "non_oncology_clinical"):
            continue
        if clinical_stage == "oncology_only" and clin.get("indication_scope") != "oncology_only":
            continue
        if non_essential_only and clin.get("is_essential") is not False:
            continue
        if no_safety_flags and clin.get("safety_liability_count", 0) > 0:
            continue
        if exclude_cancer_drivers and clin.get("is_cancer_driver"):
            continue
        if has_hq_probe and not clin.get("hq_probes"):
            continue
        if compartment == "secreted" and not clin.get("is_secreted"):
            continue
        if compartment == "membrane" and not clin.get("is_membrane"):
            continue
        if has_clinvar and clin.get("clinvar_count", 0) == 0:
            continue
        if has_causal and (prof["causal_out"] + prof["causal_in"]) == 0:
            continue
        if has_switchpoint and prof["switchpoint_count"] == 0:
            continue
        if has_chemical and prof["chemical_count"] == 0:
            continue
        if has_drugage and not prof["has_drugage"]:
            continue
        mko = prof.get("mouse_ko")
        if mouse_ko == "any" and not mko:
            continue
        if mouse_ko == "viable" and not (mko and not mko["developmental_lethal"]):
            continue
        if mouse_ko == "lethal" and not (mko and mko["developmental_lethal"]):
            continue
        if mouse_ko == "extended_lifespan" and not (mko and mko["lifespan_extended"]):
            continue
        if mouse_ko == "premature_aging" and not (mko and mko["premature_aging_or_short_life"]):
            continue
        if mouse_ko == "mortality_aging" and not (mko and mko["has_mortality_aging"]):
            continue
        te = prof.get("tissue_expression")
        if organ in ("organ_specific", "selective", "ubiquitous", "low_baseline"):
            if not (te and te["breadth"] == organ):
                continue
        elif organ in _TISSUE_ORGANS:
            if not (te and (organ in te["enriched_organs"] or te["top_organ"] == organ)):
                continue
        pb = prof.get("plasma_biomarker")
        if plasma == "any" and not pb:
            continue
        if plasma == "age_associated" and not (pb and pb["direction"] in ("increases", "decreases", "protage_only")):
            continue
        if plasma == "increases" and not (pb and pb["direction"] == "increases"):
            continue
        if plasma == "decreases" and not (pb and pb["direction"] == "decreases"):
            continue
        if plasma == "organ_clock" and not (pb and pb["organ_clock"]):
            continue
        if plasma == "protage" and not (pb and pb["protage"]):
            continue
        mac = prof.get("multi_ancestry_clock")
        if plasma == "multi_ancestry_clock" and not (mac and (mac["in_organ_clock"] or mac["in_organismal_clock"])):
            continue
        ct = prof.get("clinical_trials")
        if trials == "any" and not ct:
            continue
        if trials == "aging_specific" and not (ct and ct["aging_specific_trials"] > 0):
            continue
        if trials == "active" and not (ct and ct["active_trials"] > 0):
            continue
        if trials == "stopped" and not (ct and ct["stopped_trials"] > 0):
            continue
        if trials == "safety_stopped" and not (ct and ct["safety_stopped"] > 0):
            continue
        if trials == "efficacy_stopped" and not (ct and ct["efficacy_stopped"] > 0):
            continue
        cg = prof.get("causal_genetics")
        if causal_genetics == "any" and not cg:
            continue
        if causal_genetics == "causal_mr" and not (cg and cg["tier"] == "causal_mr"):
            continue
        if causal_genetics == "damaging_shift" and not (cg and cg["age_shift_role"] == "damaging_shift"):
            continue
        if causal_genetics == "adaptive_shift" and not (cg and cg["age_shift_role"] == "adaptive_shift"):
            continue
        if causal_genetics == "epigenetic_clock" and not (cg and cg["epigenetic_clocks"]):
            continue
        if causal_genetics == "proteomic_gwas" and not (cg and cg["proteomic_g2g_score"] is not None):
            continue
        if causal_genetics == "exploratory_exwas" and not (cg and cg["exwas_p"] is not None):
            continue
        dm = prof.get("drug_moa")
        if moa == "inhibitor" and not (dm and dm["direction"] in ("inhibitor_only", "bidirectional")):
            continue
        if moa == "agonist" and not (dm and dm["direction"] in ("agonist_only", "bidirectional")):
            continue
        if moa == "bidirectional" and not (dm and dm["direction"] == "bidirectional"):
            continue
        if moa == "plasma_aligned" and not (dm and dm.get("plasma_alignment") in ("counter_aging", "bidirectional_choice")):
            continue
        if moa == "smr_aligned" and not (dm and dm.get("smr_alignment") in ("concordant", "bidirectional_choice")):
            continue
        sc = prof.get("single_cell")
        if single_cell == "cell_type_specific" and not (sc and sc["breadth"] == "cell_type_specific"):
            continue
        if single_cell == "lineage_enriched" and not (sc and sc["breadth"] in ("cell_type_specific", "lineage_enriched")):
            continue
        if single_cell in ("immune", "stromal_fibroblast", "vascular", "neural", "cardiac_muscle", "metabolic_hepatic", "pulmonary", "renal", "stem_progenitor"):
            if not (sc and sc["dominant_lineage"] == single_cell):
                continue
        if single_cell == "low_cardio_neuro" and not (sc and sc["cells"]["cardiomyocytes"] < 10.0 and sc["cells"]["brain_neurons"] < 10.0):
            continue
        st = prof.get("structure")
        if structure in ("well_ordered", "mixed_domain", "highly_disordered") and not (st and st["structural_class"] == structure):
            continue
        if structure == "has_pdb" and not (st and st["pdb_count"] > 0):
            continue
        if structure in ("kinase", "receptor_channel", "enzyme", "transcription_chromatin", "secreted_ligand", "chaperone"):
            if not (st and st["protein_class"] == structure):
                continue
        if has_gendr and not prof.get("gendr"):
            continue
        tx = prof.get("aging_transcriptomics")
        if transcriptomics == "replicated_blood" and not (tx and tx["blood_direction"]):
            continue
        if transcriptomics == "replicated_up" and not (tx and tx["blood_direction"] == "replicated_up"):
            continue
        if transcriptomics == "replicated_down" and not (tx and tx["blood_direction"] == "replicated_down"):
            continue
        if transcriptomics == "brain_aging" and not (tx and tx["brain_direction"]):
            continue
        if transcriptomics == "gtex_multi_tissue" and not (tx and tx["gtex_age_tissue_count"] >= 3):
            continue
        if transcriptomics == "heteroscedastic" and not (tx and tx["age_heteroscedasticity"]):
            continue
        if transcriptomics == "plasma_discordant" and not (tx and tx.get("plasma_mrna_concordance") == "discordant"):
            continue
        ep = prof.get("epigenetic_methylation")
        if methylation == "any" and not ep:
            continue
        if methylation == "mortality_ewas" and not (ep and ep["mortality_cpgs"] > 0):
            continue
        if methylation == "horvath_clock" and not (ep and ep["horvath_cpgs"]):
            continue
        if methylation == "cage_clock" and not (ep and ep["cage_clock_count"] > 0):
            continue
        if methylation == "linear_age" and not (ep and ep["linear_age_cpgs"] > 0):
            continue
        if methylation == "hypermethylated" and not (ep and ep["linear_direction"] == "hypermethylated"):
            continue
        if methylation == "hypomethylated" and not (ep and ep["linear_direction"] == "hypomethylated"):
            continue
        if methylation == "nonlinear_age" and not (ep and ep["nonlinear_age_cpgs"] > 0):
            continue
        ukb = prof.get("ukb_pqtl")
        if pqtl == "any" and not ukb:
            continue
        if pqtl == "cis_pqtl" and not (ukb and ukb["has_cis_pqtl"]):
            continue
        if pqtl == "gtex_coloc" and not (ukb and ukb["gtex_coloc_count"] > 0):
            continue
        if pqtl == "sex_dimorphic" and not (ukb and ukb["sex_dimorphic"]):
            continue
        if pqtl == "ukb_age_up" and not (ukb and ukb["age_direction"] == "increases"):
            continue
        if pqtl == "ukb_age_down" and not (ukb and ukb["age_direction"] == "decreases"):
            continue
        ps = prof.get("perturbseq")
        if perturbseq == "any" and not ps:
            continue
        if perturbseq == "rpe1_non_cancer" and not (ps and ps["has_rpe1_non_cancer"]):
            continue
        if perturbseq == "strong_hit" and not (ps and ps["strong_transcriptome_hit"]):
            continue
        if perturbseq == "sasp_suppressor" and not (ps and ps["senmayo_net_suppression"] > 0):
            continue
        if perturbseq == "sasp_inducer" and not (ps and ps["senmayo_net_suppression"] < 0):
            continue
        if perturbseq == "signor_validated" and not (ps and ps["signor_concordant"] > 0):
            continue
        sp = prof.get("senepy")
        if senepy == "any" and not sp:
            continue
        if senepy == "universal" and not (sp and sp["universal_human"]):
            continue
        if senepy == "hippocampus" and not (sp and sp["hippocampus_senescent"]):
            continue
        if senepy == "multi_tissue" and not (sp and sp["tissue_count"] >= 2):
            continue
        hiv = prof.get("human_interventions") or {}
        mm_mods = (hiv.get("metamex") or {}).get("modalities") or {}
        mm_rel = (hiv.get("metamex") or {}).get("aging_relation") or ""
        if interventions == "metamex_tr" and "tr" not in mm_mods:
            continue
        if interventions == "metamex_in" and "in" not in mm_mods:
            continue
        if interventions == "reverses_muscle_aging" and "reversed_by_exercise" not in mm_rel:
            continue
        if interventions == "mptr_oskm" and not hiv.get("mptr_state"):
            continue
        sic = prof.get("sc_immune_clock")
        if sc_immune == "any" and not sic:
            continue
        if sc_immune == "multi_lineage" and not (sic and sic["lineage_count"] >= 2):
            continue
        if sc_immune == "accelerates" and not (sic and sic["direction"] == "accelerates_immune_age"):
            continue
        if sc_immune == "youthful" and not (sic and sic["direction"] == "youthful_immune"):
            continue
        if sc_immune == "divergent" and not (sic and sic["direction"] == "lineage_divergent"):
            continue
        aw = prof.get("aging_wave")
        if aging_wave == "any" and not aw:
            continue
        if aging_wave == "crest_44" and not (aw and aw["crest_44"]):
            continue
        if aging_wave == "crest_60" and not (aw and aw["crest_60"]):
            continue
        if aging_wave == "crest_44_only" and not (aw and aw["wave_class"] == "crest_44_only"):
            continue
        if aging_wave == "crest_60_only" and not (aw and aw["wave_class"] == "crest_60_only"):
            continue
        if aging_wave == "both_crests" and not (aw and aw["wave_class"] == "both_44_and_60"):
            continue
        if aging_wave == "rapid_rise_60" and not (aw and aw["trajectory_pattern"] == "rapid_rise_60"):
            continue
        if aging_wave == "rapid_drop_60" and not (aw and aw["trajectory_pattern"] == "rapid_drop_60"):
            continue
        cp = prof.get("centenarian_proteome")
        if centenarian == "any" and not cp:
            continue
        if centenarian == "youth_preserved" and not (cp and cp["centenarian_class"] == "youth_preserved"):
            continue
        if centenarian == "shared_geriatric_aging" and not (cp and cp["centenarian_class"] == "shared_geriatric_aging"):
            continue
        if centenarian == "centenarian_extreme" and not (cp and cp["centenarian_class"] == "centenarian_extreme"):
            continue
        if centenarian == "replicated_3sites" and not (cp and cp["replicated_3sites"]):
            continue
        ch = prof.get("chip")
        if chip == "any" and not ch:
            continue
        if chip == "somatic_driver" and not (ch and ch["somatic_carriers"] > 0):
            continue
        if chip == "germline_prioritized" and not (ch and (ch["magma_gw_sig"] or ch["st31_prioritized"])):
            continue
        tg = prof.get("telomere_genetics")
        if telomere == "any" and not tg:
            continue
        if telomere == "causal_prioritized" and not (tg and tg["causal_prioritized"]):
            continue
        if telomere == "rare_lof" and not (tg and tg["rare_lof_sig"] in ("bonferroni", "nominal")):
            continue
        if telomere == "cancer_lengthening" and not (tg and tg["pleiotropy_flag"] == "cancer_lengthening_risk"):
            continue
        if telomere == "attrition_shortening" and not (tg and tg["pleiotropy_flag"] == "attrition_cad_fibrosis_risk"):
            continue
        msc = prof.get("muscle_sc")
        if muscle_sc == "any" and not msc:
            continue
        if muscle_sc == "musc" and not (msc and msc["musc_direction"]):
            continue
        if muscle_sc == "myofibers" and not (msc and msc["myofiber_direction"]):
            continue
        if muscle_sc == "nmj" and not (msc and msc["nmj_changed"]):
            continue
        if muscle_sc in ("stroma", "vascular", "immune") and not (msc and muscle_sc.capitalize() in msc["compartments"]):
            continue
        ss = prof.get("sasp_secretome")
        if sasp_secretome == "any" and not ss:
            continue
        if sasp_secretome == "core_sasp" and not (ss and ss["core_sasp_3inducers"]):
            continue
        if sasp_secretome == "exosome_up" and not (ss and ss["exosome_up"]):
            continue
        if sasp_secretome == "secreted_up" and not (ss and ss["n_up_conditions"] > 0):
            continue
        if sasp_secretome == "depleted" and not (ss and ss["sasp_class"] == "senescence_depleted"):
            continue
        bs = prof.get("brain_seaad")
        if brain_seaad == "any" and not bs:
            continue
        if brain_seaad == "dual_enriched" and not (bs and bs["neuron_vulnerability"] == "dual_enriched"):
            continue
        if brain_seaad == "dual_depleted" and not (bs and bs["neuron_vulnerability"] == "dual_depleted"):
            continue
        if brain_seaad == "enriched" and not (bs and bs["neuron_vulnerability"] in ("dual_enriched", "sst_or_pvalb_enriched")):
            continue
        if brain_seaad == "depleted" and not (bs and bs["neuron_vulnerability"] in ("dual_depleted", "sst_or_pvalb_depleted")):
            continue
        if brain_seaad == "microglia_plaque" and not (bs and bs["is_microglia_plaque"]):
            continue
        if brain_seaad == "interferon_brain" and not (bs and bs["is_interferon_brain"]):
            continue
        if brain_seaad == "ad_gwas" and not (bs and bs["is_ad_gwas"]):
            continue
        if organ_sc:
            hs = prof.get("heart_sc")
            ads = prof.get("adipose_sc")
            sks = prof.get("skin_sc")
            sc_n = prof.get("sc_organ_count") or 0
            match_osc = (
                (organ_sc == "heart_any" and bool(hs))
                or (organ_sc == "heart_cardiomyocyte" and bool(hs and hs["cardiomyocyte_dir"]))
                or (organ_sc == "heart_fibroblast" and bool(hs and hs["fibroblast_dir"]))
                or (organ_sc == "heart_vascular" and bool(hs and hs["vascular_dir"]))
                or (organ_sc == "heart_atac" and bool(hs and hs["in_snatac_motif"]))
                or (organ_sc == "adipose_any" and bool(ads))
                or (organ_sc == "adipose_preadipocyte" and bool(ads and ads["preadipocyte_dir"]))
                or (organ_sc == "adipose_mature" and bool(ads and ads["adipocyte_dir"]))
                or (organ_sc == "adipose_stem" and bool(ads and ads["stem_dir"]))
                or (organ_sc == "adipose_vascular" and bool(ads and ads["vascular_dir"]))
                or (organ_sc == "skin_any" and bool(sks))
                or (organ_sc == "skin_reticular" and bool(sks and sks["reticular_dir"]))
                or (organ_sc == "skin_proinf" and bool(sks and sks["proinf_dir"]))
                or (organ_sc == "skin_papillary" and bool(sks and sks["papillary_dir"]))
                or (organ_sc == "skin_mesenchymal" and bool(sks and sks["mesenchymal_dir"]))
                or (organ_sc == "pan_organ_4plus" and sc_n >= 4)
                or (organ_sc == "pan_organ_5plus" and sc_n >= 5)
            )
            if not match_osc:
                continue
        if dna_layer:
            da = prof.get("dna_arch") or {}
            mt = prof.get("mtdna_genetics")
            stis = prof.get("somatic_tissue")
            trep = prof.get("transient_reprogramming")
            mevo = prof.get("mammal_evolution")
            hiv_m = (prof.get("human_interventions") or {}).get("mptr_state")
            match_dna = (
                (dna_layer == "single_aav" and da.get("aav_fit") == "single_aav")
                or (dna_layer == "dna_repair" and bool(da.get("is_dna_repair")))
                or (dna_layer == "chromatin" and bool(da.get("is_chromatin")))
                or (dna_layer == "progeroid" and bool(da.get("progeroid_syndromes")))
                or (dna_layer == "mtdna" and bool(mt or da.get("is_mito_biogenesis")))
                or (dna_layer == "somatic_stomach" and bool(stis))
                or (dna_layer == "sarkar_reprog" and bool(trep))
                or (dna_layer == "consensus_reprog" and bool(trep and hiv_m))
                or (dna_layer == "mammal_constrained" and bool(mevo and mevo.get("evolution_class") in ("constrained_long_lived", "dual_longevity_signal")))
                or (dna_layer == "mammal_accelerated" and bool(mevo and mevo.get("evolution_class") in ("accelerated_long_lived", "dual_longevity_signal")))
            )
            if not match_dna:
                continue
        if needle and not any(
            needle in str(val).casefold()
            for val in (
                prof["symbol"], entrez, prof["genage_basis"] or "",
                *(lm["populations"] if lm else ()),
                *clin.get("clinvar_diseases", ()),
                *(d["name"] for d in clin.get("top_drugs", ())),
            )
        ):
            continue
        rows.append({"entrez": entrez, **prof})

    if sort == "causal":
        rows.sort(key=lambda r: (-r["causal_out"], -(r["causal_out"] + r["causal_in"]), r["symbol"]))
    elif sort == "longevitymap":
        rows.sort(key=lambda r: (-(r["longevitymap"]["significant"] if r["longevitymap"] else 0),
                                 -(r["longevitymap"]["studies"] if r["longevitymap"] else 0), r["symbol"]))
    elif sort == "clinical":
        rows.sort(key=lambda r: (
            -(1 if (r.get("clinical") or {}).get("max_clinical_stage") == "APPROVAL" else 0),
            -((r.get("clinical") or {}).get("clinical_drug_count", 0)),
            -r["layer_count"],
            r["symbol"],
        ))
    elif sort == "switchpoints":
        rows.sort(key=lambda r: (-r["switchpoint_count"], -r["reaction_count"], r["symbol"]))
    elif sort == "biogrid":
        rows.sort(key=lambda r: (-r["biogrid_partners"], -r["layer_count"], r["symbol"]))
    elif sort == "symbol":
        rows.sort(key=lambda r: r["symbol"])
    else:  # layers
        rows.sort(key=lambda r: (-r["layer_count"], -(r["causal_out"] + r["causal_in"]), -r["biogrid_partners"], r["symbol"]))

    return {
        "total": len(rows),
        "offset": offset,
        "limit": limit,
        "sources": payload["sources"],
        "rows": rows[offset : offset + limit],
    }


def _edge_sign(polarity: str) -> int:
    if polarity == "activates":
        return 1
    if polarity == "inhibits":
        return -1
    return 0


def _state_label(signs: set[int]) -> str:
    if 0 in signs or (1 in signs and -1 in signs):
        return "conflicting"
    if 1 in signs:
        return "increased"
    if -1 in signs:
        return "decreased"
    return "conflicting"


def causal_cascade(
    payload: dict,
    *,
    gene: str = "",
    compound: str = "",
    targets: str = "",
    action: str = "inhibit",
    depth: int = 2,
    direct_only: bool = False,
) -> dict:
    """Propagate signed 1-to-2-hop SIGNOR causal perturbations from a gene, curated compound, or custom multi-target stack."""
    depth = max(1, min(2, depth))
    if action not in ("inhibit", "activate"):
        raise ValueError("action must be 'inhibit' or 'activate'")

    profiles = payload["gene_profiles"]
    by_symbol = {p["symbol"].casefold(): (entrez, p) for entrez, p in profiles.items()}
    by_id = {p["id"].casefold(): (entrez, p) for entrez, p in profiles.items()}
    by_entrez = {entrez: (entrez, p) for entrez, p in profiles.items()}

    def lookup_gene(term: str):
        k = term.strip().casefold()
        return by_symbol.get(k) or by_id.get(k) or by_entrez.get(k)

    edges = [
        e for e in payload["causal_interactions"]
        if (not direct_only or e["direct"])
    ]
    adj: dict[str, list[dict]] = defaultdict(list)
    for edge in edges:
        adj[edge["from_id"]].append(edge)

    seeds: list[dict] = []
    seed_mode = "gene"
    compound_info = None

    if targets.strip():
        seed_mode = "multi_target"
        raw_items = [item.strip() for item in targets.split(",") if item.strip()]
        if not raw_items:
            raise ValueError("Provide at least one target in 'targets' (e.g. 'inhibit:BCL2,inhibit:BCL2L1')")
        if len(raw_items) > 6:
            raise ValueError("Custom multi-target perturbation supports at most 6 targets")
        by_seed_id: dict[str, dict] = {}
        for item in raw_items:
            if ":" in item:
                head, tail = item.split(":", 1)
                act = head.strip().lower()
                sym = tail.strip()
                if act not in ("inhibit", "activate"):
                    raise ValueError(f"Target action must be 'inhibit' or 'activate', got '{act}'")
            else:
                act = action
                sym = item
            hit = lookup_gene(sym)
            if not hit:
                raise LookupError(f"No atlas gene matches target: {sym}")
            entrez, prof = hit
            init_sign = -1 if act == "inhibit" else 1
            if prof["id"] in by_seed_id:
                existing = by_seed_id[prof["id"]]
                if existing["initial_sign"] != init_sign:
                    existing["initial_sign"] = 0
                    existing["initial_state"] = "conflicting"
                    existing["polarity"] = "mixed"
                continue
            by_seed_id[prof["id"]] = {
                "id": prof["id"],
                "symbol": prof["symbol"],
                "entrez": entrez,
                "initial_sign": init_sign,
                "initial_state": "decreased" if init_sign < 0 else "increased",
                "polarity": "inhibits" if init_sign < 0 else "activates",
                "mechanisms": [],
                "pmids": [],
            }
        seeds.extend(by_seed_id.values())
    elif compound.strip():
        seed_mode = "compound"
        needle = compound.strip().casefold()
        matches = [
            c for c in payload["chemical_modulators"]
            if c["compound"].casefold() == needle
            or (c["drugage"] and c["drugage"]["name"].casefold() == needle)
        ]
        if matches:
            compound_info = {
                "compound": matches[0]["compound"],
                "db": matches[0]["db"],
                "compound_id": matches[0]["compound_id"],
                "drugage": matches[0]["drugage"],
                "source": "signor",
            }
            for m in matches:
                sign = _edge_sign(m["polarity"])
                seeds.append({
                    "id": m["gene_id"],
                    "symbol": m["gene"],
                    "entrez": m["entrez"],
                    "initial_sign": sign,
                    "initial_state": _state_label({sign}),
                    "polarity": m["polarity"],
                    "mechanisms": m["mechanisms"],
                    "pmids": m["pmids"][:3],
                })
        else:
            clin_match = next(
                (
                    d for d in payload.get("clinical_drugs", [])
                    if d["compound"].casefold() == needle
                    or (d["drugage"] and d["drugage"]["name"].casefold() == needle)
                    or (d["chembl_id"] and d["chembl_id"].casefold() == needle)
                ),
                None,
            )
            if not clin_match:
                raise LookupError(f"No curated SIGNOR modulator or ChEMBL clinical drug matches: {compound}")
            compound_info = {
                "compound": clin_match["compound"],
                "db": "ChEMBL",
                "compound_id": clin_match["chembl_id"],
                "drugage": clin_match["drugage"],
                "source": "chembl_clinical",
                "max_stage": clin_match["max_stage"],
                "non_oncology": clin_match["non_oncology"],
            }
            for t in clin_match["targets"]:
                sign = _edge_sign(t["polarity"])
                seeds.append({
                    "id": t["gene_id"],
                    "symbol": t["symbol"],
                    "entrez": t["entrez"],
                    "initial_sign": sign,
                    "initial_state": _state_label({sign}),
                    "polarity": t["polarity"],
                    "mechanisms": [t["action_type"].lower()] if t.get("action_type") else [],
                    "pmids": [],
                })
    elif gene.strip():
        hit = lookup_gene(gene)
        if not hit:
            raise LookupError(f"No atlas gene matches: {gene}")
        entrez, prof = hit
        init_sign = -1 if action == "inhibit" else 1
        seeds.append({
            "id": prof["id"],
            "symbol": prof["symbol"],
            "entrez": entrez,
            "initial_sign": init_sign,
            "initial_state": "decreased" if init_sign < 0 else "increased",
            "polarity": "inhibits" if init_sign < 0 else "activates",
            "mechanisms": [],
            "pmids": [],
        })
    else:
        raise ValueError("Provide 'gene', 'compound', or 'targets'")

    seed_ids = {s["id"] for s in seeds}
    reached_hop: dict[str, int] = {}
    reached_signs: dict[str, set[int]] = defaultdict(set)
    reached_paths: dict[str, list[list[dict]]] = defaultdict(list)

    # Hop 1 from seeds
    frontier: list[tuple[str, int, list[dict]]] = []
    for seed in seeds:
        if seed_mode == "compound":
            reached_hop[seed["id"]] = 0
            reached_signs[seed["id"]].add(seed["initial_sign"])
        for edge in adj.get(seed["id"], ()):
            tgt = edge["to_id"]
            if tgt in seed_ids:
                continue
            sig = seed["initial_sign"] * _edge_sign(edge["polarity"])
            if tgt not in reached_hop or reached_hop[tgt] >= 1:
                reached_hop[tgt] = 1
                reached_signs[tgt].add(sig)
                reached_paths[tgt].append([edge])
                frontier.append((tgt, sig, [edge]))

    # Hop 2
    if depth >= 2:
        hop1_nodes = {nid for nid, h in reached_hop.items() if h == 1}
        for node_id in sorted(hop1_nodes):
            node_signs = reached_signs[node_id]
            rep_path = reached_paths[node_id][0]
            for edge in adj.get(node_id, ()):
                tgt = edge["to_id"]
                if tgt in seed_ids or tgt in hop1_nodes:
                    continue
                for nsig in node_signs:
                    sig = nsig * _edge_sign(edge["polarity"])
                    reached_hop[tgt] = 2
                    reached_signs[tgt].add(sig)
                if len(reached_paths[tgt]) < 4:
                    reached_paths[tgt].append([*rep_path, edge])

    # Detect 2-node and 3-node signed causal feedback loops returning to any seed gene
    feedback_loops = []
    seen_loops: set[tuple[str, ...]] = set()
    for seed in seeds:
        sid = seed["id"]
        for e1 in adj.get(sid, ()):
            mid = e1["to_id"]
            if mid == sid:
                continue
            for e2 in adj.get(mid, ()):
                if e2["to_id"] == sid:
                    key = (sid, mid)
                    if key not in seen_loops:
                        seen_loops.add(key)
                        prod = _edge_sign(e1["polarity"]) * _edge_sign(e2["polarity"])
                        feedback_loops.append({
                            "length": 2,
                            "loop_type": "negative" if prod < 0 else ("positive" if prod > 0 else "ambiguous"),
                            "nodes": [e1["from"], e1["to"], e2["to"]],
                            "steps": [
                                {"from": e1["from"], "to": e1["to"], "polarity": e1["polarity"],
                                 "mechanisms": e1["mechanisms"], "residues": e1["residues"], "pmids": e1["pmids"][:2]},
                                {"from": e2["from"], "to": e2["to"], "polarity": e2["polarity"],
                                 "mechanisms": e2["mechanisms"], "residues": e2["residues"], "pmids": e2["pmids"][:2]},
                            ],
                        })
                elif e2["to_id"] != mid:
                    third = e2["to_id"]
                    for e3 in adj.get(third, ()):
                        if e3["to_id"] == sid:
                            key = (sid, mid, third)
                            if key not in seen_loops:
                                seen_loops.add(key)
                                prod = _edge_sign(e1["polarity"]) * _edge_sign(e2["polarity"]) * _edge_sign(e3["polarity"])
                                feedback_loops.append({
                                    "length": 3,
                                    "loop_type": "negative" if prod < 0 else ("positive" if prod > 0 else "ambiguous"),
                                    "nodes": [e1["from"], e1["to"], e2["to"], e3["to"]],
                                    "steps": [
                                        {"from": e1["from"], "to": e1["to"], "polarity": e1["polarity"],
                                         "mechanisms": e1["mechanisms"], "residues": e1["residues"], "pmids": e1["pmids"][:2]},
                                        {"from": e2["from"], "to": e2["to"], "polarity": e2["polarity"],
                                         "mechanisms": e2["mechanisms"], "residues": e2["residues"], "pmids": e2["pmids"][:2]},
                                        {"from": e3["from"], "to": e3["to"], "polarity": e3["polarity"],
                                         "mechanisms": e3["mechanisms"], "residues": e3["residues"], "pmids": e3["pmids"][:2]},
                                    ],
                                })
    feedback_loops.sort(key=lambda loop: (loop["length"], loop["loop_type"] != "negative", loop["nodes"]))

    affected = []
    senescence_balance = {
        "induces_increased": 0,
        "induces_decreased": 0,
        "inhibits_increased": 0,
        "inhibits_decreased": 0,
        "conflicting": 0,
    }
    process_hits: Counter[str] = Counter()
    affected_syms: set[str] = set()
    used_edges: dict[tuple[str, str], dict] = {}

    for nid, hop in reached_hop.items():
        if hop == 0:
            continue
        entrez, prof = by_id[nid.casefold()]
        state = _state_label(reached_signs[nid])
        eff = prof["cellage_effect"]
        if state == "conflicting":
            senescence_balance["conflicting"] += 1
        elif eff == "Induces" and state == "increased":
            senescence_balance["induces_increased"] += 1
        elif eff == "Induces" and state == "decreased":
            senescence_balance["induces_decreased"] += 1
        elif eff == "Inhibits" and state == "increased":
            senescence_balance["inhibits_increased"] += 1
        elif eff == "Inhibits" and state == "decreased":
            senescence_balance["inhibits_decreased"] += 1

        for pid in prof["processes"]:
            process_hits[pid] += 1
        affected_syms.add(prof["symbol"])

        paths_out = []
        for p in reached_paths[nid][:3]:
            for step in p:
                used_edges[(step["from_id"], step["to_id"])] = {
                    "from": step["from"],
                    "to": step["to"],
                    "from_id": step["from_id"],
                    "to_id": step["to_id"],
                    "polarity": step["polarity"],
                    "mechanisms": step["mechanisms"],
                    "residues": step["residues"],
                    "direct": step["direct"],
                    "pmids": step["pmids"][:2],
                }
            paths_out.append([
                {
                    "from": s["from"],
                    "to": s["to"],
                    "polarity": s["polarity"],
                    "mechanisms": s["mechanisms"],
                    "residues": s["residues"],
                    "direct": s["direct"],
                    "pmids": s["pmids"][:2],
                }
                for s in p
            ])

        pb = prof.get("plasma_biomarker")
        affected.append({
            "id": nid,
            "symbol": prof["symbol"],
            "entrez": entrez,
            "hop": hop,
            "predicted_state": state,
            "cellage_effect": eff,
            "cellage_cancer": prof["cellage_cancer"],
            "expression_signature": prof["expression_signature"]["direction"] if prof.get("expression_signature") else None,
            "longevitymap_significant": prof["longevitymap"]["significant"] if prof.get("longevitymap") else 0,
            "plasma_direction": pb["direction"] if pb else None,
            "plasma_organ_clock": pb["organ_clock"] if pb else None,
            "plasma_protage": pb["protage"] if pb else False,
            "processes": prof["processes"],
            "paths": paths_out,
        })

    affected.sort(
        key=lambda r: (
            r["hop"],
            r["predicted_state"] == "conflicting",
            -sum(len(s["pmids"]) for s in r["paths"][0]),
            r["symbol"],
        )
    )
    proc_names = {p["id"]: p["name"] for p in payload["processes"]}
    reached_processes = [
        {"id": pid, "name": proc_names.get(pid, pid), "count": count}
        for pid, count in sorted(process_hits.items(), key=lambda kv: (-kv[1], proc_names.get(kv[0], kv[0])))
    ]

    all_syms = affected_syms | {s["symbol"] for s in seeds}
    switchpoints = [
        {
            "id": rxn["id"],
            "name": rxn["name"],
            "diagram": rxn["diagram"],
            "glyph": rxn["glyph"],
            "matched_genes": sorted(all_syms & set(rxn["induces"] + rxn["inhibits"])),
        }
        for rxn in payload["switchpoint_reactions"]
        if len(all_syms & set(rxn["induces"] + rxn["inhibits"])) >= 2
    ]
    switchpoints.sort(key=lambda r: (-len(r["matched_genes"]), r["name"]))

    plasma_measured = [r for r in affected if r["plasma_direction"]]
    plasma_age_hits = [r for r in plasma_measured if r["plasma_direction"] in ("increases", "decreases", "protage_only")]
    plasma_counter = []
    plasma_pro = []
    for r in plasma_age_hits:
        pdir, st = r["plasma_direction"], r["predicted_state"]
        if (pdir == "increases" and st == "decreased") or (pdir == "decreases" and st == "increased"):
            plasma_counter.append(r)
        elif (pdir == "increases" and st == "increased") or (pdir == "decreases" and st == "decreased"):
            plasma_pro.append(r)

    state_by_sym: dict[str, str] = {s["symbol"]: s["initial_state"] for s in seeds}
    for r in affected:
        state_by_sym[r["symbol"]] = r["predicted_state"]
    organ_aging_profile = _compute_organ_aging_profile(
        state_by_sym,
        payload.get("organ_aging_signatures") or {},
    )

    lincs_empirical = None
    if seed_mode == "compound" and compound_info:
        lincs_lookup = _build_lincs_lookup(payload)
        lrec = lincs_lookup.get(_canonical_compound_key(compound_info["compound"]))
        if lrec:
            up_set = set(lrec["up_genes"])
            dn_set = set(lrec["down_genes"])
            conc_genes: list[str] = []
            disc_genes: list[str] = []
            for sym, pred in state_by_sym.items():
                if pred == "increased":
                    if sym in up_set:
                        conc_genes.append(sym)
                    elif sym in dn_set:
                        disc_genes.append(sym)
                elif pred == "decreased":
                    if sym in dn_set:
                        conc_genes.append(sym)
                    elif sym in up_set:
                        disc_genes.append(sym)
            conc_genes.sort()
            disc_genes.sort()
            lincs_empirical = {
                "lincs_name": lrec["lincs_name"],
                "up_count": len(lrec["up_genes"]),
                "down_count": len(lrec["down_genes"]),
                "senmayo_down": lrec["senmayo_down"],
                "senmayo_up": lrec["senmayo_up"],
                "senmayo_net": lrec["senmayo_net"],
                "organ_scores": lrec["organ_scores"],
                "reverses_organs": lrec["reverses_organs"],
                "aggravates_organs": lrec["aggravates_organs"],
                "exercise_concordance": lrec.get("exercise_concordance"),
                "concordant_genes": conc_genes,
                "discordant_genes": disc_genes,
            }

    pharmacovigilance = None
    bbb_permeability = None
    if seed_mode == "compound" and compound_info:
        pv_rec = _lookup_pv(payload, compound_info["compound"])
        if pv_rec:
            pharmacovigilance = pv_rec
        bbb_rec = _lookup_bbb(payload, compound_info["compound"])
        if bbb_rec:
            bbb_permeability = bbb_rec

    return {
        "mode": seed_mode,
        "action": action if seed_mode == "gene" else seed_mode,
        "depth": depth,
        "direct_only": direct_only,
        "compound": compound_info,
        "seeds": seeds,
        "disclaimer": "Signed propagation traces curated SIGNOR 4.0 human causal edges and does not model cell-type stoichiometry, kinetics or clinical outcomes.",
        "summary": {
            "total_reached": len(affected),
            "hop1_count": sum(r["hop"] == 1 for r in affected),
            "hop2_count": sum(r["hop"] == 2 for r in affected),
            "increased": sum(r["predicted_state"] == "increased" for r in affected),
            "decreased": sum(r["predicted_state"] == "decreased" for r in affected),
            "conflicting": sum(r["predicted_state"] == "conflicting" for r in affected),
            "feedback_loops": len(feedback_loops),
            "senescence_balance": senescence_balance,
            "organ_aging_profile": organ_aging_profile,
            "lincs_empirical": lincs_empirical,
            "pharmacovigilance": pharmacovigilance,
            "bbb_permeability": bbb_permeability,
            "plasma_pd_readouts": {
                "measured": len(plasma_measured),
                "age_associated": len(plasma_age_hits),
                "counter_aging": len(plasma_counter),
                "pro_aging": len(plasma_pro),
                "top_readouts": [
                    {
                        "symbol": r["symbol"],
                        "predicted_state": r["predicted_state"],
                        "plasma_direction": r["plasma_direction"],
                        "organ_clock": r["plasma_organ_clock"],
                        "protage": r["plasma_protage"],
                    }
                    for r in (plasma_counter + plasma_pro)[:8]
                ],
            },
        },
        "reached_processes": reached_processes,
        "switchpoint_reactions": switchpoints[:20],
        "feedback_loops": feedback_loops[:25],
        "edges": sorted(used_edges.values(), key=lambda e: (e["from"], e["to"])),
        "affected": affected,
    }


def _single_cell_ncpm(prof: dict, cell_type: str) -> float:
    sc = prof.get("single_cell")
    if not sc:
        return 0.0
    cells = sc.get("cells") or {}
    if cell_type in cells and cells[cell_type] is not None:
        return round(float(cells[cell_type]), 1)
    for item in sc.get("top_cells") or ():
        if (item.get("cell") or "").strip().lower() == cell_type:
            return round(float(item.get("ncpm") or 0.0), 1)
    return 0.0


def _build_combination_safety_audit(
    arm_a: dict,
    arm_b: dict,
    combined_genes: list[dict],
    by_id: dict[str, tuple[str, dict]],
) -> dict:
    """Compute deterministic safety, toxicity overlap and trial-readiness audit for a dual perturbation."""
    seed_profs_a = sorted(
        (by_id[s["id"]][1] for s in arm_a["seeds"] if s["id"] in by_id),
        key=lambda p: p["symbol"],
    )
    seed_profs_b = sorted(
        (by_id[s["id"]][1] for s in arm_b["seeds"] if s["id"] in by_id),
        key=lambda p: p["symbol"],
    )

    def _arm_peak(profs: list[dict], cell_type: str) -> tuple[float, str | None]:
        best_val = 0.0
        best_gene = None
        for prof in profs:
            val = _single_cell_ncpm(prof, cell_type)
            if val > best_val:
                best_val = val
                best_gene = prof["symbol"]
        return round(best_val, 1), best_gene

    single_cell_exposure = []
    for cell_type, label in _CRITICAL_CELL_TYPES:
        a_max, a_gene = _arm_peak(seed_profs_a, cell_type)
        b_max, b_gene = _arm_peak(seed_profs_b, cell_type)
        overlapping = a_max >= 15.0 and b_max >= 15.0
        peak = max(a_max, b_max)
        if peak >= 50.0 or overlapping:
            severity = "high"
        elif peak >= 15.0:
            severity = "moderate"
        else:
            severity = "low"
        single_cell_exposure.append({
            "cell_type": cell_type,
            "label": label,
            "arm_a_max_ncpm": a_max,
            "arm_a_gene": a_gene,
            "arm_b_max_ncpm": b_max,
            "arm_b_gene": b_gene,
            "overlapping_risk": overlapping,
            "severity": severity,
        })

    arm_a_safety_events = sorted({
        ev for p in seed_profs_a for ev in (p.get("clinical") or {}).get("safety_events", [])
    })
    arm_b_safety_events = sorted({
        ev for p in seed_profs_b for ev in (p.get("clinical") or {}).get("safety_events", [])
    })
    shared_safety_events = sorted(set(arm_a_safety_events) & set(arm_b_safety_events))

    trial_stops = []
    for arm_tag, profs in (("arm_a", seed_profs_a), ("arm_b", seed_profs_b)):
        for prof in profs:
            ct = prof.get("clinical_trials") or {}
            saf = int(ct.get("safety_stopped") or 0)
            eff = int(ct.get("efficacy_stopped") or 0)
            if saf > 0 or eff > 0:
                why_list = ct.get("why_stopped_samples") or []
                top_nct = ""
                if saf > 0:
                    top_nct = next((w["nct"] for w in why_list if w.get("category") == "safety_toxicity"), "")
                if not top_nct and eff > 0:
                    top_nct = next((w["nct"] for w in why_list if w.get("category") == "lack_of_efficacy"), "")
                if not top_nct and why_list:
                    top_nct = why_list[0].get("nct", "")
                if not top_nct and (ct.get("sample_ncts") or []):
                    top_nct = ct["sample_ncts"][0].get("nct", "")
                trial_stops.append({
                    "arm": arm_tag,
                    "symbol": prof["symbol"],
                    "safety_stopped": saf,
                    "efficacy_stopped": eff,
                    "top_nct": top_nct,
                })

    essential_seeds = {
        "arm_a": [p["symbol"] for p in seed_profs_a if (p.get("clinical") or {}).get("is_essential") is True],
        "arm_b": [p["symbol"] for p in seed_profs_b if (p.get("clinical") or {}).get("is_essential") is True],
    }
    oncology_only_seeds = {
        "arm_a": [p["symbol"] for p in seed_profs_a if (p.get("clinical") or {}).get("indication_scope") == "oncology_only"],
        "arm_b": [p["symbol"] for p in seed_profs_b if (p.get("clinical") or {}).get("indication_scope") == "oncology_only"],
    }
    lethal_a = [p["symbol"] for p in seed_profs_a if (p.get("mouse_ko") or {}).get("developmental_lethal") is True]
    lethal_b = [p["symbol"] for p in seed_profs_b if (p.get("mouse_ko") or {}).get("developmental_lethal") is True]
    mouse_lethal_seeds = {
        "arm_a": lethal_a,
        "arm_b": lethal_b,
        "both_arms": bool(lethal_a and lethal_b),
    }

    counter_aging_plasma = []
    mortality_or_clock_dnam = []
    for row in combined_genes:
        hit = by_id.get(row["id"])
        if not hit:
            continue
        prof = hit[1]
        if row["category"] in ("convergent", "only_a", "only_b"):
            state = row["arm_a_state"] if row["arm_a_state"] in ("increased", "decreased") else row["arm_b_state"]
            pb = prof.get("plasma_biomarker")
            if pb and state in ("increased", "decreased"):
                pdir = pb.get("direction")
                if (pdir == "increases" and state == "decreased") or (pdir == "decreases" and state == "increased"):
                    counter_aging_plasma.append({
                        "symbol": prof["symbol"],
                        "state": state,
                        "plasma_direction": pdir,
                        "organ_clock": pb.get("organ_clock"),
                        "protage": bool(pb.get("protage")),
                    })
        ep = prof.get("epigenetic_methylation")
        if ep:
            mort = int(ep.get("mortality_cpgs") or 0)
            horvath = len(ep.get("horvath_cpgs") or [])
            cage = int(ep.get("cage_clock_count") or 0)
            if mort > 0 or horvath > 0 or cage > 0:
                mortality_or_clock_dnam.append({
                    "symbol": prof["symbol"],
                    "mortality_cpgs": mort,
                    "horvath_cpgs": horvath,
                    "cage_clock_count": cage,
                })

    counter_aging_plasma.sort(
        key=lambda r: (not r["protage"], r["organ_clock"] is None, r["symbol"])
    )
    mortality_or_clock_dnam.sort(
        key=lambda r: (-r["mortality_cpgs"], -r["horvath_cpgs"], -r["cage_clock_count"], r["symbol"])
    )

    is_high_risk = (
        any(e["overlapping_risk"] for e in single_cell_exposure)
        or any(max(e["arm_a_max_ncpm"], e["arm_b_max_ncpm"]) >= 100.0 for e in single_cell_exposure)
        or len(shared_safety_events) > 0
        or any(t["safety_stopped"] > 0 for t in trial_stops)
        or (len(essential_seeds["arm_a"]) > 0 and len(essential_seeds["arm_b"]) > 0)
    )
    is_caution = (
        any(e["severity"] in ("moderate", "high") for e in single_cell_exposure)
        or any(t["efficacy_stopped"] > 0 for t in trial_stops)
        or len(essential_seeds["arm_a"]) > 0
        or len(essential_seeds["arm_b"]) > 0
        or len(oncology_only_seeds["arm_a"]) > 0
        or len(oncology_only_seeds["arm_b"]) > 0
        or mouse_lethal_seeds["both_arms"]
    )
    overall_flag = "high_risk" if is_high_risk else ("caution" if is_caution else "clear")

    warnings: list[str] = []
    for e in single_cell_exposure:
        if e["overlapping_risk"]:
            warnings.append(
                f"Overlapping {e['label'].lower()} exposure: {e['arm_a_gene']} ({e['arm_a_max_ncpm']:.1f} nCPM) and {e['arm_b_gene']} ({e['arm_b_max_ncpm']:.1f} nCPM)."
            )
        else:
            peak_val = max(e["arm_a_max_ncpm"], e["arm_b_max_ncpm"])
            peak_gene = e["arm_a_gene"] if e["arm_a_max_ncpm"] >= e["arm_b_max_ncpm"] else e["arm_b_gene"]
            if peak_val >= 100.0 and peak_gene:
                warnings.append(f"High {e['label'].lower()} baseline expression on {peak_gene} ({peak_val:.1f} nCPM).")
            elif e["severity"] == "high" and peak_gene:
                warnings.append(f"Elevated {e['label'].lower()} baseline expression on {peak_gene} ({peak_val:.1f} nCPM).")
    if shared_safety_events:
        warnings.append(f"Shared Open Targets safety liabilities on both arms: {', '.join(shared_safety_events)}.")
    for t in trial_stops:
        if t["safety_stopped"] > 0:
            nct_note = f", e.g. {t['top_nct']}" if t["top_nct"] else ""
            plural = "s" if t["safety_stopped"] != 1 else ""
            warnings.append(f"ClinicalTrials.gov safety stop on {t['symbol']} ({t['safety_stopped']} trial{plural}{nct_note}).")
        if t["efficacy_stopped"] > 0:
            nct_note = f", e.g. {t['top_nct']}" if t["top_nct"] else ""
            plural = "s" if t["efficacy_stopped"] != 1 else ""
            warnings.append(f"ClinicalTrials.gov efficacy stop on {t['symbol']} ({t['efficacy_stopped']} trial{plural}{nct_note}).")
    if essential_seeds["arm_a"] and essential_seeds["arm_b"]:
        warnings.append(
            f"Both arms hit DepMap essential genes ({', '.join(essential_seeds['arm_a'])} and {', '.join(essential_seeds['arm_b'])})."
        )
    elif essential_seeds["arm_a"] or essential_seeds["arm_b"]:
        all_ess = sorted(set(essential_seeds["arm_a"]) | set(essential_seeds["arm_b"]))
        warnings.append(f"DepMap essential seed target: {', '.join(all_ess)}.")
    if oncology_only_seeds["arm_a"] or oncology_only_seeds["arm_b"]:
        all_onc = sorted(set(oncology_only_seeds["arm_a"]) | set(oncology_only_seeds["arm_b"]))
        warnings.append(f"Oncology-only clinical precedence on seed target: {', '.join(all_onc)}.")
    if mouse_lethal_seeds["both_arms"]:
        warnings.append(
            f"Non-human IMPC/MGI mouse knockout lethality on both arms ({', '.join(mouse_lethal_seeds['arm_a'])} and {', '.join(mouse_lethal_seeds['arm_b'])})."
        )

    pv_a = arm_a["summary"].get("pharmacovigilance")
    pv_b = arm_b["summary"].get("pharmacovigilance")
    shared_faers = _shared_faers(pv_a, pv_b)
    shared_pk = _shared_pk_genes(pv_a, pv_b)
    if pv_a and pv_a.get("withdrawn"):
        warnings.append(f"Arm A drug ({arm_a['compound']['compound']}) has a ChEMBL market withdrawal warning.")
        overall_flag = "high_risk"
    if pv_b and pv_b.get("withdrawn"):
        warnings.append(f"Arm B drug ({arm_b['compound']['compound']}) has a ChEMBL market withdrawal warning.")
        overall_flag = "high_risk"
    if pv_a and pv_a.get("black_box_warning"):
        tox = f" ({', '.join(pv_a['toxicity_classes'][:3])})" if pv_a.get("toxicity_classes") else ""
        warnings.append(f"Arm A drug ({arm_a['compound']['compound']}) carries an FDA Black-Box Warning{tox}.")
    if pv_b and pv_b.get("black_box_warning"):
        tox = f" ({', '.join(pv_b['toxicity_classes'][:3])})" if pv_b.get("toxicity_classes") else ""
        warnings.append(f"Arm B drug ({arm_b['compound']['compound']}) carries an FDA Black-Box Warning{tox}.")
    if shared_faers:
        warnings.append(f"Shared FDA FAERS post-marketing adverse-event signals on both drugs: {', '.join(shared_faers[:5])}.")
        if overall_flag == "clear":
            overall_flag = "caution"
    if shared_pk:
        warnings.append(
            f"Shared ClinPGx PK/ADME clearance or transporter genes on both drugs ({', '.join(shared_pk[:6])}); monitor drug-drug pharmacokinetic interaction and plasma exposure."
        )
        if overall_flag == "clear":
            overall_flag = "caution"

    strengths: list[str] = []
    if not shared_safety_events:
        strengths.append("No shared Open Targets safety liabilities across Arm A and Arm B seed targets.")
    if not any(e["overlapping_risk"] for e in single_cell_exposure):
        strengths.append("No overlapping critical single-cell toxicity exposure (>= 15 nCPM on both arms).")
    if pv_a and pv_b and not shared_pk:
        strengths.append("No shared ClinPGx CYP450 or transporter PK genes between Arm A and Arm B.")
    if not any(t["safety_stopped"] > 0 for t in trial_stops):
        strengths.append("No safety-stopped ClinicalTrials.gov aging/age-disease trials on direct seed targets.")
    if not essential_seeds["arm_a"] and not essential_seeds["arm_b"]:
        strengths.append("Direct seed targets are non-essential in DepMap.")
    if not oncology_only_seeds["arm_a"] and not oncology_only_seeds["arm_b"]:
        strengths.append("No oncology-only seed targets.")
    if counter_aging_plasma:
        plural = "s" if len(counter_aging_plasma) != 1 else ""
        strengths.append(f"{len(counter_aging_plasma)} counter-aging blood plasma PD readout{plural} available for human trials.")
    if mortality_or_clock_dnam:
        plural = "s" if len(mortality_or_clock_dnam) != 1 else ""
        strengths.append(f"{len(mortality_or_clock_dnam)} reached DNA methylation mortality or epigenetic clock gene{plural}.")

    return {
        "overall_flag": overall_flag,
        "warnings": warnings,
        "strengths": strengths,
        "single_cell_exposure": single_cell_exposure,
        "shared_safety_events": shared_safety_events,
        "arm_a_safety_events": arm_a_safety_events,
        "arm_b_safety_events": arm_b_safety_events,
        "shared_faers_events": shared_faers,
        "shared_pk_genes": shared_pk,
        "arm_a_pv": _compact_pv(pv_a),
        "arm_b_pv": _compact_pv(pv_b),
        "trial_stops": trial_stops,
        "essential_seeds": essential_seeds,
        "oncology_only_seeds": oncology_only_seeds,
        "mouse_lethal_seeds": mouse_lethal_seeds,
        "trial_pd_readouts": {
            "counter_aging_plasma": counter_aging_plasma,
            "mortality_or_clock_dnam": mortality_or_clock_dnam,
        },
    }


def combination_cascade(
    payload: dict,
    *,
    a_gene: str = "",
    a_compound: str = "",
    a_targets: str = "",
    a_action: str = "inhibit",
    b_gene: str = "",
    b_compound: str = "",
    b_targets: str = "",
    b_action: str = "inhibit",
    depth: int = 2,
    direct_only: bool = False,
) -> dict:
    """Compare two simultaneous signed SIGNOR perturbations (single gene, compound, or custom multi-target stacks)."""
    arm_a = causal_cascade(
        payload,
        gene=a_gene,
        compound=a_compound,
        targets=a_targets,
        action=a_action,
        depth=depth,
        direct_only=direct_only,
    )
    arm_b = causal_cascade(
        payload,
        gene=b_gene,
        compound=b_compound,
        targets=b_targets,
        action=b_action,
        depth=depth,
        direct_only=direct_only,
    )

    profiles = payload["gene_profiles"]
    by_id = {p["id"]: (entrez, p) for entrez, p in profiles.items()}
    proc_names = {p["id"]: p["name"] for p in payload["processes"]}

    def _arm_label(res: dict) -> str:
        if res["mode"] == "compound" and res["compound"]:
            return res["compound"]["compound"]
        if res["mode"] == "multi_target":
            return " + ".join(
                f"{s['symbol']}{'-' if s['initial_state'] == 'decreased' else '+'}"
                for s in res["seeds"][:4]
            )
        return f"{res['action'].capitalize()} {res['seeds'][0]['symbol']}"

    def _node_map(res: dict) -> dict[str, dict]:
        out: dict[str, dict] = {}
        for s in res["seeds"]:
            out[s["id"]] = {
                "hop": 0,
                "state": s["initial_state"],
                "paths": [],
            }
        for row in res["affected"]:
            if row["id"] not in out:
                out[row["id"]] = {
                    "hop": row["hop"],
                    "state": row["predicted_state"],
                    "paths": row["paths"][:2],
                }
        return out

    map_a = _node_map(arm_a)
    map_b = _node_map(arm_b)
    label_a = _arm_label(arm_a)
    label_b = _arm_label(arm_b)

    # Identify feedback loops of one arm whose non-seed nodes are modulated by the partner arm.
    def _intercepted_loops(src_res: dict, src_label: str, src_map: dict, partner_label: str, partner_map: dict) -> list[dict]:
        seed_syms = {s["symbol"] for s in src_res["seeds"]}
        partner_by_sym = {by_id[nid][1]["symbol"]: info for nid, info in partner_map.items() if nid in by_id}
        src_by_sym = {by_id[nid][1]["symbol"]: info for nid, info in src_map.items() if nid in by_id}
        hits = []
        for loop in src_res["feedback_loops"]:
            non_seed = [n for n in dict.fromkeys(loop["nodes"]) if n not in seed_syms]
            intercepted = []
            for sym in non_seed:
                p_info = partner_by_sym.get(sym)
                if not p_info:
                    continue
                s_info = src_by_sym.get(sym)
                s_state = s_info["state"] if s_info else None
                p_state = p_info["state"]
                opposes = {s_state, p_state} == {"increased", "decreased"}
                intercepted.append({
                    "symbol": sym,
                    "source_state": s_state,
                    "partner_state": p_state,
                    "partner_hop": p_info["hop"],
                    "opposes": opposes,
                })
            if intercepted:
                hits.append({
                    "source_arm": src_label,
                    "partner_arm": partner_label,
                    "loop_type": loop["loop_type"],
                    "length": loop["length"],
                    "nodes": loop["nodes"],
                    "intercepted_nodes": intercepted,
                    "has_opposing_intercept": any(n["opposes"] for n in intercepted),
                    "pmids": sorted({p for s in loop["steps"] for p in s["pmids"]}, key=int)[:4],
                })
        hits.sort(key=lambda h: (not h["has_opposing_intercept"], h["loop_type"] != "negative", h["length"], h["nodes"]))
        return hits

    interceptions_a_by_b = _intercepted_loops(arm_a, label_a, map_a, label_b, map_b)
    interceptions_b_by_a = _intercepted_loops(arm_b, label_b, map_b, label_a, map_a)
    loop_intercept_syms = {
        n["symbol"]
        for item in (*interceptions_a_by_b, *interceptions_b_by_a)
        for n in item["intercepted_nodes"]
    }

    combined_genes = []
    counts = {"convergent": 0, "opposing": 0, "mixed_shared": 0, "only_a": 0, "only_b": 0}
    sen_convergent = {"induces_increased": 0, "induces_decreased": 0, "inhibits_increased": 0, "inhibits_decreased": 0}

    for nid in sorted(set(map_a) | set(map_b)):
        if nid not in by_id:
            continue
        entrez, prof = by_id[nid]
        ia = map_a.get(nid)
        ib = map_b.get(nid)
        sa = ia["state"] if ia else None
        sb = ib["state"] if ib else None
        if ia and ib:
            if sa == sb and sa in ("increased", "decreased"):
                category = "convergent"
                eff = prof["cellage_effect"]
                if eff == "Induces" and sa == "increased":
                    sen_convergent["induces_increased"] += 1
                elif eff == "Induces" and sa == "decreased":
                    sen_convergent["induces_decreased"] += 1
                elif eff == "Inhibits" and sa == "increased":
                    sen_convergent["inhibits_increased"] += 1
                elif eff == "Inhibits" and sa == "decreased":
                    sen_convergent["inhibits_decreased"] += 1
            elif {sa, sb} == {"increased", "decreased"}:
                category = "opposing"
            else:
                category = "mixed_shared"
        elif ia:
            category = "only_a"
        else:
            category = "only_b"
        counts[category] += 1
        clin = prof.get("clinical") or {}
        combined_genes.append({
            "id": nid,
            "symbol": prof["symbol"],
            "entrez": entrez,
            "category": category,
            "arm_a_hop": ia["hop"] if ia else None,
            "arm_a_state": sa,
            "arm_b_hop": ib["hop"] if ib else None,
            "arm_b_state": sb,
            "in_intercepted_loop": prof["symbol"] in loop_intercept_syms,
            "cellage_effect": prof["cellage_effect"],
            "cellage_cancer": prof["cellage_cancer"],
            "clinical_stage": clin.get("max_clinical_stage"),
            "processes": prof["processes"],
            "arm_a_path": ia["paths"][0] if (ia and ia["paths"]) else [],
            "arm_b_path": ib["paths"][0] if (ib and ib["paths"]) else [],
        })

    cat_order = {"opposing": 0, "convergent": 1, "mixed_shared": 2, "only_a": 3, "only_b": 4}
    combined_genes.sort(
        key=lambda r: (
            cat_order[r["category"]],
            not r["in_intercepted_loop"],
            min(r["arm_a_hop"] if r["arm_a_hop"] is not None else 9, r["arm_b_hop"] if r["arm_b_hop"] is not None else 9),
            r["symbol"],
        )
    )

    procs_a = {p["id"] for p in arm_a["reached_processes"]}
    procs_b = {p["id"] for p in arm_b["reached_processes"]}
    proc_union = sorted(procs_a | procs_b, key=lambda pid: proc_names.get(pid, pid))
    hallmark_expansion = {
        "total_union": len(proc_union),
        "shared": [{"id": pid, "name": proc_names.get(pid, pid)} for pid in sorted(procs_a & procs_b, key=lambda pid: proc_names.get(pid, pid))],
        "only_a": [{"id": pid, "name": proc_names.get(pid, pid)} for pid in sorted(procs_a - procs_b, key=lambda pid: proc_names.get(pid, pid))],
        "only_b": [{"id": pid, "name": proc_names.get(pid, pid)} for pid in sorted(procs_b - procs_a, key=lambda pid: proc_names.get(pid, pid))],
    }

    # Union of directed edges from both cascades for Cytoscape/GraphML export and visual preview
    edge_map: dict[tuple[str, str], dict] = {}
    for arm_tag, res in (("arm_a", arm_a), ("arm_b", arm_b)):
        for edge in res["edges"]:
            k = (edge["from_id"], edge["to_id"])
            if k not in edge_map:
                edge_map[k] = {**edge, "arms": [arm_tag]}
            elif arm_tag not in edge_map[k]["arms"]:
                edge_map[k]["arms"].append(arm_tag)

    safety_audit = _build_combination_safety_audit(arm_a, arm_b, combined_genes, by_id)

    return {
        "depth": depth,
        "direct_only": direct_only,
        "arm_a": {
            "label": label_a,
            "mode": arm_a["mode"],
            "action": arm_a["action"],
            "compound": arm_a["compound"],
            "seeds": arm_a["seeds"],
            "summary": arm_a["summary"],
        },
        "arm_b": {
            "label": label_b,
            "mode": arm_b["mode"],
            "action": arm_b["action"],
            "compound": arm_b["compound"],
            "seeds": arm_b["seeds"],
            "summary": arm_b["summary"],
        },
        "disclaimer": "Dual-perturbation comparison overlays two curated SIGNOR 4.0 human causal cascades without modeling dose ratios, pharmacokinetics or synergistic kinetics.",
        "summary": {
            "union_genes": len(combined_genes),
            "shared_genes": counts["convergent"] + counts["opposing"] + counts["mixed_shared"],
            "convergent": counts["convergent"],
            "opposing": counts["opposing"],
            "mixed_shared": counts["mixed_shared"],
            "only_a": counts["only_a"],
            "only_b": counts["only_b"],
            "loops_a_intercepted_by_b": len(interceptions_a_by_b),
            "loops_b_intercepted_by_a": len(interceptions_b_by_a),
            "convergent_senescence_balance": sen_convergent,
        },
        "hallmark_expansion": hallmark_expansion,
        "loop_interceptions": {
            "a_intercepted_by_b": interceptions_a_by_b[:20],
            "b_intercepted_by_a": interceptions_b_by_a[:20],
        },
        "safety_audit": safety_audit,
        "edges": sorted(edge_map.values(), key=lambda e: (e["from"], e["to"])),
        "genes": combined_genes,
    }


def hallmark_crosstalk(payload: dict) -> dict:
    """Compute the 14x14 inter-hallmark causal/physical matrix, global feedback loops and causal-vs-senescence paradoxes."""
    profiles = payload["gene_profiles"]
    by_id = {p["id"]: p for p in profiles.values()}
    processes = payload["processes"]

    # 1. 14x14 directed SIGNOR causal flow + undirected BioGRID bridge counts
    cells: dict[tuple[str, str], dict] = {}
    for pa in processes:
        for pb in processes:
            cells[(pa["id"], pb["id"])] = {
                "from_process": pa["id"],
                "to_process": pb["id"],
                "activates": 0,
                "inhibits": 0,
                "mixed": 0,
                "unknown": 0,
                "causal_total": 0,
                "physical_bridges": 0,
            }

    for edge in payload["causal_interactions"]:
        pa = set(by_id[edge["from_id"]]["processes"])
        pb = set(by_id[edge["to_id"]]["processes"])
        if not pa or not pb:
            continue
        for src in pa:
            for dst in pb:
                if src != dst and (dst not in pa or src not in pb):
                    cell = cells[(src, dst)]
                    cell["causal_total"] += 1
                    cell[edge["polarity"]] += 1

    for bridge in payload["process_bridges"]:
        for src in bridge["processes"][0]:
            for dst in bridge["processes"][1]:
                if src != dst:
                    cells[(src, dst)]["physical_bridges"] += 1
                    cells[(dst, src)]["physical_bridges"] += 1

    matrix_cells = [
        cell for cell in cells.values()
        if cell["causal_total"] > 0 or cell["physical_bridges"] > 0
    ]
    matrix_cells.sort(key=lambda c: (-c["causal_total"], -c["physical_bridges"], c["from_process"], c["to_process"]))

    # 2. Global 2-node and 3-node signed causal feedback loops
    adj: dict[str, list[dict]] = defaultdict(list)
    for edge in payload["causal_interactions"]:
        adj[edge["from_id"]].append(edge)

    def _step_dict(e: dict) -> dict:
        return {
            "from": e["from"],
            "to": e["to"],
            "polarity": e["polarity"],
            "mechanisms": e["mechanisms"],
            "residues": e["residues"],
            "direct": e["direct"],
            "pmids": e["pmids"][:2],
        }

    feedback_loops = []
    seen2: set[tuple[str, str]] = set()
    seen3: set[tuple[str, str, str]] = set()

    for e1 in payload["causal_interactions"]:
        a, b = e1["from_id"], e1["to_id"]
        for e2 in adj.get(b, ()):
            c = e2["to_id"]
            if c == a:
                key2 = (min(a, b), max(a, b))
                if key2 not in seen2:
                    seen2.add(key2)
                    prod = _edge_sign(e1["polarity"]) * _edge_sign(e2["polarity"])
                    procs = sorted(set(by_id[a]["processes"]) | set(by_id[b]["processes"]))
                    pa, pb = set(by_id[a]["processes"]), set(by_id[b]["processes"])
                    cross_proc = bool(pa and pb and pa != pb)
                    feedback_loops.append({
                        "length": 2,
                        "loop_type": "negative" if prod < 0 else ("positive" if prod > 0 else "ambiguous"),
                        "nodes": [e1["from"], e1["to"], e2["to"]],
                        "cross_process": cross_proc,
                        "processes": procs,
                        "direct_all": e1["direct"] and e2["direct"],
                        "steps": [_step_dict(e1), _step_dict(e2)],
                    })
            elif c != b:
                for e3 in adj.get(c, ()):
                    if e3["to_id"] == a:
                        cyc = (a, b, c)
                        start = min(range(3), key=lambda i: cyc[i])
                        key3 = cyc[start:] + cyc[:start]
                        if key3 not in seen3:
                            seen3.add(key3)
                            prod = _edge_sign(e1["polarity"]) * _edge_sign(e2["polarity"]) * _edge_sign(e3["polarity"])
                            procs = sorted(set(by_id[a]["processes"]) | set(by_id[b]["processes"]) | set(by_id[c]["processes"]))
                            p_sets = [set(by_id[x]["processes"]) for x in (a, b, c) if by_id[x]["processes"]]
                            cross_proc = len(p_sets) >= 2 and len({frozenset(s) for s in p_sets}) > 1
                            feedback_loops.append({
                                "length": 3,
                                "loop_type": "negative" if prod < 0 else ("positive" if prod > 0 else "ambiguous"),
                                "nodes": [e1["from"], e1["to"], e2["to"], e3["to"]],
                                "cross_process": cross_proc,
                                "processes": procs,
                                "direct_all": e1["direct"] and e2["direct"] and e3["direct"],
                                "steps": [_step_dict(e1), _step_dict(e2), _step_dict(e3)],
                            })

    feedback_loops.sort(
        key=lambda r: (r["length"], not r["direct_all"], r["loop_type"] != "negative", not r["cross_process"], r["nodes"])
    )

    # 3. Causal-vs-Senescence Paradoxes
    causal_paradoxes = []
    for edge in payload["causal_interactions"]:
        ea, eb = edge["senescence_effects"]
        if ea not in ("Induces", "Inhibits") or eb not in ("Induces", "Inhibits"):
            continue
        if edge["polarity"] == "activates" and ea != eb:
            ptype = "activates_opposite"
        elif edge["polarity"] == "inhibits" and ea == eb:
            ptype = "inhibits_concordant"
        else:
            continue
        ca = by_id[edge["from_id"]]["cellage_cancer"]
        cb = by_id[edge["to_id"]]["cellage_cancer"]
        ctx = _context_match(ca, cb)
        causal_paradoxes.append({
            "paradox_type": ptype,
            "from": edge["from"],
            "to": edge["to"],
            "from_id": edge["from_id"],
            "to_id": edge["to_id"],
            "polarity": edge["polarity"],
            "effects": [ea, eb],
            "cancer_cells": [ca, cb],
            "context_match": ctx,
            "direct": edge["direct"],
            "mechanisms": edge["mechanisms"],
            "residues": edge["residues"],
            "pmids": edge["pmids"],
            "in_biogrid": edge["in_biogrid"],
        })
    causal_paradoxes.sort(
        key=lambda r: (
            r["context_match"] not in ("both_non_cancer", "both_cancer"),
            not r["direct"],
            -len(r["pmids"]),
            r["from"],
            r["to"],
        )
    )

    # 4. 14 Hallmarks x 12 Age-Related Disease Proxy Matrix & Multi-Disease Pleiotropic Hubs
    diseases = payload.get("age_diseases", [])
    disease_cells: dict[tuple[str, str], dict] = {}
    for proc in processes:
        for dis in diseases:
            disease_cells[(proc["id"], dis["id"])] = {
                "process_id": proc["id"],
                "disease_id": dis["id"],
                "total_genes": 0,
                "genetic_genes": 0,
                "clinical_genes": 0,
                "genes": [],
            }
    pleiotropic_disease_genes = []
    for entrez, prof in profiles.items():
        dis_list = prof.get("age_diseases") or []
        if not dis_list:
            continue
        if len(dis_list) >= 3:
            clin = prof.get("clinical") or {}
            pleiotropic_disease_genes.append({
                "id": prof["id"],
                "symbol": prof["symbol"],
                "entrez": entrez,
                "disease_count": len(dis_list),
                "genetic_disease_count": sum(1 for d in dis_list if d["g"] is not None),
                "clinical_disease_count": sum(1 for d in dis_list if d["c"] is not None),
                "diseases": dis_list,
                "cellage_effect": prof["cellage_effect"],
                "is_essential": clin.get("is_essential"),
                "max_clinical_stage": clin.get("max_clinical_stage"),
                "processes": prof["processes"],
            })
        for pid in prof["processes"]:
            for d in dis_list:
                cell = disease_cells.get((pid, d["id"]))
                if not cell:
                    continue
                cell["total_genes"] += 1
                if d["g"] is not None:
                    cell["genetic_genes"] += 1
                if d["c"] is not None:
                    cell["clinical_genes"] += 1
                cell["genes"].append(prof["symbol"])

    disease_matrix = []
    for cell in disease_cells.values():
        if cell["total_genes"] > 0:
            cell["genes"] = sorted(cell["genes"])[:20]
            disease_matrix.append(cell)
    disease_matrix.sort(key=lambda c: (-c["total_genes"], -c["clinical_genes"], c["process_id"], c["disease_id"]))
    pleiotropic_disease_genes.sort(
        key=lambda g: (-g["disease_count"], -g["clinical_disease_count"], -g["genetic_disease_count"], g["symbol"])
    )

    return {
        "sources": payload["sources"],
        "processes": processes,
        "age_diseases": diseases,
        "summary": {
            "non_empty_pairs": len(matrix_cells),
            "feedback_loops_total": len(feedback_loops),
            "feedback_loops_2node": sum(r["length"] == 2 for r in feedback_loops),
            "feedback_loops_3node": sum(r["length"] == 3 for r in feedback_loops),
            "negative_loops": sum(r["loop_type"] == "negative" for r in feedback_loops),
            "positive_loops": sum(r["loop_type"] == "positive" for r in feedback_loops),
            "cross_process_loops": sum(r["cross_process"] for r in feedback_loops),
            "causal_paradoxes_total": len(causal_paradoxes),
            "paradoxes_same_context": sum(r["context_match"] in ("both_non_cancer", "both_cancer") for r in causal_paradoxes),
            "paradoxes_both_non_cancer": sum(r["context_match"] == "both_non_cancer" for r in causal_paradoxes),
            "paradoxes_both_cancer": sum(r["context_match"] == "both_cancer" for r in causal_paradoxes),
            "paradoxes_mixed_context": sum(r["context_match"] == "mixed" for r in causal_paradoxes),
            "disease_proxy_genes": sum(1 for p in profiles.values() if p.get("age_disease_count", 0) > 0),
            "pleiotropic_disease_genes": len(pleiotropic_disease_genes),
        },
        "matrix": matrix_cells,
        "feedback_loops": feedback_loops,
        "causal_paradoxes": causal_paradoxes,
        "disease_matrix": disease_matrix,
        "pleiotropic_disease_genes": pleiotropic_disease_genes,
    }


def build_target_dossier(payload: dict, gene: str) -> dict:
    """Compile a zero-hallucination, source-verified translational target dossier (JSON + Markdown) for one HALO gene."""
    needle = gene.strip().casefold()
    if not needle:
        raise ValueError("Provide a gene symbol, entity ID or NCBI Gene ID.")
    hit = None
    for entrez, prof in payload["gene_profiles"].items():
        if needle in {prof["symbol"].casefold(), prof["id"].casefold(), entrez.casefold()}:
            hit = (entrez, prof)
            break
    if not hit:
        raise LookupError(f"No HALO atlas gene matches: {gene}")

    entrez, prof = hit
    sym = prof["symbol"]
    gid = prof["id"]
    proc_names = {p["id"]: p["name"] for p in payload["processes"]}
    clin = prof.get("clinical") or {}
    lm = prof.get("longevitymap")
    sig = prof.get("expression_signature")
    sm = prof.get("senmayo")
    age_dis = prof.get("age_diseases") or []

    causal_out = [e for e in payload["causal_interactions"] if e["from_id"] == gid]
    causal_in = [e for e in payload["causal_interactions"] if e["to_id"] == gid]
    chemicals = [c for c in payload["chemical_modulators"] if c["gene_id"] == gid]
    switchpoints = [
        rxn for rxn in payload["switchpoint_reactions"]
        if sym in (rxn["induces"] + rxn["inhibits"] + rxn["unclear"] + rxn["genage_only"])
    ]
    ct = hallmark_crosstalk(payload)
    loops = [lp for lp in ct["feedback_loops"] if sym in lp["nodes"]][:10]

    md: list[str] = [
        f"# HALO Translational Target Validation Dossier: {sym}",
        "",
        f"- **HALO ID:** `{gid}` | **NCBI Gene ID:** `{entrez}` | **Ensembl ID:** `{clin.get('ensembl_id') or 'n/a'}`",
        f"- **Evidence coverage:** `{prof['layer_count']}/10` independent SHA-256-verified source layers",
        f"- **Reactome aging processes ({len(prof['processes'])}):** {', '.join(proc_names.get(pid, pid) for pid in prof['processes']) or 'None in the 14 selected processes'}",
        "",
        "## 1. Aging and Cellular Senescence Biology",
        f"- **GenAge Human (build 21):** {prof['genage_basis'] or 'Not listed'}",
        f"- **CellAge perturbation (build 3):** {prof['cellage_effect'] or 'No record'}"
        + (f" (cancer cell context: {prof['cellage_cancer']})" if prof.get("cellage_cancer") else ""),
        "- **CellAge expression meta-signature:** "
        + (f"{sig['direction']} (p = {sig['p_value']:.2e})" if sig else "Not differentially expressed in CellSignatures"),
        "- **SenMayo in-vivo SASP signature (Saul et al., 2022, CC BY 4.0):** "
        + (f"{sm['state']} ({sm['classification']})" if sm else "Not in the 125-gene SenMayo panel"),
        f"- **Opposing-senescence Reactome switchpoint reactions:** {len(switchpoints)}"
        + (f" (e.g., {', '.join(r['name'] for r in switchpoints[:4])})" if switchpoints else ""),
        "",
        "## 2. Human Genetics and Age-Related Clinical Disease Proxies",
        "- **LongevityMap human longevity studies (build 3):** "
        + (
            f"{lm['significant']} significant of {lm['studies']} studies ({', '.join(lm['populations'][:4])}; PMIDs: {', '.join(lm['pmids'][:5])})"
            if lm else "No human longevity association study recorded"
        ),
        "- **NCBI ClinVar human clinical conditions:** "
        + (
            f"{clin.get('clinvar_count', 0)} conditions ({'; '.join(clin.get('clinvar_diseases', []))})"
            if clin.get("clinvar_count") else "No gene-condition record in ClinVar"
        ),
        f"- **Open Targets 26.09 age-related disease proxies (strictly genetic or clinical, {len(age_dis)} of 12):**",
    ]
    if age_dis:
        for d in age_dis:
            tags = [t for t in (f"genetics={d['g']:.2f}" if d["g"] is not None else "", f"clinical={d['c']:.2f}" if d["c"] is not None else "") if t]
            md.append(f"  - {d['name']} ({', '.join(tags)})")
    else:
        md.append("  - None across the 12 canonical age-related diseases (genetic/clinical filter)")

    loeuf = clin.get("gnomad_loeuf")
    loeuf_note = (
        f"{loeuf:.3f} ({'strongly LoF-constrained (<0.35)' if loeuf < 0.35 else 'moderately constrained' if loeuf < 0.6 else 'LoF-tolerant'})"
        if loeuf is not None else "Not assessed"
    )
    mods = [m for m, ok in (("Small molecule", clin.get("sm_tractable")), ("Antibody", clin.get("ab_tractable")), ("PROTAC", clin.get("protac_tractable"))) if ok]
    ess_txt = "Essential in human cells" if clin.get("is_essential") is True else ("Non-essential in human cells" if clin.get("is_essential") is False else "Not assessed")

    md.extend([
        "",
        "## 3. Druggability, Translational Safety and Wet-Lab Tool Readiness",
        f"- **Open Targets clinical stage:** {clin.get('max_clinical_stage') or 'No clinical-stage drug'} ({clin.get('clinical_drug_count', 0)} drugs)",
        "- **Clinical therapeutic-area scope (non-oncology vs oncology-only):** "
        + (
            f"{clin['indication_scope'].replace('_', ' ')} ({clin.get('non_oncology_drug_count', 0)} non-oncology vs {clin.get('oncology_only_drug_count', 0)} oncology-only drugs)"
            + (f"; non-oncology areas: {', '.join(clin.get('non_oncology_areas', []))}" if clin.get("non_oncology_areas") else "")
            if clin.get("indication_scope") else "No clinical trial precedence"
        ),
        "- **Top clinical drugs:** "
        + (", ".join(f"{d['name']} ({d['stage']})" for d in clin.get("top_drugs", [])) or "None"),
        "- **Clinical drug MoA direction (Open Targets 26.09 / ChEMBL):** "
        + (
            (
                f"{prof['drug_moa']['direction'].replace('_', ' ')} "
                f"({prof['drug_moa']['inhibitor_count']} inhibitors/antagonists, {prof['drug_moa']['agonist_count']} agonists/activators)"
                + (f"; plasma direction alignment: {prof['drug_moa']['plasma_alignment'].replace('_', ' ')}" if prof["drug_moa"].get("plasma_alignment") else "")
                + (f"; human SMR alignment: {prof['drug_moa']['smr_alignment'].replace('_', ' ')}" if prof["drug_moa"].get("smr_alignment") else "")
            )
            if prof.get("drug_moa") else "No clinical drug mechanism of action recorded"
        ),
        f"- **Modality tractability:** {', '.join(mods) or 'None flagged'}",
        f"- **DepMap CRISPR essentiality:** {ess_txt}",
        f"- **gnomAD evolutionary constraint (LOEUF):** {loeuf_note}",
        f"- **Human cancer-driver flag (Open Targets / IntOGen):** {'YES (review oncology risk)' if clin.get('is_cancer_driver') else 'No'}",
        f"- **Curated safety liabilities ({clin.get('safety_liability_count', 0)}):** {', '.join(clin.get('safety_events', [])) or 'None recorded'}",
        f"- **Subcellular accessibility:** secreted={'YES' if clin.get('is_secreted') else 'NO'}, membrane={'YES' if clin.get('is_membrane') else 'NO'}"
        + (f" ({', '.join(clin.get('subcellular_locations', []))})" if clin.get("subcellular_locations") else ""),
        "- **3D structural druggability (UniProtKB + AlphaFold DB v6, CC BY 4.0):** "
        + (
            (
                f"{prof['structure']['structural_class'].replace('_', ' ')} ({prof['structure']['protein_class'].replace('_', ' ')}, "
                f"{prof['structure']['protein_length']} aa, UniProt {prof['structure']['uniprot_id']})"
                + (
                    f"; AlphaFold v{prof['structure']['alphafold_version']} mean pLDDT={prof['structure']['mean_plddt']:.1f}, "
                    f"disordered={prof['structure']['disordered_pct'] * 100:.1f}%"
                    if prof["structure"]["mean_plddt"] is not None and prof["structure"]["disordered_pct"] is not None
                    else ""
                )
                + f"; experimental PDB structures: {prof['structure']['pdb_count']}"
            )
            if prof.get("structure") else "Not mapped in UniProtKB / AlphaFold DB v6"
        ),
        "- **Dietary restriction orthologs (HAGR GenDR 4, non-human models, CC BY 3.0):** "
        + (
            f"{prof['gendr']['record_count']} manipulation records across {prof['gendr']['species_count']} species "
            f"({', '.join(prof['gendr']['model_genes'][:4])})"
            if prof.get("gendr") else "Not listed in HAGR GenDR 4"
        ),
        "- **Human organ expression window (GTEx via Open Targets 26.09):** "
        + (
            f"{prof['tissue_expression']['breadth'].replace('_', ' ')} ({prof['tissue_expression']['expressed_organs']}/10 aging organs >= 1 TPM)"
            + (f"; top organ: {prof['tissue_expression']['top_organ']} ({prof['tissue_expression']['top_organ_tpm']} TPM)" if prof["tissue_expression"]["top_organ"] else "")
            + (f"; enriched in: {', '.join(prof['tissue_expression']['enriched_organs'])}" if prof["tissue_expression"]["enriched_organs"] else "")
            if prof.get("tissue_expression") else "Not available in GTEx"
        ),
        "- **Human single-cell cell-type specificity (HPA 26.0, 155 cell types, CC BY 4.0):** "
        + (
            (
                f"{prof['single_cell']['breadth'].replace('_', ' ')} (Tau={prof['single_cell']['tau']:.3f}, "
                f"detected in {prof['single_cell']['detected_cell_types']}/{prof['single_cell']['total_cell_types']} cell types; "
                f"dominant lineage: {prof['single_cell']['dominant_lineage'].replace('_', ' ')})"
                + (f"; top cell: {prof['single_cell']['top_cell_type']} ({prof['single_cell']['top_ncpm']:.1f} nCPM)" if prof["single_cell"]["top_cell_type"] else "")
                + f"; cardiomyocytes={prof['single_cell']['cells']['cardiomyocytes']:.1f}, brain neurons={prof['single_cell']['cells']['brain_neurons']:.1f} nCPM"
            )
            if prof.get("single_cell") else "Not mapped in HPA 26.0 single-cell atlas"
        ),
        "- **Human chronological aging mRNA (Peters 2015 N=14,983 blood/brain + Yamamoto 2022 GTEx V8 27 tissues, CC BY 4.0):** "
        + (
            (
                "; ".join(
                    part for part in (
                        (
                            f"whole blood {prof['aging_transcriptomics']['blood_direction'].replace('_', ' ')} "
                            f"(Z={prof['aging_transcriptomics']['blood_meta_z']:+.2f})"
                        )
                        if prof["aging_transcriptomics"]["blood_direction"] else "",
                        f"brain: {', '.join(prof['aging_transcriptomics']['brain_regions'])}"
                        if prof["aging_transcriptomics"]["brain_regions"] else "",
                        (
                            f"GTEx V8 age variance in {prof['aging_transcriptomics']['gtex_age_tissue_count']} tissues "
                            f"(max R2={prof['aging_transcriptomics']['gtex_max_age_r2']:.3f} in {prof['aging_transcriptomics']['gtex_top_tissues'][0]['tissue']})"
                        )
                        if prof["aging_transcriptomics"]["gtex_age_tissue_count"] > 0 and prof["aging_transcriptomics"]["gtex_top_tissues"] else "",
                        f"age-heteroscedastic ({', '.join(prof['aging_transcriptomics']['het_tissues'][:3])})"
                        if prof["aging_transcriptomics"]["age_heteroscedasticity"] else "",
                        f"mRNA vs plasma protein: {prof['aging_transcriptomics']['plasma_mrna_concordance'].replace('_', ' ')}"
                        if prof["aging_transcriptomics"].get("plasma_mrna_concordance") else "",
                    )
                    if part
                )
            )
            if prof.get("aging_transcriptomics") else "No significant human aging mRNA signal in Peters 2015 or Yamamoto 2022"
        ),
        "- **Human DNA methylation aging & mortality CpGs (Bernabeu 2023 N=18,413 + Horvath 2013, CC BY):** "
        + (
            "; ".join(
                part for part in (
                    f"all-cause mortality EWAS: {prof['epigenetic_methylation']['mortality_cpgs']} CpGs (top {prof['epigenetic_methylation']['top_mortality_cpg']})"
                    if prof["epigenetic_methylation"]["mortality_cpgs"] > 0 else "",
                    f"Horvath 2013 pan-tissue clock: {', '.join(h['cpg'] for h in prof['epigenetic_methylation']['horvath_cpgs'])}"
                    if prof["epigenetic_methylation"]["horvath_cpgs"] else "",
                    f"Bernabeu cAge clock: {prof['epigenetic_methylation']['cage_clock_count']} CpGs"
                    if prof["epigenetic_methylation"]["cage_clock_count"] > 0 else "",
                    f"linear age EWAS: {prof['epigenetic_methylation']['linear_age_cpgs']} CpGs ({prof['epigenetic_methylation']['linear_direction']}, top {prof['epigenetic_methylation']['top_linear_cpg']})"
                    if prof["epigenetic_methylation"]["linear_age_cpgs"] > 0 else "",
                    f"non-linear CpG^2 age EWAS: {prof['epigenetic_methylation']['nonlinear_age_cpgs']} CpGs (top {prof['epigenetic_methylation']['top_nonlinear_cpg']})"
                    if prof["epigenetic_methylation"]["nonlinear_age_cpgs"] > 0 else "",
                )
                if part
            )
            if prof.get("epigenetic_methylation") else "No epigenome-wide significant CpG recorded in Bernabeu 2023 or Horvath 2013"
        ),
        "- **Human plasma aging biomarker (Oh 2023 Nature + UKB ProtAge 2024, CC BY 4.0):** "
        + (
            (
                f"{prof['plasma_biomarker']['direction'].replace('_', ' ')} with human age in blood plasma"
                + (f" (beta={prof['plasma_biomarker']['age_beta']:+.4f}, q={prof['plasma_biomarker']['age_qval']:.2e})" if prof["plasma_biomarker"]["age_qval"] is not None else "")
                + (f"; organ plasma clock: {prof['plasma_biomarker']['organ_clock']}" if prof["plasma_biomarker"]["organ_clock"] else "")
                + ("; UKB ProtAge20 core mortality biomarker" if prof["plasma_biomarker"]["protage20"] else ("; UKB ProtAge clock protein" if prof["plasma_biomarker"]["protage"] else ""))
            )
            if prof.get("plasma_biomarker") else "Not quantified in Oh 2023 / UKB ProtAge human plasma panels"
        ),
        "- **UK Biobank Pharma Proteomics (Sun 2023 Nature, N=54,219, CC BY 4.0):** "
        + (
            "; ".join(
                part for part in (
                    f"N=54,219 plasma age slope: beta={prof['ukb_pqtl']['age_beta']:+.4f} (-log10P={prof['ukb_pqtl']['age_log10p']:.1f})"
                    if prof["ukb_pqtl"]["age_beta"] is not None and prof["ukb_pqtl"]["age_log10p"] is not None else "",
                    f"primary cis-pQTL MR instrument: {prof['ukb_pqtl']['cis_pqtl_rsid'] or 'variant'} (beta={prof['ukb_pqtl']['cis_pqtl_beta']:+.4f}, -log10P={prof['ukb_pqtl']['cis_pqtl_log10p']:.1f}, cis h2={prof['ukb_pqtl']['cis_h2']:.3f})"
                    if prof["ukb_pqtl"]["has_cis_pqtl"] and prof["ukb_pqtl"]["cis_pqtl_beta"] is not None and prof["ukb_pqtl"]["cis_h2"] is not None else (
                        f"primary cis-pQTL MR instrument: {prof['ukb_pqtl']['cis_pqtl_rsid'] or 'variant'} (-log10P={prof['ukb_pqtl']['cis_pqtl_log10p']:.1f})"
                        if prof["ukb_pqtl"]["has_cis_pqtl"] else ""
                    ),
                    f"GTEx tissue eQTL colocalization: {prof['ukb_pqtl']['gtex_coloc_count']} tissues (max PP.H4={prof['ukb_pqtl']['gtex_coloc_max_pph4']:.3f}, {prof['ukb_pqtl']['gtex_coloc_concordant'] or 'colocalized'})"
                    if prof["ukb_pqtl"]["gtex_coloc_count"] > 0 and prof["ukb_pqtl"]["gtex_coloc_max_pph4"] is not None else "",
                    f"human Age*Sex dimorphic plasma aging (beta={prof['ukb_pqtl']['age_sex_beta']:+.4f}, -log10P={prof['ukb_pqtl']['age_sex_log10p']:.1f})"
                    if prof["ukb_pqtl"]["sex_dimorphic"] and prof["ukb_pqtl"]["age_sex_beta"] is not None and prof["ukb_pqtl"]["age_sex_log10p"] is not None else "",
                )
                if part
            ) or f"Assayed in UKB-PPP ({prof['ukb_pqtl']['ukb_protein_id']})"
            if prof.get("ukb_pqtl") else "Not assayed on UKB-PPP Olink Explore 3072 panel"
        ),
        "- **Empirical human CRISPRi Perturb-seq knockdown (Replogle 2022 Cell, CC BY 4.0):** "
        + (
            (
                f"assayed in {'/'.join(prof['perturbseq']['cell_lines'])} (primary {prof['perturbseq']['primary_cell_line']}, {prof['perturbseq']['cells_filtered']} cells"
                + (f", on-target fold={prof['perturbseq']['on_target_fold_expr']:.2f}" if prof["perturbseq"]["on_target_fold_expr"] is not None else "")
                + f", {prof['perturbseq']['de_gene_count']} genome-wide DE genes, {prof['perturbseq']['aging_genes_shifted']} HALO aging genes shifted |Z| >= 0.5); "
                + f"SenMayo SASP knockdown shift: {prof['perturbseq']['senmayo_down']} down vs {prof['perturbseq']['senmayo_up']} up; "
                + f"CellAge induces-senescence shift: {prof['perturbseq']['cellage_induces_down']} down vs {prof['perturbseq']['cellage_induces_up']} up"
                + (
                    f"; SIGNOR 1-hop empirical concordance: {prof['perturbseq']['signor_concordant']}/{prof['perturbseq']['signor_tested']}"
                    if prof["perturbseq"]["signor_tested"] > 0 else ""
                )
            )
            if prof.get("perturbseq") else "Not perturbed in Replogle 2022 RPE1/K562 CRISPRi Perturb-seq screens"
        ),
        "- **Human aging clinical trials (ClinicalTrials.gov v2, Public Domain):** "
        + (
            (
                f"{prof['clinical_trials']['total_trials']} interventional trials "
                f"({prof['clinical_trials']['aging_specific_trials']} direct aging/frailty/older-adult, "
                f"{prof['clinical_trials']['active_trials']} active, {prof['clinical_trials']['completed_trials']} completed, "
                f"{prof['clinical_trials']['stopped_trials']} stopped"
                + (f", {prof['clinical_trials']['safety_stopped']} safety-stopped" if prof["clinical_trials"]["safety_stopped"] else "")
                + (f", {prof['clinical_trials']['efficacy_stopped']} efficacy-stopped" if prof["clinical_trials"]["efficacy_stopped"] else "")
                + "); drugs: "
                + ", ".join(prof["clinical_trials"]["matched_drugs"][:5])
                + (
                    "; stop notes: "
                    + "; ".join(f"{w['nct']} [{w['category']}]: {w['reason']}" for w in prof["clinical_trials"]["why_stopped_samples"][:2])
                    if prof["clinical_trials"]["why_stopped_samples"] else ""
                )
            )
            if prof.get("clinical_trials") else "No matched interventional aging/age-disease trials on ClinicalTrials.gov"
        ),
        "- **Human causal aging genetics (Timmers 2020 SMR, McCartney 2021 clocks, Morseburg 2025 UKB; CC BY 4.0):** "
        + (
            (
                f"tier={prof['causal_genetics']['tier']}"
                + (
                    f"; SMR-HEIDI {prof['causal_genetics']['smr_mode']} Z={prof['causal_genetics']['smr_z']:+.2f} "
                    f"(FDR={prof['causal_genetics']['smr_fdr']:.4f}, {prof['causal_genetics']['smr_direction'].replace('_', ' ')}"
                    + (f", age-shift={prof['causal_genetics']['age_shift_role'].replace('_', ' ')}" if prof["causal_genetics"]["age_shift_role"] else "")
                    + ")"
                    if prof["causal_genetics"]["smr_direction"] else ""
                )
                + (
                    f"; epigenetic clock GWAS/mQTL: {', '.join(prof['causal_genetics']['epigenetic_clocks'])}"
                    if prof["causal_genetics"]["epigenetic_clocks"] else ""
                )
                + (
                    f"; UKB proteomic-age G2G rank {prof['causal_genetics']['proteomic_g2g_rank']} (score {prof['causal_genetics']['proteomic_g2g_score']:.2f})"
                    if prof["causal_genetics"]["proteomic_g2g_score"] is not None else ""
                )
                + (
                    f"; exploratory UKB ExWAS {prof['causal_genetics']['exwas_mask']} beta={prof['causal_genetics']['exwas_beta']:+.2f} (nominal p={prof['causal_genetics']['exwas_p']:.2e})"
                    if prof["causal_genetics"]["exwas_p"] is not None else ""
                )
            )
            if prof.get("causal_genetics") else "No signal in Timmers 2020 / McCartney 2021 / Morseburg 2025 human aging genetics"
        ),
        f"- **Mouse ortholog max sequence identity:** {str(clin['mouse_ortholog_pct']) + '%' if clin.get('mouse_ortholog_pct') is not None else 'n/a'}",
        "- **Mammalian mouse knockout model (IMPC/MGI via Open Targets 26.09, strictly non-human):** "
        + (
            (
                f"{prof['mouse_ko']['phenotype_count']} phenotypes across {prof['mouse_ko']['model_count']} models; "
                + ("DEVELOPMENTALLY LETHAL (consider inducible/conditional Cre or chemical probe)" if prof["mouse_ko"]["developmental_lethal"] else "viable adult knockout")
                + (f"; EXTENDED LIFESPAN ({', '.join(prof['mouse_ko']['aging_lifespan_phenotypes'])})" if prof["mouse_ko"]["lifespan_extended"] else (
                    f"; premature aging/short life ({', '.join(prof['mouse_ko']['aging_lifespan_phenotypes'][:3])})" if prof["mouse_ko"]["premature_aging_or_short_life"] else ""
                ))
                + (f"; exemplars: {', '.join(prof['mouse_ko']['top_phenotypes'][:4])}" if prof["mouse_ko"]["top_phenotypes"] else "")
            )
            if prof.get("mouse_ko") else "No IMPC/MGI mouse knockout phenotype recorded"
        ),
        f"- **High-quality selective wet-lab chemical probes ({len(clin.get('hq_probes', []))}):** "
        + (", ".join(clin.get("hq_probes", [])) or "None listed in Chemical Probes Portal / Open Targets"),
        f"- **SIGNOR chemical modulators ({len(chemicals)}):** "
        + (
            "; ".join(
                f"{c['compound']} ({c['polarity']}"
                + (f"; DrugAge {c['drugage']['significant_increases']}/{c['drugage']['assays']} sig+" if c.get("drugage") else "")
                + ")"
                for c in chemicals[:6]
            )
            or "None in SIGNOR 4.0"
        ),
        "",
        "## 4. Directed SIGNOR 4.0 Causal Signaling and Feedback Loops",
        f"- **BioGRID multi-validated physical partners:** {prof['biogrid_partners']}",
        f"- **SIGNOR directed causal degree:** {len(causal_in)} upstream regulators, {len(causal_out)} downstream aging targets",
    ])
    if causal_in:
        md.append("- **Top upstream regulators:** " + "; ".join(
            f"{e['from']} {e['polarity']} {sym}" + (f" ({e['mechanisms'][0]})" if e["mechanisms"] else "")
            for e in causal_in[:8]
        ))
    if causal_out:
        md.append("- **Top downstream aging targets:** " + "; ".join(
            f"{sym} {e['polarity']} {e['to']}" + (f" ({e['mechanisms'][0]})" if e["mechanisms"] else "")
            for e in causal_out[:8]
        ))
    if loops:
        md.append(f"- **Signed feedback loops involving {sym} ({len(loops)} shown):**")
        for lp in loops[:6]:
            md.append(f"  - [{lp['loop_type']}] {' -> '.join(lp['nodes'])}")
    else:
        md.append(f"- **Signed feedback loops involving {sym}:** None (2-to-3-node cycles in SIGNOR 4.0)")

    st_res = stress_test_target(payload, sym, action="inhibit")
    bp = st_res["blueprint"]
    risk_checks = [c for c in st_res["checks"] if c["status"] in ("fail", "caution")]
    repurp_txt = ", ".join(f"{d['compound']} ({d['max_stage']})" for d in bp["recommended_repurposing_drugs"]) or "None"
    probes_txt = ", ".join(bp["wet_lab_chemical_probes"]) or "None"
    tox_txt = ", ".join(f"{t['label']} ({t['ncpm']:.1f} nCPM)" for t in bp["toxicity_monitor_cells"]) or "None >= 15 nCPM"
    pd_bio = bp["human_pd_biomarkers"]
    down_pd = ", ".join(f"{p['symbol']} ({p['predicted_state']})" for p in pd_bio["downstream_counter_aging_plasma"]) or "None"
    direct_pl_txt = (
        f"{pd_bio['direct_plasma']['direction'].replace('_', ' ')}"
        + (f", {pd_bio['direct_plasma']['organ_clock']} clock" if pd_bio["direct_plasma"]["organ_clock"] else "")
        + (", UKB ProtAge" if pd_bio["direct_plasma"]["protage"] else "")
        if pd_bio["direct_plasma"] else "Not in panel"
    )

    md.extend([
        "",
        "## 5. Sources and Research-Use Notice",
        "Generated deterministically from HALO pinned releases: GenAge 21 (CC BY 3.0), CellAge 3 & CellSignatures (CC BY 3.0), SenMayo 2022 (CC BY 4.0), LongevityMap 3 (CC BY 3.0), DrugAge 5 (CC BY 3.0), BioGRID 4.4.244 (MIT), Reactome 98 (CC0), SIGNOR 4.0 (CC BY 4.0), Open Targets Platform 26.09 (CC0 1.0) and NCBI ClinVar (Public Domain). Research catalogue only; not for clinical decision-making.",
        "",
        "## 6. Target Risk Check & Experimental Blueprint",
        f"- **Default perturbation audited:** Inhibit {sym}",
        f"- **Overall verdict:** `{st_res['verdict']}` ({st_res['counts']['pass']} pass, {st_res['counts']['caution']} caution, {st_res['counts']['fail']} fail, {st_res['counts']['unknown']} unmeasured)",
        f"- **Summary:** {st_res['summary']}",
    ])
    if risk_checks:
        md.append(f"- **Flagged risk checks ({len(risk_checks)}):**")
        for chk in risk_checks:
            md.append(f"  - [{chk['status'].upper()}] {chk['label']}: {chk['headline']}")
    else:
        md.append("- **Flagged risk checks:** None")
    md.extend([
        f"- **Non-oncology repurposing candidates:** {repurp_txt}",
        f"- **Selective wet-lab chemical probes:** {probes_txt}",
        f"- **Critical single-cell toxicity monitoring (>= 15 nCPM, HPA 26.0):** {tox_txt}",
        f"- **Human PD biomarkers:** direct plasma ({direct_pl_txt}); DNAm mortality CpGs={pd_bio['direct_dnam_mortality_cpgs']}, Horvath={pd_bio['direct_dnam_clocks']['horvath_cpgs']}, cAge={pd_bio['direct_dnam_clocks']['cage_clock_count']}; downstream counter-aging plasma: {down_pd}",
    ])
    if bp["compartment_warning"]:
        md.append(f"- **Compartment warning:** {bp['compartment_warning']}")
    md.extend([
        f"- **Preclinical mouse strategy (non-human IMPC/MGI):** {bp['preclinical_mouse_strategy']}",
        f"- **SIGNOR negative rebound loops:** {bp['rebound_loop_count']}",
        "",
    ])

    return {
        "gene": sym,
        "id": gid,
        "entrez": entrez,
        "profile": prof,
        "causal_in_count": len(causal_in),
        "causal_out_count": len(causal_out),
        "chemical_modulators": chemicals[:10],
        "feedback_loops": loops,
        "switchpoint_reactions": [{"id": r["id"], "name": r["name"]} for r in switchpoints[:10]],
        "stress_test": st_res,
        "markdown": "\n".join(md),
    }


def screen_compounds(
    payload: dict,
    *,
    anchor_compound: str = "",
    exclude_shared_target: bool = True,
    drugage_only: bool = False,
    hallmark: str = "",
    q: str = "",
    sort: str = "hallmarks",
    depth: int = 2,
    limit: int = 50,
) -> dict:
    """Systematically screen all curated SIGNOR chemical modulators by hallmark reach, SASP suppression and orthogonal partner loop interception."""
    depth = max(1, min(2, depth))
    profiles = payload["gene_profiles"]
    by_id = {p["id"]: (entrez, p) for entrez, p in profiles.items()}

    adj: dict[str, list[dict]] = defaultdict(list)
    for edge in payload["causal_interactions"]:
        adj[edge["from_id"]].append(edge)

    by_compound: dict[str, list[dict]] = defaultdict(list)
    for m in payload["chemical_modulators"]:
        by_compound[m["compound"]].append(m)

    def _fast_profile(mods: list[dict]) -> dict:
        seeds = []
        seed_ids = set()
        state_map: dict[str, str] = {}
        for m in mods:
            s = _edge_sign(m["polarity"])
            st = _state_label({s})
            seeds.append((m["gene_id"], m["gene"], s, m["polarity"]))
            seed_ids.add(m["gene_id"])
            state_map[m["gene_id"]] = st

        reached_signs: dict[str, set[int]] = defaultdict(set)
        hop1_ids: set[str] = set()
        for sid, _, init_sign, _ in seeds:
            for e in adj.get(sid, ()):
                if e["to_id"] in seed_ids:
                    continue
                hop1_ids.add(e["to_id"])
                reached_signs[e["to_id"]].add(init_sign * _edge_sign(e["polarity"]))

        if depth >= 2:
            for nid in hop1_ids:
                nsigns = reached_signs[nid]
                for e in adj.get(nid, ()):
                    if e["to_id"] in seed_ids or e["to_id"] in hop1_ids:
                        continue
                    es = _edge_sign(e["polarity"])
                    for ns in nsigns:
                        reached_signs[e["to_id"]].add(ns * es)

        procs: set[str] = set()
        inc = dec = conf = anti_sen = pro_sen = sm_down = sm_up = 0
        for nid, signs in reached_signs.items():
            st = _state_label(signs)
            state_map[nid] = st
            if st == "increased":
                inc += 1
            elif st == "decreased":
                dec += 1
            else:
                conf += 1
            hit = by_id.get(nid)
            if not hit:
                continue
            _, prof = hit
            procs.update(prof["processes"])
            eff = prof["cellage_effect"]
            if st == "increased":
                if eff == "Inhibits":
                    anti_sen += 1
                elif eff == "Induces":
                    pro_sen += 1
                if prof.get("senmayo"):
                    sm_up += 1
            elif st == "decreased":
                if eff == "Induces":
                    anti_sen += 1
                elif eff == "Inhibits":
                    pro_sen += 1
                if prof.get("senmayo"):
                    sm_down += 1

        # 2-node and 3-node feedback loops returning to seed_ids
        loops: list[tuple[str, ...]] = []
        seen_l: set[tuple[str, ...]] = set()
        for sid, _, _, _ in seeds:
            for e1 in adj.get(sid, ()):
                mid = e1["to_id"]
                if mid == sid:
                    continue
                for e2 in adj.get(mid, ()):
                    if e2["to_id"] == sid:
                        k = (sid, mid)
                        if k not in seen_l:
                            seen_l.add(k)
                            loops.append((e1["from"], e1["to"]))
                    elif e2["to_id"] != mid:
                        for e3 in adj.get(e2["to_id"], ()):
                            if e3["to_id"] == sid:
                                k3 = (sid, mid, e2["to_id"])
                                if k3 not in seen_l:
                                    seen_l.add(k3)
                                    loops.append((e1["from"], e1["to"], e2["to"]))

        return {
            "compound": mods[0]["compound"],
            "db": mods[0]["db"],
            "compound_id": mods[0]["compound_id"],
            "drugage": mods[0]["drugage"],
            "targets": [{"symbol": m["gene"], "id": m["gene_id"], "polarity": m["polarity"]} for m in mods],
            "seed_ids": seed_ids,
            "state_map": state_map,
            "processes": procs,
            "reached_genes": len(reached_signs),
            "hallmarks_reached": len(procs),
            "increased": inc,
            "decreased": dec,
            "conflicting": conf,
            "feedback_loops": len(loops),
            "loop_tuples": loops,
            "senescence_anti": anti_sen,
            "senescence_pro": pro_sen,
            "senmayo_down": sm_down,
            "senmayo_up": sm_up,
        }

    all_profiles = {name: _fast_profile(mods) for name, mods in by_compound.items()}

    anchor_prof = None
    if anchor_compound.strip():
        needle = anchor_compound.strip().casefold()
        for p in all_profiles.values():
            if p["compound"].casefold() == needle or (p["drugage"] and p["drugage"]["name"].casefold() == needle):
                anchor_prof = p
                break
        if not anchor_prof:
            raise LookupError(f"No curated SIGNOR compound matches anchor: {anchor_compound}")

    anchor_sym_state = (
        {by_id[nid][1]["symbol"]: st for nid, st in anchor_prof["state_map"].items() if nid in by_id}
        if anchor_prof else {}
    )
    anchor_seed_syms = {t["symbol"] for t in anchor_prof["targets"]} if anchor_prof else set()

    term = q.strip().casefold()
    rows = []
    for prof in all_profiles.values():
        if anchor_prof and prof["compound"] == anchor_prof["compound"]:
            continue
        if anchor_prof and exclude_shared_target and (prof["seed_ids"] & anchor_prof["seed_ids"]):
            continue
        if drugage_only and not prof["drugage"]:
            continue
        if hallmark and hallmark not in prof["processes"]:
            continue
        if term and not any(
            term in str(v).casefold()
            for v in (
                prof["compound"],
                prof["drugage"]["name"] if prof["drugage"] else "",
                *(t["symbol"] for t in prof["targets"]),
            )
        ):
            continue

        row = {
            "compound": prof["compound"],
            "db": prof["db"],
            "compound_id": prof["compound_id"],
            "drugage": prof["drugage"],
            "targets": prof["targets"],
            "reached_genes": prof["reached_genes"],
            "hallmarks_reached": prof["hallmarks_reached"],
            "increased": prof["increased"],
            "decreased": prof["decreased"],
            "conflicting": prof["conflicting"],
            "feedback_loops": prof["feedback_loops"],
            "senescence_anti": prof["senescence_anti"],
            "senescence_pro": prof["senescence_pro"],
            "senmayo_down": prof["senmayo_down"],
            "senmayo_up": prof["senmayo_up"],
            "processes": sorted(prof["processes"]),
        }

        if anchor_prof:
            cand_sym_state = {by_id[nid][1]["symbol"]: st for nid, st in prof["state_map"].items() if nid in by_id}
            opp_loops = 0
            tot_loops = 0
            for lp in anchor_prof["loop_tuples"]:
                non_seed = [s for s in lp if s not in anchor_seed_syms]
                hit_any = False
                hit_opp = False
                for sym in non_seed:
                    pst = cand_sym_state.get(sym)
                    if not pst:
                        continue
                    hit_any = True
                    ast = anchor_sym_state.get(sym)
                    if {ast, pst} == {"increased", "decreased"}:
                        hit_opp = True
                if hit_any:
                    tot_loops += 1
                if hit_opp:
                    opp_loops += 1
            shared_nids = set(anchor_prof["state_map"]) & set(prof["state_map"])
            conv = sum(
                1 for nid in shared_nids
                if anchor_prof["state_map"][nid] == prof["state_map"][nid]
                and anchor_prof["state_map"][nid] in ("increased", "decreased")
            )
            opp = sum(
                1 for nid in shared_nids
                if {anchor_prof["state_map"][nid], prof["state_map"][nid]} == {"increased", "decreased"}
            )
            unique_b = len(set(prof["state_map"]) - set(anchor_prof["state_map"]))
            hallmarks_added = len(prof["processes"] - anchor_prof["processes"])
            row["partner_metrics"] = {
                "opposing_loop_hits": opp_loops,
                "total_loop_hits": tot_loops,
                "convergent_genes": conv,
                "opposing_genes": opp,
                "unique_added_genes": unique_b,
                "hallmarks_added": hallmarks_added,
                "shared_direct_target": bool(prof["seed_ids"] & anchor_prof["seed_ids"]),
            }
        rows.append(row)

    if anchor_prof:
        if sort == "breadth":
            rows.sort(key=lambda r: (-r["partner_metrics"]["unique_added_genes"], -r["partner_metrics"]["hallmarks_added"], -r["partner_metrics"]["opposing_loop_hits"], r["compound"]))
        elif sort == "convergent":
            rows.sort(key=lambda r: (-r["partner_metrics"]["convergent_genes"], -r["partner_metrics"]["opposing_loop_hits"], r["compound"]))
        else:  # loops (default for partner mode)
            rows.sort(key=lambda r: (-r["partner_metrics"]["opposing_loop_hits"], -r["partner_metrics"]["total_loop_hits"], -r["partner_metrics"]["convergent_genes"], -r["partner_metrics"]["unique_added_genes"], r["compound"]))
    else:
        if sort == "senmayo":
            rows.sort(key=lambda r: (-r["senmayo_down"], r["senmayo_up"], -r["hallmarks_reached"], r["compound"]))
        elif sort == "anti_senescence":
            rows.sort(key=lambda r: (-(r["senescence_anti"] - r["senescence_pro"]), -r["senescence_anti"], r["compound"]))
        elif sort == "genes":
            rows.sort(key=lambda r: (-r["reached_genes"], -r["hallmarks_reached"], r["compound"]))
        elif sort == "low_loops":
            rows.sort(key=lambda r: (r["feedback_loops"], -r["hallmarks_reached"], -r["reached_genes"], r["compound"]))
        else:  # hallmarks
            rows.sort(key=lambda r: (-r["hallmarks_reached"], -r["reached_genes"], r["compound"]))

    return {
        "depth": depth,
        "total_compounds": len(all_profiles),
        "matched": len(rows),
        "anchor": (
            {
                "compound": anchor_prof["compound"],
                "drugage": anchor_prof["drugage"],
                "targets": anchor_prof["targets"],
                "reached_genes": anchor_prof["reached_genes"],
                "hallmarks_reached": anchor_prof["hallmarks_reached"],
                "feedback_loops": anchor_prof["feedback_loops"],
            }
            if anchor_prof else None
        ),
        "rows": rows[:limit],
    }


def enrich_bidirectional_signature(
    entities: dict,
    relations: list[dict],
    up_terms: list[str],
    down_terms: list[str],
) -> dict:
    """Analyze a dual-arm (Up-regulated + Down-regulated) human aging signature.

    Runs exact one-sided Fisher + BH-FDR enrichment on each directional arm and
    scores all curated SIGNOR 4.0 compounds and upstream regulators for true
    mechanistic bidirectional signature reversal across 1-to-2 signed causal hops.
    """
    def _clean(raw_list: list[str]) -> list[str]:
        out: list[str] = []
        seen: set[str] = set()
        for raw in raw_list:
            for token in re.split(r"[\s,;\t]+", raw.strip()):
                tok = token.strip()
                if tok and tok.casefold() not in seen:
                    seen.add(tok.casefold())
                    out.append(tok)
        return out

    up_clean = _clean(up_terms)
    down_clean = _clean(down_terms)

    up_ent: dict[str, dict] = {}
    down_ent: dict[str, dict] = {}
    up_unmatched: list[str] = []
    down_unmatched: list[str] = []

    for tok in up_clean:
        g = resolve_gene_entity(entities, tok)
        if g:
            up_ent[g["id"]] = g
        else:
            up_unmatched.append(tok)
    for tok in down_clean:
        g = resolve_gene_entity(entities, tok)
        if g:
            down_ent[g["id"]] = g
        else:
            down_unmatched.append(tok)

    overlap_ids = set(up_ent) & set(down_ent)
    overlap_syms = sorted(up_ent[eid]["label"] for eid in overlap_ids)
    pure_up_ids = set(up_ent) - overlap_ids
    pure_down_ids = set(down_ent) - overlap_ids

    up_enr = enrich_gene_set(entities, relations, [up_ent[eid]["label"] for eid in sorted(pure_up_ids)])
    down_enr = enrich_gene_set(entities, relations, [down_ent[eid]["label"] for eid in sorted(pure_down_ids)])

    idx = cross_source_index(entities, relations)
    profiles = idx["gene_profiles"]
    sym_by_id = {p["id"]: p["symbol"] for p in profiles.values()}

    adj: dict[str, list[dict]] = defaultdict(list)
    reg_hits: dict[str, dict] = {}
    for edge in idx["causal_interactions"]:
        adj[edge["from_id"]].append(edge)
        dst = edge["to_id"]
        if dst in pure_up_ids or dst in pure_down_ids:
            rec = reg_hits.setdefault(edge["from_id"], {
                "symbol": edge["from"],
                "id": edge["from_id"],
                "activates_up": set(),
                "inhibits_up": set(),
                "activates_down": set(),
                "inhibits_down": set(),
            })
            if dst in pure_up_ids:
                if edge["polarity"] == "activates":
                    rec["activates_up"].add(edge["to"])
                elif edge["polarity"] == "inhibits":
                    rec["inhibits_up"].add(edge["to"])
            elif dst in pure_down_ids:
                if edge["polarity"] == "activates":
                    rec["activates_down"].add(edge["to"])
                elif edge["polarity"] == "inhibits":
                    rec["inhibits_down"].add(edge["to"])

    master_regulators = []
    for rec in reg_hits.values():
        act_up = sorted(rec["activates_up"])
        inh_up = sorted(rec["inhibits_up"])
        act_dn = sorted(rec["activates_down"])
        inh_dn = sorted(rec["inhibits_down"])
        driver_score = len(act_up) + len(inh_dn)
        repressor_score = len(inh_up) + len(act_dn)
        if max(driver_score, repressor_score) < 2:
            continue
        if driver_score >= repressor_score:
            role = "signature_driver"
            rec_action = "inhibit"
            net = driver_score - repressor_score
            bi_reg = bool(act_up and inh_dn)
        else:
            role = "signature_repressor"
            rec_action = "activate"
            net = repressor_score - driver_score
            bi_reg = bool(inh_up and act_dn)
        master_regulators.append({
            "symbol": rec["symbol"],
            "id": rec["id"],
            "role": role,
            "recommended_action": rec_action,
            "bidirectional": bi_reg,
            "net_alignment": net,
            "driver_score": driver_score,
            "repressor_score": repressor_score,
            "activates_up": act_up,
            "inhibits_down": inh_dn,
            "inhibits_up": inh_up,
            "activates_down": act_dn,
        })
    master_regulators.sort(
        key=lambda r: (
            not r["bidirectional"],
            -r["net_alignment"],
            -max(r["driver_score"], r["repressor_score"]),
            r["symbol"],
        )
    )

    prof_by_id = {p["id"]: p for p in profiles.values()}
    catalog = _build_unified_compound_catalog(idx)
    lincs_lookup = _build_lincs_lookup(idx)
    pure_up_syms = {sym_by_id[i] for i in pure_up_ids if i in sym_by_id}
    pure_down_syms = {sym_by_id[i] for i in pure_down_ids if i in sym_by_id}

    def _state_from_signs(signs: set[int]) -> str:
        if 0 in signs or (1 in signs and -1 in signs):
            return "conflicting"
        if 1 in signs:
            return "increased"
        if -1 in signs:
            return "decreased"
        return "conflicting"

    reversing_compounds = []
    state_by_cmp: dict[str, dict[str, str]] = {}
    seeds_by_cmp: dict[str, set[str]] = {}
    if len(pure_up_ids) + len(pure_down_ids) >= 2:
        for entry in catalog:
            targets = entry["targets"]
            seed_ids = {t["gene_id"] for t in targets}
            state_map: dict[str, str] = {}
            for t in targets:
                state_map[t["gene_id"]] = _state_from_signs({_edge_sign(t["polarity"])})

            reached_signs: dict[str, set[int]] = defaultdict(set)
            hop1_ids: set[str] = set()
            for t in targets:
                s0 = _edge_sign(t["polarity"])
                for e in adj.get(t["gene_id"], ()):
                    if e["to_id"] not in seed_ids:
                        hop1_ids.add(e["to_id"])
                        reached_signs[e["to_id"]].add(s0 * _edge_sign(e["polarity"]))
            for nid in hop1_ids:
                nsigns = reached_signs[nid] or {0}
                for e in adj.get(nid, ()):
                    if e["to_id"] not in seed_ids and e["to_id"] not in hop1_ids:
                        es = _edge_sign(e["polarity"])
                        for ns in nsigns:
                            reached_signs[e["to_id"]].add(ns * es)
            for nid, signs in reached_signs.items():
                state_map[nid] = _state_from_signs(signs)

            rev_up: list[str] = []
            rev_dn: list[str] = []
            agg_up: list[str] = []
            agg_dn: list[str] = []
            conf: list[str] = []
            for nid in pure_up_ids:
                st = state_map.get(nid)
                sym = sym_by_id.get(nid)
                if not st or not sym:
                    continue
                if st == "decreased":
                    rev_up.append(sym)
                elif st == "increased":
                    agg_up.append(sym)
                else:
                    conf.append(sym)
            for nid in pure_down_ids:
                st = state_map.get(nid)
                sym = sym_by_id.get(nid)
                if not st or not sym:
                    continue
                if st == "increased":
                    rev_dn.append(sym)
                elif st == "decreased":
                    agg_dn.append(sym)
                else:
                    conf.append(sym)

            tot_rev = len(rev_up) + len(rev_dn)
            tot_agg = len(agg_up) + len(agg_dn)
            if tot_rev < 2:
                continue
            safety = _assess_compound_safety(targets, prof_by_id)
            pv_rec = _lookup_pv(idx, entry["compound"])
            if pv_rec and pv_rec["withdrawn"]:
                safety["safety_risk"] = "high"
                safety["safety_flags"] = ["Market withdrawn"] + safety["safety_flags"][:3]
            elif pv_rec and pv_rec["black_box_warning"] and "FDA black-box warning" not in safety["safety_flags"]:
                if safety["safety_risk"] == "low":
                    safety["safety_risk"] = "moderate"
                safety["safety_flags"] = ["FDA black-box warning"] + safety["safety_flags"][:3]
            lincs_rec = lincs_lookup.get(_canonical_compound_key(entry["compound"]))
            lincs_info = (
                _score_lincs_bidirectional(lincs_rec, pure_up_syms, pure_down_syms)
                if lincs_rec
                else None
            )
            if entry["is_clinical"]:
                state_by_cmp[entry["compound"]] = state_map
                seeds_by_cmp[entry["compound"]] = seed_ids
            reversing_compounds.append({
                "compound": entry["compound"],
                "db": entry["db"],
                "compound_id": entry["compound_id"],
                "is_clinical": entry["is_clinical"],
                "max_stage": entry["max_stage"],
                "non_oncology": entry["non_oncology"],
                "drugage": entry["drugage"],
                "targets": [{"symbol": t["symbol"], "polarity": t["polarity"]} for t in targets],
                "reverses_up": sorted(rev_up),
                "reverses_down": sorted(rev_dn),
                "aggravates_up": sorted(agg_up),
                "aggravates_down": sorted(agg_dn),
                "conflicting_genes": sorted(conf),
                "total_reversed": tot_rev,
                "total_aggravated": tot_agg,
                "net_reversal": tot_rev - tot_agg,
                "bidirectional": bool(rev_up and rev_dn),
                "lincs": lincs_info,
                "pv": _compact_pv(pv_rec),
                **safety,
            })
        reversing_compounds.sort(
            key=lambda r: (
                not r["bidirectional"],
                -r["net_reversal"],
                -r["total_reversed"],
                -_clinical_stage_rank(r["max_stage"]),
                not (r["lincs"] and r["lincs"]["concordance"] == "confirmed"),
                r["drugage"] is None,
                r["compound"],
            )
        )

    # Direct empirical LINCS L1000 human mRNA reversal screen across all 587 matched HALO drugs
    lincs_empirical_compounds: list[dict] = []
    if len(pure_up_syms) + len(pure_down_syms) >= 2:
        drugage_idx = _drugage_index()
        canon_map = _compound_canon_map()
        for lrec in (idx.get("lincs_l1000_drugs") or {}).values():
            scored = _score_lincs_bidirectional(lrec, pure_up_syms, pure_down_syms)
            if scored["net_reversal"] < 2 or scored["total_reversed"] < 2:
                continue
            c_key = canon_map.get(lrec["compound_key"], lrec["compound_key"])
            da = drugage_idx.get(c_key) or drugage_idx.get(lrec["lincs_name"].casefold())
            lincs_empirical_compounds.append({
                "compound": lrec["halo_compound"],
                "lincs_name": lrec["lincs_name"],
                "compound_key": lrec["compound_key"],
                "catalog_sources": lrec["catalog_sources"],
                "is_clinical": "clinical" in lrec["catalog_sources"],
                "max_stage": lrec["max_stage"],
                "drugage": da,
                "reverses_up": scored["reverses_up"],
                "reverses_down": scored["reverses_down"],
                "aggravates_up": scored["aggravates_up"],
                "aggravates_down": scored["aggravates_down"],
                "total_reversed": scored["total_reversed"],
                "total_aggravated": scored["total_aggravated"],
                "net_reversal": scored["net_reversal"],
                "bidirectional": bool(scored["reverses_up"] and scored["reverses_down"]),
                "senmayo_net": lrec["senmayo_net"],
                "reverses_organs": lrec["reverses_organs"],
                "aggravates_organs": lrec["aggravates_organs"],
                "exercise_concordance": lrec.get("exercise_concordance"),
                "bbb": _lookup_bbb(idx, lrec["halo_compound"]),
                "pv": _compact_pv(_lookup_pv(idx, lrec["halo_compound"])),
            })
        lincs_empirical_compounds.sort(
            key=lambda r: (
                not r["bidirectional"],
                -r["net_reversal"],
                -r["total_reversed"],
                -_clinical_stage_rank(r["max_stage"]),
                r["drugage"] is None,
                r["compound"],
            )
        )

    # Deterministic 2-drug clinical combination solver with HPA cross-tissue toxicity overlap check.
    clin_pos = [c for c in reversing_compounds if c["is_clinical"] and c["net_reversal"] >= 1]
    pool_head = clin_pos[:12]
    pool_seen = {c["compound"] for c in pool_head}
    clin_pool = pool_head + [c for c in clin_pos if c["safety_risk"] != "high" and c["compound"] not in pool_seen][:8]

    def _tissue_peak(sids: set[str], cell_key: str) -> float:
        return max((float(((prof_by_id.get(i) or {}).get("single_cell") or {}).get("cells", {}).get(cell_key) or 0.0) for i in sids), default=0.0)

    def _merge_st(sa: str | None, sb: str | None) -> str | None:
        if not sa:
            return sb
        if not sb:
            return sa
        return sa if sa == sb else "conflicting"

    risk_order = {"low": 0, "moderate": 1, "high": 2}
    raw_combos: list[dict] = []
    for i, a in enumerate(clin_pool):
        sa_ids = seeds_by_cmp.get(a["compound"])
        ma = state_by_cmp.get(a["compound"])
        if not sa_ids or not ma:
            continue
        for b in clin_pool[i + 1 :]:
            sb_ids = seeds_by_cmp.get(b["compound"])
            mb = state_by_cmp.get(b["compound"])
            if not sb_ids or not mb or (sa_ids & sb_ids):
                continue
            rev_u: list[str] = []
            rev_d: list[str] = []
            agg_c = 0
            for nid in pure_up_ids:
                st = _merge_st(ma.get(nid), mb.get(nid))
                sym = sym_by_id.get(nid)
                if not st or not sym:
                    continue
                if st == "decreased":
                    rev_u.append(sym)
                elif st == "increased":
                    agg_c += 1
            for nid in pure_down_ids:
                st = _merge_st(ma.get(nid), mb.get(nid))
                sym = sym_by_id.get(nid)
                if not st or not sym:
                    continue
                if st == "increased":
                    rev_d.append(sym)
                elif st == "decreased":
                    agg_c += 1
            tot_r = len(rev_u) + len(rev_d)
            net_c = tot_r - agg_c
            gain = net_c - max(a["net_reversal"], b["net_reversal"])
            if gain < 2 or tot_r < 4:
                continue
            overlaps = [
                lbl for ckey, lbl in _ENRICH_CRITICAL_CELLS
                if _tissue_peak(sa_ids, ckey) >= 15.0 and _tissue_peak(sb_ids, ckey) >= 15.0
            ]
            pv_a_c = _lookup_pv(idx, a["compound"])
            pv_b_c = _lookup_pv(idx, b["compound"])
            s_faers = _shared_faers(pv_a_c, pv_b_c)
            s_pk = _shared_pk_genes(pv_a_c, pv_b_c)
            worst_arm = a["safety_risk"] if risk_order[a["safety_risk"]] >= risk_order[b["safety_risk"]] else b["safety_risk"]
            combo_risk = "high" if overlaps else ("moderate" if (s_faers or s_pk) and worst_arm == "low" else worst_arm)
            cflags = list(dict.fromkeys(
                [f"Overlapping {t.lower()} exposure" for t in overlaps]
                + ([f"Shared PK/ADME: {', '.join(s_pk[:3])}"] if s_pk else [])
                + ([f"Shared FAERS: {', '.join(s_faers[:2])}"] if s_faers else [])
                + a["safety_flags"][:1]
                + b["safety_flags"][:1]
            ))[:3]
            raw_combos.append({
                "drug_a": a["compound"],
                "drug_b": b["compound"],
                "stage_a": a["max_stage"],
                "stage_b": b["max_stage"],
                "targets_a": [t["symbol"] for t in a["targets"][:3]],
                "targets_b": [t["symbol"] for t in b["targets"][:3]],
                "reverses_up": sorted(rev_u),
                "reverses_down": sorted(rev_d),
                "total_reversed": tot_r,
                "total_aggravated": agg_c,
                "net_reversal": net_c,
                "synergy_gain": gain,
                "safety_risk": combo_risk,
                "overlapping_tissues": overlaps,
                "shared_faers_events": s_faers[:6],
                "shared_pk_genes": s_pk[:6],
                "safety_flags": cflags,
            })
    raw_combos.sort(
        key=lambda c: (
            bool(c["overlapping_tissues"]),
            risk_order[c["safety_risk"]],
            -c["net_reversal"],
            -c["synergy_gain"],
            -(_clinical_stage_rank(c["stage_a"]) + _clinical_stage_rank(c["stage_b"])),
            c["drug_a"],
        )
    )
    reversing_combinations: list[dict] = []
    used_counts: dict[str, int] = defaultdict(int)
    seen_mech: set[tuple[str, str]] = set()
    for combo in raw_combos:
        if len(reversing_combinations) >= 8:
            break
        mech_key = tuple(sorted((",".join(combo["targets_a"]), ",".join(combo["targets_b"]))))
        if mech_key in seen_mech:
            continue
        if used_counts[combo["drug_a"]] >= 2 or used_counts[combo["drug_b"]] >= 2:
            continue
        seen_mech.add(mech_key)
        used_counts[combo["drug_a"]] += 1
        used_counts[combo["drug_b"]] += 1
        reversing_combinations.append(combo)

    # Directional alignment of user Up/Down signature against human interventions (MetaMEx & Gill 2022)
    _, _, mm_sets = _metamex_exercise_data()
    iv_bi: list[dict] = []
    for iv_id, iv_label, up_ref, dn_ref in (
        ("metamex_tr", "Human resistance training (MetaMEx TR)", mm_sets["tr_up"], mm_sets["tr_down"]),
        ("metamex_ta", "Human endurance training (MetaMEx TA)", mm_sets["ta_up"], mm_sets["ta_down"]),
        ("metamex_in", "Human physical inactivity (MetaMEx IN)", mm_sets["in_up"], mm_sets["in_down"]),
    ):
        same = sorted((pure_up_syms & up_ref) | (pure_down_syms & dn_ref))
        opp = sorted((pure_up_syms & dn_ref) | (pure_down_syms & up_ref))
        iv_bi.append({
            "id": iv_id,
            "label": iv_label,
            "concordant": len(same),
            "opposite": len(opp),
            "net": len(same) - len(opp),
            "concordant_genes": same[:8],
            "opposite_genes": opp[:8],
        })
    mptr_up_ref = {p["symbol"].upper() for p in idx["gene_profiles"].values() if (p.get("human_interventions") or {}).get("mptr_state") == "temp_up"}
    mptr_dn_ref = {p["symbol"].upper() for p in idx["gene_profiles"].values() if (p.get("human_interventions") or {}).get("mptr_state") == "temp_down"}
    mptr_same = sorted((pure_up_syms & mptr_up_ref) | (pure_down_syms & mptr_dn_ref))
    mptr_opp = sorted((pure_up_syms & mptr_dn_ref) | (pure_down_syms & mptr_up_ref))
    iv_bi.append({
        "id": "mptr_oskm",
        "label": "Human OSKM partial reprogramming (Gill 2022)",
        "concordant": len(mptr_same),
        "opposite": len(mptr_opp),
        "net": len(mptr_same) - len(mptr_opp),
        "concordant_genes": mptr_same[:8],
        "opposite_genes": mptr_opp[:8],
    })

    return {
        "background": up_enr["background"],
        "summary": {
            "up_input": len(up_clean),
            "down_input": len(down_clean),
            "up_matched": len(pure_up_ids),
            "down_matched": len(pure_down_ids),
            "overlap_excluded": overlap_syms,
            "up_unmatched": up_unmatched,
            "down_unmatched": down_unmatched,
            "up_senmayo_matched": up_enr["senmayo_benchmark"]["total_matched"],
            "down_senmayo_matched": down_enr["senmayo_benchmark"]["total_matched"],
            "bidirectional_compounds": sum(1 for c in reversing_compounds if c["bidirectional"]),
            "total_reversing_compounds": len(reversing_compounds),
            "lincs_empirical_found": len(lincs_empirical_compounds),
            "master_regulators_found": len(master_regulators),
        },
        "human_intervention_alignment": iv_bi,
        "up_enrichment": {
            "senescence": up_enr["senescence_enrichment"],
            "processes": [r for r in up_enr["process_enrichment"] if r["overlap"] > 0],
            "organs": [r for r in up_enr["organ_enrichment"] if r["overlap"] > 0],
            "single_cell_waves": [r for r in up_enr["single_cell_and_wave_enrichment"] if r["overlap"] > 0],
            "senmayo_matched": up_enr["senmayo_benchmark"]["total_matched"],
        },
        "down_enrichment": {
            "senescence": down_enr["senescence_enrichment"],
            "processes": [r for r in down_enr["process_enrichment"] if r["overlap"] > 0],
            "organs": [r for r in down_enr["organ_enrichment"] if r["overlap"] > 0],
            "single_cell_waves": [r for r in down_enr["single_cell_and_wave_enrichment"] if r["overlap"] > 0],
            "senmayo_matched": down_enr["senmayo_benchmark"]["total_matched"],
        },
        "reversing_compounds": _slice_compound_hits(reversing_compounds, 30, 20),
        "lincs_empirical_compounds": lincs_empirical_compounds[:20],
        "reversing_combinations": reversing_combinations,
        "master_regulators": master_regulators[:20],
    }
