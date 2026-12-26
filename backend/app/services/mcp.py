"""Stdio JSON-RPC 2.0 MCP server for HALO's pinned human aging graph.

Run with: python -m backend.app.services.mcp
Exposes read-only, source-checked tools backed by the bundled GenAge, CellAge,
BioGRID and Reactome releases.
"""
from __future__ import annotations

import json
import sys
from typing import Any

from backend.app.core.store import DB
from backend.app.services.cross_source import (
    build_target_dossier,
    cached_cross_source,
    causal_cascade,
    combination_cascade,
    compare_pair,
    dna_loci_index,
    enrich_bidirectional_signature,
    enrich_gene_set,
    filter_targets,
    hallmark_crosstalk,
    resolve_gene_entity,
    screen_compounds,
    stress_test_target,
)
from halo_aging.discovery_frontier import compute_discovery_frontier
from halo_aging.dna_planner import compute_dna_plan
from halo_aging.drug_scorecard import build_drug_scorecard, compare_drugs
from halo_aging.organ_balance import optimize_aging_regimens, organ_drug_balance
from backend.app.services.exporter import EXPORT_FORMATS, export_graph
from backend.app.services.normalizer import add_entity_aliases
from backend.app.services.search import build_answer_card, nl_to_filters, search_rows
from backend.app.services.seed_loader import ROOT

SERVER_INFO = {"name": "halo", "version": (ROOT / "VERSION").read_text(encoding="utf-8").strip()}
PROTOCOL_VERSION = "2024-11-05"

TOOLS = [
    {
        "name": "halo.search",
        "description": "Search HALO gene records, pairs (using '+') or senescence gene queries.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "query": {"type": "string", "description": "Gene symbol, alias, NCBI Gene ID, pair ('MTOR + RICTOR') or supported question."},
                "limit": {"type": "integer", "minimum": 1, "maximum": 50, "default": 20},
            },
            "required": ["query"],
        },
    },
    {
        "name": "halo.entity",
        "description": "Fetch one gene or entity with its GenAge, CellAge and BioGRID records.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "id": {"type": "string", "description": "Entity ID (e.g. 'gene:mtor'), gene symbol, alias or NCBI Gene ID."},
            },
            "required": ["id"],
        },
    },
    {
        "name": "halo.compare_genes",
        "description": "Compare two human aging genes across BioGRID assays, SIGNOR directed causal interactions and shortest causal paths, mutual physical partners, shared and consecutive Reactome reactions, chemical modulators, CellAge cell contexts and GenAge basis.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "a": {"type": "string", "description": "First gene symbol, alias or NCBI Gene ID."},
                "b": {"type": "string", "description": "Second gene symbol, alias or NCBI Gene ID."},
            },
            "required": ["a", "b"],
        },
    },
    {
        "name": "halo.enrich_genes",
        "description": "Run exact Fisher test and Benjamini-Hochberg FDR enrichment of a human gene list against HALO's 1,060-gene aging atlas (CellAge senescence direction, GenAge basis, 14 Reactome aging processes, opposing switchpoint reactions, internal SIGNOR causal edges and curated chemical modulators).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "genes": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "List of human gene symbols, aliases or NCBI Gene IDs.",
                },
            },
            "required": ["genes"],
        },
    },
    {
        "name": "halo.cross_source",
        "description": "Query HALO's cross-source findings: opposing or concordant reaction pairs, GenAge candidates absent from CellAge, senescence-opposing reactions, cross-process physical bridges, SIGNOR directed causal interactions, curated chemical modulators or Open Targets / ChEMBL directional clinical drugs (with DrugAge lifespan links).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "view": {
                    "type": "string",
                    "enum": [
                        "opposing_pairs",
                        "concordant_pairs",
                        "gap_candidates",
                        "switchpoint_reactions",
                        "process_bridges",
                        "causal_interactions",
                        "chemical_modulators",
                        "clinical_drugs",
                    ],
                },
                "gene": {"type": "string", "description": "Optional gene symbol filter."},
                "process": {"type": "string", "description": "Optional Reactome top-level process ID filter."},
                "polarity": {
                    "type": "string",
                    "enum": ["activates", "inhibits", "mixed", "unknown"],
                    "description": "Optional causal sign filter for causal_interactions, chemical_modulators or clinical_drugs.",
                },
                "drugage_only": {
                    "type": "boolean",
                    "description": "For chemical_modulators or clinical_drugs, return only compounds also present in HAGR DrugAge.",
                },
                "context_match": {
                    "type": "string",
                    "enum": ["both_non_cancer", "both_cancer", "mixed", "incomplete"],
                    "description": "Optional CellAge cancer/non-cancer context filter for reaction pairs.",
                },
                "limit": {"type": "integer", "minimum": 1, "maximum": 200, "default": 25},
            },
            "required": ["view"],
        },
    },
    {
        "name": "halo.targets",
        "description": "Filter and rank HALO's 1,060 human aging targets across GenAge, CellAge, CellAge expression signatures, LongevityMap human genetics, SIGNOR causal signaling, Reactome switchpoint reactions and curated chemical modulators (with DrugAge links).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "q": {"type": "string", "description": "Optional symbol, NCBI Gene ID, GenAge basis or population filter."},
                "longevitymap": {"type": "string", "enum": ["any", "significant"]},
                "cellage_effect": {"type": "string", "enum": ["Induces", "Inhibits", "Unclear", "genage_only"]},
                "non_cancer_only": {"type": "boolean"},
                "expression": {"type": "string", "enum": ["overexpressed", "underexpressed"]},
                "senmayo": {"type": "string", "enum": ["any", "Secreted", "Transmembrane", "Intracellular"]},
                "disease": {"type": "string", "description": "Optional Open Targets age-related disease ID (e.g. 'EFO_0000768' for IPF, 'MONDO_0004975' for Alzheimer), 'any', or 'multi3' (3+ diseases)."},
                "process": {"type": "string", "description": "Optional Reactome top-level process ID."},
                "clinical_stage": {"type": "string", "enum": ["approved", "clinical", "sm_tractable", "ab_tractable", "non_oncology_approved", "non_oncology_clinical", "oncology_only"]},
                "non_essential_only": {"type": "boolean"},
                "no_safety_flags": {"type": "boolean"},
                "exclude_cancer_drivers": {"type": "boolean"},
                "has_hq_probe": {"type": "boolean"},
                "compartment": {"type": "string", "enum": ["secreted", "membrane"]},
                "has_clinvar": {"type": "boolean"},
                "has_causal": {"type": "boolean"},
                "has_switchpoint": {"type": "boolean"},
                "has_chemical": {"type": "boolean"},
                "has_drugage": {"type": "boolean"},
                "mouse_ko": {"type": "string", "enum": ["any", "viable", "lethal", "extended_lifespan", "premature_aging", "mortality_aging"], "description": "Optional IMPC/MGI non-human mouse knockout filter (viable, lethal, extended_lifespan, premature_aging, mortality_aging)."},
                "organ": {"type": "string", "enum": ["organ_specific", "selective", "ubiquitous", "low_baseline", "brain", "heart", "vascular", "lung", "liver", "kidney", "muscle", "adipose", "immune", "skin"], "description": "Optional GTEx human organ expression filter (breadth or top/enriched organ)."},
                "plasma": {"type": "string", "enum": ["any", "age_associated", "increases", "decreases", "organ_clock", "protage", "multi_ancestry_clock"], "description": "Optional circulating human plasma aging biomarker filter (Oh 2023 Nature, Argentieri 2024 UKB ProtAge, Wang 2026 N=48k multi-ancestry organ clocks)."},
                "trials": {"type": "string", "enum": ["any", "aging_specific", "active", "stopped", "safety_stopped", "efficacy_stopped"], "description": "Optional ClinicalTrials.gov v2 aging/age-disease interventional trial outcome filter."},
                "causal_genetics": {"type": "string", "enum": ["any", "causal_mr", "damaging_shift", "adaptive_shift", "epigenetic_clock", "proteomic_gwas", "exploratory_exwas"], "description": "Optional CC BY 4.0 human causal aging genetics filter (Timmers 2020 SMR-HEIDI, McCartney 2021 clocks, Morseburg 2025 UKB)."},
                "moa": {"type": "string", "enum": ["inhibitor", "agonist", "bidirectional", "plasma_aligned", "smr_aligned"], "description": "Optional Open Targets / ChEMBL clinical drug mechanism-of-action polarity and therapeutic direction concordance filter."},
                "single_cell": {"type": "string", "enum": ["cell_type_specific", "lineage_enriched", "immune", "stromal_fibroblast", "vascular", "neural", "cardiac_muscle", "metabolic_hepatic", "pulmonary", "renal", "stem_progenitor", "low_cardio_neuro"], "description": "Optional Human Protein Atlas 26.0 (CC BY 4.0) single-cell specificity, dominant aging cell lineage, or low cardiomyocyte/neuron baseline window filter."},
                "structure": {"type": "string", "enum": ["well_ordered", "mixed_domain", "highly_disordered", "has_pdb", "kinase", "receptor_channel", "enzyme", "transcription_chromatin", "secreted_ligand", "chaperone"], "description": "Optional UniProtKB + AlphaFold DB v6 (CC BY 4.0) 3D structural order, experimental PDB availability, or protein family filter."},
                "has_gendr": {"type": "boolean", "description": "Filter to HALO genes with HAGR GenDR Build 4 evolutionary dietary-restriction manipulation orthologs (non-human model organisms)."},
                "transcriptomics": {"type": "string", "enum": ["replicated_blood", "replicated_up", "replicated_down", "brain_aging", "gtex_multi_tissue", "heteroscedastic", "plasma_discordant"], "description": "Optional human chronological aging transcriptomics filter (Peters 2015 N=14,983 blood/brain + Yamamoto 2022 GTEx V8 27 tissues, CC BY 4.0)."},
                "methylation": {"type": "string", "enum": ["any", "mortality_ewas", "horvath_clock", "cage_clock", "linear_age", "hypermethylated", "hypomethylated", "nonlinear_age"], "description": "Optional human DNA methylation aging EWAS, all-cause mortality CpG or epigenetic clock filter (Bernabeu 2023 N=18,413 CC BY 4.0 + Horvath 2013 CC BY 2.0)."},
                "pqtl": {"type": "string", "enum": ["any", "cis_pqtl", "gtex_coloc", "sex_dimorphic", "ukb_age_up", "ukb_age_down"], "description": "Optional UK Biobank Pharma Proteomics Project (Sun 2023 Nature, N=54,219, CC BY 4.0) cis-pQTL MR instrument, GTEx eQTL colocalization, or human Age*Sex dimorphism filter."},
                "perturbseq": {"type": "string", "enum": ["any", "rpe1_non_cancer", "strong_hit", "sasp_suppressor", "sasp_inducer", "signor_validated"], "description": "Optional Replogle 2022 Cell (CC BY 4.0) empirical human CRISPRi Perturb-seq knockdown filter (diploid non-cancer RPE1, strong transcriptome hits, SenMayo SASP suppressors/inducers, SIGNOR 1-hop empirically validated)."},
                "senepy": {"type": "string", "enum": ["any", "universal", "hippocampus", "multi_tissue"], "description": "Optional SenePy 2025 (Nature Communications, CC BY 4.0) in-vivo human single-cell cellular senescence filter."},
                "interventions": {"type": "string", "enum": ["metamex_tr", "metamex_in", "reverses_muscle_aging", "mptr_oskm"], "description": "Optional MetaMEx 2020 human exercise/inactivity or Gill 2022 OSKM reprogramming filter."},
                "sc_immune": {"type": "string", "enum": ["any", "multi_lineage", "accelerates", "youthful", "divergent"], "description": "Optional Li 2025 (Nature Aging, CC BY 4.0) single-cell human immune aging clock filter."},
                "aging_wave": {"type": "string", "enum": ["any", "crest_44", "crest_60", "crest_44_only", "crest_60_only", "both_crests", "rapid_rise_60", "rapid_drop_60"], "description": "Optional Shen 2024 (Nature Aging, CC BY 4.0) nonlinear human aging wave (Age ~44 Crest 1, Age ~60 Crest 2, rapid-rise/drop clusters) filter."},
                "centenarian": {"type": "string", "enum": ["any", "youth_preserved", "shared_geriatric_aging", "centenarian_extreme", "replicated_3sites"], "description": "Optional SWISS100 (Delhaes 2026 Aging Cell, CC BY 4.0) human centenarian plasma proteome filter."},
                "chip": {"type": "string", "enum": ["any", "somatic_driver", "germline_prioritized"], "description": "Optional Kar 2022 (Nature Genetics N=200,453, CC BY 4.0) clonal hematopoiesis (CHIP) somatic driver or germline susceptibility filter."},
                "telomere": {"type": "string", "enum": ["any", "causal_prioritized", "rare_lof", "cancer_lengthening", "attrition_shortening"], "description": "Optional Codd 2021 (Nature Genetics N=472,174, CC BY 4.0) human leukocyte telomere length GWAS, fine-mapped causal gene, or N=200k rare-LoF pleiotropy filter."},
                "muscle_sc": {"type": "string", "enum": ["any", "musc", "myofibers", "nmj", "stroma", "vascular", "immune"], "description": "Optional Kedlian 2024 (Nature Aging, CC BY 4.0) Human Skeletal Muscle Aging Atlas single-cell/single-nucleus compartment filter."},
                "sasp_secretome": {"type": "string", "enum": ["any", "core_sasp", "exosome_up", "secreted_up", "depleted"], "description": "Optional Basisty 2020 (PLOS Biology, CC0 1.0) SASP Atlas proteomic secretome & exosome cargo filter."},
                "brain_seaad": {"type": "string", "enum": ["any", "dual_enriched", "dual_depleted", "enriched", "depleted", "microglia_plaque", "interferon_brain", "ad_gwas"], "description": "Optional Gabitto 2024 (Nature Neuroscience, CC BY 4.0) SEA-AD aged-brain vulnerable interneuron & pathology module filter."},
                "organ_sc": {"type": "string", "enum": ["heart_any", "heart_cardiomyocyte", "heart_fibroblast", "heart_vascular", "heart_atac", "adipose_any", "adipose_preadipocyte", "adipose_mature", "adipose_stem", "adipose_vascular", "skin_any", "skin_reticular", "skin_proinf", "skin_papillary", "skin_mesenchymal", "pan_organ_4plus", "pan_organ_5plus"], "description": "Optional single-cell human organ aging filter across Heart (Read 2024), Adipose (Whytock 2024), Skin (Sole-Boldo 2020), and 6-organ convergence."},
                "dna_layer": {"type": "string", "enum": ["single_aav", "dna_repair", "chromatin", "progeroid", "mtdna", "somatic_stomach", "sarkar_reprog", "consensus_reprog", "mammal_constrained", "mammal_accelerated"], "description": "Optional DNA source-code layer filter (GRCh38 single-AAV fit, Reactome 98 DNA repair/chromatin, ClinVar progeroid, Chong/Gupta mtDNA genetics, Coorens 2025 somatic stomach mutations, Sarkar 2020 transient reprogramming, Kowalczyk 2020 61-mammal longevity evolution)."},
                "sort": {"type": "string", "enum": ["layers", "clinical", "causal", "longevitymap", "switchpoints", "biogrid", "symbol"], "default": "layers"},
                "limit": {"type": "integer", "minimum": 1, "maximum": 200, "default": 25},
            },
        },
    },
    {
        "name": "halo.causal_cascade",
        "description": "Simulate a signed 1-to-2-hop SIGNOR causal cascade from inhibiting or activating a human aging gene, applying a curated SIGNOR modulator or Open Targets / ChEMBL clinical drug (e.g. sirolimus, metformin, ANAKINRA, ABEMACICLIB), or simulating a custom multi-target polypharmacology stack (e.g. 'inhibit:BCL2,inhibit:BCL2L1'). Returns predicted downstream states, CellAge senescence balance, blood plasma PD readouts, opposing switchpoint reactions and feedback loops.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "gene": {"type": "string", "description": "Human aging gene symbol or NCBI Gene ID (mutually exclusive with compound/targets)."},
                "compound": {"type": "string", "description": "Curated SIGNOR compound, Open Targets / ChEMBL clinical drug name or ChEMBL ID, or matched DrugAge name (e.g. 'sirolimus', 'Rapamycin', 'ANAKINRA', 'BEMPEDOIC ACID')."},
                "targets": {"type": "string", "description": "Comma-separated custom multi-target perturbation stack up to 6 genes (e.g. 'inhibit:BCL2,inhibit:BCL2L1' or 'inhibit:MTOR,activate:SIRT1')."},
                "action": {"type": "string", "enum": ["inhibit", "activate"], "default": "inhibit"},
                "depth": {"type": "integer", "minimum": 1, "maximum": 2, "default": 2},
                "direct_only": {"type": "boolean", "default": False},
            },
        },
    },
    {
        "name": "halo.combo_cascade",
        "description": "Simulate combining two simultaneous gene, SIGNOR modulator or ChEMBL clinical drug perturbations on HALO's curated SIGNOR 4.0 causal graph to identify convergent reinforcing targets, opposing/buffering targets, hallmark breadth expansion, feedback-loop interceptions and combination safety/toxicity overlap audit (HPA single-cell exposure, Open Targets safety events, ClinicalTrials.gov stops, DepMap essentiality, non-human mouse KO lethality and human plasma/DNAm trial PD readouts).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "a_gene": {"type": "string", "description": "Arm A gene symbol or NCBI Gene ID."},
                "a_compound": {"type": "string", "description": "Arm A curated SIGNOR compound or ChEMBL clinical drug (e.g. 'sirolimus', 'ANAKINRA')."},
                "a_targets": {"type": "string", "description": "Arm A custom multi-target stack up to 6 genes (e.g. 'inhibit:BCL2,inhibit:BCL2L1')."},
                "a_action": {"type": "string", "enum": ["inhibit", "activate"], "default": "inhibit"},
                "b_gene": {"type": "string", "description": "Arm B gene symbol or NCBI Gene ID."},
                "b_compound": {"type": "string", "description": "Arm B curated SIGNOR compound or ChEMBL clinical drug (e.g. 'trametinib', 'metformin', 'BEMPEDOIC ACID')."},
                "b_targets": {"type": "string", "description": "Arm B custom multi-target stack up to 6 genes (e.g. 'inhibit:SRC,inhibit:ABL1')."},
                "b_action": {"type": "string", "enum": ["inhibit", "activate"], "default": "inhibit"},
                "depth": {"type": "integer", "minimum": 1, "maximum": 2, "default": 2},
                "direct_only": {"type": "boolean", "default": False},
            },
        },
    },
    {
        "name": "halo.screen_compounds",
        "description": "Screen all 226 curated SIGNOR human chemical modulators by Reactome aging hallmark reach, CellAge senescence shift, SenMayo SASP suppression and HAGR DrugAge lifespan status, or rank orthogonal feedback-loop-canceling partner compounds for a chosen anchor compound (e.g. 'sirolimus' or 'everolimus').",
        "inputSchema": {
            "type": "object",
            "properties": {
                "anchor_compound": {"type": "string", "description": "Optional anchor compound (e.g. 'sirolimus', 'everolimus', 'trametinib') to rank best partner compounds."},
                "exclude_shared_target": {"type": "boolean", "default": True, "description": "In partner mode, exclude same-target analogs to surface orthogonal mechanisms."},
                "drugage_only": {"type": "boolean", "default": False},
                "hallmark": {"type": "string", "description": "Optional Reactome top-level process ID."},
                "q": {"type": "string", "description": "Optional compound or target gene filter."},
                "sort": {"type": "string", "enum": ["hallmarks", "genes", "senmayo", "anti_senescence", "low_loops", "loops", "breadth", "convergent"], "default": "hallmarks"},
                "depth": {"type": "integer", "minimum": 1, "maximum": 2, "default": 2},
                "limit": {"type": "integer", "minimum": 1, "maximum": 226, "default": 25},
            },
        },
    },
    {
        "name": "halo.hallmark_crosstalk",
        "description": "Query HALO's 14x14 inter-hallmark directed SIGNOR causal flow and BioGRID physical bridge matrix, global signed causal feedback loops (2-node and 3-node) and causal-vs-senescence paradoxes.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "view": {
                    "type": "string",
                    "enum": ["matrix", "feedback_loops", "causal_paradoxes", "disease_proxies"],
                    "default": "matrix",
                },
                "gene": {"type": "string", "description": "Optional gene symbol filter for feedback_loops or causal_paradoxes."},
                "loop_type": {"type": "string", "enum": ["negative", "positive", "ambiguous"]},
                "context_match": {"type": "string", "enum": ["both_non_cancer", "both_cancer", "mixed", "incomplete"]},
                "limit": {"type": "integer", "minimum": 1, "maximum": 200, "default": 30},
            },
        },
    },
    {
        "name": "halo.enrich_signature",
        "description": "Analyze a bidirectional human aging or senescence DEG signature (separate up-regulated and down-regulated gene lists) for opposing senescence/hallmark polarity and rank all 226 curated SIGNOR compounds and upstream master regulators for true two-sided causal signature reversal.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "up_genes": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "Up-regulated human gene symbols, aliases or NCBI Gene IDs.",
                },
                "down_genes": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "Down-regulated human gene symbols, aliases or NCBI Gene IDs.",
                },
            },
        },
    },
    {
        "name": "halo.target_dossier",
        "description": "Generate a complete, zero-hallucination translational target validation dossier (JSON + publication-ready Markdown) for any HALO human aging gene across all pinned sources: aging/senescence, SenMayo SASP, LongevityMap, ClinVar, 12 Open Targets age-related disease proxies, gnomAD LOEUF constraint, DepMap essentiality, cancer-driver status, high-quality wet-lab chemical probes, SIGNOR causal links and feedback loops.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "gene": {"type": "string", "description": "Human aging gene symbol, HALO ID ('gene:mtor') or NCBI Gene ID."},
            },
            "required": ["gene"],
        },
    },
    {
        "name": "halo.stress_test",
        "description": "Run HALO's deterministic 10-point target risk check and wet-lab / Phase 1-2 trial blueprint for inhibiting or activating any human aging gene (human causal SMR genetics, clinical trial scope, plasma aging direction, ClinicalTrials.gov stops, DepMap/LOEUF/safety liabilities, HPA single-cell toxicity, AlphaFold v6 structural order, mRNA-vs-plasma concordance, non-human IMPC/MGI mouse KO viability and SIGNOR feedback rebound).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "gene": {"type": "string", "description": "Human aging gene symbol, HALO ID ('gene:bcl2l1') or NCBI Gene ID."},
                "action": {"type": "string", "enum": ["inhibit", "activate"], "default": "inhibit"},
            },
            "required": ["gene"],
        },
    },
    {
        "name": "halo.organ_drug_balance",
        "description": "Audit empirical NIH LINCS L1000 x GTEx v8 10-organ human aging trade-offs across all 587 HALO compounds (clinical drugs, SIGNOR modulators, DrugAge geroprotectors), filter for zero-organ-aggravation candidates, or pass an anchor drug (such as 'dexamethasone', 'rapamycin', 'alpelisib', or 'metformin') to solve for complementary 2-drug partner compounds that rescue the anchor's aggravated organs without overlapping HPA single-cell toxicity.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "anchor": {"type": "string", "description": "Optional anchor compound to find organ-balancing partner drugs for (e.g. 'dexamethasone', 'rapamycin', 'alpelisib', 'metformin')."},
                "organ": {"type": "string", "description": "Optional focus organ ('brain', 'heart', 'vascular', 'lung', 'liver', 'kidney', 'muscle', 'adipose', 'immune', 'skin')."},
                "clinical_only": {"type": "boolean", "default": False},
                "non_oncology_only": {"type": "boolean", "default": False},
                "zero_aggravation": {"type": "boolean", "default": False},
                "exclude_high_risk": {"type": "boolean", "default": False},
                "exclude_boxed_or_withdrawn": {"type": "boolean", "default": False},
                "bbb_filter": {"type": "string", "enum": ["", "BBB+", "BBB-"], "default": "", "description": "Optional B3DB experimental blood-brain barrier permeability filter ('BBB+' CNS-penetrant or 'BBB-' peripherally restricted)."},
                "limit": {"type": "integer", "minimum": 1, "maximum": 100, "default": 20},
            },
        },
    },
    {
        "name": "halo.optimize_regimen",
        "description": "Deterministically solve optimal 2-drug human clinical aging regimens across 10 GTEx v8 organs, NIH LINCS L1000 mRNA, SenMayo SASP, MetaMEx exercise/disuse, B3DB blood-brain barrier permeability, and 3-pillar human safety (zero HPA single-cell overlap, zero shared FDA FAERS signals, zero shared ClinPGx PK/ADME clearance genes).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "goal": {"type": "string", "enum": ["whole_body", "brain_cns", "senomorphic"], "default": "whole_body"},
                "approved_only": {"type": "boolean", "default": True},
                "non_oncology_only": {"type": "boolean", "default": False},
                "exclude_boxed_or_withdrawn": {"type": "boolean", "default": True},
                "limit": {"type": "integer", "minimum": 1, "maximum": 50, "default": 10},
            },
        },
    },
    {
        "name": "halo.drug_scorecard",
        "description": "Return a unified human translational drug scorecard and Markdown dossier for any HALO clinical drug, SIGNOR modulator, NIH LINCS L1000 compound, senolytic screen compound, or NIA ITP compound (targets, HPA single-cell safety, CHIP guard, Open Targets / FDA FAERS / ClinPGx pharmacovigilance, B3DB blood-brain barrier permeability, 10-organ GTEx x LINCS L1000 balance, MetaMEx exercise/disuse check, Smer-Barreto 2023 experimental senolytic status, and strictly separated non-human NIA ITP mouse lifespan ground truth).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "compound": {"type": "string", "description": "Drug or compound name or ChEMBL ID (e.g. 'rapamycin', 'metformin', 'doxycycline', 'anakinra', 'dasatinib', 'fisetin')."},
            },
            "required": ["compound"],
        },
    },
    {
        "name": "halo.compare_drugs",
        "description": "Compare any two HALO compounds head-to-head across direct aging targets, 3-pillar human interaction safety (HPA single-cell overlap, shared FDA FAERS signals, shared ClinPGx PK/ADME clearance genes), B3DB BBB permeability, combined 10-organ GTEx x LINCS aging balance, MetaMEx exercise/disuse check, Smer-Barreto 2023 senolytic ground truth, and separated NIA ITP mouse lifespan, with a Markdown comparison dossier.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "a": {"type": "string", "description": "First compound name or ChEMBL ID (e.g. 'rapamycin')."},
                "b": {"type": "string", "description": "Second compound name or ChEMBL ID (e.g. 'metformin')."},
            },
            "required": ["a", "b"],
        },
    },
    {
        "name": "halo.discovery_frontier",
        "description": "Compute HALO's Human Aging Discovery Frontier separating Track 1 (ready-to-trial human repurposing targets) from Track 2 (un-drugged novel-drug frontier / dark matter of aging) across 11 transparent human aging evidence lines, with recommended drug modalities, liquid-biopsy PD biomarkers, 14-hallmark coverage gap map, and a Markdown Discovery Brief.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "track": {"type": "string", "enum": ["all", "repurpose", "novel"], "default": "all"},
                "max_fails": {"type": "integer", "minimum": 0, "maximum": 10, "default": 0},
                "min_lines": {"type": "integer", "minimum": 1, "maximum": 11, "default": 3},
                "limit": {"type": "integer", "minimum": 1, "maximum": 200, "default": 30},
            },
        },
    },
    {
        "name": "halo.dna_planner",
        "description": "Query GRCh38 coordinates, AAV coding-size capacity, ClinVar base-editable variants, promoter aging CpGs, DNA repair crews, premature-aging syndromes, nuclear mtDNA genetics, 6-tissue normal human somatic clonal selection, transient human cell reset, and 61-mammal longevity evolution across all 1,060 HALO human aging genes.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "profile": {"type": "string", "enum": ["variant_locus", "repair_protective", "age_elevated", "constrained_somatic", "grch38_mapped"]},
                "regime": {"type": "string", "enum": ["safe_editable", "locked_clonal", "essential_hub", "peripheral"]},
                "aav_fit": {"type": "string", "enum": ["single_aav", "tight_single_aav", "dual_aav_or_mrna", "crispr_only", "ncrna_compact"]},
                "dna_crew": {"type": "string", "enum": ["any_repair", "double_strand_break", "nucleotide_excision", "base_excision", "damage_bypass_checkpoint", "mismatch_and_crosslink", "chromatin_remodeling", "telomere_maintenance", "mitochondrial_biogenesis"]},
                "progeroid_only": {"type": "boolean", "default": False},
                "mtdna_only": {"type": "boolean", "default": False},
                "somatic_only": {"type": "boolean", "default": False},
                "somatic_tissue": {"type": "string", "enum": ["any", "multi_tissue", "blood", "oral_epithelium", "esophagus", "stomach", "bladder", "male_germline"]},
                "base_editable_only": {"type": "boolean", "default": False},
                "promoter_cpg_only": {"type": "boolean", "default": False},
                "reprogramming_only": {"type": "boolean", "default": False},
                "consensus_reset_only": {"type": "boolean", "default": False},
                "mammal_evo": {"type": "string", "enum": ["any", "constrained_long_lived", "accelerated_long_lived", "dual_longevity_signal"]},
                "q": {"type": "string", "description": "Optional gene symbol, locus, or syndrome search query."},
                "limit": {"type": "integer", "minimum": 1, "maximum": 200, "default": 30},
            },
        },
    },
    {
        "name": "halo.dna_locus",
        "description": "Retrieve exact GRCh38 canonical exons, TSS, ClinVar pathogenic editability counts (ABE, CBE, prime/indel), nucleotide-level ClinVar/LongevityMap/CpG markers, and 6-tissue normal human somatic clonal selection for one HALO aging gene.",
        "inputSchema": {
            "type": "object",
            "required": ["symbol"],
            "properties": {
                "symbol": {"type": "string", "description": "HGNC gene symbol (e.g. LMNA, TP53, FOXO3, ARID1A)."},
            },
        },
    },
    {
        "name": "halo.export",
        "description": "Export the public HALO graph in JSON, CSV, JSON-LD, GraphML, Cypher or Turtle.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "format": {"type": "string", "enum": list(EXPORT_FORMATS), "default": "json"},
            },
        },
    },
]


def _graph():
    DB.seed()
    entities, relations = DB.graph()
    add_entity_aliases(entities)
    return entities, relations


def call_tool(name: str, arguments: dict[str, Any] | None = None) -> dict[str, Any]:
    """Execute one HALO MCP tool and return a structured payload."""
    args = arguments or {}
    entities, relations = _graph()

    if name == "halo.search":
        query = str(args.get("query", "")).strip()
        if not query:
            raise ValueError("query is required")
        limit = max(1, min(50, int(args.get("limit", 20))))
        filters = nl_to_filters(query)
        rows = search_rows(filters, entities, relations)
        page = rows[:limit]
        return {
            "mode": filters["mode"],
            "total": len(rows),
            "rows": page,
            "answer_card": build_answer_card(page, entities, min(limit, 10)),
        }

    if name == "halo.entity":
        raw_id = str(args.get("id", "")).strip()
        entity = entities.get(raw_id) or resolve_gene_entity(entities, raw_id)
        if not entity:
            raise LookupError(f"Entity not found: {raw_id}")
        eid = entity["id"]
        edges = [r for r in relations if eid in (r["from"], r["to"])]
        labels = {node: entities[node]["label"] for edge in edges for node in (edge["from"], edge["to"])}
        labels[eid] = entity["label"]
        return {"entity": entity, "relations": edges, "labels": labels}

    if name == "halo.compare_genes":
        return compare_pair(entities, relations, str(args.get("a", "")), str(args.get("b", "")))

    if name == "halo.enrich_genes":
        raw_genes = args.get("genes")
        if not isinstance(raw_genes, list) or not raw_genes:
            raise ValueError("genes must be a non-empty list of gene symbols or IDs")
        return enrich_gene_set(entities, relations, [str(item) for item in raw_genes])

    if name == "halo.cross_source":
        view = str(args.get("view", ""))
        gene_filter = str(args.get("gene", "")).strip().upper()
        proc_filter = str(args.get("process", "")).strip()
        polarity_filter = str(args.get("polarity", "")).strip()
        drugage_only = bool(args.get("drugage_only", False))
        context_filter = str(args.get("context_match", "")).strip()
        limit = max(1, min(200, int(args.get("limit", 25))))
        data, _ = cached_cross_source(DB)

        if view in ("opposing_pairs", "concordant_pairs"):
            want = "opposing" if view == "opposing_pairs" else "concordant"
            rows = [r for r in data["reaction_pairs"] if r["category"] == want]
            if context_filter:
                rows = [r for r in rows if r["context_match"] == context_filter]
            if gene_filter:
                rows = [r for r in rows if any(g.upper() == gene_filter for g in r["genes"])]
        elif view == "gap_candidates":
            rows = data["gap_candidates"]
            if gene_filter:
                rows = [
                    r for r in rows
                    if r["symbol"].upper() == gene_filter
                    or any(p["symbol"].upper() == gene_filter for p in r["co_reaction_partners"])
                ]
            if proc_filter:
                rows = [r for r in rows if proc_filter in r["processes"]]
        elif view == "switchpoint_reactions":
            rows = data["switchpoint_reactions"]
            if gene_filter:
                rows = [
                    r for r in rows
                    if any(g.upper() == gene_filter for g in r["induces"] + r["inhibits"] + r["genage_only"])
                ]
        elif view == "process_bridges":
            rows = data["process_bridges"]
            if gene_filter:
                rows = [r for r in rows if any(g.upper() == gene_filter for g in r["genes"])]
            if proc_filter:
                rows = [r for r in rows if proc_filter in r["processes"][0] or proc_filter in r["processes"][1]]
        elif view == "causal_interactions":
            rows = data["causal_interactions"]
            if gene_filter:
                rows = [r for r in rows if r["from"].upper() == gene_filter or r["to"].upper() == gene_filter]
            if polarity_filter:
                rows = [r for r in rows if r["polarity"] == polarity_filter]
        elif view == "chemical_modulators":
            rows = data["chemical_modulators"]
            if gene_filter:
                rows = [r for r in rows if r["gene"].upper() == gene_filter]
            if polarity_filter:
                rows = [r for r in rows if r["polarity"] == polarity_filter]
            if drugage_only:
                rows = [r for r in rows if r["drugage"] is not None]
        elif view == "clinical_drugs":
            rows = data.get("clinical_drugs", [])
            if gene_filter:
                rows = [r for r in rows if any(t["symbol"].upper() == gene_filter for t in r["targets"])]
            if polarity_filter:
                rows = [r for r in rows if any(t["polarity"] == polarity_filter for t in r["targets"])]
            if drugage_only:
                rows = [r for r in rows if r["drugage"] is not None]
        else:
            raise ValueError(f"Unsupported view: {view}")
        return {"view": view, "total": len(rows), "sources": data["sources"], "rows": rows[:limit]}

    if name == "halo.targets":
        data, _ = cached_cross_source(DB)
        return filter_targets(
            data,
            q=str(args.get("q", "")),
            longevitymap=str(args.get("longevitymap", "")),
            cellage_effect=str(args.get("cellage_effect", "")),
            non_cancer_only=bool(args.get("non_cancer_only", False)),
            expression=str(args.get("expression", "")),
            senmayo=str(args.get("senmayo", "")),
            disease=str(args.get("disease", "")),
            process=str(args.get("process", "")),
            clinical_stage=str(args.get("clinical_stage", "")),
            non_essential_only=bool(args.get("non_essential_only", False)),
            no_safety_flags=bool(args.get("no_safety_flags", False)),
            exclude_cancer_drivers=bool(args.get("exclude_cancer_drivers", False)),
            has_hq_probe=bool(args.get("has_hq_probe", False)),
            compartment=str(args.get("compartment", "")),
            has_clinvar=bool(args.get("has_clinvar", False)),
            has_causal=bool(args.get("has_causal", False)),
            has_switchpoint=bool(args.get("has_switchpoint", False)),
            has_chemical=bool(args.get("has_chemical", False)),
            has_drugage=bool(args.get("has_drugage", False)),
            mouse_ko=str(args.get("mouse_ko", "")),
            organ=str(args.get("organ", "")),
            plasma=str(args.get("plasma", "")),
            trials=str(args.get("trials", "")),
            causal_genetics=str(args.get("causal_genetics", "")),
            moa=str(args.get("moa", "")),
            single_cell=str(args.get("single_cell", "")),
            structure=str(args.get("structure", "")),
            has_gendr=bool(args.get("has_gendr", False)),
            transcriptomics=str(args.get("transcriptomics", "")),
            methylation=str(args.get("methylation", "")),
            pqtl=str(args.get("pqtl", "")),
            perturbseq=str(args.get("perturbseq", "")),
            senepy=str(args.get("senepy", "")),
            interventions=str(args.get("interventions", "")),
            sc_immune=str(args.get("sc_immune", "")),
            aging_wave=str(args.get("aging_wave", "")),
            centenarian=str(args.get("centenarian", "")),
            chip=str(args.get("chip", "")),
            telomere=str(args.get("telomere", "")),
            muscle_sc=str(args.get("muscle_sc", "")),
            sasp_secretome=str(args.get("sasp_secretome", "")),
            brain_seaad=str(args.get("brain_seaad", "")),
            organ_sc=str(args.get("organ_sc", "")),
            dna_layer=str(args.get("dna_layer", "")),
            sort=str(args.get("sort", "layers")),
            limit=max(1, min(200, int(args.get("limit", 25)))),
            offset=0,
        )

    if name == "halo.causal_cascade":
        data, _ = cached_cross_source(DB)
        return causal_cascade(
            data,
            gene=str(args.get("gene", "")),
            compound=str(args.get("compound", "")),
            targets=str(args.get("targets", "")),
            action=str(args.get("action", "inhibit")),
            depth=int(args.get("depth", 2)),
            direct_only=bool(args.get("direct_only", False)),
        )

    if name == "halo.combo_cascade":
        data, _ = cached_cross_source(DB)
        return combination_cascade(
            data,
            a_gene=str(args.get("a_gene", "")),
            a_compound=str(args.get("a_compound", "")),
            a_targets=str(args.get("a_targets", "")),
            a_action=str(args.get("a_action", "inhibit")),
            b_gene=str(args.get("b_gene", "")),
            b_compound=str(args.get("b_compound", "")),
            b_targets=str(args.get("b_targets", "")),
            b_action=str(args.get("b_action", "inhibit")),
            depth=int(args.get("depth", 2)),
            direct_only=bool(args.get("direct_only", False)),
        )

    if name == "halo.screen_compounds":
        data, _ = cached_cross_source(DB)
        return screen_compounds(
            data,
            anchor_compound=str(args.get("anchor_compound", "")),
            exclude_shared_target=bool(args.get("exclude_shared_target", True)),
            drugage_only=bool(args.get("drugage_only", False)),
            hallmark=str(args.get("hallmark", "")),
            q=str(args.get("q", "")),
            sort=str(args.get("sort", "hallmarks")),
            depth=int(args.get("depth", 2)),
            limit=int(args.get("limit", 25)),
        )

    if name == "halo.hallmark_crosstalk":
        data, _ = cached_cross_source(DB)
        ct = hallmark_crosstalk(data)
        view = str(args.get("view", "matrix"))
        gene_filter = str(args.get("gene", "")).strip().upper()
        loop_type = str(args.get("loop_type", "")).strip()
        context_filter = str(args.get("context_match", "")).strip()
        limit = max(1, min(200, int(args.get("limit", 30))))
        if view == "matrix":
            return {"view": view, "summary": ct["summary"], "processes": ct["processes"], "rows": ct["matrix"][:limit]}
        if view == "feedback_loops":
            rows = ct["feedback_loops"]
            if gene_filter:
                rows = [r for r in rows if any(n.upper() == gene_filter for n in r["nodes"])]
            if loop_type:
                rows = [r for r in rows if r["loop_type"] == loop_type]
            return {"view": view, "total": len(rows), "summary": ct["summary"], "rows": rows[:limit]}
        if view == "causal_paradoxes":
            rows = ct["causal_paradoxes"]
            if gene_filter:
                rows = [r for r in rows if r["from"].upper() == gene_filter or r["to"].upper() == gene_filter]
            if context_filter:
                rows = [r for r in rows if r["context_match"] == context_filter]
            return {"view": view, "total": len(rows), "summary": ct["summary"], "rows": rows[:limit]}
        if view == "disease_proxies":
            pleio = ct["pleiotropic_disease_genes"]
            if gene_filter:
                pleio = [r for r in pleio if r["symbol"].upper() == gene_filter]
            return {
                "view": view,
                "summary": ct["summary"],
                "age_diseases": ct["age_diseases"],
                "disease_matrix": ct["disease_matrix"][:limit],
                "pleiotropic_disease_genes": pleio[:limit],
            }
        raise ValueError(f"Unsupported crosstalk view: {view}")

    if name == "halo.enrich_signature":
        raw_up = args.get("up_genes") or []
        raw_down = args.get("down_genes") or []
        up_list = [raw_up] if isinstance(raw_up, str) else [str(v) for v in raw_up]
        down_list = [raw_down] if isinstance(raw_down, str) else [str(v) for v in raw_down]
        if not up_list and not down_list:
            raise ValueError("up_genes or down_genes is required")
        return enrich_bidirectional_signature(entities, relations, up_list, down_list)

    if name == "halo.target_dossier":
        data, _ = cached_cross_source(DB)
        return build_target_dossier(data, str(args.get("gene", "")))

    if name == "halo.stress_test":
        data, _ = cached_cross_source(DB)
        res = stress_test_target(data, str(args.get("gene", "")), action=str(args.get("action", "inhibit")))
        if "error" in res:
            raise LookupError(res["error"])
        return res

    if name == "halo.organ_drug_balance":
        data, _ = cached_cross_source(DB)
        return organ_drug_balance(
            data,
            anchor=str(args.get("anchor", "")),
            organ=str(args.get("organ", "")),
            clinical_only=bool(args.get("clinical_only", False)),
            non_oncology_only=bool(args.get("non_oncology_only", False)),
            zero_aggravation=bool(args.get("zero_aggravation", False)),
            exclude_high_risk=bool(args.get("exclude_high_risk", False)),
            exclude_boxed_or_withdrawn=bool(args.get("exclude_boxed_or_withdrawn", False)),
            bbb_filter=str(args.get("bbb_filter", "")),
            limit=max(1, min(100, int(args.get("limit", 20)))),
        )

    if name == "halo.optimize_regimen":
        data, _ = cached_cross_source(DB)
        return optimize_aging_regimens(
            data,
            goal=str(args.get("goal", "whole_body")),
            approved_only=bool(args.get("approved_only", True)),
            non_oncology_only=bool(args.get("non_oncology_only", False)),
            exclude_boxed_or_withdrawn=bool(args.get("exclude_boxed_or_withdrawn", True)),
            limit=max(1, min(50, int(args.get("limit", 10)))),
        )

    if name == "halo.drug_scorecard":
        data, _ = cached_cross_source(DB)
        return build_drug_scorecard(data, str(args.get("compound", "")))

    if name == "halo.compare_drugs":
        data, _ = cached_cross_source(DB)
        return compare_drugs(data, str(args.get("a", "")), str(args.get("b", "")))

    if name == "halo.discovery_frontier":
        data, _ = cached_cross_source(DB)
        return compute_discovery_frontier(
            data,
            track=str(args.get("track", "all")),
            max_fails=int(args.get("max_fails", 0)),
            min_lines=int(args.get("min_lines", 3)),
            limit=int(args.get("limit", 30)),
        )

    if name == "halo.dna_planner":
        data, _ = cached_cross_source(DB)
        return compute_dna_plan(
            data,
            profile=str(args.get("profile", "")),
            regime=str(args.get("regime", "")),
            aav_fit=str(args.get("aav_fit", "")),
            dna_crew=str(args.get("dna_crew", "")),
            progeroid_only=bool(args.get("progeroid_only", False)),
            mtdna_only=bool(args.get("mtdna_only", False)),
            somatic_only=bool(args.get("somatic_only", False)),
            somatic_tissue=str(args.get("somatic_tissue", "")),
            base_editable_only=bool(args.get("base_editable_only", False)),
            promoter_cpg_only=bool(args.get("promoter_cpg_only", False)),
            reprogramming_only=bool(args.get("reprogramming_only", False)),
            consensus_reset_only=bool(args.get("consensus_reset_only", False)),
            mammal_evo=str(args.get("mammal_evo", "")),
            q=str(args.get("q", "")),
            limit=max(1, min(200, int(args.get("limit", 30)))),
        )

    if name == "halo.dna_locus":
        sym = str(args.get("symbol", "")).strip()
        if not sym:
            raise ValueError("symbol is required")
        loci = dna_loci_index()
        hit = next((k for k in loci if k.upper() == sym.upper()), None)
        if not hit:
            raise LookupError(f"Unknown HALO gene symbol: {sym}")
        data, _ = cached_cross_source(DB)
        prof = next((p for p in (data.get("gene_profiles") or {}).values() if p["symbol"].upper() == hit.upper()), None)
        return {
            "symbol": hit,
            **loci[hit],
            "pan_tissue_somatic": (prof or {}).get("pan_tissue_somatic") or [],
        }

    if name == "halo.export":
        fmt = str(args.get("format", "json"))
        if fmt not in EXPORT_FORMATS:
            raise ValueError(f"Unsupported format: {fmt}")
        return export_graph(entities, relations, fmt)

    raise KeyError(f"Unknown tool: {name}")


def handle_request(message: dict[str, Any]) -> dict[str, Any] | None:
    """Process a single JSON-RPC 2.0 MCP message and return a response (or None for notifications)."""
    method = message.get("method")
    req_id = message.get("id")
    if method == "notifications/initialized" or req_id is None:
        return None
    if method == "initialize":
        return {
            "jsonrpc": "2.0",
            "id": req_id,
            "result": {
                "protocolVersion": PROTOCOL_VERSION,
                "capabilities": {"tools": {}},
                "serverInfo": SERVER_INFO,
            },
        }
    if method == "ping":
        return {"jsonrpc": "2.0", "id": req_id, "result": {}}
    if method == "tools/list":
        return {"jsonrpc": "2.0", "id": req_id, "result": {"tools": TOOLS}}
    if method == "tools/call":
        params = message.get("params") or {}
        tool_name = params.get("name", "")
        arguments = params.get("arguments") or {}
        try:
            payload = call_tool(tool_name, arguments)
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "result": {
                    "content": [{"type": "text", "text": json.dumps(payload, ensure_ascii=False)}],
                    "structuredContent": payload,
                    "isError": False,
                },
            }
        except (KeyError, LookupError, ValueError) as exc:
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "result": {
                    "content": [{"type": "text", "text": str(exc)}],
                    "isError": True,
                },
            }
    return {
        "jsonrpc": "2.0",
        "id": req_id,
        "error": {"code": -32601, "message": f"Method not found: {method}"},
    }


def serve_stdio(stdin=None, stdout=None) -> None:
    """Run the line-delimited JSON-RPC stdio transport."""
    inp = stdin or sys.stdin
    out = stdout or sys.stdout
    for line in inp:
        text = line.strip()
        if not text:
            continue
        try:
            message = json.loads(text)
        except json.JSONDecodeError as exc:
            resp = {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": str(exc)}}
        else:
            resp = handle_request(message)
        if resp is not None:
            out.write(json.dumps(resp, ensure_ascii=False) + "\n")
            out.flush()


if __name__ == "__main__":
    serve_stdio()
