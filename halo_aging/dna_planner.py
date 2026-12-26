"""Pure-stdlib HALO DNA & Genome Profile engine.

Summarizes GRCh38 coordinates, coding-DNA vector capacity, DNA maintenance
crews, premature-aging syndromes, nuclear mtDNA genetics, normal-tissue
somatic mutations, human cell-reset consensus, and comparative mammal evolution
across all 1,060 HALO genes using strictly factual, non-prescriptive labels.
"""
from __future__ import annotations

PROFILE_META = {
    "variant_locus": {
        "label": "Human variant locus",
        "description": "Mapped human longevity, telomere, or mtDNA genetic locus",
        "tone": "accent",
    },
    "repair_protective": {
        "label": "Repair / protective",
        "description": "DNA repair crew, mtDNA biogenesis, progeroid gene, protective SMR, or centenarian preserved",
        "tone": "good",
    },
    "age_elevated": {
        "label": "Age-elevated / SASP",
        "description": "Aging-upward plasma, core SASP, universal senescence, or damaging SMR",
        "tone": "info",
    },
    "constrained_somatic": {
        "label": "Constrained / somatic",
        "description": "Essential gene, cancer driver, LOEUF < 0.35, or somatic tissue mutations",
        "tone": "warn",
    },
    "grch38_mapped": {
        "label": "GRCh38 mapped",
        "description": "Coordinates and coding size mapped on GRCh38",
        "tone": "neutral",
    },
}

AAV_FIT_LABELS = {
    "single_aav": "Single AAV (<=3.3 kb)",
    "tight_single_aav": "Tight single AAV (3.3-4.0 kb)",
    "dual_aav_or_mrna": "Dual AAV / mRNA (4.0-7.5 kb)",
    "crispr_only": ">7.5 kb (exceeds AAV)",
    "ncrna_compact": "Compact ncRNA",
    "unknown": "Size unmapped",
}

DNA_CREW_LABELS = {
    "double_strand_break": "Double-strand break repair",
    "nucleotide_excision": "Nucleotide excision repair (NER)",
    "base_excision": "Base excision repair (BER)",
    "damage_bypass_checkpoint": "Damage checkpoint & bypass",
    "mismatch_and_crosslink": "Mismatch & crosslink repair",
    "chromatin_remodeling": "Chromatin remodeling",
    "telomere_maintenance": "Telomere maintenance",
    "mitochondrial_biogenesis": "Mitochondrial biogenesis",
}

SOMATIC_TISSUE_LABELS = {
    "blood": "Blood (CHIP / HSCs)",
    "oral_epithelium": "Oral epithelium",
    "esophagus": "Esophagus",
    "stomach": "Stomach lining",
    "bladder": "Bladder urothelium",
    "male_germline": "Male germline (sperm)",
}


def plan_gene_dna(entrez: str, prof: dict) -> dict:
    """Build a deterministic, factual DNA and genome evidence profile for one HALO gene."""
    sym = prof["symbol"]
    gid = prof["id"]
    dna = prof.get("dna_arch") or {}
    loc_sum = prof.get("dna_locus_summary") or {}
    clin = prof.get("clinical") or {}
    cg = prof.get("causal_genetics") or {}
    lm = prof.get("longevitymap") or {}
    tg = prof.get("telomere_genetics") or {}
    chip = prof.get("chip") or {}
    stis = prof.get("somatic_tissue") or {}
    pan_som = list(prof.get("pan_tissue_somatic") or [])
    mtdna = prof.get("mtdna_genetics") or {}
    trep = prof.get("transient_reprogramming") or {}
    hiv = prof.get("human_interventions") or {}
    mevo = prof.get("mammal_evolution") or {}
    ep = prof.get("epigenetic_methylation") or {}
    ps = prof.get("perturbseq") or {}
    pb = prof.get("plasma_biomarker") or {}
    cp = prof.get("centenarian_proteome") or {}
    sasp = prof.get("sasp_secretome") or {}
    sp = prof.get("senepy") or {}
    gr = prof.get("genomic_regime") or {}
    epi_guide_count = int(prof.get("epigenetic_guide_count") or 0)

    aav_fit = dna.get("aav_fit") or "unknown"
    cds_bp = dna.get("cds_bp")
    chrom = dna.get("chromosome") or ""
    start_bp = dna.get("start_bp")
    end_bp = dna.get("end_bp")
    strand = dna.get("strand") or ""
    locus = f"chr{chrom}:{start_bp:,}-{end_bp:,} ({strand})" if chrom and start_bp and end_bp else ""

    loeuf = clin.get("gnomad_loeuf")
    is_essential = bool(clin.get("is_essential"))
    is_cancer = bool(clin.get("is_cancer_driver"))
    chip_carriers = int(chip.get("somatic_carriers") or 0)
    stomach_donors = int(stis.get("donor_count") or 0)
    stomach_muts = int(stis.get("somatic_mut_count") or 0)
    somatic_tissues = [str(x["tissue"]) for x in pan_som if x.get("tissue")]
    somatic_pos_tissues = [str(x["tissue"]) for x in pan_som if x.get("positively_selected")]
    extra_pos_tissues = [t for t in somatic_pos_tissues if t not in ("blood", "stomach")]
    clinvar_path_total = int(loc_sum.get("clinvar_path_total") or 0)
    clinvar_abe = int(loc_sum.get("clinvar_abe") or 0)
    clinvar_cbe = int(loc_sum.get("clinvar_cbe") or 0)
    clinvar_prime = int(loc_sum.get("clinvar_prime") or 0)
    clinvar_structural = int(loc_sum.get("clinvar_structural") or 0)
    longevity_variant_count = int(loc_sum.get("longevity_variants") or 0)
    aging_cpg_count = int(loc_sum.get("aging_cpgs") or 0)
    promoter_cpg_count = int(loc_sum.get("promoter_cpgs") or 0)
    exon_count = int(loc_sum.get("exon_count") or 0)
    progeroid = list(dna.get("progeroid_syndromes") or [])
    sasp_inducer = bool(ps and (int(ps.get("senmayo_up") or 0) - int(ps.get("senmayo_down") or 0)) >= 3)

    safety_context: list[str] = []
    if is_essential:
        safety_context.append("DepMap essential gene")
    if is_cancer:
        safety_context.append("IntOGen cancer driver")
    if loeuf is not None and loeuf < 0.35:
        safety_context.append(f"gnomAD LOEUF {loeuf:.2f}")
    if chip_carriers > 0:
        safety_context.append(f"Blood CHIP ({chip_carriers:,} UKB carriers)")
    if stomach_donors >= 2:
        safety_context.append(f"Stomach somatic ({stomach_muts} muts, {stomach_donors} donors)")
    if len(somatic_tissues) >= 2:
        t_names = ", ".join(SOMATIC_TISSUE_LABELS.get(t, t).split(" (")[0].lower() for t in somatic_tissues)
        safety_context.append(f"Pan-tissue somatic clones ({len(somatic_tissues)} tissues: {t_names})")
    elif extra_pos_tissues:
        t_names = ", ".join(SOMATIC_TISSUE_LABELS.get(t, t).split(" (")[0].lower() for t in extra_pos_tissues)
        safety_context.append(f"Normal-tissue positive selection ({t_names})")
    if progeroid:
        safety_context.append(f"ClinVar: {progeroid[0]}")
    if tg.get("pleiotropy_flag") == "cancer_lengthening_risk":
        safety_context.append("Telomere cancer pleiotropy (Codd 2021)")
    elif tg.get("pleiotropy_flag") == "attrition_cad_fibrosis_risk":
        safety_context.append("Telomere shortening pleiotropy (Codd 2021)")
    if sasp_inducer:
        safety_context.append("Perturb-seq SASP increase")
    if (clin.get("safety_liability_count") or 0) > 0:
        safety_context.append(f"Open Targets safety flags ({clin['safety_liability_count']})")

    high_constraint_or_somatic = bool(
        is_cancer or is_essential or chip_carriers >= 5 or stomach_donors >= 3 or len(somatic_pos_tissues) >= 2
    )
    has_variant_locus = bool(
        (lm.get("significant") or 0) >= 1
        or tg.get("causal_prioritized")
        or tg.get("rare_lof_sig") == "bonferroni"
        or mtdna.get("in_chong_gwas")
        or mtdna.get("in_gupta_heteroplasmy")
        or (mtdna.get("in_chong_exwas") and mtdna.get("exwas_p") is not None and mtdna["exwas_p"] < 1e-4)
    )

    age_elevated_facts: list[str] = []
    if cg.get("smr_direction") == "damaging_higher_expr":
        age_elevated_facts.append("SMR damaging higher expression (Timmers 2020)")
    if pb.get("direction") == "increases":
        age_elevated_facts.append("Rises in aging plasma")
    if sasp.get("core_sasp_3inducers"):
        age_elevated_facts.append("Core SASP secretome")
    if sp.get("universal_human"):
        age_elevated_facts.append("Universal SenePy marker")
    if prof.get("cellage_effect") == "Induces" and prof.get("cellage_cancer") == "No":
        age_elevated_facts.append("Induces non-cancer senescence")

    repair_protective_facts: list[str] = []
    if progeroid:
        repair_protective_facts.append(f"{progeroid[0]} (ClinVar)")
    if cg.get("smr_direction") == "protective_higher_expr":
        repair_protective_facts.append("SMR protective higher expression (Timmers 2020)")
    if dna.get("is_dna_repair"):
        repair_protective_facts.append("DNA repair crew (Reactome 98)")
    if dna.get("is_mito_biogenesis"):
        repair_protective_facts.append("Mitochondrial biogenesis")
    if cp.get("centenarian_class") == "youth_preserved":
        repair_protective_facts.append("Centenarian youth-preserved (SWISS100)")
    if pb.get("direction") == "decreases":
        repair_protective_facts.append("Declines in aging plasma")
    if mevo.get("dir_3l") == "constrained" or mevo.get("dir_ell") == "constrained":
        repair_protective_facts.append("Constrained across 61 mammals")
    if prof.get("cellage_effect") == "Inhibits" and prof.get("cellage_cancer") == "No":
        repair_protective_facts.append("Inhibits non-cancer senescence")

    if high_constraint_or_somatic and not progeroid:
        dna_profile = "constrained_somatic"
    elif has_variant_locus:
        dna_profile = "variant_locus"
    elif repair_protective_facts and len(repair_protective_facts) >= len(age_elevated_facts):
        dna_profile = "repair_protective"
    elif age_elevated_facts:
        dna_profile = "age_elevated"
    elif loeuf is not None and loeuf < 0.35:
        dna_profile = "constrained_somatic"
    else:
        dna_profile = "grch38_mapped"

    consensus_reset = bool(trep and hiv.get("mptr_state"))
    dna_evidence_tags: list[str] = []
    if dna.get("is_dna_repair"):
        dna_evidence_tags.append("DNA repair")
    if dna.get("is_chromatin"):
        dna_evidence_tags.append("Chromatin")
    if dna.get("is_telomere_crew") or tg:
        dna_evidence_tags.append("Telomere")
    if dna.get("is_mito_biogenesis") or mtdna:
        dna_evidence_tags.append("mtDNA")
    if progeroid:
        dna_evidence_tags.append("Progeroid syndrome")
    if consensus_reset:
        dna_evidence_tags.append("Consensus cell reset")
    elif trep:
        dna_evidence_tags.append("Sarkar 2020 reset")
    elif hiv.get("mptr_state"):
        dna_evidence_tags.append("Gill 2022 reset")
    if ep and ((ep.get("mortality_cpgs") or 0) > 0 or ep.get("horvath_cpgs") or (ep.get("cage_clock_count") or 0) > 0):
        dna_evidence_tags.append("DNAm clock / mortality")
    if promoter_cpg_count > 0:
        dna_evidence_tags.append(f"Promoter aging CpGs ({promoter_cpg_count})")
    if clinvar_abe + clinvar_cbe > 0:
        dna_evidence_tags.append(f"ClinVar base-editable ({clinvar_abe + clinvar_cbe:,})")
    if len(somatic_tissues) >= 2:
        dna_evidence_tags.append(f"Pan-tissue somatic ({len(somatic_tissues)} tissues)")
    elif chip_carriers > 0 or stomach_muts > 0 or len(somatic_tissues) == 1:
        dna_evidence_tags.append("Somatic mutations")
    if mevo:
        lbl = "Mammal constrained" if mevo.get("evolution_class") == "constrained_long_lived" else (
            "Mammal accelerated" if mevo.get("evolution_class") == "accelerated_long_lived" else "Mammal dual longevity"
        )
        dna_evidence_tags.append(lbl)
    if (lm.get("significant") or 0) >= 1:
        dna_evidence_tags.append(f"LongevityMap ({lm['significant']} sig)")

    # Build a crisp, factual 1-line evidence summary (zero commands)
    summary_bits: list[str] = []
    if progeroid:
        summary_bits.append(progeroid[0])
    if (lm.get("significant") or 0) >= 1:
        summary_bits.append(f"{lm['significant']} LongevityMap study(ies)")
    if tg.get("causal_prioritized") or tg.get("rare_lof_sig") == "bonferroni":
        summary_bits.append("Causal telomere locus (Codd 2021)")
    if mtdna:
        summary_bits.append("UKB mtDNA control")
    if dna.get("is_dna_repair"):
        summary_bits.append("DNA repair crew")
    elif dna.get("is_mito_biogenesis"):
        summary_bits.append("mtDNA biogenesis")
    if consensus_reset:
        summary_bits.append("Consensus cell reset (Sarkar + Gill)")
    if chip_carriers > 0:
        summary_bits.append(f"Blood CHIP ({chip_carriers:,} carriers)")
    if stomach_donors >= 2:
        summary_bits.append(f"Stomach somatic ({stomach_donors} donors)")
    if not summary_bits:
        if repair_protective_facts:
            summary_bits.append(repair_protective_facts[0])
        elif age_elevated_facts:
            summary_bits.append(age_elevated_facts[0])
        elif is_cancer:
            summary_bits.append("IntOGen cancer driver")
        elif is_essential:
            summary_bits.append("DepMap essential gene")
        elif loeuf is not None and loeuf < 0.35:
            summary_bits.append(f"gnomAD LOEUF {loeuf:.2f}")
        else:
            summary_bits.append("GRCh38 coordinates and coding size mapped")
    evidence_summary = "; ".join(summary_bits[:3])

    sc_organs = list(prof.get("sc_organs") or [])

    return {
        "entrez": entrez,
        "id": gid,
        "symbol": sym,
        "chromosome": chrom,
        "locus": locus,
        "biotype": dna.get("biotype") or "",
        "canonical_transcript": dna.get("canonical_transcript") or "",
        "protein_aa": dna.get("protein_aa"),
        "cds_bp": cds_bp,
        "aav_fit": aav_fit,
        "aav_fit_label": AAV_FIT_LABELS.get(aav_fit, aav_fit),
        "dna_profile": dna_profile,
        "profile_label": PROFILE_META[dna_profile]["label"],
        "profile_tone": PROFILE_META[dna_profile]["tone"],
        "evidence_summary": evidence_summary,
        "safety_context": safety_context,
        "safety_flag_count": len(safety_context),
        "dna_crews": list(dna.get("dna_crews") or []),
        "is_dna_repair": bool(dna.get("is_dna_repair")),
        "is_chromatin": bool(dna.get("is_chromatin")),
        "is_telomere_crew": bool(dna.get("is_telomere_crew")),
        "is_mito_biogenesis": bool(dna.get("is_mito_biogenesis")),
        "progeroid_syndromes": progeroid,
        "mtdna_effect": mtdna.get("mtdna_effect") if mtdna else None,
        "mtdna_exwas_p": mtdna.get("exwas_p") if mtdna else None,
        "mtdna_gwas_p": mtdna.get("gwas_p") if mtdna else None,
        "somatic_stomach_muts": stomach_muts,
        "somatic_stomach_donors": stomach_donors,
        "chip_somatic_carriers": chip_carriers,
        "somatic_tissues": somatic_tissues,
        "somatic_pos_tissues": somatic_pos_tissues,
        "somatic_tissue_count": len(somatic_tissues),
        "exon_count": exon_count,
        "clinvar_path_total": clinvar_path_total,
        "clinvar_abe": clinvar_abe,
        "clinvar_cbe": clinvar_cbe,
        "clinvar_prime": clinvar_prime,
        "clinvar_structural": clinvar_structural,
        "longevity_variant_count": longevity_variant_count,
        "aging_cpg_count": aging_cpg_count,
        "promoter_cpg_count": promoter_cpg_count,
        "sarkar_cell_types": list(trep.get("cell_types") or []) if trep else [],
        "sarkar_direction": trep.get("reprog_direction") if trep else None,
        "gill_mptr_state": hiv.get("mptr_state"),
        "consensus_cell_reset": consensus_reset,
        "mammal_evolution_class": mevo.get("evolution_class") if mevo else None,
        "mammal_min_p": mevo.get("min_p") if mevo else None,
        "mortality_cpgs": int(ep.get("mortality_cpgs") or 0) if ep else 0,
        "longevitymap_sig": int(lm.get("significant") or 0) if lm else 0,
        "smr_direction": cg.get("smr_direction"),
        "sc_organs": sc_organs,
        "sc_organ_count": len(sc_organs),
        "dna_evidence_tags": dna_evidence_tags,
        "dna_signal_count": len(dna_evidence_tags),
        "layer_count": int(prof.get("layer_count") or 0),
        "genomic_regime": gr.get("regime") or "peripheral",
        "genomic_regime_label": gr.get("regime_label") or gr.get("regime") or "peripheral",
        "uncapped_ccre_count": int(gr.get("ccre_uncapped") or 0),
        "ccre_per_10kb": gr.get("ccre_density_10kb"),
        "rejuvenation_priority": int(gr.get("score") or 0),
        "epigenetic_guide_count": epi_guide_count,
        "clean_organ_enhancers": list(prof.get("clean_organ_enhancers") or []),
    }


def compute_dna_plan(
    payload: dict,
    *,
    profile: str = "",
    regime: str = "",
    aav_fit: str = "",
    dna_crew: str = "",
    progeroid_only: bool = False,
    mtdna_only: bool = False,
    somatic_only: bool = False,
    somatic_tissue: str = "",
    base_editable_only: bool = False,
    promoter_cpg_only: bool = False,
    reprogramming_only: bool = False,
    consensus_reset_only: bool = False,
    organ_enhancer: str = "",
    mammal_evo: str = "",
    q: str = "",
    limit: int = 50,
    offset: int = 0,
) -> dict:
    """Compute and filter HALO's DNA & genome profiles across all 1,060 atlas genes."""
    norm_profile = (profile or "").strip().lower()
    if norm_profile and norm_profile not in PROFILE_META:
        raise ValueError(f"profile must be one of: {', '.join(PROFILE_META)}")
    norm_regime = (regime or "").strip().lower()
    valid_regimes = ("locked_clonal", "essential_hub", "safe_editable", "peripheral")
    if norm_regime and norm_regime not in valid_regimes:
        raise ValueError(f"regime must be one of: {', '.join(valid_regimes)}")
    norm_aav = (aav_fit or "").strip().lower()
    if norm_aav and norm_aav not in AAV_FIT_LABELS:
        raise ValueError(f"aav_fit must be one of: {', '.join(AAV_FIT_LABELS)}")
    norm_crew = (dna_crew or "").strip().lower()
    if norm_crew and norm_crew not in DNA_CREW_LABELS and norm_crew != "any_repair":
        raise ValueError(f"dna_crew must be one of: any_repair, {', '.join(DNA_CREW_LABELS)}")
    norm_som = (somatic_tissue or "").strip().lower()
    valid_som = ("any", "multi_tissue", *SOMATIC_TISSUE_LABELS)
    if norm_som and norm_som not in valid_som:
        raise ValueError(f"somatic_tissue must be one of: {', '.join(valid_som)}")
    norm_evo = (mammal_evo or "").strip().lower()
    if norm_evo and norm_evo not in ("any", "constrained_long_lived", "accelerated_long_lived", "dual_longevity_signal"):
        raise ValueError("mammal_evo must be one of: any, constrained_long_lived, accelerated_long_lived, dual_longevity_signal")
    norm_org_enh = (organ_enhancer or "").strip().lower()
    valid_org_enh = ("any", "brain", "heart", "muscle", "adipose", "skin", "immune", "liver")
    if norm_org_enh and norm_org_enh not in valid_org_enh:
        raise ValueError(f"organ_enhancer must be one of: {', '.join(valid_org_enh)}")

    profiles = payload.get("gene_profiles") or {}
    all_plans = [plan_gene_dna(ent, prof) for ent, prof in profiles.items()]

    profile_counts = {k: 0 for k in PROFILE_META}
    regime_counts = {k: 0 for k in valid_regimes}
    aav_counts = {k: 0 for k in AAV_FIT_LABELS}
    for row in all_plans:
        profile_counts[row["dna_profile"]] += 1
        regime_counts[row["genomic_regime"]] = regime_counts.get(row["genomic_regime"], 0) + 1
        aav_counts[row["aav_fit"]] = aav_counts.get(row["aav_fit"], 0) + 1

    needle = (q or "").strip().casefold()
    filtered: list[dict] = []
    for row in all_plans:
        if norm_profile and row["dna_profile"] != norm_profile:
            continue
        if norm_regime and row["genomic_regime"] != norm_regime:
            continue
        if norm_aav and row["aav_fit"] != norm_aav:
            continue
        if norm_crew == "any_repair" and not row["is_dna_repair"]:
            continue
        if norm_crew and norm_crew != "any_repair" and norm_crew not in row["dna_crews"]:
            continue
        if progeroid_only and not row["progeroid_syndromes"]:
            continue
        if mtdna_only and not (row["mtdna_effect"] or row["is_mito_biogenesis"]):
            continue
        if somatic_only and not (row["somatic_tissue_count"] > 0 or row["somatic_stomach_muts"] > 0 or row["chip_somatic_carriers"] > 0):
            continue
        if norm_som == "any" and row["somatic_tissue_count"] == 0:
            continue
        if norm_som == "multi_tissue" and row["somatic_tissue_count"] < 2:
            continue
        if norm_som and norm_som not in ("any", "multi_tissue") and norm_som not in row["somatic_tissues"]:
            continue
        if base_editable_only and (row["clinvar_abe"] + row["clinvar_cbe"]) == 0:
            continue
        if promoter_cpg_only and row["promoter_cpg_count"] == 0:
            continue
        if reprogramming_only and not (row["sarkar_cell_types"] or row["gill_mptr_state"]):
            continue
        if consensus_reset_only and not row["consensus_cell_reset"]:
            continue
        if norm_org_enh == "any" and not row["clean_organ_enhancers"]:
            continue
        if norm_org_enh and norm_org_enh != "any" and norm_org_enh not in row["clean_organ_enhancers"]:
            continue
        if norm_evo == "any" and not row["mammal_evolution_class"]:
            continue
        if norm_evo and norm_evo != "any" and row["mammal_evolution_class"] != norm_evo:
            continue
        if needle and not any(
            needle in str(val).casefold()
            for val in (
                row["symbol"],
                row["entrez"],
                row["locus"],
                row["aav_fit_label"],
                row["evidence_summary"],
                *row["progeroid_syndromes"],
                *row["dna_evidence_tags"],
            )
        ):
            continue
        filtered.append(row)

    profile_order = {
        "variant_locus": 0,
        "repair_protective": 1,
        "age_elevated": 2,
        "constrained_somatic": 3,
        "grch38_mapped": 4,
    }
    filtered.sort(
        key=lambda r: (
            -r["dna_signal_count"],
            profile_order.get(r["dna_profile"], 9),
            -r["sc_organ_count"],
            -r["layer_count"],
            r["symbol"],
        )
    )

    lim = max(1, min(200, int(limit)))
    off = max(0, int(offset))

    return {
        "summary": {
            "total_genes": len(all_plans),
            "matched_genes": len(filtered),
            "profile_counts": profile_counts,
            "regime_counts": regime_counts,
            "aav_counts": aav_counts,
            "dna_repair_genes": sum(1 for r in all_plans if r["is_dna_repair"]),
            "chromatin_genes": sum(1 for r in all_plans if r["is_chromatin"]),
            "progeroid_genes": sum(1 for r in all_plans if r["progeroid_syndromes"]),
            "mtdna_genes": sum(1 for r in all_plans if r["mtdna_effect"] or r["is_mito_biogenesis"]),
            "somatic_tissue_genes": sum(1 for r in all_plans if r["somatic_stomach_muts"] > 0),
            "pan_tissue_somatic_genes": sum(1 for r in all_plans if r["somatic_tissue_count"] > 0),
            "multi_tissue_somatic_genes": sum(1 for r in all_plans if r["somatic_tissue_count"] >= 2),
            "somatic_tissues_profiled": len(SOMATIC_TISSUE_LABELS),
            "base_editable_clinvar_genes": sum(1 for r in all_plans if (r["clinvar_abe"] + r["clinvar_cbe"]) > 0),
            "promoter_cpg_genes": sum(1 for r in all_plans if r["promoter_cpg_count"] > 0),
            "consensus_reset_genes": sum(1 for r in all_plans if r["consensus_cell_reset"]),
            "mammal_evolution_genes": sum(1 for r in all_plans if r["mammal_evolution_class"]),
            "mammal_somatic_species": len(payload.get("mammal_somatic_rates") or []),
        },
        "mammal_somatic_rates": payload.get("mammal_somatic_rates") or [],
        "total": len(filtered),
        "limit": lim,
        "offset": off,
        "rows": filtered[off : off + lim],
    }


def dna_plan_markdown(result: dict, *, title: str = "HALO DNA & Genome Report") -> str:
    """Format a compute_dna_plan() response as Markdown."""
    s = result["summary"]
    pc = s["profile_counts"]
    lines = [
        f"# {title}",
        "",
        f"Matched **{result['total']:,}** of **{s['total_genes']:,}** HALO human aging genes.",
        "",
        "## Atlas DNA Summary",
        f"- Human variant locus: **{pc.get('variant_locus', 0)}**",
        f"- Repair / protective: **{pc.get('repair_protective', 0)}**",
        f"- Age-elevated / SASP: **{pc.get('age_elevated', 0)}**",
        f"- Constrained / somatic: **{pc.get('constrained_somatic', 0)}**",
        f"- GRCh38 mapped baseline: **{pc.get('grch38_mapped', 0)}**",
        f"- Single AAV coding size (<=3.3 kb): **{s['aav_counts'].get('single_aav', 0)} / {s['total_genes']}**",
        "",
        "## Gene Profiles",
        "",
        "| Gene | GRCh38 Locus | Coding DNA | AAV Capacity | Evidence Profile | Key Evidence | Safety Context |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in result["rows"]:
        cds = f"{r['cds_bp']:,} bp" if r["cds_bp"] else "ncRNA"
        safety = "; ".join(r["safety_context"][:2]) or "-"
        lines.append(
            f"| **{r['symbol']}** | {r['locus'] or '-'} | {cds} | {r['aav_fit_label']} | {r['profile_label']} | {r['evidence_summary']} | {safety} |"
        )
    lines.append("")
    lines.append(
        "> Research use only. Every coordinate, coding size, repair crew, somatic mutation count, and constraint metric "
        "is compiled directly from HALO's pinned open-license datasets."
    )
    return "\n".join(lines) + "\n"
