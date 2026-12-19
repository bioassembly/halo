"""Pure-stdlib HALO DNA Editing & Gene Therapy Planner.

Turns HALO's human aging atlas and 6 pinned DNA source-code layers into
transparent, plain-English gene-editing, gene-delivery, and safety guidance
without LLM hallucinations.
"""
from __future__ import annotations

ACTION_META = {
    "boost_aav_or_crispra": {
        "label": "Boost / restore gene",
        "plain_english": "Add a healthy copy or gently turn up this gene",
        "tone": "good",
    },
    "silence_crispri": {
        "label": "Turn down (CRISPRi)",
        "plain_english": "Dial down an overactive aging gene without cutting DNA",
        "tone": "info",
    },
    "base_or_prime_edit": {
        "label": "Rewrite DNA letter",
        "plain_english": "Use base or prime editing to swap in a protective human version",
        "tone": "accent",
    },
    "do_not_knock_out": {
        "label": "High-risk: do not break",
        "plain_english": "Essential cell gene, cancer driver, or mutates in aging tissues",
        "tone": "danger",
    },
    "research_needed": {
        "label": "Needs human direction",
        "plain_english": "DNA size and safety are mapped, but human causal direction is still open",
        "tone": "neutral",
    },
}

AAV_FIT_LABELS = {
    "single_aav": "Fits one AAV (<=3.3 kb)",
    "tight_single_aav": "Tight single AAV (3.3-4.0 kb)",
    "dual_aav_or_mrna": "Needs dual AAV or mRNA (4.0-7.5 kb)",
    "crispr_only": "Too large for AAV (>7.5 kb, use CRISPRa/i)",
    "ncrna_compact": "Compact non-coding RNA (fits one AAV)",
    "unknown": "Size pending",
}

DNA_CREW_LABELS = {
    "double_strand_break": "Double-strand DNA break repair",
    "nucleotide_excision": "Bulky DNA damage repair (NER)",
    "base_excision": "Single-letter DNA repair (BER)",
    "damage_bypass_checkpoint": "DNA damage alarm & bypass",
    "mismatch_and_crosslink": "Mismatch & crosslink repair",
    "chromatin_remodeling": "DNA packaging & chromatin",
    "telomere_maintenance": "Chromosome cap (telomere) crew",
    "mitochondrial_biogenesis": "Cell battery (mtDNA) builder",
}


def _delivery_tool(action: str, aav_fit: str) -> str:
    if action == "do_not_knock_out":
        return "Safety guard: do not cut or knock out directly"
    if action == "base_or_prime_edit":
        return "Base or prime editing (exact DNA letter rewrite)"
    if action == "silence_crispri":
        return "CRISPRi or epigenetic off-switch (no DNA cuts)"
    if action == "boost_aav_or_crispra":
        if aav_fit == "single_aav":
            return "Single AAV gene delivery (fits easily, <=3.3 kb)"
        if aav_fit == "tight_single_aav":
            return "Tight single AAV (needs compact promoter, 3.3-4.0 kb)"
        if aav_fit == "dual_aav_or_mrna":
            return "Dual AAV or LNP-mRNA delivery (4.0-7.5 kb)"
        if aav_fit == "crispr_only":
            return "CRISPRa gene booster (too large for AAV, >7.5 kb)"
        if aav_fit == "ncrna_compact":
            return "Compact RNA or single AAV delivery"
        return "CRISPRa gene booster or LNP-mRNA delivery"
    if aav_fit == "single_aav":
        return "Fits single AAV (confirm human direction first)"
    if aav_fit == "tight_single_aav":
        return "Tight single AAV (confirm human direction first)"
    if aav_fit == "dual_aav_or_mrna":
        return "Dual AAV or mRNA size (confirm human direction first)"
    return "CRISPRa/i size (confirm human direction first)"


def plan_gene_dna(entrez: str, prof: dict) -> dict:
    """Compute a deterministic plain-English DNA editing & delivery plan for one HALO gene."""
    sym = prof["symbol"]
    gid = prof["id"]
    dna = prof.get("dna_arch") or {}
    clin = prof.get("clinical") or {}
    cg = prof.get("causal_genetics") or {}
    lm = prof.get("longevitymap") or {}
    tg = prof.get("telomere_genetics") or {}
    chip = prof.get("chip") or {}
    stis = prof.get("somatic_tissue") or {}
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
    progeroid = list(dna.get("progeroid_syndromes") or [])
    sasp_inducer = bool(ps and (int(ps.get("senmayo_up") or 0) - int(ps.get("senmayo_down") or 0)) >= 3)

    safety_guards: list[str] = []
    if is_essential:
        safety_guards.append("Essential cell survival gene (DepMap)")
    if is_cancer:
        safety_guards.append("Human cancer driver (do not knock out)")
    if loeuf is not None and loeuf < 0.35:
        safety_guards.append(f"Intolerant to breaking in humans (gnomAD LOEUF {loeuf:.2f})")
    if chip_carriers > 0:
        safety_guards.append(f"Mutates in aging human blood (CHIP: {chip_carriers:,} UKB carriers)")
    if stomach_donors >= 2:
        safety_guards.append(f"Mutates in normal aging stomach ({stomach_muts} muts across {stomach_donors} donors)")
    if progeroid:
        safety_guards.append(f"Premature-aging / DNA-instability syndrome ({progeroid[0]})")
    if tg.get("pleiotropy_flag") == "cancer_lengthening_risk":
        safety_guards.append("Telomere cancer-risk trade-off (Codd 2021)")
    elif tg.get("pleiotropy_flag") == "attrition_cad_fibrosis_risk":
        safety_guards.append("Telomere shortening & heart/fibrosis trade-off (Codd 2021)")
    if sasp_inducer:
        safety_guards.append("Knockdown triggers inflammatory SASP in human cells (Perturb-seq)")
    if (clin.get("safety_liability_count") or 0) > 0:
        safety_guards.append(f"Open Targets clinical safety flags ({clin['safety_liability_count']})")

    high_risk_somatic_or_cancer = bool(is_cancer or chip_carriers >= 5 or stomach_donors >= 3)
    has_variant_anchor = bool(
        (lm.get("significant") or 0) >= 1
        or tg.get("causal_prioritized")
        or tg.get("rare_lof_sig") == "bonferroni"
        or mtdna.get("in_chong_gwas")
        or mtdna.get("in_gupta_heteroplasmy")
        or (mtdna.get("in_chong_exwas") and mtdna.get("exwas_p") is not None and mtdna["exwas_p"] < 1e-4)
    )

    damaging_signals: list[str] = []
    if cg.get("smr_direction") == "damaging_higher_expr":
        damaging_signals.append("higher human expression causally shortens lifespan (Timmers 2020)")
    if pb.get("direction") == "increases":
        damaging_signals.append("rises in aging human blood plasma")
    if sasp.get("core_sasp_3inducers"):
        damaging_signals.append("core secreted SASP protein across 3 senescence triggers")
    if sp.get("universal_human"):
        damaging_signals.append("universal in-vivo human senescent-cell marker (SenePy)")
    if prof.get("cellage_effect") == "Induces" and prof.get("cellage_cancer") == "No":
        damaging_signals.append("induces senescence in normal human cells (CellAge)")

    protective_signals: list[str] = []
    if cg.get("smr_direction") == "protective_higher_expr":
        protective_signals.append("higher human expression causally extends lifespan (Timmers 2020)")
    if dna.get("is_dna_repair"):
        protective_signals.append("part of human DNA repair crew (Reactome 98)")
    if dna.get("is_mito_biogenesis"):
        protective_signals.append("builds cell batteries / mitochondrial DNA (Reactome 98)")
    if progeroid:
        protective_signals.append(f"loss causes human premature aging ({progeroid[0]})")
    if cp.get("centenarian_class") == "youth_preserved":
        protective_signals.append("preserved at youthful levels in 100+ year old humans (SWISS100)")
    if pb.get("direction") == "decreases":
        protective_signals.append("declines with age in human blood plasma")
    if mevo.get("dir_3l") == "constrained" or mevo.get("dir_ell") == "constrained":
        protective_signals.append("tightly protected across 61 long-lived mammals (Kowalczyk 2020)")
    if prof.get("cellage_effect") == "Inhibits" and prof.get("cellage_cancer") == "No":
        protective_signals.append("protects normal human cells against senescence (CellAge)")

    safe_to_silence = (loeuf is None or loeuf >= 0.35) and not sasp_inducer

    if high_risk_somatic_or_cancer:
        action = "do_not_knock_out"
        reasons = []
        if is_cancer:
            reasons.append("it is a known human cancer driver")
        if chip_carriers >= 5:
            reasons.append(f"somatic mutations expand in aging blood ({chip_carriers:,} UKB carriers)")
        if stomach_donors >= 3:
            reasons.append(f"it repeatedly mutates in normal aging stomach lining ({stomach_donors} donors)")
        why = f"Keep {sym} guarded: " + " and ".join(reasons) + "."
    elif progeroid and not is_essential:
        if has_variant_anchor:
            action = "base_or_prime_edit"
            why = f"Target exact DNA letter repair in {sym}: broken copies cause {progeroid[0]}, and human variant genetics are mapped."
        else:
            action = "boost_aav_or_crispra"
            why = f"Restore healthy {sym} levels ({AAV_FIT_LABELS.get(aav_fit, aav_fit).lower()}): loss causes {progeroid[0]}."
    elif is_essential:
        action = "do_not_knock_out"
        why = f"Do not break {sym}: human cells require it to survive (DepMap essential gene)."
    elif cg.get("smr_direction") == "damaging_higher_expr" and safe_to_silence:
        action = "silence_crispri"
        why = f"Safely dial down {sym} without cutting DNA: {damaging_signals[0]} and human DNA loss tolerance is acceptable."
    elif cg.get("smr_direction") == "protective_higher_expr":
        action = "boost_aav_or_crispra"
        why = f"Boost {sym} ({AAV_FIT_LABELS.get(aav_fit, aav_fit).lower()}): {protective_signals[0]}."
    elif has_variant_anchor and not sasp_inducer:
        action = "base_or_prime_edit"
        anchors = []
        if (lm.get("significant") or 0) >= 1:
            anchors.append(f"{lm['significant']} significant human longevity variant study(ies)")
        if tg.get("causal_prioritized") or tg.get("rare_lof_sig") == "bonferroni":
            anchors.append("causal human telomere genetics (Codd 2021)")
        if mtdna.get("in_chong_gwas") or mtdna.get("in_gupta_heteroplasmy") or (mtdna.get("in_chong_exwas") and (mtdna.get("exwas_p") or 1.0) < 1e-4):
            anchors.append("human mitochondrial DNA genetic control (UKB)")
        why = f"Prefer exact DNA letter editing in {sym}: backed by " + " and ".join(anchors) + "."
    elif protective_signals and (len(protective_signals) >= len(damaging_signals) or (loeuf is not None and loeuf < 0.35)):
        action = "boost_aav_or_crispra"
        why = f"Restore or gently boost {sym}: {protective_signals[0]}."
    elif damaging_signals and safe_to_silence:
        action = "silence_crispri"
        why = f"Dial down {sym} with reversible CRISPRi/epigenetic silencing: {damaging_signals[0]}."
    elif loeuf is not None and loeuf < 0.35:
        action = "do_not_knock_out"
        why = f"Handle {sym} cautiously: human populations rarely tolerate loss of this gene (gnomAD LOEUF {loeuf:.2f})."
    else:
        action = "research_needed"
        why = f"{sym} is mapped on GRCh38 ({AAV_FIT_LABELS.get(aav_fit, aav_fit).lower()}), but needs clearer human causal direction before editing."

    consensus_reset = bool(trep and hiv.get("mptr_state"))
    dna_evidence_tags: list[str] = []
    if dna.get("is_dna_repair"):
        dna_evidence_tags.append("DNA repair crew")
    if dna.get("is_chromatin"):
        dna_evidence_tags.append("DNA packaging")
    if dna.get("is_telomere_crew") or tg:
        dna_evidence_tags.append("Telomere DNA")
    if dna.get("is_mito_biogenesis") or mtdna:
        dna_evidence_tags.append("Cell battery (mtDNA)")
    if progeroid:
        dna_evidence_tags.append("Premature-aging gene")
    if consensus_reset:
        dna_evidence_tags.append("Consensus cell reset")
    elif trep:
        dna_evidence_tags.append("Human cell reset (Sarkar)")
    elif hiv.get("mptr_state"):
        dna_evidence_tags.append("Human cell reset (Gill)")
    if ep and ((ep.get("mortality_cpgs") or 0) > 0 or ep.get("horvath_cpgs") or (ep.get("cage_clock_count") or 0) > 0):
        dna_evidence_tags.append("DNA methylation clock")
    if chip_carriers > 0 or stomach_muts > 0:
        dna_evidence_tags.append("Aging somatic mutations")
    if mevo:
        lbl = "Protected in long-lived mammals" if mevo.get("evolution_class") == "constrained_long_lived" else (
            "Rapidly evolved in long-lived mammals" if mevo.get("evolution_class") == "accelerated_long_lived" else "Dual mammal longevity evolution"
        )
        dna_evidence_tags.append(lbl)
    if (lm.get("significant") or 0) >= 1:
        dna_evidence_tags.append("Human longevity DNA variant")

    dna_signal_count = len(dna_evidence_tags)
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
        "recommended_action": action,
        "action_label": ACTION_META[action]["label"],
        "action_tone": ACTION_META[action]["tone"],
        "delivery_tool": _delivery_tool(action, aav_fit),
        "plain_english_why": why,
        "safety_guards": safety_guards,
        "safety_guard_count": len(safety_guards),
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
        "dna_signal_count": dna_signal_count,
        "layer_count": int(prof.get("layer_count") or 0),
    }


def compute_dna_plan(
    payload: dict,
    *,
    action: str = "",
    aav_fit: str = "",
    dna_crew: str = "",
    progeroid_only: bool = False,
    mtdna_only: bool = False,
    somatic_only: bool = False,
    reprogramming_only: bool = False,
    consensus_reset_only: bool = False,
    mammal_evo: str = "",
    q: str = "",
    limit: int = 50,
    offset: int = 0,
) -> dict:
    """Compute and filter HALO's DNA Editing & Gene Therapy plan across all 1,060 atlas genes."""
    norm_action = (action or "").strip().lower()
    if norm_action and norm_action not in ACTION_META:
        raise ValueError(f"action must be one of: {', '.join(ACTION_META)}")
    norm_aav = (aav_fit or "").strip().lower()
    if norm_aav and norm_aav not in AAV_FIT_LABELS:
        raise ValueError(f"aav_fit must be one of: {', '.join(AAV_FIT_LABELS)}")
    norm_crew = (dna_crew or "").strip().lower()
    if norm_crew and norm_crew not in DNA_CREW_LABELS and norm_crew != "any_repair":
        raise ValueError(f"dna_crew must be one of: any_repair, {', '.join(DNA_CREW_LABELS)}")
    norm_evo = (mammal_evo or "").strip().lower()
    if norm_evo and norm_evo not in ("any", "constrained_long_lived", "accelerated_long_lived", "dual_longevity_signal"):
        raise ValueError("mammal_evo must be one of: any, constrained_long_lived, accelerated_long_lived, dual_longevity_signal")

    profiles = payload.get("gene_profiles") or {}
    all_plans = [plan_gene_dna(ent, prof) for ent, prof in profiles.items()]

    action_counts = {k: 0 for k in ACTION_META}
    aav_counts = {k: 0 for k in AAV_FIT_LABELS}
    for row in all_plans:
        action_counts[row["recommended_action"]] += 1
        aav_counts[row["aav_fit"]] = aav_counts.get(row["aav_fit"], 0) + 1

    needle = (q or "").strip().casefold()
    filtered: list[dict] = []
    for row in all_plans:
        if norm_action and row["recommended_action"] != norm_action:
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
        if somatic_only and not (row["somatic_stomach_muts"] > 0 or row["chip_somatic_carriers"] > 0):
            continue
        if reprogramming_only and not (row["sarkar_cell_types"] or row["gill_mptr_state"]):
            continue
        if consensus_reset_only and not row["consensus_cell_reset"]:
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
                row["delivery_tool"],
                row["plain_english_why"],
                *row["progeroid_syndromes"],
                *row["dna_evidence_tags"],
            )
        ):
            continue
        filtered.append(row)

    action_priority = {
        "boost_aav_or_crispra": 0,
        "base_or_prime_edit": 1,
        "silence_crispri": 2,
        "do_not_knock_out": 3,
        "research_needed": 4,
    }
    filtered.sort(
        key=lambda r: (
            -r["dna_signal_count"],
            action_priority.get(r["recommended_action"], 9),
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
            "action_counts": action_counts,
            "aav_counts": aav_counts,
            "dna_repair_genes": sum(1 for r in all_plans if r["is_dna_repair"]),
            "chromatin_genes": sum(1 for r in all_plans if r["is_chromatin"]),
            "progeroid_genes": sum(1 for r in all_plans if r["progeroid_syndromes"]),
            "mtdna_genes": sum(1 for r in all_plans if r["mtdna_effect"] or r["is_mito_biogenesis"]),
            "somatic_tissue_genes": sum(1 for r in all_plans if r["somatic_stomach_muts"] > 0),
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


def dna_plan_markdown(result: dict, *, title: str = "HALO DNA Editing & Gene Therapy Plan") -> str:
    """Format a compute_dna_plan() response as plain-English Markdown."""
    s = result["summary"]
    ac = s["action_counts"]
    lines = [
        f"# {title}",
        "",
        f"Matched **{result['total']:,}** of **{s['total_genes']:,}** HALO human aging genes.",
        "",
        "## Atlas DNA Summary",
        f"- Boost / restore gene (AAV or CRISPRa): **{ac.get('boost_aav_or_crispra', 0)}**",
        f"- Rewrite exact DNA letter (Base / Prime edit): **{ac.get('base_or_prime_edit', 0)}**",
        f"- Turn down safely (CRISPRi / epigenetic off-switch): **{ac.get('silence_crispri', 0)}**",
        f"- High-risk (do not break: essential, cancer, or somatic driver): **{ac.get('do_not_knock_out', 0)}**",
        f"- Needs human direction: **{ac.get('research_needed', 0)}**",
        f"- Fits a single AAV delivery vector (<=3.3 kb coding DNA): **{s['aav_counts'].get('single_aav', 0)} / {s['total_genes']}**",
        "",
        "## Top Gene Plans",
        "",
        "| Gene | GRCh38 Locus | Coding DNA | Action | Delivery Tool | DNA Signals | Safety Guards |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in result["rows"]:
        cds = f"{r['cds_bp']:,} bp" if r["cds_bp"] else "ncRNA"
        sigs = ", ".join(r["dna_evidence_tags"][:4]) or "GRCh38 mapped"
        guards = "; ".join(r["safety_guards"][:2]) or "None flagged"
        lines.append(
            f"| **{r['symbol']}** | {r['locus'] or '-'} | {cds} | {r['action_label']} | {r['delivery_tool']} | {sigs} | {guards} |"
        )
    lines.append("")
    lines.append(
        "> Research use only. Every delivery fit, DNA repair crew, somatic mutation flag, and safety guard "
        "is computed deterministically from HALO's pinned open-license human and comparative DNA datasets."
    )
    return "\n".join(lines) + "\n"
