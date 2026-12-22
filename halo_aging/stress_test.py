"""Pure-stdlib 10-point adversarial target stress-test and experimental trial blueprint engine."""
from __future__ import annotations

from collections import defaultdict

_CRITICAL_CELL_TYPES = (
    ("platelets", "Platelets"),
    ("cardiomyocytes", "Cardiomyocytes"),
    ("brain_neurons", "Brain neurons"),
    ("hepatocytes", "Hepatocytes"),
)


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


def _mini_gene_cascade(payload: dict, gid: str, init_sign: int) -> dict:
    """Pure-stdlib 2-hop signed SIGNOR cascade for a single seed gene (exact parity with causal_cascade)."""
    profiles = payload.get("gene_profiles") or {}
    by_id = {p["id"].casefold(): (entrez, p) for entrez, p in profiles.items()}
    adj: dict[str, list[dict]] = defaultdict(list)
    for edge in payload.get("causal_interactions") or ():
        adj[edge["from_id"]].append(edge)

    reached_hop: dict[str, int] = {}
    reached_signs: dict[str, set[int]] = defaultdict(set)
    for edge in adj.get(gid, ()):
        tgt = edge["to_id"]
        if tgt == gid:
            continue
        sig = init_sign * _edge_sign(edge["polarity"])
        reached_hop[tgt] = 1
        reached_signs[tgt].add(sig)

    hop1_nodes = {nid for nid, h in reached_hop.items() if h == 1}
    for node_id in sorted(hop1_nodes):
        node_signs = reached_signs[node_id]
        for edge in adj.get(node_id, ()):
            tgt = edge["to_id"]
            if tgt == gid or tgt in hop1_nodes:
                continue
            es = _edge_sign(edge["polarity"])
            for nsig in node_signs:
                reached_hop[tgt] = 2
                reached_signs[tgt].add(nsig * es)

    negative_loops: list[list[str]] = []
    seen_loops: set[tuple[str, ...]] = set()
    for e1 in adj.get(gid, ()):
        mid = e1["to_id"]
        if mid == gid:
            continue
        for e2 in adj.get(mid, ()):
            if e2["to_id"] == gid:
                key = (gid, mid)
                if key not in seen_loops:
                    seen_loops.add(key)
                    if _edge_sign(e1["polarity"]) * _edge_sign(e2["polarity"]) < 0:
                        negative_loops.append([e1["from"], e1["to"], e2["to"]])
            elif e2["to_id"] != mid:
                third = e2["to_id"]
                for e3 in adj.get(third, ()):
                    if e3["to_id"] == gid:
                        key = (gid, mid, third)
                        if key not in seen_loops:
                            seen_loops.add(key)
                            prod = _edge_sign(e1["polarity"]) * _edge_sign(e2["polarity"]) * _edge_sign(e3["polarity"])
                            if prod < 0:
                                negative_loops.append([e1["from"], e1["to"], e2["to"], e3["to"]])
    negative_loops.sort(key=lambda nodes: (len(nodes), nodes))

    counter_aging_plasma = []
    for nid in reached_hop:
        hit = by_id.get(nid.casefold())
        if not hit:
            continue
        prof = hit[1]
        pb = prof.get("plasma_biomarker")
        if not pb:
            continue
        state = _state_label(reached_signs[nid])
        pdir = pb.get("direction")
        if (pdir == "increases" and state == "decreased") or (pdir == "decreases" and state == "increased"):
            counter_aging_plasma.append({
                "symbol": prof["symbol"],
                "predicted_state": state,
                "plasma_direction": pdir,
                "organ_clock": pb.get("organ_clock"),
                "protage": bool(pb.get("protage")),
            })
    counter_aging_plasma.sort(key=lambda r: (not r["protage"], r["organ_clock"] is None, r["symbol"]))

    return {
        "total_reached": len(reached_hop),
        "negative_loops": negative_loops,
        "downstream_counter_aging_plasma": counter_aging_plasma[:6],
    }


def stress_test_target(payload: dict, gene: str, action: str = "inhibit") -> dict:
    """Run a deterministic 10-point adversarial target stress test and trial blueprint for one HALO gene."""
    norm_action = "activate" if (action or "").strip().lower() == "activate" else "inhibit"
    needle = (gene or "").strip().casefold()
    if not needle:
        return {"error": "Provide a gene symbol, HALO ID or NCBI Gene ID."}

    hit = None
    for entrez, prof in (payload.get("gene_profiles") or {}).items():
        if needle in {prof["symbol"].casefold(), prof["id"].casefold(), entrez.casefold()}:
            hit = (entrez, prof)
            break
    if not hit:
        return {"error": f"No HALO atlas gene matches: {gene.strip()}"}

    entrez, prof = hit
    sym = prof["symbol"]
    gid = prof["id"]
    clin = prof.get("clinical")
    cg = prof.get("causal_genetics")
    dm = prof.get("drug_moa")
    pb = prof.get("plasma_biomarker")
    ct = prof.get("clinical_trials")
    sc = prof.get("single_cell")
    st = prof.get("structure")
    tx = prof.get("aging_transcriptomics")
    ep = prof.get("epigenetic_methylation")
    mko = prof.get("mouse_ko")
    ukb = prof.get("ukb_pqtl")
    ps = prof.get("perturbseq")

    checks: list[dict] = []

    ukb_cis_note = ""
    if ukb and ukb.get("has_cis_pqtl"):
        rs_label = ukb.get("cis_pqtl_rsid") or "cis-pQTL"
        lp_txt = f", -log10P={ukb['cis_pqtl_log10p']:.1f}" if ukb.get("cis_pqtl_log10p") is not None else ""
        h2_txt = f", cis h2={ukb['cis_h2']:.3f}" if ukb.get("cis_h2") is not None else ""
        coloc_txt = (
            f"; GTEx eQTL colocalization in {ukb['gtex_coloc_count']} tissues (max PP.H4={ukb['gtex_coloc_max_pph4']:.3f})"
            if ukb.get("gtex_coloc_count", 0) > 0 and ukb.get("gtex_coloc_max_pph4") is not None
            else ""
        )
        ukb_cis_note = f" UKB-PPP N=54,219 provides a genome-wide cis-pQTL MR instrument ({rs_label}{lp_txt}{h2_txt}){coloc_txt}."

    # 1. Human causal genetics
    if cg and cg.get("tier") == "causal_mr":
        smr_dir = cg.get("smr_direction")
        smr_mode = cg.get("smr_mode") or "SMR"
        smr_z = cg.get("smr_z")
        smr_fdr = cg.get("smr_fdr")
        stats_txt = (
            f"{smr_mode}, Z={smr_z:+.2f}, FDR={smr_fdr:.4f}"
            if smr_z is not None and smr_fdr is not None
            else smr_mode
        )
        if smr_dir == "damaging_higher_expr":
            if norm_action == "inhibit":
                checks.append({
                    "id": "causal_genetics",
                    "label": "Human causal genetics",
                    "status": "pass",
                    "headline": "Human SMR supports inhibition (higher expression is damaging)",
                    "detail": f"Timmers 2020 SMR-HEIDI ({stats_txt}) links higher {sym} expression to shorter healthspan/lifespan; inhibiting {sym} aligns with human causal genetics.",
                })
            else:
                checks.append({
                    "id": "causal_genetics",
                    "label": "Human causal genetics",
                    "status": "fail",
                    "headline": "Human SMR opposes activation (higher expression is damaging)",
                    "detail": f"Timmers 2020 SMR-HEIDI ({stats_txt}) links higher {sym} expression to shorter healthspan/lifespan; activating {sym} opposes human causal genetics.",
                })
        elif smr_dir == "protective_higher_expr":
            adaptive_note = ", consistent with an adaptive age shift" if cg.get("age_shift_role") == "adaptive_shift" else ""
            if norm_action == "inhibit":
                checks.append({
                    "id": "causal_genetics",
                    "label": "Human causal genetics",
                    "status": "fail",
                    "headline": "Adaptive/protective SMR trap: human genetics opposes inhibition",
                    "detail": f"Timmers 2020 SMR-HEIDI ({stats_txt}) links higher {sym} expression to longer healthspan/lifespan{adaptive_note}; inhibiting {sym} risks blocking a protective mechanism.",
                })
            else:
                checks.append({
                    "id": "causal_genetics",
                    "label": "Human causal genetics",
                    "status": "pass",
                    "headline": "Human SMR supports activation (higher expression is protective)",
                    "detail": f"Timmers 2020 SMR-HEIDI ({stats_txt}) links higher {sym} expression to longer healthspan/lifespan{adaptive_note}; activating {sym} aligns with human causal genetics.",
                })
        else:
            checks.append({
                "id": "causal_genetics",
                "label": "Human causal genetics",
                "status": "caution",
                "headline": "Human SMR signal recorded without resolved direction",
                "detail": f"Timmers 2020 SMR-HEIDI ({stats_txt}) flags {sym}, but directional guidance is not resolved.",
            })
    elif cg and cg.get("tier") in ("gwas_coloc", "exploratory_exwas"):
        if cg["tier"] == "gwas_coloc":
            parts = []
            if cg.get("epigenetic_clocks"):
                parts.append(f"epigenetic clock GWAS/mQTL ({', '.join(cg['epigenetic_clocks'])})")
            if cg.get("proteomic_g2g_score") is not None:
                parts.append(f"UKB proteomic-age G2G rank {cg.get('proteomic_g2g_rank')} (score {cg['proteomic_g2g_score']:.2f})")
            checks.append({
                "id": "causal_genetics",
                "label": "Human causal genetics",
                "status": "caution",
                "headline": "Associative human aging clock GWAS or proteomic-age locus",
                "detail": f"Associative human genetics recorded ({'; '.join(parts) or 'GWAS/coloc'}), without FDR-significant SMR-HEIDI causal confirmation.",
            })
        else:
            p_txt = f"p={cg['exwas_p']:.2e}" if cg.get("exwas_p") is not None else "nominal p"
            checks.append({
                "id": "causal_genetics",
                "label": "Human causal genetics",
                "status": "caution",
                "headline": "Exploratory UKB rare-variant ExWAS signal only",
                "detail": f"Nominal UK Biobank rare-variant ExWAS signal ({cg.get('exwas_mask') or 'ExWAS'}, {p_txt}); lacks FDR-significant SMR-HEIDI causal confirmation.{ukb_cis_note}",
            })
    elif ukb and ukb.get("has_cis_pqtl"):
        checks.append({
            "id": "causal_genetics",
            "label": "Human causal genetics",
            "status": "caution",
            "headline": "UKB-PPP cis-pQTL MR instrument ready (no longevity SMR yet)",
            "detail": f"No longevity SMR-HEIDI outcome recorded yet, but{ukb_cis_note}",
        })
    else:
        checks.append({
            "id": "causal_genetics",
            "label": "Human causal genetics",
            "status": "unknown",
            "headline": "No human causal aging genetics recorded",
            "detail": "No signal in Timmers 2020 SMR-HEIDI, McCartney 2021 epigenetic clock GWAS/mQTL, Morseburg 2025 UKB or Sun 2023 UKB-PPP cis-pQTL datasets.",
        })

    # 2. Clinical druggability & trial scope
    if not clin:
        checks.append({
            "id": "clinical_scope",
            "label": "Clinical druggability & trial scope",
            "status": "unknown",
            "headline": "No Open Targets clinical profile mapped",
            "detail": "No Open Targets 26.09 tractability or clinical drug profile is mapped for this gene.",
        })
    else:
        scope = clin.get("indication_scope")
        mods = [
            label for label, flag in (
                ("small molecule", clin.get("sm_tractable")),
                ("antibody", clin.get("ab_tractable")),
                ("PROTAC", clin.get("protac_tractable")),
            ) if flag
        ]
        if scope in ("non_oncology_approved", "non_oncology_clinical"):
            checks.append({
                "id": "clinical_scope",
                "label": "Clinical druggability & trial scope",
                "status": "pass",
                "headline": "Non-oncology clinical drug precedence",
                "detail": f"Open Targets / ChEMBL scope is {scope.replace('_', ' ')} ({clin.get('non_oncology_drug_count', 0)} non-oncology drugs, max stage {clin.get('max_clinical_stage') or 'clinical'}).",
            })
        elif scope == "oncology_only":
            checks.append({
                "id": "clinical_scope",
                "label": "Clinical druggability & trial scope",
                "status": "caution",
                "headline": "Oncology-only clinical precedence (repurposing caution)",
                "detail": f"All {clin.get('oncology_only_drug_count', 0)} clinical drugs are restricted to oncology indications; chronic geroscience dosing requires safety de-risking.",
            })
        elif (clin.get("clinical_drug_count") or 0) > 0:
            checks.append({
                "id": "clinical_scope",
                "label": "Clinical druggability & trial scope",
                "status": "caution",
                "headline": "Clinical drug recorded with unspecified therapeutic scope",
                "detail": f"{clin.get('clinical_drug_count', 0)} clinical drug(s) recorded (max stage {clin.get('max_clinical_stage') or 'clinical'}), but non-oncology trial scope is unspecified.",
            })
        elif mods:
            checks.append({
                "id": "clinical_scope",
                "label": "Clinical druggability & trial scope",
                "status": "caution",
                "headline": "Preclinical target with tractable modality",
                "detail": f"No clinical-stage drugs yet, but Open Targets flags tractability for {', '.join(mods)}.",
            })
        else:
            checks.append({
                "id": "clinical_scope",
                "label": "Clinical druggability & trial scope",
                "status": "fail",
                "headline": "No clinical drugs and no tractability modality flagged",
                "detail": "No clinical-stage drugs and no small-molecule, antibody or PROTAC tractability flagged in Open Targets 26.09.",
            })

    # 3. Drug MoA vs human plasma aging
    pdir = pb.get("direction") if pb else None
    moa_align = dm.get("plasma_alignment") if dm else None
    if norm_action == "inhibit" and pdir == "increases":
        moa_note = " Confirmed by ChEMBL inhibitor/bidirectional MoA alignment." if moa_align in ("counter_aging", "bidirectional_choice") else ""
        checks.append({
            "id": "moa_plasma_fit",
            "label": "Drug MoA vs human plasma aging",
            "status": "pass",
            "headline": "Inhibition counters age-increasing human plasma protein",
            "detail": f"{sym} rises with human age in blood plasma (Oh 2023 / UKB ProtAge), so inhibiting {sym} is counter-aging.{moa_note}",
        })
    elif norm_action == "activate" and pdir == "decreases":
        moa_note = " Confirmed by ChEMBL agonist/bidirectional MoA alignment." if moa_align in ("counter_aging", "bidirectional_choice") else ""
        checks.append({
            "id": "moa_plasma_fit",
            "label": "Drug MoA vs human plasma aging",
            "status": "pass",
            "headline": "Activation counters age-decreasing human plasma protein",
            "detail": f"{sym} declines with human age in blood plasma (Oh 2023 / UKB ProtAge), so activating {sym} is counter-aging.{moa_note}",
        })
    elif norm_action == "inhibit" and pdir == "decreases":
        checks.append({
            "id": "moa_plasma_fit",
            "label": "Drug MoA vs human plasma aging",
            "status": "fail",
            "headline": "Inhibiting an age-decreasing plasma protein (pro-aging caution)",
            "detail": f"{sym} already declines with human age in blood plasma; inhibiting {sym} moves circulating levels further in the aged direction.",
        })
    elif norm_action == "activate" and pdir == "increases":
        checks.append({
            "id": "moa_plasma_fit",
            "label": "Drug MoA vs human plasma aging",
            "status": "fail",
            "headline": "Activating an age-increasing plasma protein (pro-aging caution)",
            "detail": f"{sym} rises with human age in blood plasma; activating {sym} moves circulating levels further in the aged direction.",
        })
    elif moa_align == "pro_aging_caution":
        checks.append({
            "id": "moa_plasma_fit",
            "label": "Drug MoA vs human plasma aging",
            "status": "fail",
            "headline": "Clinical drug MoA opposes human plasma aging slope",
            "detail": "Available ChEMBL clinical drug mechanisms are flagged as pro-aging against human plasma aging trajectories.",
        })
    elif pb:
        checks.append({
            "id": "moa_plasma_fit",
            "label": "Drug MoA vs human plasma aging",
            "status": "caution",
            "headline": "Measured in human plasma without clear directional age slope",
            "detail": f"{sym} is quantified in human blood plasma ({(pdir or 'measured').replace('_', ' ')}), without a directional aging slope for counter-aging verification.",
        })
    else:
        checks.append({
            "id": "moa_plasma_fit",
            "label": "Drug MoA vs human plasma aging",
            "status": "unknown",
            "headline": "Not quantified in human plasma aging panels",
            "detail": "Not present in Oh 2023 Nature or UK Biobank ProtAge circulating human plasma aging panels.",
        })

    # 4. ClinicalTrials.gov stop history
    if not ct:
        checks.append({
            "id": "trial_failures",
            "label": "ClinicalTrials.gov stop history",
            "status": "unknown",
            "headline": "No matched aging or age-disease trials",
            "detail": "No interventional aging or age-related disease trials matched in ClinicalTrials.gov v2.",
        })
    else:
        saf = int(ct.get("safety_stopped") or 0)
        eff = int(ct.get("efficacy_stopped") or 0)
        why_list = ct.get("why_stopped_samples") or []
        if saf > 0:
            stop_row = next((w for w in why_list if w.get("category") == "safety_toxicity"), why_list[0] if why_list else None)
            nct = stop_row.get("nct", "") if stop_row else ""
            reason = (stop_row.get("reason") or "")[:120] if stop_row else ""
            nct_head = f", e.g. {nct}" if nct else ""
            note_tail = f" ({nct}: {reason})" if (nct and reason) else (f" ({nct})" if nct else "")
            checks.append({
                "id": "trial_failures",
                "label": "ClinicalTrials.gov stop history",
                "status": "fail",
                "headline": f"Safety-stopped clinical trial recorded ({saf} stopped{nct_head})",
                "detail": f"ClinicalTrials.gov v2 lists {saf} safety/toxicity-stopped trial(s) among {ct.get('total_trials', 0)} matched trials{note_tail}.",
            })
        elif eff > 0:
            stop_row = next((w for w in why_list if w.get("category") == "lack_of_efficacy"), why_list[0] if why_list else None)
            nct = stop_row.get("nct", "") if stop_row else ""
            nct_head = f", e.g. {nct}" if nct else ""
            nct_detail = f" (e.g. {nct})" if nct else ""
            checks.append({
                "id": "trial_failures",
                "label": "ClinicalTrials.gov stop history",
                "status": "caution",
                "headline": f"Efficacy-stopped clinical trial recorded ({eff} stopped{nct_head})",
                "detail": f"ClinicalTrials.gov v2 lists {eff} lack-of-efficacy stop(s) among {ct.get('total_trials', 0)} matched trials{nct_detail}, with 0 safety stops.",
            })
        else:
            checks.append({
                "id": "trial_failures",
                "label": "ClinicalTrials.gov stop history",
                "status": "pass",
                "headline": f"No safety or efficacy stops across {ct.get('total_trials', 0)} matched trials",
                "detail": f"ClinicalTrials.gov v2 records {ct.get('total_trials', 0)} matched trial(s) ({ct.get('aging_specific_trials', 0)} direct aging/older-adult) with 0 safety and 0 efficacy stops.",
            })

    # 5. Human essentiality, LOEUF & safety liabilities
    if not clin:
        checks.append({
            "id": "essentiality_constraint",
            "label": "Human essentiality, LOEUF & safety liabilities",
            "status": "unknown",
            "headline": "Human essentiality and safety data not mapped",
            "detail": "No Open Targets DepMap essentiality, gnomAD LOEUF or safety liability record is available.",
        })
    else:
        is_ess = clin.get("is_essential")
        loeuf = clin.get("gnomad_loeuf")
        cancer_drv = bool(clin.get("is_cancer_driver"))
        saf_cnt = int(clin.get("safety_liability_count") or 0)
        saf_evs = clin.get("safety_events") or []
        if is_ess is True or (loeuf is not None and loeuf < 0.25 and cancer_drv):
            reasons = []
            if is_ess is True:
                reasons.append("DepMap CRISPR essential in human cells")
            if loeuf is not None and loeuf < 0.25 and cancer_drv:
                reasons.append(f"strongly LoF-constrained cancer driver (gnomAD LOEUF {loeuf:.3f})")
            elif loeuf is not None:
                reasons.append(f"gnomAD LOEUF {loeuf:.3f}")
            if saf_cnt > 0:
                reasons.append(f"{saf_cnt} Open Targets safety flag(s): {', '.join(saf_evs[:3])}")
            checks.append({
                "id": "essentiality_constraint",
                "label": "Human essentiality, LOEUF & safety liabilities",
                "status": "fail",
                "headline": "Essential human gene or strongly constrained cancer driver",
                "detail": f"{sym} is flagged for {'; '.join(reasons)}.",
            })
        elif (loeuf is not None and loeuf < 0.35) or cancer_drv or saf_cnt > 0:
            flags = []
            if loeuf is not None and loeuf < 0.35:
                flags.append(f"strong LoF constraint (gnomAD LOEUF {loeuf:.3f})")
            if cancer_drv:
                flags.append("human cancer driver (IntOGen)")
            if saf_cnt > 0:
                flags.append(f"{saf_cnt} Open Targets safety liability flag(s): {', '.join(saf_evs[:3])}")
            checks.append({
                "id": "essentiality_constraint",
                "label": "Human essentiality, LOEUF & safety liabilities",
                "status": "caution",
                "headline": "Constraint, cancer-driver or Open Targets safety flag",
                "detail": f"DepMap essentiality is {'non-essential' if is_ess is False else 'not assessed'}, but flagged for {'; '.join(flags)}.",
            })
        elif is_ess is False:
            loeuf_txt = f", gnomAD LOEUF {loeuf:.3f}" if loeuf is not None else ""
            checks.append({
                "id": "essentiality_constraint",
                "label": "Human essentiality, LOEUF & safety liabilities",
                "status": "pass",
                "headline": "Non-essential in DepMap with clean Open Targets safety profile",
                "detail": f"DepMap non-essential{loeuf_txt}, not a cancer driver and 0 Open Targets curated safety liabilities.",
            })
        else:
            checks.append({
                "id": "essentiality_constraint",
                "label": "Human essentiality, LOEUF & safety liabilities",
                "status": "unknown",
                "headline": "DepMap essentiality not assessed",
                "detail": "DepMap essentiality is not recorded and no LOEUF, cancer-driver or Open Targets safety flags were triggered.",
            })

    # 6. Single-cell toxicity exposure (HPA 26.0)
    crit_values = [
        {"cell_type": ct_key, "label": ct_label, "ncpm": _single_cell_ncpm(prof, ct_key)}
        for ct_key, ct_label in _CRITICAL_CELL_TYPES
    ]
    if not sc:
        checks.append({
            "id": "single_cell_toxicity",
            "label": "Single-cell toxicity exposure (HPA 26.0)",
            "status": "unknown",
            "headline": "No HPA 26.0 single-cell expression record",
            "detail": "Not mapped in the Human Protein Atlas 26.0 155-cell-type atlas.",
        })
    else:
        peak_cell = sorted(crit_values, key=lambda c: (-c["ncpm"], c["cell_type"]))[0]
        all_four_txt = ", ".join(f"{c['label'].lower()} {c['ncpm']:.1f}" for c in crit_values)
        if peak_cell["ncpm"] >= 100.0:
            checks.append({
                "id": "single_cell_toxicity",
                "label": "Single-cell toxicity exposure (HPA 26.0)",
                "status": "fail",
                "headline": f"High critical-cell exposure in {peak_cell['label'].lower()} ({peak_cell['ncpm']:.1f} nCPM)",
                "detail": f"Peak HPA 26.0 critical-cell expression is {peak_cell['ncpm']:.1f} nCPM in {peak_cell['label'].lower()} ({all_four_txt} nCPM).",
            })
        elif peak_cell["ncpm"] >= 25.0:
            checks.append({
                "id": "single_cell_toxicity",
                "label": "Single-cell toxicity exposure (HPA 26.0)",
                "status": "caution",
                "headline": f"Moderate critical-cell exposure in {peak_cell['label'].lower()} ({peak_cell['ncpm']:.1f} nCPM)",
                "detail": f"Peak HPA 26.0 critical-cell expression is {peak_cell['ncpm']:.1f} nCPM in {peak_cell['label'].lower()} ({all_four_txt} nCPM).",
            })
        else:
            checks.append({
                "id": "single_cell_toxicity",
                "label": "Single-cell toxicity exposure (HPA 26.0)",
                "status": "pass",
                "headline": f"Low critical-cell baseline expression (peak {peak_cell['ncpm']:.1f} nCPM)",
                "detail": f"All four critical HPA 26.0 cell types are below 25 nCPM ({all_four_txt} nCPM).",
            })

    # 7. AlphaFold v6 3D structural order
    if not st:
        checks.append({
            "id": "structural_druggability",
            "label": "AlphaFold v6 3D structural order",
            "status": "unknown",
            "headline": "No UniProt / AlphaFold v6 structure mapped",
            "detail": "Not mapped in UniProtKB Swiss-Prot / AlphaFold DB v6.",
        })
    else:
        sclass = st.get("structural_class")
        plddt = st.get("mean_plddt")
        dis = st.get("disordered_pct")
        pdbs = int(st.get("pdb_count") or 0)
        metrics = (
            f"mean pLDDT {plddt:.1f}, disordered {dis * 100:.1f}%, {pdbs} PDB structures"
            if plddt is not None and dis is not None
            else f"{pdbs} PDB structures"
        )
        if sclass == "well_ordered":
            checks.append({
                "id": "structural_druggability",
                "label": "AlphaFold v6 3D structural order",
                "status": "pass",
                "headline": "Well-ordered 3D structure",
                "detail": f"AlphaFold DB v6 classifies {sym} as well ordered ({metrics}).",
            })
        elif sclass == "mixed_domain":
            checks.append({
                "id": "structural_druggability",
                "label": "AlphaFold v6 3D structural order",
                "status": "caution",
                "headline": "Mixed ordered and disordered domains",
                "detail": f"AlphaFold DB v6 classifies {sym} as mixed domain ({metrics}); target pocket design should focus on structured domains.",
            })
        elif sclass == "highly_disordered":
            checks.append({
                "id": "structural_druggability",
                "label": "AlphaFold v6 3D structural order",
                "status": "fail",
                "headline": "Highly disordered protein (difficult small-molecule pocket)",
                "detail": f"AlphaFold DB v6 classifies {sym} as highly disordered ({metrics}); conventional small-molecule pocket drugging is challenging.",
            })
        else:
            checks.append({
                "id": "structural_druggability",
                "label": "AlphaFold v6 3D structural order",
                "status": "unknown",
                "headline": "No AlphaFold v6 model classification",
                "detail": f"UniProt {st.get('uniprot_id') or 'n/a'} has no AlphaFold v6 structural order model ({metrics}).",
            })

    # 8. Blood mRNA vs plasma protein concordance
    conc = tx.get("plasma_mrna_concordance") if tx else None
    if conc == "discordant":
        bdir = (tx.get("blood_direction") or "").replace("_", " ")
        checks.append({
            "id": "compartment_concordance",
            "label": "Blood mRNA vs plasma protein concordance",
            "status": "caution",
            "headline": "Blood mRNA and circulating plasma protein age in opposite directions",
            "detail": f"Do not use whole-blood mRNA ({bdir}) as a PD proxy for circulating {sym} plasma protein; measure circulating plasma protein directly.",
        })
    elif conc in ("concordant_up", "concordant_down", "concordant"):
        checks.append({
            "id": "compartment_concordance",
            "label": "Blood mRNA vs plasma protein concordance",
            "status": "pass",
            "headline": "Whole-blood mRNA and plasma protein age concordantly",
            "detail": f"Peters 2015 whole-blood mRNA and Oh 2023 circulating plasma protein share the same aging direction ({conc.replace('_', ' ')}).",
        })
    else:
        checks.append({
            "id": "compartment_concordance",
            "label": "Blood mRNA vs plasma protein concordance",
            "status": "unknown",
            "headline": "No paired blood mRNA vs plasma protein comparison",
            "detail": "Requires both replicated Peters 2015 whole-blood aging mRNA and Oh 2023 circulating plasma protein slope.",
        })

    # 9. Non-human mouse KO viability (IMPC/MGI)
    if not mko:
        checks.append({
            "id": "mouse_ko_viability",
            "label": "Non-human mouse KO viability (IMPC/MGI)",
            "status": "unknown",
            "headline": "No non-human IMPC/MGI mouse knockout record",
            "detail": "No mammalian mouse knockout phenotype recorded in Open Targets IMPC/MGI (strictly non-human model data).",
        })
    elif mko.get("developmental_lethal") is True:
        checks.append({
            "id": "mouse_ko_viability",
            "label": "Non-human mouse KO viability (IMPC/MGI)",
            "status": "caution",
            "headline": "Non-human mouse knockout is developmentally lethal",
            "detail": f"IMPC/MGI records developmental lethality across {mko.get('model_count', 0)} non-human mouse model(s); use adult inducible/conditional knockdown or pharmacology.",
        })
    else:
        if mko.get("lifespan_extended"):
            phenos = ", ".join((mko.get("aging_lifespan_phenotypes") or [])[:3])
            checks.append({
                "id": "mouse_ko_viability",
                "label": "Non-human mouse KO viability (IMPC/MGI)",
                "status": "pass",
                "headline": "Non-human mouse knockout is viable with extended lifespan",
                "detail": f"IMPC/MGI records viable non-human adult knockout with extended lifespan ({phenos}). Keep non-human mouse models separate from human genetics.",
            })
        else:
            checks.append({
                "id": "mouse_ko_viability",
                "label": "Non-human mouse KO viability (IMPC/MGI)",
                "status": "pass",
                "headline": "Non-human mouse knockout is viable",
                "detail": f"IMPC/MGI records viable non-human adult knockout ({mko.get('phenotype_count', 0)} phenotypes across {mko.get('model_count', 0)} models). Keep non-human mouse models separate from human genetics.",
            })

    # 10. SIGNOR feedback loops & NIA ITP context
    init_sign = -1 if norm_action == "inhibit" else 1
    casc = _mini_gene_cascade(payload, gid, init_sign)
    neg_loops = casc["negative_loops"]
    linked_chems = [c for c in (payload.get("chemical_modulators") or ()) if c["gene_id"] == gid]
    itp_verdicts = sorted({
        c["drugage"]["itp_verdict"]
        for c in linked_chems
        if c.get("drugage") and c["drugage"].get("itp_verdict")
    })
    has_neg_itp = any(v in ("non_significant", "decreased") for v in itp_verdicts)
    has_pos_itp = any(v in ("positive", "sex_dimorphic") for v in itp_verdicts)
    causal_out = int(prof.get("causal_out") or 0)

    if len(neg_loops) > 0 or has_neg_itp:
        notes = []
        if len(neg_loops) > 0:
            ex = " -> ".join(neg_loops[0])
            plural = "s" if len(neg_loops) != 1 else ""
            notes.append(f"{len(neg_loops)} negative SIGNOR feedback loop{plural} (e.g. {ex})")
        if has_neg_itp:
            notes.append(f"non-human NIA ITP mouse verdict: {', '.join(v.replace('_', ' ') for v in itp_verdicts)}")
        checks.append({
            "id": "signaling_rebound",
            "label": "SIGNOR feedback loops & NIA ITP context",
            "status": "caution",
            "headline": (
                f"{len(neg_loops)} negative SIGNOR feedback loop{'s' if len(neg_loops) != 1 else ''} detected"
                if len(neg_loops) > 0
                else "Linked compound non-significant or decreased in non-human NIA ITP"
            ),
            "detail": f"2-hop SIGNOR cascade reaches {casc['total_reached']} aging genes with {'; '.join(notes)}. Consider orthogonal combination partners to counter rebound.",
        })
    elif causal_out > 0 or has_pos_itp:
        itp_note = f" Linked non-human NIA ITP verdict: {', '.join(v.replace('_', ' ') for v in itp_verdicts)}." if has_pos_itp else ""
        checks.append({
            "id": "signaling_rebound",
            "label": "SIGNOR feedback loops & NIA ITP context",
            "status": "pass",
            "headline": "No negative SIGNOR feedback loops detected",
            "detail": f"2-hop SIGNOR 4.0 cascade reaches {casc['total_reached']} downstream aging genes with 0 negative feedback loops returning to {sym}.{itp_note}",
        })
    elif linked_chems:
        checks.append({
            "id": "signaling_rebound",
            "label": "SIGNOR feedback loops & NIA ITP context",
            "status": "pass",
            "headline": "SIGNOR modulator recorded with 0 negative feedback loops",
            "detail": f"{len(linked_chems)} curated SIGNOR modulator(s) linked to {sym} and 0 negative feedback loops detected.",
        })
    else:
        checks.append({
            "id": "signaling_rebound",
            "label": "SIGNOR feedback loops & NIA ITP context",
            "status": "unknown",
            "headline": "No outgoing SIGNOR causal edges or modulators mapped",
            "detail": f"{sym} has 0 outgoing SIGNOR 4.0 causal edges and no linked SIGNOR/NIA ITP chemical modulators in this snapshot.",
        })

    counts = {
        "pass": sum(1 for c in checks if c["status"] == "pass"),
        "caution": sum(1 for c in checks if c["status"] == "caution"),
        "fail": sum(1 for c in checks if c["status"] == "fail"),
        "unknown": sum(1 for c in checks if c["status"] == "unknown"),
    }
    if counts["fail"] >= 2:
        verdict = "high_risk"
    elif counts["fail"] == 1 or counts["caution"] >= 3:
        verdict = "caution"
    else:
        verdict = "ready"

    verb = "inhibiting" if norm_action == "inhibit" else "activating"
    verdict_phrase = {
        "ready": "Translational readiness clear",
        "caution": "Proceed with targeted de-risking",
        "high_risk": "High translational risk",
    }[verdict]
    summary = (
        f"{verdict_phrase} for {verb} {sym}: "
        f"{counts['pass']} pass, {counts['caution']} caution, {counts['fail']} fail, {counts['unknown']} unmeasured across 10 checks."
    )

    # Wet-Lab & Phase 1/2 Trial Blueprint
    want_pol = "inhibits" if norm_action == "inhibit" else "activates"
    repurposing_drugs = []
    for d in payload.get("clinical_drugs") or ():
        if not d.get("non_oncology"):
            continue
        matched_t = next((t for t in d.get("targets") or () if t["gene_id"] == gid and t["polarity"] == want_pol), None)
        if matched_t:
            repurposing_drugs.append({
                "compound": d["compound"],
                "chembl_id": d["chembl_id"],
                "max_stage": d["max_stage"],
                "action_type": matched_t["action_type"],
                "non_oncology": True,
            })
            if len(repurposing_drugs) >= 5:
                break

    wet_lab_probes = list((clin.get("hq_probes") or [])[:5]) if clin else []
    primary_cells = [
        {"cell": c["cell"], "ncpm": round(float(c["ncpm"]), 1)}
        for c in ((sc.get("top_cells") or [])[:3] if sc else ())
    ]
    tox_monitor = sorted(
        (c for c in crit_values if c["ncpm"] >= 15.0),
        key=lambda c: (-c["ncpm"], c["cell_type"]),
    )

    compartment_warning = (
        f"Blood mRNA ({(tx.get('blood_direction') or '').replace('_', ' ')}) and circulating plasma protein age in opposite directions for {sym}; measure plasma protein directly instead of using whole-blood mRNA as a PD proxy."
        if tx and tx.get("plasma_mrna_concordance") == "discordant"
        else None
    )

    if not mko:
        mouse_strategy = "No non-human IMPC/MGI mouse knockout record; verify target conservation and tolerability in pilot adult mouse studies before chronic testing."
    elif mko.get("developmental_lethal") is True:
        mouse_strategy = "Non-human IMPC/MGI mouse knockout is developmentally lethal; use adult-onset inducible/conditional knockdown (e.g., tamoxifen-Cre) or selective pharmacology instead of constitutive KO."
    elif mko.get("lifespan_extended"):
        mouse_strategy = "Non-human IMPC/MGI mouse knockout is viable with extended lifespan recorded; both constitutive knockout and adult pharmacological dosing are tractable preclinical validation routes."
    else:
        mouse_strategy = "Non-human IMPC/MGI mouse knockout is viable; adult pharmacological dosing or knockout validation is feasible without constitutive developmental lethality."

    sex_dimorphic_note = (
        f"UKB-PPP N=54,219 records significant human Age*Sex plasma dimorphism for {sym} (beta={ukb['age_sex_beta']:+.4f}, -log10P={ukb['age_sex_log10p']:.1f}); stratify Phase 1/2 enrollment and PD readouts by biological sex."
        if ukb and ukb.get("sex_dimorphic") and ukb.get("age_sex_beta") is not None and ukb.get("age_sex_log10p") is not None
        else None
    )
    ta = prof.get("tissue_aging")
    cross_organ_discordance_note = (
        f"GTEx v8 age-decade DEGs show opposite chronological aging directions across human organs for {sym} (up with age in {', '.join(ta['up_organs'])}; down with age in {', '.join(ta['down_organs'])}); prefer organ-selective delivery or monitor opposing-organ biomarkers."
        if ta and ta.get("discordant")
        else None
    )
    hiv = prof.get("human_interventions")
    iv_parts: list[str] = []
    if hiv:
        mm = hiv.get("metamex") or {}
        mods = mm.get("modalities") or {}
        mod_labels = [("tr", "Resistance training"), ("ta", "Endurance training"), ("in", "Physical inactivity"), ("aa", "Acute aerobic"), ("ar", "Acute resistance")]
        sig_txts = [
            f"{lbl} {mods[k]['logfc']:+.2f} (FDR {mods[k]['fdr']:.2g})"
            for k, lbl in mod_labels
            if k in mods
        ]
        if sig_txts:
            rel = mm.get("aging_relation")
            rel_txt = f" [{rel.replace('_', ' ')} vs GTEx muscle aging]" if rel else ""
            iv_parts.append(f"MetaMEx human skeletal muscle: {', '.join(sig_txts[:3])}{rel_txt}")
        if hiv.get("mptr_state"):
            mptr_map = {
                "temp_down": "temporarily downregulated during OSKM transient reprogramming",
                "temp_up": "temporarily upregulated during OSKM transient reprogramming",
                "persistent": "persistently expressed somatic-identity gene during OSKM reprogramming",
            }
            iv_parts.append(f"Gill 2022 eLife: {mptr_map.get(hiv['mptr_state'], hiv['mptr_state'])}")
    human_intervention_note = ("; ".join(iv_parts) + ".") if iv_parts else None
    sp = prof.get("senepy")
    senepy_note = (
        f"SenePy 2025 in-vivo human scRNA-seq: senescent in {sp['cell_type_count']} primary human cell types across {sp['tissue_count']} tissues ({', '.join(sp['tissues'][:5])})"
        + (f" [Universal Human SenePy q={sp['universal_qval']:.2e}]" if sp.get("universal_human") and sp.get("universal_qval") is not None else "")
        + (" [includes human hippocampus]" if sp.get("hippocampus_senescent") else "")
        + "."
        if sp
        else None
    )
    sic = prof.get("sc_immune_clock")
    sc_immune_clock_note = (
        f"Li 2025 Nature Aging single-cell immune clock: {sic['direction'].replace('_', ' ')} across {sic['lineage_count']} human immune lineage(s) ({', '.join(f'{k} {v:+.2f}' for k, v in sic['weights'].items())})."
        if sic
        else None
    )
    aw = prof.get("aging_wave")
    if aw:
        wave_lbl = {
            "both_44_and_60": "both Age ~44 (Crest 1) and Age ~60 (Crest 2) nonlinear waves",
            "crest_44_only": "Age ~44 mid-life nonlinear wave (Crest 1 only)",
            "crest_60_only": "Age ~60 late-life nonlinear wave (Crest 2 only)",
            "clustered_only": "longitudinal nonlinear trajectory cluster",
        }.get(aw["wave_class"], aw["wave_class"])
        pat_lbl = {
            "rapid_rise_60": "rapid rise after age ~55-60",
            "rapid_drop_60": "rapid drop after age ~60",
            "rise_to_50_decline_56": "rise to age 50 then decline to 56",
        }.get(aw["trajectory_pattern"], "")
        cl_txt = f"Cluster {aw['primary_cluster']}" if aw.get("primary_cluster") else "Crest pathway"
        if pat_lbl:
            cl_txt += f" ({pat_lbl})"
        aging_wave_note = f"Shen 2024 Nature Aging: {wave_lbl}; {cl_txt}."
    else:
        aging_wave_note = None
    cp = prof.get("centenarian_proteome")
    if cp:
        c_lbl = {
            "youth_preserved": "youth-preserved in 100+y centenarians vs. hospitalized 80-90y geriatric patients",
            "shared_geriatric_aging": "shared chronological aging shift in both 80-90y geriatric and 100+y centenarians",
            "centenarian_extreme": "further shifted in 100+y centenarians beyond 80-90y geriatric levels",
            "centenarian_only": "centenarian-specific plasma shift",
            "age_invariant": "age-invariant across healthy, geriatric, and centenarian cohorts",
        }.get(cp["centenarian_class"], cp["centenarian_class"])
        rep_txt = " [replicated across 3 sites]" if cp.get("replicated_3sites") else ""
        centenarian_note = (
            f"SWISS100 centenarian plasma proteome (Delhaes 2026 Aging Cell): {c_lbl} "
            f"(Geriatric vs Healthy {cp['gh_log2fc']:+.2f}, Centenarian vs Healthy {cp['ch_log2fc']:+.2f}, "
            f"Centenarian vs Geriatric {cp['cg_log2fc']:+.2f} log2FC){rep_txt}."
        )
    else:
        centenarian_note = None
    ch = prof.get("chip")
    if ch:
        parts = []
        if ch.get("somatic_carriers", 0) > 0:
            vaf_txt = f" (median VAF {ch['median_vaf']:.2f})" if ch.get("median_vaf") is not None else ""
            parts.append(f"somatic CHIP driver in {ch['somatic_carriers']:,} UKB carriers{vaf_txt}")
        if ch.get("magma_gw_sig") and ch.get("magma_p") is not None:
            parts.append(f"genome-wide germline CHIP susceptibility ({ch.get('magma_trait')}, MAGMA p={ch['magma_p']:.2e})")
        elif ch.get("st31_prioritized"):
            parts.append("multi-method prioritized germline CHIP locus (ST31)")
        elif ch.get("smr_p") is not None:
            parts.append(f"suggestive CHIP SMR ({ch.get('smr_trait')}, p={ch['smr_p']:.2e})")
        elif ch.get("magma_p") is not None:
            parts.append(f"suggestive germline CHIP MAGMA ({ch.get('magma_trait')}, p={ch['magma_p']:.2e})")
        chip_note = (
            f"Kar 2022 Nature Genetics clonal hematopoiesis (UKB N=200,453): {'; '.join(parts)}; "
            "screen older trial participants for somatic CHIP clone expansion if modulating this pathway."
        )
    else:
        chip_note = None
    mac = prof.get("multi_ancestry_clock")
    if mac and (mac.get("in_organ_clock") or mac.get("in_organismal_clock")):
        mc_parts = []
        if mac.get("clock_organs"):
            mc_parts.append(f"organ-specific clock ({', '.join(mac['clock_organs'])})")
        if mac.get("in_organismal_clock"):
            mc_parts.append("organismal plasma clock")
        pc1_txt = ""
        if mac.get("pc1_ukb") is not None and mac.get("pc1_ckb") is not None and mac.get("pc1_nhs") is not None:
            pc1_txt = f"; cross-ancestry {mac.get('pc1_organ')} PC1 |loading| UKB={abs(mac['pc1_ukb']):.2f}, CKB={abs(mac['pc1_ckb']):.2f}, NHS={abs(mac['pc1_nhs']):.2f}"
        multi_ancestry_clock_note = (
            f"Wang 2026 Nature Aging multi-ancestry plasma clocks (N=48,393 across UKB, CKB, NHS): "
            f"{' and '.join(mc_parts)}{pc1_txt}."
        )
    else:
        multi_ancestry_clock_note = None
    tg = prof.get("telomere_genetics")
    if tg:
        tg_parts = []
        if tg.get("rare_lof_sig") in ("bonferroni", "nominal") and tg.get("rare_lof_beta") is not None and tg.get("rare_lof_p") is not None:
            sig_lbl = "Bonferroni-significant" if tg["rare_lof_sig"] == "bonferroni" else "nominal"
            tg_parts.append(
                f"{sig_lbl} UKB N=200k rare-LoF burden ({tg['rare_lof_beta']:+.3f} SD LTL, p={tg['rare_lof_p']:.2e}, {tg.get('rare_lof_carriers', 0)} carriers)"
            )
        if tg.get("causal_prioritized"):
            tg_parts.append("fine-mapped causal LTL locus")
        elif tg.get("gwas_sentinel"):
            tg_parts.append("genome-wide LTL sentinel locus")
        if tg.get("eqtl_strong_tissues", 0) > 0:
            tg_parts.append(f"strong eQTL coloc in {tg['eqtl_strong_tissues']} tissues")
        if tg.get("pleiotropy_flag") == "cancer_lengthening_risk":
            pleio_warn = (
                " Inhibiting mimics telomere-lengthening human LoF; monitor proliferative cancer/CHIP pleiotropy "
                "(Codd 2021 N=437k MR +1 SD LTL: sarcoma OR 2.52, thyroid OR 2.39, kidney OR 2.12, leukaemia OR 1.86, melanoma OR 1.56)."
            )
        elif tg.get("pleiotropy_flag") == "attrition_cad_fibrosis_risk":
            pleio_warn = (
                " Inhibiting mimics telomere-shortening human LoF; monitor telomere attrition, coronary artery disease "
                "(MR OR 0.87 per +1 SD LTL) and cirrhosis/fibrosis risk (MR OR 0.79 per +1 SD LTL)."
            )
        else:
            pleio_warn = " Track leukocyte telomere length (LTL) as a human pharmacodynamic/safety biomarker."
        telomere_note = f"Codd 2021 Nature Genetics telomere genetics (UKB N=472,174): {'; '.join(tg_parts)}.{pleio_warn}"
    else:
        telomere_note = None
    msc = prof.get("muscle_sc")
    if msc:
        comp_txt = ", ".join(f"{k} ({v})" for k, v in (msc.get("compartments") or {}).items())
        nmj_txt = "; includes NMJ/MTJ/Schwann aging shift" if msc.get("nmj_changed") else ""
        top_txt = "; ".join((msc.get("top_celltypes") or [])[:3])
        muscle_sc_note = (
            f"Kedlian 2024 Nature Aging human skeletal muscle single-cell atlas ({msc['n_sc_celltypes']} scRNA, {msc['n_sn_celltypes']} snRNA cell types): "
            f"{comp_txt}{nmj_txt} (top: {top_txt})."
        )
    else:
        muscle_sc_note = None
    ss = prof.get("sasp_secretome")
    if ss:
        cls_lbl = {
            "core_soluble_sasp": "core soluble SASP secreted across all 3 fibroblast inducers (IR, RAS, ATV)",
            "exosome_sasp": "exosome SASP cargo upregulated",
            "inducer_specific_sasp": "inducer-specific secreted SASP protein",
            "senescence_depleted": "depleted in senescent secretome",
        }.get(ss["sasp_class"], ss["sasp_class"])
        up_txt = f"; max log2FC {ss['max_up_log2fc']:+.2f}" if ss.get("max_up_log2fc") is not None else ""
        cond_txt = f" ({', '.join(ss['conditions_up'])})" if ss.get("conditions_up") else ""
        sasp_secretome_note = (
            f"Basisty 2020 SASP Atlas proteomics (PLOS Biology, CC0 1.0): {cls_lbl} "
            f"({ss['n_up_conditions']} up / {ss['n_down_conditions']} down of {ss['n_sig_conditions']} significant conditions{cond_txt}{up_txt})."
        )
    else:
        sasp_secretome_note = None
    bs = prof.get("brain_seaad")
    if bs:
        b_parts = []
        if bs.get("sst_enrichment") is not None and bs.get("pvalb_enrichment") is not None:
            b_parts.append(
                f"{bs['neuron_vulnerability'].replace('_', ' ')} (Sst {bs['sst_enrichment']:+.2f}, Pvalb {bs['pvalb_enrichment']:+.2f})"
            )
        if bs.get("pathology_modules"):
            b_parts.append(f"modules: {', '.join(bs['pathology_modules'])}")
        brain_seaad_note = f"SEA-AD human cortical atlas (Gabitto 2024 Nature Neuroscience, CC BY 4.0): {'; '.join(b_parts)}."
    else:
        brain_seaad_note = None
    hsc = prof.get("heart_sc")
    adsc = prof.get("adipose_sc")
    sksc = prof.get("skin_sc")
    sc_orgs = prof.get("sc_organs") or []
    sc_org_n = int(prof.get("sc_organ_count") or len(sc_orgs))
    osc_parts: list[str] = []
    if sc_org_n >= 2:
        osc_parts.append(f"Multi-organ single-cell aging ({sc_org_n}/6 organs: {', '.join(sc_orgs)})")
    if hsc:
        h_lbls = [k for k in ("cardiomyocyte", "fibroblast", "vascular", "immune") if hsc.get(f"{k}_dir")]
        if hsc.get("in_snatac_motif"):
            h_lbls.append("snATAC motif")
        h_txt = "/".join(h_lbls) if h_lbls else "cardiac cell types"
        osc_parts.append(f"Heart (Read 2024): {h_txt} ({hsc.get('consensus_direction', 'mixed')})")
    if adsc:
        a_cts = "/".join(list((adsc.get("celltypes_detail") or {}).keys())[:3]) or "adipose clusters"
        whr = ", WHR-correlated" if adsc.get("whr_correlated") else ""
        osc_parts.append(f"Adipose (Whytock 2024): {a_cts} ({adsc.get('consensus_direction', 'mixed')}{whr})")
    if sksc:
        s_cts = "/".join(list((sksc.get("subpops_detail") or {}).keys())[:3]) or "dermal fibroblasts"
        osc_parts.append(f"Skin (Sole-Boldo 2020): {s_cts} ({sksc.get('consensus_direction', 'mixed')})")
    organ_sc_note = ("; ".join(osc_parts) + ".") if osc_parts else None
    da = prof.get("dna_arch")
    loc_sum = prof.get("dna_locus_summary") or {}
    mt = prof.get("mtdna_genetics")
    stis = prof.get("somatic_tissue")
    pan_som = prof.get("pan_tissue_somatic") or []
    trep = prof.get("transient_reprogramming")
    mevo = prof.get("mammal_evolution")
    dna_parts: list[str] = []
    if da:
        fit_lbl = {
            "single_aav": "fits single AAV (<=3.3 kb)",
            "tight_single_aav": "tight single AAV (3.3-4.0 kb)",
            "dual_aav_or_mrna": "dual AAV or LNP-mRNA (4.0-7.5 kb)",
            "crispr_only": "too large for AAV (>7.5 kb, CRISPRa/i)",
            "ncrna_compact": "compact non-coding RNA",
        }.get(da.get("aav_fit") or "", da.get("aav_fit") or "mapped")
        cds_txt = f"{da['cds_bp']:,} bp CDS" if da.get("cds_bp") else "ncRNA"
        chr_txt = f"chr{da['chromosome']}" if da.get("chromosome") else "GRCh38"
        dna_parts.append(f"{chr_txt} ({cds_txt}, {fit_lbl})")
        if da.get("dna_crews"):
            dna_parts.append("crews: " + ", ".join(c.replace("_", " ") for c in da["dna_crews"][:3]))
        if da.get("progeroid_syndromes"):
            dna_parts.append(f"ClinVar progeroid/DNA-instability: {da['progeroid_syndromes'][0]}")
    if loc_sum.get("clinvar_path_total"):
        dna_parts.append(
            f"ClinVar GRCh38 pathogenic: {loc_sum['clinvar_path_total']:,} "
            f"({loc_sum.get('clinvar_abe', 0)} ABE, {loc_sum.get('clinvar_cbe', 0)} CBE, {loc_sum.get('clinvar_prime', 0)} prime/indel)"
        )
    if loc_sum.get("promoter_cpgs"):
        dna_parts.append(f"promoter aging CpGs (+-2 kb TSS): {loc_sum['promoter_cpgs']}")
    if mt:
        mt_lbl = mt.get("mtdna_effect", "").replace("_", " ")
        dna_parts.append(f"mtDNA nuclear control (UKB): {mt_lbl}")
    if len(pan_som) >= 2:
        t_lbls = ", ".join(x.get("tissue_label", x.get("tissue", "")).split(" (")[0].lower() for x in pan_som)
        dna_parts.append(f"pan-tissue normal somatic clones ({len(pan_som)} tissues: {t_lbls})")
    elif stis:
        dna_parts.append(f"normal aging stomach somatic mutations (Coorens 2025): {stis['somatic_mut_count']} muts in {stis['donor_count']} donor(s)")
    elif pan_som:
        x = pan_som[0]
        dna_parts.append(f"normal {x.get('tissue_label', x.get('tissue', '')).lower()} somatic selection ({x.get('study', '')})")
    if trep:
        dna_parts.append(f"transient OSKMLN cell reset (Sarkar 2020): {', '.join(trep['cell_types'])} ({trep['reprog_direction']})")
    if mevo:
        evo_lbl = mevo.get("evolution_class", "").replace("_", " ")
        dna_parts.append(f"61-mammal longevity evolution [non-human comparative] (Kowalczyk 2020): {evo_lbl}")
    dna_genome_note = ("; ".join(dna_parts) + ".") if dna_parts else None
    ukb_cis_instrument = (
        (ukb.get("cis_pqtl_rsid") or f"cis-pQTL (-log10P={ukb['cis_pqtl_log10p']:.1f})")
        if ukb and ukb.get("has_cis_pqtl") and ukb.get("cis_pqtl_log10p") is not None
        else None
    )
    empirical_crispri = (
        {
            "primary_cell_line": ps["primary_cell_line"],
            "has_rpe1_non_cancer": bool(ps["has_rpe1_non_cancer"]),
            "de_gene_count": int(ps["de_gene_count"]),
            "aging_genes_shifted": int(ps["aging_genes_shifted"]),
            "senmayo_down": int(ps["senmayo_down"]),
            "senmayo_up": int(ps["senmayo_up"]),
            "signor_concordant": int(ps["signor_concordant"]),
            "signor_tested": int(ps["signor_tested"]),
            "sasp_induction_caution": bool(
                norm_action == "inhibit" and (int(ps["senmayo_up"]) - int(ps["senmayo_down"])) >= 3
            ),
        }
        if ps
        else None
    )

    blueprint = {
        "recommended_repurposing_drugs": repurposing_drugs,
        "wet_lab_chemical_probes": wet_lab_probes,
        "primary_assay_cell_types": primary_cells,
        "toxicity_monitor_cells": tox_monitor,
        "human_pd_biomarkers": {
            "direct_plasma": (
                {
                    "direction": pb["direction"],
                    "organ_clock": pb.get("organ_clock"),
                    "protage": bool(pb.get("protage")),
                }
                if pb else None
            ),
            "direct_dnam_mortality_cpgs": int(ep.get("mortality_cpgs") or 0) if ep else 0,
            "direct_dnam_clocks": {
                "horvath_cpgs": len(ep.get("horvath_cpgs") or []) if ep else 0,
                "cage_clock_count": int(ep.get("cage_clock_count") or 0) if ep else 0,
            },
            "downstream_counter_aging_plasma": casc["downstream_counter_aging_plasma"],
        },
        "compartment_warning": compartment_warning,
        "sex_dimorphic_note": sex_dimorphic_note,
        "cross_organ_discordance_note": cross_organ_discordance_note,
        "human_intervention_note": human_intervention_note,
        "senepy_note": senepy_note,
        "sc_immune_clock_note": sc_immune_clock_note,
        "aging_wave_note": aging_wave_note,
        "centenarian_note": centenarian_note,
        "chip_note": chip_note,
        "multi_ancestry_clock_note": multi_ancestry_clock_note,
        "telomere_note": telomere_note,
        "muscle_sc_note": muscle_sc_note,
        "sasp_secretome_note": sasp_secretome_note,
        "brain_seaad_note": brain_seaad_note,
        "organ_sc_note": organ_sc_note,
        "dna_genome_note": dna_genome_note,
        "ukb_cis_pqtl_instrument": ukb_cis_instrument,
        "empirical_crispri": empirical_crispri,
        "preclinical_mouse_strategy": mouse_strategy,
        "rebound_loop_count": len(neg_loops),
    }

    return {
        "gene": sym,
        "id": gid,
        "entrez": entrez,
        "action": norm_action,
        "verdict": verdict,
        "counts": counts,
        "summary": summary,
        "checks": checks,
        "blueprint": blueprint,
    }
