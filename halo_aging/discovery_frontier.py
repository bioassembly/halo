"""Pure-stdlib Human Aging Discovery Frontier engine.

Separates Track 1 (ready-to-trial human repurposing targets) from Track 2
(un-drugged novel-drug frontier / dark matter of human aging) using 11
transparent, source-verified human aging evidence lines and HALO's 10-point
Target Risk Check.
"""
from __future__ import annotations

from collections import defaultdict

from halo_aging.stress_test import stress_test_target

EVIDENCE_LINE_LABELS = {
    "SMR_MR": "Causal SMR/MR (Timmers 2020)",
    "UKB_pQTL": "UKB-PPP cis-pQTL (Sun 2023)",
    "SWISS100_youth": "Centenarian youth-preserved (SWISS100)",
    "SenePy_univ": "Universal in-vivo senescence (SenePy 2025)",
    "Basisty_core_SASP": "Core secreted SASP protein (Basisty 2020)",
    "Wang2026_clock": "Multi-ancestry organ clock (Wang 2026)",
    "Codd2021_LTL": "Causal telomere locus (Codd 2021)",
    "Li2025_immune": "Multi-lineage immune clock (Li 2025)",
    "Kedlian2024_MuSC": "MuSC stem-cell aging (Kedlian 2024)",
    "Shen2024_60": "Age ~60 wave crest (Shen 2024)",
    "SEAAD_brain": "Vulnerable aged-brain neurons (SEA-AD 2024)",
    "PanOrgan_SC": "Pan-organ single-cell aging (4+ of 6 human organs)",
}


def _evidence_lines_for_profile(prof: dict) -> list[str]:
    lines: list[str] = []
    if (prof.get("causal_genetics") or {}).get("tier") == "causal_mr":
        lines.append("SMR_MR")
    if (prof.get("ukb_pqtl") or {}).get("has_cis_pqtl"):
        lines.append("UKB_pQTL")
    if (prof.get("centenarian_proteome") or {}).get("centenarian_class") == "youth_preserved":
        lines.append("SWISS100_youth")
    if (prof.get("senepy") or {}).get("universal_human"):
        lines.append("SenePy_univ")
    if (prof.get("sasp_secretome") or {}).get("core_sasp_3inducers"):
        lines.append("Basisty_core_SASP")
    if (prof.get("multi_ancestry_clock") or {}).get("in_organ_clock"):
        lines.append("Wang2026_clock")
    if (prof.get("telomere_genetics") or {}).get("causal_prioritized"):
        lines.append("Codd2021_LTL")
    if ((prof.get("sc_immune_clock") or {}).get("lineage_count") or 0) >= 2:
        lines.append("Li2025_immune")
    if (prof.get("muscle_sc") or {}).get("musc_direction"):
        lines.append("Kedlian2024_MuSC")
    if (prof.get("aging_wave") or {}).get("crest_60"):
        lines.append("Shen2024_60")
    bs = prof.get("brain_seaad")
    if bs and ((bs.get("max_abs_enrichment") or 0.0) >= 2.0 or bs.get("pathology_modules")):
        lines.append("SEAAD_brain")
    if (prof.get("sc_organ_count") or 0) >= 4:
        lines.append("PanOrgan_SC")
    return lines


def _recommended_modality(prof: dict) -> str:
    clin = prof.get("clinical") or {}
    st = prof.get("structure") or {}
    sasp = prof.get("sasp_secretome") or {}
    extracellular = bool(
        clin.get("is_secreted")
        or clin.get("is_membrane")
        or clin.get("ab_tractable")
        or (sasp.get("n_up_conditions") or 0) > 0
    )
    sm_ok = bool(clin.get("sm_tractable") or st.get("protein_class") in ("kinase", "enzyme", "receptor_channel"))
    if extracellular:
        return "Small molecule or antibody" if sm_ok else "Antibody / biologic"
    if sm_ok:
        return "Small molecule"
    if clin.get("protac_tractable"):
        return "PROTAC / molecular glue degrader"
    return "Genetic / RNA therapeutic (siRNA/ASO)"


def _pd_biomarkers(prof: dict) -> list[str]:
    out: list[str] = []
    pb = prof.get("plasma_biomarker")
    if pb and pb.get("direction") in ("increases", "decreases"):
        org = f" ({pb['organ_clock']})" if pb.get("organ_clock") else ""
        out.append(f"Plasma {pb['direction']}{org}")
    mac = prof.get("multi_ancestry_clock")
    if mac and mac.get("in_organ_clock") and mac.get("clock_organs"):
        out.append(f"Wang 2026 {', '.join(mac['clock_organs'])} clock")
    sasp = prof.get("sasp_secretome")
    if sasp and sasp.get("core_sasp_3inducers"):
        out.append("Core secreted SASP protein")
    elif sasp and sasp.get("exosome_up"):
        out.append("Exosome SASP cargo")
    ukb = prof.get("ukb_pqtl")
    if ukb and ukb.get("has_cis_pqtl") and ukb.get("cis_pqtl_rsid"):
        out.append(f"UKB cis-pQTL {ukb['cis_pqtl_rsid']}")
    ep = prof.get("epigenetic_methylation")
    if ep and (ep.get("mortality_cpgs") or 0) > 0:
        out.append(f"{ep['mortality_cpgs']} mortality DNAm CpG(s)")
    return out


def compute_discovery_frontier(
    payload: dict,
    *,
    track: str = "all",
    max_fails: int = 0,
    min_lines: int = 3,
    limit: int = 30,
) -> dict:
    """Rank Track 1 (ready-to-trial repurposing) vs Track 2 (un-drugged aging frontier) targets."""
    norm_track = (track or "all").strip().lower()
    if norm_track not in ("all", "repurpose", "novel"):
        raise ValueError("track must be one of: all, repurpose, novel")
    mf = max(0, min(10, int(max_fails)))
    ml = max(1, min(12, int(min_lines)))
    lim = max(1, min(200, int(limit)))

    profiles = payload.get("gene_profiles") or {}
    proc_names = {p["id"]: p["name"] for p in (payload.get("processes") or ())}

    repurpose_all: list[dict] = []
    novel_all: list[dict] = []
    hallmark_track1: dict[str, int] = defaultdict(int)
    hallmark_track2: dict[str, int] = defaultdict(int)
    hallmark_total: dict[str, int] = defaultdict(int)

    for prof in profiles.values():
        for pid in prof.get("processes") or ():
            hallmark_total[pid] += 1

        ev = _evidence_lines_for_profile(prof)
        if len(ev) < ml:
            continue

        clin = prof.get("clinical") or {}
        scope = clin.get("indication_scope")
        is_non_onc = scope in ("non_oncology_approved", "non_oncology_clinical")
        is_novel_eligible = (
            not is_non_onc
            and clin.get("is_essential") is False
            and not clin.get("is_cancer_driver")
            and int(clin.get("safety_liability_count") or 0) == 0
        )
        if not is_non_onc and not is_novel_eligible:
            continue

        rc = stress_test_target(payload, prof["symbol"], action="inhibit")
        if "error" in rc:
            continue
        fails = int(rc["counts"]["fail"])
        if fails > mf:
            continue

        st = prof.get("structure") or {}
        top_drugs = [
            {"name": d["name"], "stage": d.get("stage")}
            for d in (clin.get("top_drugs") or ())[:4]
        ]
        item = {
            "id": prof["id"],
            "symbol": prof["symbol"],
            "track": "repurpose_ready" if is_non_onc else "novel_frontier",
            "indication_scope": scope or "preclinical",
            "max_clinical_stage": clin.get("max_clinical_stage"),
            "clinical_drug_count": int(clin.get("clinical_drug_count") or 0),
            "top_drugs": top_drugs,
            "hq_probes": list((clin.get("hq_probes") or ())[:3]),
            "verdict": rc["verdict"],
            "risk_counts": rc["counts"],
            "evidence_count": len(ev),
            "evidence_lines": ev,
            "evidence_labels": [EVIDENCE_LINE_LABELS[k] for k in ev],
            "recommended_modality": _recommended_modality(prof),
            "structural_class": st.get("structural_class"),
            "mean_plddt": st.get("mean_plddt"),
            "pdb_count": int(st.get("pdb_count") or 0),
            "pd_biomarkers": _pd_biomarkers(prof),
            "processes": [proc_names.get(pid, pid) for pid in (prof.get("processes") or ())],
            "process_ids": list(prof.get("processes") or ()),
            "sc_organ_count": int(prof.get("sc_organ_count") or 0),
            "sc_organs": list(prof.get("sc_organs") or ()),
        }
        if is_non_onc:
            repurpose_all.append(item)
            for pid in prof.get("processes") or ():
                hallmark_track1[pid] += 1
        else:
            novel_all.append(item)
            for pid in prof.get("processes") or ():
                hallmark_track2[pid] += 1

    repurpose_all.sort(key=lambda r: (-r["evidence_count"], r["risk_counts"]["fail"], r["verdict"] != "ready", r["symbol"]))
    novel_all.sort(key=lambda r: (-r["evidence_count"], r["verdict"] != "ready", r["structural_class"] != "well_ordered", r["symbol"]))

    hallmark_gap_map = [
        {
            "id": p["id"],
            "name": p["name"],
            "total_genes": hallmark_total.get(p["id"], 0),
            "repurpose_ready": hallmark_track1.get(p["id"], 0),
            "novel_frontier": hallmark_track2.get(p["id"], 0),
            "novel_drug_needed": hallmark_track1.get(p["id"], 0) == 0,
        }
        for p in (payload.get("processes") or ())
    ]
    hallmark_gap_map.sort(key=lambda h: (not h["novel_drug_needed"], h["repurpose_ready"], -h["novel_frontier"], h["name"]))

    out = {
        "parameters": {
            "track": norm_track,
            "max_fails": mf,
            "min_lines": ml,
            "limit": lim,
        },
        "evidence_line_catalog": EVIDENCE_LINE_LABELS,
        "summary": {
            "repurpose_total": len(repurpose_all),
            "novel_total": len(novel_all),
            "hallmarks_needing_novel_drugs": sum(1 for h in hallmark_gap_map if h["novel_drug_needed"]),
            "total_hallmarks": len(hallmark_gap_map),
        },
        "repurpose_ready": [] if norm_track == "novel" else repurpose_all[:lim],
        "novel_frontier": [] if norm_track == "repurpose" else novel_all[:lim],
        "hallmark_gap_map": hallmark_gap_map,
    }
    out["markdown"] = discovery_frontier_markdown(out)
    return out


def discovery_frontier_markdown(res: dict) -> str:
    """Format a publication-ready Markdown Human Aging Discovery Brief."""
    s = res["summary"]
    p = res["parameters"]
    lines = [
        "# HALO Human Aging Discovery Frontier Brief",
        "",
        f"Thresholds: **>={p['min_lines']} / 12** independent human aging evidence lines, **<={p['max_fails']}** Risk-Check fails (non-essential, zero safety flags, non-cancer-driver for Track 2).",
        "",
        f"- **Track 1 (Ready-to-Trial Human Repurposing):** {s['repurpose_total']} targets",
        f"- **Track 2 (Un-drugged Novel-Drug Frontier):** {s['novel_total']} targets",
        f"- **Aging hallmarks with 0 Track 1 candidates (new drugs needed):** {s['hallmarks_needing_novel_drugs']} / {s['total_hallmarks']}",
        "",
    ]
    if res["repurpose_ready"]:
        lines.extend([
            "## Track 1: Ready-to-Trial Repurposing Targets",
            "",
            "| Target | Lines | Risk Check | Scope | Top clinical drugs | PD biomarkers |",
            "|---|---:|---|---|---|---|",
        ])
        for r in res["repurpose_ready"]:
            drugs = ", ".join(d["name"] for d in r["top_drugs"][:3]) or "n/a"
            pds = "; ".join(r["pd_biomarkers"][:2]) or "n/a"
            lines.append(
                f"| **{r['symbol']}** | {r['evidence_count']}/12 | `{r['verdict']}` ({r['risk_counts']['fail']}F/{r['risk_counts']['caution']}C) | `{r['indication_scope']}` | {drugs} | {pds} |"
            )
        lines.append("")
    if res["novel_frontier"]:
        lines.extend([
            "## Track 2: Un-drugged Novel-Drug Frontier",
            "",
            "| Target | Lines | Risk Check | Recommended modality | Structure (AlphaFold v6) | PD biomarkers |",
            "|---|---:|---|---|---|---|",
        ])
        for r in res["novel_frontier"]:
            st = f"{(r['structural_class'] or 'n/a').replace('_', ' ')}"
            if r["mean_plddt"] is not None:
                st += f" (pLDDT {r['mean_plddt']:.1f})"
            pds = "; ".join(r["pd_biomarkers"][:2]) or "n/a"
            lines.append(
                f"| **{r['symbol']}** | {r['evidence_count']}/12 | `{r['verdict']}` ({r['risk_counts']['fail']}F/{r['risk_counts']['caution']}C) | {r['recommended_modality']} | {st} | {pds} |"
            )
        lines.append("")
    lines.extend([
        "## 14-Hallmark Translational Gap Map",
        "",
        "| Aging hallmark | Track 1 (repurpose) | Track 2 (novel frontier) | Gap status |",
        "|---|---:|---:|---|",
    ])
    for h in res["hallmark_gap_map"]:
        status = "Novel drug needed" if h["novel_drug_needed"] else "Repurposing available"
        lines.append(f"| {h['name']} | {h['repurpose_ready']} | {h['novel_frontier']} | {status} |")
    lines.append("")
    return "\n".join(lines)
