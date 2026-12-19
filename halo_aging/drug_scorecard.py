"""Unified human translational drug scorecard across all HALO open-license layers.

Synthesizes one structured JSON profile and publication-ready Markdown dossier for any
compound in HALO's clinical drug, SIGNOR modulator, NIH LINCS L1000, Open Targets /
FDA FAERS pharmacovigilance, B3DB blood-brain barrier, or DrugAge / NIA ITP registries.
"""
from __future__ import annotations

from halo_aging.organ_balance import ORGANS, _CRITICAL_HPA_CELLS, _PK_ADME_PREFIXES, canonical_key

_DRUG_SYNONYMS = {
    "sirolimus": "rapamycin",
    "rapamycin": "sirolimus",
    "acetylsalicylic acid": "aspirin",
    "aspirin": "acetylsalicylic acid",
}


def _lookup_keyed(mapping: dict | None, raw_name: str, key: str) -> dict | None:
    if not mapping:
        return None
    for cand in (key, _DRUG_SYNONYMS.get(key), raw_name.strip().lower()):
        if cand and cand in mapping:
            return mapping[cand]
    return None


def _fmt_signed(val: int) -> str:
    return f"+{val}" if val > 0 else str(val)


def build_drug_scorecard(payload: dict, compound: str) -> dict:
    """Build a unified human translational scorecard for any compound across HALO."""
    raw = (compound or "").strip()
    if not raw:
        raise ValueError("Provide a compound name or ChEMBL ID.")
    key = canonical_key(raw)
    alt = _DRUG_SYNONYMS.get(key)
    raw_up = raw.upper()
    prof_by_id = {p["id"]: p for p in (payload.get("gene_profiles") or {}).values()}

    # 1. Clinical drugs (Open Targets 26.09 / ChEMBL)
    clin_matches = []
    for cd in payload.get("clinical_drugs") or ():
        ck = canonical_key(cd["compound"])
        if ck == key or (alt and ck == alt) or (cd.get("chembl_id") or "").upper() == raw_up:
            clin_matches.append(cd)

    # 2. SIGNOR chemical modulators
    signor_matches = []
    for cm in payload.get("chemical_modulators") or ():
        ck = canonical_key(cm["compound"])
        if ck == key or (alt and ck == alt):
            signor_matches.append(cm)

    # 3. NIH LINCS L1000 empirical human cell-line profile
    lincs_rec = None
    lincs_map = payload.get("lincs_l1000_drugs") or {}
    for lkey, rec in lincs_map.items():
        all_keys = {lkey, canonical_key(rec["lincs_name"]), canonical_key(rec["halo_compound"]), *(rec.get("alt_keys") or ())}
        if key in all_keys or (alt and alt in all_keys):
            lincs_rec = rec
            break

    # 4. Pharmacovigilance (Open Targets 26.09 / ChEMBL / FAERS / ClinPGx)
    pv_map = payload.get("drug_pharmacovigilance") or {}
    pv_rec = _lookup_keyed(pv_map, raw, key)
    if not pv_rec and clin_matches:
        cid = (clin_matches[0].get("chembl_id") or "").upper()
        for v in pv_map.values():
            if (v.get("chembl_id") or "").upper() == cid:
                pv_rec = v
                break
    if not pv_rec and lincs_rec:
        pv_rec = _lookup_keyed(pv_map, lincs_rec["halo_compound"], canonical_key(lincs_rec["halo_compound"])) or _lookup_keyed(
            pv_map, lincs_rec["lincs_name"], canonical_key(lincs_rec["lincs_name"])
        )

    # 5. Experimental Blood-Brain Barrier permeability (B3DB)
    bbb_map = payload.get("drug_bbb") or {}
    bbb_rec = _lookup_keyed(bbb_map, raw, key)
    if not bbb_rec and lincs_rec:
        bbb_rec = _lookup_keyed(bbb_map, lincs_rec["halo_compound"], canonical_key(lincs_rec["halo_compound"])) or _lookup_keyed(
            bbb_map, lincs_rec["lincs_name"], canonical_key(lincs_rec["lincs_name"])
        )

    # 6. Non-human NIA ITP UM-HET3 mouse cohorts
    itp_rec = None
    for row in payload.get("nia_itp_outcomes") or ():
        ik = canonical_key(row["compound"])
        if ik == key or (alt and ik == alt):
            itp_rec = row
            break

    # 7. Experimental senolytic ground truth (Smer-Barreto 2023, CC BY 4.0)
    sen_map = payload.get("drug_senolytics") or {}
    sen_rec = _lookup_keyed(sen_map, raw, key)
    if not sen_rec and lincs_rec:
        sen_rec = _lookup_keyed(sen_map, lincs_rec["halo_compound"], canonical_key(lincs_rec["halo_compound"])) or _lookup_keyed(
            sen_map, lincs_rec["lincs_name"], canonical_key(lincs_rec["lincs_name"])
        )

    if not any((clin_matches, signor_matches, lincs_rec, pv_rec, bbb_rec, itp_rec, sen_rec)):
        raise LookupError(f"Compound '{raw}' was not found in HALO's clinical, SIGNOR, LINCS L1000, pharmacovigilance, B3DB, senolytic, or NIA ITP registries.")

    # Resolve canonical display name and catalog metadata
    display_name = (
        clin_matches[0]["compound"]
        if clin_matches
        else (lincs_rec["halo_compound"] if lincs_rec else (signor_matches[0]["compound"] if signor_matches else (itp_rec["compound"] if itp_rec else raw)))
    )
    chembl_id = (
        (clin_matches[0].get("chembl_id") or "")
        if clin_matches
        else ((pv_rec.get("chembl_id") or "") if pv_rec else "")
    )
    catalog_sources: list[str] = []
    if clin_matches:
        catalog_sources.append("clinical")
    if signor_matches:
        catalog_sources.append("signor")
    if lincs_rec:
        catalog_sources.append("lincs_l1000")
    if pv_rec:
        catalog_sources.append("pharmacovigilance")
    if bbb_rec:
        catalog_sources.append("b3db")
    if itp_rec:
        catalog_sources.append("nia_itp_mouse")
    if sen_rec:
        catalog_sources.append("senolytic_screen")

    # Merge unique targets
    target_seen: set[tuple[str, str]] = set()
    raw_targets: list[dict] = []
    drugage_summary = None
    max_stage = None
    non_oncology = False
    indication_scope = "preclinical"
    for cd in clin_matches:
        if cd.get("max_stage") and not max_stage:
            max_stage = cd["max_stage"]
        if cd.get("non_oncology"):
            non_oncology = True
        if cd.get("indication_scope"):
            indication_scope = cd["indication_scope"]
        if cd.get("drugage") and not drugage_summary:
            drugage_summary = cd["drugage"]
        for t in cd.get("targets") or ():
            tk = (t["gene_id"], t.get("polarity") or "unknown")
            if tk not in target_seen:
                target_seen.add(tk)
                raw_targets.append({
                    "gene_id": t["gene_id"],
                    "symbol": t["symbol"],
                    "polarity": t.get("polarity") or "unknown",
                    "action_type": t.get("action_type") or "",
                })
    for cm in signor_matches:
        if cm.get("drugage") and not drugage_summary:
            drugage_summary = cm["drugage"]
        tk = (cm["gene_id"], cm.get("polarity") or "unknown")
        if tk not in target_seen:
            target_seen.add(tk)
            raw_targets.append({
                "gene_id": cm["gene_id"],
                "symbol": cm["gene"],
                "polarity": cm.get("polarity") or "unknown",
                "action_type": "SIGNOR",
            })
    if pv_rec and not pv_rec.get("withdrawn") and pv_rec.get("max_stage") in ("APPROVAL", "PHASE_4") and max_stage not in ("APPROVAL", "PHASE_4"):
        max_stage = pv_rec["max_stage"]
    if not max_stage and lincs_rec and lincs_rec.get("max_stage"):
        max_stage = lincs_rec["max_stage"]
    if not max_stage and pv_rec and pv_rec.get("max_stage"):
        max_stage = pv_rec["max_stage"]

    # Enrich targets & compute target-level human safety
    high_flags: list[str] = []
    mod_flags: list[str] = []
    peaks = {ck: 0.0 for ck, _ in _CRITICAL_HPA_CELLS}
    enriched_targets: list[dict] = []
    for t in raw_targets:
        prof = prof_by_id.get(t["gene_id"])
        crit_hits: list[str] = []
        if prof:
            sc_cells = (prof.get("single_cell") or {}).get("cells") or {}
            for ck, clbl in _CRITICAL_HPA_CELLS:
                val = float(sc_cells.get(ck) or 0.0)
                if val > peaks[ck]:
                    peaks[ck] = val
                if val >= 50.0:
                    msg = f"{clbl} {val:.0f} nCPM ({prof['symbol']})"
                    high_flags.append(msg)
                    crit_hits.append(msg)
                elif val >= 15.0:
                    msg = f"{clbl} {val:.0f} nCPM ({prof['symbol']})"
                    mod_flags.append(msg)
                    crit_hits.append(msg)
            if (prof.get("clinical_trials") or {}).get("safety_stopped", 0) > 0:
                high_flags.append(f"Safety-stopped trial ({prof['symbol']})")
            if t["polarity"] == "inhibits" and (prof.get("clinical") or {}).get("is_essential") is True:
                mod_flags.append(f"Essential gene ({prof['symbol']})")
            if (prof.get("clinical") or {}).get("safety_liability_count", 0) > 0:
                mod_flags.append(f"OT safety flag ({prof['symbol']})")
            chip_info = prof.get("chip") or {}
            if chip_info.get("somatic_carriers", 0) > 0:
                mod_flags.append(f"CHIP somatic driver ({prof['symbol']}, {chip_info['somatic_carriers']} UKB carriers)")
            enriched_targets.append({
                **t,
                "is_essential": (prof.get("clinical") or {}).get("is_essential"),
                "chip_role": chip_info.get("chip_role"),
                "aging_wave": (prof.get("aging_wave") or {}).get("wave_class"),
                "centenarian_class": (prof.get("centenarian_proteome") or {}).get("centenarian_class"),
                "critical_cells": crit_hits,
            })
        else:
            enriched_targets.append({**t, "is_essential": None, "chip_role": None, "aging_wave": None, "centenarian_class": None, "critical_cells": []})

    if pv_rec and pv_rec.get("withdrawn"):
        high_flags.insert(0, "Market withdrawn")
    elif pv_rec and pv_rec.get("black_box_warning"):
        mod_flags.insert(0, "FDA black-box warning")

    seen_f: set[str] = set()
    flags = [f for f in (*high_flags, *mod_flags) if not (f in seen_f or seen_f.add(f))][:6]
    risk = "high" if (high_flags or len(mod_flags) >= 2) else ("moderate" if len(mod_flags) == 1 else "low")

    # Pharmacovigilance & PK/ADME summary
    pv_summary = None
    if pv_rec:
        pgx_genes = list(pv_rec.get("pgx_genes") or ())
        pk_genes = sorted(g for g in pgx_genes if g.startswith(_PK_ADME_PREFIXES))
        pv_summary = {
            "chembl_id": pv_rec.get("chembl_id"),
            "withdrawn": bool(pv_rec.get("withdrawn")),
            "black_box_warning": bool(pv_rec.get("black_box_warning")),
            "toxicity_classes": list(pv_rec.get("toxicity_classes") or ()),
            "warning_summary": pv_rec.get("warning_summary"),
            "faers_total_signals": int(pv_rec.get("faers_total_signals") or 0),
            "top_faers_events": list(pv_rec.get("top_faers_events") or ())[:6],
            "pgx_variant_count": int(pv_rec.get("pgx_variant_count") or 0),
            "pk_adme_genes": pk_genes[:10],
        }

    # LINCS 10-organ summary
    lincs_summary = None
    if lincs_rec:
        scores = {o: int((lincs_rec.get("organ_scores") or {}).get(o, 0)) for o in ORGANS}
        lincs_summary = {
            "lincs_name": lincs_rec["lincs_name"],
            "organ_scores": scores,
            "reverses_organs": list(lincs_rec.get("reverses_organs") or ()),
            "aggravates_organs": list(lincs_rec.get("aggravates_organs") or ()),
            "total_organ_net": sum(scores.values()),
            "senmayo_down": int(lincs_rec.get("senmayo_down") or 0),
            "senmayo_up": int(lincs_rec.get("senmayo_up") or 0),
            "senmayo_net": int(lincs_rec.get("senmayo_net") or 0),
        }

    # BBB summary with CNS access / sparing advisory
    bbb_summary = None
    if bbb_rec:
        bcls = bbb_rec["bbb_class"]
        advisory = "BBB+ CNS-penetrant" if bcls == "BBB+" else "BBB- peripherally restricted"
        if lincs_summary:
            if bcls == "BBB-" and "brain" in lincs_summary["reverses_organs"]:
                advisory = "BBB- brain access barrier: cell-line signature reverses brain aging, but drug does not cross human BBB"
            elif bcls == "BBB-" and "brain" in lincs_summary["aggravates_organs"]:
                advisory = "BBB- CNS-sparing: cell-line signature aggravates brain aging, but peripheral restriction shields CNS"
            elif bcls == "BBB+" and "brain" in lincs_summary["aggravates_organs"]:
                advisory = "BBB+ CNS exposure caution: crosses BBB and aggravates brain aging signature in human cells"
            elif bcls == "BBB+" and "brain" in lincs_summary["reverses_organs"]:
                advisory = "BBB+ CNS-penetrant brain aging reverser"
        bbb_summary = {
            "bbb_class": bcls,
            "logbb": bbb_rec.get("logbb"),
            "advisory": advisory,
        }

    ex_conc = lincs_rec.get("exercise_concordance") if lincs_rec else None

    highlights: list[str] = []
    if clin_matches:
        highlights.append(f"Clinical stage: {max_stage or 'clinical'} ({'non-oncology' if non_oncology else indication_scope.replace('_', ' ')})")
    elif max_stage:
        highlights.append(f"Clinical stage: {max_stage}")
    if lincs_summary:
        highlights.append(
            f"10-organ GTEx x LINCS balance: reverses {len(lincs_summary['reverses_organs'])} ({', '.join(lincs_summary['reverses_organs']) or 'none'}), "
            f"aggravates {len(lincs_summary['aggravates_organs'])} ({', '.join(lincs_summary['aggravates_organs']) or 'none'}), "
            f"SenMayo SASP net {_fmt_signed(lincs_summary['senmayo_net'])}"
        )
    if ex_conc:
        highlights.append(
            f"MetaMEx human skeletal muscle (66 trials): {ex_conc['flag'].replace('_', ' ')} "
            f"(TR {_fmt_signed(ex_conc['tr_net'])}, IN {_fmt_signed(ex_conc['in_net'])})"
        )
    if bbb_summary:
        highlights.append(f"Blood-brain barrier (B3DB): {bbb_summary['advisory']}")
    if sen_rec:
        sen_lbl = {
            "peer_reviewed_senolytic": "Peer-reviewed experimental senolytic",
            "patent_claim_senolytic": "Patent-claimed senolytic (verify peer-reviewed replication)",
            "screened_negative": "Screened negative in Smer-Barreto 2023 senolytic library",
        }.get(sen_rec["senolytic_class"], sen_rec["senolytic_class"])
        src_txt = f" ({sen_rec['evidence_source']})" if sen_rec.get("evidence_source") and sen_rec["senolytic_class"] != "screened_negative" else ""
        highlights.append(f"Senolytic ground truth (Smer-Barreto 2023): {sen_lbl}{src_txt}")
    if pv_summary and (pv_summary["withdrawn"] or pv_summary["black_box_warning"] or pv_summary["faers_total_signals"]):
        highlights.append(
            f"Pharmacovigilance: withdrawn={'YES' if pv_summary['withdrawn'] else 'no'}, "
            f"black-box={'YES' if pv_summary['black_box_warning'] else 'no'}, "
            f"FAERS signals={pv_summary['faers_total_signals']}, PK/ADME genes={', '.join(pv_summary['pk_adme_genes'][:4]) or 'none'}"
        )
    if itp_rec:
        highlights.append(
            f"Non-human NIA ITP mouse lifespan: {itp_rec['verdict'].replace('_', ' ')} "
            f"({itp_rec['sig_increases']}/{itp_rec['cohorts']} cohorts)"
        )

    scorecard = {
        "compound": display_name,
        "compound_key": canonical_key(display_name),
        "chembl_id": chembl_id or None,
        "catalog_sources": catalog_sources,
        "is_clinical": bool(clin_matches),
        "max_stage": max_stage,
        "non_oncology": non_oncology,
        "indication_scope": indication_scope,
        "targets": enriched_targets,
        "safety_summary": {
            "risk": risk,
            "flags": flags,
            "critical_cell_peaks": {k: round(v, 1) for k, v in peaks.items()},
        },
        "pharmacovigilance": pv_summary,
        "bbb_permeability": bbb_summary,
        "lincs_organs": lincs_summary,
        "exercise_concordance": ex_conc,
        "senolytic_status": (
            {
                "senolytic_class": sen_rec["senolytic_class"],
                "is_senolytic": bool(sen_rec["is_senolytic"]),
                "evidence_source": sen_rec.get("evidence_source") or "",
                "library": sen_rec.get("library") or "",
            }
            if sen_rec
            else None
        ),
        "non_human_models": {
            "drugage": drugage_summary,
            "nia_itp": itp_rec,
        },
        "highlights": highlights,
    }
    scorecard["markdown"] = drug_scorecard_markdown(scorecard)
    return scorecard


def drug_scorecard_markdown(sc: dict) -> str:
    """Render a deterministic Markdown Drug Translational Dossier from a scorecard."""
    lines = [
        f"# HALO Human Translational Drug Dossier: {sc['compound']}",
        "",
        f"- **Clinical stage & scope:** {sc['max_stage'] or 'Preclinical'} ({'non-oncology' if sc['non_oncology'] else sc['indication_scope'].replace('_', ' ')})"
        + (f" | **ChEMBL ID:** `{sc['chembl_id']}`" if sc.get("chembl_id") else ""),
        f"- **Data layers matched:** {', '.join(sc['catalog_sources'])}",
        f"- **Human safety risk verdict:** `{sc['safety_summary']['risk'].upper()}`"
        + (f" ({'; '.join(sc['safety_summary']['flags'])})" if sc["safety_summary"]["flags"] else " (no HPA, withdrawal, black-box, or trial-stop flags)"),
        "",
        "## 1. Direct HALO Aging Targets & Human Safety",
        "",
    ]
    if sc["targets"]:
        lines.append("| Target | Polarity | Essentiality | Aging wave (Shen 2024) | Centenarians (SWISS100) | CHIP / HPA flags |")
        lines.append("|---|---|---|---|---|---|")
        for t in sc["targets"]:
            ess = "Essential" if t["is_essential"] is True else ("Non-essential" if t["is_essential"] is False else "n/a")
            flag_parts = [*(t.get("critical_cells") or ())]
            if t.get("chip_role"):
                flag_parts.append(f"CHIP: {t['chip_role'].replace('_', ' ')}")
            lines.append(
                f"| **{t['symbol']}** | {t['polarity']} | {ess} | {(t.get('aging_wave') or 'n/a').replace('_', ' ')} | "
                f"{(t.get('centenarian_class') or 'n/a').replace('_', ' ')} | {'; '.join(flag_parts) or 'None'} |"
            )
    else:
        lines.append("No direct HALO 1,060-gene target annotation in ChEMBL/SIGNOR; evaluated via empirical human cell-line / pharmacovigilance profiles.")

    pv = sc.get("pharmacovigilance")
    lines.extend(["", "## 2. Human Pharmacovigilance, FDA FAERS & PK/ADME (Open Targets 26.09)", ""])
    if pv:
        lines.append(f"- **Market withdrawn:** {'YES' if pv['withdrawn'] else 'No'} | **FDA Black-Box Warning:** {'YES' if pv['black_box_warning'] else 'No'}")
        if pv["toxicity_classes"]:
            lines.append(f"- **ChEMBL toxicity classes:** {', '.join(pv['toxicity_classes'])}")
        lines.append(
            f"- **FDA FAERS post-marketing signals ({pv['faers_total_signals']} total):** "
            + (", ".join(f"{e['name']} (LLR {e['llr']:.1f})" for e in pv["top_faers_events"]) or "None recorded")
        )
        lines.append(
            f"- **ClinPGx PK/ADME clearance & transporter genes ({pv['pgx_variant_count']} variants):** "
            + (", ".join(pv["pk_adme_genes"]) or "None")
        )
    else:
        lines.append("No ChEMBL / FDA FAERS pharmacovigilance record matched.")

    bbb = sc.get("bbb_permeability")
    lines.extend(["", "## 3. Blood-Brain Barrier Permeability (B3DB, CC0 1.0)", ""])
    if bbb:
        lb = f" (logBB {bbb['logbb']:.2f})" if bbb.get("logbb") is not None else ""
        lines.append(f"- **Class:** `{bbb['bbb_class']}`{lb} | **Advisory:** {bbb['advisory']}")
    else:
        lines.append("Not measured in B3DB experimental BBB dataset.")

    lo = sc.get("lincs_organs")
    lines.extend(["", "## 4. Empirical Human 10-Organ Aging & SASP Balance (NIH LINCS L1000 x GTEx v8)", ""])
    if lo:
        lines.append(
            f"- **LINCS L1000 profile (`{lo['lincs_name']}`):** Reverses {len(lo['reverses_organs'])} organs ({', '.join(lo['reverses_organs']) or 'none'}), "
            f"aggravates {len(lo['aggravates_organs'])} ({', '.join(lo['aggravates_organs']) or 'none'}), "
            f"total organ net {_fmt_signed(lo['total_organ_net'])}; SenMayo SASP {lo['senmayo_down']} down / {lo['senmayo_up']} up (net {_fmt_signed(lo['senmayo_net'])})"
        )
        lines.append("")
        lines.append("| Organ | Score | Status |")
        lines.append("|---|---:|---|")
        for o in ORGANS:
            v = lo["organ_scores"].get(o, 0)
            st = "Reverses aging" if v >= 2 else ("Aggravates aging" if v <= -2 else "Neutral")
            lines.append(f"| {o} | {_fmt_signed(v)} | {st} |")
    else:
        lines.append("Not profiled in HALO's 587 NIH LINCS L1000 consensus signatures.")

    ex = sc.get("exercise_concordance")
    lines.extend(["", "## 5. Human Skeletal-Muscle Exercise vs. Disuse Check (MetaMEx, 66 Trials)", ""])
    if ex:
        lines.append(
            f"- **Classification:** `{ex['flag'].replace('_', ' ')}` "
            f"(Resistance training net {_fmt_signed(ex['tr_net'])} [{ex['tr_concordant']}/{ex['tr_discordant']}]; "
            f"Physical inactivity reversal {_fmt_signed(ex['in_net'])} [{ex['in_reverses']} rev / {ex['in_mimics']} mimic])"
        )
    else:
        lines.append("Requires NIH LINCS L1000 profile for MetaMEx concordance scoring.")

    sen = sc.get("senolytic_status")
    lines.extend(["", "## 6. Experimental Senolytic Ground Truth (Smer-Barreto 2023, CC BY 4.0)", ""])
    if sen:
        lines.append(
            f"- **Classification:** `{sen['senolytic_class'].replace('_', ' ')}`"
            + (f" ({sen['evidence_source']})" if sen.get("evidence_source") else "")
            + (f" | Library: {sen['library']}" if sen.get("library") else "")
        )
    else:
        lines.append("Not included in the 2,523-compound Smer-Barreto 2023 senolytic screening corpus.")

    nh = sc.get("non_human_models") or {}
    lines.extend(["", "## 7. Strictly Separated Non-Human Model Lifespan Ground Truth (DrugAge 5 / NIA ITP)", ""])
    itp = nh.get("nia_itp")
    da = nh.get("drugage")
    if itp:
        m_txt = f"{itp['male_best_pct']:+.1f}%" if itp.get("male_best_pct") is not None else "n/a"
        f_txt = f"{itp['female_best_pct']:+.1f}%" if itp.get("female_best_pct") is not None else "n/a"
        lines.append(
            f"- **NIA ITP UM-HET3 mice (non-human):** `{itp['verdict'].replace('_', ' ')}` "
            f"({itp['sig_increases']} significant increases / {itp['cohorts']} cohorts; male best {m_txt}, female best {f_txt}; PMIDs: {', '.join(itp.get('pmids') or ())})"
        )
    elif da:
        lines.append(
            f"- **HAGR DrugAge build 5 (non-human):** {da['significant_increases']}/{da['assays']} significant lifespan increases across {', '.join(da.get('species') or ())}"
        )
    else:
        lines.append("No HAGR DrugAge 5 or NIA ITP mouse lifespan record matched.")

    lines.extend([
        "",
        "---",
        "Generated locally by HALO (https://bioassembly.github.io/halo/). Research catalogue only; not for clinical decision-making.",
    ])
    return "\n".join(lines) + "\n"


def compare_drugs(payload: dict, compound_a: str, compound_b: str) -> dict:
    """Compare any two HALO compounds head-to-head across targets, 3-pillar safety, BBB, LINCS organs, MetaMEx, senolytics, and ITP."""
    sc_a = build_drug_scorecard(payload, compound_a)
    sc_b = build_drug_scorecard(payload, compound_b)
    if sc_a["compound_key"] == sc_b["compound_key"]:
        raise ValueError("Choose two distinct compounds to compare.")

    targets_a = {t["symbol"] for t in sc_a["targets"]}
    targets_b = {t["symbol"] for t in sc_b["targets"]}
    shared_targets = sorted(targets_a & targets_b)

    peaks_a = sc_a["safety_summary"]["critical_cell_peaks"]
    peaks_b = sc_b["safety_summary"]["critical_cell_peaks"]
    overlapping_hpa = [
        clbl
        for ck, clbl in _CRITICAL_HPA_CELLS
        if float(peaks_a.get(ck) or 0.0) >= 15.0 and float(peaks_b.get(ck) or 0.0) >= 15.0
    ]

    faers_a = {e["name"].lower(): e["name"] for e in ((sc_a.get("pharmacovigilance") or {}).get("top_faers_events") or ())}
    faers_b = {e["name"].lower(): e["name"] for e in ((sc_b.get("pharmacovigilance") or {}).get("top_faers_events") or ())}
    shared_faers = sorted(faers_a[k] for k in (set(faers_a) & set(faers_b)))

    pk_a = set((sc_a.get("pharmacovigilance") or {}).get("pk_adme_genes") or ())
    pk_b = set((sc_b.get("pharmacovigilance") or {}).get("pk_adme_genes") or ())
    shared_pk = sorted(pk_a & pk_b)

    withdrawn_any = bool((sc_a.get("pharmacovigilance") or {}).get("withdrawn") or (sc_b.get("pharmacovigilance") or {}).get("withdrawn"))
    interaction_flags: list[str] = []
    if withdrawn_any:
        interaction_flags.append("Market-withdrawn drug in pair")
    if shared_targets:
        interaction_flags.append(f"Shared HALO target(s): {', '.join(shared_targets)}")
    if overlapping_hpa:
        interaction_flags.append(f"Overlapping HPA vital cells (>=15 nCPM): {', '.join(overlapping_hpa)}")
    if shared_faers:
        interaction_flags.append(f"Shared FDA FAERS signals: {', '.join(shared_faers[:4])}")
    if shared_pk:
        interaction_flags.append(f"Shared ClinPGx PK/ADME genes: {', '.join(shared_pk[:5])}")

    risk_rank = {"low": 0, "moderate": 1, "high": 2}
    worst_single = sc_a["safety_summary"]["risk"] if risk_rank[sc_a["safety_summary"]["risk"]] >= risk_rank[sc_b["safety_summary"]["risk"]] else sc_b["safety_summary"]["risk"]
    if withdrawn_any or overlapping_hpa or shared_targets:
        interaction_risk = "high"
    elif shared_faers or shared_pk:
        interaction_risk = "high" if worst_single == "high" else "moderate"
    else:
        interaction_risk = worst_single

    three_pillar_clean = not any((withdrawn_any, shared_targets, overlapping_hpa, shared_faers, shared_pk))

    combined_lincs = None
    la = sc_a.get("lincs_organs")
    lb = sc_b.get("lincs_organs")
    if la and lb:
        comb_scores = {o: int(la["organ_scores"][o]) + int(lb["organ_scores"][o]) for o in ORGANS}
        comb_rev = [o for o in ORGANS if comb_scores[o] >= 2]
        comb_agg = [o for o in ORGANS if comb_scores[o] <= -2]
        rescued_a = sorted(o for o in la["aggravates_organs"] if lb["organ_scores"][o] >= 2)
        rescued_b = sorted(o for o in lb["aggravates_organs"] if la["organ_scores"][o] >= 2)
        combined_lincs = {
            "organ_scores": comb_scores,
            "combined_reverses": comb_rev,
            "combined_aggravates": comb_agg,
            "combined_net": sum(comb_scores.values()),
            "combined_senmayo_net": int(la["senmayo_net"]) + int(lb["senmayo_net"]),
            "rescued_from_a": rescued_a,
            "rescued_from_b": rescued_b,
        }

    comp = {
        "drug_a": sc_a,
        "drug_b": sc_b,
        "shared_targets": shared_targets,
        "interaction_audit": {
            "three_pillar_clean": three_pillar_clean,
            "interaction_risk": interaction_risk,
            "overlapping_hpa_cells": overlapping_hpa,
            "shared_faers_events": shared_faers,
            "shared_pk_genes": shared_pk,
            "flags": interaction_flags,
        },
        "combined_lincs_organs": combined_lincs,
    }
    comp["markdown"] = drug_comparison_markdown(comp)
    return comp


def drug_comparison_markdown(comp: dict) -> str:
    """Render a deterministic Markdown Head-to-Head Drug Comparison Dossier."""
    a = comp["drug_a"]
    b = comp["drug_b"]
    ia = comp["interaction_audit"]
    lines = [
        f"# HALO Head-to-Head Human Drug Comparison: {a['compound']} vs. {b['compound']}",
        "",
        f"- **3-Pillar Interaction Verdict:** `{'CLEAN' if ia['three_pillar_clean'] else ia['interaction_risk'].upper()}`"
        + (f" ({'; '.join(ia['flags'])})" if ia["flags"] else " (0 shared targets, 0 HPA overlap, 0 shared FAERS, 0 shared PK/ADME)"),
        "",
        "| Dimension | " + a["compound"] + " | " + b["compound"] + " |",
        "|---|---|---|",
        f"| **Clinical stage & scope** | {a['max_stage'] or 'Preclinical'} ({'non-oncology' if a['non_oncology'] else a['indication_scope'].replace('_', ' ')}) | {b['max_stage'] or 'Preclinical'} ({'non-oncology' if b['non_oncology'] else b['indication_scope'].replace('_', ' ')}) |",
        f"| **Human safety risk** | `{a['safety_summary']['risk']}` | `{b['safety_summary']['risk']}` |",
        f"| **Direct HALO targets** | {', '.join(t['symbol'] for t in a['targets'][:5]) or 'None'} | {', '.join(t['symbol'] for t in b['targets'][:5]) or 'None'} |",
        f"| **Blood-brain barrier (B3DB)** | {a['bbb_permeability']['bbb_class'] if a.get('bbb_permeability') else 'n/a'} | {b['bbb_permeability']['bbb_class'] if b.get('bbb_permeability') else 'n/a'} |",
        f"| **MetaMEx human muscle** | {(a['exercise_concordance']['flag'].replace('_', ' ') if a.get('exercise_concordance') else 'n/a')} | {(b['exercise_concordance']['flag'].replace('_', ' ') if b.get('exercise_concordance') else 'n/a')} |",
        f"| **Senolytic screen (Smer-Barreto 2023)** | {(a['senolytic_status']['senolytic_class'].replace('_', ' ') if a.get('senolytic_status') else 'Not screened')} | {(b['senolytic_status']['senolytic_class'].replace('_', ' ') if b.get('senolytic_status') else 'Not screened')} |",
        f"| **FDA FAERS / Boxed** | {(str(a['pharmacovigilance']['faers_total_signals']) + (' boxed' if a['pharmacovigilance']['black_box_warning'] else '')) if a.get('pharmacovigilance') else 'n/a'} | {(str(b['pharmacovigilance']['faers_total_signals']) + (' boxed' if b['pharmacovigilance']['black_box_warning'] else '')) if b.get('pharmacovigilance') else 'n/a'} |",
        f"| **Non-human NIA ITP mice** | {(a['non_human_models']['nia_itp']['verdict'].replace('_', ' ') if a['non_human_models'].get('nia_itp') else 'Not tested')} | {(b['non_human_models']['nia_itp']['verdict'].replace('_', ' ') if b['non_human_models'].get('nia_itp') else 'Not tested')} |",
    ]
    cl = comp.get("combined_lincs_organs")
    if cl:
        lines.extend([
            "",
            "## Combined 10-Organ Aging Balance (GTEx v8 x NIH LINCS L1000)",
            "",
            f"- **Combined organs reversed ({len(cl['combined_reverses'])}):** {', '.join(cl['combined_reverses']) or 'none'}",
            f"- **Combined organs aggravated ({len(cl['combined_aggravates'])}):** {', '.join(cl['combined_aggravates']) or 'none'}",
            f"- **Combined 10-organ net:** {_fmt_signed(cl['combined_net'])} | **Combined SenMayo SASP net:** {_fmt_signed(cl['combined_senmayo_net'])}",
            f"- **Trade-offs rescued:** {a['compound']} rescued by {b['compound']}: {', '.join(cl['rescued_from_a']) or 'none'}; {b['compound']} rescued by {a['compound']}: {', '.join(cl['rescued_from_b']) or 'none'}",
        ])
    lines.extend([
        "",
        "---",
        "Generated locally by HALO (https://bioassembly.github.io/halo/). Research catalogue only; not for clinical decision-making.",
    ])
    return "\n".join(lines) + "\n"
