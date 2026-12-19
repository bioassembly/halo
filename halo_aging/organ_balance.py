"""Pure-stdlib cross-organ human aging drug trade-off audit and 2-drug balancer.

Combines NIH GTEx v8 10-organ chronological aging DEGs with NIH LINCS L1000 empirical human
cell-line drug perturbation profiles, Open Targets / ChEMBL clinical indication precedence,
and Human Protein Atlas 26.0 single-cell toxicity baselines to:
1. Audit all 587 HALO compounds across 10 human aging organs (identifying zero-aggravation
   broad-spectrum candidates vs cross-organ trade-offs).
2. Given an anchor drug with organ liabilities (e.g. Dexamethasone, Alpelisib, Metformin,
   Sirolimus/Rapamycin, Trametinib, Dasatinib), solve for complementary partner compounds
   whose empirical organ signatures offset the anchor's aggravated organs without
   overlapping HPA single-cell toxicity.
"""
from __future__ import annotations

import re

ORGANS = (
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

_CRITICAL_HPA_CELLS = (
    ("platelets", "Platelets"),
    ("cardiomyocytes", "Cardiomyocytes"),
    ("brain_neurons", "Brain neurons"),
    ("hepatocytes", "Hepatocytes"),
)

_PK_ADME_PREFIXES = (
    "CYP", "UGT", "SLCO", "SLC", "ABCB", "ABCG", "ABCC", "NAT",
    "TPMT", "DPYD", "NUDT15", "COMT", "VKORC1", "G6PD", "CES",
    "SULT", "FMO", "GST", "NR1I2", "POR",
)

_SALT_SUFFIX_RE = re.compile(
    r"\s+(?:anhydrous|hydrochloride|dihydrochloride|mesylate|dimesylate|maleate|sodium|disodium|"
    r"potassium|sulfate|citrate|carbonate|fumarate|tartrate|tosylate|calcium|acetate|benzoate|"
    r"phosphate|pamoate|pidolate|propanediol|l-proline|hemifumarate|succinate|malate|besylate|"
    r"bromide|chloride|nitrate|gluconate|lactate|oxalate|triflate|tromethamine|olamine|meglumine)$",
    re.IGNORECASE,
)

_STAGE_RANK = {
    "APPROVAL": 5,
    "PHASE_4": 4,
    "PHASE_3": 3,
    "PHASE_2_3": 2,
    "PHASE_2": 2,
    "PHASE_1_2": 1,
    "PHASE_1": 1,
}


def canonical_key(raw: str) -> str:
    k = raw.strip().lower()
    for _ in range(2):
        nxt = _SALT_SUFFIX_RE.sub("", k).strip()
        if nxt == k or len(nxt) < 4:
            break
        k = nxt
    return k


def _compound_meta_map(payload: dict) -> dict[str, dict]:
    """Map canonical compound key to clinical indication scope, targets, and HPA safety."""
    profiles = payload.get("gene_profiles") or {}
    prof_by_id = {p["id"]: p for p in profiles.values()}

    meta: dict[str, dict] = {}
    for cd in payload.get("clinical_drugs") or ():
        key = canonical_key(cd["compound"])
        rec = meta.get(key)
        targets = [
            {"gene_id": t["gene_id"], "symbol": t["symbol"], "polarity": t.get("polarity", "unknown")}
            for t in (cd.get("targets") or ())
        ]
        if rec is None:
            meta[key] = {
                "non_oncology": bool(cd.get("non_oncology")),
                "indication_scope": cd.get("indication_scope") or "unspecified",
                "targets": targets,
            }
        else:
            if cd.get("non_oncology"):
                rec["non_oncology"] = True
                if rec["indication_scope"] not in ("non_oncology_approved", "non_oncology_clinical"):
                    rec["indication_scope"] = cd.get("indication_scope") or rec["indication_scope"]
            seen = {(t["gene_id"], t["polarity"]) for t in rec["targets"]}
            for t in targets:
                if (t["gene_id"], t["polarity"]) not in seen:
                    seen.add((t["gene_id"], t["polarity"]))
                    rec["targets"].append(t)

    for cm in payload.get("chemical_modulators") or ():
        key = canonical_key(cm["compound"])
        rec = meta.setdefault(
            key,
            {"non_oncology": False, "indication_scope": "preclinical", "targets": []},
        )
        tkey = (cm["gene_id"], cm.get("polarity", "unknown"))
        if all((t["gene_id"], t["polarity"]) != tkey for t in rec["targets"]):
            rec["targets"].append({"gene_id": cm["gene_id"], "symbol": cm["gene"], "polarity": tkey[1]})

    for rec in meta.values():
        high_flags: list[str] = []
        mod_flags: list[str] = []
        cell_peaks: dict[str, float] = {ck: 0.0 for ck, _ in _CRITICAL_HPA_CELLS}
        for t in rec["targets"]:
            prof = prof_by_id.get(t["gene_id"])
            if not prof:
                continue
            sym = prof["symbol"]
            cells = (prof.get("single_cell") or {}).get("cells") or {}
            for ckey, clabel in _CRITICAL_HPA_CELLS:
                val = float(cells.get(ckey) or 0.0)
                if val > cell_peaks[ckey]:
                    cell_peaks[ckey] = val
                if val >= 50.0:
                    high_flags.append(f"{clabel} {round(val)} nCPM ({sym})")
                elif val >= 15.0:
                    mod_flags.append(f"{clabel} {round(val)} nCPM ({sym})")
            if int((prof.get("clinical_trials") or {}).get("safety_stopped") or 0) > 0:
                high_flags.append(f"Safety-stopped trial ({sym})")
            clin = prof.get("clinical") or {}
            if t.get("polarity") == "inhibits" and clin.get("is_essential") is True:
                mod_flags.append(f"Essential gene ({sym})")
            if int(clin.get("safety_liability_count") or 0) > 0:
                mod_flags.append(f"OT safety flag ({sym})")
        flags = list(dict.fromkeys(high_flags + mod_flags))[:3]
        risk = "high" if (high_flags or len(mod_flags) >= 2) else ("moderate" if len(mod_flags) == 1 else "low")
        rec["safety_risk"] = risk
        rec["safety_flags"] = flags
        rec["cell_peaks"] = cell_peaks
    return meta


def organ_drug_balance(
    payload: dict,
    *,
    anchor: str = "",
    organ: str = "",
    clinical_only: bool = False,
    non_oncology_only: bool = False,
    zero_aggravation: bool = False,
    exclude_high_risk: bool = False,
    exclude_boxed_or_withdrawn: bool = False,
    bbb_filter: str = "",
    senolytic_filter: str = "",
    limit: int = 30,
) -> dict:
    """Audit LINCS L1000 cross-organ aging trade-offs and solve for organ-balancing partners."""
    lincs_map = payload.get("lincs_l1000_drugs") or {}
    pv_map = payload.get("drug_pharmacovigilance") or {}
    bbb_map = payload.get("drug_bbb") or {}
    sen_map = payload.get("drug_senolytics") or {}
    meta_map = _compound_meta_map(payload)
    pv_syns = {"sirolimus": "rapamycin", "rapamycin": "sirolimus", "acetylsalicylic acid": "aspirin", "aspirin": "acetylsalicylic acid"}

    def _find_pv(key: str, alts: list[str], lincs_nm: str) -> dict | None:
        for cand in [key, *alts, canonical_key(lincs_nm), pv_syns.get(key, "")]:
            if cand and cand in pv_map:
                return pv_map[cand]
        return None

    def _find_bbb(key: str, alts: list[str], lincs_nm: str) -> dict | None:
        for cand in [key, *alts, canonical_key(lincs_nm), pv_syns.get(key, "")]:
            if cand and cand in bbb_map:
                return bbb_map[cand]
        return None

    def _find_sen(key: str, alts: list[str], lincs_nm: str) -> dict | None:
        for cand in [key, *alts, canonical_key(lincs_nm), pv_syns.get(key, "")]:
            if cand and cand in sen_map:
                return sen_map[cand]
        return None

    lookup: dict[str, str] = {}
    enriched: dict[str, dict] = {}
    for key, rec in lincs_map.items():
        lookup[key] = key
        for alt in rec.get("alt_keys") or ():
            lookup[alt] = key
        lookup.setdefault(canonical_key(rec["lincs_name"]), key)
        lookup.setdefault(canonical_key(rec["halo_compound"]), key)

        m = meta_map.get(key)
        if m is None:
            for alt in rec.get("alt_keys") or ():
                if alt in meta_map:
                    m = meta_map[alt]
                    break
        if m is None:
            m = meta_map.get(canonical_key(rec["lincs_name"]))

        scores = {o: int((rec.get("organ_scores") or {}).get(o, 0)) for o in ORGANS}
        rev = list(rec.get("reverses_organs") or ())
        agg = list(rec.get("aggravates_organs") or ())
        is_clin = "clinical" in (rec.get("catalog_sources") or ())
        pv_rec = _find_pv(key, list(rec.get("alt_keys") or ()), rec["lincs_name"])
        bbb_rec = _find_bbb(key, list(rec.get("alt_keys") or ()), rec["lincs_name"])
        sen_rec = _find_sen(key, list(rec.get("alt_keys") or ()), rec["lincs_name"])
        risk = m["safety_risk"] if m else "low"
        flags = list(m["safety_flags"]) if m else []
        if pv_rec and pv_rec.get("withdrawn"):
            risk = "high"
            flags = ["Market withdrawn"] + flags[:2]
        elif pv_rec and pv_rec.get("black_box_warning"):
            if risk == "low":
                risk = "moderate"
            flags = ["FDA black-box warning"] + flags[:2]
        faers_set = {e["name"].lower(): e["name"] for e in ((pv_rec or {}).get("top_faers_events") or ())}
        pk_set = {
            g for g in ((pv_rec or {}).get("pgx_genes") or ())
            if g.startswith(_PK_ADME_PREFIXES)
        }
        compact_pv = (
            {
                "chembl_id": pv_rec["chembl_id"],
                "withdrawn": bool(pv_rec["withdrawn"]),
                "black_box_warning": bool(pv_rec["black_box_warning"]),
                "toxicity_classes": list(pv_rec.get("toxicity_classes") or ())[:4],
                "faers_total_signals": int(pv_rec.get("faers_total_signals") or 0),
                "top_faers_events": list(pv_rec.get("top_faers_events") or ())[:5],
                "pgx_variant_count": int(pv_rec.get("pgx_variant_count") or 0),
                "pgx_genes": list(pv_rec.get("pgx_genes") or ())[:10],
            }
            if pv_rec
            else None
        )
        enriched[key] = {
            "compound_key": key,
            "compound": rec["halo_compound"],
            "lincs_name": rec["lincs_name"],
            "catalog_sources": list(rec.get("catalog_sources") or ()),
            "is_clinical": is_clin,
            "max_stage": rec.get("max_stage") or (pv_rec.get("max_stage") if pv_rec else None),
            "non_oncology": bool(m["non_oncology"]) if m else False,
            "indication_scope": m["indication_scope"] if m else ("drugage" if "drugage" in (rec.get("catalog_sources") or ()) else "preclinical"),
            "targets": [t["symbol"] for t in (m["targets"] if m else ())[:4]],
            "safety_risk": risk,
            "safety_flags": flags[:3],
            "pv": compact_pv,
            "bbb": (
                {
                    "bbb_class": bbb_rec["bbb_class"],
                    "logbb": bbb_rec.get("logbb"),
                    "group": bbb_rec.get("group"),
                }
                if bbb_rec
                else None
            ),
            "senolytic": (
                {
                    "senolytic_class": sen_rec["senolytic_class"],
                    "is_senolytic": bool(sen_rec["is_senolytic"]),
                    "evidence_source": sen_rec.get("evidence_source") or "",
                }
                if sen_rec
                else None
            ),
            "exercise_concordance": rec.get("exercise_concordance"),
            "_faers_set": faers_set,
            "_pk_set": pk_set,
            "_cell_peaks": m["cell_peaks"] if m else {},
            "_target_ids": {t["gene_id"] for t in (m["targets"] if m else ())},
            "senmayo_down": int(rec.get("senmayo_down") or 0),
            "senmayo_up": int(rec.get("senmayo_up") or 0),
            "senmayo_net": int(rec.get("senmayo_net") or 0),
            "organ_scores": scores,
            "reverses_organs": rev,
            "aggravates_organs": agg,
            "reversed_count": len(rev),
            "aggravated_count": len(agg),
            "total_organ_net": sum(scores.values()),
        }

    all_rows = list(enriched.values())
    summary = {
        "total_compounds": len(all_rows),
        "clinical_compounds": sum(1 for r in all_rows if r["is_clinical"]),
        "non_oncology_compounds": sum(1 for r in all_rows if r["non_oncology"]),
        "cross_organ_tradeoffs": sum(1 for r in all_rows if r["reversed_count"] > 0 and r["aggravated_count"] > 0),
        "zero_aggravation_broad": sum(1 for r in all_rows if r["aggravated_count"] == 0 and r["reversed_count"] >= 2),
        "zero_aggravation_clinical": sum(1 for r in all_rows if r["is_clinical"] and r["aggravated_count"] == 0 and r["reversed_count"] >= 2),
        "exercise_mimetics": sum(
            1 for r in all_rows if (r.get("exercise_concordance") or {}).get("flag") == "exercise_mimetic"
        ),
        "disuse_mimetics": sum(
            1 for r in all_rows if (r.get("exercise_concordance") or {}).get("flag") == "disuse_mimetic"
        ),
        "bbb_plus": sum(1 for r in all_rows if (r.get("bbb") or {}).get("bbb_class") == "BBB+"),
        "bbb_minus": sum(1 for r in all_rows if (r.get("bbb") or {}).get("bbb_class") == "BBB-"),
        "senolytics_peer_reviewed": sum(1 for r in all_rows if (r.get("senolytic") or {}).get("senolytic_class") == "peer_reviewed_senolytic"),
        "senolytics_patent": sum(1 for r in all_rows if (r.get("senolytic") or {}).get("senolytic_class") == "patent_claim_senolytic"),
    }

    def _public_row(r: dict) -> dict:
        return {k: v for k, v in r.items() if not k.startswith("_")}

    organ_norm = organ.strip().lower()
    if organ_norm and organ_norm not in ORGANS:
        raise ValueError(f"Unknown organ '{organ}'. Choose from: {', '.join(ORGANS)}")

    anchor_clean = anchor.strip()
    if anchor_clean:
        akey = lookup.get(canonical_key(anchor_clean))
        if not akey:
            raise LookupError(f"Compound '{anchor_clean}' was not found in HALO's 587 LINCS L1000 profiles.")
        a = enriched[akey]
        agg_a = set(a["aggravates_organs"])
        risk_order = {"low": 0, "moderate": 1, "high": 2}
        partners: list[dict] = []
        for bkey, b in enriched.items():
            if bkey == akey:
                continue
            if clinical_only and not b["is_clinical"]:
                continue
            if non_oncology_only and not b["non_oncology"]:
                continue
            if exclude_high_risk and b["safety_risk"] == "high":
                continue
            if exclude_boxed_or_withdrawn and b["pv"] and (b["pv"]["withdrawn"] or b["pv"]["black_box_warning"]):
                continue
            if bbb_filter in ("BBB+", "BBB-") and (b.get("bbb") or {}).get("bbb_class") != bbb_filter:
                continue
            if organ_norm and b["organ_scores"].get(organ_norm, 0) < 2:
                continue
            if a["_target_ids"] and b["_target_ids"] and (a["_target_ids"] & b["_target_ids"]):
                continue
            rescued = sorted(o for o in agg_a if b["organ_scores"].get(o, 0) >= 2)
            comb_scores = {o: a["organ_scores"][o] + b["organ_scores"][o] for o in ORGANS}
            comb_rev = [o for o in ORGANS if comb_scores[o] >= 2]
            comb_agg = [o for o in ORGANS if comb_scores[o] <= -2]
            if agg_a:
                if not rescued or len(comb_agg) >= len(agg_a):
                    continue
            else:
                if comb_agg or len(comb_rev) <= a["reversed_count"]:
                    continue
            overlaps = [
                clabel
                for ckey, clabel in _CRITICAL_HPA_CELLS
                if a["_cell_peaks"].get(ckey, 0.0) >= 15.0 and b["_cell_peaks"].get(ckey, 0.0) >= 15.0
            ]
            shared_faers = sorted(
                a["_faers_set"][k] for k in (set(a["_faers_set"]) & set(b["_faers_set"]))
            )
            shared_pk = sorted(a["_pk_set"] & b["_pk_set"])
            worst_arm = a["safety_risk"] if risk_order[a["safety_risk"]] >= risk_order[b["safety_risk"]] else b["safety_risk"]
            combo_risk = (
                "high"
                if (overlaps or (b["pv"] and b["pv"]["withdrawn"]))
                else ("moderate" if (shared_faers or shared_pk) and worst_arm == "low" else worst_arm)
            )
            partners.append({
                "partner": _public_row(b),
                "rescued_organs": rescued,
                "combined_scores": comb_scores,
                "combined_reverses": comb_rev,
                "combined_aggravates": comb_agg,
                "combined_net": sum(comb_scores.values()),
                "aggravated_reduction": len(agg_a) - len(comb_agg),
                "overlapping_tissues": overlaps,
                "shared_faers_events": shared_faers[:6],
                "shared_pk_genes": shared_pk[:6],
                "combo_safety_risk": combo_risk,
            })
        partners.sort(
            key=lambda p: (
                bool(p["partner"]["pv"] and p["partner"]["pv"]["withdrawn"]),
                bool(p["overlapping_tissues"]),
                bool(p["shared_faers_events"]),
                bool(p["shared_pk_genes"]),
                len(p["combined_aggravates"]),
                -len(p["rescued_organs"]),
                not p["partner"]["non_oncology"],
                risk_order[p["combo_safety_risk"]],
                -len(p["combined_reverses"]),
                -p["combined_net"],
                p["partner"]["compound"],
            )
        )
        return {
            "mode": "partner_balance",
            "summary": summary,
            "anchor": _public_row(a),
            "matched_partners": len(partners),
            "partners": partners[: max(1, min(100, limit))],
        }

    filtered = []
    for r in all_rows:
        if clinical_only and not r["is_clinical"]:
            continue
        if non_oncology_only and not r["non_oncology"]:
            continue
        if zero_aggravation and r["aggravated_count"] > 0:
            continue
        if exclude_high_risk and r["safety_risk"] == "high":
            continue
        if exclude_boxed_or_withdrawn and r["pv"] and (r["pv"]["withdrawn"] or r["pv"]["black_box_warning"]):
            continue
        if bbb_filter in ("BBB+", "BBB-") and (r.get("bbb") or {}).get("bbb_class") != bbb_filter:
            continue
        scls = (r.get("senolytic") or {}).get("senolytic_class")
        if senolytic_filter == "peer_reviewed" and scls != "peer_reviewed_senolytic":
            continue
        if senolytic_filter == "any_senolytic" and scls not in ("peer_reviewed_senolytic", "patent_claim_senolytic"):
            continue
        if senolytic_filter == "negative" and scls != "screened_negative":
            continue
        if organ_norm and r["organ_scores"].get(organ_norm, 0) < 2:
            continue
        filtered.append(r)

    filtered.sort(
        key=lambda r: (
            -(r["organ_scores"][organ_norm]) if organ_norm else 0,
            r["aggravated_count"],
            -r["reversed_count"],
            -r["total_organ_net"],
            not r["non_oncology"],
            -r["senmayo_net"],
            -_STAGE_RANK.get(r["max_stage"] or "", 0),
            r["compound"],
        )
    )
    return {
        "mode": "single_audit",
        "summary": summary,
        "organ_filter": organ_norm or None,
        "matched": len(filtered),
        "rows": [_public_row(r) for r in filtered[: max(1, min(200, limit))]],
    }


def optimize_aging_regimens(
    payload: dict,
    *,
    goal: str = "whole_body",
    approved_only: bool = True,
    non_oncology_only: bool = False,
    exclude_boxed_or_withdrawn: bool = True,
    limit: int = 15,
) -> dict:
    """Deterministically solve optimal 2-drug clinical regimens across 10 GTEx organs and 3-pillar safety."""
    valid_goals = ("whole_body", "brain_cns", "senomorphic")
    if goal not in valid_goals:
        raise ValueError(f"Unknown regimen goal '{goal}'. Choose from: {', '.join(valid_goals)}")

    audit = organ_drug_balance(
        payload,
        clinical_only=True,
        non_oncology_only=non_oncology_only,
        exclude_high_risk=True,
        exclude_boxed_or_withdrawn=exclude_boxed_or_withdrawn,
        limit=600,
    )
    meta_map = _compound_meta_map(payload)
    pool = []
    for r in audit["rows"]:
        if approved_only and r.get("max_stage") not in ("APPROVAL", "PHASE_4"):
            continue
        if r.get("pv") and r["pv"].get("withdrawn"):
            continue
        m = meta_map.get(r["compound_key"]) or meta_map.get(canonical_key(r["lincs_name"]))
        pool.append({
            "row": r,
            "targets": set(r.get("targets") or ()),
            "faers": {e["name"].lower() for e in ((r.get("pv") or {}).get("top_faers_events") or ())},
            "pk": {g for g in ((r.get("pv") or {}).get("pgx_genes") or ()) if g.startswith(_PK_ADME_PREFIXES)},
            "cell_peaks": m["cell_peaks"] if m else {},
        })

    raw_pairs: list[tuple[tuple, dict]] = []
    for i, a in enumerate(pool):
        ra = a["row"]
        ex_a = (ra.get("exercise_concordance") or {}).get("flag")
        for b in pool[i + 1 :]:
            rb = b["row"]
            if a["targets"] and b["targets"] and (a["targets"] & b["targets"]):
                continue
            if (a["faers"] & b["faers"]) or (a["pk"] & b["pk"]):
                continue
            if any(
                a["cell_peaks"].get(ck, 0.0) >= 15.0 and b["cell_peaks"].get(ck, 0.0) >= 15.0
                for ck, _ in _CRITICAL_HPA_CELLS
            ):
                continue
            comb = {o: ra["organ_scores"][o] + rb["organ_scores"][o] for o in ORGANS}
            rev = [o for o in ORGANS if comb[o] >= 2]
            agg = [o for o in ORGANS if comb[o] <= -2]
            net = sum(comb.values())
            sasp = int(ra["senmayo_net"]) + int(rb["senmayo_net"])
            ex_b = (rb.get("exercise_concordance") or {}).get("flag")
            bbb_brain = (
                ((ra.get("bbb") or {}).get("bbb_class") == "BBB+" and ra["organ_scores"]["brain"] >= 2)
                or ((rb.get("bbb") or {}).get("bbb_class") == "BBB+" and rb["organ_scores"]["brain"] >= 2)
            )
            if goal == "whole_body":
                if agg or ex_a == "disuse_mimetic" or ex_b == "disuse_mimetic" or len(rev) < 3:
                    continue
                score_key = (len(rev), net, sasp, int(bbb_brain), int(ra["non_oncology"]) + int(rb["non_oncology"]))
            elif goal == "brain_cns":
                if not bbb_brain or comb["brain"] < 2 or len(agg) > 1:
                    continue
                score_key = (comb["brain"], -len(agg), len(rev), net, sasp)
            else:  # senomorphic
                if ex_a == "disuse_mimetic" or ex_b == "disuse_mimetic" or sasp < 2 or len(agg) > 1:
                    continue
                score_key = (sasp, -len(agg), len(rev), net, int(ra["non_oncology"]) + int(rb["non_oncology"]))

            raw_pairs.append((
                score_key,
                {
                    "drug_a": ra,
                    "drug_b": rb,
                    "combined_scores": comb,
                    "combined_reverses": rev,
                    "combined_aggravates": agg,
                    "combined_net": net,
                    "combined_senmayo_net": sasp,
                    "bbb_brain_covered": bbb_brain,
                    "three_pillar_clean": True,
                },
            ))

    raw_pairs.sort(key=lambda item: item[0], reverse=True)
    # Diversity cap: each drug appears at most twice in top regimens so users see distinct therapeutic pairs.
    regimens: list[dict] = []
    used: dict[str, int] = {}
    cap = max(1, min(50, limit))
    for _, rec in raw_pairs:
        ka = rec["drug_a"]["compound_key"]
        kb = rec["drug_b"]["compound_key"]
        if used.get(ka, 0) >= 2 or used.get(kb, 0) >= 2:
            continue
        used[ka] = used.get(ka, 0) + 1
        used[kb] = used.get(kb, 0) + 1
        regimens.append(rec)
        if len(regimens) >= cap:
            break

    return {
        "goal": goal,
        "approved_only": approved_only,
        "non_oncology_only": non_oncology_only,
        "exclude_boxed_or_withdrawn": exclude_boxed_or_withdrawn,
        "eligible_clinical_drugs": len(pool),
        "total_clean_pairs": len(raw_pairs),
        "regimens": regimens,
    }
