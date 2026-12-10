"""Reproducible quantitative validation benchmark for HALO.

Evaluates three independent aspects of HALO's knowledge graph and causal reasoning engine
using only pinned open-license datasets (zero external API calls, deterministic):

1. DrugAge 5 Lifespan-Extension Enrichment (226 SIGNOR compounds):
   Exact Mann-Whitney U / AUROC comparing independently curated HAGR DrugAge 5
   lifespan-extending compounds against non-DrugAge SIGNOR compounds across 2-hop
   Reactome hallmark breadth, aging gene reach, CellAge anti-senescence balance,
   SenMayo SASP suppression and counter-aging human plasma PD readouts.

2. Canonical Aging Signature Reversal (3 benchmark signatures):
   Top-K recall and net directional reversal of known geroprotectors / SASP modulators
   across mTOR-vs-autophagy, replicative senescence, and SenMayo in-vivo SASP panels.

3. Multi-Layer Human Translational Target Funnel (1,060 genes):
   Exact attrition table from 1,060 human aging genes through clinical drugs,
   non-oncology therapeutic scope, DepMap non-essentiality, zero safety liabilities,
   circulating human plasma aging biomarkers and viable mouse KO models.

Usage:
    .venv/bin/python scripts/benchmark_geroprotectors.py [--json-out PATH] [--md-out PATH]
"""
from __future__ import annotations

import argparse
import json
import math
import sqlite3
from contextlib import closing
from pathlib import Path
from statistics import median
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from backend.app.services.cross_source import (  # noqa: E402
    _nia_itp_outcomes,
    causal_cascade,
    cross_source_index,
    enrich_bidirectional_signature,
    enrich_gene_set,
    screen_compounds,
)
from backend.app.services.normalizer import add_entity_aliases  # noqa: E402
from backend.app.core.persistence import SCHEMA  # noqa: E402
from backend.app.core.store import read_graph  # noqa: E402
from backend.app.services.seed_loader import populate  # noqa: E402


def mann_whitney_auroc(pos: list[float], neg: list[float]) -> dict:
    """Compute exact Mann-Whitney U, AUROC and normal-approximation z / two-sided p-value (tie-corrected)."""
    n1, n2 = len(pos), len(neg)
    if n1 == 0 or n2 == 0:
        return {"n_pos": n1, "n_neg": n2, "auroc": None, "p_value": None}
    combined = [(v, 1) for v in pos] + [(v, 0) for v in neg]
    combined.sort(key=lambda item: item[0])
    ranks_pos = 0.0
    tie_correction = 0.0
    i = 0
    total = n1 + n2
    while i < total:
        j = i
        while j + 1 < total and combined[j + 1][0] == combined[i][0]:
            j += 1
        avg_rank = (i + j + 2) / 2.0  # 1-based average rank
        t = j - i + 1
        if t > 1:
            tie_correction += t * (t * t - 1)
        for k in range(i, j + 1):
            if combined[k][1] == 1:
                ranks_pos += avg_rank
        i = j + 1

    u1 = ranks_pos - n1 * (n1 + 1) / 2.0
    auroc = u1 / (n1 * n2)
    mean_u = (n1 * n2) / 2.0
    var_u = (n1 * n2 / 12.0) * ((total + 1) - tie_correction / (total * (total - 1)))
    if var_u <= 0:
        p_val = 1.0
    else:
        z = (u1 - mean_u) / math.sqrt(var_u)
        p_val = math.erfc(abs(z) / math.sqrt(2.0))
    return {
        "n_pos": n1,
        "n_neg": n2,
        "pos_median": round(median(pos), 3),
        "neg_median": round(median(neg), 3),
        "pos_mean": round(sum(pos) / n1, 3),
        "neg_mean": round(sum(neg) / n2, 3),
        "auroc": round(auroc, 4),
        "p_value": float(f"{p_val:.3e}"),
    }


def run_benchmark() -> dict:
    with closing(sqlite3.connect(":memory:")) as conn:
        conn.execute("PRAGMA foreign_keys = ON")
        conn.executescript(SCHEMA)
        populate(conn)
        entities, relations = read_graph(conn)
    add_entity_aliases(entities)
    payload = cross_source_index(entities, relations)

    # 1. DrugAge 5 enrichment across all 226 SIGNOR compounds
    screened = screen_compounds(payload, sort="hallmarks", limit=300)["rows"]
    plasma_counter_by_comp: dict[str, int] = {}
    for row in screened:
        casc = causal_cascade(payload, compound=row["compound"], depth=2)
        plasma_counter_by_comp[row["compound"]] = casc["summary"]["plasma_pd_readouts"]["counter_aging"]

    drugage_rows = [r for r in screened if r["drugage"] is not None]
    other_rows = [r for r in screened if r["drugage"] is None]
    metrics = {
        "hallmarks_reached": mann_whitney_auroc(
            [float(r["hallmarks_reached"]) for r in drugage_rows],
            [float(r["hallmarks_reached"]) for r in other_rows],
        ),
        "reached_genes": mann_whitney_auroc(
            [float(r["reached_genes"]) for r in drugage_rows],
            [float(r["reached_genes"]) for r in other_rows],
        ),
        "senescence_anti": mann_whitney_auroc(
            [float(r["senescence_anti"]) for r in drugage_rows],
            [float(r["senescence_anti"]) for r in other_rows],
        ),
        "senmayo_down": mann_whitney_auroc(
            [float(r["senmayo_down"]) for r in drugage_rows],
            [float(r["senmayo_down"]) for r in other_rows],
        ),
        "plasma_counter_aging": mann_whitney_auroc(
            [float(plasma_counter_by_comp[r["compound"]]) for r in drugage_rows],
            [float(plasma_counter_by_comp[r["compound"]]) for r in other_rows],
        ),
    }

    # 2. Canonical aging signature reversal testbeds
    mtor_sig = enrich_bidirectional_signature(
        entities,
        relations,
        up_terms=["MTOR", "RPTOR", "RPS6KB1", "AKT1", "IGF1R", "IL6", "STAT3", "NFKB1", "TNF", "SERPINE1"],
        down_terms=["ULK1", "BECN1", "FOXO3", "FOXO1", "SIRT1", "PRKAA2", "PRKAA1", "ATG5", "ATG7", "PPARGC1A"],
    )
    rep_sen_sig = enrich_bidirectional_signature(
        entities,
        relations,
        up_terms=["CDKN2A", "CDKN1A", "TP53", "IL6", "IL1A", "SERPINE1", "TNF", "NFKB1", "RELA", "MAPK14"],
        down_terms=["CDK2", "CDK1", "CCNA2", "E2F1", "PCNA", "BRCA1", "RAD51", "EZH2", "MYC", "SIRT1"],
    )
    senmayo_single = enrich_gene_set(
        entities,
        relations,
        ["IL6", "IL1A", "IL1B", "CXCL8", "CCL2", "CXCL1", "GDF15", "SERPINE1", "IGFBP7", "TNF", "VEGFA", "AXL", "MMP1", "MMP3", "MMP9", "SPP1"],
    )

    signatures = {
        "mtor_vs_autophagy": {
            "up_matched": mtor_sig["summary"]["up_matched"],
            "down_matched": mtor_sig["summary"]["down_matched"],
            "top_5_compounds": [
                {
                    "compound": r["compound"],
                    "net_reversal": r["net_reversal"],
                    "reversed": r["total_reversed"],
                    "aggravated": r["total_aggravated"],
                    "drugage": r["drugage"]["name"] if r["drugage"] else None,
                }
                for r in mtor_sig["reversing_compounds"][:5]
            ],
            "top_3_regulators": [
                {"symbol": r["symbol"], "action": r["recommended_action"], "net_reversal": r["net_alignment"]}
                for r in mtor_sig["master_regulators"][:3]
            ],
        },
        "replicative_senescence": {
            "up_matched": rep_sen_sig["summary"]["up_matched"],
            "down_matched": rep_sen_sig["summary"]["down_matched"],
            "top_5_compounds": [
                {
                    "compound": r["compound"],
                    "net_reversal": r["net_reversal"],
                    "reversed": r["total_reversed"],
                    "aggravated": r["total_aggravated"],
                    "drugage": r["drugage"]["name"] if r["drugage"] else None,
                }
                for r in rep_sen_sig["reversing_compounds"][:5]
            ],
            "top_3_regulators": [
                {"symbol": r["symbol"], "action": r["recommended_action"], "net_reversal": r["net_alignment"]}
                for r in rep_sen_sig["master_regulators"][:3]
            ],
        },
        "senmayo_sasp_panel": {
            "matched_count": senmayo_single["matched_count"],
            "senmayo_total": senmayo_single["senmayo_benchmark"]["total_matched"],
            "top_5_compounds": [
                {
                    "compound": r["compound"],
                    "net_reversal": len(r["decreased_genes"]) - len(r["increased_genes"]),
                    "reverses": len(r["decreased_genes"]),
                    "aggravates": len(r["increased_genes"]),
                }
                for r in senmayo_single["repurposing_compounds"][:5]
            ],
        },
    }

    # 3. Multi-layer human translational target funnel (1,060 genes)
    profiles = list(payload["gene_profiles"].values())
    s0 = profiles
    s1 = [p for p in s0 if (p.get("clinical") or {}).get("clinical_drug_count", 0) > 0]
    s2 = [p for p in s1 if (p.get("clinical") or {}).get("indication_scope") in ("non_oncology_approved", "non_oncology_clinical")]
    s3 = [p for p in s2 if (p.get("clinical") or {}).get("is_essential") is False]
    s4 = [
        p for p in s3
        if (p.get("clinical") or {}).get("safety_liability_count", 0) == 0
        and not (p.get("clinical") or {}).get("is_cancer_driver")
    ]
    s5 = [
        p for p in s4
        if p.get("plasma_biomarker") and p["plasma_biomarker"]["direction"] in ("increases", "decreases", "protage_only")
    ]
    s6 = [p for p in s5 if p.get("mouse_ko") and not p["mouse_ko"]["developmental_lethal"]]
    s7 = [
        p for p in s6
        if not (
            p.get("clinical_trials")
            and (p["clinical_trials"]["safety_stopped"] > 0 or p["clinical_trials"]["efficacy_stopped"] > 0)
        )
    ]
    s8 = [
        p for p in s7
        if p.get("drug_moa") and p["drug_moa"].get("plasma_alignment") in ("counter_aging", "bidirectional_choice")
    ]
    dropped_by_trials = [
        {
            "symbol": p["symbol"],
            "safety_stopped": p["clinical_trials"]["safety_stopped"],
            "efficacy_stopped": p["clinical_trials"]["efficacy_stopped"],
            "sample_stop": (
                f"{p['clinical_trials']['why_stopped_samples'][0]['nct']} "
                f"({p['clinical_trials']['why_stopped_samples'][0]['drug']}): "
                f"{p['clinical_trials']['why_stopped_samples'][0]['reason']}"
                if p["clinical_trials"]["why_stopped_samples"] else ""
            ),
        }
        for p in s6
        if p not in s7
    ]

    funnel = [
        {"stage": "All HALO human aging genes (GenAge + CellAge)", "count": len(s0)},
        {"stage": "With clinical-stage drug (Open Targets 26.09 / ChEMBL)", "count": len(s1)},
        {"stage": "Non-oncology clinical trial precedence", "count": len(s2)},
        {"stage": "+ Non-essential in human cells (DepMap CRISPR)", "count": len(s3)},
        {"stage": "+ Zero safety liabilities and non-cancer driver", "count": len(s4)},
        {"stage": "+ Age-associated human blood plasma biomarker (Oh 2023 / UKB ProtAge)", "count": len(s5)},
        {"stage": "+ Viable adult mouse KO model (IMPC/MGI, non-human)", "count": len(s6)},
        {"stage": "+ Zero safety/efficacy clinical trial stops (ClinicalTrials.gov v2)", "count": len(s7)},
        {"stage": "+ Drug MoA direction counter-aging vs human plasma (ChEMBL / Oh 2023)", "count": len(s8)},
    ]

    exemplar_candidates = [
        {
            "symbol": p["symbol"],
            "layers": p["layer_count"],
            "indication_scope": p["clinical"]["indication_scope"],
            "top_drug": p["clinical"]["top_drugs"][0]["name"] if p["clinical"]["top_drugs"] else None,
            "moa_direction": p["drug_moa"]["direction"] if p.get("drug_moa") else None,
            "plasma_alignment": p["drug_moa"].get("plasma_alignment") if p.get("drug_moa") else None,
            "plasma_direction": p["plasma_biomarker"]["direction"],
            "plasma_organ_clock": p["plasma_biomarker"]["organ_clock"],
            "protage": p["plasma_biomarker"]["protage"],
            "age_diseases": p["age_disease_count"],
            "causal_genetics": (
                p["causal_genetics"]["tier"]
                + (f" ({', '.join(p['causal_genetics']['epigenetic_clocks'])})" if p["causal_genetics"]["epigenetic_clocks"] else "")
                if p.get("causal_genetics") else None
            ),
            "trials_total": p["clinical_trials"]["total_trials"] if p.get("clinical_trials") else 0,
        }
        for p in sorted(s7, key=lambda x: (
            0 if (x.get("drug_moa") or {}).get("plasma_alignment") in ("counter_aging", "bidirectional_choice") else 1,
            -x["layer_count"],
            -x["age_disease_count"],
            x["symbol"],
        ))
    ]

    itp_rows = _nia_itp_outcomes()
    nia_itp_summary = {
        "total_compounds": len(itp_rows),
        "total_cohorts": sum(r["cohorts"] for r in itp_rows),
        "positive": [r for r in itp_rows if r["verdict"] == "positive"],
        "sex_dimorphic": [r for r in itp_rows if r["verdict"] == "sex_dimorphic"],
        "non_significant_count": sum(1 for r in itp_rows if r["verdict"] == "non_significant"),
        "decreased": [r for r in itp_rows if r["verdict"] == "decreased"],
    }

    return {
        "sources": payload["sources"],
        "drugage_compound_enrichment": {
            "total_signor_compounds": len(screened),
            "drugage_matched_compounds": len(drugage_rows),
            "matched_names": sorted(r["compound"] for r in drugage_rows),
            "metrics": metrics,
        },
        "nia_itp_ground_truth": nia_itp_summary,
        "signature_reversal_benchmarks": signatures,
        "translational_target_funnel": {
            "stages": funnel,
            "dropped_by_clinical_trials": dropped_by_trials,
            "final_candidates": exemplar_candidates,
        },
    }


def render_markdown(res: dict) -> str:
    da = res["drugage_compound_enrichment"]
    m = da["metrics"]
    itp = res["nia_itp_ground_truth"]
    sig = res["signature_reversal_benchmarks"]
    fn = res["translational_target_funnel"]

    lines = [
        "# HALO Quantitative Validation Benchmark",
        "",
        "Reproducible evaluation generated directly from HALO's pinned open-license datasets via `scripts/benchmark_geroprotectors.py` (no external network calls, deterministic output).",
        "",
        "## 1. Independent DrugAge 5 Compound Enrichment (226 SIGNOR Compounds)",
        "",
        f"Compares the **{da['drugage_matched_compounds']} HAGR DrugAge 5 lifespan-extending compounds** mapped into SIGNOR 4.0 (`{', '.join(da['matched_names'])}`) against the remaining **{da['total_signor_compounds'] - da['drugage_matched_compounds']} non-DrugAge SIGNOR compounds** using two-sided tie-corrected Mann-Whitney U tests and AUROC.",
        "",
        "| Mechanistic cascade metric (2-hop SIGNOR) | DrugAge median (mean) | Other median (mean) | AUROC | Mann-Whitney p |",
        "|---|---:|---:|---:|---:|",
    ]
    labels = {
        "hallmarks_reached": "Reactome aging hallmarks reached",
        "reached_genes": "Downstream aging genes reached",
        "senescence_anti": "Net CellAge anti-senescence score",
        "senmayo_down": "SenMayo in-vivo SASP genes suppressed",
        "plasma_counter_aging": "Human plasma aging biomarkers moved counter-aging",
    }
    for key, label in labels.items():
        row = m[key]
        lines.append(
            f"| {label} | {row['pos_median']} ({row['pos_mean']}) | {row['neg_median']} ({row['neg_mean']}) | **{row['auroc']:.3f}** | {row['p_value']:.2e} |"
        )

    lines.extend([
        "",
        "> **Empirical interpretation:** Across all 226 SIGNOR compounds that already act on HALO aging genes, raw 2-hop cascade breadth or reach does **not** separate the 11 DrugAge 5 compounds from the remaining 215 SIGNOR modulators (AUROC 0.43 to 0.52, all p > 0.38). Many non-DrugAge SIGNOR modulators are closely related PI3K/mTOR/MAPK inhibitors (such as `dactolisib`, `Temsirolimus`, `Ku-0063794`, `VX-745`) that have not yet been tested in DrugAge, while several DrugAge hits (`creatine`, `chloramphenicol`, `cortisone`) have sparse SIGNOR annotation. This null result directly motivates HALO's core design: **ranking compounds by network degree alone is insufficient; context-specific signed signature reversal (Section 2) paired with human clinical safety and biomarker filters (Section 3) is required.**",
        "",
        "### 1B. NIA Interventions Testing Program (ITP) Multi-Site Mouse Ground Truth (Non-Human)",
        "",
        f"Within HAGR DrugAge build 5, **{itp['total_compounds']} compounds** across **{itp['total_cohorts']} multi-site UM-HET3 mouse cohorts** were tested by the NIH/NIA Interventions Testing Program (Jackson Lab, UMich, UTHSCSA): **{len(itp['positive'])} positive**, **{len(itp['sex_dimorphic'])} sex-dimorphic** ("
        + ", ".join(
            f"`{r['compound']}`: M {r['male_best_pct']:+.0f}%, F {r['female_best_pct']:+.0f}%"
            for r in itp["sex_dimorphic"]
        )
        + f"), **{itp['non_significant_count']} non-significant**, and **{len(itp['decreased'])} decreased** ("
        + ", ".join(f"`{r['compound']}`" for r in itp["decreased"])
        + ").",
        "",
        "- **NIA ITP positive compounds:** "
        + ", ".join(
            f"**{r['compound']}** (M {r['male_best_pct']:+.0f}%, F {r['female_best_pct']:+.0f}%)"
            if r["male_best_pct"] is not None and r["female_best_pct"] is not None
            else f"**{r['compound']}**"
            for r in itp["positive"]
        ),
        "- **Notable NIA ITP non-significant results (filtering hype from reproducible mammalian lifespan extension):** `Metformin` (F 0% NS, M +7% NS in UM-HET3 mice despite worm/inbred-mouse hits), `Resveratrol`, `Fisetin`, `Curcumin`, `Nicotinamide riboside`, `Alpha-ketoglutarate`, `Green tea extract`, `MitoQ`, `Simvastatin`, `TM5441` (PAI-1 inhibitor) and `MIF098` (CD74/MIF antagonist).",
        "",
        "## 2. Aging Transcriptomic Signature Reversal Benchmarks",
        "",
        "### A. mTOR Hyperactivation vs Autophagy Signature (Bidirectional Up + Down)",
        f"- Matched: {sig['mtor_vs_autophagy']['up_matched']} up, {sig['mtor_vs_autophagy']['down_matched']} down.",
        "- Top 5 reversing compounds: "
        + ", ".join(
            f"**{c['compound']}** (net +{c['net_reversal']}, {c['reversed']} rev / {c['aggravated']} agg"
            + (f", DrugAge: {c['drugage']}" if c["drugage"] else "")
            + ")"
            for c in sig["mtor_vs_autophagy"]["top_5_compounds"]
        ),
        "- Top 3 upstream master switch regulators: "
        + ", ".join(
            f"**{r['symbol']}** ({r['action']}, net +{r['net_reversal']})"
            for r in sig["mtor_vs_autophagy"]["top_3_regulators"]
        ),
        "",
        "### B. Replicative Senescence Signature (Bidirectional Up + Down)",
        f"- Matched: {sig['replicative_senescence']['up_matched']} up, {sig['replicative_senescence']['down_matched']} down.",
        "- Top 5 reversing compounds: "
        + ", ".join(
            f"**{c['compound']}** (net +{c['net_reversal']}, {c['reversed']} rev / {c['aggravated']} agg)"
            for c in sig["replicative_senescence"]["top_5_compounds"]
        ),
        "- Top 3 upstream master switch regulators: "
        + ", ".join(
            f"**{r['symbol']}** ({r['action']}, net +{r['net_reversal']})"
            for r in sig["replicative_senescence"]["top_3_regulators"]
        ),
        "- *Safety interpretation:* Reversing a pure cell-cycle arrest signature surfaces pro-proliferative drivers (`MYC`, `CDK2`), illustrating why HALO pairs signature reversal with cancer-driver, DepMap essentiality and non-oncology clinical filters rather than relying on transcriptomic reversal alone.",
        "",
        "### C. SenMayo In-Vivo SASP Panel (Single-List Directional Reversal)",
        f"- Matched: {sig['senmayo_sasp_panel']['matched_count']} of 16 probe genes.",
        "- Top 5 SASP-suppressing compounds: "
        + ", ".join(
            f"**{c['compound']}** (net +{c['net_reversal']}, {c['reverses']} suppressed / {c['aggravates']} aggravated)"
            for c in sig["senmayo_sasp_panel"]["top_5_compounds"]
        ),
        "",
        "## 3. Multi-Layer Human Translational Target Funnel (1,060 Genes)",
        "",
        "Quantifies how HALO's orthogonal human safety, non-oncology trial precedence, blood plasma biomarker (Oh 2023 + UKB ProtAge) and viable mouse KO layers progressively narrow 1,060 aging genes to trial-ready candidates.",
        "",
        "| Filter stage | Remaining genes | % of atlas |",
        "|---|---:|---:|",
    ])
    for st in fn["stages"]:
        pct = 100.0 * st["count"] / 1060.0
        lines.append(f"| {st['stage']} | **{st['count']}** | {pct:.1f}% |")

    lines.extend([
        "",
        f"### ClinicalTrials.gov Failure Catch ({len(fn['dropped_by_clinical_trials'])} candidates excluded at Stage 8)",
        "",
    ])
    for d in fn["dropped_by_clinical_trials"]:
        flags = ", ".join(
            x for x in [
                f"{d['safety_stopped']} safety/toxicity" if d["safety_stopped"] else "",
                f"{d['efficacy_stopped']} lack of efficacy" if d["efficacy_stopped"] else "",
            ] if x
        )
        lines.append(f"- **{d['symbol']}** ({flags}): {d['sample_stop']}")

    lines.extend([
        "",
        f"### Final Tier-1 Candidates ({len(fn['final_candidates'])} genes passing Stages 1-8; top 5 also pass Stage 9 MoA-vs-plasma concordance)",
        "",
        "| Gene | Layers | Clinical scope | Drug MoA & plasma fit | Human plasma aging | Causal aging genetics | Age diseases |",
        "|---|---:|---|---|---|---|---:|",
    ])
    for c in fn["final_candidates"][:20]:
        plasma_txt = c["plasma_direction"].replace("_", " ")
        if c["plasma_organ_clock"]:
            plasma_txt += f" ({c['plasma_organ_clock']} clock)"
        if c["protage"]:
            plasma_txt += " [ProtAge]"
        cg_txt = c["causal_genetics"].replace("_", " ") if c["causal_genetics"] else "none"
        moa_txt = (c["moa_direction"] or "n/a").replace("_", " ")
        if c.get("plasma_alignment"):
            moa_txt += f" ({c['plasma_alignment'].replace('_', ' ')})"
        lines.append(
            f"| **{c['symbol']}** | {c['layers']}/10 | {c['indication_scope'].replace('_', ' ')} | {moa_txt} | {plasma_txt} | {cg_txt} | {c['age_diseases']} |"
        )

    lines.extend([
        "",
        "## Reproducing This Report",
        "",
        "```bash",
        ".venv/bin/python scripts/benchmark_geroprotectors.py --md-out docs/04-validation-benchmark.md",
        "```",
        "",
    ])
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path, default=None)
    parser.add_argument("--md-out", type=Path, default=None)
    args = parser.parse_args()

    res = run_benchmark()
    md = render_markdown(res)
    if args.json_out:
        args.json_out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    if args.md_out:
        args.md_out.write_text(md, encoding="utf-8")
    print(md)


if __name__ == "__main__":
    main()
