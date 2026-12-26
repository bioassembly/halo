"""Command-line interface for querying HALO multi-omic snapshots."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .client import DEFAULT_REMOTE_BASE, HaloClient


def _default_base() -> str:
    local = Path("frontend/pages-dist/data")
    if (local / "cross-source.json").is_file():
        return str(local)
    return DEFAULT_REMOTE_BASE


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="halo-aging",
        description="Query HALO multi-omic human aging targets and RO-Crate TSV tables.",
    )
    parser.add_argument(
        "--data-dir",
        default=_default_base(),
        help="Path to local HALO Pages data directory or remote base URL.",
    )
    parser.add_argument("--json", action="store_true", dest="as_json", help="Emit JSON output.")

    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("summary", help="Print dataset coverage and source counts.")

    p_gene = sub.add_parser("gene", help="Inspect a human aging gene profile.")
    p_gene.add_argument("symbol", help="Human gene symbol or NCBI Gene ID (e.g. MTOR, MIF).")

    p_query = sub.add_parser("query", help="Filter human aging targets by translational criteria.")
    p_query.add_argument("--non-oncology", action="store_true")
    p_query.add_argument("--non-essential", action="store_true")
    p_query.add_argument("--zero-safety", action="store_true")
    p_query.add_argument("--plasma-aligned", action="store_true")
    p_query.add_argument("--no-trial-failures", action="store_true")
    p_query.add_argument("--causal-only", action="store_true")
    p_query.add_argument("--structure", default="")
    p_query.add_argument("--single-cell", default="")
    p_query.add_argument("--has-gendr", action="store_true")
    p_query.add_argument("--transcriptomics", default="")
    p_query.add_argument("--methylation", default="")
    p_query.add_argument("--pqtl", default="")
    p_query.add_argument("--perturbseq", default="")
    p_query.add_argument("--senepy", default="")
    p_query.add_argument("--interventions", default="")
    p_query.add_argument("--sc-immune", default="")
    p_query.add_argument("--aging-wave", default="")
    p_query.add_argument("--centenarian", default="")
    p_query.add_argument("--chip", default="")
    p_query.add_argument("--organ-sc", default="")
    p_query.add_argument("--dna-layer", default="")
    p_query.add_argument("--limit", type=int, default=25)

    p_table = sub.add_parser("table", help="Preview rows from any of HALO's RO-Crate TSV tables.")
    p_table.add_argument("name", help="Table stem (e.g. human-aging-transcriptomics, nia-itp-outcomes).")
    p_table.add_argument("--limit", type=int, default=10)

    p_stress = sub.add_parser(
        "risk-check",
        aliases=["stress-test"],
        help="Run HALO's 10-point target risk check and wet-lab / trial blueprint.",
    )
    p_stress.add_argument("gene", help="Human gene symbol, HALO ID or NCBI Gene ID (e.g. BCL2L1, IL1R1, FOXO3).")
    p_stress.add_argument("--action", choices=["inhibit", "activate"], default="inhibit")

    p_bal = sub.add_parser(
        "organ-balance",
        help="Audit LINCS L1000 cross-organ aging trade-offs or find organ-balancing drug partners.",
    )
    p_bal.add_argument("--anchor", default="", help="Anchor drug to balance (e.g. dexamethasone, rapamycin, alpelisib).")
    p_bal.add_argument("--organ", default="", help="Focus organ (brain, heart, vascular, lung, liver, kidney, muscle, adipose, immune, skin).")
    p_bal.add_argument("--clinical-only", action="store_true")
    p_bal.add_argument("--non-oncology-only", action="store_true")
    p_bal.add_argument("--zero-aggravation", action="store_true")
    p_bal.add_argument("--exclude-high-risk", action="store_true")
    p_bal.add_argument("--exclude-boxed-or-withdrawn", action="store_true")
    p_bal.add_argument("--bbb", choices=["", "BBB+", "BBB-"], default="", help="Filter by B3DB blood-brain barrier permeability")
    p_bal.add_argument("--limit", type=int, default=15)

    p_reg = sub.add_parser("regimens", help="Solve optimal 3-pillar-safe 2-drug human clinical aging regimens")
    p_reg.add_argument("--goal", choices=["whole_body", "brain_cns", "senomorphic"], default="whole_body")
    p_reg.add_argument("--include-investigational", action="store_true", help="Include Phase 1-3 drugs (default: approved only)")
    p_reg.add_argument("--non-oncology", action="store_true")
    p_reg.add_argument("--include-boxed", action="store_true")
    p_reg.add_argument("--limit", type=int, default=10)

    p_drug = sub.add_parser("drug", help="Print a unified human translational scorecard or Markdown dossier for any HALO drug.")
    p_drug.add_argument("compound", help="Compound name or ChEMBL ID (e.g. rapamycin, metformin, doxycycline, anakinra).")
    p_drug.add_argument("--markdown", action="store_true", help="Output the complete Markdown Drug Translational Dossier.")

    p_dcmp = sub.add_parser("drug-compare", help="Compare any two HALO drugs head-to-head across safety, BBB, LINCS organs, MetaMEx, senolytics, and ITP.")
    p_dcmp.add_argument("a", help="First compound name or ChEMBL ID.")
    p_dcmp.add_argument("b", help="Second compound name or ChEMBL ID.")
    p_dcmp.add_argument("--markdown", action="store_true", help="Output the complete Markdown Head-to-Head Comparison Dossier.")

    p_fr = sub.add_parser("frontier", help="Show Track 1 repurposing vs Track 2 un-drugged novel-drug human aging discovery frontier.")
    p_fr.add_argument("--track", choices=["all", "repurpose", "novel"], default="all")
    p_fr.add_argument("--max-fails", type=int, default=0)
    p_fr.add_argument("--min-lines", type=int, default=3)
    p_fr.add_argument("--limit", type=int, default=20)
    p_fr.add_argument("--markdown", action="store_true", help="Output the complete Markdown Discovery Frontier Brief.")

    p_dna = sub.add_parser("dna", help="Query HALO DNA & genome evidence profiles.")
    p_dna.add_argument("--profile", default="", help="variant_locus, repair_protective, age_elevated, constrained_somatic, or grch38_mapped")
    p_dna.add_argument("--regime", default="", help="safe_editable, locked_clonal, essential_hub, or peripheral")
    p_dna.add_argument("--aav-fit", default="", help="single_aav, tight_single_aav, dual_aav_or_mrna, crispr_only, ncrna_compact")
    p_dna.add_argument("--dna-crew", default="", help="any_repair, double_strand_break, nucleotide_excision, base_excision, chromatin_remodeling, telomere_maintenance, mitochondrial_biogenesis")
    p_dna.add_argument("--progeroid-only", action="store_true")
    p_dna.add_argument("--mtdna-only", action="store_true")
    p_dna.add_argument("--somatic-only", action="store_true")
    p_dna.add_argument("--somatic-tissue", default="", help="any, multi_tissue, blood, oral_epithelium, esophagus, stomach, bladder, male_germline")
    p_dna.add_argument("--base-editable-only", action="store_true")
    p_dna.add_argument("--promoter-cpg-only", action="store_true")
    p_dna.add_argument("--reprogramming-only", action="store_true")
    p_dna.add_argument("--consensus-reset-only", action="store_true")
    p_dna.add_argument("--organ-enhancer", default="", help="any, brain, heart, muscle, adipose, skin, immune, or liver")
    p_dna.add_argument("--mammal-evo", default="")
    p_dna.add_argument("--q", default="")
    p_dna.add_argument("--limit", type=int, default=20)
    p_dna.add_argument("--markdown", action="store_true", help="Output a Markdown DNA report.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    client = HaloClient(args.data_dir)

    if args.command == "summary":
        cs = client.cross_source()
        payload = {
            "genes": len(cs["gene_profiles"]),
            "sources": sorted(cs["sources"].keys()),
            "causal_interactions": len(cs["causal_interactions"]),
            "chemical_modulators": len(cs["chemical_modulators"]),
        }
        if args.as_json:
            print(json.dumps(payload, indent=2))
        else:
            print(f"HALO genes: {payload['genes']} | causal edges: {payload['causal_interactions']} | chemical modulators: {payload['chemical_modulators']}")
            print(f"Pinned source layers ({len(payload['sources'])}): {', '.join(payload['sources'])}")
        return 0

    if args.command == "gene":
        prof = client.gene(args.symbol)
        if not prof:
            print(f"Gene not found in HALO: {args.symbol}", file=sys.stderr)
            return 1
        if args.as_json:
            print(json.dumps(prof, indent=2))
        else:
            cl = prof.get("clinical") or {}
            st = prof.get("structure") or {}
            sc = prof.get("single_cell") or {}
            tx = prof.get("aging_transcriptomics") or {}
            pb = prof.get("plasma_biomarker") or {}
            print(f"{prof['symbol']} (NCBI {prof['entrez']}) | layers={prof.get('layer_count', 0)}/10 | CellAge={prof.get('cellage_effect') or 'none'}")
            print(f"  Clinical: stage={cl.get('max_clinical_stage') or 'none'}, drugs={cl.get('clinical_drug_count', 0)}, scope={cl.get('indication_scope') or 'none'}")
            if st:
                print(f"  Structure: {st['structural_class']} ({st['protein_class']}), pLDDT={st['mean_plddt']}, PDBs={st['pdb_count']}")
            if sc:
                print(f"  Single-cell: {sc['breadth']} (Tau={sc['tau']:.3f}), peak={sc['top_cell_type']} ({sc['top_ncpm']:.1f} nCPM)")
            if pb:
                print(f"  Plasma protein: {pb['direction']} (q={pb.get('age_qval')})")
            if tx:
                print(f"  Aging mRNA: blood={tx.get('blood_direction') or 'none'} (Z={tx.get('blood_meta_z')}), GTEx tissues={tx.get('gtex_age_tissue_count', 0)}, concordance={tx.get('plasma_mrna_concordance') or 'n/a'}")
            ep = prof.get("epigenetic_methylation") or {}
            if ep:
                print(f"  DNA methylation: tier={ep['tier']}, linear={ep['linear_age_cpgs']}, nonlinear={ep['nonlinear_age_cpgs']}, mortality={ep['mortality_cpgs']}, horvath={len(ep['horvath_cpgs'])}")
            ukb = prof.get("ukb_pqtl") or {}
            if ukb:
                print(f"  UKB-PPP (N=54,219): cis_pqtl={ukb.get('cis_pqtl_rsid') or ('yes' if ukb.get('has_cis_pqtl') else 'none')}, gtex_coloc={ukb.get('gtex_coloc_count', 0)}, sex_dimorphic={ukb.get('sex_dimorphic')}")
            ps = prof.get("perturbseq") or {}
            if ps:
                print(f"  CRISPRi Perturb-seq ({ps['primary_cell_line']}): DE={ps['de_gene_count']}, aging_shifted={ps['aging_genes_shifted']}, SASP={ps['senmayo_down']} down/{ps['senmayo_up']} up, SIGNOR={ps['signor_concordant']}/{ps['signor_tested']}")
        return 0

    if args.command == "query":
        rows = client.query_targets(
            non_oncology_only=args.non_oncology,
            non_essential_only=args.non_essential,
            zero_safety_flags=args.zero_safety,
            plasma_aligned=args.plasma_aligned,
            no_trial_failures=args.no_trial_failures,
            causal_only=args.causal_only,
            structure=args.structure,
            single_cell=args.single_cell,
            has_gendr=args.has_gendr,
            transcriptomics=args.transcriptomics,
            methylation=args.methylation,
            pqtl=args.pqtl,
            perturbseq=args.perturbseq,
            senepy=args.senepy,
            interventions=args.interventions,
            sc_immune=args.sc_immune,
            aging_wave=args.aging_wave,
            centenarian=args.centenarian,
            chip=args.chip,
            organ_sc=args.organ_sc,
            dna_layer=args.dna_layer,
        )
        shown = rows[: max(1, args.limit)]
        if args.as_json:
            print(json.dumps({"total": len(rows), "rows": shown}, indent=2))
        else:
            print(f"Matched {len(rows)} HALO targets (showing {len(shown)}):")
            for r in shown:
                cl = r.get("clinical") or {}
                print(f"  {r['symbol']:10s}  layers={r.get('layer_count', 0):2d}/10  stage={cl.get('max_clinical_stage') or '-':10s}  scope={cl.get('indication_scope') or '-'}")
        return 0

    if args.command == "table":
        rows = client.table(args.name)
        shown = rows[: max(1, args.limit)]
        if args.as_json:
            print(json.dumps({"table": args.name, "total": len(rows), "rows": shown}, indent=2))
        else:
            print(f"Table {args.name}: {len(rows)} rows (showing {len(shown)})")
            for row in shown:
                print(" ", row)
        return 0

    if args.command in ("risk-check", "stress-test"):
        res = client.stress_test(args.gene, action=args.action)
        if "error" in res:
            print(res["error"], file=sys.stderr)
            return 1
        if args.as_json:
            print(json.dumps(res, indent=2))
        else:
            c = res["counts"]
            print(f"{res['gene']} ({res['action']}): verdict={res['verdict']} (pass={c['pass']}, caution={c['caution']}, fail={c['fail']}, unknown={c['unknown']})")
            print(f"  {res['summary']}")
            for chk in res["checks"]:
                print(f"  [{chk['status'].upper():7s}] {chk['label']}: {chk['headline']}")
            bp = res["blueprint"]
            drugs = ", ".join(f"{d['compound']} ({d['max_stage']})" for d in bp["recommended_repurposing_drugs"]) or "none"
            probes = ", ".join(bp["wet_lab_chemical_probes"]) or "none"
            tox = ", ".join(f"{t['label']} ({t['ncpm']:.1f} nCPM)" for t in bp["toxicity_monitor_cells"]) or "none >= 15 nCPM"
            print("  Trial blueprint:")
            print(f"    Repurposing drugs: {drugs}")
            print(f"    Wet-lab probes: {probes}")
            print(f"    Toxicity monitor cells: {tox}")
            print(f"    Mouse strategy (non-human): {bp['preclinical_mouse_strategy']}")
            if bp["compartment_warning"]:
                print(f"    Compartment warning: {bp['compartment_warning']}")
            if bp.get("cross_organ_discordance_note"):
                print(f"    Cross-organ discordance: {bp['cross_organ_discordance_note']}")
            if bp.get("human_intervention_note"):
                print(f"    Human interventions: {bp['human_intervention_note']}")
            if bp.get("senepy_note"):
                print(f"    Single-cell senescence: {bp['senepy_note']}")
            if bp.get("sc_immune_clock_note"):
                print(f"    Single-cell immune clock: {bp['sc_immune_clock_note']}")
            if bp.get("aging_wave_note"):
                print(f"    Nonlinear aging wave: {bp['aging_wave_note']}")
            if bp.get("centenarian_note"):
                print(f"    Centenarian proteome: {bp['centenarian_note']}")
            if bp.get("chip_note"):
                print(f"    Clonal hematopoiesis (CHIP): {bp['chip_note']}")
            if bp.get("multi_ancestry_clock_note"):
                print(f"    Multi-ancestry organ clock: {bp['multi_ancestry_clock_note']}")
            if bp.get("telomere_note"):
                print(f"    Telomere length genetics: {bp['telomere_note']}")
            if bp.get("muscle_sc_note"):
                print(f"    Skeletal muscle single-cell: {bp['muscle_sc_note']}")
            if bp.get("sasp_secretome_note"):
                print(f"    Secreted SASP proteome: {bp['sasp_secretome_note']}")
            if bp.get("brain_seaad_note"):
                print(f"    Brain single-cell (SEA-AD): {bp['brain_seaad_note']}")
            if bp.get("organ_sc_note"):
                print(f"    Organ single-cell aging: {bp['organ_sc_note']}")
            if bp.get("dna_genome_note"):
                print(f"    DNA & genome: {bp['dna_genome_note']}")
        return 0

    if args.command == "organ-balance":
        res = client.organ_drug_balance(
            anchor=args.anchor,
            organ=args.organ,
            clinical_only=args.clinical_only,
            non_oncology_only=args.non_oncology_only,
            zero_aggravation=args.zero_aggravation,
            exclude_high_risk=args.exclude_high_risk,
            exclude_boxed_or_withdrawn=args.exclude_boxed_or_withdrawn,
            bbb_filter=args.bbb,
            limit=args.limit,
        )
        if args.as_json:
            print(json.dumps(res, indent=2))
        elif res["mode"] == "partner_balance":
            a = res["anchor"]
            print(f"Anchor: {a['compound']} (rev={a['reversed_count']}, agg={a['aggravated_count']}: {', '.join(a['aggravates_organs']) or 'none'})")
            print(f"Matched {res['matched_partners']} organ-balancing partners (showing {len(res['partners'])}):")
            for p in res["partners"]:
                d = p["partner"]
                sf = f" shared_faers={p['shared_faers_events'][:3]}" if p.get("shared_faers_events") else ""
                sp = f" shared_pk={p['shared_pk_genes'][:3]}" if p.get("shared_pk_genes") else ""
                print(
                    f"  + {d['compound']:24s} rescues=[{', '.join(p['rescued_organs'])}] "
                    f"comb_agg=[{', '.join(p['combined_aggravates']) or 'none'}] net={p['combined_net']:+d} risk={p['combo_safety_risk']}{sf}{sp}"
                )
        else:
            s = res["summary"]
            print(
                f"Cross-organ L1000 audit: {s['cross_organ_tradeoffs']}/{s['total_compounds']} trade-offs, "
                f"{s['zero_aggravation_clinical']} zero-agg clinical, "
                f"{s.get('exercise_mimetics', 0)} exercise mimetics, {s.get('disuse_mimetics', 0)} disuse mimetics"
            )
            for r in res["rows"]:
                pv = r.get("pv") or {}
                pv_tag = " [WITHDRAWN]" if pv.get("withdrawn") else (" [BLACK-BOX]" if pv.get("black_box_warning") else "")
                ex = r.get("exercise_concordance") or {}
                ex_tag = f" [{ex['flag']}]" if ex.get("flag") and ex["flag"] != "neutral" else ""
                bbb = r.get("bbb") or {}
                bbb_tag = f" [{bbb['bbb_class']}]" if bbb.get("bbb_class") else ""
                print(
                    f"  {r['compound']:24s} rev={r['reversed_count']} agg={r['aggravated_count']} "
                    f"net={r['total_organ_net']:+d} sasp={r['senmayo_net']:+d} risk={r['safety_risk']}{bbb_tag}{pv_tag}{ex_tag}"
                )
        return 0

    if args.command == "regimens":
        res = client.optimize_regimens(
            goal=args.goal,
            approved_only=not args.include_investigational,
            non_oncology_only=args.non_oncology,
            exclude_boxed_or_withdrawn=not args.include_boxed,
            limit=args.limit,
        )
        if args.as_json:
            print(json.dumps(res, indent=2))
        else:
            print(f"Optimal 2-drug clinical regimens [goal={res['goal']}, eligible={res['eligible_clinical_drugs']}, clean_pairs={res['total_clean_pairs']}]:")
            for idx_r, reg in enumerate(res["regimens"], 1):
                a, b = reg["drug_a"], reg["drug_b"]
                print(
                    f"  {idx_r:2d}. {a['compound']} + {b['compound']} | "
                    f"rev={len(reg['combined_reverses'])}/10 agg={len(reg['combined_aggravates'])} "
                    f"net={reg['combined_net']:+d} sasp={reg['combined_senmayo_net']:+d} "
                    f"bbb_brain={'yes' if reg['bbb_brain_covered'] else 'no'}"
                )
        return 0

    if args.command == "drug":
        try:
            sc = client.drug_scorecard(args.compound)
        except (LookupError, ValueError) as exc:
            print(str(exc), file=sys.stderr)
            return 1
        if args.as_json:
            print(json.dumps(sc, indent=2))
        elif args.markdown:
            print(sc["markdown"])
        else:
            print(f"{sc['compound']} [{sc['max_stage'] or 'Preclinical'}, {'non-oncology' if sc['non_oncology'] else sc['indication_scope']}] risk={sc['safety_summary']['risk']}")
            for h in sc["highlights"]:
                print(f"  - {h}")
        return 0

    if args.command == "drug-compare":
        try:
            comp = client.compare_drugs(args.a, args.b)
        except (LookupError, ValueError) as exc:
            print(str(exc), file=sys.stderr)
            return 1
        if args.as_json:
            print(json.dumps(comp, indent=2))
        elif args.markdown:
            print(comp["markdown"])
        else:
            a, b = comp["drug_a"], comp["drug_b"]
            ia = comp["interaction_audit"]
            print(f"{a['compound']} vs. {b['compound']} | 3-pillar={'CLEAN' if ia['three_pillar_clean'] else ia['interaction_risk'].upper()}")
            if ia["flags"]:
                print(f"  Interaction flags: {'; '.join(ia['flags'])}")
            cl = comp.get("combined_lincs_organs")
            if cl:
                print(
                    f"  Combined 10-organ LINCS: {len(cl['combined_reverses'])} rev / {len(cl['combined_aggravates'])} agg "
                    f"(net {cl['combined_net']:+d}, SASP {cl['combined_senmayo_net']:+d})"
                )
        return 0

    if args.command == "frontier":
        res = client.discovery_frontier(
            track=args.track,
            max_fails=args.max_fails,
            min_lines=args.min_lines,
            limit=args.limit,
        )
        if args.as_json:
            print(json.dumps(res, indent=2))
        elif args.markdown:
            print(res["markdown"])
        else:
            s = res["summary"]
            print(
                f"Discovery Frontier [min_lines={args.min_lines}, max_fails={args.max_fails}]: "
                f"Track 1 repurpose={s['repurpose_total']}, Track 2 novel={s['novel_total']}, "
                f"hallmarks needing novel drugs={s['hallmarks_needing_novel_drugs']}/{s['total_hallmarks']}"
            )
            if res["repurpose_ready"]:
                print("  Track 1 (Ready-to-Trial Repurposing):")
                for r in res["repurpose_ready"]:
                    print(f"    {r['symbol']:8s} {r['evidence_count']}/11 [{r['verdict']}] {r['indication_scope']}")
            if res["novel_frontier"]:
                print("  Track 2 (Un-drugged Novel-Drug Frontier):")
                for r in res["novel_frontier"]:
                    print(f"    {r['symbol']:8s} {r['evidence_count']}/11 [{r['verdict']}] {r['recommended_modality']}")
        return 0

    if args.command == "dna":
        try:
            res = client.dna_planner(
                profile=args.profile,
                regime=args.regime,
                aav_fit=args.aav_fit,
                dna_crew=args.dna_crew,
                progeroid_only=args.progeroid_only,
                mtdna_only=args.mtdna_only,
                somatic_only=args.somatic_only,
                somatic_tissue=args.somatic_tissue,
                base_editable_only=args.base_editable_only,
                promoter_cpg_only=args.promoter_cpg_only,
                reprogramming_only=args.reprogramming_only,
                consensus_reset_only=args.consensus_reset_only,
                organ_enhancer=args.organ_enhancer,
                mammal_evo=args.mammal_evo,
                q=args.q,
                limit=args.limit,
            )
        except ValueError as exc:
            print(str(exc), file=sys.stderr)
            return 1
        if args.as_json:
            print(json.dumps(res, indent=2))
        elif args.markdown:
            print(res["markdown"])
        else:
            s = res["summary"]
            pc = s["profile_counts"]
            print(
                f"HALO DNA Profiles: matched {res['total']}/{s['total_genes']} genes | "
                f"variant={pc['variant_locus']}, repair={pc['repair_protective']}, "
                f"age_elevated={pc['age_elevated']}, constrained={pc['constrained_somatic']} | "
                f"single_AAV={s['aav_counts'].get('single_aav', 0)}"
            )
            for r in res["rows"]:
                cds = f"{r['cds_bp']:,}bp" if r["cds_bp"] else "ncRNA"
                print(f"  {r['symbol']:10s} [{r['profile_label']}] {cds:9s} | {r['evidence_summary']}")
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
