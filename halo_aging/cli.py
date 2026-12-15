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
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
