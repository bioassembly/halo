#!/usr/bin/env python3
"""Prepare HALO's empirical human CRISPRi Perturb-seq ground truth table.

Source: Replogle et al. (2022) Cell, Mapping information-rich genotype-phenotype
landscapes with genome-scale Perturb-seq (DOI: 10.1016/j.cell.2022.05.013;
Figshare+ dataset DOI: 10.25452/figshare.plus.20029387, CC BY 4.0).

Combines diploid non-cancer human RPE1 CRISPRi pseudo-bulk profiles
(`rpe1_normalized_bulk_01.h5ad`) and genome-wide human K562 CRISPRi profiles
(`K562_gwps_normalized_bulk_01.h5ad`), matching perturbed and readout genes by
exact Ensembl Gene ID (fallback to exact HGNC symbol for SenMayo SASP readouts).

Outputs compact, deterministic per-gene empirical knockdown metrics to
`data/sources/perturbseq_crispri.tsv`.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
from collections import defaultdict
from pathlib import Path

import anndata as ad
import numpy as np

RPE1_URL = "https://ndownloader.figshare.com/files/35775512"
K562_URL = "https://ndownloader.figshare.com/files/35773217"

MIN_CELLS = 10
SHIFT_Z = 0.50
SIGNOR_Z = 0.25


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_halo_context(root: Path) -> tuple[
    dict[str, tuple[str, str]],
    dict[str, str],
    set[str],
    set[str],
    set[str],
    dict[str, dict[str, int]],
]:
    ens_to_halo: dict[str, tuple[str, str]] = {}
    entrez_to_sym: dict[str, str] = {}
    with (root / "data/sources/opentargets_targets.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t", lineterminator="\n"):
            entrez = r["entrez"].strip()
            sym = r["symbol"].strip()
            ens = r["ensembl_id"].strip()
            entrez_to_sym[entrez] = sym
            if ens:
                ens_to_halo[ens] = (entrez, sym)

    senmayo_syms: set[str] = set()
    with (root / "data/sources/senmayo_human.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t", lineterminator="\n"):
            s = (r.get("senmayo_symbol") or "").strip().upper()
            if s:
                senmayo_syms.add(s)
            hs = (r.get("halo_symbol") or "").strip().upper()
            if hs:
                senmayo_syms.add(hs)

    cellage_effects: dict[str, set[str]] = defaultdict(set)
    with (root / "data/sources/cellage3.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t", lineterminator="\n"):
            entrez = (r.get("Entrez ID") or "").strip()
            eff = (r.get("Senescence Effect") or "").strip()
            if entrez and eff in ("Induces", "Inhibits"):
                cellage_effects[entrez].add(eff)
    cellage_induces = {e for e, s in cellage_effects.items() if s == {"Induces"}}
    cellage_inhibits = {e for e, s in cellage_effects.items() if s == {"Inhibits"}}

    signor_raw: dict[str, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    with (root / "data/sources/signor_human.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t", lineterminator="\n"):
            if r.get("type_a") != "protein" or r.get("type_b") != "protein":
                continue
            ea = (r.get("entrez_a") or "").strip()
            eb = (r.get("entrez_b") or "").strip()
            eff = (r.get("effect") or "").strip().lower()
            if not ea or not eb or ea == eb:
                continue
            if eff.startswith("up-regulates"):
                signor_raw[ea][eb].add(1)
            elif eff.startswith("down-regulates"):
                signor_raw[ea][eb].add(-1)
    signor_edges: dict[str, dict[str, int]] = {}
    for ea, tgts in signor_raw.items():
        clean = {eb: next(iter(signs)) for eb, signs in tgts.items() if len(signs) == 1}
        if clean:
            signor_edges[ea] = clean

    return ens_to_halo, entrez_to_sym, senmayo_syms, cellage_induces, cellage_inhibits, signor_edges


def _extract_cell_line(
    h5ad_path: Path,
    cell_line: str,
    ens_to_halo: dict[str, tuple[str, str]],
    senmayo_syms: set[str],
    cellage_induces: set[str],
    cellage_inhibits: set[str],
    signor_edges: dict[str, dict[str, int]],
) -> dict[str, dict]:
    adata = ad.read_h5ad(h5ad_path)
    var_ids = [str(v) for v in adata.var.index]
    var_names = [str(v).upper() for v in adata.var["gene_name"].tolist()]

    # Map readout column indices
    halo_cols: list[tuple[int, str, str]] = []  # (col_idx, entrez, symbol)
    entrez_to_col: dict[str, int] = {}
    senmayo_cols: list[int] = []
    for idx, (gid, gname) in enumerate(zip(var_ids, var_names)):
        if gid in ens_to_halo:
            entrez, sym = ens_to_halo[gid]
            halo_cols.append((idx, entrez, sym))
            entrez_to_col[entrez] = idx
        if gname in senmayo_syms:
            senmayo_cols.append(idx)

    # Pick best perturbation guide per HALO gene (num_cells_filtered >= MIN_CELLS, strongest knockdown)
    obs = adata.obs
    candidates: dict[str, list[tuple[float, float, int, str]]] = defaultdict(list)
    for row_idx, raw_key in enumerate(obs.index):
        parts = str(raw_key).split("_")
        ens = parts[-1] if parts and parts[-1].startswith("ENSG") else ""
        if ens not in ens_to_halo:
            continue
        entrez, sym = ens_to_halo[ens]
        ncells = float(obs["num_cells_filtered"].iloc[row_idx])
        if not np.isfinite(ncells) or ncells < MIN_CELLS:
            continue
        fold_val = float(obs["fold_expr"].iloc[row_idx]) if "fold_expr" in obs.columns else np.nan
        # Sort by valid fold_expr ascending (stronger knockdown first), then higher cell count
        sort_fold = fold_val if np.isfinite(fold_val) and fold_val >= 0 else 9.9
        candidates[entrez].append((sort_fold, -ncells, row_idx, sym))

    X = adata.X
    results: dict[str, dict] = {}
    for entrez, items in candidates.items():
        items.sort()
        _, _, row_idx, sym = items[0]
        vec = np.asarray(X[row_idx], dtype=np.float64).ravel()

        ncells = int(round(float(obs["num_cells_filtered"].iloc[row_idx])))
        fold_raw = float(obs["fold_expr"].iloc[row_idx]) if "fold_expr" in obs.columns else np.nan
        fold_expr = fold_raw if np.isfinite(fold_raw) else None
        ep_raw = float(obs["energy_test_p_value"].iloc[row_idx]) if "energy_test_p_value" in obs.columns else np.nan
        energy_p = ep_raw if np.isfinite(ep_raw) else None
        ad_raw = float(obs["anderson_darling_counts"].iloc[row_idx]) if "anderson_darling_counts" in obs.columns else np.nan
        de_count = int(round(ad_raw)) if np.isfinite(ad_raw) else 0

        down_hits: list[tuple[float, str]] = []
        up_hits: list[tuple[float, str]] = []
        aging_shifted = 0
        ca_ind_down = 0
        ca_ind_up = 0
        ca_inh_down = 0
        ca_inh_up = 0

        for col_idx, tgt_entrez, tgt_sym in halo_cols:
            if tgt_entrez == entrez:
                continue
            z = float(vec[col_idx])
            if not np.isfinite(z):
                continue
            if z <= -SHIFT_Z:
                aging_shifted += 1
                down_hits.append((z, tgt_sym))
                if tgt_entrez in cellage_induces:
                    ca_ind_down += 1
                elif tgt_entrez in cellage_inhibits:
                    ca_inh_down += 1
            elif z >= SHIFT_Z:
                aging_shifted += 1
                up_hits.append((z, tgt_sym))
                if tgt_entrez in cellage_induces:
                    ca_ind_up += 1
                elif tgt_entrez in cellage_inhibits:
                    ca_inh_up += 1

        sm_down = 0
        sm_up = 0
        for col_idx in senmayo_cols:
            z = float(vec[col_idx])
            if not np.isfinite(z):
                continue
            if z <= -SHIFT_Z:
                sm_down += 1
            elif z >= SHIFT_Z:
                sm_up += 1

        # Empirical CRISPRi vs direct 1-hop SIGNOR causal direction concordance
        # Knocking down A predicts: activates (+1) -> target B goes DOWN (z < 0);
        #                           inhibits  (-1) -> target B goes UP   (z > 0).
        sig_tested = 0
        sig_conc = 0
        sig_disc = 0
        for tgt_entrez, sign in signor_edges.get(entrez, {}).items():
            col_idx = entrez_to_col.get(tgt_entrez)
            if col_idx is None:
                continue
            z = float(vec[col_idx])
            if not np.isfinite(z) or abs(z) < SIGNOR_Z:
                continue
            sig_tested += 1
            expected_z_sign = -sign
            if (z < 0 and expected_z_sign < 0) or (z > 0 and expected_z_sign > 0):
                sig_conc += 1
            else:
                sig_disc += 1

        down_hits.sort(key=lambda t: (t[0], t[1]))
        up_hits.sort(key=lambda t: (-t[0], t[1]))

        results[entrez] = {
            "entrez": entrez,
            "symbol": sym,
            "cell_line": cell_line,
            "cells_filtered": ncells,
            "on_target_fold_expr": fold_expr,
            "energy_test_p": energy_p,
            "de_gene_count": de_count,
            "aging_genes_shifted": aging_shifted,
            "senmayo_down": sm_down,
            "senmayo_up": sm_up,
            "cellage_induces_down": ca_ind_down,
            "cellage_induces_up": ca_ind_up,
            "cellage_inhibits_down": ca_inh_down,
            "cellage_inhibits_up": ca_inh_up,
            "signor_tested": sig_tested,
            "signor_concordant": sig_conc,
            "signor_discordant": sig_disc,
            "top_down_aging": [f"{s}:{z:+.2f}" for z, s in down_hits[:6]],
            "top_up_aging": [f"{s}:{z:+.2f}" for z, s in up_hits[:6]],
        }
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description="Build HALO Replogle 2022 Perturb-seq CRISPRi TSV.")
    parser.add_argument("--rpe1", type=Path, required=True, help="Path to rpe1_normalized_bulk_01.h5ad")
    parser.add_argument("--k562", type=Path, required=True, help="Path to K562_gwps_normalized_bulk_01.h5ad")
    parser.add_argument("--out", type=Path, default=Path("data/sources/perturbseq_crispri.tsv"))
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    out_path = args.out if args.out.is_absolute() else root / args.out

    ens_to_halo, _entrez_to_sym, senmayo_syms, ca_ind, ca_inh, signor_edges = _load_halo_context(root)

    print(f"SHA256 RPE1: {_sha256(args.rpe1)}")
    print(f"SHA256 K562: {_sha256(args.k562)}")

    rpe1_res = _extract_cell_line(args.rpe1, "RPE1", ens_to_halo, senmayo_syms, ca_ind, ca_inh, signor_edges)
    k562_res = _extract_cell_line(args.k562, "K562", ens_to_halo, senmayo_syms, ca_ind, ca_inh, signor_edges)

    all_entrez = sorted(set(rpe1_res) | set(k562_res), key=lambda e: int(e))
    fieldnames = [
        "entrez", "symbol", "cell_lines", "primary_cell_line", "has_rpe1_non_cancer",
        "cells_filtered", "on_target_fold_expr", "energy_test_p", "de_gene_count",
        "aging_genes_shifted",
        "senmayo_down", "senmayo_up",
        "cellage_induces_down", "cellage_induces_up",
        "cellage_inhibits_down", "cellage_inhibits_up",
        "signor_tested", "signor_concordant", "signor_discordant",
        "top_down_aging", "top_up_aging",
    ]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for entrez in all_entrez:
            in_rpe1 = entrez in rpe1_res
            in_k562 = entrez in k562_res
            # Prefer diploid non-cancer RPE1 as primary when available
            rec = rpe1_res[entrez] if in_rpe1 else k562_res[entrez]
            cell_lines = "|".join([c for c, ok in (("RPE1", in_rpe1), ("K562", in_k562)) if ok])
            w.writerow({
                "entrez": entrez,
                "symbol": rec["symbol"],
                "cell_lines": cell_lines,
                "primary_cell_line": rec["cell_line"],
                "has_rpe1_non_cancer": "YES" if in_rpe1 else "NO",
                "cells_filtered": rec["cells_filtered"],
                "on_target_fold_expr": f"{rec['on_target_fold_expr']:.3f}" if rec["on_target_fold_expr"] is not None else "",
                "energy_test_p": f"{rec['energy_test_p']:.4g}" if rec["energy_test_p"] is not None else "",
                "de_gene_count": rec["de_gene_count"],
                "aging_genes_shifted": rec["aging_genes_shifted"],
                "senmayo_down": rec["senmayo_down"],
                "senmayo_up": rec["senmayo_up"],
                "cellage_induces_down": rec["cellage_induces_down"],
                "cellage_induces_up": rec["cellage_induces_up"],
                "cellage_inhibits_down": rec["cellage_inhibits_down"],
                "cellage_inhibits_up": rec["cellage_inhibits_up"],
                "signor_tested": rec["signor_tested"],
                "signor_concordant": rec["signor_concordant"],
                "signor_discordant": rec["signor_discordant"],
                "top_down_aging": "|".join(rec["top_down_aging"]),
                "top_up_aging": "|".join(rec["top_up_aging"]),
            })

    rpe1_only = sum(1 for e in all_entrez if e in rpe1_res and e not in k562_res)
    both = sum(1 for e in all_entrez if e in rpe1_res and e in k562_res)
    k562_only = sum(1 for e in all_entrez if e not in rpe1_res and e in k562_res)
    tot_tested = sum((rpe1_res[e] if e in rpe1_res else k562_res[e])["signor_tested"] for e in all_entrez)
    tot_conc = sum((rpe1_res[e] if e in rpe1_res else k562_res[e])["signor_concordant"] for e in all_entrez)
    tot_disc = sum((rpe1_res[e] if e in rpe1_res else k562_res[e])["signor_discordant"] for e in all_entrez)
    sasp_supp = sum(1 for e in all_entrez if (rpe1_res[e] if e in rpe1_res else k562_res[e])["senmayo_down"] > (rpe1_res[e] if e in rpe1_res else k562_res[e])["senmayo_up"])
    print(f"Wrote {len(all_entrez)} HALO genes to {out_path}")
    print(f"  RPE1 non-cancer: {len(rpe1_res)} (both={both}, RPE1-only={rpe1_only}), K562-only={k562_only}")
    print(f"  Empirical net SenMayo SASP suppression on knockdown: {sasp_supp} genes")
    print(f"  SIGNOR 1-hop empirical concordance: {tot_conc}/{tot_tested} ({100.0 * tot_conc / max(1, tot_tested):.1f}%), discordant={tot_disc}")
    print(f"  Output TSV SHA256: {_sha256(out_path)}")


if __name__ == "__main__":
    main()
