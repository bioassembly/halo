"""Zero-dependency Python client demo for querying HALO static Pages snapshots or live APIs.

Delegates to the packaged `halo_aging.HaloClient` and prints a multi-omic verification summary.

Example:
    python3 examples/halo_client.py --data-dir frontend/pages-dist/data
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from halo_aging import HaloClient  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify HaloClient against a HALO data directory or URL.")
    parser.add_argument("--data-dir", default="frontend/pages-dist/data", help="Path or base URL to HALO data folder.")
    args = parser.parse_args()

    client = HaloClient(args.data_dir)
    sources = client.sources()
    print("Loaded HALO cross-source index:", len(client.cross_source()["gene_profiles"]), "genes")
    print("Sources:", sorted(sources.keys()))

    aligned = client.query_targets(
        non_oncology_only=True,
        non_essential_only=True,
        zero_safety_flags=True,
        plasma_aligned=True,
        no_trial_failures=True,
    )
    print(f"Counter-aging MoA-aligned safe non-oncology targets ({len(aligned)}):", [g["symbol"] for g in aligned])

    itp = client.table("nia-itp-outcomes")
    pos_itp = [r["compound"] for r in itp if r["verdict"] == "positive"]
    print(f"NIA ITP positive mouse interventions ({len(pos_itp)}):", pos_itp)

    sc_rows = client.table("single-cell-expression")
    bcl2l1 = client.gene("BCL2L1")
    bcl_peak = (bcl2l1 or {}).get("single_cell", {}).get("top_cell_type", "n/a")
    print(f"HPA 26.0 single-cell rows: {len(sc_rows)} (BCL2L1 peak cell type: {bcl_peak})")

    st_rows = client.table("structural-druggability")
    gd_rows = client.table("gendr-dietary-restriction")
    tx_rows = client.table("human-aging-transcriptomics")
    ep_rows = client.table("epigenetic-methylation")
    mif = client.gene("MIF")
    mif_plddt = (mif or {}).get("structure", {}).get("mean_plddt", "n/a")
    mif_conc = (mif or {}).get("aging_transcriptomics", {}).get("plasma_mrna_concordance", "n/a")
    foxo3 = client.gene("FOXO3")
    fox_mort = (foxo3 or {}).get("epigenetic_methylation", {}).get("top_mortality_cpg", "n/a")
    print(f"AlphaFold v6 structural rows: {len(st_rows)} (MIF mean pLDDT: {mif_plddt}); GenDR DR orthologs: {len(gd_rows)}")
    print(f"Human aging transcriptomics rows: {len(tx_rows)} (MIF blood mRNA vs plasma concordance: {mif_conc})")
    print(f"DNA methylation aging/mortality rows: {len(ep_rows)} (FOXO3 top mortality CpG: {fox_mort})")


if __name__ == "__main__":
    main()
