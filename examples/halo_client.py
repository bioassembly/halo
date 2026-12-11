"""Zero-dependency Python client for querying HALO static Pages snapshots or live APIs.

Works offline against a local static Pages bundle (`frontend/pages-dist/data`) or online
against `https://bioassembly.github.io/halo/data/` or a local FastAPI instance.

Example:
    python3 examples/halo_client.py --data-dir frontend/pages-dist/data
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import urllib.request
from pathlib import Path


class HaloClient:
    """Read-only client for HALO's cross-source index and 22 RO-Crate 1.1 TSV tables."""

    def __init__(self, base: str | Path = "https://bioassembly.github.io/halo/data") -> None:
        self._local: Path | None = Path(base) if Path(str(base)).exists() else None
        self._url: str = str(base).rstrip("/")
        self._cross_source: dict | None = None

    def _read_text(self, rel_path: str) -> str:
        if self._local is not None:
            return (self._local / rel_path).read_text(encoding="utf-8")
        req = urllib.request.Request(
            f"{self._url}/{rel_path}",
            headers={"User-Agent": "HALO-Python-Client/1.0"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            return resp.read().decode("utf-8")

    def cross_source(self) -> dict:
        if self._cross_source is None:
            self._cross_source = json.loads(self._read_text("cross-source.json"))
        return self._cross_source

    def table(self, name: str) -> list[dict[str, str]]:
        """Load any RO-Crate TSV table by stem (e.g. 'drug-moa', 'clinical-trials', 'nia-itp-outcomes')."""
        fname = name if name.endswith(".tsv") else f"{name}.tsv"
        return list(csv.DictReader(io.StringIO(self._read_text(fname)), delimiter="\t"))

    def gene(self, symbol: str) -> dict | None:
        needle = symbol.strip().upper()
        for entrez, prof in self.cross_source()["gene_profiles"].items():
            if prof["symbol"].upper() == needle or entrez == needle:
                return {"entrez": entrez, **prof}
        return None

    def query_targets(
        self,
        *,
        non_oncology_only: bool = False,
        non_essential_only: bool = False,
        zero_safety_flags: bool = False,
        plasma_aligned: bool = False,
        no_trial_failures: bool = False,
        causal_only: bool = False,
    ) -> list[dict]:
        out: list[dict] = []
        for entrez, prof in self.cross_source()["gene_profiles"].items():
            clin = prof.get("clinical") or {}
            if non_oncology_only and clin.get("indication_scope") not in ("non_oncology_approved", "non_oncology_clinical"):
                continue
            if non_essential_only and clin.get("is_essential") is not False:
                continue
            if zero_safety_flags and (clin.get("safety_liability_count", 0) > 0 or clin.get("is_cancer_driver")):
                continue
            dm = prof.get("drug_moa") or {}
            if plasma_aligned and dm.get("plasma_alignment") not in ("counter_aging", "bidirectional_choice"):
                continue
            ct = prof.get("clinical_trials") or {}
            if no_trial_failures and (ct.get("safety_stopped", 0) > 0 or ct.get("efficacy_stopped", 0) > 0):
                continue
            if causal_only and not prof.get("causal_genetics"):
                continue
            out.append({"entrez": entrez, **prof})
        out.sort(key=lambda r: (-r.get("layer_count", 0), r["symbol"]))
        return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify HaloClient against a HALO data directory or URL.")
    parser.add_argument("--data-dir", default="frontend/pages-dist/data", help="Path or base URL to HALO data folder.")
    args = parser.parse_args()

    client = HaloClient(args.data_dir)
    sources = client.cross_source()["sources"]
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


if __name__ == "__main__":
    main()
