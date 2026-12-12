"""Fetch and pin UniProtKB Swiss-Prot + AlphaFold DB v6 structural druggability metrics for HALO genes.

Sources (both CC BY 4.0):
  - UniProtKB REST API (https://rest.uniprot.org/uniprotkb/search): reviewed human Swiss-Prot
    entries matched by exact NCBI Gene ID (accession, sequence length, functional keywords,
    and experimental PDB structure count).
  - AlphaFold Protein Structure Database API v6 (https://alphafold.ebi.ac.uk/api/prediction/{acc}):
    global mean pLDDT, very-high/confident/low/very-low (intrinsically disordered) residue fractions,
    and exact entry ID (e.g. AF-P42345-F1).

Output:
  data/sources/structural_druggability.tsv
"""
from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import json
import pathlib
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parents[1]
GENAGE_CSV = ROOT / "data" / "sources" / "genage_human.csv"
CELLAGE_TSV = ROOT / "data" / "sources" / "cellage3.tsv"
OUT_TSV = ROOT / "data" / "sources" / "structural_druggability.tsv"
CACHE_PATH = pathlib.Path(
    "/home/evernest/.gemini/antigravity-cli/brain/da4353b7-9bec-4ad3-bd43-e527ab3c845d/scratch/alphafold_v6_cache.json"
)
UA = "HALO-Structural-Prep/1.0 (+https://github.com/bioassembly/halo)"


def load_halo_genes() -> dict[str, str]:
    genes: dict[str, str] = {}
    with GENAGE_CSV.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            eid = (row.get("entrez gene id") or "").strip()
            sym = (row.get("symbol") or "").strip()
            if eid and sym:
                genes[eid] = sym
    with CELLAGE_TSV.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            eid = (row.get("Entrez ID") or "").strip()
            sym = (row.get("Gene symbol") or "").strip()
            if eid and sym and eid not in genes:
                genes[eid] = sym
    return genes


def http_json(url: str, retries: int = 3) -> Any:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            last_err = exc
            time.sleep(0.5 * (attempt + 1))
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"Failed fetching {url}: {last_err}")


def classify_protein(keywords: list[str]) -> str:
    kw_set = {k.lower() for k in keywords}
    if any("kinase" in k for k in kw_set):
        return "kinase"
    if any(k in kw_set for k in ("g-protein coupled receptor", "receptor", "ion channel")):
        return "receptor_channel"
    if any(k in kw_set for k in ("protease", "hydrolase", "oxidoreductase", "ligase", "isomerase", "lyase", "methyltransferase", "acetyltransferase", "deacetylase", "phosphatase", "helicase", "nuclease", "gtpase")):
        return "enzyme"
    if any(k in kw_set for k in ("transcription regulation", "activator", "repressor", "dna-binding", "chromatin regulator")):
        return "transcription_chromatin"
    if any(k in kw_set for k in ("cytokine", "growth factor", "hormone", "secreted")):
        return "secreted_ligand"
    if any(k in kw_set for k in ("chaperone", "heat shock")):
        return "chaperone"
    if any("transferase" in k for k in kw_set):
        return "enzyme"
    return "other"


def fetch_uniprot_map(entrez_ids: list[str]) -> dict[str, dict[str, Any]]:
    result: dict[str, dict[str, Any]] = {}
    batch_size = 40
    for i in range(0, len(entrez_ids), batch_size):
        chunk = entrez_ids[i : i + batch_size]
        or_clause = " OR ".join(f"xref:geneid-{eid}" for eid in chunk)
        query = f"organism_id:9606 AND reviewed:true AND ({or_clause})"
        params = urllib.parse.urlencode(
            {
                "query": query,
                "fields": "accession,gene_primary,xref_geneid,xref_pdb,length,keyword",
                "format": "json",
                "size": "200",
            }
        )
        data = http_json(f"https://rest.uniprot.org/uniprotkb/search?{params}")
        for entry in (data or {}).get("results", []):
            acc = entry.get("primaryAccession", "")
            seq_len = int((entry.get("sequence") or {}).get("length") or 0)
            xrefs = entry.get("uniProtKBCrossReferences") or []
            gids = [x["id"] for x in xrefs if x.get("database") == "GeneID" and x.get("id")]
            pdbs = [x["id"] for x in xrefs if x.get("database") == "PDB" and x.get("id")]
            kws = [k["name"] for k in (entry.get("keywords") or []) if k.get("name")]
            pclass = classify_protein(kws)
            for gid in gids:
                if gid not in chunk:
                    continue
                prev = result.get(gid)
                # Prefer entry with more experimental PDBs, then canonical shorter accession order
                if prev is None or len(pdbs) > prev["pdb_count"] or (
                    len(pdbs) == prev["pdb_count"] and acc < prev["uniprot_id"]
                ):
                    result[gid] = {
                        "uniprot_id": acc,
                        "protein_length": seq_len,
                        "pdb_count": len(pdbs),
                        "protein_class": pclass,
                    }
    return result


def fetch_alphafold_entry(acc: str) -> dict[str, Any] | None:
    data = http_json(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    if not data or not isinstance(data, list):
        return None
    # Pick F1 fragment or first record
    chosen = next((item for item in data if str(item.get("entryId", "")).endswith("-F1")), data[0])
    return {
        "alphafold_id": chosen.get("entryId", f"AF-{acc}-F1"),
        "alphafold_version": int(chosen.get("latestVersion") or 0),
        "mean_plddt": chosen.get("globalMetricValue"),
        "very_high_pct": chosen.get("fractionPlddtVeryHigh"),
        "confident_pct": chosen.get("fractionPlddtConfident"),
        "low_pct": chosen.get("fractionPlddtLow"),
        "disordered_pct": chosen.get("fractionPlddtVeryLow"),
    }


def classify_structure(mean_plddt: float | None, disordered: float | None) -> str:
    if mean_plddt is None or disordered is None:
        return "no_model"
    if disordered >= 0.50 or mean_plddt < 60.0:
        return "highly_disordered"
    if mean_plddt >= 75.0 and disordered < 0.25:
        return "well_ordered"
    return "mixed_domain"


def main() -> None:
    halo = load_halo_genes()
    entrez_sorted = sorted(halo.keys(), key=int)
    print(f"Fetching UniProtKB reviewed human entries for {len(entrez_sorted)} HALO genes...")
    up_map = fetch_uniprot_map(entrez_sorted)
    print(f"Matched {len(up_map)} / {len(entrez_sorted)} HALO genes to reviewed human UniProtKB entries.")

    cache: dict[str, dict[str, Any] | None] = {}
    if CACHE_PATH.exists():
        cache = json.loads(CACHE_PATH.read_text(encoding="utf-8"))

    accs = sorted({v["uniprot_id"] for v in up_map.values() if v["uniprot_id"]})
    missing = [a for a in accs if a not in cache]
    print(f"Fetching AlphaFold DB v6 summaries for {len(missing)} uncached UniProt accessions ({len(cache)} cached)...")
    if missing:
        with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
            fut_map = {pool.submit(fetch_alphafold_entry, acc): acc for acc in missing}
            done = 0
            for fut in concurrent.futures.as_completed(fut_map):
                acc = fut_map[fut]
                try:
                    cache[acc] = fut.result()
                except Exception as exc:  # noqa: BLE001
                    print(f"  WARN {acc}: {exc}")
                    cache[acc] = None
                done += 1
                if done % 200 == 0 or done == len(missing):
                    print(f"  AlphaFold progress: {done}/{len(missing)}")
        CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
        CACHE_PATH.write_text(json.dumps(cache, indent=2), encoding="utf-8")

    rows: list[dict[str, Any]] = []
    counts: dict[str, int] = {}
    with_pdb = 0
    for eid in entrez_sorted:
        info = up_map.get(eid)
        if not info:
            continue
        acc = info["uniprot_id"]
        af = cache.get(acc) or {}
        mean_plddt = af.get("mean_plddt")
        disordered = af.get("disordered_pct")
        sclass = classify_structure(mean_plddt, disordered)
        counts[sclass] = counts.get(sclass, 0) + 1
        if info["pdb_count"] > 0:
            with_pdb += 1
        rows.append(
            {
                "entrez": eid,
                "symbol": halo[eid],
                "uniprot_id": acc,
                "protein_length": info["protein_length"],
                "protein_class": info["protein_class"],
                "pdb_count": info["pdb_count"],
                "alphafold_id": af.get("alphafold_id", ""),
                "alphafold_version": af.get("alphafold_version", ""),
                "mean_plddt": f"{mean_plddt:.2f}" if isinstance(mean_plddt, (int, float)) else "",
                "very_high_pct": f"{af['very_high_pct']:.3f}" if isinstance(af.get("very_high_pct"), (int, float)) else "",
                "confident_pct": f"{af['confident_pct']:.3f}" if isinstance(af.get("confident_pct"), (int, float)) else "",
                "low_pct": f"{af['low_pct']:.3f}" if isinstance(af.get("low_pct"), (int, float)) else "",
                "disordered_pct": f"{disordered:.3f}" if isinstance(disordered, (int, float)) else "",
                "structural_class": sclass,
            }
        )

    fields = [
        "entrez",
        "symbol",
        "uniprot_id",
        "protein_length",
        "protein_class",
        "pdb_count",
        "alphafold_id",
        "alphafold_version",
        "mean_plddt",
        "very_high_pct",
        "confident_pct",
        "low_pct",
        "disordered_pct",
        "structural_class",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    print(f"Wrote {len(rows)} rows to {OUT_TSV} (sha256={sha})")
    print(f"Structural classes: {counts}; with experimental PDB: {with_pdb}")


if __name__ == "__main__":
    main()
