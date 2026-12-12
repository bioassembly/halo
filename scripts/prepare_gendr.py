"""Fetch and pin HAGR GenDR Build 4 human-ortholog dietary restriction genes for HALO.

Source (CC BY 3.0):
  - HAGR GenDR Build 4 (https://genomics.senescence.info/diet/download.php?organism=Homo%20sapiens)
    Wuttke et al. (2012), PLoS Genetics 8(8):e1002834 (PMID 22912585).

Note: GenDR genetic manipulations are performed in non-human model organisms (C. elegans,
D. melanogaster, M. musculus, S. cerevisiae) and mapped to human orthologs by HAGR.
HALO keeps this dietary restriction bridge strictly separated from human clinical genetics.

Output:
  data/sources/gendr_dietary_restriction.tsv
"""
from __future__ import annotations

import csv
import hashlib
import io
import pathlib
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
GENAGE_CSV = ROOT / "data" / "sources" / "genage_human.csv"
CELLAGE_TSV = ROOT / "data" / "sources" / "cellage3.tsv"
OUT_TSV = ROOT / "data" / "sources" / "gendr_dietary_restriction.tsv"
SOURCE_URL = "https://genomics.senescence.info/diet/download.php?organism=Homo%20sapiens"
UA = "HALO-GenDR-Prep/1.0 (+https://github.com/bioassembly/halo)"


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


def main() -> None:
    halo = load_halo_genes()
    req = urllib.request.Request(SOURCE_URL, headers={"User-Agent": UA})
    raw = urllib.request.urlopen(req, timeout=30).read()
    raw_sha = hashlib.sha256(raw).hexdigest()
    print(f"Downloaded GenDR human ortholog table: {len(raw)} bytes (sha256={raw_sha})")

    text = raw.decode("utf-8", "replace")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")

    grouped: dict[str, dict[str, set[str] | int]] = {}
    for row in reader:
        hid = (row.get("homolog entrez_id") or "").strip().strip('"')
        if hid not in halo:
            continue
        sp = (row.get("species_name") or "").strip().strip('"')
        msym = (row.get("gene_symbol") or "").strip().strip('"')
        bucket = grouped.setdefault(hid, {"species": set(), "model_genes": set(), "records": 0})
        if sp:
            bucket["species"].add(sp)  # type: ignore[union-attr]
        if msym:
            bucket["model_genes"].add(f"{msym} ({sp})" if sp else msym)  # type: ignore[union-attr]
        bucket["records"] = int(bucket["records"]) + 1  # type: ignore[arg-type]

    rows = []
    for eid in sorted(grouped.keys(), key=int):
        b = grouped[eid]
        sp_list = sorted(b["species"])  # type: ignore[arg-type]
        mg_list = sorted(b["model_genes"])  # type: ignore[arg-type]
        rows.append(
            {
                "entrez": eid,
                "symbol": halo[eid],
                "species_count": len(sp_list),
                "record_count": b["records"],
                "species": "|".join(sp_list),
                "model_genes": "|".join(mg_list),
            }
        )

    fields = ["entrez", "symbol", "species_count", "record_count", "species", "model_genes"]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    out_sha = hashlib.sha256(OUT_TSV.read_bytes()).hexdigest()
    print(f"Wrote {len(rows)} matched HALO GenDR rows to {OUT_TSV} (sha256={out_sha})")


if __name__ == "__main__":
    main()
