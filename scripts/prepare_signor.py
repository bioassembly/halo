"""Extract human SIGNOR causal interactions and chemical modulators for HALO's 1,060 aging genes."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

SOURCES = Path(__file__).resolve().parents[1] / "data/sources"
SYNONYMS = Path(__file__).resolve().parents[1] / "data/seed/synonyms.json"
COLUMNS = (
    "signor_id",
    "entity_a",
    "type_a",
    "db_a",
    "id_a",
    "entrez_a",
    "entity_b",
    "type_b",
    "db_b",
    "id_b",
    "entrez_b",
    "effect",
    "mechanism",
    "residue",
    "direct",
    "pmid",
    "score",
)


def _catalogue_gene_lookup(manifest: dict):
    """Map canonical HALO gene symbols and unique aliases to NCBI Gene IDs."""
    sym_to_entrez: dict[str, str] = {}
    alias_to_entrez: dict[str, set[str]] = defaultdict(set)
    entrez_to_canonical: dict[str, str] = {}

    for source, id_col, sym_col, delim in (
        ("genage", "entrez gene id", "symbol", ","),
        ("cellage", "Entrez ID", "Gene symbol", "\t"),
    ):
        with (SOURCES / manifest[source]["file"]).open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle, delimiter=delim):
                entrez = row[id_col].strip()
                symbol = row[sym_col].strip()
                if entrez not in entrez_to_canonical:
                    entrez_to_canonical[entrez] = symbol
                    sym_to_entrez[symbol.upper()] = entrez
                elif symbol.upper() != entrez_to_canonical[entrez].upper():
                    alias_to_entrez[symbol.upper()].add(entrez)

    for entry in json.loads(SYNONYMS.read_text(encoding="utf-8"))["synonyms"]:
        if entry.get("type") != "Gene":
            continue
        entrez = sym_to_entrez.get(entry["canonical"].upper())
        if not entrez:
            continue
        for variant in entry.get("variants", []):
            alias_to_entrez[variant.upper()].add(entrez)

    def resolve(name: str) -> str | None:
        key = name.strip().upper()
        if key in sym_to_entrez:
            return sym_to_entrez[key]
        hits = alias_to_entrez.get(key)
        return next(iter(hits)) if hits and len(hits) == 1 else None

    return resolve, entrez_to_canonical


def extract(raw_tsv: Path, output: Path, manifest: dict) -> None:
    resolve, canonical = _catalogue_gene_lookup(manifest)
    seen: set[tuple[str, str, str, str, str]] = set()
    rows = []

    with raw_tsv.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "SIGNOR_ID", "ENTITYA", "TYPEA", "DATABASEA", "IDA",
            "ENTITYB", "TYPEB", "DATABASEB", "IDB",
            "EFFECT", "MECHANISM", "RESIDUE", "TAX_ID", "DIRECT", "PMID", "SCORE",
        }
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Unexpected SIGNOR TSV columns")

        for row in reader:
            if row["TAX_ID"].strip() != "9606":
                continue
            pmid = row["PMID"].strip()
            if not pmid.isdigit() or pmid == "0":
                continue
            type_a = row["TYPEA"].strip().lower()
            type_b = row["TYPEB"].strip().lower()
            if type_b != "protein" or row["DATABASEB"].strip() != "UNIPROT":
                continue
            entrez_b = resolve(row["ENTITYB"])
            if not entrez_b:
                continue

            if type_a == "protein":
                if row["DATABASEA"].strip() != "UNIPROT":
                    continue
                entrez_a = resolve(row["ENTITYA"])
                if not entrez_a or entrez_a == entrez_b:
                    continue
                entity_a = canonical[entrez_a]
            elif type_a in ("chemical", "smallmolecule"):
                entrez_a = ""
                entity_a = row["ENTITYA"].strip()
                if not entity_a:
                    continue
            else:
                continue

            record = {
                "signor_id": row["SIGNOR_ID"].strip(),
                "entity_a": entity_a,
                "type_a": type_a,
                "db_a": row["DATABASEA"].strip(),
                "id_a": row["IDA"].strip(),
                "entrez_a": entrez_a,
                "entity_b": canonical[entrez_b],
                "type_b": "protein",
                "db_b": row["DATABASEB"].strip(),
                "id_b": row["IDB"].strip(),
                "entrez_b": entrez_b,
                "effect": row["EFFECT"].strip(),
                "mechanism": row["MECHANISM"].strip(),
                "residue": row["RESIDUE"].strip(),
                "direct": row["DIRECT"].strip(),
                "pmid": pmid,
                "score": row["SCORE"].strip(),
            }
            dedup_key = (
                record["signor_id"],
                record["entrez_a"] or record["entity_a"].lower(),
                record["entrez_b"],
                record["residue"],
                record["pmid"],
            )
            if dedup_key in seen:
                continue
            seen.add(dedup_key)
            rows.append(record)

    if not rows:
        raise ValueError("SIGNOR slice is empty")
    rows.sort(
        key=lambda r: (
            r["signor_id"],
            r["type_a"],
            r["entity_a"].casefold(),
            r["entity_b"].casefold(),
            r["pmid"],
            r["residue"],
        )
    )
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    digest = hashlib.sha256(output.read_bytes()).hexdigest()
    ppi = sum(r["type_a"] == "protein" for r in rows)
    chem = sum(r["type_a"] != "protein" for r in rows)
    print(f"{len(rows)} rows ({ppi} protein-protein, {chem} chemical-protein), SHA-256 {digest}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw_tsv", type=Path)
    parser.add_argument("output", type=Path, default=SOURCES / "signor_human.tsv", nargs="?")
    args = parser.parse_args()
    extract(args.raw_tsv, args.output, json.loads((SOURCES / "manifest.json").read_text(encoding="utf-8")))
