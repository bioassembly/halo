"""Extract the human BioGRID records whose two NCBI Gene IDs are in HALO."""

import argparse
import csv
import hashlib
import io
import json
import re
from pathlib import Path
from zipfile import ZipFile

SOURCES = Path(__file__).resolve().parents[1] / "data/sources"
COLUMNS = {
    "id": "#BioGRID Interaction ID",
    "entrez_a": "Entrez Gene Interactor A",
    "entrez_b": "Entrez Gene Interactor B",
    "symbol_a": "Official Symbol Interactor A",
    "symbol_b": "Official Symbol Interactor B",
    "method": "Experimental System",
    "throughput": "Throughput",
    "publication": "Publication Source",
    "author": "Author",
    "source_database": "Source Database",
}


def extract(archive: Path, output: Path, manifest: dict) -> None:
    with archive.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != manifest["biogrid"]["archive_sha256"]:
            raise ValueError("Unexpected BioGRID archive checksum")
    ids = set()
    for source, column, delimiter in (("genage", "entrez gene id", ","), ("cellage", "Entrez ID", "\t")):
        with (SOURCES / manifest[source]["file"]).open(encoding="utf-8-sig", newline="") as handle:
            ids.update(row[column] for row in csv.DictReader(handle, delimiter=delimiter))

    rows = []
    with ZipFile(archive) as bundle, bundle.open(manifest["biogrid"]["archive_member"]) as raw:
        reader = csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8-sig", newline=""), delimiter="\t")
        required = {*COLUMNS.values(), "Organism ID Interactor A", "Organism ID Interactor B", "Experimental System Type"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Unexpected BioGRID TAB3 columns")
        for row in reader:
            a, b = row[COLUMNS["entrez_a"]], row[COLUMNS["entrez_b"]]
            if (a != b and a in ids and b in ids
                and row["Organism ID Interactor A"] == row["Organism ID Interactor B"] == "9606"
                and row["Experimental System Type"] == "physical"
                and re.fullmatch(r"PUBMED:[1-9][0-9]*", row[COLUMNS["publication"]])):
                rows.append({key: row[field] for key, field in COLUMNS.items()})

    if not rows or len(rows) != len({row["id"] for row in rows}):
        raise ValueError("BioGRID slice is empty or has duplicate interaction IDs")
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda row: int(row["id"])))
    print(f"{len(rows)} rows, SHA-256 {hashlib.sha256(output.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.archive, args.output, json.loads((SOURCES / "manifest.json").read_text()))
