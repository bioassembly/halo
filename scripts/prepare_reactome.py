"""Build HALO's human pathway index from the three tab-separated Reactome release 98 files."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILES = {
    "ReactomePathways.txt": "b8103a50d625ffb6acd18cddffcce0ceb0fdf36b19392d104c32bb1fcc7e2f9f",
    "ReactomePathwaysRelation.txt": "aa3609ee852442899b400bf4817b36311d820883ecd75259ed77531d93d8f1dc",
    "NCBI2Reactome_All_Levels.txt": "272ca73c16eb285be1698e07c81912335a1d3804e125f789f5160dff150be243",
}
# Native human processes selected for the aging atlas. Include their Reactome descendants.
TOPICS = (
    "R-HSA-9612973", "R-HSA-69620", "R-HSA-2559583", "R-HSA-4839726", "R-HSA-73894",
    "R-HSA-3299685", "R-HSA-9614085", "R-HSA-74751", "R-HSA-109606", "R-HSA-165159",
    "R-HSA-1592230", "R-HSA-611105", "R-HSA-157579", "R-HSA-381119",
)


def catalogue_genes():
    symbols = defaultdict(list)
    for file, key, symbol, delim in (("genage_human.csv", "entrez gene id", "symbol", ","),
                                      ("cellage3.tsv", "Entrez ID", "Gene symbol", "\t")):
        with (ROOT / "data/sources" / file).open(encoding="utf-8-sig", newline="") as source:
            for row in csv.DictReader(source, delimiter=delim):
                names = symbols[row[key]]
                if row[symbol] not in names:
                    names.append(row[symbol])
    synonyms = json.loads((ROOT / "data/seed/synonyms.json").read_text())["synonyms"]
    variants = {entry["canonical"]: entry["variants"] for entry in synonyms if entry["type"] == "Gene"}
    genes = {}
    for gene, names in symbols.items():
        canonical = names[0]
        aliases = (set(names[1:]) | set(variants.get(canonical, []))) - {canonical}
        genes[gene] = {"symbol": canonical}
        if aliases:
            genes[gene]["aliases"] = sorted(aliases)
    return genes


def prepare(directory):
    for name, checksum in FILES.items():
        with (directory / name).open("rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != checksum:
                raise ValueError(f"Unexpected Reactome 98 checksum for {name}")
    with (directory / "ReactomePathways.txt").open() as source:
        names = {pid: title.strip() for pid, title, species in csv.reader(source, delimiter="\t")
                 if species == "Homo sapiens"}
    children = defaultdict(set)
    with (directory / "ReactomePathwaysRelation.txt").open() as source:
        for parent, child in csv.reader(source, delimiter="\t"):
            if parent in names and child in names:
                children[parent].add(child)
    topics = defaultdict(set)
    for root in TOPICS:
        pending = [root]
        while pending:
            pid = pending.pop()
            if root not in topics[pid]:
                topics[pid].add(root)
                pending.extend(children[pid])

    genes = catalogue_genes()
    members = defaultdict(lambda: defaultdict(set))
    with (directory / "NCBI2Reactome_All_Levels.txt").open() as source:
        for gene, pid, _, _, code, species in csv.reader(source, delimiter="\t"):
            if species == "Homo sapiens" and pid in topics and gene in genes:
                members[pid][gene].add(code)
    return {
        "release": 98, "organism": "Homo sapiens", "identifier": "NCBI Gene",
        "source": "https://reactome.org/download/98/NCBI2Reactome_All_Levels.txt",
        "license": "https://reactome.org/license/", "topics": list(TOPICS),
        "pathways": [{"id": pid, "name": names[pid], "topics": sorted(topics[pid]),
                      "genes": {gid: sorted(codes) for gid, codes in sorted(members[pid].items(), key=lambda item: int(item[0]))}}
                     for pid in sorted(members, key=lambda key: (names[key].casefold(), key))],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--output", type=Path, default=ROOT / "frontend/src/data/reactome-pathways.json")
    args = parser.parse_args()
    result = prepare(args.directory)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, ensure_ascii=False, separators=(",", ":")) + "\n")
