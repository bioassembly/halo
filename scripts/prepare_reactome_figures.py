"""Extract Reactome 98 diagrams and their SBGN reactions for the HALO pathway directory."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
import tarfile
from xml.etree import ElementTree as ET

from prepare_reactome import FILES, ROOT, catalogue_genes

SVG = "diagrams.svg.tgz"
SBGN = "homo_sapiens.sbgn.tar.gz"
EVENTS = "NCBI2ReactomeReactions.txt"
CHECKSUMS = {
    EVENTS: "9f2a5cec735d58dcace8397b91b4ac086d0cee690a408d78a070a530597a7fa4",
    SVG: "017da2b23fa965d0db6d560a87aa43b7c60a940f26d293b7c531443887f2ead9",
    SBGN: "ac6f4fc0f2ea3f3c2d896ede2b24d213220ab3591ad5d085c7bb0b9d167f4eb0",
    **{key: FILES[key] for key in ("ReactomePathways.txt", "ReactomePathwaysRelation.txt")},
}
PROCESS = {"process", "association", "dissociation", "omitted process", "uncertain process"}
ROLES = {"consumption": "inputs", "production": "outputs", "catalysis": "catalysts",
         "stimulation": "stimulators", "inhibition": "inhibitors"}


def reactions(raw, event_ids):
    diagram = ET.fromstring(raw).find("{*}map")
    glyphs = {glyph.get("id"): glyph for glyph in diagram.findall("{*}glyph")}
    endpoints = {gid: gid for gid in glyphs}
    records = {}
    for gid, glyph in glyphs.items():
        for port in glyph.findall("{*}port"):
            port_id = port.attrib["id"]
            if port_id in endpoints:
                raise ValueError(f"Ambiguous diagram port {port_id}")
            endpoints[port_id] = gid
        if glyph.attrib["class"] in PROCESS:
            name = glyph.find("{*}label").attrib["text"]
            box = glyph.find("{*}bbox").attrib
            center = [float(box["x"]) + float(box["w"]) / 2, float(box["y"]) + float(box["h"]) / 2]
            records[gid] = {"glyph": gid, "name": name, "type": glyph.attrib["class"], "center": center}
            # The SBGN reaction vertex includes the database ID. Verify the exact
            # event name against the same release before linking a source record.
            event = event_ids.get((gid.split("_")[1], name))
            if event:
                records[gid]["reactome"] = event
    producers, consumers = defaultdict(set), defaultdict(set)
    for arc in diagram.findall("{*}arc"):
        kind = arc.attrib["class"]
        left, right = (endpoints[arc.attrib[key]] for key in ("source", "target"))
        reaction, participant = (left, right) if kind == "production" else (right, left)
        if reaction not in records or participant in records:
            raise ValueError(f"Unexpected endpoints for {kind} arc {arc.get('id')}")
        label = glyphs[participant].find("{*}label")
        name = label.attrib["text"] if label is not None else glyphs[participant].attrib["class"]
        records[reaction].setdefault(ROLES[kind], []).append(name)
        if kind == "production":
            producers[(participant, name)].add(reaction)
        elif kind == "consumption":
            consumers[(participant, name)].add(reaction)
    for (glyph, name), made_by in sorted(producers.items()):
        for producer in sorted(made_by):
            for consumer in sorted(consumers[(glyph, name)] - {producer}):
                records[producer].setdefault("productUses", []).append({
                    "participantGlyph": glyph, "participant": name, "reactionGlyph": consumer})
    return sorted(records.values(), key=lambda record: (record["name"].casefold(), record["glyph"]))


def nearest(pathway, parents, available):
    level, visited = {pathway}, set()
    while level and not level.intersection(available):
        visited.update(level)
        level = {parent for child in level for parent in parents[child]} - visited
    return sorted(level.intersection(available))


def prepare(directory, assets, data):
    for name, expected in CHECKSUMS.items():
        with (directory / name).open("rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != expected:
                raise ValueError(f"Unexpected Reactome 98 checksum for {name}")
    selection = json.loads((ROOT / "frontend/src/data/reactome-pathways.json").read_text())["pathways"]
    with (directory / "ReactomePathways.txt").open() as source:
        names = {pid: name.strip() for pid, name, species in csv.reader(source, delimiter="\t") if species == "Homo sapiens"}
    parents = defaultdict(set)
    with (directory / "ReactomePathwaysRelation.txt").open() as source:
        for parent, child in csv.reader(source, delimiter="\t"):
            if parent in names and child in names:
                parents[child].add(parent)
    assets.mkdir(parents=True, exist_ok=True)
    data.mkdir(parents=True, exist_ok=True)
    catalog = catalogue_genes()
    event_ids = {}
    assignments = defaultdict(lambda: defaultdict(set))
    with (directory / EVENTS).open() as source:
        for gene, stable_id, _, name, code, species in csv.reader(source, delimiter="\t"):
            if species == "Homo sapiens" and stable_id.startswith("R-HSA-"):
                event_ids[(stable_id.removeprefix("R-HSA-"), name.strip())] = stable_id
                if gene in catalog:
                    assignments[stable_id][gene].add(code)
    figures, rows = {}, {}
    with tarfile.open(directory / SBGN) as archive:
        files = {Path(f.name).stem: f for f in archive if f.isfile() and f.name.endswith(".sbgn")}
        mapped = {path["id"]: nearest(path["id"], parents, files) for path in selection}
        if any(not ids for ids in mapped.values()):
            raise ValueError("A selected pathway has no source diagram in its hierarchy")
        for pid in sorted(set().union(*mapped.values())):
            raw = archive.extractfile(files[pid]).read()
            (assets / (pid + ".sbgn")).write_bytes(raw)
            rows[pid] = reactions(raw, event_ids)
            figures[pid] = {"name": names[pid], "sbgnSha256": hashlib.sha256(raw).hexdigest(), "steps": len(rows[pid])}
    with tarfile.open(directory / SVG, "r|gz") as archive:
        for member in archive:
            file = Path(member.name)
            if not member.isfile() or file.suffix != ".svg" or file.stem not in figures:
                continue
            raw = archive.extractfile(member).read()
            svg = ET.fromstring(raw)
            (assets / file.name).write_bytes(raw)
            if svg.get("viewBox"):
                _, _, width, height = map(float, svg.attrib["viewBox"].replace(",", " ").split())
            else:
                width, height = (float(svg.attrib[k].removesuffix("px")) for k in ("width", "height"))
            figures[file.stem].update(width=width, height=height, viewBox=svg.get("viewBox", f"0 0 {width:g} {height:g}"),
                                      svgSha256=hashlib.sha256(raw).hexdigest())
    if any("svgSha256" not in f for f in figures.values()):
        raise ValueError("A diagram is missing its source SVG")
    children = defaultdict(list)
    for path in selection:
        for parent in sorted(parents[path["id"]]):
            children[parent].append(path["id"])
    index = {"release": 98, "sources": {name: "https://download.reactome.org/98/" + name for name in (SVG, SBGN, EVENTS)},
             "license": "https://reactome.org/license/", "pathways": mapped, "children": dict(sorted(children.items())), "figures": figures}
    drawn = {row["reactome"] for diagram in rows.values() for row in diagram if "reactome" in row}
    events = {event: {gene: sorted(codes) for gene, codes in sorted(assignments[event].items(), key=lambda pair: int(pair[0]))}
              for event in sorted(drawn & assignments.keys())}
    counts = defaultdict(int)
    for genes in events.values():
        for gene in genes:
            counts[gene] += 1
    gene_events = {"release": 98, "organism": "Homo sapiens", "source": index["sources"][EVENTS],
                   "geneIndex": {gene: {"symbol": symbol, "count": counts[gene]}
                                 for gene, symbol in sorted(catalog.items(), key=lambda pair: int(pair[0]))},
                   "events": events}
    for filename, content in (("reactome-figures", index), ("reactome-reactions", rows), ("reactome-gene-events", gene_events)):
        (data / (filename + ".json")).write_text(json.dumps(content, ensure_ascii=False, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--assets", type=Path, default=ROOT / "frontend/public/reactome/98")
    parser.add_argument("--data", type=Path, default=ROOT / "frontend/src/data")
    args = parser.parse_args()
    prepare(args.directory, args.assets, args.data)
