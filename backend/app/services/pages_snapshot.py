"""Build the GitHub Pages downloads from the bundled, public seed."""
import argparse
from collections import defaultdict
from contextlib import closing
import json
from pathlib import Path
import re
import shutil
import sqlite3

from backend.app.core.persistence import SCHEMA
from backend.app.core.store import read_graph
from backend.app.services.cross_source import CROSS_SOURCE_TABLES, cross_source_index, cross_source_tsv
from backend.app.services.exporter import EXPORT_FORMATS, export_graph, map_snapshot, rdf_context, study_pairs, to_json, vocabulary
from backend.app.services.normalizer import add_entity_aliases
from backend.app.services.seed_loader import SOURCES, populate, source_manifest


def write_browse_files(output, entities, relations):
    # Drawing the map needs endpoints and counts. Each entity page loads its own studies.
    details = defaultdict(list)
    for relation in relations:
        source, target = relation["from"], relation["to"]
        details[source].append(relation)
        if source != target:
            details[target].append(relation)
    files = output / "entities"
    files.mkdir(exist_ok=True)
    for eid, entity in entities.items():
        if not re.fullmatch(r"[a-z0-9_]+:[a-z0-9_+.-]+", eid):
            raise ValueError(f"Unsupported public entity ID for a Pages file: {eid}")
        edges = details[eid]
        ids = {eid} | {r[end] for r in edges for end in ("from", "to")}
        write_json(files / f"{eid.replace(':', '--', 1)}.json", {
            "entity": entity, "relations": edges, "labels": {i: entities[i]["label"] for i in sorted(ids)},
        })
    write_json(output / "map.json", map_snapshot(entities, relations))
    write_json(output / "study-pairs.json", study_pairs(entities, relations))
    cross_source = cross_source_index(entities, relations)
    write_json(output / "cross-source.json", cross_source)
    for table in CROSS_SOURCE_TABLES:
        (output / f"{table}.tsv").write_text(cross_source_tsv(cross_source, table), encoding="utf-8")
    # Search results preview a citation. The full record lives on the entity page.
    write_json(output / "search.json", {"entities": list(entities.values()), "relations": [
        {**r, "evidence": r["evidence"][:1]} if r["extraction_method"] == "biogrid_release" else r
        for r in relations
    ]})


def write_json(path, value):
    path.write_text(json.dumps(value, separators=(",", ":")), encoding="utf-8")


def write_snapshot(output: Path) -> None:
    # The site build should have no path to anyone's local state or review queue.
    with closing(sqlite3.connect(":memory:")) as conn:
        conn.execute("PRAGMA foreign_keys = ON")
        conn.executescript(SCHEMA)
        populate(conn)
        entities, relations = read_graph(conn)

    add_entity_aliases(entities)

    output.mkdir(parents=True, exist_ok=True)
    write_browse_files(output, entities, relations)
    manifest = source_manifest()
    write_json(output / "sources.json", manifest)
    write_json(output / "context.jsonld", {"@context": rdf_context()})
    write_json(output / "vocabulary.jsonld", vocabulary(entities.values(), relations))
    notice = manifest["biogrid"]["license_file"]
    shutil.copyfile(SOURCES / notice, output / notice)
    for fmt in EXPORT_FORMATS:
        payload = export_graph(entities, relations, fmt)
        extension = "ttl" if fmt == "turtle" else fmt
        content = payload["content"] if "content" in payload else to_json(payload)
        (output / f"halo.{extension}").write_text(content, encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    write_snapshot(parser.parse_args().output)
