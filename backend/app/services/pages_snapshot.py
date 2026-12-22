"""Build the GitHub Pages downloads from the bundled, public seed."""
import argparse
from collections import defaultdict
from contextlib import closing
import hashlib
import json
from pathlib import Path
import re
import shutil
import sqlite3

from backend.app.core.persistence import SCHEMA
from backend.app.core.store import read_graph
from backend.app.services.cross_source import CROSS_SOURCE_TABLES, cross_source_index, cross_source_tsv, dna_loci_index
from backend.app.services.exporter import EXPORT_FORMATS, export_graph, map_snapshot, rdf_context, study_pairs, to_json, vocabulary
from backend.app.services.normalizer import add_entity_aliases
from backend.app.services.seed_loader import ROOT, SOURCES, populate, source_manifest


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
    write_json(output / "dna-loci.json", dna_loci_index())
    for table in CROSS_SOURCE_TABLES:
        (output / f"{table}.tsv").write_text(cross_source_tsv(cross_source, table), encoding="utf-8")
    # Search results preview a citation. The full record lives on the entity page.
    write_json(output / "search.json", {"entities": list(entities.values()), "relations": [
        {**r, "evidence": r["evidence"][:1]} if r["extraction_method"] == "biogrid_release" else r
        for r in relations
    ]})


def write_json(path, value):
    path.write_text(json.dumps(value, separators=(",", ":")), encoding="utf-8")


def _mime_for(path: Path) -> str:
    return {
        ".json": "application/json",
        ".jsonld": "application/ld+json",
        ".csv": "text/csv",
        ".tsv": "text/tab-separated-values",
        ".graphml": "application/graphml+xml",
        ".cypher": "text/plain",
        ".ttl": "text/turtle",
        ".txt": "text/plain",
    }.get(path.suffix.lower(), "application/octet-stream")


def build_ro_crate_metadata(output: Path, manifest: dict) -> dict:
    """Build a FAIR RO-Crate 1.1 JSON-LD descriptor cataloging every exported HALO snapshot file with SHA-256 digests."""
    version = (ROOT / "VERSION").read_text(encoding="utf-8").strip()
    tracked_files = [
        "halo.json",
        "halo.csv",
        "halo.jsonld",
        "halo.graphml",
        "halo.cypher",
        "halo.ttl",
        "cross-source.json",
        "dna-loci.json",
        "sources.json",
        "context.jsonld",
        "vocabulary.jsonld",
        *(f"{table}.tsv" for table in CROSS_SOURCE_TABLES),
    ]
    file_entities = []
    has_part = []
    for rel_name in tracked_files:
        fpath = output / rel_name
        if not fpath.is_file():
            continue
        raw = fpath.read_bytes()
        has_part.append({"@id": rel_name})
        file_entities.append({
            "@id": rel_name,
            "@type": "File",
            "name": rel_name,
            "encodingFormat": _mime_for(fpath),
            "contentSize": str(len(raw)),
            "sha256": hashlib.sha256(raw).hexdigest(),
        })

    source_entities = []
    is_based_on = []
    for key, meta in manifest.items():
        sid = f"#source-{key}"
        is_based_on.append({"@id": sid})
        entry = {
            "@id": sid,
            "@type": "Dataset",
            "name": meta.get("title", key),
            "version": str(meta.get("build", "")),
            "url": meta.get("url", ""),
            "license": meta.get("license_url") or meta.get("license", ""),
            "citation": meta.get("citation", ""),
        }
        if meta.get("doi"):
            entry["identifier"] = f"https://doi.org/{meta['doi']}"
        if meta.get("sha256"):
            entry["sha256"] = meta["sha256"]
        source_entities.append(entry)

    return {
        "@context": "https://w3id.org/ro/crate/1.1/context",
        "@graph": [
            {
                "@type": "CreativeWork",
                "@id": "ro-crate-metadata.json",
                "conformsTo": {"@id": "https://w3id.org/ro/crate/1.1"},
                "about": {"@id": "./"},
            },
            {
                "@id": "./",
                "@type": "Dataset",
                "name": "HALO: Hallmarks of Aging Linked Ontology (Static Research Snapshot)",
                "description": (
                    "SHA-256-verified human aging knowledge graph, causal signaling network, "
                    "SenMayo in-vivo SASP benchmark, Open Targets clinical/disease proxy tables "
                    "and linked-data exports built from pinned open-license releases."
                ),
                "version": version,
                "license": "https://opensource.org/licenses/MIT",
                "url": "https://bioassembly.github.io/halo/",
                "hasPart": has_part,
                "isBasedOn": is_based_on,
            },
            *file_entities,
            *source_entities,
        ],
    }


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
    (output / "ro-crate-metadata.json").write_text(
        json.dumps(build_ro_crate_metadata(output, manifest), indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    write_snapshot(parser.parse_args().output)
