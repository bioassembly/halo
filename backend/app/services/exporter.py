"""Exporters: JSON/CSV/JSON-LD/GraphML/Cypher/RDF-Turtle (Phase 5)."""
from __future__ import annotations

import csv
import io
import json


def to_json(payload: dict) -> str:
    return json.dumps(payload, indent=2)

def relations_to_csv(relations: list[dict]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=["id", "from", "to", "type", "confidence",
                                        "curator_status", "pmids"])
    w.writeheader()
    for r in relations:
        w.writerow({"id": r["id"], "from": r["from"], "to": r["to"], "type": r["type"],
                    "confidence": r["confidence"], "curator_status": r["curator_status"],
                    "pmids": ";".join(e.get("pmid", "") for e in r["evidence"] if e.get("pmid"))})
    return buf.getvalue()

def to_jsonld(entities: list[dict], relations: list[dict]) -> dict:
    from pathlib import Path
    ctx_path = Path("ontology/context.jsonld")
    ctx: dict = {}
    if ctx_path.exists():
        with ctx_path.open() as fh:
            ctx = json.load(fh)["@context"]
    return {"@context": ctx, "@graph": [
        {"@id": e["id"], "@type": e["type"], "label": e["label"], **e.get("ids", {})}
        for e in entities] + [
        {"@id": f"rel:{r['id']}", "@type": "Association", "from": r["from"],
         "to": r["to"], "rel": r["type"], "confidence": r["confidence"]} for r in relations]}

def to_graphml(entities: list[dict], relations: list[dict]) -> str:
    nodes = "\n".join(f'<node id="{e["id"]}"><data key="label">{e["label"]}</data></node>'
                      for e in entities)
    edges = "\n".join(f'<edge source="{r["from"]}" target="{r["to"]}" label="{r["type"]}"/>' for r in relations)
    return f'<?xml version="1.0"?><graphml><graph edgedefault="directed">{nodes}{edges}</graph></graphml>'

def to_cypher(entities: list[dict], relations: list[dict]) -> str:
    lines = [f'MERGE (:{e["type"]} {{id:"{e["id"]}", label:"{e["label"]}"}})' for e in entities]
    lines += [f'MATCH (a {{id:"{r["from"]}"}}),(b {{id:"{r["to"]}"}}) MERGE (a)-[:{r["type"]}]->(b)'
              for r in relations]
    return ";\n".join(lines) + ";"

def to_turtle(entities: list[dict], relations: list[dict]) -> str:
    lines = ["@prefix halo: <https://halo.example.org/id/> .",
             "@prefix ro: <http://purl.obolibrary.org/obo/RO_> ."]
    lines += [f'halo:{e["id"].replace(":", "_")} a halo:{e["type"]} ; rdfs:label "{e["label"]}" .'
              for e in entities]
    return "\n".join(lines)
