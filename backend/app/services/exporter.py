"""Export the same evidence-bearing graph in all supported formats."""
import csv
import io
import json
from pathlib import Path
from urllib.parse import quote
from xml.etree import ElementTree as ET

from backend.app.core.config import RUO
from backend.app.services.seed_loader import source_manifest

CONTEXT = Path(__file__).resolve().parents[3] / "ontology/context.jsonld"
NS = "https://halo.example.org/"


def to_json(payload: dict) -> str:
    return json.dumps(payload, indent=2)


def relations_to_csv(relations):
    buf = io.StringIO()
    fields = ["id", "from", "to", "type", "confidence", "curator_status", "extraction_method", "symmetric",
              "evidence_index", "pmids", "evidence"]
    writer = csv.DictWriter(buf, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    for r in relations:
        for index, evidence in enumerate(r["evidence"], 1):
            writer.writerow({**r, "evidence_index": index, "pmids": evidence.get("pmid"),
                             "evidence": json.dumps([evidence], ensure_ascii=False)})
    return buf.getvalue()


def iri(key):
    return NS + "id/" + quote(key, safe="")


def to_jsonld(entities, relations):
    nodes = [{"@id": iri(e["id"]), "@type": e["type"], **e} for e in entities]
    edges = [{"@id": iri("rel:" + r["id"]), "@type": "Association", **r,
              "from": iri(r["from"]), "to": iri(r["to"]), "rel": r["type"]} for r in relations]
    return {"@context": json.loads(CONTEXT.read_text())["@context"], "@graph": nodes + edges}


def to_graphml(entities, relations):
    root = ET.Element("graphml", xmlns="http://graphml.graphdrawing.org/xmlns")
    for key, target in (("label", "node"), ("type", "all"), ("metadata", "all")):
        ET.SubElement(root, "key", {"id": key, "for": target, "attr.name": key, "attr.type": "string"})
    graph = ET.SubElement(root, "graph", edgedefault="directed")
    for e in entities:
        node = ET.SubElement(graph, "node", id=e["id"])
        ET.SubElement(node, "data", key="label").text = e["label"]
        ET.SubElement(node, "data", key="type").text = e["type"]
        ET.SubElement(node, "data", key="metadata").text = json.dumps(e, ensure_ascii=False)
    for r in relations:
        direction = {"directed": "false"} if r.get("symmetric") else {}
        edge = ET.SubElement(graph, "edge", id=r["id"], source=r["from"], target=r["to"], **direction)
        ET.SubElement(edge, "data", key="type").text = r["type"]
        ET.SubElement(edge, "data", key="metadata").text = json.dumps(r, ensure_ascii=False)
    return ET.tostring(root, encoding="unicode", xml_declaration=True)


def cypher_statements(entities, relations):
    def ident(value):
        return "`" + value.replace("`", "``") + "`"

    def metadata(item):
        return json.dumps(json.dumps(item, ensure_ascii=False), ensure_ascii=False)

    for e in entities:
        yield (f'MERGE (n:HaloEntity {{id:{json.dumps(e["id"])}}}) '
               f'SET n:{ident(e["type"])}, n.label={json.dumps(e["label"])}, n.metadata={metadata(e)}')
    for r in relations:
        yield (f'MATCH (a:HaloEntity {{id:{json.dumps(r["from"])}}}), (b:HaloEntity {{id:{json.dumps(r["to"])}}}) '
               f'MERGE (a)-[r:{ident(r["type"])} {{id:{json.dumps(r["id"])}}}]->(b) SET r.metadata={metadata(r)}')


def to_cypher(entities, relations):
    return "\n".join(stmt + ";" for stmt in cypher_statements(entities, relations))


def to_turtle(entities, relations):
    lines = [f"@prefix halo: <{NS}schema/> .",
             "@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .",
             "@prefix rdf: <http://www.w3.org/1999/02/22-rdf-syntax-ns#> ."]
    for e in entities:
        literal = json.dumps(e["label"], ensure_ascii=False)
        meta = json.dumps(json.dumps(e, ensure_ascii=False), ensure_ascii=False)
        lines.append(f'<{iri(e["id"])}> a halo:{e["type"]} ; rdfs:label {literal} ; halo:metadata {meta}^^rdf:JSON .')
    for r in relations:
        source, target = iri(r["from"]), iri(r["to"])
        meta = json.dumps(json.dumps(r, ensure_ascii=False), ensure_ascii=False)
        lines.append(f'<{iri("rel:" + r["id"])}> a rdf:Statement ; rdf:subject <{source}> ; '
                     f'rdf:predicate halo:{r["type"]} ; rdf:object <{target}> ; halo:metadata {meta}^^rdf:JSON .')
    return "\n".join(lines)


EXPORT_FORMATS = ("json", "csv", "jsonld", "graphml", "cypher", "turtle")


def export_graph(entities, relations, fmt):
    nodes = list(entities.values())
    if fmt == "json":
        return {"format": "json", "sources": source_manifest(), "entities": nodes,
                "relations": relations, "disclaimer": RUO}
    if fmt == "jsonld":
        return to_jsonld(nodes, relations)
    exporters = {"csv": lambda: relations_to_csv(relations),
                 "graphml": lambda: to_graphml(nodes, relations),
                 "cypher": lambda: to_cypher(nodes, relations),
                 "turtle": lambda: to_turtle(nodes, relations)}
    return {"format": fmt, "content": exporters[fmt]()}
