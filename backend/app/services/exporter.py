"""Export the same evidence-bearing graph in all supported formats."""
import csv
import io
import json
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote
from xml.etree import ElementTree as ET

from backend.app.core.config import RUO
from backend.app.models.schemas import REL_TYPES
from backend.app.services.seed_loader import source_manifest

CONTEXT = Path(__file__).resolve().parents[3] / "ontology/context.jsonld"
DIRECT_ASSAY_METHODS = {
    "Co-crystal Structure", "Cross-Linking-MS (XL-MS)", "Far Western", "FRET",
    "PCA", "Protein-peptide", "Protein-RNA", "Reconstituted Complex", "Two-hybrid",
}


def _assay_summary(records):
    methods = Counter(row["experimental_method"] for row in records if row.get("experimental_method"))
    top_methods = [name for name, _ in sorted(methods.items(), key=lambda kv: (-kv[1], kv[0]))[:2]]
    if "Biochemical Activity" in methods:
        kind = "biochemical"
    elif methods.keys() & DIRECT_ASSAY_METHODS:
        kind = "direct"
    else:
        kind = "complex"
    return kind, top_methods


def map_snapshot(entities, relations):
    """Return endpoints, study counts and interaction summaries for the public gene network."""
    links = []
    for relation in relations:
        records = relation["evidence"]
        item = {
            **{key: relation[key] for key in ("id", "from", "to", "type", "extraction_method")},
            "records": len(records),
            "publications": len({row["pmid"] for row in records if row.get("pmid")}),
        }
        method = relation.get("extraction_method")
        if method == "biogrid_release":
            assay_kind, top_methods = _assay_summary(records)
            item["assay_kind"] = assay_kind
            if top_methods:
                item["methods"] = top_methods
        elif method == "cellage_release" and records:
            if records[0].get("reported_effect"):
                item["effect"] = records[0]["reported_effect"]
        elif method == "genage_release" and records:
            if records[0].get("inclusion_basis"):
                item["basis"] = records[0]["inclusion_basis"]
        links.append(item)
    return {"entities": list(entities.values()), "relations": links}


def study_pairs(entities, relations):
    """Match a physical pair to senescence observations by endpoint and PMID."""
    cell_papers = defaultdict(set)
    for relation in relations:
        if relation["extraction_method"] == "cellage_release":
            cell_papers[relation["from"]].update(row["pmid"] for row in relation["evidence"] if row.get("pmid"))

    matches = []
    for relation in relations:
        if relation["extraction_method"] != "biogrid_release":
            continue
        genes = sorted((relation["from"], relation["to"]), key=lambda gene: entities[gene]["label"])
        assays = Counter(row["pmid"] for row in relation["evidence"] if row.get("pmid"))
        for pmid in assays.keys() & (cell_papers[genes[0]] | cell_papers[genes[1]]):
            matches.append({
                "relation_id": relation["id"], "genes": [entities[g]["label"] for g in genes],
                "pmid": pmid, "assays": assays[pmid],
                "cellage_genes": [entities[g]["label"] for g in genes if pmid in cell_papers[g]],
            })
    return sorted(matches, key=lambda row: (-len(row["cellage_genes"]), row["genes"], row["pmid"]))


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


def rdf_context():
    return json.loads(CONTEXT.read_text(encoding="utf-8"))["@context"]


def entity_iri(eid, context):
    return context["HALO"]["@id"] + quote(eid, safe="")


def record_iri(relation, context):
    return entity_iri(relation["from"], context) + "#record-" + quote(relation["id"], safe="")


def term_iri(name, context):
    value = context.get(name)
    return value if isinstance(value, str) else context["@vocab"] + quote(name, safe="")


def to_jsonld(entities, relations):
    context = rdf_context()
    nodes = [{"@id": entity_iri(e["id"], context), "@type": e["type"], **e} for e in entities]
    edges = [{"@id": record_iri(r, context), "@type": "Association", **r,
              "from": entity_iri(r["from"], context), "to": entity_iri(r["to"], context), "rel": r["type"]} for r in relations]
    return {"@context": context, "@graph": nodes + edges}


def vocabulary(entities, relations):
    context = rdf_context()
    classes = {"Association", "Compound"}
    properties = REL_TYPES | {"metadata", "confidence"}
    for entity in entities:
        classes.add(entity["type"])
        properties.update(entity)
    for relation in relations:
        properties.update(relation)
        for row in relation["evidence"]:
            properties.update(row)
    descriptions = {
        "Association": "A HALO relationship record with identified participants and source records.",
        "INTERACTS_WITH": "A physical association between gene products in the published BioGRID dataset.",
        "LISTED_IN": "Membership in the named catalogue.",
        "ASSOCIATED_WITH": "A recorded association. The source record describes the study context and reported effect.",
        "source_participants": "Participant symbols in the order supplied by the source record.",
    }
    terms = []
    for kind, names in (("rdfs:Class", classes), ("rdf:Property", properties)):
        for name in sorted(names):
            mapping = context.get(name)
            if isinstance(mapping, dict) and "@id" in mapping:
                continue
            uri = term_iri(name, context)
            if uri.startswith(context["@vocab"]):
                term = {"@id": uri, "@type": kind, "label": name}
                if name in descriptions:
                    term["rdfs:comment"] = descriptions[name]
                terms.append(term)
    return {"@context": {"rdf": context["rdf"], "rdfs": "http://www.w3.org/2000/01/rdf-schema#",
                         "label": context["label"]}, "@graph": terms}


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
    context = rdf_context()
    lines = [f'@prefix halo: <{context["@vocab"]}> .',
             "@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .",
             "@prefix rdf: <http://www.w3.org/1999/02/22-rdf-syntax-ns#> ."]
    for e in entities:
        literal = json.dumps(e["label"], ensure_ascii=False)
        meta = json.dumps(json.dumps(e, ensure_ascii=False), ensure_ascii=False)
        lines.append(f'<{entity_iri(e["id"], context)}> a <{term_iri(e["type"], context)}> ; '
                     f'rdfs:label {literal} ; halo:metadata {meta}^^rdf:JSON .')
    for r in relations:
        source, target = entity_iri(r["from"], context), entity_iri(r["to"], context)
        meta = json.dumps(json.dumps(r, ensure_ascii=False), ensure_ascii=False)
        lines.append(f'<{record_iri(r, context)}> a rdf:Statement, halo:Association ; rdf:subject <{source}> ; '
                     f'rdf:predicate <{term_iri(r["type"], context)}> ; rdf:object <{target}> ; halo:metadata {meta}^^rdf:JSON .')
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
