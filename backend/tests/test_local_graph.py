"""Research-facing regressions: exact coverage, source fidelity, durable review, complete exports."""
import csv
import hashlib
import io
import json
import os
import sqlite3
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import parse_qs, urlsplit
from xml.etree import ElementTree as ET

from fastapi.testclient import TestClient
from rdflib import Graph, Literal, RDF, URIRef

from backend.app.core import persistence
from backend.app.core.store import DB, Store
from backend.app.main import app
from backend.app.services.adapters import genage
from backend.app.services.adapters.base import stage_candidates
from backend.app.services.exporter import to_jsonld, to_turtle, vocabulary
from backend.app.services.pages_snapshot import write_snapshot
from backend.app.services.seed_loader import ROOT, SOURCES, source_manifest

client = TestClient(app)


def curator():
    token = client.post("/api/v1/auth/login", json={"email": "curator@halo.local",
                                                    "password": "curator-pass"}).json()["access_token"]
    return {"Authorization": f"Bearer {token}"}


def test_releases_match_every_source_row_and_gene():
    graph = client.post("/api/v1/export", json={"format": "json"}).json()
    genes = {e["id"]: e for e in graph["entities"] if e["type"] == "Gene"}
    assert len(genes) == len({g["ids"]["entrez"] for g in genes.values()}) == 1060
    assert graph["sources"] == client.get("/api/v1/sources").json() == source_manifest()
    with (SOURCES / "genage_human.csv").open(newline="") as f:
        expected = {(r["entrez gene id"], r["GenAge ID"], r["why"]) for r in csv.DictReader(f)}
    listed = [r for r in graph["relations"] if r["type"] == "LISTED_IN"]
    assert len(listed) == len(expected) == 307
    assert all(parse_qs(urlsplit(r["evidence"][0]["url"]).query) == {"hgnc": [genes[r["from"]]["label"]]} for r in listed)
    assert {(genes[r["from"]]["ids"]["entrez"], genes[r["from"]]["ids"]["genage"],
             r["evidence"][0]["inclusion_basis"]) for r in listed} == expected
    with (SOURCES / "cellage3.tsv").open(newline="") as f:
        expected = {(r["Entrez ID"], r["Gene symbol"], r["Reference"], r["Senescence Effect"],
                     r["Type of senescence"], r["Cancer Cell"]) for r in csv.DictReader(f, delimiter="\t")}
    observed = set()
    for r in graph["relations"]:
        assert r["curator_status"] == "source_curated" and r["confidence"] is None
        if r["extraction_method"] == "cellage_release":
            e = r["evidence"][0]
            assert r["to"] == "hallmark:cellular_senescence" and r["type"] == "ASSOCIATED_WITH"
            observed.add((genes[r["from"]]["ids"]["entrez"], e["source_symbol"], e["pmid"],
                          e["reported_effect"], e["senescence_type"], e["cancer_cell"]))
    assert observed == expected and len(expected) == 949
    assert len(graph["relations"]) == 8188
    detail = client.get("/api/v1/entities/gene:foxo3").json()
    assert {"FOXO3", "GenAge human genes", "Cellular senescence"}.issubset(detail["labels"].values())
    assert client.get("/api/v1/entities", params={"q": "CCN2", "type": "Gene"}).json()["data"][0]["ids"]["entrez"] == "1490"


def test_query_matches_the_record_and_model():
    def search(text):
        return client.post("/api/v1/search", json={"query": text}).json()
    for q in ("MTOR", "What is known about MTOR?", "2475", "FRAP1"):
        result = search(q)
        assert all("gene:mtor" in (r["from"], r["to"]) for r in result["rows"])
        assert result["total"] > 2
        assert {r["extraction_method"] for r in result["rows"]} >= {"genage_release", "cellage_release", "biogrid_release"}
    for q in ("MTOR + RICTOR", "RICTOR + FRAP1"):
        result = search(q)
        assert result["total"] == 1
        assert result["rows"][0]["id"] == "biogrid-2475-253260"
        assert any(e["pmid"] == "15467718" for e in result["rows"][0]["evidence"])
    assert search("MTOR + no-such-gene")["total"] == 0
    result = search("genes that inhibit cellular senescence")
    assert result["total"] == 510
    assert all(r["evidence"][0]["reported_effect"] == "Inhibits" for r in result["rows"])
    assert search("compounds that inhibit cellular senescence")["total"] == 0
    assert search("genes that inhibit cellular senescence in mice")["total"] == 0
    assert search("genes that inhibit cellular senescence in zebrafish")["mode"] == "unsupported"
    assert search("genes that do not inhibit cellular senescence")["mode"] == "unsupported"
    assert search("Does MTOR extend human lifespan?")["rows"] == []
    assert search("totally-unknown-term")["answer_card"]["bullets"] == []
    assert client.post("/api/v1/search", json={"query": "   "}).status_code == 422
    assert client.get("/api/v1/entities", params={"page": -1}).status_code == 422


def test_pages_snapshot_uses_bundled_data_in_isolation(tmp_path, monkeypatch):
    local_db = tmp_path / "local.db"
    local_db.write_bytes(b"private local database fixture")
    monkeypatch.setattr(persistence, "DB_PATH", local_db)
    output = tmp_path / "published"
    write_snapshot(output)

    graph = json.loads((output / "halo.json").read_text())
    assert local_db.read_bytes() == b"private local database fixture"
    assert {file.suffix for file in output.glob("halo.*")} == {".json", ".csv", ".jsonld", ".graphml", ".cypher", ".ttl"}
    assert all(r["curator_status"] == "source_curated" and r["tenant_id"] is None for r in graph["relations"])
    mtor = next(e for e in graph["entities"] if e["id"] == "gene:mtor")
    assert "FRAP1" in mtor["aliases"]
    overview = json.loads((output / "map.json").read_text())
    assert sum(r["records"] for r in overview["relations"]) == 33438
    matches = json.loads((output / "study-pairs.json").read_text())
    assert len(matches) == 49
    assert sum(len(row["cellage_genes"]) == 2 for row in matches) == 3
    pair = next(r for r in graph["relations"] if r["id"] == "biogrid-2475-253260")
    for suffix in ("mtor", "rictor"):
        detail = json.loads((output / "entities" / f"gene--{suffix}.json").read_text())
        assert pair in detail["relations"]
    assert (output / "biogrid-license.txt").read_bytes() == (SOURCES / "biogrid-license.txt").read_bytes()


def test_gene_pair_study_index_matches_both_released_tables():
    cells = defaultdict(set)
    with (SOURCES / "cellage3.tsv").open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            cells[row["Reference"]].add(row["Entrez ID"])
    genes = {g["ids"]["entrez"]: g["label"] for g in client.get("/api/v1/export/map").json()["entities"] if g["type"] == "Gene"}
    expected = Counter()
    with (SOURCES / "biogrid_4.4.244.tsv").open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            pmid = row["publication"].removeprefix("PUBMED:")
            ids = {row["entrez_a"], row["entrez_b"]}
            matched = ids & cells.get(pmid, set())
            if matched:
                expected[tuple(sorted(genes[i] for i in ids)), pmid, tuple(sorted(genes[i] for i in matched))] += 1
    rows = client.get("/api/v1/export/study-pairs").json()
    actual = {(tuple(r["genes"]), r["pmid"], tuple(r["cellage_genes"])): r["assays"] for r in rows}
    assert len(rows) == len(actual) == 49
    assert actual == expected
    assert len({r["pmid"] for r in rows}) == 25

    citations = json.loads((ROOT / "frontend/src/data/cellage-papers.json").read_text())
    assert citations.keys() == cells.keys()
    assert all(paper["title"] and paper["journal"] and paper["date"] for paper in citations.values())


def test_pathway_assignments_and_positions_join_to_the_imported_genes():
    atlas = ROOT / "frontend/src/data"
    data = json.loads((atlas / "reactome-pathways.json").read_text())
    assert (data["release"], data["organism"], data["identifier"]) == (98, "Homo sapiens", "NCBI Gene")
    paths = {path["id"]: path for path in data["pathways"]}
    assert len(paths) == len(data["pathways"]) == 178
    roots = set(data["topics"])
    assert len(roots) == 14 and roots <= paths.keys()
    assert all(path["topics"] and set(path["topics"]) <= roots and path["genes"] for path in paths.values())
    assert all(set(codes) <= {"TAS", "IEA"} and codes for path in paths.values() for codes in path["genes"].values())
    annotated = set().union(*(path["genes"] for path in paths.values()))
    assert len(annotated) == 328
    assert sum(len(path["genes"]) for path in paths.values()) == 2064
    assert paths["R-HSA-171319"]["genes"]["7015"] == ["TAS"]  # TERT, Telomere Extension By Telomerase
    assert len(paths["R-HSA-73894"]["genes"]) == 83  # DNA Repair
    excerpts = json.loads((atlas / "pathways.json").read_text())["pathways"]
    assert all(excerpt["reactome"] in paths for excerpt in excerpts)
    entities, relations = DB.graph()
    genes = {eid: entity["ids"]["entrez"] for eid, entity in entities.items()
             if entity["type"] == "Gene" and "entrez" in entity["ids"]}
    assert annotated <= set(genes.values())
    paired = {genes[r[end]] for r in relations if r["extraction_method"] == "biogrid_release" for end in ("from", "to")}
    positions = json.loads((atlas / "gene-positions.json").read_text())
    assert len(paired) == 885 and positions.keys() == paired
    assert len({tuple(point[:2]) for point in positions.values()}) == len(paired)
    assert all(0 < x < 1000 and 0 < y < 540 and group >= 0 for x, y, group in positions.values())


def test_source_diagrams_and_reactions_resolve_to_release_files():
    data = ROOT / "frontend/src/data"
    assets = ROOT / "frontend/public/reactome/98"
    index = json.loads((data / "reactome-figures.json").read_text())
    reactions = json.loads((data / "reactome-reactions.json").read_text())
    pathways = {row["id"] for row in json.loads((data / "reactome-pathways.json").read_text())["pathways"]}
    assert set(index["pathways"]) == pathways
    figures = index["figures"]
    assert len(figures) == 57
    assert set(figures) == set(reactions) == {pid for ids in index["pathways"].values() for pid in ids}
    assert all(ids for ids in index["pathways"].values())
    assert sum(pid in ids for pid, ids in index["pathways"].items()) == 56
    assert index["pathways"]["R-HSA-171319"] == ["R-HSA-157579"]
    assert index["pathways"]["R-HSA-74751"] == ["R-HSA-74752"]
    assert all(set(ids) <= pathways for ids in index["children"].values())
    assert sum(row["steps"] for row in figures.values()) == 1248
    for pid, info in figures.items():
        assert info["steps"] == len(reactions[pid])
        assert info["width"] > 0 and info["height"] > 0
        for ext in ("svg", "sbgn"):
            raw = (assets / f"{pid}.{ext}").read_bytes()
            assert hashlib.sha256(raw).hexdigest() == info[ext + "Sha256"]
        diagram = ET.fromstring(raw).find("{*}map")
        records = [glyph for glyph in diagram.findall("{*}glyph") if glyph.get("id").startswith("reactionVertex_")]
        assert {r["glyph"]: r["name"] for r in reactions[pid]} == {
            g.attrib["id"]: g.find("{*}label").get("text") for g in records}
    assembly = next(row for row in reactions["R-HSA-157579"] if row["glyph"] == "reactionVertex_164616_26")
    assert assembly["reactome"] == "R-HSA-164616"
    assert sum("reactome" in row for rows in reactions.values() for row in rows) == 1217
    assert "TERT" in assembly["inputs"]
    assert set(assembly["stimulators"]) == {"RUVBL1", "RUVBL2"}
    assert assembly["outputs"] == ["Telomerase RNP"]


def test_product_links_use_the_same_participant_glyph_in_the_original_diagram():
    data = json.loads((ROOT / "frontend/src/data/reactome-reactions.json").read_text())
    total = 0
    for pid, rows in data.items():
        diagram = ET.parse(ROOT / f"frontend/public/reactome/98/{pid}.sbgn").find("{*}map")
        glyphs = {g.attrib["id"]: g for g in diagram.findall("{*}glyph")}
        ports = {p.attrib["id"]: gid for gid, g in glyphs.items() for p in g.findall("{*}port")}
        produced, consumed = defaultdict(set), defaultdict(set)
        for arc in diagram.findall("{*}arc"):
            a, b = (ports.get(arc.attrib[k], arc.attrib[k]) for k in ("source", "target"))
            if arc.get("class") == "production":
                produced[b].add(a)
            if arc.get("class") == "consumption":
                consumed[a].add(b)
        expected = {(a, g, b) for g in produced for a in produced[g] for b in consumed[g] if a != b}
        by_id = {row["glyph"]: row for row in rows}
        actual = []
        for row in rows:
            for link in row.get("productUses", []):
                gid, name, target = link["participantGlyph"], link["participant"], link["reactionGlyph"]
                assert name == glyphs[gid].find("{*}label").attrib["text"]
                assert name in row["outputs"] and name in by_id[target]["inputs"]
                actual.append((row["glyph"], gid, target))
        assert len(actual) == len(set(actual)) and set(actual) == expected
        total += len(actual)
    assert total == 1062


def test_all_reaction_targets_land_on_their_original_svg_symbols():
    directory = ROOT / "frontend/public/reactome/98"
    data = ROOT / "frontend/src/data"
    figures = json.loads((data / "reactome-figures.json").read_text())["figures"]
    rows = json.loads((data / "reactome-reactions.json").read_text())
    matched = 0
    for pid, reactions in rows.items():
        if not reactions:
            continue
        svg = ET.parse(directory / f"{pid}.svg").getroot()
        assert figures[pid]["viewBox"] == svg.attrib["viewBox"]
        assert all("transform" not in group.attrib for group in svg.iterfind(".//{*}g"))
        squares = {(float(r.get("x")) + 6, float(r.get("y")) + 6) for r in svg.iterfind(".//{*}rect")
                   if float(r.get("width")) == float(r.get("height")) == 12}
        circles = {(float(c.get("cx")), float(c.get("cy")), float(c.get("r"))) for c in svg.iterfind(".//{*}circle")}
        for row in reactions:
            x, y = row["center"]
            if row["type"] == "association":
                assert (x, y, 5) in circles
            elif row["type"] == "dissociation":
                assert (x, y, 3) in circles
            else:
                assert (x, y) in squares
            matched += 1
    assert matched == 1248


def test_reactome_event_assignments_join_by_ncbi_id_and_verified_event():
    data = ROOT / "frontend/src/data"
    source = json.loads((data / "reactome-gene-events.json").read_text())
    catalog, events = source["geneIndex"], source["events"]
    assert source["release"] == 98 and source["source"].endswith("/98/NCBI2ReactomeReactions.txt")
    assert {gene: row["symbol"] for gene, row in catalog.items()} == {
        entity["ids"]["entrez"]: entity["label"] for entity in DB.entities.values() if entity["type"] == "Gene"}
    public_genes = client.get("/api/v1/export/map").json()["entities"]
    assert {gene: set(row["aliases"]) for gene, row in catalog.items() if row.get("aliases")} == {
        entity["ids"]["entrez"]: set(entity["aliases"]) for entity in public_genes if entity["type"] == "Gene" and entity.get("aliases")}
    diagrams = json.loads((data / "reactome-reactions.json").read_text())
    assert events.keys() <= {r["reactome"] for rows in diagrams.values() for r in rows if "reactome" in r}
    counts = Counter(gene for assigned in events.values() for gene in assigned)
    assert all(row["count"] == counts[gene] for gene, row in catalog.items())
    assert (len(counts), len(events), counts.total()) == (332, 903, 3031)
    assert counts.keys() <= catalog.keys()
    assert all(codes and set(codes) <= {"TAS", "IEA"} for assigned in events.values() for codes in assigned.values())
    assert events["R-HSA-164616"]["7015"] == ["TAS"] and counts["7015"] == 7
    assert events["R-HSA-164616"]["10856"] == ["TAS"]
    assert events["R-HSA-3321975"]["10856"] == ["IEA"]


def test_curated_pathways_share_molecule_ids_and_resolve_gene_links():
    pathways = json.loads((ROOT / "frontend/src/data/pathways.json").read_text())["pathways"]
    assert len({path["id"] for path in pathways}) == len(pathways)
    genes = {eid for eid, entity in DB.entities.items() if entity["type"] == "Gene"}
    molecules = {}
    edge_ids = set()
    for path in pathways:
        nodes = {node["id"] for node in path["nodes"]}
        assert len(nodes) == len(path["nodes"]), path["id"]
        for node in path["nodes"]:
            identity = (node["label"], node["kind"], node["gene"])
            assert molecules.setdefault(node["id"], identity) == identity, node["id"]
            assert node["gene"] is None or node["gene"] in genes, node["id"]
        for edge in path["edges"]:
            assert {edge["from"], edge["to"]} <= nodes, edge["id"]
            assert edge["id"] not in edge_ids, edge["id"]
            edge_ids.add(edge["id"])


def test_biogrid_slice_preserves_pair_identity_and_evidence():
    graph = client.post("/api/v1/export", json={"format": "json"}).json()
    ids = {e["id"]: e["ids"].get("entrez") for e in graph["entities"]}
    with (SOURCES / "biogrid_4.4.244.tsv").open(newline="") as f:
        expected = {r["id"]: (set((r["entrez_a"], r["entrez_b"])), r["publication"], r["method"], r["throughput"])
                    for r in csv.DictReader(f, delimiter="\t")}
    pairs = [r for r in graph["relations"] if r["extraction_method"] == "biogrid_release"]
    assert len(pairs) == len({frozenset((r["from"], r["to"])) for r in pairs}) == 6932
    assert len(expected) == sum(len(r["evidence"]) for r in pairs) == 32182
    for pair in pairs:
        assert pair["type"] == "INTERACTS_WITH" and pair["symmetric"] is True
        assert pair["curator_status"] == "source_curated" and pair["confidence"] is None
        for e in pair["evidence"]:
            assert expected.pop(e["source_id"]) == ({ids[pair["from"]], ids[pair["to"]]},
                                                     "PUBMED:" + e["pmid"], e["experimental_method"], e["throughput"])
    assert not expected


def test_search_paginates_rows_and_their_summaries():
    query = {"query": "genes that inhibit cellular senescence"}
    legacy = client.post("/api/v1/search", json=query).json()
    first = client.post("/api/v1/search", json={**query, "limit": 10}).json()
    second = client.post("/api/v1/search", json={**query, "offset": 10, "limit": 10}).json()
    end = client.post("/api/v1/search", json={**query, "offset": 507, "limit": 10}).json()
    assert len(legacy["answer_card"]["bullets"]) == 5
    assert first["rows"] + second["rows"] == legacy["rows"][:20]
    assert [len(p["rows"]) for p in (first, second, end)] == [10, 10, 3]
    for offset, page in zip((0, 10, 507), (first, second, end)):
        assert page["total"] == 510 and page["offset"] == offset
        assert [r["id"] for r in page["rows"]] == page["answer_card"]["cited_edges"]
    assert client.post("/api/v1/search", json={**query, "offset": -1}).status_code == 422
    assert client.post("/api/v1/search", json={**query, "limit": 51}).status_code == 422


def test_review_survives_reseed_and_controls_all_public_reads():
    auth = curator()
    draft = client.get("/api/v1/admin/review", headers=auth).json()["pending"]
    assert len(draft) == 20 and {r["curator_status"] for r in draft} == {"pending"}
    row = next(r for r in draft if r["to"] == "organism:mus_musculus")
    rid = row["id"]
    def visible():
        listing = client.get("/api/v1/relations", params={"type": row["type"]}).json()["data"]
        export = client.post("/api/v1/export", json={}).json()["relations"]
        overview = client.get("/api/v1/export/map").json()["relations"]
        search = client.post("/api/v1/search", json={"query": "Sirolimus"}).json()["rows"]
        detail = client.get("/api/v1/entities/compound:sirolimus").json().get("relations", [])
        return [rid in {r["id"] for r in rows} for rows in (listing, export, overview, search, detail)]
    assert visible() == [False] * 5
    for decision, expected in (("approved", True), ("rejected", False)):
        assert client.post(f"/api/v1/admin/review/{rid}", headers=auth, json={"decision": decision}).status_code == 200
        fresh = Store()
        fresh.seed()
        assert visible() == [expected] * 5
        assert next(r for r in fresh.relations if r["id"] == rid)["curator_status"] == decision
    assert not any(r["id"] == rid for r in client.get("/api/v1/admin/review", headers=auth).json()["pending"])
    assert client.post(f"/api/v1/admin/review/{rid}", headers=auth, json={"decision": "typo"}).status_code == 422


def test_adapter_retry_created_once_and_hidden_until_review():
    rows = genage.rows_to_candidates([{"symbol": "FixtureGene", "url": "https://example.org/records/1"}])
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(lambda _: stage_candidates(rows, "fixture"), range(2)))
    assert sorted(r["staged"] for r in results) == [0, 1]
    assert sorted(r["duplicates"] for r in results) == [0, 1]
    assert client.get("/api/v1/entities/gene:fixturegene").status_code == 404
    rid = next(r["id"] for r in DB.relations if r["from"] == "gene:fixturegene")
    assert client.post(f"/api/v1/admin/review/{rid}", headers=curator(), json={"decision":"approved"}).is_success
    assert stage_candidates(rows, "fixture")["duplicates"] == 1
    DB.seed()
    assert client.get("/api/v1/entities/gene:fixturegene").json()["relations"][0]["id"] == rid


def test_legacy_accounts_and_keys_survive_initialization(monkeypatch, tmp_path):
    path = tmp_path / "legacy.db"
    monkeypatch.setattr(persistence, "DB_PATH", path)
    with sqlite3.connect(path) as conn:
        conn.execute("CREATE TABLE users(email TEXT PRIMARY KEY, pw TEXT, role TEXT)")
        conn.execute("INSERT INTO users VALUES ('curator@halo.local','original-hash','curator')")
        conn.execute("CREATE TABLE api_keys(hash TEXT PRIMARY KEY, prefix TEXT, role TEXT)")
        conn.execute("INSERT INTO api_keys VALUES ('old-hash','example','viewer')")
    DB.seed()
    users, keys = persistence.load_state()
    assert users["curator@halo.local"]["pw"] == "original-hash" and keys["old-hash"]["role"] == "viewer"
    assert next(r for r in DB.relations if r["extraction_method"] == "manual_seed")["curator_status"] == "pending"


def test_exports_keep_assertion_identity_and_evidence():
    graph = client.post("/api/v1/export", json={}).json()
    rid = next(r["id"] for r in graph["relations"] if r["evidence"][0].get("pmid") == "15741276")
    def export(fmt):
        return client.post("/api/v1/export", json={"format": fmt}).json()
    csv_rows = list(csv.DictReader(io.StringIO(export("csv")["content"])))
    assert len(csv_rows) == 33438
    assert len({(r["id"], r["evidence_index"]) for r in csv_rows}) == 33438
    assert json.loads(next(r["evidence"] for r in csv_rows if r["id"] == rid))[0]["pmid"] == "15741276"
    ld = export("jsonld")["@graph"]
    record = next(r for r in ld if r.get("id") == rid)
    gene_url = "https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3"
    assert record["evidence"][0]["pmid"] == "15741276"
    assert record["from"] == gene_url
    assert record["@id"] == f"{gene_url}#record-{rid}"
    assert next(e["@id"] for e in ld if e["id"] == "gene:foxo3") == gene_url
    ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
    edges = ET.fromstring(export("graphml")["content"]).findall(".//g:edge", ns)
    assert len(edges) == 8188
    assert sum(e.get("directed") == "false" for e in edges) == 6932
    row = next(e for e in edges if e.attrib["id"] == rid)
    assert json.loads(row.find("g:data[@key='metadata']", ns).text)["evidence"][0]["pmid"] == "15741276"
    for fmt in ("turtle", "cypher"):
        line = next(line for line in export(fmt)["content"].splitlines() if rid in line)
        assert "15741276" in line and "gene" in line
        if fmt == "turtle":
            assert f'<{record["@id"]}>' in line and f'<{gene_url}>' in line


def test_rdf_readers_resolve_entities_predicates_and_source_order():
    a, b = "gene:a+b", "gene:b"
    nodes = [{"id": a, "type": "Gene", "label": "A+B"}, {"id": b, "type": "Gene", "label": "B"}]
    relations = [{"id": "pair-1", "type": "INHIBITS", "from": a, "to": b,
                  "evidence": [{"pmid": "123", "source_participants": ["B", "A+B"]}]}]
    data = to_jsonld(nodes, relations)
    context = data["@context"]
    source = URIRef("https://bioassembly.github.io/halo/entity/?id=gene%3Aa%2Bb")
    target = URIRef("https://bioassembly.github.io/halo/entity/?id=gene%3Ab")
    record = URIRef(str(source) + "#record-pair-1")
    linked = Graph().parse(data=json.dumps(data), format="json-ld")
    turtle = Graph().parse(data=to_turtle(nodes, relations), format="turtle")
    for graph in (linked, turtle):
        assert (source, RDF.type, URIRef(context["Gene"])) in graph
        assert (record, RDF.subject, source) in graph and (record, RDF.object, target) in graph
        assert (record, RDF.predicate, URIRef(context["INHIBITS"])) in graph
    participants = next(linked.objects(None, URIRef(context["@vocab"] + "source_participants")))
    assert list(linked.items(participants)) == [Literal("B"), Literal("A+B")]
    terms = Graph().parse(data=json.dumps(vocabulary(nodes, relations)), format="json-ld")
    assert (URIRef(context["@vocab"] + "INTERACTS_WITH"), RDF.type, RDF.Property) in terms


def test_dangling_proposals_and_repeated_citations_are_rejected():
    proposal = {"from_id": "gene:mtor", "to_id": "missing:term", "type": "ASSOCIATED_WITH",
                "confidence": 0.4, "evidence": [{"source": "study", "pmid": "123"}]}
    assert client.post("/api/v1/relations", json=proposal).status_code == 422
    proposal.update(to_id="gene:tert", confidence=0.95)
    proposal["evidence"] *= 2
    assert client.post("/api/v1/relations", json=proposal).status_code == 422
    proposal.update(confidence=0.4, evidence=[{"source": "example", "url": "unresolvable-text"}])
    assert client.post("/api/v1/relations", json=proposal).status_code == 422

def test_seed_validator_can_run_by_path_without_touching_local_state(tmp_path):
    db = tmp_path / "unused.db"
    proc = subprocess.run([sys.executable, str(ROOT / "backend/app/services/seed_loader.py")],
                          cwd=tmp_path, env={**os.environ, "HALO_DB_PATH": str(db)},
                          text=True, capture_output=True, check=True)
    assert "8188 source records and 20 pending proposals" in proc.stdout
    assert not db.exists()
