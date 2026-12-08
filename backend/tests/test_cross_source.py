"""Verify cross-source scientific joins, TSV exports, /api/v1/compare and stdio MCP."""
import csv
import io
import json
import subprocess
import sys

from fastapi.testclient import TestClient

from backend.app.main import app
from backend.app.services.cross_source import CROSS_SOURCE_TABLES
from backend.app.services.pages_snapshot import write_snapshot
from backend.app.services.seed_loader import ROOT

client = TestClient(app)


def test_cross_source_index_counts_and_scientific_invariants():
    data = client.get("/api/v1/export/cross-source").json()
    assert len(data["processes"]) == 14
    assert len(data["gene_profiles"]) == 1060

    pairs = data["reaction_pairs"]
    assert len(pairs) == 460
    opposing = [row for row in pairs if row["category"] == "opposing"]
    concordant = [row for row in pairs if row["category"] == "concordant"]
    genage_gap = [row for row in pairs if row["category"] == "genage_gap"]
    assert len(opposing) == 116
    assert len(concordant) == 157
    assert len(genage_gap) == 126
    assert sum(row["context_match"] == "both_non_cancer" for row in opposing) == 26
    assert sum(row["context_match"] == "both_cancer" for row in opposing) == 26
    assert sum(row["context_match"] == "mixed" for row in opposing) == 64

    mtor_rptor = next(row for row in opposing if row["genes"] == ["MTOR", "RPTOR"])
    assert mtor_rptor["effects"] == ["Inhibits", "Induces"]
    assert mtor_rptor["context_match"] == "both_non_cancer"
    assert mtor_rptor["reaction_count"] == 15
    assert all(ev in data["reactions"] for ev in mtor_rptor["shared_reactions"])
    assert data["reactions"]["R-HSA-165692"]["catalysts"]
    assert data["reactions"]["R-HSA-165692"]["inhibitors"]

    overview = client.get("/api/v1/export/map").json()
    biogrid_links = [r for r in overview["relations"] if r["extraction_method"] == "biogrid_release"]
    assert len(biogrid_links) == 6932
    assert sum(r["assay_kind"] == "biochemical" for r in biogrid_links) == 1102
    assert sum(r["assay_kind"] == "direct" for r in biogrid_links) == 2559
    assert sum(r["assay_kind"] == "complex" for r in biogrid_links) == 3271
    cellage_links = [r for r in overview["relations"] if r["extraction_method"] == "cellage_release"]
    assert all(r.get("effect") in ("Induces", "Inhibits", "Unclear") for r in cellage_links)
    genage_links = [r for r in overview["relations"] if r["extraction_method"] == "genage_release"]
    assert all(r.get("basis") for r in genage_links)

    gaps = data["gap_candidates"]
    assert len(gaps) == 44
    assert [row["symbol"] for row in gaps[:3]] == ["RPA1", "BLM", "H2AFX"]
    assert all(data["gene_profiles"][row["entrez"]]["cellage_effect"] is None for row in gaps)
    assert all(data["gene_profiles"][row["entrez"]]["genage_basis"] for row in gaps)

    switchpoints = data["switchpoint_reactions"]
    assert len(switchpoints) == 296
    assert all(row["induces"] and row["inhibits"] for row in switchpoints)

    bridges = data["process_bridges"]
    assert len(bridges) == 1111
    assert all(not (set(row["processes"][0]) & set(row["processes"][1])) for row in bridges)
    bcl2_becn1 = next(row for row in bridges if row["genes"] == ["BCL2", "BECN1"])
    assert bcl2_becn1["papers"] == 45


def test_cross_source_tsv_endpoints_and_pages_snapshot(tmp_path):
    expected_rows = {
        "opposing-reaction-pairs": 116,
        "senescence-gap-candidates": 44,
        "switchpoint-reactions": 296,
        "process-bridges": 1111,
    }
    for table, count in expected_rows.items():
        resp = client.get(f"/api/v1/export/cross-source/{table}.tsv")
        assert resp.status_code == 200
        rows = list(csv.DictReader(io.StringIO(resp.text), delimiter="\t"))
        assert len(rows) == count
    assert client.get("/api/v1/export/cross-source/not-a-table.tsv").status_code == 404

    output = tmp_path / "pages"
    write_snapshot(output)
    assert (output / "cross-source.json").is_file()
    for table in CROSS_SOURCE_TABLES:
        assert (output / f"{table}.tsv").is_file()
        rows = list(csv.DictReader((output / f"{table}.tsv").open(encoding="utf-8"), delimiter="\t"))
        assert len(rows) == expected_rows[table]


def test_compare_api_returns_full_multi_layer_report():
    resp = client.get("/api/v1/compare", params={"a": "FRAP1", "b": "RPTOR"})
    assert resp.status_code == 200
    report = resp.json()
    assert [g["symbol"] for g in report["genes"]] == ["MTOR", "RPTOR"]
    assert report["genes"][0]["genage"]["inclusion_basis"]
    assert report["genes"][1]["genage"] is None
    assert report["senescence_alignment"]["category"] == "opposing"
    assert report["senescence_alignment"]["context_match"] == "both_non_cancer"
    assert report["physical_association"]["low_throughput_assays"] > 0
    assert "Affinity Capture-Western" in report["physical_association"]["assay_methods"]
    assert len(report["mutual_physical_partners"]) == 11
    assert len(report["shared_reactions"]) == 15

    consec = client.get("/api/v1/compare", params={"a": "RUVBL2", "b": "CDK2"}).json()
    assert any(
        step["participant"] == "Telomerase RNP"
        and step["from_reaction"] == "R-HSA-164616"
        and step["to_reaction"] == "R-HSA-163096"
        for step in consec["consecutive_reactions"]
    )

    bridge = client.get("/api/v1/compare", params={"a": "BCL2", "b": "BECN1"}).json()
    assert bridge["process_membership"]["distinct_bridge"] is True

    assert client.get("/api/v1/compare", params={"a": "FRAP1", "b": "MTOR"}).status_code == 422
    assert client.get("/api/v1/compare", params={"a": "MTOR", "b": "no-such-gene"}).status_code == 404


def test_stdio_mcp_server_protocol_and_tools():
    messages = [
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
        {
            "jsonrpc": "2.0",
            "id": 3,
            "method": "tools/call",
            "params": {"name": "halo.compare_genes", "arguments": {"a": "ASF1A", "b": "HIRA"}},
        },
        {
            "jsonrpc": "2.0",
            "id": 4,
            "method": "tools/call",
            "params": {
                "name": "halo.cross_source",
                "arguments": {"view": "opposing_pairs", "context_match": "both_non_cancer", "limit": 5},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 5,
            "method": "tools/call",
            "params": {"name": "halo.entity", "arguments": {"id": "FRAP1"}},
        },
        {
            "jsonrpc": "2.0",
            "id": 6,
            "method": "tools/call",
            "params": {"name": "halo.compare_genes", "arguments": {"a": "MTOR", "b": "missing-gene"}},
        },
    ]
    payload = "\n".join(json.dumps(m) for m in messages) + "\n"
    proc = subprocess.run(
        [sys.executable, "-m", "backend.app.services.mcp"],
        cwd=ROOT,
        input=payload,
        text=True,
        capture_output=True,
        check=True,
    )
    responses = {msg["id"]: msg for msg in (json.loads(line) for line in proc.stdout.splitlines() if line.strip())}
    assert set(responses) == {1, 2, 3, 4, 5, 6}
    assert responses[1]["result"]["serverInfo"]["name"] == "halo"
    tool_names = [t["name"] for t in responses[2]["result"]["tools"]]
    assert {"halo.search", "halo.entity", "halo.compare_genes", "halo.cross_source", "halo.export"} <= set(tool_names)

    compare = responses[3]["result"]["structuredContent"]
    assert compare["papers_in_both_sources"][0]["pmid"] == "15621527"
    assert len(compare["shared_reactions"]) == 2

    opposing = responses[4]["result"]["structuredContent"]
    assert opposing["total"] == 26
    assert len(opposing["rows"]) == 5

    entity = responses[5]["result"]["structuredContent"]
    assert entity["entity"]["id"] == "gene:mtor"

    assert responses[6]["result"]["isError"] is True
