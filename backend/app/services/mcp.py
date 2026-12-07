"""Stdio JSON-RPC 2.0 MCP server for HALO's pinned human aging graph.

Run with: python -m backend.app.services.mcp
Exposes read-only, source-checked tools backed by the bundled GenAge, CellAge,
BioGRID and Reactome releases.
"""
from __future__ import annotations

import json
import sys
from typing import Any

from backend.app.core.store import DB
from backend.app.services.cross_source import cached_cross_source, compare_pair, resolve_gene_entity
from backend.app.services.exporter import EXPORT_FORMATS, export_graph
from backend.app.services.normalizer import add_entity_aliases
from backend.app.services.search import build_answer_card, nl_to_filters, search_rows
from backend.app.services.seed_loader import ROOT

SERVER_INFO = {"name": "halo", "version": (ROOT / "VERSION").read_text(encoding="utf-8").strip()}
PROTOCOL_VERSION = "2024-11-05"

TOOLS = [
    {
        "name": "halo.search",
        "description": "Search HALO gene records, pairs (using '+') or senescence gene queries.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "query": {"type": "string", "description": "Gene symbol, alias, NCBI Gene ID, pair ('MTOR + RICTOR') or supported question."},
                "limit": {"type": "integer", "minimum": 1, "maximum": 50, "default": 20},
            },
            "required": ["query"],
        },
    },
    {
        "name": "halo.entity",
        "description": "Fetch one gene or entity with its GenAge, CellAge and BioGRID records.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "id": {"type": "string", "description": "Entity ID (e.g. 'gene:mtor'), gene symbol, alias or NCBI Gene ID."},
            },
            "required": ["id"],
        },
    },
    {
        "name": "halo.compare_genes",
        "description": "Compare two human aging genes across BioGRID assays, mutual physical partners, shared and consecutive Reactome reactions, CellAge cell contexts and GenAge basis.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "a": {"type": "string", "description": "First gene symbol, alias or NCBI Gene ID."},
                "b": {"type": "string", "description": "Second gene symbol, alias or NCBI Gene ID."},
            },
            "required": ["a", "b"],
        },
    },
    {
        "name": "halo.cross_source",
        "description": "Query HALO's cross-source findings: opposing or concordant reaction pairs, GenAge candidates absent from CellAge, senescence-opposing reactions or cross-process physical bridges.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "view": {
                    "type": "string",
                    "enum": ["opposing_pairs", "concordant_pairs", "gap_candidates", "switchpoint_reactions", "process_bridges"],
                },
                "gene": {"type": "string", "description": "Optional gene symbol filter."},
                "process": {"type": "string", "description": "Optional Reactome top-level process ID filter."},
                "context_match": {
                    "type": "string",
                    "enum": ["both_non_cancer", "both_cancer", "mixed", "incomplete"],
                    "description": "Optional CellAge cancer/non-cancer context filter for reaction pairs.",
                },
                "limit": {"type": "integer", "minimum": 1, "maximum": 200, "default": 25},
            },
            "required": ["view"],
        },
    },
    {
        "name": "halo.export",
        "description": "Export the public HALO graph in JSON, CSV, JSON-LD, GraphML, Cypher or Turtle.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "format": {"type": "string", "enum": list(EXPORT_FORMATS), "default": "json"},
            },
        },
    },
]


def _graph():
    DB.seed()
    entities, relations = DB.graph()
    add_entity_aliases(entities)
    return entities, relations


def call_tool(name: str, arguments: dict[str, Any] | None = None) -> dict[str, Any]:
    """Execute one HALO MCP tool and return a structured payload."""
    args = arguments or {}
    entities, relations = _graph()

    if name == "halo.search":
        query = str(args.get("query", "")).strip()
        if not query:
            raise ValueError("query is required")
        limit = max(1, min(50, int(args.get("limit", 20))))
        filters = nl_to_filters(query)
        rows = search_rows(filters, entities, relations)
        page = rows[:limit]
        return {
            "mode": filters["mode"],
            "total": len(rows),
            "rows": page,
            "answer_card": build_answer_card(page, entities, min(limit, 10)),
        }

    if name == "halo.entity":
        raw_id = str(args.get("id", "")).strip()
        entity = entities.get(raw_id) or resolve_gene_entity(entities, raw_id)
        if not entity:
            raise LookupError(f"Entity not found: {raw_id}")
        eid = entity["id"]
        edges = [r for r in relations if eid in (r["from"], r["to"])]
        labels = {node: entities[node]["label"] for edge in edges for node in (edge["from"], edge["to"])}
        labels[eid] = entity["label"]
        return {"entity": entity, "relations": edges, "labels": labels}

    if name == "halo.compare_genes":
        return compare_pair(entities, relations, str(args.get("a", "")), str(args.get("b", "")))

    if name == "halo.cross_source":
        view = str(args.get("view", ""))
        gene_filter = str(args.get("gene", "")).strip().upper()
        proc_filter = str(args.get("process", "")).strip()
        context_filter = str(args.get("context_match", "")).strip()
        limit = max(1, min(200, int(args.get("limit", 25))))
        data, _ = cached_cross_source(DB)

        if view in ("opposing_pairs", "concordant_pairs"):
            want = "opposing" if view == "opposing_pairs" else "concordant"
            rows = [r for r in data["reaction_pairs"] if r["category"] == want]
            if context_filter:
                rows = [r for r in rows if r["context_match"] == context_filter]
            if gene_filter:
                rows = [r for r in rows if any(g.upper() == gene_filter for g in r["genes"])]
        elif view == "gap_candidates":
            rows = data["gap_candidates"]
            if gene_filter:
                rows = [
                    r for r in rows
                    if r["symbol"].upper() == gene_filter
                    or any(p["symbol"].upper() == gene_filter for p in r["co_reaction_partners"])
                ]
            if proc_filter:
                rows = [r for r in rows if proc_filter in r["processes"]]
        elif view == "switchpoint_reactions":
            rows = data["switchpoint_reactions"]
            if gene_filter:
                rows = [
                    r for r in rows
                    if any(g.upper() == gene_filter for g in r["induces"] + r["inhibits"] + r["genage_only"])
                ]
        elif view == "process_bridges":
            rows = data["process_bridges"]
            if gene_filter:
                rows = [r for r in rows if any(g.upper() == gene_filter for g in r["genes"])]
            if proc_filter:
                rows = [r for r in rows if proc_filter in r["processes"][0] or proc_filter in r["processes"][1]]
        else:
            raise ValueError(f"Unsupported view: {view}")
        return {"view": view, "total": len(rows), "sources": data["sources"], "rows": rows[:limit]}

    if name == "halo.export":
        fmt = str(args.get("format", "json"))
        if fmt not in EXPORT_FORMATS:
            raise ValueError(f"Unsupported format: {fmt}")
        return export_graph(entities, relations, fmt)

    raise KeyError(f"Unknown tool: {name}")


def handle_request(message: dict[str, Any]) -> dict[str, Any] | None:
    """Process a single JSON-RPC 2.0 MCP message and return a response (or None for notifications)."""
    method = message.get("method")
    req_id = message.get("id")
    if method == "notifications/initialized" or req_id is None:
        return None
    if method == "initialize":
        return {
            "jsonrpc": "2.0",
            "id": req_id,
            "result": {
                "protocolVersion": PROTOCOL_VERSION,
                "capabilities": {"tools": {}},
                "serverInfo": SERVER_INFO,
            },
        }
    if method == "ping":
        return {"jsonrpc": "2.0", "id": req_id, "result": {}}
    if method == "tools/list":
        return {"jsonrpc": "2.0", "id": req_id, "result": {"tools": TOOLS}}
    if method == "tools/call":
        params = message.get("params") or {}
        tool_name = params.get("name", "")
        arguments = params.get("arguments") or {}
        try:
            payload = call_tool(tool_name, arguments)
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "result": {
                    "content": [{"type": "text", "text": json.dumps(payload, ensure_ascii=False)}],
                    "structuredContent": payload,
                    "isError": False,
                },
            }
        except (KeyError, LookupError, ValueError) as exc:
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "result": {
                    "content": [{"type": "text", "text": str(exc)}],
                    "isError": True,
                },
            }
    return {
        "jsonrpc": "2.0",
        "id": req_id,
        "error": {"code": -32601, "message": f"Method not found: {method}"},
    }


def serve_stdio(stdin=None, stdout=None) -> None:
    """Run the line-delimited JSON-RPC stdio transport."""
    inp = stdin or sys.stdin
    out = stdout or sys.stdout
    for line in inp:
        text = line.strip()
        if not text:
            continue
        try:
            message = json.loads(text)
        except json.JSONDecodeError as exc:
            resp = {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": str(exc)}}
        else:
            resp = handle_request(message)
        if resp is not None:
            out.write(json.dumps(resp, ensure_ascii=False) + "\n")
            out.flush()


if __name__ == "__main__":
    serve_stdio()
