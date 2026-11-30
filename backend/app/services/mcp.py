"""MCP server stub (Phase 9 seam). Exposes HALO tools to agents.

Tools: halo.search, halo.entity, halo.relations, halo.export. Transport: stdio JSON-RPC
in full build; this stub documents the contract so pilots can plan integration.
"""
TOOLS = [
    {"name": "halo.search", "input": {"query": "string", "filters": "object"},
     "output": "cited edge rows + cypher_hint"},
    {"name": "halo.entity", "input": {"id": "string"}, "output": "entity + relations"},
    {"name": "halo.relations", "input": {"type?": "string", "min_confidence?": "number"},
     "output": "relation rows"},
    {"name": "halo.export", "input": {"format": "json|csv|jsonld|graphml|cypher|turtle"},
     "output": "serialized graph slice"},
]
