#!/usr/bin/env python3
"""Minimal stdio JSON-RPC 2.0 client demonstrating HALO's 13-tool MCP server."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    requests = [
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
        {
            "jsonrpc": "2.0",
            "id": 3,
            "method": "tools/call",
            "params": {
                "name": "halo.targets",
                "arguments": {
                    "disease": "multi3",
                    "clinical_stage": "approved",
                    "non_essential_only": True,
                    "limit": 5,
                },
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 4,
            "method": "tools/call",
            "params": {
                "name": "halo.combo_cascade",
                "arguments": {"a_compound": "sirolimus", "b_compound": "trametinib", "depth": 2},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 5,
            "method": "tools/call",
            "params": {
                "name": "halo.hallmark_crosstalk",
                "arguments": {"view": "disease_proxies", "limit": 5},
            },
        },
        {
            "jsonrpc": "2.0",
            "id": 6,
            "method": "tools/call",
            "params": {
                "name": "halo.enrich_signature",
                "arguments": {
                    "up_genes": ["MTOR", "RPTOR", "RPS6KB1", "AKT1", "IGF1R", "IL6", "STAT3", "NFKB1", "TNF", "SERPINE1"],
                    "down_genes": ["BECN1", "FOXO3", "FOXO1", "SIRT1", "PRKAA2", "ATG5", "ATG7", "PPARGC1A"],
                },
            },
        },
    ]

    proc = subprocess.run(
        [sys.executable, "-m", "backend.app.services.mcp"],
        cwd=ROOT,
        input="\n".join(json.dumps(r) for r in requests) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    replies = {m["id"]: m["result"] for m in (json.loads(line) for line in proc.stdout.splitlines() if line.strip())}

    tools = [t["name"] for t in replies[2]["tools"]]
    print(f"Connected to HALO MCP server ({len(tools)} tools): {', '.join(tools)}")

    targets = replies[3]["structuredContent"]
    print(f"\n[halo.targets] Multi-disease approved non-essential targets: {targets['total']}")
    print("  Top 5:", [r["symbol"] for r in targets["rows"]])

    combo = replies[4]["structuredContent"]
    s = combo["summary"]
    print(
        f"\n[halo.combo_cascade] sirolimus + trametinib: union={s['union_genes']}, "
        f"convergent={s['convergent']}, opposing={s['opposing']}, "
        f"loops_a_intercepted_by_b={s['loops_a_intercepted_by_b']}"
    )

    proxies = replies[5]["structuredContent"]
    print(
        f"\n[halo.hallmark_crosstalk] Disease-proxy genes={proxies['summary']['disease_proxy_genes']}, "
        f"pleiotropic (3+ diseases)={proxies['summary']['pleiotropic_disease_genes']}"
    )

    sig = replies[6]["structuredContent"]
    top_rev = sig["reversing_compounds"][0]
    print(
        f"\n[halo.enrich_signature] Bidirectional reversers={sig['summary']['bidirectional_compounds']}, "
        f"top={top_rev['compound']} (net +{top_rev['net_reversal']})"
    )


if __name__ == "__main__":
    main()
