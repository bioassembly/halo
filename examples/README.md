# HALO Reproducible Analysis Cookbooks

Ready-to-run Python, R, CLI, and MCP agent scripts backed by HALO's SHA-256-verified static TSV/JSON exports and stdio JSON-RPC server.

## 0. Installable Python client & CLI (`halo-aging` and `examples/halo_client.py`)

Install HALO's zero-dependency Python package (`pip install -e .`) to use `HaloClient` and the `halo-aging` CLI directly from either a local `frontend/pages-dist/data` build or the live GitHub Pages snapshot:

```bash
pip install -e .
halo-aging summary
halo-aging gene FOXO3
halo-aging query --non-oncology --non-essential --zero-safety --plasma-aligned --no-trial-failures
```

Or run the standalone helper script directly:

```bash
python3 examples/halo_client.py --data-dir frontend/pages-dist/data
```

## 1. Python target triage and combination synergy (`python_target_triage.py`)

Uses only the Python standard library. Reads either a local HALO Pages snapshot (`frontend/pages-dist/data`) or the live GitHub Pages data URL to:

1. Identify human aging targets with approved drugs, DepMap non-essentiality and hard genetic/clinical links across 3+ age-related diseases.
2. Screen the 125-gene SenMayo in-vivo SASP signature for clinically druggable non-essential secreted or transmembrane targets.
3. Audit curated `sirolimus + trametinib` feedback-loop interceptions in SIGNOR 4.0.

```bash
python3 examples/python_target_triage.py --data-dir frontend/pages-dist/data
```

## 2. AI agent stdio MCP client (`mcp_agent_client.py`)

Connects directly to `python -m backend.app.services.mcp` over line-delimited JSON-RPC 2.0 and runs a four-step discovery chain (`halo.targets`, `halo.enrich_genes`, `halo.combo_cascade`, `halo.hallmark_crosstalk`).

```bash
.venv/bin/python examples/mcp_agent_client.py
```

## 3. Base-R enrichment and target filtering (`r_aging_enrichment.R`)

Uses only base R (no external packages required). Loads HALO's flat TSV tables to run one-sided Fisher tests with Benjamini-Hochberg FDR across CellAge senescence classes and SenMayo SASP genes, and prints top multi-disease clinical aging targets.

```bash
Rscript examples/r_aging_enrichment.R frontend/pages-dist/data
```
