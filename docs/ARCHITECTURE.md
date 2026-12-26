# HALO Architecture

HALO is built around one principle: **every surface reads from the exact same SHA-256-verified open datasets**. Whether you open the static website on GitHub Pages, run the local FastAPI server, call the Python CLI, or connect an AI agent over MCP, you get identical gene profiles, citations, and numbers.

For a plain-English tour of the web pages and biological concepts, start with [GUIDE.md](GUIDE.md). For the detailed entity and edge schema, see [graph-design.md](graph-design.md).

## Four ways HALO runs

1. **Static GitHub Pages site (`frontend/` -> `frontend/pages-dist/`):**
   Built with Astro and React. During `make pages`, Python reads all 65 pinned source releases, validates their SHA-256 checksums against `data/sources/manifest.json`, builds the cross-source index (`cross-source.json`) and GRCh38 locus bundle (`dna-loci.json`), generates per-gene and search assets, exports 68 flat TSV tables, and writes a FAIR `ro-crate-metadata.json` descriptor. All interactive tools (Atlas, Genome & Editing studio with Constraint-Plasticity Map, ENCODE4 rE2G 3D organ enhancer loops and 1,457 single-organ CRISPR guides, ENCODE4 wet-lab CRISPRi enhancer validation, GTEx v8 human aging alternative splicing, JASPAR 2024 TF motifs, Ying 2024 DamAge/AdaptAge causal CpGs, and auto-solved shareable AAV/Golden Gate Rejuvenation Blueprint, Analyze with browser-local Variants & CpGs + DamAge/AdaptAge Calculator, Live CRISPR epegRNA + PE3 Guide Designer with splice/repeat/hg38 off-target checks, and RNA-seq/DEG enrichment, 6-Organ Single-Cell Atlas, Causal Networks, and Data exports) run directly in the browser with zero external API calls.
2. **Local FastAPI + SQLite server (`backend/`):**
   Started via `make run`. Exposes `/api/v1/*` endpoints (search, entities, targets, Markdown target dossiers, causal cascades, combinations, enrichment, and exports) plus local curation/review queues backed by SQLite.
3. **Zero-dependency Python client & CLI (`halo_aging/`):**
   Installed with `pip install -e .` (`halo-aging` CLI and `HaloClient`). Reads either a local `frontend/pages-dist/data/` directory or the live GitHub Pages JSON/TSV snapshot using only the Python standard library.
4. **AI agent MCP server (`backend/app/services/mcp.py`, `halo-mcp`):**
   A read-only stdio JSON-RPC 2.0 Model Context Protocol server exposing 21 deterministic tools backed by the same pinned snapshot files.

## How data flows from raw files to the interface

1. **Checksum verification (`scripts/verify_manifest.py`):** Before building or importing, HALO checks every bundled source file's SHA-256 digest, row count, release tag, and open license recorded in [data/sources/manifest.json](../data/sources/manifest.json).
2. **Exact identifier joining (`backend/app/services/`):** Human genes are anchored by NCBI Gene ID (Entrez), Ensembl ID, HGNC symbol, and reviewed UniProtKB accession so records from GenAge, CellAge, BioGRID, Reactome, SIGNOR, Open Targets, HPA, AlphaFold DB, and human aging omics studies join cleanly without fuzzy name matching.
3. **Strict separation of human and animal evidence:** Non-human models (IMPC/MGI mouse knockouts, HAGR DrugAge / NIA ITP mouse lifespan trials, and HAGR GenDR orthologs) are stored in dedicated tables and UI badges so they are never mixed into human genetic or clinical filters.
4. **Static snapshot & FAIR packaging (`backend/app/services/pages_snapshot.py`):** Emits the browser bundles, 68 downloadable TSV tables, graph exports (JSON, CSV, JSON-LD, GraphML, Cypher, Turtle), and `ro-crate-metadata.json` with per-file SHA-256 checksums.

## Workflow diagrams

![HALO workflow from pinned open releases to the interactive map and graph downloads](diagrams/overview.svg)

These diagrams illustrate the core pipeline and GitHub Pages publishing flow (GitHub Actions is required as the repository's Pages publishing source):

- [Offline diagram viewer](diagrams/index.html)
- [GitHub Pages deployment diagram](diagrams/pages.svg)
- [Editable overview source (Graphviz)](diagrams/overview.dot)
- [Editable deployment source (Graphviz)](diagrams/pages.dot)
- [Source manifest and checksums](../data/sources/manifest.json)
