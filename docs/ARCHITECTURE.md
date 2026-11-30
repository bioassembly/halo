# HALO architecture

Astro builds the public catalogue for GitHub Pages. The build generates a map index, gene evidence files, a search index and complete exports from the same graph. React builds an adjacency index in the browser. Cytoscape draws the coverage map without edges and receives small subsets for gene neighborhoods. The connection table uses the full adjacency index. Multiple evidence records with the same relationship share a line and remain available on the entity page. [Research and graph design](graph-design.md)

FastAPI and SQLite support backend development and evidence curation. Draft review and private workspaces run in the maintainer environment.

## Workflow diagrams

![HALO workflow from GenAge, CellAge and BioGRID releases to the interactive map and graph downloads](diagrams/overview.svg)

The offline viewer links the overview to deployment details and the code behind each step. The Pages deployment requires **GitHub Actions** as the repository's publishing source. [Offline viewer](diagrams/index.html)  [Deployment diagram](diagrams/pages.svg)  [Editable overview](diagrams/overview.dot)  [Editable deployment flow](diagrams/pages.dot)

With Graphviz installed, regenerate the diagrams from the repository root using the SAGE workflow-graph skill.

```sh
python3 ~/.codex/skills-catalog/workflow-graph/scripts/render.py docs/diagrams
python3 ~/.codex/skills-catalog/workflow-graph/scripts/render.py docs/diagrams --check
```

## From source to graph

1. Startup opens a SQLite transaction, checks the bundled release files against the manifest and loads the two catalogues. Each human gene has an NCBI Gene ID. HALO resolves symbols shared across releases through that ID and keeps alternate symbols for lookup.
2. GenAge contributes a `LISTED_IN` edge for each catalogue entry. CellAge contributes an `ASSOCIATED_WITH` edge to Cellular senescence for each source row. BioGRID contributes an undirected `INTERACTS_WITH` edge for each matched pair, preserving the original records. All imported edges carry the status `source_curated`.
3. The original seed files and additional inbox submissions enter the review queue. Source rows and seed records have deterministic IDs. Proposals submitted through the HTTP API receive UUIDs. SQLite foreign keys require both endpoints. A review decision and its audit entry commit together.
4. The Pages build loads the bundled releases into a fresh in-memory SQLite database and exports published edges and their endpoints. The site reads those static records for lookup, search and downloads. The maintainer API reads SQLite for development and curation.

The optional PubMed endpoint retrieves bibliography when requested. It creates no biological claims. An optional Neo4j loader can project published records into an external graph. The HTTP API always reads SQLite.

The original topology and ingestion diagrams document the earlier proposed service design. [Original topology](diagrams/topology.svg)  [Original ingestion design](diagrams/ingestion.svg)  [Source files and release metadata](../data/sources/manifest.json)
