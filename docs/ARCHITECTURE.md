# Local graph architecture

FastAPI serves the built Astro interface and the JSON API from one loopback port. React handles gene lookup, evidence display, curation and downloads. Cytoscape renders the neighborhood of the selected gene. SQLite is the authoritative graph store.

## From source to graph

1. Startup opens a SQLite transaction, checks the bundled release files against the manifest and loads the two catalogues. Each human gene has an NCBI Gene ID. HALO resolves symbols shared across releases through that ID and keeps alternate symbols for lookup.
2. GenAge contributes a `LISTED_IN` edge for each catalogue entry. CellAge contributes an `ASSOCIATED_WITH` edge to Cellular senescence for each source row. Each row retains its reported effect and study context. Source records carry the status `source_curated`.
3. The original seed files and additional inbox submissions enter the review queue. Source rows and seed records have deterministic IDs. Proposals submitted through the HTTP API receive UUIDs. SQLite foreign keys require both endpoints. A review decision and its audit entry commit together.
4. Each public read takes a SQLite snapshot of published edges, the public vocabulary and their visible endpoints. Search executes structured queries on this view. Every export uses the same view. Named workspaces are local curator views and exports use the public workspace.

The optional PubMed endpoint retrieves bibliography when requested. It creates no biological claims. An optional Neo4j loader can project published records into an external graph. The HTTP API always reads SQLite.

The diagrams in this directory describe the earlier proposed service topology. [Source files and release metadata](../data/sources/manifest.json)
