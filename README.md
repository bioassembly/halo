# HALO

HALO is a local knowledge graph for researching genes associated with aging. Find a gene by symbol, name, alias or NCBI Gene ID, inspect the evidence for each connection, or download the graph for use in another research tool.

## Run locally

With Python 3.12, Node.js 22 or later, npm and Make installed, clone HALO and start it.

```sh
git clone https://github.com/bioassembly/halo.git
cd halo
make run
```

Open [HALO on this computer](http://127.0.0.1:8000/). The first run installs dependencies and builds the web interface. Subsequent runs use the local installation and bundled datasets. The server listens on loopback. Stop it with Ctrl+C. Set `PORT=8001` to use another port.

For a first lookup, open FOXO3. The GenAge record explains why the gene appears in its candidate catalogue. The CellAge record links to the cellular senescence study in human dermal fibroblasts. The evidence page includes the source, study context and persistent record ID. [FOXO3 in HALO](http://127.0.0.1:8000/entity/?id=gene%3Afoxo3)  [CellAge study, PMID 15741276](https://pubmed.ncbi.nlm.nih.gov/15741276/)

## Coverage

| Bundled source | Records in HALO | Meaning of the connection |
| --- | ---: | --- |
| GenAge Human, build 21 | 307 | A human gene is listed in the candidate catalogue. The record retains the publisher's reasons for inclusion, which can include evidence from other species. |
| CellAge, build 3 | 949 | A human gene is associated with cellular senescence in a cited cell study. Each record retains the reported effect, senescence type, cancer-cell flag and PMID. |

The releases contain **1,060 distinct human genes** after joining by NCBI Gene ID. There are 113 genes in both releases. Coverage is bounded by these two releases. Catalogue membership and results in cultured cells answer different research questions from a change in human lifespan. [GenAge human genes](https://genomics.senescence.info/genes/human.html)  [CellAge](https://genomics.senescence.info/cells/)

Bundled records have status `source_curated`. Their annotations come from the source databases and their confidence field is null. HALO keeps separate records when multiple papers study a gene. The original 20 draft claims start in the review queue. Curator-approved additions carry the status `approved`. Public search, entity details, the explorer and exports use the same publication rule.

The raw releases retain the publishers' original bytes. HALO checks their SHA-256 digests and row counts before importing them. The manifest records the release dates, archive URLs, checksums, citations and reuse terms. [Source manifest](data/sources/manifest.json)

## Use the graph from code

With the server running, the following commands return a gene record, a cited search result and a full JSON download.

```sh
curl -fsS http://127.0.0.1:8000/api/v1/entities/gene:foxo3
curl -fsS -H 'Content-Type: application/json' -d '{"query":"FOXO3"}' http://127.0.0.1:8000/api/v1/search
curl -fsS -H 'Content-Type: application/json' -d '{"format":"json"}' http://127.0.0.1:8000/api/v1/export > halo-graph.json
```

Search supports gene lookup and a small set of structured questions, including `genes that inhibit cellular senescence`. The API returns matching records, citations and a total. The browser lets you page through all matching records and open each one directly. API clients can pass an `offset` and a `limit` of 1–50 to page through the same results. Use the gene page for every record on a gene, or the paginated relations endpoint to traverse the graph. JSON exports include entities, relations and the source manifest. CSV exports contain relations with structured evidence in the `evidence` column. [API schema](http://127.0.0.1:8000/openapi.json)

## Curation and storage

Open Curation and sign in with the local demo account `curator@halo.local` and password `curator-pass`. Existing account records take precedence over demo defaults. Inspect the evidence before approving an assertion. To correct a draft, submit the corrected relation through the API and reject the old draft. Additional local source files can be staged for review. [Inbox formats](data/inbox/README.md)

SQLite stores the graph, review decisions and account state in `data/halo_state.db`. Set `HALO_DB_PATH` in the shell to use another file. HALO adds graph tables to older state databases and preserves their account, key and audit records. The prototype only recorded transient relation IDs for earlier review events, so those decisions cannot be linked back to claims. [Local run and backup instructions](docs/DEPLOY.md)

## Verification

`make test` builds the interface, tests the backend using isolated databases, checks TypeScript and exercises the built application in Chromium. Set `PW_CHROME` to the local Chrome or Chromium executable if it is outside `/usr/bin/google-chrome`. Tests use bundled data and fixtures. To validate the published tables and original seed in memory, run `.venv/bin/python -m backend.app.services.seed_loader`.

The current implementation is described in the architecture notes. The earlier product, pricing and launch documents record the prototype's plans. [Local architecture](docs/ARCHITECTURE.md)

## Citation

Cite the HALO software version you used along with the source datasets relevant to your work. The software citation gives the author, release date, version and link to the exact tagged source. GitHub offers BibTeX and APA formats. [Software citation](CITATION.cff)  [Release history](CHANGELOG.md)

## Data attribution

GenAge and CellAge are maintained by the Human Ageing Genomic Resources, Genomics of Ageing and Rejuvenation Lab. HALO maps their released tables into graph records. Cite de Magalhães et al. (2024) for HAGR and Avelar et al. (2020) for CellAge. [HAGR publication](https://doi.org/10.1093/nar/gkad927)  [CellAge publication](https://doi.org/10.1186/s13059-020-01990-9)  [HAGR terms](https://genomics.senescence.info/legal.html)  [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/)

## Contributing and license

The source code is MIT-licensed. Bundled HAGR data uses the terms in the source manifest. The contribution guide covers tests, evidence submissions and releases. [MIT license](LICENSE)  [Contribution guide](CONTRIBUTING.md)  [Dataset terms](data/sources/manifest.json)
