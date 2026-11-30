# HALO

HALO is a source-backed knowledge graph of human aging genes and cellular senescence. Look up a gene by symbol, name, alias or NCBI Gene ID, inspect the evidence, or download the graph. [Open HALO](https://bioassembly.github.io/halo/)  [Explore FOXO3](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3)

The hosted Astro site runs in the browser. It searches the bundled public graph and links each result to the underlying record. Try `FOXO3` or `genes that inhibit cellular senescence`.

## Coverage

| Bundled source | Records in HALO | Meaning of the connection |
| --- | ---: | --- |
| GenAge Human, build 21 | 307 | A human gene is listed in the candidate catalogue. The record retains the publisher's reasons for inclusion, which can include evidence from other species. |
| CellAge, build 3 | 949 | A human gene is associated with cellular senescence in a cited cell study. Each record retains the reported effect, senescence type, cancer-cell flag and PMID. |

The releases contain **1,060 distinct human genes** after joining by NCBI Gene ID. There are 113 genes in both releases. Coverage is bounded by these two releases. Catalogue membership and results in cultured cells answer different research questions from a change in human lifespan. [GenAge human genes](https://genomics.senescence.info/genes/human.html)  [CellAge](https://genomics.senescence.info/cells/)

Bundled records have status `source_curated`. Their annotations come from the source databases and their confidence field is null. HALO keeps separate records when multiple papers study a gene. The original 20 draft claims start in the review queue. Curator-approved additions carry the status `approved`. Public search, entity details, the explorer and exports use the same publication rule.

The raw releases retain the publishers' original bytes. HALO checks their SHA-256 digests and row counts before importing them. The manifest records the release dates, archive URLs, checksums, citations and reuse terms. [Source manifest](data/sources/manifest.json)

## Download the graph

Download a machine-readable snapshot directly from GitHub Pages. The JSON includes entities, relations and the source manifest. The Export page also offers CSV, JSON-LD, GraphML, Cypher and Turtle. [Download JSON](https://bioassembly.github.io/halo/data/halo.json)  [Export page](https://bioassembly.github.io/halo/export/)

## Run locally

Developers and curators can run the local API and UI with Python 3.12, Node.js 22 or later, npm and Make.

```sh
git clone https://github.com/bioassembly/halo.git
cd halo
make run
```

The local server listens on loopback. Stop it with Ctrl+C or set `PORT=8001` to use another port. [Local API schema](http://127.0.0.1:8000/openapi.json)  [Local HALO](http://127.0.0.1:8000/)

## Curation and storage

On the local server, open Curation and sign in with the local demo account `curator@halo.local` and password `curator-pass`. Existing account records take precedence over demo defaults. Inspect the evidence before approving an assertion. To correct a draft, submit the corrected relation through the API and reject the old draft. Additional local source files can be staged for review. [Inbox formats](data/inbox/README.md)

SQLite stores the graph, review decisions and account state in `data/halo_state.db`. Set `HALO_DB_PATH` in the shell to use another file. HALO adds graph tables to older state databases and preserves their account, key and audit records. The prototype only recorded transient relation IDs for earlier review events, so those decisions cannot be linked back to claims. [Local run and backup instructions](docs/DEPLOY.md)

## Verification

`make test` builds the interface, tests the backend using isolated databases, checks TypeScript and exercises the built application in Chromium. Set `PW_CHROME` to the local Chrome or Chromium executable if it is outside `/usr/bin/google-chrome`. Tests use bundled data and fixtures. `make pages` builds the GitHub Pages artifact, and `node frontend/pw-pages-smoke.cjs` checks it without the local API. To validate the published tables and original seed in memory, run `.venv/bin/python -m backend.app.services.seed_loader`.

The current implementation is described in the architecture notes. The earlier product, pricing and launch documents record the prototype's plans. [Local architecture](docs/ARCHITECTURE.md)

## Citation

Cite the HALO software version you used along with the source datasets relevant to your work. The software citation gives the author, release date, version and link to the exact tagged source. GitHub offers BibTeX and APA formats. [Software citation](CITATION.cff)  [Release history](CHANGELOG.md)

## Data attribution

GenAge and CellAge are maintained by the Human Ageing Genomic Resources, Genomics of Ageing and Rejuvenation Lab. HALO maps their released tables into graph records. Cite de Magalhães et al. (2024) for HAGR and Avelar et al. (2020) for CellAge. [HAGR publication](https://doi.org/10.1093/nar/gkad927)  [CellAge publication](https://doi.org/10.1186/s13059-020-01990-9)  [HAGR terms](https://genomics.senescence.info/legal.html)  [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/)

## Contributing and license

The source code is MIT-licensed. Bundled HAGR data uses the terms in the source manifest. The contribution guide covers tests, evidence submissions and releases. [MIT license](LICENSE)  [Contribution guide](CONTRIBUTING.md)  [Dataset terms](data/sources/manifest.json)
