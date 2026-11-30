# HALO

HALO is a knowledge graph for focused aging research and AI-accelerated discovery. It connects human genes to aging-related findings so researchers can quickly find the studies relevant to a specific question. [Open HALO](https://bioassembly.github.io/halo/)  [Explore FOXO3](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3)

The homepage opens on the full published graph. Find `FOXO3` on the map, or search for `genes that inhibit cellular senescence` to read individual studies and citations. Download the graph to give AI research tools structured records they can search and cite.

## Coverage

| Bundled source | Records in HALO | Meaning of the connection |
| --- | ---: | --- |
| GenAge Human, build 21 | 307 | A human gene is listed in the candidate catalogue. The record retains the publisher's reasons for inclusion, which can include evidence from other species. |
| CellAge, build 3 | 949 | A human gene is associated with cellular senescence in a cited cell study. Each record retains the reported effect, senescence type, cancer-cell flag and PMID. |

The releases contain **1,060 distinct human genes** after joining by NCBI Gene ID. There are 113 genes in both releases. Coverage is bounded by these two releases. Catalogue membership and results in cultured cells answer different research questions from a change in human lifespan. [GenAge human genes](https://genomics.senescence.info/genes/human.html)  [CellAge](https://genomics.senescence.info/cells/)

Bundled records have status `source_curated`. Their annotations come from the source databases and their confidence field is null. HALO keeps separate records when multiple papers study a gene. The website, search and downloads use the same published graph.

The raw releases retain the publishers' original bytes. HALO checks their SHA-256 digests and row counts before importing them. The manifest records the release dates, archive URLs, checksums, citations and reuse terms. [Source manifest](data/sources/manifest.json)

## Download the graph

Download a machine-readable snapshot directly from GitHub Pages. The JSON includes entities, relations and the source manifest. The Export page also offers CSV, JSON-LD, GraphML, Cypher and Turtle. [Download JSON](https://bioassembly.github.io/halo/data/halo.json)  [Export page](https://bioassembly.github.io/halo/export/)

## How HALO works

The workflow diagrams trace the pinned data releases through the graph build, GitHub Pages deployment and browser search. [Architecture and diagrams](docs/ARCHITECTURE.md#workflow-diagrams)

## Citation

Cite the HALO version you used and the relevant source datasets. [Citation metadata](CITATION.cff)  [Release history](CHANGELOG.md)

**APA 7**

```text
Bioassembly. (2026). HALO: Hallmarks of Aging Linked Ontology (Version 0.4.0) [Computer software]. https://github.com/bioassembly/halo/tree/v0.4.0
```

**BibTeX**

```bibtex
@software{bioassembly_halo,
  author = {{Bioassembly}},
  title = {{HALO: Hallmarks of Aging Linked Ontology}},
  year = {2026},
  version = {0.4.0},
  url = {https://github.com/bioassembly/halo/tree/v0.4.0}
}
```

## Data attribution

GenAge and CellAge are maintained by the Human Ageing Genomic Resources, Genomics of Ageing and Rejuvenation Lab. HALO maps their released tables into graph records. Cite de Magalhães et al. (2024) for HAGR and Avelar et al. (2020) for CellAge. [HAGR publication](https://doi.org/10.1093/nar/gkad927)  [CellAge publication](https://doi.org/10.1186/s13059-020-01990-9)  [HAGR terms](https://genomics.senescence.info/legal.html)  [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/)

## Contributing and license

The source code is MIT-licensed. Bundled HAGR data uses the terms in the source manifest. Use GitHub Issues to report a source error, propose evidence, or request a feature. The contribution guide covers development and releases. [Issues](https://github.com/bioassembly/halo/issues)  [MIT license](LICENSE)  [Contribution guide](CONTRIBUTING.md)  [Dataset terms](data/sources/manifest.json)
