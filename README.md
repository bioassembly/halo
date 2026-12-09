# <img src="frontend/src/assets/halo.svg" width="36" height="36" alt=""> HALO

HALO is a knowledge graph for focused aging research and AI-accelerated discovery. It connects human genes to aging-related findings so researchers can quickly find the studies relevant to a specific question. [Open HALO](https://bioassembly.github.io/halo/)  [Explore FOXO3](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3)

The atlas opens on all 1,060 genes, with color overlays for CellAge senescence effect and GenAge/CellAge database coverage. Select any gene to open a 360-degree radial neighborhood diagram with distinct line styles, midpoint badges and an interactive legend separating curated SIGNOR inhibition (`−`) and activation (`+`), shared Reactome reactions (`○`), BioGRID assay categories (biochemical activity, direct binding/structural, affinity/co-complex), CellAge studies and GenAge listings, or choose a Reactome pathway to see its members and their reported associations. The pathway directory includes 57 original Reactome diagrams with searchable molecular inputs, outputs and regulators. Four simplified diagrams trace selected reactions in mTOR signaling, autophagy initiation, the DNA damage response and telomere extension. The original diagrams can be downloaded as SVG and SBGN-ML. [Research and graph design](docs/graph-design.md)  [Comparison with other resources](docs/03-competitive-landscape.md)

**Targets**, **Cascade**, **Crosstalk**, **Gene pairs** and **Enrich** join eleven SHA-256-verified open datasets (GenAge, CellAge, CellSignatures, SenMayo, LongevityMap, DrugAge, BioGRID, Reactome, SIGNOR, Open Targets and ClinVar) by exact identifiers and PMIDs so researchers can move from aging biology to mechanistic target triage without black-box scores:

- **Human aging target workbench (`/targets/`) and one-click target validation dossiers:** filter all 1,060 human aging genes across ten human evidence layers plus strictly separated GTEx human organ expression (`1,058` genes across 10 aging organs) and IMPC/MGI non-human mouse knockout models (`891` genes distinguishing 501 viable vs 390 developmentally lethal knockouts and 9 extended-lifespan models), using a streamlined primary filter bar, expandable advanced filters, removable active filter chips, per-row `Cascade`/`Records`/`Dossier` shortcuts and one-click Markdown target dossiers (`/api/v1/targets/{gene}/dossier`, MCP `halo.target_dossier`).
- **Signed causal perturbation, combination synergy and 226-compound screener (`/cascade/`):** simulate inhibiting or activating any gene or applying a curated compound across 1-to-2-hop SIGNOR 4.0 causal paths, compare two simultaneous interventions in **Combination (2-arm synergy)** mode (`sirolimus + trametinib`, `everolimus + metformin`) or screen all 226 curated compounds in **Compound screener** mode to rank hallmark reach, SenMayo SASP suppression and orthogonal feedback-loop-canceling partners (for example, `wortmannin`, `dactolisib`, `chloroquine` and `etanercept` countering sirolimus feedback loops), with downloadable SVG diagrams and Cytoscape/Gephi GraphML, TSV and JSON exports.
- **Hallmark crosstalk, feedback loops, paradoxes and age-related disease proxies (`/crosstalk/`):** inspect the 14x14 matrix of SIGNOR causal edges and BioGRID bridges between Reactome aging processes (172 populated process pairs), audit 225 global 2-to-3-node signed causal feedback loops (86 negative homeostatic, 125 positive bistable, 121 cross-process), review 784 SIGNOR-vs-CellAge polarity paradoxes separated by cell context and explore the 14x12 Hallmark-to-Age-Related-Disease matrix (1,155 strictly human genetic and clinical trial Open Targets 26.09 links across 559 genes and 12 age-related diseases, highlighting 138 pleiotropic multi-disease aging targets).
- **Directed causal signaling (SIGNOR 4.0):** browse 2,545 curated human protein-to-protein causal interactions across 708 aging genes (1,459 activating, 1,011 inhibiting, 37 mixed; 953 directly annotating BioGRID physical pairs) with molecular mechanisms, phosphorylation sites and PMIDs.
- **Opposing and concordant reaction pairs:** inspect 460 physically bound pairs that co-participate in the same Reactome reaction, including 116 pairs with opposite CellAge senescence effects (26 where both genes were tested in non-cancer cells, 26 in cancer cells and 64 across mixed cell contexts) and 157 concordant pairs.
- **GenAge candidates absent from CellAge:** browse 44 GenAge Human genes with no CellAge senescence entry that both physically bind (BioGRID) and co-participate in Reactome reactions with CellAge genes (for example, RPA1 across 42 reactions with 17 physically bound CellAge partners, BLM across 31 reactions and H2AFX across 47 reactions), alongside 20 GenAge-only genes differentially expressed in CellAge Expression Signatures.
- **Cross-process physical bridges:** filter 1,111 BioGRID physical pairs connecting genes in disjoint Reactome aging processes (such as BCL2 in Intrinsic Pathway for Apoptosis and BECN1 in Autophagy across 45 papers).
- **Chemical modulators and DrugAge links:** inspect 325 curated human chemical-to-aging-gene interactions across 226 compounds and 146 genes from SIGNOR 4.0, cross-linked to HAGR DrugAge build 5 (11 compounds across 16 edges, including sirolimus/rapamycin on MTOR, everolimus on MTOR and metformin on PRKAA2) while keeping human protein modulation separate from model-organism lifespan assays.
- **Same-paper pairs and two-gene comparison reports:** browse 49 pairs across 25 papers where BioGRID and CellAge cite the same publication (for example, Zhang et al. for ASF1A and HIRA), and open any pair for its GenAge inclusion basis, CellAge effect and cell-context alignment, direct SIGNOR causal edges and shortest multi-hop signed causal paths (up to 3 hops), BioGRID experimental methods and throughput, shared physical partners, shared Reactome reactions with GO assignment codes, consecutive SBGN diagram steps and curated chemical modulators. Each comparison has a shareable URL and a downloadable JSON report. [Zhang et al. (2005)](https://pubmed.ncbi.nlm.nih.gov/15621527/)
- **Gene-set senescence enrichment, SenMayo benchmark and Bidirectional DEG signature reversal (`/enrich/`):** analyze a single gene list (exact one-sided Fisher + BH-FDR, 125-gene SenMayo SASP recognition, internal SIGNOR causal subnetwork, GraphML export, upstream master regulators and 2-hop reversing drugs) OR switch to **Bidirectional DEG signature (Up + Down)** mode (`POST /api/v1/enrich/signature`, MCP `halo.enrich_signature`) to test Up-regulated and Down-regulated RNA-seq lists simultaneously and rank all 226 SIGNOR compounds and master switch regulators for true two-sided causal signature reversal (for example, `wortmannin` net +11 and `everolimus`/`Temsirolimus` net +10 with zero aggravated hits on mTOR-vs-autophagy signatures).
- **Guided navigation (`Ctrl+K` Quick jump and `? Guide` drawer):** move across any of the 1,060 genes, 226 compounds (including DrugAge aliases), 12 age-related diseases, 14 aging hallmarks or workbenches from any page using keyboard Quick jump (`Ctrl+K` or `/`), or open the `? Guide` drawer for step-by-step research recipes and a searchable plain-English metrics glossary.

## Coverage

| Bundled source | Records in HALO | Meaning of the connection |
| --- | ---: | --- |
| GenAge Human, build 21 | 307 | A human gene is listed in the candidate catalogue. The record retains the publisher's reasons for inclusion, which can include findings from other species. |
| CellAge, build 3 | 949 | A human gene is associated with cellular senescence in a cited cell study. Each record retains the reported effect, senescence type, cancer-cell flag and PMID. |
| CellAge Expression Signatures, build 1 | 1,259 | Senescence transcriptomic signatures across human cell types (190 matched to HALO genes by exact NCBI Gene ID: 57 overexpressed, 133 underexpressed). |
| SenMayo in-vivo SASP panel, 2022 | 125 | Human in-vivo cellular senescence and SASP gene signature from Saul et al. (2022) with cellular state (83 secreted, 22 intracellular, 20 transmembrane), cross-linked to 33 HALO atlas genes and recognized across all 125 markers in `/enrich/`. |
| HAGR LongevityMap, build 3 | 550 | Strictly human longevity genetic association studies covering 182 HALO genes (86 with at least one significant human study), with study counts, populations and PMIDs. |
| BioGRID Multi-Validated Physical Interactions, 4.4.244 | 32,182 | Experimental records for 6,932 pairs of human gene products. Each retains its BioGRID identifier, PMID and experimental method. |
| SIGNOR Human Causal Signaling, 4.0 | 4,281 | Strictly human (`TAX_ID 9606`), PMID-cited directed causal records: 3,904 protein-to-protein records (2,545 directed pairs across 708 genes) and 377 chemical-to-protein records (325 compound-gene edges across 226 compounds). |
| HAGR DrugAge, build 5 | 3,423 | Curated model-organism lifespan assays across 1,046 compounds, cross-linked to 11 matched SIGNOR chemical modulators (16 edges) while kept separate from human protein regulation. |
| Open Targets Platform, 26.09 | 1,060 | All 1,060 HALO genes mapped to Ensembl targets with modality tractability (693 small-molecule, 477 antibody, 979 PROTAC), clinical-stage drugs (255 genes, 108 approved), DepMap essentiality (852 non-essential, 198 essential) and curated safety liabilities (203 genes). |
| Open Targets age-related disease proxies, 26.09 | 1,155 | Strictly human genetic (881) and clinical trial (327) target-disease links across 559 HALO genes and 12 canonical age-related diseases (Alzheimer, Parkinson, CAD, atherosclerosis, heart failure, T2D, IPF, osteoarthritis, osteoporosis, sarcopenia, CKD, AMD), excluding text-mining-only hits. |
| Open Targets / GTEx baseline organ expression, 26.09 | 1,058 | Adult human baseline median TPM across 10 canonical aging organ systems (brain, heart, vascular, lung, liver, kidney, muscle, adipose, immune, skin), classifying organ-specific (87), selective (69), ubiquitous (880) and low-baseline (22) target windows. |
| Open Targets / IMPC-MGI mouse knockouts, 26.09 | 891 | Strictly non-human mammalian knockout bridge separating viable adult KOs (501) from developmentally lethal KOs (390), extended lifespan models (9), premature aging/short life (213) and mortality/aging organ phenotypes (577). |
| Open Targets / ChEMBL clinical indications, 26.09 | 255 | Therapeutic-area trial precedence across all 255 clinical-stage HALO targets separating non-oncology approved/Phase 4 (116) and non-oncology Phase 1-3 (73) from oncology-only caution targets (56). |
| NCBI ClinVar gene-condition links, 2026-12 | 1,669 | Exact NCBI Gene ID human disease associations across 522 HALO genes from `gene_condition_source_id`. |
| Reactome, release 98 | 2,064 | Gene assignments to 178 pathways across 14 selected human processes. The pathway index retains the Reactome identifier and assignment code. |
| Reactome reaction assignments, release 98 | 3,031 | Links between 332 atlas genes and 903 reactions in the selected human diagrams. |

GenAge and CellAge supply **1,060 distinct human genes**. BioGRID adds physical interactions between 885 of those genes, joined by NCBI Gene ID. Assays can report binding, co-complex membership or other forms of physical association. The individual paper establishes the experimental context and any relevance to aging. [GenAge human genes](https://genomics.senescence.info/genes/human.html)  [CellAge](https://genomics.senescence.info/cells/)  [BioGRID evidence codes](https://wiki.thebiogrid.org/doku.php/experimental_systems)

Of the 1,060 genes, 328 have assignments in these selected Reactome pathways. A gene can occur in several pathways and in both a parent process and its subpathways. The remaining 732 are also accessible in the network and gene explorer. Each pathway record identifies its own diagram or the nearest one in its Reactome ancestry. Across the 57 diagrams, 1,248 reaction entries are searchable by reaction name or participant. [Reactome downloads](https://reactome.org/download-data)

Open **Reactions** to search across all diagrams by event ID, name, molecular role, CellAge senescence opposition or atlas gene. Across the 903 reactions with atlas gene assignments, 296 contain both senescence-inducing and senescence-inhibiting CellAge genes, ordered by BioGRID physical links between opposing members. For example, TERT has seven reaction assignments. Open “Biogenesis and assembly of the telomerase RNP” to see its inputs, then follow the assembled complex to its recruitment at the chromosome end. The links between steps use the same molecular participant drawn in the original diagram. [Reactome telomerase assembly record](https://reactome.org/content/detail/R-HSA-164616)

Bundled records have status `source_curated` and a null confidence field. A BioGRID pair has one symmetric `INTERACTS_WITH` relation containing all imported records for the pair. The order of endpoints follows NCBI Gene ID. Consumers can use the `symmetric` field in JSON, CSV and the relation metadata in other exports. GraphML also marks these links as undirected.

HALO checks each bundled file's SHA-256 digest and row count before importing it. The manifest records the release dates, archive URLs, checksums, citations and reuse terms. [Source manifest](data/sources/manifest.json)

## Download the graph

Download a machine-readable snapshot directly from GitHub Pages. The graph JSON includes the GenAge, CellAge and BioGRID entities, relations and source manifest. CSV has one line per source record and a 1-based `evidence_index` within each relation ID. The exporter also offers JSON-LD, GraphML, Cypher and Turtle. [Download JSON](https://bioassembly.github.io/halo/data/halo.json)  [Export page](https://bioassembly.github.io/halo/export/)

The pathway assignments are also available as a flat TSV with one row per NCBI Gene ID and Reactome pathway ID. Join `ncbi_gene_id` to the gene’s `ids.entrez` field in the graph JSON. Each pathway record offers the source SBGN-ML and a reaction JSON download with typed participant roles. [Pathway assignments (TSV)](https://bioassembly.github.io/halo/data/pathway-memberships.tsv)

The Export page also offers the complete reaction index, gene-to-reaction assignments and sixteen cross-source research tables (`cross-source.json`, `target-profiles.tsv`, `clinical-tractability.tsv`, `clinical-indications.tsv`, `age-disease-proxies.tsv`, `mouse-knockouts.tsv`, `tissue-expression.tsv`, `senmayo-sasp.tsv`, `causal-interactions.tsv`, `chemical-modulators.tsv`, `compound-hallmark-screen.tsv`, `feedback-loops.tsv`, `causal-paradoxes.tsv`, `opposing-reaction-pairs.tsv`, `senescence-gap-candidates.tsv`, `switchpoint-reactions.tsv` and `process-bridges.tsv`) directly from GitHub Pages. Each reaction occurrence carries its source diagram ID and reaction glyph. In the per-diagram JSON, `productUses` identifies the downstream reaction glyph and the participant glyph connecting the two steps.

For AI agents and local scripts, HALO includes a read-only stdio JSON-RPC Model Context Protocol (MCP) server backed by the same pinned files (`python -m backend.app.services.mcp`), exposing thirteen tools: `halo.search`, `halo.entity`, `halo.compare_genes`, `halo.enrich_genes`, `halo.enrich_signature`, `halo.targets`, `halo.target_dossier`, `halo.causal_cascade`, `halo.combo_cascade`, `halo.screen_compounds`, `halo.hallmark_crosstalk`, `halo.cross_source` and `halo.export`. Every static Pages snapshot also ships a FAIR **RO-Crate 1.1** descriptor (`ro-crate-metadata.json`) carrying SHA-256 digests and open-license metadata for all exported files, alongside ready-to-run Python, R and MCP scripts in [examples/](examples/README.md).

For a single gene pair, follow a paper’s assay count in the atlas or filter the pair's records by paper and experimental method. **Download assays (TSV)** includes every matching assay, its PMID, BioGRID ID, source release and the participant symbols in the order reported. In JSON-LD and Turtle, each public gene and relationship has a URL that opens its HALO record. [MTOR and RICTOR assays](https://bioassembly.github.io/halo/entity/?id=gene%3Amtor#record-biogrid-2475-253260)

## How HALO works

The workflow diagrams trace the pinned data releases through the graph build, GitHub Pages deployment and browser search. [Architecture and diagrams](docs/ARCHITECTURE.md#workflow-diagrams)

## Citation

Cite the HALO version you used and the relevant source datasets. [Citation metadata](CITATION.cff)  [Release history](CHANGELOG.md)

**APA 7**

```text
Bioassembly. (2026). HALO: Hallmarks of Aging Linked Ontology (Version 0.9.1) [Computer software]. https://github.com/bioassembly/halo/tree/v0.9.1
```

**BibTeX**

```bibtex
@software{bioassembly_halo,
  author = {{Bioassembly}},
  title = {{HALO: Hallmarks of Aging Linked Ontology}},
  year = {2026},
  version = {0.9.1},
  url = {https://github.com/bioassembly/halo/tree/v0.9.1}
}
```

## Data attribution

GenAge, CellAge, CellSignatures, LongevityMap and DrugAge are maintained by the Human Ageing Genomic Resources, Genomics of Ageing and Rejuvenation Lab. HALO maps their released tables into graph and cross-source records. Cite de Magalhães et al. (2024) for HAGR, Avelar et al. (2020) for CellAge and CellSignatures, Budovsky et al. (2013) for LongevityMap and Barardo et al. (2017) for DrugAge. [HAGR publication](https://doi.org/10.1093/nar/gkad927)  [CellAge publication](https://doi.org/10.1186/s13059-020-01990-9)  [LongevityMap publication](https://doi.org/10.18632/aging.100588)  [DrugAge publication](https://doi.org/10.1111/acel.12585)  [HAGR terms](https://genomics.senescence.info/legal.html)  [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/)

Cite Stark et al. (2006) for BioGRID and the individual publications supplied with the interaction records. [BioGRID publication](https://doi.org/10.1093/nar/gkj109)  [BioGRID data license](data/sources/biogrid-license.txt)

Cite Lo Surdo et al. (2023) for SIGNOR curated human causal signaling interactions. [SIGNOR publication](https://doi.org/10.1093/nar/gkac883)  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

Cite Ochoa et al. (2023) for Open Targets Platform clinical, tractability, DepMap essentiality and safety data, Landrum et al. (2020) for NCBI ClinVar human gene-condition records and Saul et al. (2022) for the SenMayo human in-vivo senescence and SASP signature. [Open Targets publication](https://doi.org/10.1093/nar/gkac1046)  [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)  [ClinVar publication](https://doi.org/10.1093/nar/gkz972)  [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)  [SenMayo publication](https://doi.org/10.1038/s41467-022-32552-1)  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Contributing and license

The source code is MIT-licensed. Bundled HAGR data uses the terms in the source manifest. Use GitHub Issues to report a source error, suggest a study, or request a feature. The contribution guide covers development and releases. [Issues](https://github.com/bioassembly/halo/issues)  [MIT license](LICENSE)  [Contribution guide](CONTRIBUTING.md)  [Dataset terms](data/sources/manifest.json)
