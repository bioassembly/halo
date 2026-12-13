# <img src="frontend/src/assets/halo.svg" width="36" height="36" alt=""> HALO

HALO (**Hallmarks of Aging Linked Ontology**) is an open web workbench and dataset for exploring human aging biology. It connects **1,060 human aging genes** across **24 verified public datasets**, letting you move from "what does this gene do in aging?" to "is there a safe, measurable drug or combination that targets it in humans?" with every claim linked to its original paper and database ID.

**[Open HALO in your browser](https://bioassembly.github.io/halo/)** | **[Read the plain-English Explorer's Guide](docs/GUIDE.md)** | **[Try an example gene: FOXO3](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3)**

> New to aging biology or bioinformatics? Start with the [HALO Explorer's Guide & Glossary](docs/GUIDE.md). It walks through every page with real examples and explains terms like senescence, SASP, LOEUF, plasma clocks, and causal signaling in everyday English.

---

## Start here: a 5-minute tour

You do not need to install anything to explore HALO. Try any of these on the live site:

1. **See the whole map of human aging ([Gene Atlas](https://bioassembly.github.io/halo/)):** The atlas opens colored by *Senescence effect*, and you can switch the `Color genes by` menu across 9 lenses (including *Clinical druggability*, *Blood plasma aging*, *DNA methylation clocks*, and *AlphaFold 3D structure*). Click any dot to open its zoomable, full-screenable 360-degree connection map alongside a structured gene summary card.
2. **Inspect a famous aging gene ([FOXO3](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3) or [BCL2L1](https://bioassembly.github.io/halo/entity/?id=gene%3Abcl2l1)):** Browse four clean tabs covering aging studies, causal signaling, clinical drugs and safety, and organ/single-cell expression (for example, notice how `BCL2L1` peaks in human platelets, explaining why navitoclax causes low platelets in clinical trials).
3. **Narrow 1,060 genes down to realistic drug targets ([Targets](https://bioassembly.github.io/halo/targets/)):** Filter for genes that have non-oncology clinical drugs, are non-essential in human cells, have zero safety flags, change in human blood plasma with age, and have no stopped clinical trials. Click any row to download a ready-to-read Markdown dossier.
4. **Test a drug or two-drug combination ([Signaling](https://bioassembly.github.io/halo/cascade/)):** Trace what happens 1 to 2 signaling steps downstream of `sirolimus` (rapamycin), see which feedback loops push back against it, and test a 2-drug stack such as `sirolimus + trametinib`.
5. **Analyze your own gene list or RNA-seq table ([Enrich](https://bioassembly.github.io/halo/enrich/)):** Paste a list of genes or load a `DESeq2` / `edgeR` / `Scanpy` CSV right in your browser (nothing is uploaded) to find aging pathways, SASP markers, and drugs predicted to reverse the signature.

Tip: Press **`Ctrl+K`** (or **`/`**) on any page to jump straight to any gene, drug, disease, or aging hallmark, or click **`? Guide`** in the footer for built-in walkthroughs.

---

## What each page does

| Page | Question it answers |
| --- | --- |
| **[Atlas (`/`)](https://bioassembly.github.io/halo/)** | How do all 1,060 human aging genes connect physically and causally, colored by senescence effect by default with 9 multi-omic overlays? |
| **[Gene profile (`/entity/`)](https://bioassembly.github.io/halo/entity/?id=gene%3Amtor)** | Everything HALO knows about one gene: aging studies, causal neighbors, drugs, trial failures, blood/mRNA/methylation trends, 3D structure, human cell types, and mouse knockouts. |
| **[Targets (`/targets/`)](https://bioassembly.github.io/halo/targets/)** | Which aging genes are actually safe, well-structured, blood-trackable, and druggable in humans? Includes a persistent **Shortlist** drawer and one-click Markdown target dossiers. |
| **[Signaling (`/cascade/`)](https://bioassembly.github.io/halo/cascade/)** | If I inhibit or activate a gene (or apply a drug or 2-drug stack), what shifts downstream across 1 to 2 curated signaling steps, and which feedback loops fight back? |
| **[Crosstalk (`/crosstalk/`)](https://bioassembly.github.io/halo/crosstalk/)** | How do the 14 aging processes talk to each other, where are the 225 signaling feedback loops, and which genes link aging hallmarks to 12 major age-related diseases? |
| **[Enrich (`/enrich/`)](https://bioassembly.github.io/halo/enrich/)** | Are my genes (or my Up + Down RNA-seq table) enriched for aging hallmarks, SenMayo SASP, or multi-omic aging markers, and which drugs reverse that pattern? |
| **[Reactions (`/reactions/`)](https://bioassembly.github.io/halo/reactions/) & Pathways tab** | Search 1,248 molecular reactions across 57 original Reactome biology diagrams (from the **Pathways** tab on Atlas) and find places where senescence-inducing and senescence-inhibiting genes collide. |
| **[Gene pairs (`/compare/`)](https://bioassembly.github.io/halo/compare/)** | Compare any two aging genes side by side: shared papers, direct or multi-hop causal paths, physical assays, and shared drugs. |
| **[Genes (`/explorer/`)](https://bioassembly.github.io/halo/explorer/), [Search (`/search/`)](https://bioassembly.github.io/halo/search/), [Coverage (`/dashboard/`)](https://bioassembly.github.io/halo/dashboard/)** | Browse the full gene directory, run full-text search across records, or audit dataset release versions and coverage counts. |
| **[Export (`/export/`)](https://bioassembly.github.io/halo/export/)** | Download the entire checksummed graph and all 26 flat research tables in TSV, JSON, JSON-LD, GraphML, Cypher, Turtle, and RO-Crate 1.1 format. |

---

## What data is inside

HALO combines **24 open-license datasets** (all SHA-256-checked against [data/sources/manifest.json](data/sources/manifest.json)) and keeps **human evidence strictly separated from animal models**:

- **Aging gene & cellular senescence lists:** GenAge Human (307 genes), CellAge (949 senescence records), CellAge Expression Signatures (1,259 signatures), SenMayo in-vivo SASP panel (125 markers), and HAGR LongevityMap (550 human genetic studies).
- **Protein networks & biochemical pathways:** Reactome release 98 (178 pathways, 57 original diagrams, 3,031 gene-to-reaction links), BioGRID physical interactions (32,182 assays across 6,932 pairs), and SIGNOR 4.0 directed human causal signaling (2,545 protein-to-protein pairs and 325 drug-to-protein edges across 226 compounds).
- **Five human aging omics layers:** Human causal aging genetics (Timmers 2020 SMR-HEIDI, McCartney 2021 epigenetic clock GWAS, Morseburg 2025 UK Biobank), human aging mRNA (Peters 2015 whole blood/brain + Yamamoto 2022 GTEx 27 tissues), human blood plasma proteomics (Oh 2023 + UK Biobank ProtAge), DNA methylation aging and mortality CpGs (Bernabeu 2023 + Horvath 2013), and UniProtKB + AlphaFold DB v6 3D protein structures.
- **Clinical drugs, safety & human cell types:** Open Targets 26.09 / ChEMBL drugs, indication scope, and mechanism direction, DepMap CRISPR essentiality, GTEx 10-organ expression, Human Protein Atlas 26.0 single-cell expression (155 primary human cell types), ClinicalTrials.gov v2 aging trial outcomes and stop reasons, Open Targets links to 12 age-related diseases, and NCBI ClinVar.
- **Strictly separated non-human models:** IMPC/MGI mouse knockouts (891 genes, distinguishing viable vs. lethal knockouts), HAGR DrugAge build 5 including NIH/NIA Interventions Testing Program (ITP) multi-site mouse trials (54 compounds, 164 cohorts), and HAGR GenDR dietary restriction orthologs (36 genes).

For plain-English explanations of what each dataset measures and how to interpret it, see [docs/GUIDE.md](docs/GUIDE.md#all-24-data-sources-in-plain-english).

---

## Run HALO yourself

### 1. Browse online (zero setup)
Open **[https://bioassembly.github.io/halo/](https://bioassembly.github.io/halo/)**. Every interactive tool works directly in the browser from the static snapshot.

### 2. Query from Python or the command line (`halo-aging`)
HALO includes a zero-dependency Python package and CLI that reads either a local build or the live GitHub Pages snapshot:

```bash
pip install -e .

# See dataset counts and coverage
halo-aging summary

# Inspect one human aging gene across all layers
halo-aging gene FOXO3

# Find non-oncology, non-essential, zero-safety-flag, plasma-aligned targets
halo-aging query --non-oncology --non-essential --zero-safety --plasma-aligned --no-trial-failures

# Preview any of the 26 exported TSV tables (such as NIA ITP mouse lifespan outcomes)
halo-aging table nia-itp-outcomes --limit 10
```

See [examples/README.md](examples/README.md) for copy-paste Python, base-R, and AI agent scripts.

### 3. Run the local web app + FastAPI server
Requires Python 3.11+ and Node.js 20+:

```bash
make run
```

Then open `http://127.0.0.1:8000`. Run `make pages` to build the static GitHub Pages bundle (`frontend/pages-dist/`), or `make test` to run manifest checksums, backend tests, TypeScript checks, and browser smoke tests.

### 4. Connect an AI agent (MCP server)
HALO ships a read-only stdio Model Context Protocol (MCP) server exposing 13 deterministic, citation-backed tools (`halo.search`, `halo.entity`, `halo.compare_genes`, `halo.enrich_genes`, `halo.enrich_signature`, `halo.targets`, `halo.target_dossier`, `halo.causal_cascade`, `halo.combo_cascade`, `halo.screen_compounds`, `halo.hallmark_crosstalk`, `halo.cross_source`, `halo.export`):

```bash
.venv/bin/python -m backend.app.services.mcp
# or, after pip install -e .:
halo-mcp
```

---

## Documentation map

| Document | Best for |
| --- | --- |
| **[docs/GUIDE.md](docs/GUIDE.md)** | First-time readers: plain-English tour of every page, glossary of biology/bioinformatics terms, and full dataset guide. |
| **[docs/README.md](docs/README.md)** | Index of every file in `docs/` (separating current guides from historical planning drafts). |
| **[docs/04-validation-benchmark.md](docs/04-validation-benchmark.md)** | Reproducible scientific evaluation: how HALO narrows 1,060 genes to 5 Tier-1 candidates, NIA ITP ground truth, and why blood mRNA and plasma protein disagree on 57.5% of genes. |
| **[docs/03-competitive-landscape.md](docs/03-competitive-landscape.md)** | How HALO compares to Open Targets, GenAge/CellAge, Open Genes, Reactome, and STRING. |
| **[docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)** | How the data pipeline, static site, FastAPI server, Python client, and MCP server fit together. |
| **[docs/graph-design.md](docs/graph-design.md)** | Detailed technical specification of the graph schema, identifiers, and evidence model. |
| **[docs/DEPLOY.md](docs/DEPLOY.md)** | Local server configuration, Docker setup, and SQLite backups. |

---

## Citation

Cite the HALO version you used and the relevant source datasets. [Citation metadata](CITATION.cff) | [Release history](CHANGELOG.md)

**APA 7**

```text
Bioassembly. (2026). HALO: Hallmarks of Aging Linked Ontology (Version 1.0.0) [Computer software]. https://github.com/bioassembly/halo/tree/v1.0.0
```

**BibTeX**

```bibtex
@software{bioassembly_halo,
  author = {{Bioassembly}},
  title = {{HALO: Hallmarks of Aging Linked Ontology}},
  year = {2026},
  version = {1.0.0},
  url = {https://github.com/bioassembly/halo/tree/v1.0.0}
}
```

### Source dataset citations

Please also cite the upstream datasets relevant to your analysis (each record keeps its release date, license, and PMIDs in [data/sources/manifest.json](data/sources/manifest.json)):

- **[GenAge](https://genomics.senescence.info/genes/human.html):** de Magalhaes and Toren (2024), [doi:10.1093/nar/gkad927](https://doi.org/10.1093/nar/gkad927)
- **[CellAge](https://genomics.senescence.info/cells/):** Avelar et al. (2020), [doi:10.1186/s13059-020-01990-9](https://doi.org/10.1186/s13059-020-01990-9)
- **[SenMayo](https://www.nature.com/articles/s41467-022-32552-1):** Saul et al. (2022), [doi:10.1038/s41467-022-32552-1](https://doi.org/10.1038/s41467-022-32552-1)
- **[BioGRID](https://thebiogrid.org/):** Oughtred et al. (2021), [doi:10.1002/pro.3978](https://doi.org/10.1002/pro.3978)
- **[SIGNOR](https://signor.uniroma2.it/):** Lo Surdo et al. (2023), [doi:10.1093/nar/gkac883](https://doi.org/10.1093/nar/gkac883)
- **[Reactome](https://reactome.org/):** Milacic et al. (2024), [doi:10.1093/nar/gkad1025](https://doi.org/10.1093/nar/gkad1025)
- **[DrugAge](https://genomics.senescence.info/drugs/):** Barardo et al. (2017), [doi:10.1111/acel.12585](https://doi.org/10.1111/acel.12585)
- **[LongevityMap](https://genomics.senescence.info/longevity/):** Budovsky et al. (2013), [doi:10.1016/j.tig.2013.08.003](https://doi.org/10.1016/j.tig.2013.08.003)
- **[GenDR](https://genomics.senescence.info/diet/):** Wuttke et al. (2012), [doi:10.1371/journal.pgen.1002834](https://doi.org/10.1371/journal.pgen.1002834)
- **[Open Targets Platform](https://platform.opentargets.org/):** Ochoa et al. (2023), [doi:10.1093/nar/gkac1046](https://doi.org/10.1093/nar/gkac1046)
- **[Human Protein Atlas (single-cell expression)](https://www.proteinatlas.org/humanproteome/single+cell+type):** Uhlen et al. (2015), [doi:10.1126/science.1260419](https://doi.org/10.1126/science.1260419); Karlsson et al. (2021), [doi:10.1126/sciadv.abh2169](https://doi.org/10.1126/sciadv.abh2169)
- **[UniProtKB](https://www.uniprot.org/) and [AlphaFold DB](https://alphafold.ebi.ac.uk/):** UniProt Consortium (2025), [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010); Varadi et al. (2024), [doi:10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011)
- **Human aging transcriptomics:** Peters et al. (2015), [doi:10.1038/ncomms9570](https://doi.org/10.1038/ncomms9570); Yamamoto et al. (2022), [doi:10.1038/s41467-022-33509-0](https://doi.org/10.1038/s41467-022-33509-0)
- **Human DNA methylation aging:** Bernabeu et al. (2023), [doi:10.1186/s13073-023-01161-y](https://doi.org/10.1186/s13073-023-01161-y); Horvath (2013), [doi:10.1186/gb-2013-14-10-r115](https://doi.org/10.1186/gb-2013-14-10-r115)
- **Plasma proteomic aging biomarkers:** Oh et al. (2023), [doi:10.1038/s41586-023-06802-1](https://doi.org/10.1038/s41586-023-06802-1); Argentieri et al. (2024), [doi:10.1038/s41591-024-03164-7](https://doi.org/10.1038/s41591-024-03164-7)
- **Causal aging genetics:** Timmers et al. (2020), [doi:10.1038/s41467-020-17312-3](https://doi.org/10.1038/s41467-020-17312-3); McCartney et al. (2021), [doi:10.1186/s13059-021-02398-9](https://doi.org/10.1186/s13059-021-02398-9); Morseburg et al. (2025), [doi:10.1038/s41514-025-00205-4](https://doi.org/10.1038/s41514-025-00205-4)
- **[ClinicalTrials.gov](https://clinicaltrials.gov/):** U.S. National Library of Medicine ClinicalTrials.gov registry and REST API v2
- **[ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/):** Landrum et al. (2020), [doi:10.1093/nar/gkz972](https://doi.org/10.1093/nar/gkz972)

---

## Contributing and license

Developed by [Shiddharta Arya Anggoro Cen](https://www.linkedin.com/in/shiddharta-arya-anggoro-cen-8b3931317/) (Bioassembly). Pull requests and issue reports are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md) and [docs/legal/RUO.md](docs/legal/RUO.md).

- **HALO source code:** MIT License ([LICENSE](LICENSE))
- **HAGR datasets (GenAge, CellAge, DrugAge, LongevityMap, GenDR):** CC BY 3.0
- **BioGRID:** MIT License
- **SIGNOR, Human Protein Atlas, AlphaFold DB, and human aging omics studies:** CC BY 4.0
- **Open Targets and Reactome:** CC0 1.0
- **ClinicalTrials.gov and ClinVar:** Public domain

Full license metadata and SHA-256 checksums for every bundled release are listed in [data/sources/manifest.json](data/sources/manifest.json).
