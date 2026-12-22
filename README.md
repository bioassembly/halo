# <img src="frontend/src/assets/halo.svg" width="36" height="36" alt=""> HALO

HALO (**Hallmarks of Aging Linked Ontology**) is an open web workbench and dataset for exploring human aging biology across both **human DNA / gene therapy** and **clinical drugs**. It connects **1,060 human aging genes** across **52 verified public datasets**, letting you move from "what does this gene do in aging?" to "can we edit, boost, silence, or safely drug it in humans?" with every claim linked to its original paper and database ID.

**[Open HALO in your browser](https://bioassembly.github.io/halo/)** | **[Read the plain-English Explorer's Guide](docs/GUIDE.md)** | **[Try an example gene: FOXO3](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3)**

> New to aging biology or bioinformatics? Start with the [HALO Explorer's Guide & Glossary](docs/GUIDE.md). It walks through every page with real examples and explains terms like senescence, SASP, LOEUF, plasma clocks, and causal signaling in everyday English.

---

## Start here: a 5-minute tour

You do not need to install anything to explore HALO. Try any of these on the live site:

1. **See the whole map of human aging ([Gene Atlas](https://bioassembly.github.io/halo/)):** The atlas opens colored by *Senescence effect*, and you can switch the `Color genes by` menu across 13 lenses (including *In-vivo single-cell senescence (SenePy 2025)*, *Nonlinear aging waves (Age 44 & 60, Shen 2024)*, *Clinical druggability*, *Blood plasma aging*, *Cross-organ aging*, *Human exercise & OSKM reprogramming*, *DNA methylation clocks*, and *AlphaFold 3D structure*). Click any dot to open its zoomable, full-screenable 360-degree connection map alongside a structured gene summary card.
2. **Inspect and risk-check a famous aging gene ([FOXO3](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3) or [BCL2L1](https://bioassembly.github.io/halo/entity/?id=gene%3Abcl2l1#risk-check)):** Browse five clean tabs covering aging studies, causal signaling, clinical drugs and safety, organ/single-cell expression, and HALO's deterministic **10-point Target Risk Check & Trial Blueprint** (for example, catching `BCL2L1` platelet toxicity at 476.1 nCPM, human `Age*Sex` dimorphism, and empirical CRISPRi knockdown readouts).
3. **Narrow 1,060 genes down to realistic drug targets ([Targets](https://bioassembly.github.io/halo/targets/)):** Filter for genes that have non-oncology clinical drugs, UK Biobank cis-pQTL Mendelian randomization instruments, empirical Replogle 2022 CRISPRi knockdown profiles, zero safety flags, blood plasma biomarkers, and no stopped clinical trials. Click any row to preview its risk-check verdict or download a Markdown dossier.
4. **Simulate any of 653 clinical drugs or audit a two-drug combination ([Signaling](https://bioassembly.github.io/halo/cascade/)):** Trace 1 to 2 signaling steps downstream of any curated SIGNOR modulator or Open Targets/ChEMBL clinical drug (such as `sirolimus`, `ANAKINRA`, or `BEMPEDOIC ACID`), compare against empirical human CRISPRi knockdowns, and run a **Combination Safety & Toxicity Overlap Audit** on pairs like `Navitoclax + Dasatinib-like` or `Anakinra + Rapamycin`.
5. **Explore organ aging, cross-organ drug balance, sex dimorphism, and translational case studies ([Organs](https://bioassembly.github.io/halo/organs/)):** Compare aging biology across 10 human organs, solve cross-organ LINCS L1000 drug trade-offs and optimal 2-drug clinical regimens with MetaMEx human exercise/disuse, B3DB BBB permeability, and 3-pillar safety checks, inspect 196 human `Age*Sex` dimorphic plasma proteins (UKB-PPP N=54,219) strictly separated from 54 non-human NIA ITP mouse cohorts, and launch 8 reproducible one-click case studies.
6. **Analyze your own gene list or RNA-seq table ([Enrich](https://bioassembly.github.io/halo/enrich/)):** Paste a list of genes or load a `DESeq2` / `edgeR` / `Scanpy` CSV right in your browser (nothing is uploaded) to find aging pathways, SASP markers, UKB cis-pQTL / CRISPRi overlaps, and drugs predicted to reverse the signature.

Tip: Press **`Ctrl+K`** (or **`/`**) on any page to jump straight to any gene, drug, disease, or aging hallmark, or click **`? Guide`** in the footer for built-in walkthroughs.

---

## What each page does

| Page | Question it answers |
| --- | --- |
| **[Atlas (`/`)](https://bioassembly.github.io/halo/)** | How do all 1,060 human aging genes connect physically and causally, colored by senescence effect by default with 13 multi-omic, single-cell senescence, Age-44/60 wave, cross-organ, and human-intervention overlays? |
| **[Gene profile (`/entity/`)](https://bioassembly.github.io/halo/entity/?id=gene%3Amtor)** | Five-tab gene dossier: aging studies, causal neighbors, drugs and trial failures, multi-omic/CRISPRi/single-cell expression, and a deterministic 10-point **Risk check** with wet-lab / trial blueprint. |
| **[Targets (`/targets/`)](https://bioassembly.github.io/halo/targets/)** | Filter all 1,060 genes across all 52 datasets, or switch to the **Discovery frontier: solve aging** tab separating Track 1 ready-to-trial repurposing targets from Track 2 un-drugged novel-drug frontier targets with recommended modalities, PD biomarkers, a 14-hallmark coverage gap map, and 1-click Markdown Discovery Briefs. Includes a persistent **Shortlist** drawer and clickable Drug Scorecard links. |
| **[DNA (`/dna/`)](https://bioassembly.github.io/halo/dna/)** | Explore GRCh38 coding sizes and AAV capacity (917/1,060 single-AAV), DNA repair crews & 35 premature-aging syndromes, normal-tissue somatic mutations & UKB mtDNA genetics, 27 consensus human cell-reset genes & methylation clocks, and comparative mammal longevity (15 to 61 species). |
| **[Signaling (`/cascade/`)](https://bioassembly.github.io/halo/cascade/)** | Simulate 1-to-2-hop signaling paths for any gene, 226 SIGNOR modulators, or 653 ChEMBL clinical drugs, cross-check against Replogle 2022 CRISPRi, NIH LINCS L1000 mRNA, and MetaMEx human muscle exercise/disuse, inspect 10-organ GTEx v8 aging trade-offs, run a **3-Pillar Combination Safety Audit** (HPA single-cell, FDA FAERS, ClinPGx PK/ADME), and download a Markdown combination dossier. |
| **[Crosstalk (`/crosstalk/`)](https://bioassembly.github.io/halo/crosstalk/)** | How do the 14 aging processes talk to each other, where are the 225 signaling feedback loops, and which genes link aging hallmarks to 12 major age-related diseases? |
| **[Organs (`/organs/`)](https://bioassembly.github.io/halo/organs/)** | Compare aging targets, GTEx v8 age-decade Up/Down signatures, and Oh 2023 + **Wang 2026 multi-ancestry (UKB/CKB/NHS, N=48,393)** organ plasma clocks across 10 human organs, inspect or **compare any two drugs head-to-head** inside the **Unified Human Translational Drug Scorecard** (targets, CHIP/HPA safety, FDA FAERS, ClinPGx PK/ADME, B3DB BBB, Smer-Barreto 2023 senolytic ground truth, 10-organ LINCS balance, MetaMEx muscle, and separated NIA ITP mice) with 1-click Markdown dossiers, solve cross-organ trade-offs and **Optimal 2-drug clinical regimens**, contrast 196 human `Age*Sex` dimorphic plasma proteins against NIA ITP mice, and run 8 translational case studies. |
| **[Enrich (`/enrich/`)](https://bioassembly.github.io/halo/enrich/)** | Are my genes (or my Up + Down RNA-seq table) enriched for aging hallmarks, SenMayo SASP, or multi-omic/pQTL/CRISPRi aging markers, and which clinical or DrugAge compounds reverse that pattern in SIGNOR signaling and NIH LINCS L1000 human mRNA? |
| **[Reactions (`/reactions/`)](https://bioassembly.github.io/halo/reactions/) & Pathways tab** | Search 1,248 molecular reactions across 57 original Reactome biology diagrams (from the **Pathways** tab on Atlas) and find places where senescence-inducing and senescence-inhibiting genes collide. |
| **[Gene pairs (`/compare/`)](https://bioassembly.github.io/halo/compare/)** | Compare any two aging genes side by side: shared papers, direct or multi-hop causal paths, physical assays, and shared drugs. |
| **[Genes (`/explorer/`)](https://bioassembly.github.io/halo/explorer/), [Search (`/search/`)](https://bioassembly.github.io/halo/search/), [Coverage (`/dashboard/`)](https://bioassembly.github.io/halo/dashboard/)** | Browse the full gene directory, run full-text search across records, or audit dataset release versions and coverage counts. |
| **[Export (`/export/`)](https://bioassembly.github.io/halo/export/)** | Download the entire checksummed graph and all 55 flat research tables in TSV, JSON, JSON-LD, GraphML, Cypher, Turtle, and RO-Crate 1.1 format. |

---

## What data is inside

HALO combines **55 open-license datasets** (all SHA-256-checked against [data/sources/manifest.json](data/sources/manifest.json)) and keeps **human evidence strictly separated from animal models**:

- **Aging gene & cellular senescence lists:** GenAge Human (307 genes), CellAge (949 senescence records), CellAge Expression Signatures (1,259 signatures), SenMayo in-vivo SASP panel (125 markers), **Basisty et al. (2020 PLOS Biology, CC0 1.0) SASP Atlas proteomic secretome & exosome cargo** (241 HALO genes: 205 upregulated, 44 core soluble SASP across IR/RAS/ATV, 31 exosome SASP cargo upregulated), **SenePy 2025 in-vivo human single-cell cellular senescence** (876 HALO genes across 45 primary human organ cell types; 72 Universal Human SenePy genes, 178 hippocampus senescent), and HAGR LongevityMap (550 human genetic studies).
- **Protein networks, biochemical pathways & empirical human perturbations:** Reactome release 98 (178 pathways, 57 original diagrams, 3,031 gene-to-reaction links), BioGRID physical interactions (32,182 assays across 6,932 pairs), SIGNOR 4.0 directed human causal signaling (2,545 protein-to-protein pairs and 325 drug-to-protein edges across 226 compounds), **Replogle 2022 genome-scale human CRISPRi Perturb-seq** (793 HALO aging genes knocked down across diploid non-cancer RPE1 and genome-wide K562 cells, with empirical SenMayo SASP shifts and 1-hop SIGNOR concordance), and **NIH LINCS L1000 human small-molecule perturbation signatures** (587 HALO clinical drugs, SIGNOR modulators, and DrugAge geroprotectors with measured human mRNA reversal, SenMayo SASP suppression, and 10-organ GTEx trade-offs).
- **Human aging omics, cross-tissue trajectories & population genetics:** Human causal aging genetics (Timmers 2020 SMR-HEIDI, McCartney 2021 epigenetic clock GWAS, Morseburg 2025 UK Biobank), **Codd et al. (2021 Nature Genetics) UK Biobank leukocyte telomere length genetics** (N=472,174; 31 HALO genes, 26 fine-mapped causal loci, 8 rare-LoF exome burden genes separating cancer-lengthening vs. attrition-CAD/fibrosis risk), **UK Biobank Pharma Proteomics Project (Sun 2023 Nature, N=54,219)** (266 proteins, 178 primary cis-pQTL MR instruments, 94 GTEx tissue eQTL colocalizations, 196 human `Age*Sex` sex-dimorphic aging proteins), **NIH GTEx v8 cross-tissue aging DEGs** (559 organ-gene age-decade directional records across all 10 organs, flagging 72 cross-organ discordant genes), **Gabitto et al. (2024 Nature Neuroscience) SEA-AD aged human brain vulnerable neurons** (384 HALO genes: 68 dual Sst+Pvalb enriched, 43 dual depleted, 4 microglia plaque-induced, 15 interferon-stimulated, 12 AD GWAS), **Kedlian et al. (2024 Nature Aging) human skeletal muscle single-cell aging atlas** (605 HALO genes across 524 scRNA and 341 snRNA cell-type shifts: 119 MuSC stem cells, 217 myofibers, 56 NMJ/MTJ/Schwann), **Read et al. (2024 Communications Biology) human heart snRNA + snATAC aging atlas** (238 HALO genes across primary, 6-study meta-analysis, and chromatin TF motifs; 98.3% missed by GTEx bulk Heart), **Whytock et al. (2024 Aging Cell) human white adipose snRNA aging atlas** (191 HALO genes across 6 clusters; 97.9% missed by GTEx bulk Adipose), **Sole-Boldo et al. (2020 Communications Biology) human dermal fibroblast scRNA aging atlas** (137 HALO genes across 4 subpopulations; 94.9% missed by GTEx bulk Skin; 6-organ single-cell coverage = 842/1,060 = 79.4%), **Li et al. (2025 Nature Aging) single-cell human immune aging clocks** (206 HALO genes across 5 circulating immune lineages `B`, `NK`, `MONO`, `CD8T`, `CD4T`, flagging 21 lineage-divergent genes including `MIF` and `CCND3`), **Shen et al. (2024 Nature Aging) nonlinear multi-omic aging waves** (668 HALO genes across Age ~44 Crest 1 [469] and Age ~60 Crest 2 [280] waves and age-60 rapid-rise/drop trajectory clusters), **SWISS100 human centenarian plasma proteome (Delhaes et al. 2026 Aging Cell)** (78 HALO proteins separating 22 youth-preserved centenarian proteins including `IL1A`, `IL1RN`, and `DPP4` from 39 universal geriatric aging markers), human aging mRNA (Peters 2015 whole blood/brain + Yamamoto 2022 GTEx 27 tissues), human blood plasma proteomics (Oh 2023 + UK Biobank ProtAge + **Wang et al. 2026 Nature Aging multi-ancestry organ clocks across UKB, CKB, and NHS, N=48,393**: 284 mapped proteins, 29 clock proteins including 15 organ-specific and 19 three-continent PC1 loadings), DNA methylation aging and mortality CpGs (Bernabeu 2023 + Horvath 2013), and UniProtKB + AlphaFold DB v6 3D protein structures.
- **Clinical drugs, pharmacovigilance, BBB permeability, CHIP guard, safety & human cell types:** Open Targets 26.09 / ChEMBL drugs (653 directional clinical drugs, 314 non-oncology), indication scope, and mechanism direction, **Open Targets 26.09 / FDA FAERS drug pharmacovigilance** (1,117 HALO compounds: 31 market withdrawals, 133 FDA Black-Box Warnings, 484 drugs with FDA FAERS post-marketing adverse-event signals, 136 ClinPGx drugs), **B3DB experimental blood-brain barrier permeability** (285 HALO compounds: 132 BBB+ CNS-penetrant vs. 153 BBB- peripherally restricted, 71 with numerical logBB), **Smer-Barreto et al. (2023 Nature Communications) experimental senolytic ground truth** (280 HALO compounds: 13 peer-reviewed experimental senolytics, 8 patent-claimed senolytics, and 259 screened negatives), **Kar et al. (2022 Nature Genetics) UK Biobank clonal hematopoiesis (CHIP) somatic & germline guard** (29 HALO genes across N=200,453 participants: 16 somatic drivers including `DNMT3A`, `PPM1D`, `TP53`, `ATM` plus prioritized germline loci `TERT`, `PARP1`, `CCND3`), DepMap CRISPR essentiality, GTEx 10-organ expression, Human Protein Atlas 26.0 single-cell expression (155 primary human cell types), ClinicalTrials.gov v2 aging trial outcomes and stop reasons, Open Targets links to 12 age-related diseases, and NCBI ClinVar.
- **Human interventional benchmarks (exercise, disuse, and partial reprogramming):** **MetaMEx (Pillon et al. 2020, Nature Communications, CC BY 4.0)** random-effects meta-analysis across 66 human skeletal-muscle clinical trials (1,052 HALO genes across chronic resistance/endurance training, acute exercise, and physical inactivity/bed-rest disuse, flagging 107 exercise-mimetic vs. 83 disuse-mimetic LINCS L1000 drugs) and **Gill et al. (2022, eLife, CC BY 4.0)** human fibroblast Maturation Phase Transient Reprogramming (OSKM) gene states (254 HALO genes).
- **Human DNA source-code, locus tracks, edit chemistry, repair crews, 6-tissue somatic clones, mtDNA & cell reset:** **Ensembl & RefSeq GRCh38 + Reactome 98 + ClinVar DNA architecture & exon loci** (1,060/1,060 genes mapped to canonical exons [avg 12.7/gene], TSS, and AAV size tiers [917 single-AAV <=3.3 kb]; 58,265 ClinVar >=1-star pathogenic variants classified by ABE/CBE/prime edit chemistry across 480 genes [435 base-editable]; 110 locus-verified GRCh38 LongevityMap alleles; 535 GRCh38 Horvath/Bernabeu aging and mortality CpGs [163 within +-2 kb promoters]; 99 DNA repair crew, 69 chromatin, 29 telomere, 18 mitochondrial biogenesis, 35 progeroid genes), **Chong et al. (2022 *eLife*, N=395,781) & Gupta et al. (2023 *Nature*, N=295,150)** nuclear genetic control of human mitochondrial DNA (65 HALO genes led by `SAMHD1`), **Pan-tissue normal aging human somatic clonal selection across 6 CC BY 4.0 tissues** (Blood CHIP/HSCs **Kar 2022 + Lawson 2025**, Oral epithelium **Lawson 2025**, Esophagus **Abby 2023**, Stomach lining **Coorens 2025**, Bladder urothelium **Calvet 2025**, Male germline/sperm **Neville 2025**: 72 HALO genes, 30 multi-tissue drivers led by `ARID1A`, `PPM1D`, `TP53`), and **Sarkar et al. (2020 *Nature Communications*)** transient non-integrative OSKMLN mRNA cell reset in aged human fibroblasts & endothelial cells (128 HALO genes, 27 consensus genes confirmed in both Sarkar 2020 and Gill 2022).
- **Strictly separated non-human models & comparative genomics:** IMPC/MGI mouse knockouts (891 genes, distinguishing viable vs. lethal knockouts), HAGR DrugAge build 5 including NIH/NIA Interventions Testing Program (ITP) multi-site mouse trials (54 compounds, 164 cohorts), HAGR GenDR dietary restriction orthologs (36 genes), **Cagan et al. (2022 *Nature*)** 15-mammal somatic DNA mutation rate scaling (Human 47.1/yr vs. Mouse 796.4/yr), and **Kowalczyk et al. (2020 *eLife*)** 61-mammal longevity DNA evolutionary constraint and adaptation (146 HALO genes).

For plain-English explanations of what each dataset measures and how to interpret it, see [docs/GUIDE.md](docs/GUIDE.md#4-all-55-data-sources-in-plain-english).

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

# Run HALO's 10-point target risk check & wet-lab / trial blueprint
halo-aging risk-check BCL2L1 --action inhibit

# Find non-oncology, non-essential, zero-safety-flag, plasma-aligned targets (or filter by cis-pQTL / Perturb-seq)
halo-aging query --non-oncology --non-essential --zero-safety --plasma-aligned --no-trial-failures
halo-aging query --pqtl cis_pqtl --non-oncology

# Balance cross-organ drug trade-offs, solve optimal 2-drug clinical regimens, inspect or compare drugs head-to-head
halo-aging organ-balance --anchor dexamethasone --clinical-only
halo-aging regimens --goal whole_body --limit 5
halo-aging drug rapamycin --markdown
halo-aging drug-compare rapamycin metformin --markdown

# Solve Track 1 repurposing vs Track 2 un-drugged novel-drug aging discovery frontier
halo-aging frontier --min-lines 3 --markdown

# Query HALO DNA & genome evidence profiles
halo-aging dna --aav-fit single_aav --dna-crew any_repair --markdown

# Preview any of the 58 exported TSV tables (including gene-dna-architecture, gene-exon-loci, dna-variants-and-cpgs, pan-tissue-somatic-clones, mtdna-genetics, somatic-tissue-mutations, mammal-somatic-rates, transient-reprogramming, and mammal-longevity-evolution)
halo-aging table ukb-pqtl-proteomics --limit 10
```

See [examples/README.md](examples/README.md) for copy-paste Python, base-R, and AI agent scripts.

### 3. Run the local web app + FastAPI server
Requires Python 3.11+ and Node.js 20+:

```bash
make run
```

Then open `http://127.0.0.1:8000`. Run `make pages` to build the static GitHub Pages bundle (`frontend/pages-dist/`), or `make test` to run manifest checksums, backend tests, TypeScript checks, and browser smoke tests.

### 4. Connect an AI agent (MCP server)
HALO ships a read-only stdio Model Context Protocol (MCP) server exposing 21 deterministic, citation-backed tools (`halo.search`, `halo.entity`, `halo.compare_genes`, `halo.enrich_genes`, `halo.enrich_signature`, `halo.targets`, `halo.target_dossier`, `halo.stress_test`, `halo.causal_cascade`, `halo.combo_cascade`, `halo.screen_compounds`, `halo.hallmark_crosstalk`, `halo.organ_drug_balance`, `halo.optimize_regimen`, `halo.drug_scorecard`, `halo.compare_drugs`, `halo.discovery_frontier`, `halo.dna_planner`, `halo.dna_locus`, `halo.cross_source`, `halo.export`):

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
Bioassembly. (2026). HALO: Hallmarks of Aging Linked Ontology (Version 1.5.0) [Computer software]. https://github.com/bioassembly/halo/tree/v1.5.0
```

**BibTeX**

```bibtex
@software{bioassembly_halo,
  author = {{Bioassembly}},
  title = {{HALO: Hallmarks of Aging Linked Ontology}},
  year = {2026},
  version = {1.5.0},
  url = {https://github.com/bioassembly/halo/tree/v1.5.0}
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
- **UK Biobank Pharma Proteomics Project (cis-pQTLs, GTEx colocalization, human Age*Sex):** Sun et al. (2023), [doi:10.1038/s41586-023-06592-6](https://doi.org/10.1038/s41586-023-06592-6)
- **Empirical human CRISPRi Perturb-seq (RPE1 and K562):** Replogle et al. (2022), [doi:10.1016/j.cell.2022.05.013](https://doi.org/10.1016/j.cell.2022.05.013); dataset [doi:10.25452/figshare.plus.20029387](https://doi.org/10.25452/figshare.plus.20029387)
- **Cross-tissue human aging DEGs (NIH GTEx v8, 10 organs):** GTEx Consortium (2020), [doi:10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776); Xie et al. (2021), [doi:10.1002/cpz1.90](https://doi.org/10.1002/cpz1.90)
- **Empirical human small-molecule perturbation signatures (NIH LINCS L1000 / GEO GSE92742):** Subramanian et al. (2017), [doi:10.1016/j.cell.2017.10.049](https://doi.org/10.1016/j.cell.2017.10.049); Evangelista et al. (2022), [doi:10.1093/nar/gkac328](https://doi.org/10.1093/nar/gkac328)
- **Human skeletal-muscle exercise & physical inactivity meta-analysis (MetaMEx):** Pillon et al. (2020), [doi:10.1038/s41467-019-13869-w](https://doi.org/10.1038/s41467-019-13869-w)
- **Human fibroblast OSKM partial reprogramming (MPTR):** Gill et al. (2022), [doi:10.7554/eLife.71624](https://doi.org/10.7554/eLife.71624)
- **In-vivo human single-cell cellular senescence (SenePy):** Sanborn et al. (2025), [doi:10.1038/s41467-025-57047-7](https://doi.org/10.1038/s41467-025-57047-7)
- **Experimental blood-brain barrier permeability (B3DB):** Meng et al. (2021), [doi:10.1038/s41597-021-01069-5](https://doi.org/10.1038/s41597-021-01069-5)
- **Single-cell human immune aging clocks:** Li et al. (2025), [doi:10.1038/s43587-025-00819-z](https://doi.org/10.1038/s43587-025-00819-z)
- **Nonlinear human multi-omic aging waves (Age ~44 & ~60):** Shen et al. (2024), [doi:10.1038/s43587-024-00692-2](https://doi.org/10.1038/s43587-024-00692-2)
- **Human centenarian plasma proteome (SWISS100):** Delhaes et al. (2026), [doi:10.1111/acel.70409](https://doi.org/10.1111/acel.70409); Zenodo dataset [doi:10.5281/zenodo.18403090](https://doi.org/10.5281/zenodo.18403090)
- **Human clonal hematopoiesis (CHIP, UK Biobank N=200,453):** Kar et al. (2022), [doi:10.1038/s41588-022-01121-z](https://doi.org/10.1038/s41588-022-01121-z)
- **Experimental senolytic compound ground truth:** Smer-Barreto et al. (2023), [doi:10.1038/s41467-023-39120-1](https://doi.org/10.1038/s41467-023-39120-1); Zenodo dataset [doi:10.5281/zenodo.7870357](https://doi.org/10.5281/zenodo.7870357)
- **Multi-ancestry organ proteomic aging clocks (UKB, CKB, NHS; N=48,393):** Wang et al. (2026), [doi:10.1038/s43587-025-01016-8](https://doi.org/10.1038/s43587-025-01016-8)
- **Human leukocyte telomere length genetics (UKB N=472,174):** Codd et al. (2021), [doi:10.1038/s41588-021-00944-6](https://doi.org/10.1038/s41588-021-00944-6)
- **Human single-cell organ aging atlases (Muscle, Brain, Heart, Adipose, Skin):** Kedlian et al. (2024), [doi:10.1038/s43587-024-00613-3](https://doi.org/10.1038/s43587-024-00613-3); Gabitto et al. (2024), [doi:10.1038/s41593-024-01774-5](https://doi.org/10.1038/s41593-024-01774-5); Read et al. (2024), [doi:10.1038/s42003-024-06582-y](https://doi.org/10.1038/s42003-024-06582-y); Whytock et al. (2024), [doi:10.1111/acel.14287](https://doi.org/10.1111/acel.14287); Sole-Boldo et al. (2020), [doi:10.1038/s42003-020-0922-4](https://doi.org/10.1038/s42003-020-0922-4)
- **SASP Atlas proteomic secretome & exosome cargo:** Basisty et al. (2020), [doi:10.1371/journal.pbio.3000599](https://doi.org/10.1371/journal.pbio.3000599)
- **Nuclear genetic control of human mitochondrial DNA:** Chong et al. (2022), [doi:10.7554/eLife.70382](https://doi.org/10.7554/eLife.70382); Gupta et al. (2023), [doi:10.1038/s41586-023-06426-5](https://doi.org/10.1038/s41586-023-06426-5)
- **Pan-tissue normal aging human somatic clonal selection (6 CC BY 4.0 tissues):** Lawson et al. (2025), [doi:10.1038/s41586-025-09584-w](https://doi.org/10.1038/s41586-025-09584-w); Calvet et al. (2025), [doi:10.1038/s41586-025-09521-x](https://doi.org/10.1038/s41586-025-09521-x); Neville et al. (2025), [doi:10.1038/s41586-025-09448-3](https://doi.org/10.1038/s41586-025-09448-3); Coorens et al. (2025), [doi:10.1038/s41586-025-08708-6](https://doi.org/10.1038/s41586-025-08708-6); Abby et al. (2023), [doi:10.1038/s41588-022-01280-z](https://doi.org/10.1038/s41588-022-01280-z); Kar et al. (2022), [doi:10.1038/s41588-022-01121-z](https://doi.org/10.1038/s41588-022-01121-z)
- **Transient non-integrative OSKMLN human cell reset:** Sarkar et al. (2020), [doi:10.1038/s41467-020-15174-3](https://doi.org/10.1038/s41467-020-15174-3)
- **Cross-mammal somatic DNA mutation scaling & 61-mammal longevity evolution (non-human comparative):** Cagan et al. (2022), [doi:10.1038/s41586-022-04618-z](https://doi.org/10.1038/s41586-022-04618-z); Kowalczyk et al. (2020), [doi:10.7554/eLife.51089](https://doi.org/10.7554/eLife.51089)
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
