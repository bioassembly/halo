# <img src="frontend/src/assets/halo.svg" width="36" height="36" alt=""> HALO

HALO (**Hallmarks of Aging Linked Ontology**) is an open, genomics-first human aging research platform and dataset. It integrates **1,060 human aging genes** across **65 SHA-256-verified public datasets** so researchers can inspect GRCh38 gene loci, 3D organ-specific enhancer loops, ENCODE4 wet-lab CRISPRi enhancer perturbation ground truth, GTEx v8 age-altered alternative splicing, JASPAR 2024 TF motifs, and Ying 2024 causal DamAge vs. AdaptAge CpGs, auto-solve optimal organ-selective CRISPR base, prime (`epegRNA` + PE3), and epigenetic rejuvenation panels with ready-to-order IDT BsmBI oligos, AAV capsid/Golden Gate wet-lab protocols, and shareable Blueprint URLs, and analyze VCFs, methylation beta tables, or RNA-seq locally in the browser.

**[Open HALO in your browser](https://bioassembly.github.io/halo/)** | **[Read the plain-English Explorer's Guide](docs/GUIDE.md)** | **[Try an example gene: FOXO3](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3)**

> New to aging biology or bioinformatics? Start with the [HALO Explorer's Guide & Glossary](docs/GUIDE.md). It walks through every page with real examples and explains terms like senescence, SASP, LOEUF, plasma clocks, and causal signaling in everyday English.

---

## Start here: a 5-minute tour

You do not need to install anything to use HALO. Every analysis tool runs locally in your browser with zero server upload:

1. **Explore the human aging network ([Atlas](https://bioassembly.github.io/halo/)):** The atlas opens colored by *Senescence effect*, with 13 multi-omic overlays (including *In-vivo single-cell senescence*, *Nonlinear aging waves*, *Blood plasma aging*, *DNA methylation clocks*, and *AlphaFold 3D structure*). Click any gene to open its 360-degree connection map alongside a structured summary card.
2. **Design CRISPR base, prime, and organ-selective epigenetic edits ([Genome](https://bioassembly.github.io/halo/dna/)):** Browse all 1,060 aging genes across four Constraint-Plasticity Regimes (**381 Safe Editable Subspace**, 139 Locked Clonal Drivers, 289 Essential Hubs, 251 Peripheral loci), inspect zoomable GRCh38 exon, ENCODE V3 cCRE, ENCODE4 rE2G 3D organ-specific enhancer loops (6,372 loops across 7 adult human organs, **1,457 sequence-verified SpCas9 NGG guides and BsmBI oligos for clean 1-organ-specific bystander-free enhancers across 548 genes**), **ENCODE4 wet-lab CRISPRi enhancer perturbations (2,038 perturbations across 238 genes, 109 significant hits)**, **GTEx v8 human aging alternative splicing (434 GRCh38 events across 262 genes)**, and JASPAR 2024 aging TF motif maps (10,721 motifs), and auto-solve or share 1-to-8-gene multiplexed systemic or single-organ rejuvenation panels with polycistronic Gly-tRNA-sgRNA `.fasta` and Golden Gate protocols in the **Rejuvenation Blueprint** tab.
3. **Annotate variants/CpGs, score DamAge vs. AdaptAge, design live epegRNAs, or enrich RNA-seq locally ([Analyze](https://bioassembly.github.io/halo/enrich/)):** Drop a GRCh38 `.vcf` file or Illumina methylation `cg` beta table (`probe_id, beta`) to annotate ClinVar, LongevityMap, ENCODE cCRE, somatic clones, and privately compute **Ying 2024 causal DamAge vs. AdaptAge vs. CausAge** scores with `dCas9-TET1`/`CRISPRoff` guides; paste any 26-to-2,000 bp DNA sequence into the **Live Guide Designer** for instant ABE, CBE, Prime (`tevopreQ1` epegRNA + PE3 nicking `.fasta`), and epigenetic guides with live JASPAR 2024 motif disruption, splice-site consensus checks, 3,329-locus 12-nt seed + Alu/repeat audits, and 1-click UCSC hg38 BLAT off-target links; or run **RNA-seq & Gene List** enrichment with Safe Editable 3D enhancer and Age ~44/~60 wave profiling.
4. **Compare 6-organ single-cell aging and bulk GTEx blindness ([Organs](https://bioassembly.github.io/halo/organs/)):** Explore the 81 pan-organ single-cell drivers across Brain, Muscle, Heart, Adipose, Skin, and Immune cohorts (where bulk GTEx v8 misses 93.5% to 98.3% of single-cell aging genes), plus nonlinear Age ~44/~60 waves, 23 blood-mRNA vs. plasma-protein sign inversions, and UKB Age*Sex plasma dimorphism.
5. **Trace causal signaling and closed feedback loops ([Networks](https://bioassembly.github.io/halo/cascade/)):** Propagate 1-to-2-hop directed SIGNOR 4.0 cascades across 225 closed feedback loops and cross-check against empirical Replogle 2022 CRISPRi knockdowns.
6. **Download checksummed tables and linked data ([Data](https://bioassembly.github.io/halo/export/)):** Export all 68 flat TSV tables, full graph snapshots (JSON, GraphML, Cypher, JSON-LD, Turtle), and RO-Crate 1.1 metadata.

Tip: Press **`Ctrl+K`** (or **`/`**) on any page to jump straight to any gene, disease, or aging hallmark, or click **`? Guide`** in the footer for built-in walkthroughs.

---

## Six core pillars

| Pillar | What you can do |
| --- | --- |
| **[Atlas (`/`)](https://bioassembly.github.io/halo/)** | Interactive network of all 1,060 human aging genes, Reactome pathway diagrams, and multi-omic overlays. |
| **[Genome (`/dna/`)](https://bioassembly.github.io/halo/dna/)** | **Locus & Guides** (GRCh38 exon/cCRE/3D enhancer loop/JASPAR TF motif maps, 4,403 coding base/prime guides, 1,787 epigenetic & enhancer guides with IDT BsmBI oligos), **Rejuvenation Blueprint** (interactive Constraint-Plasticity Map + 1-to-8-gene multiplexed panel safety auditor with shared TF regulators, 3D organ-specific enhancers & polycistronic Gly-tRNA-sgRNA `.fasta` export), and **Somatic & Evolution** (6-tissue normal clonal selection, UKB mtDNA control, 27 consensus cell-reset genes, and 15/61-mammal longevity scaling). |
| **[Analyze (`/enrich/`)](https://bioassembly.github.io/halo/enrich/)** | Three private browser-local tools: **Variants & CpGs** (GRCh38 VCF, coordinate, rsID, and Illumina methylation `cg` probe annotator), **Live Guide Designer** (instant ABE, CBE, Prime `tevopreQ1` epegRNA + PE3 nicking, and epigenetic SpCas9/Cas12a guide + BsmBI oligo generator with live JASPAR 2024 TF motif disruption and 12-nt seed specificity checks), and **RNA-seq & Gene List** enrichment. |
| **[Organs (`/organs/`)](https://bioassembly.github.io/halo/organs/)** | **6-Organ Single-Cell Atlas** (81 pan-organ drivers and bulk GTEx v8 blindness across Brain, Muscle, Heart, Adipose, Skin, and Immune) and **Waves, Compartments & Sex** (Age ~44/~60 waves, SWISS100 centenarians, 23 mRNA-vs-plasma inversions, and UKB Age*Sex dimorphism). |
| **[Networks (`/cascade/`)](https://bioassembly.github.io/halo/cascade/)** | Directed SIGNOR 4.0 causal signaling propagation, 225 closed feedback loops, and perturbation cascade simulation. |
| **[Data (`/export/`)](https://bioassembly.github.io/halo/export/)** | All 68 checksummed TSV research tables, graph exports, RO-Crate 1.1 metadata, source coverage (`/dashboard/`), target table (`/targets/`), hallmark crosstalk (`/crosstalk/`), gene pairs (`/compare/`), and reactions (`/reactions/`). |

---

## What data is inside

HALO combines **65 open-license datasets** (all SHA-256-checked against [data/sources/manifest.json](data/sources/manifest.json)) and keeps **human evidence strictly separated from animal models**:

- **Aging gene & cellular senescence lists:** GenAge Human (307 genes), CellAge (949 senescence records), CellAge Expression Signatures (1,259 signatures), SenMayo in-vivo SASP panel (125 markers), **Basisty et al. (2020 PLOS Biology, CC0 1.0) SASP Atlas proteomic secretome & exosome cargo** (241 HALO genes: 205 upregulated, 44 core soluble SASP across IR/RAS/ATV, 31 exosome SASP cargo upregulated), **SenePy 2025 in-vivo human single-cell cellular senescence** (876 HALO genes across 45 primary human organ cell types; 72 Universal Human SenePy genes, 178 hippocampus senescent), and HAGR LongevityMap (550 human genetic studies).
- **Protein networks, biochemical pathways & empirical human perturbations:** Reactome release 98 (178 pathways, 57 original diagrams, 3,031 gene-to-reaction links), BioGRID physical interactions (32,182 assays across 6,932 pairs), SIGNOR 4.0 directed human causal signaling (2,545 protein-to-protein pairs and 325 drug-to-protein edges across 226 compounds), **Replogle 2022 genome-scale human CRISPRi Perturb-seq** (793 HALO aging genes knocked down across diploid non-cancer RPE1 and genome-wide K562 cells, with empirical SenMayo SASP shifts and 1-hop SIGNOR concordance), and **NIH LINCS L1000 human small-molecule perturbation signatures** (587 HALO clinical drugs, SIGNOR modulators, and DrugAge geroprotectors with measured human mRNA reversal, SenMayo SASP suppression, and 10-organ GTEx trade-offs).
- **Human aging omics, cross-tissue trajectories & population genetics:** Human causal aging genetics (Timmers 2020 SMR-HEIDI, McCartney 2021 epigenetic clock GWAS, Morseburg 2025 UK Biobank), **Codd et al. (2021 Nature Genetics) UK Biobank leukocyte telomere length genetics** (N=472,174; 31 HALO genes, 26 fine-mapped causal loci, 8 rare-LoF exome burden genes separating cancer-lengthening vs. attrition-CAD/fibrosis risk), **UK Biobank Pharma Proteomics Project (Sun 2023 Nature, N=54,219)** (266 proteins, 178 primary cis-pQTL MR instruments, 94 GTEx tissue eQTL colocalizations, 196 human `Age*Sex` sex-dimorphic aging proteins), **NIH GTEx v8 cross-tissue aging DEGs** (559 organ-gene age-decade directional records across all 10 organs, flagging 72 cross-organ discordant genes), **Gabitto et al. (2024 Nature Neuroscience) SEA-AD aged human brain vulnerable neurons** (384 HALO genes: 68 dual Sst+Pvalb enriched, 43 dual depleted, 4 microglia plaque-induced, 15 interferon-stimulated, 12 AD GWAS), **Kedlian et al. (2024 Nature Aging) human skeletal muscle single-cell aging atlas** (605 HALO genes across 524 scRNA and 341 snRNA cell-type shifts: 119 MuSC stem cells, 217 myofibers, 56 NMJ/MTJ/Schwann), **Read et al. (2024 Communications Biology) human heart snRNA + snATAC aging atlas** (238 HALO genes across primary, 6-study meta-analysis, and chromatin TF motifs; 98.3% missed by GTEx bulk Heart), **Whytock et al. (2024 Aging Cell) human white adipose snRNA aging atlas** (191 HALO genes across 6 clusters; 97.9% missed by GTEx bulk Adipose), **Sole-Boldo et al. (2020 Communications Biology) human dermal fibroblast scRNA aging atlas** (137 HALO genes across 4 subpopulations; 94.9% missed by GTEx bulk Skin; 6-organ single-cell coverage = 842/1,060 = 79.4%), **Li et al. (2025 Nature Aging) single-cell human immune aging clocks** (206 HALO genes across 5 circulating immune lineages `B`, `NK`, `MONO`, `CD8T`, `CD4T`, flagging 21 lineage-divergent genes including `MIF` and `CCND3`), **Shen et al. (2024 Nature Aging) nonlinear multi-omic aging waves** (668 HALO genes across Age ~44 Crest 1 [469] and Age ~60 Crest 2 [280] waves and age-60 rapid-rise/drop trajectory clusters), **SWISS100 human centenarian plasma proteome (Delhaes et al. 2026 Aging Cell)** (78 HALO proteins separating 22 youth-preserved centenarian proteins including `IL1A`, `IL1RN`, and `DPP4` from 39 universal geriatric aging markers), human aging mRNA (Peters 2015 whole blood/brain + Yamamoto 2022 GTEx 27 tissues), human blood plasma proteomics (Oh 2023 + UK Biobank ProtAge + **Wang et al. 2026 Nature Aging multi-ancestry organ clocks across UKB, CKB, and NHS, N=48,393**: 284 mapped proteins, 29 clock proteins including 15 organ-specific and 19 three-continent PC1 loadings), DNA methylation aging and mortality CpGs (Bernabeu 2023 + Horvath 2013), and UniProtKB + AlphaFold DB v6 3D protein structures.
- **Clinical drugs, pharmacovigilance, BBB permeability, CHIP guard, safety & human cell types:** Open Targets 26.09 / ChEMBL drugs (653 directional clinical drugs, 314 non-oncology), indication scope, and mechanism direction, **Open Targets 26.09 / FDA FAERS drug pharmacovigilance** (1,117 HALO compounds: 31 market withdrawals, 133 FDA Black-Box Warnings, 484 drugs with FDA FAERS post-marketing adverse-event signals, 136 ClinPGx drugs), **B3DB experimental blood-brain barrier permeability** (285 HALO compounds: 132 BBB+ CNS-penetrant vs. 153 BBB- peripherally restricted, 71 with numerical logBB), **Smer-Barreto et al. (2023 Nature Communications) experimental senolytic ground truth** (280 HALO compounds: 13 peer-reviewed experimental senolytics, 8 patent-claimed senolytics, and 259 screened negatives), **Kar et al. (2022 Nature Genetics) UK Biobank clonal hematopoiesis (CHIP) somatic & germline guard** (29 HALO genes across N=200,453 participants: 16 somatic drivers including `DNMT3A`, `PPM1D`, `TP53`, `ATM` plus prioritized germline loci `TERT`, `PARP1`, `CCND3`), DepMap CRISPR essentiality, GTEx 10-organ expression, Human Protein Atlas 26.0 single-cell expression (155 primary human cell types), ClinicalTrials.gov v2 aging trial outcomes and stop reasons, Open Targets links to 12 age-related diseases, and NCBI ClinVar.
- **Human interventional benchmarks (exercise, disuse, and partial reprogramming):** **MetaMEx (Pillon et al. 2020, Nature Communications, CC BY 4.0)** random-effects meta-analysis across 66 human skeletal-muscle clinical trials (1,052 HALO genes across chronic resistance/endurance training, acute exercise, and physical inactivity/bed-rest disuse, flagging 107 exercise-mimetic vs. 83 disuse-mimetic LINCS L1000 drugs) and **Gill et al. (2022, eLife, CC BY 4.0)** human fibroblast Maturation Phase Transient Reprogramming (OSKM) gene states (254 HALO genes).
- **Human DNA source-code, locus tracks, Constraint-Plasticity Regimes, epigenetic guides, JASPAR 2024 TF motifs, repair crews, 6-tissue somatic clones, mtDNA & cell reset:** **Ensembl & RefSeq GRCh38 + Reactome 98 + ClinVar + ENCODE SCREEN V3 + JASPAR 2024 CORE** (1,060/1,060 genes mapped to canonical exons [avg 12.7/gene], TSS, AAV size tiers [917 single-AAV <=3.3 kb], and 57,528 uncapped ENCODE V3 cis-regulatory elements; **Constraint-Plasticity Genomic Regimes** partitioning all 1,060 genes into 381 Safe Editable Subspace, 139 Locked Clonal Drivers, 289 Essential Hubs, and 251 Peripheral loci; 58,265 ClinVar >=1-star pathogenic variants classified by ABE/CBE/prime edit chemistry across 480 genes with 4,403 sequence-verified guides; **1,787 sequence-verified GRCh38 epigenetic and cis-regulatory CRISPR guides** with IDT BsmBI cloning oligos across all 535 aging CpGs and 1,252 top promoters/enhancers; **JASPAR 2024 CORE human aging TF binding grammar** [Rauluseviciute et al., 2024, `doi:10.1093/nar/gkad1059`, CC BY 4.0] with 10,721 high-confidence motifs across all 1,787 targets [164 matrices, 679 CpG-spanning, 6,125 overlapping CRISPR guides]; **ENCODE4 rE2G 3D organ-specific enhancer-to-gene links & organ-selective CRISPR guides** [Gschwind et al., 2023, `doi:10.1101/2023.11.09.563812`, CC BY 4.0] with 6,372 GRCh38 3D distal enhancer loops across 953 aging genes and 7 adult human organs [Brain, Heart, Muscle, Adipose, Skin, Immune, Liver] plus 1,457 sequence-verified SpCas9 NGG guides, IDT BsmBI cloning oligos, and JASPAR 2024 TFs for all clean 1-organ-specific bystander-free enhancers across 548 genes; **Ying et al. (2024 *Nature Aging*, `doi:10.1038/s43587-023-00557-0`, BSD-3-Clause via biolearn + MIT Zhou Lab GRCh38 HM450)** causal epigenetic clocks separating 1,089 damaging `DamAge` CpGs (85 HALO-gene GRCh38 CRISPR guides) from 999 protective `AdaptAge` CpGs and 585 `CausAge` CpGs (2,390 unique probes); **ENCODE4 experimental CRISPRi enhancer perturbation ground truth** (`EngreitzLab/CRISPR_comparison`, MIT License; 2,038 wet-lab perturbations across 238 HALO genes and 5 human cell types, 109 significant hits, 36 overlapping ENCODE4 rE2G 3D loops); **GTEx v8 human age-associated alternative splicing** (Garcia-Perez et al., 2023 *Cell Genomics*, `doi:10.1016/j.xgen.2022.100244`, CC BY 4.0; 434 statistically significant GRCh38 SE/RI/A5/A3/AF/AL/MX events across 262 HALO genes and 46 tissues); 110 locus-verified LongevityMap alleles; 99 DNA repair crew, 69 chromatin, 29 telomere, 18 mitochondrial biogenesis, 35 progeroid genes), **Chong et al. (2022 *eLife*, N=395,781) & Gupta et al. (2023 *Nature*, N=295,150)** nuclear genetic control of human mitochondrial DNA (65 HALO genes led by `SAMHD1`), **Pan-tissue normal aging human somatic clonal selection across 6 CC BY 4.0 tissues** (Blood CHIP/HSCs **Kar 2022 + Lawson 2025**, Oral epithelium **Lawson 2025**, Esophagus **Abby 2023**, Stomach lining **Coorens 2025**, Bladder urothelium **Calvet 2025**, Male germline/sperm **Neville 2025**: 72 HALO genes, 30 multi-tissue drivers led by `ARID1A`, `PPM1D`, `TP53`), and **Sarkar et al. (2020 *Nature Communications*)** transient non-integrative OSKMLN mRNA cell reset in aged human fibroblasts & endothelial cells (128 HALO genes, 27 consensus genes confirmed in both Sarkar 2020 and Gill 2022).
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

# Preview any of the 68 exported TSV tables (including dna-crispri-enhancers, human-aging-splicing, dna-causal-cpg-clocks, dna-organ-enhancer-guides, dna-3d-enhancer-links, and genomic-regimes)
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
- **ENCODE SCREEN V3 cis-regulatory elements (cCREs):** Moore et al. (2020), [doi:10.1038/s41586-020-2493-4](https://doi.org/10.1038/s41586-020-2493-4)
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
