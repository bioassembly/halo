# HALO Explorer's Guide & Plain-English Glossary

This guide is for anyone opening HALO for the first time, whether you are a biologist, a software engineer, a student, or simply curious about aging research. It explains what HALO does, walks through every page with real examples, and translates every piece of biology and bioinformatics jargon into plain English.

---

## 1. The big idea: why HALO exists

Aging biology does not suffer from a shortage of genes or theories. Scientists have already published thousands of papers linking more than **1,000 human genes** to lifespan, cellular aging, and age-related disease.

The hard problem is **deciding what is actually worth testing in humans**. Most promising aging hits fail later for predictable reasons:

- They worked in worms or yeast, or in a single mouse strain, but have weak or opposite effects in humans.
- Blocking the gene kills healthy human cells or hits a toxic cell type (such as platelets, heart muscle, or brain neurons).
- The protein has no rigid 3D pocket for a small-molecule drug to bind.
- A drug targeting that protein already failed in a human clinical trial for toxicity or lack of efficacy.
- Blocking one gene triggers a signaling feedback loop that pushes the cell right back where it started.
- A blood RNA test and a blood protein test disagree on which direction the gene moves with age.

**HALO puts all of those checks in one open, genomics-first workspace.** Instead of giving you a black-box score, it connects 1,060 human aging genes across 63 verified public datasets so you can inspect GRCh38 gene-locus maps, ENCODE4 rE2G 3D organ-specific enhancer loops, JASPAR 2024 aging TF motifs, and Ying 2024 causal DamAge vs. AdaptAge CpGs, Constraint-Plasticity Regimes (381 Safe Editable Subspace genes), sequence-verified CRISPR base, prime (`epegRNA` + PE3), epigenetic, and single-organ 3D enhancer guides with IDT BsmBI cloning oligos and AAV/Golden Gate delivery plans, 6-tissue normal human somatic clonal selection, browser-local VCF and methylation beta analysis, single-cell organ aging atlases, causal signaling feedback loops, and human safety records yourself.

---

## 2. Page-by-page tour (with real examples)

### A. Gene Atlas (`/`)
**What it is:** An interactive map of all 1,060 human aging genes.

**How to explore it:**
1. Open the [Atlas](https://bioassembly.github.io/halo/). Each dot is a human gene linked to aging (from GenAge or CellAge).
2. Use the **`Color genes by`** menu to switch between 13 lenses (opening on *Senescence effect* by default):
   - *Senescence effect* (induces vs. inhibits cellular senescence, or GenAge only)
   - *In-vivo single-cell senescence (SenePy 2025)* (Universal human senescent, human hippocampus, multi-tissue vs. single-tissue across 45 primary human cell types)
   - *Nonlinear aging waves (Age 44 & 60, Shen 2024)* (mid-life Age ~44 wave only, late-life Age ~60 wave only, both waves, vs. clustered nonlinear trajectories)
   - *Database coverage* (in GenAge, CellAge, or both)
   - *Clinical druggability* (approved drug, clinical trial, tractable, or not yet drugged)
   - *Blood plasma aging* (increases or decreases in human blood with age)
   - *Aging clinical trials* (active/completed trials vs. safety or efficacy stops)
   - *Causal aging genetics* (human genetic studies separating damaging vs. adaptive shifts)
   - *Human aging mRNA* (replicated blood/brain gene expression changes with age)
   - *Cross-organ aging (GTEx v8)* (highlights the 72 genes whose aging direction flips across human organs)
   - *Human exercise & OSKM (MetaMEx / Gill 2022)* (human exercise training, physical inactivity, and partial reprogramming shifts)
   - *DNA methylation clocks & mortality* (epigenetic clock and mortality-linked genes)
   - *AlphaFold 3D structure* (well-ordered protein vs. intrinsically disordered)
3. **Click any gene** (for example, `TP53BP1`, `MTOR`, or `IL6`) to open its **360-degree radial connection viewer** alongside the right-side **Gene Inspector card** (color-coded senescence and cell-context pills, structured GenAge / SenMayo / LongevityMap facts, direct links to full records and Markdown dossiers, and collapsible pathway, signaling, chemical, and clinical cards). You can zoom, pan, rotate, search for a partner, drag nodes, or expand to **Fullscreen**.
   - Solid colored lines with `+` or `-` badges show **directed causal signaling** (SIGNOR: A activates B, or A inhibits B).
   - Dotted or dashed lines show **physical binding** (BioGRID: A and B physically touch in a lab assay) or **shared biochemical reactions** (Reactome).

### B. Gene Profile (`/entity/`)
**What it is:** A complete dossier for one gene, organized into five tabs so you are not overwhelmed by a single wall of text:

1. **Overview & aging:** Why the gene is in HALO (GenAge, CellAge, SenMayo SASP, human longevity genetics, causal Mendelian randomization, UKB-PPP N=54,219 cis-pQTLs and Age*Sex dimorphism, and empirical Replogle 2022 CRISPRi Perturb-seq knockdown metrics).
2. **Network & signaling:** Directed causal regulators upstream and downstream, physical partners, and BioGRID assay tables linked to PubMed.
3. **Clinical & safety:** Approved or investigational drugs, whether the drugs are oncology-only or chronic non-oncology, drug direction (inhibitor vs. agonist), ClinicalTrials.gov aging trials (including `whyStopped` notes when a trial failed), DepMap essentiality, safety flags, ClinVar diseases, and AlphaFold 3D structural order.
4. **Expression & mouse model:** Baseline expression across 10 human organs (GTEx), top 5 primary human cell types (Human Protein Atlas single-cell), blood/brain aging mRNA vs. plasma protein concordance, DNA methylation clock status, and strictly separated mouse knockout outcomes.
5. **Risk check (`#risk-check`):** Deterministic 10-point target risk check (toggle `Inhibit` vs. `Activate`) that flags 10 ways a target can fail in humans, paired with a Wet-Lab & Phase 1/2 Trial Blueprint listing non-oncology repurposing drugs, selective chemical probes, assay cell types, toxicity cells to monitor, blood PD biomarkers, UKB cis-pQTL MR instruments, human sex-stratification warnings, and empirical CRISPRi SASP cautions.

**Good genes to try first:**
- [`FOXO3`](https://bioassembly.github.io/halo/entity/?id=gene%3Afoxo3): One of the most replicated human longevity genes, yet AlphaFold shows it is 69.1% intrinsically disordered (hard to drug directly with a small molecule).
- [`BCL2L1`](https://bioassembly.github.io/halo/entity/?id=gene%3Abcl2l1): Target of the senolytic drug navitoclax. Look at the *Expression & mouse model* tab: its single-cell expression peaks in **platelets** (476.1 nCPM), directly showing why navitoclax causes dose-limiting low platelets in human trials.
- [`IL1R1`](https://bioassembly.github.io/halo/entity/?id=gene%3Ail1r1): Passes all 9 stages of HALO's human translational filter (approved non-oncology inhibitor, non-essential, zero safety flags, increases in aging human plasma, well-ordered 3D structure, viable mouse knockout).

### C. Target Workbench (`/targets/`)
**What it is:** A filterable table of all 1,060 genes for finding safe, druggable human aging targets.

**Try this 30-second filter chain:**
1. Open [Targets](https://bioassembly.github.io/halo/targets/).
2. Use the **`Preset view`** dropdown or combine filters:
   - Clinical drugs: *Non-oncology approved/clinical*
   - Essentiality: *Non-essential (DepMap)*
   - Safety: *Zero safety liabilities*
   - Plasma aging: *Age-associated plasma biomarker*
   - Clinical trials: *No safety/efficacy stops*
   - Drug direction: *Counter-aging vs. plasma*
3. You just narrowed 1,060 genes down to **5 Tier-1 candidates** (`MIF`, `IL1R1`, `TLR2`, `PLA2G2A`, `AKR1B1`).
4. Click **`Details`** on any row to open the slide-out drawer, **`Pin`** to save genes into your persistent **`Shortlist`** in the top bar, or **`Dossier`** to download a clean Markdown target validation report.

### C2. Genome & Editing (`/dna/`)
**What it is:** HALO's human DNA and epigenome engineering studio across all 1,060 aging genes.

**Three focused tabs:**
1. **Locus & Guides:** Browse all 1,060 genes filtered by **Constraint-Plasticity Regime** (**381 Safe Editable Subspace**, 139 Locked Clonal Drivers, 289 Essential Hubs, 251 Peripheral loci) or editing features (clean single-organ 3D enhancers by Brain/Heart/Muscle/Adipose/Skin/Immune/Liver, epigenetic guides, Ying 2024 DamAge CpGs, single-AAV <=3.3 kb fit, base-editable ClinVar variants, DNA repair crews, progeria). Click any gene to open its zoomable, fullscreenable GRCh38 Gene-Locus Map (canonical exons, ClinVar variants with ABE/CBE/prime guides, LongevityMap alleles, 535 aging CpGs, 23,906 ENCODE V3 cCREs, 6,372 ENCODE4 rE2G 3D organ-specific enhancer loops across 7 adult human organs with 1,457 sequence-verified single-organ SpCas9 NGG guides, 2,038 ENCODE4 wet-lab CRISPRi enhancer perturbations, 434 GTEx v8 age-altered alternative splicing events, and 10,721 JASPAR 2024 aging TF binding motifs). Clicking any 3D loop arc, aging CpG, or ENCODE promoter/enhancer displays active organs, 3D bystander gene collisions, wet-lab CRISPRi validation, bound aging TFs, sequence-verified guides, 1-click UCSC hg38 BLAT off-target links, and ready-to-order IDT BsmBI cloning oligos.
2. **Rejuvenation Blueprint:** Interactive **Constraint-Plasticity Map** (plotting gnomAD LOEUF vs. uncapped ENCODE V3 cCRE counts across all 1,060 genes) paired with the **Multiplexed Panel & Safety Blueprint Builder**. Pick 1 to 8 genes (or click **Auto-solve optimal panel** for greedy set-cover optimization across HALO's Safe Editable Subspace) and choose systemic promoters/CpGs or a single target organ (Brain, Heart, Muscle, Adipose, Skin, Immune, Liver) to audit AAV ITR-to-ITR payload budget, capsid tropism, 6-tissue somatic clonal collisions, empirical Replogle 2022 CRISPRi SASP rebound, closed SIGNOR feedback loops, HPA platelet peak expression, shared JASPAR 2024 aging TF regulators, ENCODE4 rE2G single-organ bystander-free 3D enhancers, and wet-lab CRISPRi validation hits, then copy a bookmarkable share URL or download ready-to-order IDT BsmBI oligos (`.tsv`), a polycistronic Gly-tRNA-sgRNA synthesis cassette (`.fasta`), or a Markdown blueprint with a full BsmBI Golden Gate wet-lab protocol.
3. **Somatic & Evolution:** Inspect normal aging human somatic clonal expansion across 6 CC BY 4.0 cohorts (Blood CHIP/HSCs, Oral epithelium, Esophagus, Stomach lining, Bladder urothelium, and Male germline/sperm across 72 genes and 30 multi-tissue drivers), 65 UK Biobank nuclear mtDNA control genes (`SAMHD1` axis), 27 two-study consensus human cell-reset genes (Sarkar 2020 + Gill 2022), and strictly separated comparative mammal longevity (15-mammal somatic mutation scaling Cagan 2022 + 61-mammal evolution Kowalczyk 2020).

### D. Signaling & Combinations (`Signaling` tab, `/cascade/`)
**What it is:** A causal signaling simulator built on SIGNOR 4.0.

**Three modes you can try:**
1. **Single gene or drug:** Pick any of 226 curated SIGNOR compounds, 653 Open Targets/ChEMBL clinical drugs (such as `ANAKINRA` or `BEMPEDOIC ACID`), or any gene like `MTOR` (Inhibit) to trace what activates or inhibits 1 to 2 steps downstream, compare against empirical Replogle 2022 human CRISPRi knockdowns, see which blood plasma biomarkers move, and inspect which **feedback loops** push back. The SVG diagram supports pan, zoom, fullscreen, and clickable nodes.
2. **Drug combination (2-arm synergy & safety audit):** Compare two interventions at the same time (or build multi-target drug stacks), such as `sirolimus + trametinib`, `Anakinra + Rapamycin`, or `Navitoclax [BCL2/BCL2L1] + Dasatinib-like [SRC/ABL1]`. HALO highlights convergent targets, opposing targets, intercepted rebound loops, and runs an automated **Combination Safety & Toxicity Overlap Audit** checking overlapping HPA single-cell exposure (platelets, cardiomyocytes, brain neurons, hepatocytes), safety liabilities, clinical trial stops, DepMap essentiality, and measurable human blood/DNAm trial readouts.
3. **Compound screener:** Ranks all 226 curated SIGNOR compounds by hallmark reach, SenMayo SASP suppression, NIA ITP mouse lifespan ground truth, or ability to cancel another drug's feedback loops.

### E. Hallmark Crosstalk & Disease Matrix (`/crosstalk/`)
**What it is:** A bird's-eye view of how the 14 biological aging processes connect to each other and to real human diseases.

- **14x14 Hallmark matrix:** Shows causal and physical bridges between processes (for example, how apoptosis and autophagy share hubs like `BCL2` and `BECN1`).
- **225 global feedback loops:** Lists 2-to-3-gene loops classified as negative (homeostatic rebound) or positive (bistable switches).
- **Polarity paradoxes:** Highlights cases where a causal signaling edge disagrees with a CellAge senescence study, separated by cancer vs. non-cancer cell context.
- **14x12 Age-related disease matrix:** Maps aging hallmarks to 12 major human age-related diseases (Alzheimer's, Parkinson's, coronary artery disease, heart failure, type 2 diabetes, idiopathic pulmonary fibrosis, osteoarthritis, osteoporosis, sarcopenia, chronic kidney disease, atherosclerosis, and macular degeneration) using strictly human genetic and clinical trial records.

### E2. Organs & Single-Cell Aging (`/organs/`)
**What it is:** A human single-cell and multi-organ genomics explorer built around two focused tabs:

- **6-Organ Single-Cell Atlas:** Compares human single-cell aging across Brain (SEA-AD 2024), Muscle (Kedlian 2024), Heart (Read 2024), Adipose (Whytock 2024), Skin (Sole-Boldo 2020), and Immune (Li 2025), quantifies live **Bulk GTEx v8 Blindness** (93.5% to 98.3% of single-cell aging genes invisible to bulk RNA-seq), and surfaces the **81 Pan-Organ Drivers** (aging across 4 to 6 organs) alongside their Constraint-Plasticity Regimes, uncapped ENCODE cCRE counts, and epigenetic guides.
- **Waves, Compartments & Sex:** Filters **Age ~44 and Age ~60 nonlinear waves** (Shen 2024) paired with 22 **SWISS100 centenarian youth-preserved proteins** (Delhaes 2026), exposes all **23 blood-mRNA vs. plasma-protein sign inversions** (Peters 2015 vs. Oh 2023 / UKB ProtAge), and lists 196 human `Age*Sex` dimorphic plasma aging proteins (Sun 2023 UKB-PPP, N=54,219) with non-human NIA ITP mouse cohorts tucked cleanly into a separate reference fold.

### F. Analyze (`/enrich/`)
**What it is:** Three private, 100% browser-local genomics tools (zero genomic data ever leaves your computer):

- **Variants & CpGs:** Drag-and-drop a GRCh38 `.vcf` file or paste `chr:pos ref>alt` coordinates, `rsID`s, or Illumina methylation `cg` probes (with optional `0..1` beta values) to annotate ClinVar, LongevityMap, ENCODE V3 cCRE, precomputed `dCas9-TET1`/`CRISPRoff` guides, 6-tissue somatic clones, and privately compute **Ying 2024 EWMR causal DamAge vs. AdaptAge vs. CausAge** scores (separating damaging CpGs to reverse from protective adaptive CpGs to preserve).
- **Live Guide Designer:** Paste any 26-to-2,000 bp DNA sequence (or try the cited `LMNA c.1824C>T`, `CDKN1A` enhancer, or `FOXO3 rs2802292` Prime examples) to generate ranked SpCas9 `NGG`, SpCas9-NG `NG`, and Cas12a `TTTV` base (ABE/CBE with bystander flags), full Prime Editing (`tevopreQ1` epegRNA + PE3 opposite-strand nicking sgRNA `.fasta`), and epigenetic guides with live JASPAR 2024 TF motif disruption, canonical GT/AG splice-site consensus checks, 3,329-locus 12-nt seed + Alu/repeat specificity checks, 1-click UCSC hg38 BLAT off-target links, and ready-to-order IDT BsmBI cloning oligos (`.tsv`).
- **RNA-seq & Gene List:** Paste a human gene list or drop a `DESeq2` / `edgeR` / `limma` / `Scanpy` Up+Down DEG CSV for exact Fisher + BH-FDR aging pathway, SenMayo SASP, organ, and signaling enrichment.

### G. Pathways, Reactions & Gene Pairs (`Pathways` tab on `/`, `/reactions/`, `/compare/`)
- **Pathways (`Pathways (178)` tab on Atlas and `/pathway/<id>/`):** Browse 178 Reactome aging pathways and 57 original vector biology diagrams (zoomable, clickable reaction symbols, downloadable SVG and SBGN-ML).
- **Reactions (`/reactions/`):** Search 1,248 molecular reactions by gene, reaction name, or molecule, and filter for "switchpoint" reactions where senescence-inducing and senescence-inhibiting genes participate together.
- **Gene pairs (`/compare/`):** Compare any two genes side by side to inspect shared papers, shortest causal paths (up to 3 hops), experimental assays, and shared drugs.

---

## 3. Plain-English glossary

If you run into an unfamiliar term in HALO, look it up here:

- **Aging hallmarks:** The major biological processes that break down as organisms age, such as DNA damage, cellular senescence, loss of autophagy (cellular cleanup), telomere shortening, and chronic inflammation. HALO organizes Reactome pathways into 14 aging processes.
- **Cellular senescence:** A state where a damaged cell stops dividing permanently instead of dying. In small amounts it prevents cancer, but as senescent cells accumulate with age they disrupt surrounding tissue.
- **SASP (Senescence-Associated Secretory Phenotype) & SenMayo:** The mix of inflammatory cytokines, enzymes, and growth factors that senescent cells pump into nearby tissue. **SenMayo** is a widely cited 125-gene benchmark panel of human in-vivo SASP markers (Saul et al., 2022).
- **Physical interaction (BioGRID) vs. Causal signaling (SIGNOR):**
  - A **physical interaction** means two proteins were observed binding or sitting in the same complex in a lab assay, without telling you which one controls the other.
  - A **causal signaling edge** tells you direction and sign: protein A *activates* (`+`) or *inhibits* (`-`) protein B, along with the mechanism (such as phosphorylation) and the citing PubMed paper.
- **Feedback loop:** A circular chain of signaling steps (`A -> B -> A` or `A -> B -> C -> A`). A **negative feedback loop** acts like a thermostat: when a drug inhibits one node, the loop pushes back to undo the effect. A **positive feedback loop** acts like a latch that locks a cell into a state such as senescence.
- **DepMap essentiality (CRISPR):** A score from large-scale human cell CRISPR knockout screens measuring whether cells die when you delete a gene. **Non-essential** genes are generally much safer chronic drug targets than **essential** core housekeeping genes.
- **LOEUF (gnomAD constraint):** Stands for *Loss-of-function Observed/Expected Upper bound Fraction*. It measures how intolerant humans are to losing one copy of a gene in population sequencing. Low LOEUF (`< 0.35`) means evolution strongly rejects loss of that gene (higher systemic risk if inhibited); higher LOEUF (`> 0.60`) means human populations tolerate partial loss more easily.
- **Clinical druggability & MoA polarity:**
  - **Clinical druggability** tells you whether an approved drug or clinical-stage candidate already exists for a protein (from Open Targets / ChEMBL).
  - **Non-oncology precedence** separates drugs tested for chronic conditions (far closer to aging prevention) from toxic chemotherapy drugs tested only in late-stage cancer.
  - **MoA (Mechanism of Action) polarity** tells you whether existing drugs *inhibit* or *activate* the target, and whether that direction pushes an aging biomarker back toward a younger state (**counter-aging**) or in the wrong direction (**pro-aging caution**).
- **Blood plasma proteomics (Oh 2023 & UKB ProtAge):** Measurements of thousands of proteins circulating in human blood across thousands of healthy adults. Proteins that rise or fall consistently with age in blood are valuable because a clinical trial can actually measure them with a blood draw.
- **Human aging transcriptomics (mRNA) & compartment divergence:** Measurements of gene expression (mRNA) in whole blood, brain, and 27 human tissues across age (Peters 2015, Yamamoto 2022). HALO's benchmark found that **57.5% (23 of 40)** of genes replicated in both blood mRNA and blood plasma protein move in *opposite directions* with age, which is why HALO flags compartment mismatches explicitly.
- **DNA methylation clocks & mortality CpGs (EWAS, Horvath, cAge):** Chemical methyl tags on DNA that shift predictably with age and predict mortality risk (Bernabeu 2023 Generation Scotland study of 18,413 people, plus Horvath's 2013 pan-tissue clock). **Non-linear (`CpG^2`)** genes accelerate or bend in late life rather than shifting in a straight line.
- **Causal aging genetics & Mendelian randomization (SMR-HEIDI):** Instead of merely noting that a protein changes with age, Mendelian randomization uses inherited human genetic variants as natural experiments to test whether higher or lower gene expression actually *causes* shorter or longer human lifespan/healthspan. This separates **damaging** age changes (worth blocking) from **adaptive/compensatory** changes (which the body turns on to protect itself).
- **AlphaFold 3D structural order (pLDDT) & intrinsic disorder:** AlphaFold predicts the 3D shape of nearly every human protein along with a per-residue confidence score (**pLDDT**, 0 to 100). **Well-ordered** proteins (high pLDDT, often with experimental PDB crystal structures) usually have stable binding pockets for small-molecule drugs. **Highly disordered** proteins flop around flexibly and are much harder to drug directly.
- **Single-cell expression (HPA Tau & nCPM):** Measures how strongly a gene is expressed in each of **155 primary human cell types** (in normalized transcripts per million, **nCPM**). **Tau** runs from `0` (expressed broadly everywhere) to `1` (restricted to one specific cell type). Checking top cell types catches off-target organ toxicity early (such as platelets, heart cells, or neurons).
- **IMPC/MGI mouse knockouts:** Results from deleting a gene in mice. HALO keeps mouse data strictly separated from human genetics, highlighting whether adult knockout mice are **viable** or **developmentally lethal**, and whether any model extended lifespan.
- **NIA ITP (Interventions Testing Program):** The gold-standard NIH/NIA program that tests proposed anti-aging compounds in genetically diverse UM-HET3 mice simultaneously across three independent labs. Because it catches hype that fails to replicate in mammals, HALO flags NIA ITP positive, sex-specific, non-significant, and lifespan-shortening results clearly.
- **Fisher exact test & BH-FDR:** Standard statistical tests used in `/enrich/` to check whether your gene list overlaps an aging gene set more than expected by random chance. **BH-FDR** (Benjamini-Hochberg False Discovery Rate) adjusts p-values when testing many gene sets at once to limit false positives.
- **Bidirectional DEG signature reversal:** A method that takes both Up-regulated and Down-regulated differentially expressed genes (DEGs) from an RNA-seq experiment and scores drugs that push the Up genes down *and* the Down genes up through curated causal signaling paths.
- **RO-Crate 1.1 & MCP:**
  - **RO-Crate 1.1** is a standard FAIR research packaging format: every HALO export includes a manifest (`ro-crate-metadata.json`) listing every file, its license, and its SHA-256 checksum.
  - **MCP (Model Context Protocol)** is an open protocol that lets AI coding and research assistants query HALO's local tools directly instead of guessing from memory.

---

## 4. All 59 data sources in plain English

Every bundled file is verified by SHA-256 checksum and row count in [data/sources/manifest.json](../data/sources/manifest.json) (`scripts/verify_manifest.py`).

### Aging gene & cellular senescence lists
| Source | Records | What it tells you |
| --- | ---: | --- |
| GenAge Human (build 21) | 307 | Curated catalog of human aging-related candidate genes, retaining each publisher's basis for inclusion. |
| CellAge (build 3) | 949 | Human genes experimentally tested for inducing or inhibiting cellular senescence, with cancer-cell flags and PMIDs. |
| CellAge Expression Signatures (build 1) | 1,259 | Genes consistently up- or down-regulated across human cellular senescence experiments (190 matched to HALO genes). |
| SenMayo (Saul et al., 2022) | 125 | Benchmark human in-vivo senescence and SASP gene panel with cellular location (secreted, transmembrane, intracellular). |
| HAGR LongevityMap (build 3) | 550 | Human longevity genetic association studies across populations, with significance flags and PMIDs. |

### Pathways & protein interaction networks
| Source | Records | What it tells you |
| --- | ---: | --- |
| BioGRID Multi-Validated Physical (4.4.244) | 32,182 | Lab assays showing physical binding or co-complex membership between 6,932 pairs of human aging genes. |
| SIGNOR Human Causal Signaling (4.0) | 4,281 | Strictly human, PMID-cited directed activation/inhibition edges (2,545 protein pairs + 325 drug-to-protein edges across 226 compounds). |
| Reactome Pathways (release 98) | 2,064 | Gene memberships across 178 pathways grouped into 14 human aging processes, plus 57 original diagrams. |
| Reactome Reaction Assignments (release 98) | 3,031 | Exact links between 332 atlas genes and 903 biochemical reactions with input, output, catalyst, and regulator roles. |

### Human aging omics (genetics, RNA, protein, methylation, 3D structure)
| Source | Records | What it tells you |
| --- | ---: | --- |
| Human Causal Aging Genetics (Timmers 2020, McCartney 2021, Morseburg 2025) | 120 | Strictly human Mendelian randomization (SMR-HEIDI), epigenetic-clock GWAS, and UK Biobank proteomic-aging genetics. |
| Human Aging Transcriptomics (Peters 2015, Yamamoto 2022) | 635 | Human chronological aging mRNA in whole blood (N=14,983), brain, and 27 GTEx tissues, plus blood-mRNA vs. plasma concordance. |
| Blood Plasma Proteomics (Oh 2023, UKB ProtAge) | 438 | Human circulating plasma proteins that rise or fall with age (N=3,774), organ plasma clocks, and UKB mortality clocks. |
| UK Biobank Pharma Proteomics (Sun 2023, N=54,219) | 266 | Primary cis-pQTL Mendelian randomization instruments (178 genes), GTEx tissue eQTL colocalization PP.H4 >= 0.8 (94 genes), and human `Age*Sex` sex-dimorphic plasma aging (196 genes). |
| Human CRISPRi Perturb-seq (Replogle 2022) | 793 | Empirical human CRISPRi knockdown transcriptomes across diploid non-cancer RPE1 (235 genes) and genome-wide K562 (558 additional), with empirical SenMayo SASP shifts and 1-hop SIGNOR causal concordance. |
| NIH GTEx v8 Cross-Tissue Aging DEGs (2021) | 559 | Organ-specific Up/Down human chronological aging signatures across all 10 HALO organs (20-29 vs 30-79 decades; 255 genes, flagging 72 cross-organ discordant genes). |
| Single-Cell Human Immune Aging Clocks (Li 2025 Nature Aging) | 206 | Elastic-net aging clock weights across 5 circulating human immune lineages (`B`, `NK`, `MONO`, `CD8T`, `CD4T`), flagging 21 lineage-divergent aging genes including `MIF` and `CCND3`. |
| Nonlinear Human Multi-Omic Aging Waves (Shen 2024 Nature Aging) | 668 | Longitudinal human multi-omic trajectory clusters (201 age-60 rapid-rise, 35 age-60 rapid-drop) plus published Age ~44 Crest 1 (469) and Age ~60 Crest 2 (280) intervention timing waves. |
| SWISS100 Human Centenarian Plasma Proteome (Delhaes 2026 Aging Cell) | 78 | Olink plasma proteins across 100+y centenarians, hospitalized 80-90y geriatric patients, and 30-60y healthy adults separating 22 youth-preserved centenarian proteins (`IL1A`, `IL1RN`, `DPP4`) from 39 universal geriatric aging markers (`GDF15`, `IL6`). |
| NIH LINCS L1000 Human Drug Signatures (GEO GSE92742) | 587 | Empirical human cell-line consensus mRNA perturbation signatures matched to 246 clinical drugs, 107 SIGNOR modulators, and 299 DrugAge geroprotectors, with SenMayo SASP suppression and 10-organ GTEx trade-offs. |
| DNA Methylation Aging & Mortality (Bernabeu 2023, Horvath 2013) | 453 | Epigenome-wide linear and non-linear age CpGs, all-cause mortality CpGs (N=18,413), and Horvath / cAge clock weights. |
| UniProtKB & AlphaFold DB v6 | 1,057 | Reviewed human protein accessions, 3D AlphaFold structural order (pLDDT), disorder fraction, and experimental PDB counts. |

### Clinical drugs, human safety & cell-type expression
| Source | Records | What it tells you |
| --- | ---: | --- |
| Open Targets Platform (26.09) | 1,060 | Drug tractability (small-molecule, antibody, PROTAC), clinical drugs, DepMap essentiality, and safety liabilities. |
| Open Targets / ChEMBL Indications (26.09) | 255 | Separates non-oncology approved/clinical targets from oncology-only targets across all 255 clinical-stage HALO genes. |
| Open Targets / ChEMBL Drug MoA (26.09) | 255 | Inhibitor vs. agonist directionality for clinical drugs, checked against human plasma aging and SMR direction. |
| Open Targets / ChEMBL Drug Warnings & FDA FAERS (26.09) | 1,117 | Real-world human market withdrawals (31), FDA Black-Box Warnings (133), top FDA FAERS adverse-event signals (484 drugs), and ClinPGx pharmacogenomic variants (136 drugs) enabling shared-FAERS and shared-PK/ADME 2-drug overlap detection. |
| MetaMEx Human Exercise & Physical Inactivity (Pillon 2020) | 1,052 | Random-effects meta-analysis across 66 human skeletal-muscle clinical trials (chronic resistance/endurance training, acute exercise, and bed-rest disuse), classifying LINCS L1000 drugs into 107 exercise mimetics vs. 83 disuse mimetics. |
| Human OSKM Partial Reprogramming (Gill 2022 eLife) | 254 | Human dermal fibroblast genes temporarily downregulated (176), temporarily upregulated (60), or persistently expressed (18) during maturation-phase transient reprogramming. |
| SenePy In-Vivo Human Single-Cell Senescence (Sanborn 2025) | 876 | 45 primary in-vivo human organ cell-type senescence signatures (72 Universal Human SenePy genes, 178 human hippocampus senescent, 592 multi-tissue). |
| B3DB Blood-Brain Barrier Permeability (Meng 2021) | 285 | Experimental BBB+/BBB- classification and numerical logBB across HALO clinical, SIGNOR, LINCS L1000, and DrugAge drugs separating CNS-penetrant brain candidates from peripherally restricted CNS-sparing compounds. |
| Clonal Hematopoiesis CHIP Guard (Kar 2022 UKB N=200,453) | 29 | Somatic CHIP driver carrier counts and median VAF (16 HALO genes including DNMT3A, PPM1D, TP53, ATM, SRSF2, JAK2) plus prioritized germline CHIP susceptibility loci (TERT, ATM, PARP1, CCND3) flagging clone-expansion risk in older trial participants. |
| Experimental Senolytic Ground Truth (Smer-Barreto 2023) | 280 | Experimental senolytic screening corpus separating 13 peer-reviewed senolytics, 8 patent-claimed senolytics, and 259 tested background negatives across HALO drug registries. |
| Multi-Ancestry Organ Proteomic Clocks (Wang 2026 N=48,393) | 284 | Multi-ancestry organ plasma aging clocks across UK Biobank, China Kadoorie Biobank, and Nurses' Health Study (29 clock proteins including 15 organ-specific and 19 three-continent PC1 loadings). |
| Telomere Length Genetics (Codd 2021 UKB N=472,174) | 31 | UK Biobank LTL GWAS sentinels, fine-mapped causal loci (26), and N=200k rare-LoF exome burden genes (8) separating cancer-lengthening risk (`TERF1`, `SAMHD1`, `POT1`, `PML`) from attrition-CAD/fibrosis risk (`TERT`, `ATM`, `TP53`, `TYMS`). |
| Human Skeletal Muscle Single-Cell Aging Atlas (Kedlian 2024) | 605 | Single-cell (524) and single-nucleus (341) aging differential expression across 17 human donors aged 15-75: MuSC stem cells (119), myofibers (217), NMJ/MTJ/Schwann (56), stroma (243), vascular (216), and immune (290). |
| SASP Atlas Proteomic Secretome (Basisty 2020, CC0 1.0) | 241 | Mass-spectrometry secreted senescence proteins and exosome cargo in primary human fibroblasts and renal epithelial cells: 205 upregulated, 44 core soluble SASP across IR/RAS/ATV inducers, 31 exosome SASP cargo up, and 36 depleted. |
| SEA-AD Aged Human Brain Atlas (Gabitto 2024) | 384 | Human cortical vulnerable Sst/Pvalb interneuron enrichments (68 dual-enriched, 43 dual-depleted including `GRIK2` -38.1, `SYT1` +17.9, `ATG7` +14.9) plus microglia plaque-induced (4), interferon-stimulated (15), and AD GWAS (12) modules. |
| Human Heart snRNA + snATAC Aging Atlas (Read 2024) | 238 | Age-associated cardiac snRNA-seq DEGs and snATAC-seq TF motif enrichments (FDR <= 0.1; 98 primary, 99 6-study 74-donor meta-analysis, 76 ATAC motif TFs; 187 cardiomyocyte, 47 fibroblast, 31 vascular, 33 immune; 98.3% missed by GTEx bulk Heart). |
| Human White Adipose snRNA Aging Atlas (Whytock 2024) | 191 | Older vs Younger snRNA-seq DEGs (p_val_adj < 0.05) across 6 human subcutaneous adipose clusters (114 pre-adipocytes, 75 mature adipocytes, 23 stem, 33 vascular, 7 macrophage; 46 WHR-correlated; 97.9% missed by GTEx bulk Adipose). |
| Human Skin Fibroblast scRNA Aging Atlas (Sole-Boldo 2020) | 137 | Age-related differential expression across 4 human dermal fibroblast subpopulations (69 secretory-reticular, 57 pro-inflammatory, 56 secretory-papillary, 73 mesenchymal; 83 Bonferroni sig; 94.9% missed by GTEx bulk Skin). |
| GRCh38 DNA Architecture & AAV Delivery Fit (Ensembl 115 + Reactome 98 + ClinVar) | 1,060 | Exact GRCh38 genomic coordinates, coding DNA size & AAV fit (917 single AAV <=3.3 kb), 99 DNA repair crew, 69 chromatin, 29 telomere, 18 mitochondrial biogenesis, and 35 ClinVar premature-aging/progeroid syndrome genes. |
| GRCh38 Canonical Exon Loci & ClinVar Edit Chemistry (RefSeq + ClinVar 2026-12) | 1,060 | Canonical GRCh38 exon intervals (avg 12.7 exons/gene), TSS, CDS bounds, and complete per-gene ClinVar >=1-star pathogenic variant editability counts (58,265 variants across 480 genes: 9,042 ABE, 3,266 CBE, 44,327 prime/short-indel, 1,630 structural). |
| GRCh38 Nucleotide-Level Variants & Aging CpGs (ClinVar + LongevityMap + Bernabeu + Horvath) | 4,938 | Exact locus-verified GRCh38 markers plotted on the interactive Gene-Locus Track: 4,293 ClinVar pathogenic variants, 110 locus-verified LongevityMap alleles, and 535 Horvath/Bernabeu aging and mortality CpGs (163 within +-2 kb gene promoters). |
| ENCODE SCREEN V3 Regulatory Elements (Moore 2020) | 23,906 | Plotted human GRCh38 promoters (PLS), proximal/distal enhancers (pELS/dELS), and CTCF insulators across 1,056 aging gene loci. |
| GRCh38 Coding Base & Prime-Editor Guide Designs (Ensembl GRCh38) | 4,403 | Sequence-verified 20-nt spacers, PAMs, editing windows, and bystander counts for ClinVar pathogenic and LongevityMap coding variants. |
| Constraint-Plasticity Genomic Regimes (ENCODE V3 + gnomAD + 6-Tissue Somatic) | 1,060 | Uncapped ENCODE V3 cCRE counts (57,528 total) and 4-regime classification across all 1,060 genes: 381 Safe Editable Subspace, 139 Locked Clonal Drivers, 289 Essential Hubs, and 251 Peripheral loci. |
| Epigenetic & Cis-Regulatory CRISPR Guides (Ensembl GRCh38) | 1,787 | Sequence-verified SpCas9 guides (`dCas9-TET1`, `CRISPRoff`, `CRISPRi/a`) with ready-to-order IDT BsmBI forward and reverse cloning oligos covering all 535 aging CpGs and 1,252 promoters/enhancers. |
| JASPAR 2024 Aging TF Binding Motifs (Rauluseviciute 2024) | 10,721 | High-confidence GRCh38 TF motifs across all 1,787 aging CpGs and ENCODE cCREs (164 matrices, 679 CpG-spanning, 6,125 overlapping CRISPR guides). |
| ENCODE4 rE2G 3D Enhancer Loops & Organ-Selective Guides (Gschwind 2023) | 6,372 | GRCh38 3D distal enhancer-to-gene links across 953 HALO genes and 7 adult human organs, plus 1,457 sequence-verified SpCas9 NGG guides and BsmBI oligos for clean 1-organ-specific bystander-free enhancers (548 genes). |
| Ying 2024 Causal Epigenetic Clocks (DamAge / AdaptAge / CausAge) | 2,390 | EWMR-validated human CpGs on GRCh38 separating 1,089 damaging DamAge CpGs (85 HALO-gene CRISPR guides) from 999 protective AdaptAge and 585 CausAge CpGs. |
| ENCODE4 Experimental CRISPRi Enhancer Ground Truth (Gschwind 2023/2025) | 2,038 | Wet-lab CRISPRi enhancer perturbations across 238 HALO genes and 5 human cell types (109 significant hits across 56 genes, 36 overlapping ENCODE4 rE2G 3D loops; MIT License). |
| GTEx v8 Human Aging Alternative Splicing (Garcia-Perez 2023) | 434 | Statistically significant GRCh38 age-altered SUPPA2 splicing events (SE, RI, A5, A3, AF, AL, MX) across 262 HALO genes and 46 human tissues (97 multi-tissue; CC BY 4.0). |
| Pan-Tissue Normal Human Somatic Clonal Selection (6 CC BY 4.0 Tissues) | 122 | Somatic clonal expansion across 72 HALO genes and 6 normal aging human tissues: Blood CHIP/HSCs (Kar 2022 + Lawson 2025), Oral epithelium (Lawson 2025), Esophagus (Abby 2023), Stomach (Coorens 2025), Bladder (Calvet 2025), and Male germline/sperm (Neville 2025); 30 multi-tissue drivers led by `ARID1A`, `PPM1D`, `TP53`. |
| Nuclear Control of Human mtDNA (Chong 2022 & Gupta 2023 UKB) | 65 | UK Biobank nuclear genes controlling human mitochondrial DNA copy number and heteroplasmy (13 GWAS, 50 rare-variant ExWAS led by `SAMHD1` p=2.63e-19, 5 heteroplasmy loci). |
| Normal Aging Human Stomach Somatic Mutations (Coorens 2025 Nature) | 29 | Somatic driver mutations accumulating in normal aging human gastric epithelium beyond blood CHIP (127 mutations, 10 recurrent multi-donor drivers led by `ARID1A`, `CTNNB1`, `ARID1B`). |
| Transient Human OSKMLN Cell Reset (Sarkar 2020 Nature Communications) | 128 | Non-integrative mRNA transient reprogramming in aged primary human fibroblasts (59) and endothelial cells (72; 27 consensus genes also confirmed in Gill 2022). |
| Open Targets Age-Related Disease Proxies (26.09) | 1,155 | Strictly human genetic and clinical trial links across 559 genes and 12 major age-related diseases. |
| Open Targets / GTEx Organ Expression (26.09) | 1,058 | Adult human baseline median TPM across 10 aging organ systems (brain, heart, vascular, lung, liver, kidney, muscle, adipose, immune, skin). |
| Human Protein Atlas Single-Cell (26.0) | 1,058 | Single-cell expression across 155 primary human cell types, Tau specificity, and toxicity-sensitive cell baselines. |
| ClinicalTrials.gov v2 Aging Trials | 124 | Interventional clinical trials in aging, frailty, and age-related diseases, including structured `whyStopped` notes for failed trials. |
| NCBI ClinVar | 1,669 | Exact human gene-to-inherited-condition links across 522 HALO genes. |

### Non-human animal models (strictly separated)
| Source | Records | What it tells you |
| --- | ---: | --- |
| Open Targets / IMPC-MGI Mouse Knockouts (26.09) | 891 | Viable vs. developmentally lethal mouse knockouts, extended-lifespan models (9), and premature-aging phenotypes. |
| HAGR DrugAge (build 5) & NIA ITP | 3,423 | Model-organism lifespan assays across 1,046 compounds, highlighting 54 compounds across 164 multi-site NIA ITP mouse cohorts. |
| HAGR GenDR (build 4) | 36 | Evolutionary dietary-restriction genetic manipulation orthologs mapped from worm, fly, yeast, and mouse studies. |
| Cross-Mammal Somatic DNA Mutation Rates (Cagan 2022 Nature) | 15 | Comparative annual somatic DNA mutation rates across 15 mammals vs. lifespan (Human 47.1/yr vs. Mouse 796.4/yr; strictly separated as non-human comparative genomics). |
| 61-Mammal Longevity DNA Evolution (Kowalczyk 2020 eLife) | 146 | Comparative DNA evolutionary rate correlations across 61 mammalian genomes (69 tightly protected, 67 rapidly adapted, 10 dual 3L+ELL; strictly separated as non-human comparative genomics). |

---

## 5. Exploring HALO from code or AI agents

### Python client (zero external dependencies)

```python
from halo_aging import HaloClient

# Uses local frontend/pages-dist/data if present, or streams directly from GitHub Pages
client = HaloClient()

# Inspect a gene profile
foxo3 = client.gene("FOXO3")
print(foxo3["symbol"], foxo3["structure"]["structural_class"], foxo3["structure"]["mean_plddt"])

# Run the human translational filter in one call
tier1 = client.query_targets(
    non_oncology_only=True,
    non_essential_only=True,
    zero_safety_flags=True,
    plasma_aligned=True,
    no_trial_failures=True,
)
print([g["symbol"] for g in tier1])
```

### Command line (`halo-aging`)

```bash
pip install -e .
halo-aging summary
halo-aging gene IL1R1
halo-aging query --non-oncology --non-essential --zero-safety --plasma-aligned --no-trial-failures
halo-aging table human-aging-transcriptomics --limit 10
```

### AI agents (`halo-mcp`)

Point any MCP-compatible agent client at `halo-mcp` (or `.venv/bin/python -m backend.app.services.mcp`). The server exposes 21 read-only JSON-RPC tools (including `halo.dna_planner`, `halo.dna_locus`, `halo.discovery_frontier`, `halo.stress_test`, `halo.organ_drug_balance`, `halo.optimize_regimen`, `halo.drug_scorecard`, and `halo.compare_drugs`) backed by the exact same checksummed files as the website. See [examples/README.md](../examples/README.md) for a working Python MCP client example.
