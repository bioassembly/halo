# HALO Quantitative Validation Benchmark

Reproducible evaluation generated directly from HALO's pinned open-license datasets via `scripts/benchmark_geroprotectors.py` (no external network calls, deterministic output).

## 1. Independent DrugAge 5 Compound Enrichment (226 SIGNOR Compounds)

Compares the **11 HAGR DrugAge 5 lifespan-extending compounds** mapped into SIGNOR 4.0 (`capecitabine, chloramphenicol, chloroquine, cortisone, creatine, everolimus, metformin, sirolimus, trametinib, valproic acid, wortmannin`) against the remaining **215 non-DrugAge SIGNOR compounds** using two-sided tie-corrected Mann-Whitney U tests and AUROC.

| Mechanistic cascade metric (2-hop SIGNOR) | DrugAge median (mean) | Other median (mean) | AUROC | Mann-Whitney p |
|---|---:|---:|---:|---:|
| Reactome aging hallmarks reached | 10.0 (7.727) | 8.0 (7.056) | **0.515** | 8.61e-01 |
| Downstream aging genes reached | 35.0 (77.455) | 35.0 (73.451) | **0.513** | 8.81e-01 |
| Net CellAge anti-senescence score | 9.0 (27.364) | 13.0 (24.753) | **0.513** | 8.86e-01 |
| SenMayo in-vivo SASP genes suppressed | 0.0 (0.818) | 1.0 (1.34) | **0.426** | 3.83e-01 |
| Human plasma aging biomarkers moved counter-aging | 9.0 (12.727) | 7.0 (11.842) | **0.521** | 8.13e-01 |

> **Empirical interpretation:** Across all 226 SIGNOR compounds that already act on HALO aging genes, raw 2-hop cascade breadth or reach does **not** separate the 11 DrugAge 5 compounds from the remaining 215 SIGNOR modulators (AUROC 0.43 to 0.52, all p > 0.38). Many non-DrugAge SIGNOR modulators are closely related PI3K/mTOR/MAPK inhibitors (such as `dactolisib`, `Temsirolimus`, `Ku-0063794`, `VX-745`) that have not yet been tested in DrugAge, while several DrugAge hits (`creatine`, `chloramphenicol`, `cortisone`) have sparse SIGNOR annotation. This null result directly motivates HALO's core design: **ranking compounds by network degree alone is insufficient; context-specific signed signature reversal (Section 2) paired with human clinical safety and biomarker filters (Section 3) is required.**

### 1B. NIA Interventions Testing Program (ITP) Multi-Site Mouse Ground Truth (Non-Human)

Within HAGR DrugAge build 5, **54 compounds** across **164 multi-site UM-HET3 mouse cohorts** were tested by the NIH/NIA Interventions Testing Program (Jackson Lab, UMich, UTHSCSA): **11 positive**, **2 sex-dimorphic** (`16-alpha-hydroxyestradiol`: M +15%, F -7%, `Canagliflozin`: M +14%, F +1%), **38 non-significant**, and **3 decreased** (`4-phenylbutyrate`, `Mycophenolic acid`, `Nebivolol`).

- **NIA ITP positive compounds:** **Rapamycin** (M +23%, F +26%), **Acarbose** (M +22%, F +5%), **17‐alpha‐estradiol** (M +19%, F +1%), **Captopril** (M +14%, F +5%), **Astaxanthin** (M +12%, F +3%), **Nordihydroguaiaretic acid** (M +12%, F +0%), **(R/S)-1,3-butanediol** (M +9%, F +1%), **Aspirin** (M +8%, F +1%), **Meclizine** (M +8%, F +3%), **Protandim** (M +7%, F +3%), **Glycine** (M +6%, F +4%)
- **Notable NIA ITP non-significant results (filtering hype from reproducible mammalian lifespan extension):** `Metformin` (F 0% NS, M +7% NS in UM-HET3 mice despite worm/inbred-mouse hits), `Resveratrol`, `Fisetin`, `Curcumin`, `Nicotinamide riboside`, `Alpha-ketoglutarate`, `Green tea extract`, `MitoQ`, `Simvastatin`, `TM5441` (PAI-1 inhibitor) and `MIF098` (CD74/MIF antagonist).

## 2. Aging Transcriptomic Signature Reversal Benchmarks

### A. mTOR Hyperactivation vs Autophagy Signature (Bidirectional Up + Down)
- Matched: 10 up, 8 down.
- Top 5 reversing compounds: **ALPELISIB** (net +11, 11 rev / 0 agg, DrugAge: Alpelisib), **COPANLISIB** (net +11, 11 rev / 0 agg), **INAVOLISIB** (net +11, 11 rev / 0 agg), **PERHEXILINE** (net +10, 10 rev / 0 agg), **RIDAFOROLIMUS** (net +10, 10 rev / 0 agg)
- Top 3 upstream master switch regulators: **MTOR** (inhibit, net +6), **AKT1** (inhibit, net +5), **MAPK3** (inhibit, net +4)

### B. Replicative Senescence Signature (Bidirectional Up + Down)
- Matched: 10 up, 10 down.
- Top 5 reversing compounds: **AZENOSERTIB** (net +6, 8 rev / 2 agg), **ADAVOSERTIB** (net +6, 8 rev / 2 agg), **PELABRESIB** (net +6, 6 rev / 0 agg), **APABETALONE** (net +6, 6 rev / 0 agg), **BIRABRESIB** (net +6, 6 rev / 0 agg)
- Top 3 upstream master switch regulators: **CDK2** (activate, net +4), **MYC** (activate, net +4), **PLK1** (activate, net +3)
- *Safety interpretation:* Reversing a pure cell-cycle arrest signature surfaces pro-proliferative drivers (`MYC`, `CDK2`), illustrating why HALO pairs signature reversal with cancer-driver, DepMap essentiality and non-oncology clinical filters rather than relying on transcriptomic reversal alone.

### C. SenMayo In-Vivo SASP Panel (Single-List Directional Reversal)
- Matched: 11 of 16 probe genes.
- Top 5 SASP-suppressing compounds: **ALVOCIDIB** (net +3, 4 suppressed / 1 aggravated), **ARRY-797** (net +3, 4 suppressed / 1 aggravated), **DINACICLIB** (net +3, 4 suppressed / 1 aggravated), **LOSMAPIMOD** (net +3, 4 suppressed / 1 aggravated), **ACUMAPIMOD** (net +3, 4 suppressed / 1 aggravated)

## 3. Multi-Layer Human Translational Target Funnel (1,060 Genes)

Quantifies how HALO's orthogonal human safety, non-oncology trial precedence, blood plasma biomarker (Oh 2023 + UKB ProtAge) and viable mouse KO layers progressively narrow 1,060 aging genes to trial-ready candidates.

| Filter stage | Remaining genes | % of atlas |
|---|---:|---:|
| All HALO human aging genes (GenAge + CellAge) | **1060** | 100.0% |
| With clinical-stage drug (Open Targets 26.09 / ChEMBL) | **255** | 24.1% |
| Non-oncology clinical trial precedence | **189** | 17.8% |
| + Non-essential in human cells (DepMap CRISPR) | **154** | 14.5% |
| + Zero safety liabilities and non-cancer driver | **66** | 6.2% |
| + Age-associated human blood plasma biomarker (Oh 2023 / UKB ProtAge) | **23** | 2.2% |
| + Viable adult mouse KO model (IMPC/MGI, non-human) | **13** | 1.2% |
| + Zero safety/efficacy clinical trial stops (ClinicalTrials.gov v2) | **10** | 0.9% |
| + Drug MoA direction counter-aging vs human plasma (ChEMBL / Oh 2023) | **5** | 0.5% |

### ClinicalTrials.gov Failure Catch (3 candidates excluded at Stage 8)

- **CTGF** (1 lack of efficacy): NCT03955146 (PAMREVLUMAB): Study did not meet its primary endpoint.
- **MAPT** (1 lack of efficacy): NCT03712787 (TILAVONEMAB): Discontinued because of lack of efficacy in the parent study (Study M15-566; NCT02880956).
- **NGF** (1 safety/toxicity): NCT03285646 (FASINUMAB): Due to implementation of an urgent safety measure, enrollment and dosing in R475-PN-1612 was stopped; enrolled participants entered the 2...

### Final Tier-1 Candidates (10 genes passing Stages 1-8; top 5 also pass Stage 9 MoA-vs-plasma concordance)

| Gene | Layers | Clinical scope | Drug MoA & plasma fit | Human plasma aging | AlphaFold v6 / PDB | Top single-cell (Cardio / Neuron nCPM) | Blood/GTEx aging mRNA |
|---|---:|---|---|---|---|---|---|
| **MIF** | 5/10 | non oncology approved | inhibitor only (counter aging) | increases | well ordered (pLDDT 98.6, 118 PDB) | parietal cells (17.8 / 26.7) | blood down Z=-9.6; **discordant vs plasma** |
| **IL1R1** | 4/10 | non oncology approved | inhibitor only (counter aging) | increases | well ordered (pLDDT 83.9, 5 PDB) | neutrophils (7.7 / 2.0) | GTEx 1t |
| **TLR2** | 4/10 | non oncology clinical | inhibitor only (counter aging) | increases | well ordered (pLDDT 87.9, 7 PDB) | neutrophils (0.6 / 0.6) | none |
| **PLA2G2A** | 3/10 | non oncology clinical | inhibitor only (counter aging) | increases | well ordered (pLDDT 91.0, 17 PDB) | paneth cells (7.3 / 0.0) | GTEx 1t |
| **AKR1B1** | 3/10 | non oncology approved | inhibitor only (counter aging) | increases | well ordered (pLDDT 98.3, 177 PDB) | syncytiotrophoblasts (42.8 / 23.2) | blood down Z=-9.4; **discordant vs plasma**; GTEx 2t |
| **DPP4** | 5/10 | non oncology approved | inhibitor only (pro aging caution) | decreases | well ordered (pLDDT 96.2, 117 PDB) | prostatic glandular cells (57.3 / 4.4) | blood down Z=-11.7; GTEx 1t |
| **TYK2** | 4/10 | non oncology approved | inhibitor only (pro aging caution) | decreases | well ordered (pLDDT 81.8, 52 PDB) | neutrophils (28.4 / 14.7) | GTEx 1t |
| **BLK** | 4/10 | non oncology clinical | inhibitor only (pro aging caution) | decreases | well ordered (pLDDT 81.6, 0 PDB) | b-cells (0.0 / 0.3) | blood down Z=-11.9 |
| **CD40LG** | 3/10 | non oncology clinical | inhibitor only (pro aging caution) | decreases | well ordered (pLDDT 82.6, 8 PDB) | t-cells (0.0 / 0.0) | none |
| **ELN** | 3/10 | non oncology clinical | modulator other | protage only [ProtAge] | highly disordered (pLDDT 35.8, 0 PDB) | thymic myoid cells (2.6 / 16.9) | none |

## 4. Multi-Omic Structural, Single-Cell and Compartment-Divergence Audit

### 4A. 3D Structural Druggability (UniProtKB Swiss-Prot + AlphaFold DB v6, CC BY 4.0)

- Coverage: **1057** of 1,060 HALO human proteins (**576** well-ordered, **313** mixed-domain, **159** highly disordered; **877** with experimental PDB structures).
- **Stage-9 validation:** All 5 Stage-9 counter-aging candidates (`IL1R1`, `TLR2`, `AKR1B1`, `MIF`, `PLA2G2A`) independently score **well-ordered** with experimental PDB crystal/cryo-EM structures (`stage9_all_well_ordered=True`), whereas classic longevity transcription factors such as `FOXO3` are **69.1% intrinsically disordered** (mean pLDDT `50.7`, `7` PDB domains).

### 4B. Single-Cell Toxicity Windows (Human Protein Atlas 26.0, 155 Cell Types, CC BY 4.0)

- Coverage: **1058** of 1,060 HALO genes across 155 primary human cell types (**126** cell-type specific Tau >= 0.85, **207** lineage-enriched, **722** broad).
- **Clinical toxicity benchmark:** `BCL2L1` (BCL-xL, navitoclax target) peaks in **`platelets`** at **`476.1 nCPM`** (Tau `0.325`), directly capturing the human clinical mechanism of navitoclax dose-limiting thrombocytopenia. By contrast, Stage-9 candidates such as `TLR2` and `PLA2G2A` maintain very low baseline cardiomyocyte and brain-neuron expression.

### 4C. Blood mRNA vs Circulating Plasma Protein Aging Divergence (Peters 2015 + Yamamoto 2022 + Oh 2023)

- Human aging transcriptomics coverage: **635** HALO genes (**122** Bonferroni-replicated in N=14,983 whole blood, **55** replicated in human cerebellum/frontal cortex, **98** with GTEx V8 age variance across >=3 tissues, **22** age-heteroscedastic). Strictly separated non-human dietary restriction orthologs (HAGR GenDR Build 4): **36** genes.
- **Key empirical finding (compartment divergence):** Across the **40 HALO genes** that are both Bonferroni-replicated in human whole-blood mRNA (Peters 2015) and significantly age-associated in human blood plasma protein (Oh 2023), **23 (57.5%) move in opposite directions** (`6` concordant up, `11` concordant down, `23` discordant).
- Notably, **two of the five Stage-9 counter-aging targets (`MIF` and `AKR1B1`)** increase in circulating human plasma with age yet **strongly decrease in human whole-blood mRNA and human brain mRNA** (`MIF`: blood Z=-9.56, cerebellum/frontal cortex down; `AKR1B1`: blood Z=-9.45, frontal cortex down), while `CDKN1A` (p21) increases in blood mRNA (Z=+7.16) yet decreases in circulating plasma. Treating leukocyte mRNA as a direct proxy for circulating plasma protein pharmacodynamics fails on more than half of replicated human aging biomarkers.

### 4D. Human DNA Methylation Aging & All-Cause Mortality CpGs (Bernabeu 2023 + Horvath 2013)

- Coverage: **453** of 1,060 HALO genes (**55** epigenome-wide significant all-cause mortality CpG genes in N=18,413 Generation Scotland `coxme` models, **23** Horvath 2013 pan-tissue 353-CpG clock genes including `PRKAA2` and `CLOCK`, **74** Bernabeu `cAge` clock genes, **265** linear age-EWAS genes and **289** non-linear `CpG^2` age-EWAS genes including `MTOR`, `MIF`, `CDKN1A` and `BCL2L1`).
- Strongest human all-cause mortality DNA methylation loci in HALO: **NFE2L1** (`cg27050612:HR=0.12`), **RRM2** (`cg01695954:HR=0.19`), **HIPK2** (`cg25748521:HR=0.19`), **NADK** (`cg09182189:HR=0.19`), **GRK6** (`cg23327334:HR=0.19`), **HSPB1** (`cg07571951:HR=5.00`), **LMNA** (`cg18844158:HR=0.20`), **NCOR2** (`cg26905523:HR=0.21`).

## 5. HALO-Bench: Target Risk Check, UKB-PPP cis-pQTLs, CRISPRi Perturb-seq & Combination Safety

### 5A. 10-Point Target Risk Check Distribution (Inhibition Mode)

- Across all **1,060 HALO genes**: **154 ready**, **642 caution**, **264 high risk**.
- Across the **255 clinical-stage targets**: **33 ready**, **141 caution**, **81 high risk**.
- **Non-circular ClinicalTrials.gov safety-stop enrichment (9 biological checks excluding trial history):** targets with safety-stopped human trials (n=14, median risk score 3.5) vs. trial-linked targets without safety stops (n=110, median 4.0): **AUROC = 0.350** (Mann-Whitney p = 6.38e-02). This non-significant separation confirms that preclinical biology filters and ClinicalTrials.gov human stop histories carry non-redundant safety information and must be audited together.

| Exemplar gene (inhibit) | Verdict | Pass / Caution / Fail / Unknown | UKB cis-pQTL | Human Age*Sex dimorphic |
|---|---|---|---|---|
| **BCL2L1** | `high_risk` | 4 / 1 / 3 / 2 | none | YES |
| **IL1R1** | `caution` | 7 / 1 / 1 / 1 | rs2287047 | YES |
| **TLR2** | `ready` | 7 / 1 / 0 / 2 | none | no |
| **MTOR** | `caution` | 2 / 4 / 1 / 3 | none | no |
| **FOXO3** | `high_risk` | 3 / 2 / 3 / 2 | none | no |
| **MIF** | `caution` | 6 / 2 / 1 / 1 | rs2330634 | YES |
| **AKR1B1** | `caution` | 5 / 3 / 0 / 2 | rs2229542 | YES |

### 5B. UK Biobank Pharma Proteomics (Sun 2023 Nature, N=54,219, CC BY 4.0)

- Coverage: **266** HALO human aging proteins assayed on Olink Explore 3072: **178** with genome-wide significant (`p < 1.7e-11`) primary cis-pQTL Mendelian randomization instruments, **94** with cis-pQTL to GTEx tissue eQTL colocalization (`PP.H4 >= 0.8`), **196** with significant human `Age*Sex` sex-dimorphic plasma aging (`p < 1.7e-5`), and **182** with N=54,219 plasma chronological age slopes.

### 5C. Empirical Human CRISPRi Perturb-seq Validation (Replogle 2022 Cell, CC BY 4.0)

- Coverage: **793** of 1,060 HALO human aging genes with empirical CRISPRi knockdown transcriptomes (**235** in diploid non-cancer RPE1 cells, **558** additional in genome-wide K562 cells; **300** strong transcriptome reprogramming hits at `energy_test_p < 0.01` and `>= 10` DE genes).
- **Empirical SenMayo SASP asymmetry:** Knocking down **224** aging genes triggers net SenMayo SASP upregulation (cellular stress/senescence induction), whereas only **9** knockdowns achieve net empirical SenMayo SASP suppression (`CTSB, DPY30, HSPA5, KIF20A, MIF, PTEN, SIN3A, SMC1A, XRCC5`).
- **Empirical CRISPRi vs. SIGNOR 1-hop causal concordance:** Across **57** perturbed genes with empirically shifted direct SIGNOR targets (`|Z| >= 0.25`), **100/182 (54.9%)** match curated SIGNOR polarity at the mRNA level, capturing high transcriptional concordance for transcription factors (e.g., `MYC`: 7/8) alongside post-translational feedback rebound for kinases (e.g., `MTOR`: 1/6 across 3,655 DE genes).

### 5D. Combination Safety & Toxicity Overlap Audit Benchmark

| Drug combination | Safety audit flag | Overlapping critical cell exposure | Warnings | Counter-aging plasma PD | DNAm clock/mortality PD |
|---|---|---|---:|---:|---:|
| **Navitoclax [BCL2/BCL2L1] + Dasatinib-like [SRC/ABL1]** | `high_risk` | Platelets, Cardiomyocytes, Brain neurons, Hepatocytes | 5 | 55 | 57 |
| **sirolimus + trametinib** | `high_risk` | Cardiomyocytes, Brain neurons, Hepatocytes | 8 | 36 | 53 |
| **ANAKINRA + sirolimus** | `high_risk` | Hepatocytes | 6 | 44 | 53 |
| **BEMPEDOIC ACID + metformin** | `high_risk` | Brain neurons, Hepatocytes | 4 | 5 | 5 |

## 6. Cross-Tissue Human Aging & Empirical NIH LINCS L1000 Perturbation Audit

### 6A. Cross-Organ Discordance in Human Aging (NIH GTEx v8, 10 Organs)

- Coverage: **559** `(organ, gene)` age-decade directional records across **255** HALO human aging genes and all **10** HALO organ systems (20-29 vs 30-79 decades).
- **Cross-organ aging flips:** **72** HALO genes (28.2% of profiled genes) move in opposite chronological aging directions across human organs (up with age in at least one organ and down with age in another), proving that single-tissue directional assumptions cannot generalize across human organs.

### 6B. Empirical Drug-Induced Cross-Organ Trade-Offs (NIH LINCS L1000, 587 HALO Compounds)

- Coverage: **587** HALO compounds (**246** clinical drugs, **107** SIGNOR modulators, **299** DrugAge geroprotectors) matched to empirical human cell-line consensus mRNA perturbation signatures (NCBI GEO `GSE92742` / `GSE70138`).
- **The 84.7% cross-organ trade-off trap:** **497 of 587 (84.7%)** compounds reverse chronological aging genes in at least one human organ while aggravating aging genes in another organ. Only **43** compounds (**16** clinical drugs) reverse 2+ organs with zero aggravated organs.
- **SIGNOR 2-hop vs. LINCS L1000 empirical human mRNA concordance:** Across **186** matched clinical/SIGNOR compounds with overlapping 2-hop predicted and empirically measured HALO genes, **644/1297 (49.7%)** gene shifts match curated SIGNOR polarity at the human mRNA level, while the remaining 50.3% reflect compensatory transcriptional feedback and cell-context divergence.

#### Top Zero-Organ-Aggravation Clinical Drugs (Reverses 2+ GTEx Organs, 0 Aggravated)

| Clinical drug | Stage | Non-oncology | Organs reversed | Net organ score | SenMayo SASP net |
|---|---|---|---:|---:|---:|
| **CERITINIB** | PHASE_4 | No | 8 (brain, heart, vascular, lung) | +26 | -3 |
| **RACECADOTRIL** | PHASE_4 | Yes | 6 (brain, heart, vascular, lung) | +29 | +1 |
| **ESTRADIOL ACETATE** | APPROVAL | No | 6 (brain, vascular, lung, liver) | +23 | +1 |
| **CARMUSTINE** | APPROVAL | Yes | 6 (brain, heart, vascular, lung) | +17 | +3 |
| **SOTRASTAURIN** | PHASE_2 | Yes | 5 (brain, vascular, lung, liver) | +16 | +4 |
| **ACITRETIN** | PHASE_4 | Yes | 5 (vascular, lung, liver, muscle) | +14 | -3 |
| **AT-9283** | PHASE_3 | No | 5 (brain, kidney, adipose, immune) | +12 | +0 |
| **VELIPARIB** | APPROVAL | No | 4 (lung, kidney, immune, skin) | +17 | +0 |

#### Complementary 2-Drug Organ Trade-Off Balancing Exemplars

| Anchor drug | Anchor aggravated organs | Clinical partners found | Top clinical partner | Rescued organs | Remaining aggravated | Combined net |
|---|---|---:|---|---|---|---:|
| **dexamethasone** | brain, kidney, adipose | 83 | **DOXYCYCLINE** (non-onc) | adipose, brain, kidney | None (0) | +21 |
| **ALPELISIB** | muscle | 14 | **TORCETRAPIB** (non-onc) | muscle | None (0) | +25 |
| **metformin** | heart, muscle | 48 | **ALECTINIB HYDROCHLORIDE** | heart, muscle | None (0) | +34 |
| **Rapamycin** | brain, lung, muscle | 18 | **TORCETRAPIB** (non-onc) | brain, lung, muscle | kidney | +1 |

### 6C. Human Clinical Pharmacovigilance & FDA FAERS Grounding (Open Targets 26.09 / ChEMBL, CC0 1.0)

- Coverage: **1117** HALO clinical drugs, SIGNOR modulators, and LINCS compounds mapped by exact ChEMBL ID with parent-molecule fallback: **31** market-withdrawn drugs, **133** FDA Black-Box Warning drugs with ChEMBL toxicity classes, **484** drugs with statistically significant FDA FAERS post-marketing adverse-event signals (top 12 MedDRA terms by LLR), and **136** drugs with clinical pharmacogenomics (ClinPGx) variants.
- **Chronic repurposing impact:** Adding real-world FDA Black-Box Warning and withdrawal filtering narrows zero-aggravation clinical drugs from **16** broad clinical hits to **15** non-boxed, non-withdrawn clinical candidates while surfacing shared FDA FAERS post-marketing adverse-event overlaps and shared ClinPGx PK/ADME clearance/transporter genes (such as `ABCB1` and `CYP3A4`) automatically on 2-drug longevity pairs.

### 6D. Human Interventional Benchmarks: MetaMEx Exercise / Inactivity & Gill 2022 OSKM Reprogramming (CC BY 4.0)

- **MetaMEx human skeletal-muscle meta-analysis (Pillon et al. 2020, 66 clinical trials, CC BY 4.0):** **1052** HALO genes matched (**580** FDR < 0.05 in at least one modality: **260** chronic resistance training, **30** endurance training, **159** physical inactivity / bed-rest disuse).
- **Human OSKM transient reprogramming (Gill et al. 2022 eLife, CC BY 4.0):** **254** HALO aging genes modulated during fibroblast Maturation Phase Transient Reprogramming (**176** temporarily downregulated, **60** temporarily upregulated, **18** persistently expressed somatic-identity genes).
- **Empirical geroprotector vs. human muscle disuse paradox:** Crossing all 587 NIH LINCS L1000 drugs against MetaMEx identifies **107** exercise-mimetic compounds and **83** disuse-mimetic compounds. Strikingly, flagship mTOR, PI3K, IGF1R, and MEK inhibitors consistently mimic human physical inactivity (`IN <= -4`), explaining translational sarcopenia risk and highlighting resistance-training / anti-inactivity counter-interventions.

| Compound | Resistance training net (conc/disc) | Physical inactivity reversal (rev/mimic) | MetaMEx classification |
|---|---:|---:|---|
| **BMS-754807** | -1 (13/14) | -10 (2/12) | `disuse_mimetic` |
| **LY-294002** | -2 (8/10) | -8 (2/10) | `disuse_mimetic` |
| **Temsirolimus** | -1 (10/11) | -8 (2/10) | `disuse_mimetic` |
| **everolimus** | +13 (20/7) | -6 (4/10) | `disuse_mimetic` |
| **Rapamycin** | +3 (13/10) | -5 (3/8) | `disuse_mimetic` |
| **trametinib** | +3 (12/9) | -4 (2/6) | `disuse_mimetic` |
| **metformin** | +6 (9/3) | +1 (3/2) | `exercise_mimetic` |
| **Fisetin** | +15 (19/4) | +4 (7/3) | `exercise_mimetic` |
| **Resveratrol** | +17 (20/3) | +5 (10/5) | `exercise_mimetic` |
| **gemfibrozil** | +10 (15/5) | +8 (11/3) | `exercise_mimetic` |
| **SB 203580** | +16 (19/3) | +8 (11/3) | `exercise_mimetic` |
| **ESTRADIOL ACETATE** | +0 (11/11) | +11 (15/4) | `exercise_mimetic` |

### 6E. In-Vivo Human Single-Cell Senescence Grounding (SenePy 2025, 45 Primary Cell Types, CC BY 4.0)

- Coverage: **876 of 1,060 (82.6%)** HALO aging genes are detected in at least one of 45 primary in-vivo human organ cell-type senescence signatures (Sanborn et al., *Nature Communications* 2025, DOI `10.1038/s41467-025-57047-7`), expanding in-vivo human senescence annotation more than 26-fold over the 33-gene SenMayo atlas overlap.
- Breakdown: **72** Universal Human SenePy genes (headed by `MMP9` across 14 cell types, `q=8.09e-8`, and HALO Tier-1 translational candidate **`AKR1B1`** across 12 cell types in 5 tissues, `q=4.12e-6`), **178** human hippocampus senescent genes (excitatory neurons, microglia, endothelial, ependymal, choroid plexus), and **592** multi-tissue in-vivo senescent genes.

### 6F. Blood-Brain Barrier Penetration Audit (B3DB, CC0 1.0): The Brain-Reversal BBB Trap

- Coverage: **285** HALO clinical, SIGNOR, LINCS L1000, and DrugAge compounds matched to experimental blood-brain barrier permeability from B3DB (Meng et al., *Scientific Data* 2021, DOI `10.1038/s41597-021-01069-5`): **132** `BBB+` (CNS-penetrant) vs. **153** `BBB-` (peripherally restricted; **71** with numerical `logBB`).
- **Brain-reversal access barrier:** Among **26** LINCS L1000 compounds that appear to reverse GTEx v8 Brain aging mRNA and have B3DB ground truth, **13/26 (50.0%)** are **`BBB-`** (cannot cross the blood-brain barrier, e.g. `Rosuvastatin`, `Pioglitazone`, `Saxagliptin`, `Bezafibrate`), leaving only **13** `BBB+` CNS-penetrant candidates.
- **CNS-sparing peripheral asymmetry:** Conversely, among **15** LINCS L1000 compounds that aggravate Brain aging mRNA in cell lines, **7/15 (46.7%)** are **`BBB-`** (peripherally restricted / CNS-sparing, including `Sirolimus/Rapamycin`, `Trametinib`, `Dasatinib`, `Quercetin`, and `Acarbose`), whereas **8** are **`BBB+`** (true CNS penetration + brain aging aggravation risk, such as `Dexamethasone`, `logBB -0.15`).

### 6G. Single-Cell Human Immune Aging Clocks (Li 2025 Nature Aging) & Whole-Body Optimal Clinical Regimens

- **Single-cell immune aging lineage divergence (Li et al., *Nature Aging* 2025, DOI `10.1038/s43587-025-00819-z`, CC BY 4.0):** **206** HALO aging genes carry elastic-net clock weights across 5 circulating human immune lineages (`B`, `NK`, `MONO`, `CD8T`, `CD4T`): **85** age-accelerating, **100** youthful, and **21** lineage-divergent. Among the **55** multi-lineage genes, **21/55 (38.2%)** flip clock-weight sign across immune cell lineages (including `CCND3` across all 5 lineages and HALO Tier-1 candidate `MIF`: `B +1.96`, `NK +0.85`, `CD4T +0.24` vs. `MONO -1.03`), reinforcing why bulk whole-blood mRNA blurs immune-cell aging polarity.
- **Whole-body optimal 2-drug clinical regimens (approved / Phase 4, non-boxed, non-withdrawn, strict 3-pillar safety):** Searching all pairwise combinations of **34** eligible approved clinical drugs with zero shared targets, zero HPA critical-cell overlap (`>= 15 nCPM`), zero shared top-12 FDA FAERS adverse-event signals, and zero shared ClinPGx PK/ADME clearance/transporter genes yields **26** clean whole-body pairs (0 aggravated organs, muscle-sparing), **10** clean `BBB+` brain/CNS pairs, and **18** clean senomorphic muscle-sparing pairs.

| Translational goal | Clean pairs | Top 3-pillar-safe approved 2-drug regimen | Combined organs reversed / aggravated (net) | Combined SASP net | BBB+ brain |
|---|---:|---|---|---:|---|
| Whole-body healthy aging | 26 | **DOXIFLURIDINE + BENZYDAMINE** | 9 rev (brain, heart, vascular, lung) / 0 agg (+46) | -1 | Yes |
| Brain & CNS (BBB+ required) | 10 | **DOXIFLURIDINE + BENZYDAMINE** | 9 rev (brain, heart, vascular, lung) / 0 agg (+46) | -1 | Yes |
| Senomorphic & muscle-sparing | 18 | **ROMIDEPSIN + LESTAURTINIB** | 3 rev (brain, immune, skin) / 1 agg (+0) | +10 | No |

- **Non-oncology chronic-repurposing filter (`non_oncology_only=True`):** Restricting the solver to the **15** non-oncology approved drugs removes oncology-approved compounds (such as `DOXIFLURIDINE` and `ROMIDEPSIN`) and surfaces **`CALCITRIOL + OCTREOTIDE ACETATE`** (5 organs reversed, 0 aggravated, net +22, SASP +1) for whole-body aging and **`BENZYDAMINE + FOSTAMATINIB`** (7 organs reversed, 1 aggravated, net +39, SASP +4, `BBB+` brain covered) for CNS aging.

### 6H. Nonlinear Human Aging Waves (Age ~44 & ~60, Shen 2024) & Extreme-Longevity Centenarian Proteome (SWISS100 / Delhaes 2026)

- **Intervention timing across nonlinear aging waves (Shen et al., *Nature Aging* 2024, DOI `10.1038/s43587-024-00692-2`, CC BY 4.0):** **668 of 1,060 (63.0%)** HALO human aging genes map to longitudinal nonlinear multi-omic trajectories: **469** participate in the **Age ~44 mid-life wave (Crest 1)**, **280** in the **Age ~60 late-life wave (Crest 2)** (**212** in both crests), **201** sit in Fig. 2c rapid-rise-after-60 Clusters 2 & 5 (including `MTOR` and `IL1A`), and **35** sit in rapid-drop-after-60 Cluster 4 (including `TLR2` and `GDF15`). Separating mid-life Crest-1-only targets (e.g. `TLR2`) from late-life Crest-2-only targets (e.g. `MTOR`, `BCL2L1`) informs when in adulthood a geroprotector should be trialed.
- **Human centenarian plasma proteome (SWISS100; Delhaes et al., *Aging Cell* 2026, DOI `10.1111/acel.70409`, Zenodo `10.5281/zenodo.18403090`, CC BY 4.0):** **78** HALO plasma proteins quantified across Swiss Centenarians (100+y), hospitalized Geriatric patients (80-90y), and Healthy adults (30-60y): **22** are **youth-preserved in centenarians** (shifting sharply in geriatric 80-90y patients yet remaining attenuated or near-healthy in 100-year-olds), **39** show universal chronological aging in both geriatric and centenarian cohorts (including `GDF15`, `IL6`, `PLA2G2A`, `CTGF`, `TNF`), and **5** shift even further in centenarians (`CTSB`, `NOTCH3`, `EFEMP1`, `MCAM`, `LEPR`; **45** of 78 replicate class assignment across 3 Swiss clinical sites). *Methodological note: SWISS100's 80-90y comparator group comprises hospitalized geriatric patients, so youth-preserved signals capture both extreme longevity resilience and avoidance of acute geriatric morbidity.*

| Youth-preserved centenarian protein | Geriatric vs. Healthy (log2FC) | Centenarian vs. Healthy (log2FC) | Centenarian vs. Geriatric (log2FC) | Replicated 3 sites |
|---|---:|---:|---:|---|
| **IL1RN** | +1.67 | +0.81 | -0.86 | Yes |
| **SDC1** | +1.45 | +0.65 | -0.80 | Yes |
| **EGLN1** | +1.10 | +0.79 | -0.32 | No |
| **IKBKG** | +1.09 | +0.74 | -0.35 | No |
| **NADK** | +0.98 | +0.53 | -0.44 | Yes |
| **EIF4EBP1** | +0.94 | +0.51 | -0.43 | No |
| **LGALS3** | +0.89 | +0.67 | -0.21 | Yes |
| **MVK** | +0.77 | +0.34 | -0.43 | No |

### 6I. Clonal Hematopoiesis Somatic Guard (Kar 2022 UKB N=200,453) & Unified Human Drug Translational Scorecards

- **Human clonal hematopoiesis (CHIP) guardrail (Kar et al., *Nature Genetics* 2022, DOI `10.1038/s41588-022-01121-z`, UK Biobank N=200,453, CC BY 4.0):** **29** HALO human aging genes overlap somatic CHIP drivers or germline CHIP susceptibility loci: **16** somatic driver genes (including `DNMT3A` in 5,844 UKB carriers, `PPM1D` in 321, `TP53` in 305, `ATM` in 178, `SRSF2` in 155, and `JAK2` in 123) plus **4** multi-method prioritized / genome-wide germline loci (`TERT`, `ATM`, `PARP1`, `CCND3`). Modulating DNA-damage, telomere, or epigenetic pathways in older adults warrants somatic CHIP clone monitoring.

| Somatic CHIP driver | UKB carriers (N=200,453) | Median VAF | Role | Open Targets clinical drugs |
|---|---:|---:|---|---:|
| **DNMT3A** | 5,844 | 0.07 | `somatic_and_germline` | 2 |
| **PPM1D** | 321 | 0.07 | `somatic_driver` | 0 |
| **TP53** | 305 | 0.06 | `somatic_driver` | 9 |
| **ATM** | 178 | 0.06 | `somatic_and_germline` | 0 |
| **SRSF2** | 155 | 0.12 | `somatic_driver` | 0 |
| **JAK2** | 123 | 0.25 | `somatic_driver` | 31 |
| **CALR** | 61 | 0.19 | `somatic_driver` | 0 |
| **RUNX1** | 55 | 0.04 | `somatic_driver` | 0 |

#### Unified Human Drug Translational Scorecard Comparison (6 Flagship Compounds)

| Compound | Stage / Risk | 10-organ LINCS balance (SASP net) | MetaMEx muscle | B3DB BBB | FAERS / Boxed | Non-human NIA ITP |
|---|---|---|---|---|---|---|
| **Rapamycin** | APPROVAL (`high`) | 1 rev / 3 agg (SASP +0) | disuse mimetic (IN -5) | BBB- | 32 FAERS, boxed | positive (14/16) |
| **metformin** | APPROVAL (`high`) | 4 rev / 2 agg (SASP +2) | exercise mimetic (IN +1) | n/a | 28 FAERS, boxed | non significant (0/2) |
| **DOXYCYCLINE** | PHASE_4 (`high`) | 5 rev / 3 agg (SASP -1) | disuse mimetic (IN -6) | BBB- | 14 FAERS, boxed | Not tested |
| **dexamethasone** | APPROVAL (`high`) | 5 rev / 3 agg (SASP +10) | neutral (IN +0) | BBB+ (-0.15) | 10 FAERS | Not tested |
| **ANAKINRA** | PHASE_4 (`high`) | n/a (not in L1000) | n/a | n/a | 113 FAERS | Not tested |
| **CALCITRIOL** | PHASE_4 (`moderate`) | 6 rev / 2 agg (SASP -2) | neutral (IN -2) | BBB- | 93 FAERS | Not tested |

### 6J. Experimental Senolytic Ground Truth (Smer-Barreto 2023) & Multi-Ancestry Organ Proteomic Clocks (Wang 2026, N=48,393)

- **Experimental senolytic ground truth (Smer-Barreto et al., *Nature Communications* 2023, DOI `10.1038/s41467-023-39120-1`, Zenodo `10.5281/zenodo.7870357`, CC BY 4.0):** **280** HALO compounds matched against the 2,523-compound screening corpus: **13** peer-reviewed experimental senolytics (`Dasatinib`, `Quercetin`, `Navitoclax`, `Venetoclax`, `ABT-737`, `Fisetin`, `Curcumin`, `Luteolin`, `Panobinostat`, `Geldanamycin`, `Tanespimycin`, `Alvespimycin`, `Rotenone`), **8** patent-claimed senolytics (`US 2020/0121620`), and **259** screened background negatives.
- **Peer-reviewed vs. patent-claim translational divergence (within NIH LINCS L1000):** Peer-reviewed senolytics (**n=5**) average **+0.60** SenMayo SASP net suppression, **4.40** reversed organs, and **0/5 (0%)** MetaMEx muscle disuse mimetics, whereas patent-claimed senolytics (**n=2**) average **+3.00** SASP, **1.50** aggravated organs, and **0/2** FDA boxed/withdrawn warnings.

| Smer-Barreto 2023 senolytic tier (in LINCS L1000) | n | Mean SASP net | Mean organs rev / agg | MetaMEx disuse mimetics | FDA boxed / withdrawn |
|---|---:|---:|---|---:|---:|
| **Peer-reviewed experimental senolytics** | 5 | +0.60 | 4.40 / 1.40 | 0/5 | 0/5 |
| **Patent-claimed senolytics (US 2020/0121620)** | 2 | +3.00 | 4.50 / 1.50 | 0/2 | 0/2 |
| **Experimentally screened negatives** | 82 | +0.02 | 3.56 / 0.89 | 9/82 | 26/82 |

- **Multi-ancestry organ proteomic clocks (Wang et al., *Nature Aging* 2026, DOI `10.1038/s43587-025-01016-8`, N=48,393 across UKB Europe, CKB East Asia, and NHS US, CC BY 4.0):** **284** HALO plasma proteins mapped across 3 continents, identifying **29** multi-ancestry aging clock proteins (**15** organ-specific across Brain, Artery, Liver, Immune, and Intestine, adding 10 new organ markers beyond Oh 2023 including `MAPT`, `GRIK2`, `SYT1`, `EFEMP1`, `ELN`, `MCAM`, `FGF21`, `IL24`, and `RBP2`, plus **19** proteins with UKB/CKB/NHS PC1 organ-aging axis weights).

| Multi-ancestry organ clock protein | Clock organ(s) | UKB |PC1| | CKB |PC1| | NHS |PC1| | New beyond Oh 2023 organ clock |
|---|---|---:|---:|---:|---|
| **EFEMP1** | Artery | 0.33 | 0.34 | 0.29 | Yes (new) |
| **RBP2** | Intestine | 0.32 | 0.30 | 0.37 | Yes (new) |
| **ELN** | Artery | 0.30 | 0.27 | 0.26 | Yes (new) |
| **MCAM** | Artery | 0.30 | 0.31 | 0.23 | Yes (new) |
| **MAPK9** | Brain | 0.17 | 0.07 | 0.05 | No (shared) |
| **SYT1** | Brain | 0.11 | 0.18 | 0.16 | Yes (new) |
| **FGF21** | Liver | 0.10 | 0.06 | 0.06 | Yes (new) |
| **MMP9** | Immune | 0.10 | 0.10 | 0.14 | No (shared) |

### 6K. Causal Human Telomere Length Genetics (Codd 2021, UKB N=472,174) & Single-Cell Skeletal Muscle Aging (Kedlian 2024)

- **Human leukocyte telomere length genetics (Codd et al., *Nature Genetics* 2021, DOI `10.1038/s41588-021-00944-6`, CC BY 4.0):** **31** HALO core aging genes mapped to UK Biobank N=472,174 LTL GWAS sentinels, fine-mapped causal loci (**26** prioritized), and N=200k rare-variant LoF exome burden (**8** genes at p < 0.05: **4** lengthening / cancer-risk vs. **4** shortening / CAD-cirrhosis risk).

| HALO gene | UKB N=200k rare-LoF beta (SD LTL) | p-value | Carriers | Tier | Pleiotropy warning |
|---|---:|---:|---:|---|---|
| **TERF1** | +1.401 | 1.93e-12 | 25 | `bonferroni` | Cancer-lengthening risk |
| **TERT** | -1.188 | 2.76e-11 | 41 | `bonferroni` | Attrition / CAD-fibrosis risk |
| **ATM** | -0.263 | 3.18e-10 | 773 | `bonferroni` | Attrition / CAD-fibrosis risk |
| **SAMHD1** | +0.582 | 8.57e-08 | 84 | `bonferroni` | Cancer-lengthening risk |
| **POT1** | +1.015 | 1.81e-07 | 27 | `bonferroni` | Cancer-lengthening risk |
| **PML** | +0.619 | 1.89e-03 | 26 | `nominal` | Cancer-lengthening risk |
| **TP53** | -0.424 | 5.33e-03 | 47 | `nominal` | Attrition / CAD-fibrosis risk |
| **TYMS** | -0.758 | 1.98e-02 | 32 | `nominal` | Attrition / CAD-fibrosis risk |

- **Human skeletal muscle single-cell aging atlas (Kedlian et al., *Nature Aging* 2024, DOI `10.1038/s43587-024-00613-3`, CC BY 4.0):** **605** of 1,060 HALO aging genes show significant aging differential expression (**524** scRNA, **341** snRNA) across human muscle compartments: **119** MuSC stem cells, **217** myofibers, and **56** NMJ/MTJ/Schwann cells.
- **Bulk-vs-single-cell resolution gap:** Of **605** single-cell/single-nucleus muscle aging genes, only **37** appear in bulk GTEx v8 skeletal-muscle aging DEGs (**50** total bulk muscle genes); **568 (93.9%)** are resolved exclusively at single-cell or single-nucleus resolution.

### 6L. SASP Atlas Secretome Proteomics (Basisty 2020, CC0 1.0), SEA-AD Aged Brain (Gabitto 2024) & Human Aging Discovery Frontier

- **SASP Atlas mass-spectrometry secretome (Basisty et al., *PLOS Biology* 2020, DOI `10.1371/journal.pbio.3000599`, CC0 1.0):** **241** HALO core aging genes detected at q < 0.05 (**205** upregulated, **44** core soluble SASP shared across all 3 fibroblast inducers IR/RAS/ATV, **31** exosome cargo upregulated, **36** depleted). Only **15** overlap transcriptomic SenMayo (33 in HALO); **226** are proteomic-only SASP discoveries.
- **SEA-AD human cortical vulnerability (Gabitto et al., *Nature Neuroscience* 2024, DOI `10.1038/s41593-024-01774-5`, CC BY 4.0):** **384** HALO genes mapped (**68** dual Sst+Pvalb enriched, **43** dual depleted, **4** microglia plaque-induced, **15** interferon-stimulated, **12** AD GWAS).

| Top SEA-AD interneuron gene | Sst enrich. | Pvalb enrich. | Class | Wang 2026 Brain clock |
|---|---:|---:|---|---|
| **GRIK2** | -9.16 | -38.13 | `dual_depleted` | Yes |
| **ITPR1** | -22.54 | -8.01 | `dual_depleted` | No |
| **WNT16** | -4.67 | -20.54 | `dual_depleted` | No |
| **SMARCA2** | +20.19 | +8.66 | `dual_enriched` | No |
| **CNR1** | -4.09 | -18.48 | `dual_depleted` | No |
| **EPHA5** | -18.23 | -6.21 | `dual_depleted` | No |
| **SYT1** | +2.90 | +17.90 | `dual_enriched` | Yes |
| **FGFR2** | -3.09 | -17.56 | `dual_depleted` | No |

- **Human Aging Discovery Frontier (>=3 / 12 independent human aging lines, 0 Risk-Check fails):** **7** Track 1 ready-to-trial repurposing targets, **19** Track 2 un-drugged novel-drug frontier targets (non-essential, zero Open Targets safety flags, non-cancer-driver), and **12 / 14** Reactome aging hallmarks with **0** Track 1 candidates where new drugs must be invented.

| Track 1 (Ready-to-Trial Repurposing) | Lines | Risk Check | Scope | Top clinical drug(s) |
|---|---:|---|---|---|
| **AKR1B1** | 5/12 | `caution` (0F/3C) | `non_oncology_approved` | CAFICRESTAT, EPALRESTAT |
| **EGLN1** | 5/12 | `caution` (0F/5C) | `non_oncology_approved` | ENARODUSTAT, MOLIDUSTAT |
| **CCL2** | 4/12 | `caution` (0F/3C) | `non_oncology_clinical` | CARLUMAB |
| **FGFR1** | 4/12 | `caution` (0F/6C) | `non_oncology_approved` | E-7090, ERDAFITINIB |
| **LPAR1** | 3/12 | `ready` (0F/1C) | `non_oncology_clinical` | BMS-986020 |
| **ENG** | 3/12 | `caution` (0F/3C) | `non_oncology_clinical` | CAROTUXIMAB |
| **LGALS3** | 3/12 | `caution` (0F/4C) | `non_oncology_clinical` | BELAPECTIN, DAVANAT |

| Track 2 (Un-drugged Novel-Drug Frontier) | Lines | Risk Check | Recommended modality | AlphaFold v6 |
|---|---:|---|---|---|
| **ANXA5** | 5/12 | `caution` (0F/4C) | Small molecule or antibody | well ordered |
| **CTSB** | 5/12 | `caution` (0F/3C) | Small molecule or antibody | well ordered |
| **TGFBI** | 5/12 | `caution` (0F/4C) | Antibody / biologic | well ordered |
| **MCAM** | 4/12 | `ready` (0F/2C) | Antibody / biologic | well ordered |
| **PAPPA** | 4/12 | `ready` (0F/2C) | Small molecule or antibody | well ordered |
| **EFEMP1** | 4/12 | `caution` (0F/3C) | Antibody / biologic | well ordered |
| **PDCD4** | 4/12 | `caution` (0F/3C) | Small molecule | well ordered |
| **VCAN** | 4/12 | `caution` (0F/6C) | Antibody / biologic | well ordered |
| **NINJ1** | 4/12 | `caution` (0F/4C) | Small molecule or antibody | mixed domain |
| **FGF21** | 3/12 | `ready` (0F/2C) | Antibody / biologic | well ordered |

### 6M. Pan-Organ Human Single-Cell Aging Resolution Gap (6 Human Organs)

Adding **Heart** (Read et al., *Communications Biology* 2024, DOI `10.1038/s42003-024-06582-y`, CC BY 4.0, 238 genes), **Adipose** (Whytock et al., *Aging Cell* 2024, DOI `10.1111/acel.14287`, CC BY 4.0, 191 genes), and **Skin** (Sole-Boldo et al., *Communications Biology* 2020, DOI `10.1038/s42003-020-0922-4`, CC BY 4.0, 137 genes) expands HALO single-cell coverage to **6 human organs** (Brain, Heart, Muscle, Adipose, Immune, Skin): **842 / 1,060 (79.4%)** HALO genes appear in >=1 organ atlas, **81** in >=4 organs, **20** in >=5 organs, and **4** across all 6 organs.

| Solid organ | Single-cell atlas | SC HALO genes | Bulk GTEx v8 DEGs | Overlap | Missed by bulk GTEx | % single-cell only |
|---|---|---:|---:|---:|---:|---:|
| **Heart** | Read 2024 (snRNA+snATAC) | 238 | 38 | 4 | **234** | **98.3%** |
| **Adipose** | Whytock 2024 (snRNA) | 191 | 45 | 4 | **187** | **97.9%** |
| **Skin** | Sole-Boldo 2020 (scRNA) | 137 | 47 | 7 | **130** | **94.9%** |
| **Skeletal Muscle** | Kedlian 2024 (scRNA+snRNA) | 605 | 50 | 37 | **568** | **93.9%** |

- **Universal 6-organ single-cell aging hubs (4 genes):** `CTSB`, `JUN`, `MARCKS`, `SOX4`
- **5-organ single-cell aging hubs (16 genes):** `CAV1`, `CSNK1A1`, `CTSD`, `FOXP1`, `GAPDH`, `HIF1A`, `HIPK2`, `IGF1`, `IGFBP3`, `IGFBP7`, `LGALS3`, `MT-CO1`, `NFE2L2`, `NFKB1`, `S100A6`, `VEGFA`
- **Discovery Frontier expansion (12 evidence lines adding `PanOrgan_SC`):** Track 1 grows from 6 to **7** targets (unlocking `LGALS3` as a 5-organ clinical target) and Track 2 grows from 17 to **19** targets.

### 6N. DNA Source-Code Aging Audit (Gene Delivery, DNA Repair, mtDNA, Somatic Tissues, Human Cell Reset & Mammal Evolution)

- **GRCh38 DNA Architecture & Vector Capacity (`gene_dna_architecture.tsv`, Ensembl 115 + Reactome 98 + ClinVar):** **1,060 / 1,060 (100%)** HALO genes mapped to GRCh38 coordinates and AAV coding-size tiers: **917** single AAV (`<=3.3 kb`), **54** tight single AAV (`3.3-4.0 kb`), **64** dual AAV / mRNA (`4.0-7.5 kb`), and **22** exceeding AAV (`>7.5 kb`). Factual evidence profile breakdown: **87** Human variant locus (`LMNA`, `WRN`, `APOE`, `FOXO3`, `SIRT6`, `SAMHD1`), **293** Repair / protective, **176** Age-elevated / SASP, **321** Constrained / somatic (`TP53`, `ATM`, `ARID1A`, `RB1`), and **183** GRCh38 baseline mapped.
- **DNA repair crews & premature-aging syndromes:** **99** Reactome 98 human DNA repair genes (**66** shifted in >=1 of HALO's 6 aging single-cell organs; 3+ organ repair hubs: `ABL1`, `ATM`, `BLM`, `CDKN1A`, `CSNK1A1`, `ERCC1`, `MDM2`, `NBN`, `PSMB1`, `RAD23B`, `RBX1`, `SUMO1`) plus **35** ClinVar premature-aging / DNA-instability syndrome genes.
- **Nuclear control of human cell battery DNA / mtDNA (Chong 2022 *eLife* N=395,781 + Gupta 2023 *Nature* N=295,150, CC BY 4.0):** **65** HALO genes (**13** GWAS, **50** rare-variant ExWAS, **5** heteroplasmy loci) headed by `ORAI1` (p=1.45e-43), `APOE` (p=5.56e-23), `SAMHD1` (p=2.63e-19), `RRM1` (p=5.74e-16), `STIM1` (p=5.74e-16).
- **Normal-tissue aging somatic mutations beyond blood (Coorens 2025 *Nature*, CC BY 4.0):** **29** HALO genes mutated in normal aging human gastric epithelium (**127** mutations, **10** multi-donor drivers led by `ARID1A` [45 muts/15 donors], `ARID1B` [18 muts/11 donors], `CTNNB1` [19 muts/7 donors], `EEF1A1` [9 muts/5 donors]); overlap with aging blood CHIP drivers (Kar 2022): `ATM`, `BRAF`, `DNMT3A`, `PPM1D`, `TP53`.
- **Consensus human cell reset (Sarkar 2020 *Nature Communications* + Gill 2022 *eLife*, CC BY 4.0):** **128** HALO genes shifted by transient non-integrative OSKMLN mRNA in aged primary human fibroblasts (59) and endothelial cells (72); **27** consensus genes reproduced in both Sarkar 2020 and Gill 2022 (`BAZ1A`, `CDKN2A`, `CPEB1`, `CUL4B`, `DUSP1`, `EIF5A2`, `ENG`, `ERCC5`, `ETS1`, `GNG11`).
- **Nature's longevity code [strictly separated non-human comparative genomics] (Cagan 2022 *Nature* & Kowalczyk 2020 *eLife*, CC BY 4.0):** Across **15** mammals, annual somatic DNA mutation rate scales inversely with lifespan (Human **47.12** muts/yr vs. Mouse **796.42** muts/yr, ~17x faster), while **146** HALO genes show significant evolutionary rate correlation across 61 mammals (**69** tightly protected, **67** rapidly adapted, **10** dual 3L+ELL).

### 6O. GRCh38 Variant-Level Edit Chemistry, Epigenetic CpG Loci & Pan-Tissue Normal Human Somatic Clonal Selection

- **Canonical GRCh38 exon loci & ClinVar editability totals (`gene_exon_loci.tsv`, RefSeq GRCh38 + ClinVar 2026-12, Public Domain / CC0):** **1,060 / 1,060 (100%)** HALO genes mapped to canonical GRCh38 exons (avg **12.7** exons/gene), TSS, and CDS bounds, joined to **58,265** NCBI ClinVar >=1-star Pathogenic / Likely pathogenic GRCh38 variants across **480** HALO genes: **9,042** ABE-compatible transitions (`C>T` / `G>A` reverted via `T>C` / `A>G`, including *LMNA* `c.1824C>T p.Gly608=` Hutchinson-Gilford progeria), **3,266** CBE-compatible transitions (`T>C` / `A>G`), **44,327** prime-editing / short-indel / transversion sites, and **1,630** large structural variants; **435** HALO genes carry at least one base-editable pathogenic transition.
- **Nucleotide-level GRCh38 variants & aging/mortality CpGs (`dna_variants_and_cpgs.tsv`, 4,938 locus-verified markers):** **4,293** curated/top-review ClinVar pathogenic markers (480 genes), **110** locus-verified significant HAGR LongevityMap human longevity alleles mapped to GRCh38 (47 genes), and **535** Horvath 2013 & Bernabeu 2023 aging/mortality/clock CpGs lifted cleanly to GRCh38 via official UCSC chains (298 genes), including **163** promoter CpGs within `+-2 kb` of the canonical TSS (`dCas9-TET1` / `dCas9-DNMT3A` / `CRISPRoff` epigenetic-editing research loci).
- **Pan-tissue normal aging human somatic clonal selection (`pan_tissue_somatic_clones.tsv`, 6 CC BY 4.0 tissues):** **122** clonal selection records across **72** HALO genes spanning Blood CHIP/HSCs (Kar 2022 + Lawson 2025, 21 genes), Oral epithelium (Lawson 2025, 27 positively selected), Esophagus (Abby 2023, 18 genes), Stomach lining (Coorens 2025, 29 genes), Bladder urothelium (Calvet 2025, 11 genes including `CDKN1A`/p21 `omega_trunc=14.08`), and Male germline / sperm (Neville 2025, 16 positively selected); **30** multi-tissue somatic drivers span 2+ normal human tissues, led by `ARID1A`, `PPM1D`, and `TP53` (5 of 6 tissues each), `EP300` (4 of 6), and `ARID1B`, `ATM`, `BRAF`, `DNMT3A`, `FGFR3`, `NOTCH1`, `RB1`, `SMARCA4`, `STAG2` (3 of 6 each).

## Reproducing This Report

```bash
.venv/bin/python scripts/benchmark_geroprotectors.py --md-out docs/04-validation-benchmark.md
```
