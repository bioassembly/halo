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

## 2. Aging Transcriptomic Signature Reversal Benchmarks

### A. mTOR Hyperactivation vs Autophagy Signature (Bidirectional Up + Down)
- Matched: 10 up, 8 down.
- Top 5 reversing compounds: **wortmannin** (net +11, 11 rev / 0 agg, DrugAge: Wortmannin), **everolimus** (net +10, 10 rev / 0 agg, DrugAge: Everolimus), **AP 23573** (net +10, 10 rev / 0 agg), **Ku-0063794** (net +10, 10 rev / 0 agg), **Temsirolimus** (net +10, 10 rev / 0 agg)
- Top 3 upstream master switch regulators: **MTOR** (inhibit, net +6), **AKT1** (inhibit, net +5), **MAPK3** (inhibit, net +4)

### B. Replicative Senescence Signature (Bidirectional Up + Down)
- Matched: 10 up, 10 down.
- Top 5 reversing compounds: **lenalidomide** (net +7, 8 rev / 1 agg), **1-[6-(2-hydroxypropan-2-yl)-2-pyridinyl]-6-[4-(4-methyl-1-piperazinyl)anilino]-2-prop-2-enyl-3-pyrazolo[3,4-d]pyrimidinone** (net +6, 8 rev / 2 agg), **2-[(9S)-7-(4-Chlorophenyl)-4,5,13-trimethyl-3-thia-1,8,11,12-tetrazatricyclo[8.3.0.02,6]trideca-2(6),4,7,10,12-pentaen-9-yl]-N-[8-[[2-[2-(2,6-dioxopiperidin-3-yl)-1,3-dioxoisoindol-4-yl]oxyacetyl]amino]octyl]acetamide** (net +6, 6 rev / 0 agg), **CID 122201421** (net +6, 6 rev / 0 agg), **CID 132010322** (net +6, 6 rev / 0 agg)
- Top 3 upstream master switch regulators: **CDK2** (activate, net +4), **MYC** (activate, net +4), **PLK1** (activate, net +3)
- *Safety interpretation:* Reversing a pure cell-cycle arrest signature surfaces pro-proliferative drivers (`MYC`, `CDK2`), illustrating why HALO pairs signature reversal with cancer-driver, DepMap essentiality and non-oncology clinical filters rather than relying on transcriptomic reversal alone.

### C. SenMayo In-Vivo SASP Panel (Single-List Directional Reversal)
- Matched: 11 of 16 probe genes.
- Top 5 SASP-suppressing compounds: **4-[4-(2-fluorophenyl)phenyl]-N-(4-hydroxyphenyl)butanamide** (net +3, 4 suppressed / 1 aggravated), **SB 203580** (net +3, 4 suppressed / 1 aggravated), **VX-745** (net +3, 4 suppressed / 1 aggravated), **3-(9-Fluoro-2-(piperidine-1-carbonyl)-1,2,3,4-tetrahydro-[1,4]diazepino[6,7,1-hi]indol-7-yl)-4-(imidazo[1,2-a]pyridin-3-yl)-1H-pyrrole-2,5-dione** (net +0, 3 suppressed / 3 aggravated), **UNII-XH2662798I** (net +2, 3 suppressed / 1 aggravated)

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

### Final Tier-1 Candidates (13 genes passing all 7 criteria)

| Gene | Layers | Clinical scope | Exemplar drug | Human plasma aging | Age diseases (of 12) |
|---|---:|---|---|---|---:|
| **CTGF** | 6/10 | non oncology clinical | PAMREVLUMAB | decreases | 2 |
| **DPP4** | 5/10 | non oncology approved | EVOGLIPTIN | decreases | 6 |
| **MIF** | 5/10 | non oncology approved | IMALUMAB | increases | 0 |
| **MAPT** | 4/10 | non oncology clinical | BEPRANEMAB | decreases | 7 |
| **IL1R1** | 4/10 | non oncology approved | AMG-108 | increases | 5 |
| **TYK2** | 4/10 | non oncology approved | DELGOCITINIB | decreases | 4 |
| **BLK** | 4/10 | non oncology clinical | ENMD-981693 | decreases | 3 |
| **NGF** | 4/10 | non oncology approved | TANEZUMAB | increases | 2 |
| **TLR2** | 4/10 | non oncology clinical | TOMARALIMAB | increases | 2 |
| **PLA2G2A** | 3/10 | non oncology clinical | VARESPLADIB METHYL | increases | 2 |
| **CD40LG** | 3/10 | non oncology clinical | DAPIROLIZUMAB PEGOL | decreases | 1 |
| **ELN** | 3/10 | non oncology clinical | VONAPANITASE | protage only [ProtAge] | 1 |
| **AKR1B1** | 3/10 | non oncology approved | CAFICRESTAT | increases | 0 |

## Reproducing This Report

```bash
.venv/bin/python scripts/benchmark_geroprotectors.py --md-out docs/04-validation-benchmark.md
```
