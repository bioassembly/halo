# HALO Scientific Foundation — Phase 0

Source of truth: López-Otín et al. 2023, Cell 186:243–278. DOI 10.1016/j.cell.2022.11.001, PMID 36599349.
2013 original (9 hallmarks): Cell 153:1194–1217, PMID 23746838. Verified via Cell/ScienceDirect/PubMed 2026-09-09.

## The 12 hallmarks (2023) + grouping

**Primary (damage initiation):** 1. genomic instability · 2. telomere attrition ·
3. epigenetic alterations · 4. loss of proteostasis · 5. disabled macroautophagy *(new)*
**Antagonistic (compensatory, become damaging):** 6. deregulated nutrient-sensing ·
7. mitochondrial dysfunction · 8. cellular senescence
**Integrative (systemic collapse):** 9. stem cell exhaustion · 10. altered intercellular
communication · 11. chronic inflammation *(new)* · 12. dysbiosis *(new)*

Note: brief uses "deregulated nutrient-sensing" (2023 Cell wording); "disabled
macroautophagy" was split out from proteostasis in 2023. "Dysbiosis" covers gut
microbiome shifts with age.

## Hallmark interconnect (why a graph, not a list)

Paper stresses non-independence: e.g. genomic instability → senescence → chronic
inflammation (SASP) → stem-cell exhaustion; mitochondrial dysfunction ↔ nutrient
sensing (mTOR/AMPK/insulin-IGF1) ↔ proteostasis/autophagy. HALO models these as
first-class `INTERACTS_WITH` / `REGULATES` / `CAUSES` edges between Hallmark nodes.

## Authoritative sources for seeding (verified live 2026-09-09)

| Source | What HALO imports | Access |
|---|---|---|
| HAGR GenAge (307 human genes, build Dec 2024; 2205 model-org genes) | gene↔longevity edges, homologs | HTTP scrape/download, manual curation |
| HAGR DrugAge | compound↔lifespan edges per organism | same |
| HAGR CellAge / GenDR / LongevityMap / AnAge (4671 taxa, build 15) | senescence genes, DR genes, variants, lifespan records | same |
| Open Genes (2402 genes, NAR 2024, PMID 37665017) | gene↔hallmark links, 6 study types, confidence tiers | API + UI, open-genes.org |
| Open Targets | target↔disease, tractability | GraphQL/Parquet |
| UniProt / HGNC / ChEMBL / PubChem / Ensembl | canonical IDs for proteins/genes/compounds | REST APIs |
| GO / MONDO / UBERON / CL / ChEBI / MeSH | ontology cross-refs | OBO/OLS |
| PubMed E-utilities (esearch/efetch/esummary, 3 req/s anon, 10 req/s with API key) | abstracts + metadata | Biopython Entrez, tool+email required |
| ClinicalTrials.gov API v2 | trial↔intervention edges | REST |
| Reactome / KEGG / SenNet / Aging Atlas | pathway/tissue/cell context | REST/files |

## Seed-trio examples (all REQUIRE curator PMID check before `approved`)

- MTOR (HGNC:3942, UniProt P42345) —PARTICIPATES_IN→ deregulated nutrient-sensing; Sirolimus (ChEMBL:ChEMBL413, PubChem:5311164) —INHIBITS→ MTOR; EXTENDS_LIFESPAN_IN mouse (Harrison 2009 Nature PMID 19644413 — curator must confirm). Confidence 0.85, study_type=in_vivo_mouse.
- CDKN2A/p16 (HGNC:1787) —BIOMARKER_FOR→ cellular senescence; Dasatinib+Quercetin —REDUCES→ senescent cell burden (Xu 2018 eLife — confirm). HYPOTHESIS until second source.
- NAD+ (PubChem:5893) —MODULATES→ mitochondrial dysfunction; APOE ε4 —ASSOCIATED_WITH→ altered intercellular communication / AD risk. Mark species + study-type always.

## Curation rules (carry into Phase 3-4)

- No lifespan claim without organism + strain/sex where available + study_type.
- Human `EXTENDS_LIFESPAN_IN` forbidden (use `ASSOCIATED_WITH` / `TESTED_IN` trial link).
- Directionality mandatory for drug→gene (INHIBITS/ACTIVATES/MODULATES, never bare ASSOCIATED_WITH).
- Synonym normalization at ingest: sirolimus=rapamycin, mTOR=mechanistic target of rapamycin kinase, NAD+=nicotinamide adenine dinucleotide.
