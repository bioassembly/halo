import type { CrossSourceIndex, GeneProfile } from './api';
import type { ComboCascadeResult } from './cascade';
import { computeCrosstalkAnalysis } from './crosstalk';
import { BALANCE_ORGANS, type OptimalRegimenHit, type OrganBalanceDrugRow, type OrganBalancePartnerHit, type RegimenGoal } from './organBalance';
import { computeTargetStressTest } from './stressTest';

export function buildTargetDossierMarkdown(cross: CrossSourceIndex, geneIdOrSymbol: string): { symbol: string; markdown: string } | null {
  const needle = geneIdOrSymbol.trim().toLowerCase();
  let entrez = '';
  let prof: GeneProfile | undefined;
  for (const [ent, p] of Object.entries(cross.gene_profiles)) {
    if (p.id.toLowerCase() === needle || p.symbol.toLowerCase() === needle || ent.toLowerCase() === needle) {
      entrez = ent;
      prof = p;
      break;
    }
  }
  if (!prof) return null;

  const sym = prof.symbol;
  const gid = prof.id;
  const procNames = new Map(cross.processes.map(p => [p.id, p.name]));
  const clin = prof.clinical;
  const lm = prof.longevitymap;
  const sig = prof.expression_signature;
  const sm = prof.senmayo;
  const ageDis = prof.age_diseases ?? [];

  const causalOut = (cross.causal_interactions ?? []).filter(e => e.from_id === gid);
  const causalIn = (cross.causal_interactions ?? []).filter(e => e.to_id === gid);
  const chemicals = (cross.chemical_modulators ?? []).filter(c => c.gene_id === gid);
  const switchpoints = cross.switchpoint_reactions.filter(
    rxn => [...rxn.induces, ...rxn.inhibits, ...rxn.unclear, ...rxn.genage_only].includes(sym),
  );
  const loops = computeCrosstalkAnalysis(cross).feedbackLoops.filter(lp => lp.nodes.includes(sym)).slice(0, 6);

  const mods = [clin?.sm_tractable && 'Small molecule', clin?.ab_tractable && 'Antibody', clin?.protac_tractable && 'PROTAC'].filter(Boolean) as string[];
  const essTxt = clin?.is_essential === true ? 'Essential in human cells' : clin?.is_essential === false ? 'Non-essential in human cells' : 'Not assessed';
  const loeuf = clin?.gnomad_loeuf;
  const loeufNote = loeuf != null
    ? `${loeuf.toFixed(3)} (${loeuf < 0.35 ? 'strongly LoF-constrained (<0.35)' : loeuf < 0.6 ? 'moderately constrained' : 'LoF-tolerant'})`
    : 'Not assessed';

  const lines: string[] = [
    `# HALO Translational Target Validation Dossier: ${sym}`,
    '',
    `- **HALO ID:** \`${gid}\` | **NCBI Gene ID:** \`${entrez}\` | **Ensembl ID:** \`${clin?.ensembl_id ?? 'n/a'}\``,
    `- **Evidence coverage:** \`${prof.layer_count ?? 0}/10\` independent SHA-256-verified source layers`,
    `- **Reactome aging processes (${prof.processes.length}):** ${prof.processes.map(pid => procNames.get(pid) ?? pid).join(', ') || 'None in the 14 selected processes'}`,
    '',
    '## 1. Aging and Cellular Senescence Biology',
    `- **GenAge Human (build 21):** ${prof.genage_basis ?? 'Not listed'}`,
    `- **CellAge perturbation (build 3):** ${prof.cellage_effect ?? 'No record'}${prof.cellage_cancer ? ` (cancer cell context: ${prof.cellage_cancer})` : ''}`,
    `- **CellAge expression meta-signature:** ${sig ? `${sig.direction} (p = ${sig.p_value.toExponential(2)})` : 'Not differentially expressed in CellSignatures'}`,
    `- **SenMayo in-vivo SASP signature (Saul et al., 2022, CC BY 4.0):** ${sm ? `${sm.state} (${sm.classification})` : 'Not in the 125-gene SenMayo panel'}`,
    `- **Opposing-senescence Reactome switchpoint reactions:** ${switchpoints.length}${switchpoints.length ? ` (e.g., ${switchpoints.slice(0, 4).map(r => r.name).join(', ')})` : ''}`,
    '',
    '## 2. Human Genetics and Age-Related Clinical Disease Proxies',
    `- **LongevityMap human longevity studies (build 3):** ${lm ? `${lm.significant} significant of ${lm.studies} studies (${lm.populations.slice(0, 4).join(', ')}; PMIDs: ${lm.pmids.slice(0, 5).join(', ')})` : 'No human longevity association study recorded'}`,
    `- **NCBI ClinVar human clinical conditions:** ${clin?.clinvar_count ? `${clin.clinvar_count} conditions (${clin.clinvar_diseases.join('; ')})` : 'No gene-condition record in ClinVar'}`,
    `- **Open Targets 26.09 age-related disease proxies (strictly genetic or clinical, ${ageDis.length} of 12):**`,
  ];

  if (ageDis.length) {
    for (const d of ageDis) {
      const tags = [d.g !== null ? `genetics=${d.g.toFixed(2)}` : '', d.c !== null ? `clinical=${d.c.toFixed(2)}` : ''].filter(Boolean);
      lines.push(`  - ${d.name} (${tags.join(', ')})`);
    }
  } else {
    lines.push('  - None across the 12 canonical age-related diseases (genetic/clinical filter)');
  }

  lines.push(
    '',
    '## 3. Druggability, Translational Safety and Wet-Lab Tool Readiness',
    `- **Open Targets clinical stage:** ${clin?.max_clinical_stage ?? 'No clinical-stage drug'} (${clin?.clinical_drug_count ?? 0} drugs)`,
    `- **Clinical therapeutic-area scope (non-oncology vs oncology-only):** ${
      clin?.indication_scope
        ? `${clin.indication_scope.replaceAll('_', ' ')} (${clin.non_oncology_drug_count ?? 0} non-oncology vs ${clin.oncology_only_drug_count ?? 0} oncology-only drugs)${
            clin.non_oncology_areas?.length ? `; non-oncology areas: ${clin.non_oncology_areas.join(', ')}` : ''
          }`
        : 'No clinical trial precedence'
    }`,
    `- **Top clinical drugs:** ${clin?.top_drugs.length ? clin.top_drugs.map(d => `${d.name} (${d.stage})`).join(', ') : 'None'}`,
    `- **Clinical drug MoA direction (Open Targets 26.09 / ChEMBL):** ${
      prof.drug_moa
        ? `${prof.drug_moa.direction.replaceAll('_', ' ')} (${prof.drug_moa.inhibitor_count} inhibitors/antagonists, ${prof.drug_moa.agonist_count} agonists/activators)${
            prof.drug_moa.plasma_alignment ? `; plasma direction alignment: ${prof.drug_moa.plasma_alignment.replaceAll('_', ' ')}` : ''
          }${
            prof.drug_moa.smr_alignment ? `; human SMR alignment: ${prof.drug_moa.smr_alignment.replaceAll('_', ' ')}` : ''
          }`
        : 'No clinical drug mechanism of action recorded'
    }`,
    `- **Modality tractability:** ${mods.join(', ') || 'None flagged'}`,
    `- **DepMap CRISPR essentiality:** ${essTxt}`,
    `- **gnomAD evolutionary constraint (LOEUF):** ${loeufNote}`,
    `- **Human cancer-driver flag (Open Targets / IntOGen):** ${clin?.is_cancer_driver ? 'YES (review oncology risk)' : 'No'}`,
    `- **Curated safety liabilities (${clin?.safety_liability_count ?? 0}):** ${clin?.safety_events.join(', ') || 'None recorded'}`,
    `- **Subcellular accessibility:** secreted=${clin?.is_secreted ? 'YES' : 'NO'}, membrane=${clin?.is_membrane ? 'YES' : 'NO'}${clin?.subcellular_locations?.length ? ` (${clin.subcellular_locations.join(', ')})` : ''}`,
    `- **3D structural druggability (UniProtKB + AlphaFold DB v6, CC BY 4.0):** ${
      prof.structure
        ? `${prof.structure.structural_class.replaceAll('_', ' ')} (${prof.structure.protein_class.replaceAll('_', ' ')}, ${prof.structure.protein_length} aa, UniProt ${prof.structure.uniprot_id})${
            prof.structure.mean_plddt != null && prof.structure.disordered_pct != null
              ? `; AlphaFold v${prof.structure.alphafold_version ?? 6} mean pLDDT=${prof.structure.mean_plddt.toFixed(1)}, disordered=${(prof.structure.disordered_pct * 100).toFixed(1)}%`
              : ''
          }; experimental PDB structures: ${prof.structure.pdb_count}`
        : 'Not mapped in UniProtKB / AlphaFold DB v6'
    }`,
    `- **Dietary restriction orthologs (HAGR GenDR 4, non-human models, CC BY 3.0):** ${
      prof.gendr
        ? `${prof.gendr.record_count} manipulation records across ${prof.gendr.species_count} species (${prof.gendr.model_genes.slice(0, 4).join(', ')})`
        : 'Not listed in HAGR GenDR 4'
    }`,
    `- **Human organ expression window (GTEx via Open Targets 26.09):** ${
      prof.tissue_expression
        ? `${prof.tissue_expression.breadth.replaceAll('_', ' ')} (${prof.tissue_expression.expressed_organs}/10 aging organs >= 1 TPM)${
            prof.tissue_expression.top_organ ? `; top organ: ${prof.tissue_expression.top_organ} (${prof.tissue_expression.top_organ_tpm} TPM)` : ''
          }${
            prof.tissue_expression.enriched_organs.length ? `; enriched in: ${prof.tissue_expression.enriched_organs.join(', ')}` : ''
          }`
        : 'Not available in GTEx'
    }`,
    `- **Human single-cell cell-type specificity (HPA 26.0, 155 cell types, CC BY 4.0):** ${
      prof.single_cell
        ? `${prof.single_cell.breadth.replaceAll('_', ' ')} (Tau=${prof.single_cell.tau.toFixed(3)}, detected in ${prof.single_cell.detected_cell_types}/${prof.single_cell.total_cell_types} cell types; dominant lineage: ${prof.single_cell.dominant_lineage.replaceAll('_', ' ')})${
            prof.single_cell.top_cell_type ? `; top cell: ${prof.single_cell.top_cell_type} (${prof.single_cell.top_ncpm.toFixed(1)} nCPM)` : ''
          }; cardiomyocytes=${(prof.single_cell.cells.cardiomyocytes ?? 0).toFixed(1)}, brain neurons=${(prof.single_cell.cells.brain_neurons ?? 0).toFixed(1)} nCPM`
        : 'Not mapped in HPA 26.0 single-cell atlas'
    }`,
    `- **Human chronological aging mRNA (Peters 2015 N=14,983 blood/brain + Yamamoto 2022 GTEx V8 27 tissues, CC BY 4.0):** ${
      prof.aging_transcriptomics
        ? [
            prof.aging_transcriptomics.blood_direction && prof.aging_transcriptomics.blood_meta_z != null
              ? `whole blood ${prof.aging_transcriptomics.blood_direction.replaceAll('_', ' ')} (Z=${prof.aging_transcriptomics.blood_meta_z >= 0 ? '+' : ''}${prof.aging_transcriptomics.blood_meta_z.toFixed(2)})`
              : '',
            prof.aging_transcriptomics.brain_regions.length
              ? `brain: ${prof.aging_transcriptomics.brain_regions.join(', ')}`
              : '',
            prof.aging_transcriptomics.gtex_age_tissue_count > 0 && prof.aging_transcriptomics.gtex_top_tissues.length && prof.aging_transcriptomics.gtex_max_age_r2 != null
              ? `GTEx V8 age variance in ${prof.aging_transcriptomics.gtex_age_tissue_count} tissues (max R2=${prof.aging_transcriptomics.gtex_max_age_r2.toFixed(3)} in ${prof.aging_transcriptomics.gtex_top_tissues[0].tissue})`
              : '',
            prof.aging_transcriptomics.age_heteroscedasticity
              ? `age-heteroscedastic (${prof.aging_transcriptomics.het_tissues.slice(0, 3).join(', ')})`
              : '',
            prof.aging_transcriptomics.plasma_mrna_concordance
              ? `mRNA vs plasma protein: ${prof.aging_transcriptomics.plasma_mrna_concordance.replaceAll('_', ' ')}`
              : '',
          ].filter(Boolean).join('; ')
        : 'No significant human aging mRNA signal in Peters 2015 or Yamamoto 2022'
    }`,
    `- **Human DNA methylation aging & mortality CpGs (Bernabeu 2023 N=18,413 + Horvath 2013, CC BY):** ${
      prof.epigenetic_methylation
        ? [
            prof.epigenetic_methylation.mortality_cpgs > 0
              ? `all-cause mortality EWAS: ${prof.epigenetic_methylation.mortality_cpgs} CpGs (top ${prof.epigenetic_methylation.top_mortality_cpg ?? ''})`
              : '',
            prof.epigenetic_methylation.horvath_cpgs.length
              ? `Horvath 2013 pan-tissue clock: ${prof.epigenetic_methylation.horvath_cpgs.map(h => h.cpg).join(', ')}`
              : '',
            prof.epigenetic_methylation.cage_clock_count > 0
              ? `Bernabeu cAge clock: ${prof.epigenetic_methylation.cage_clock_count} CpGs`
              : '',
            prof.epigenetic_methylation.linear_age_cpgs > 0
              ? `linear age EWAS: ${prof.epigenetic_methylation.linear_age_cpgs} CpGs (${prof.epigenetic_methylation.linear_direction ?? ''}, top ${prof.epigenetic_methylation.top_linear_cpg ?? ''})`
              : '',
            prof.epigenetic_methylation.nonlinear_age_cpgs > 0
              ? `non-linear CpG^2 age EWAS: ${prof.epigenetic_methylation.nonlinear_age_cpgs} CpGs (top ${prof.epigenetic_methylation.top_nonlinear_cpg ?? ''})`
              : '',
          ].filter(Boolean).join('; ')
        : 'No epigenome-wide significant CpG recorded in Bernabeu 2023 or Horvath 2013'
    }`,
    `- **Human plasma aging biomarker (Oh 2023 Nature + UKB ProtAge 2024, CC BY 4.0):** ${
      prof.plasma_biomarker
        ? `${prof.plasma_biomarker.direction.replaceAll('_', ' ')} with human age in blood plasma${
            prof.plasma_biomarker.age_qval != null && prof.plasma_biomarker.age_beta != null
              ? ` (beta=${prof.plasma_biomarker.age_beta >= 0 ? '+' : ''}${prof.plasma_biomarker.age_beta.toFixed(4)}, q=${prof.plasma_biomarker.age_qval.toExponential(2)})`
              : ''
          }${prof.plasma_biomarker.organ_clock ? `; organ plasma clock: ${prof.plasma_biomarker.organ_clock}` : ''}${
            prof.plasma_biomarker.protage20
              ? '; UKB ProtAge20 core mortality biomarker'
              : prof.plasma_biomarker.protage
                ? '; UKB ProtAge clock protein'
                : ''
          }`
        : 'Not quantified in Oh 2023 / UKB ProtAge human plasma panels'
    }`,
    `- **UK Biobank Pharma Proteomics (Sun 2023 Nature, N=54,219, CC BY 4.0):** ${
      prof.ukb_pqtl
        ? ([
            prof.ukb_pqtl.age_beta != null && prof.ukb_pqtl.age_log10p != null
              ? `N=54,219 plasma age slope: beta=${prof.ukb_pqtl.age_beta >= 0 ? '+' : ''}${prof.ukb_pqtl.age_beta.toFixed(4)} (-log10P=${prof.ukb_pqtl.age_log10p.toFixed(1)})`
              : '',
            prof.ukb_pqtl.has_cis_pqtl && prof.ukb_pqtl.cis_pqtl_beta != null && prof.ukb_pqtl.cis_pqtl_log10p != null && prof.ukb_pqtl.cis_h2 != null
              ? `primary cis-pQTL MR instrument: ${prof.ukb_pqtl.cis_pqtl_rsid ?? 'variant'} (beta=${prof.ukb_pqtl.cis_pqtl_beta >= 0 ? '+' : ''}${prof.ukb_pqtl.cis_pqtl_beta.toFixed(4)}, -log10P=${prof.ukb_pqtl.cis_pqtl_log10p.toFixed(1)}, cis h2=${prof.ukb_pqtl.cis_h2.toFixed(3)})`
              : prof.ukb_pqtl.has_cis_pqtl && prof.ukb_pqtl.cis_pqtl_log10p != null
                ? `primary cis-pQTL MR instrument: ${prof.ukb_pqtl.cis_pqtl_rsid ?? 'variant'} (-log10P=${prof.ukb_pqtl.cis_pqtl_log10p.toFixed(1)})`
                : '',
            prof.ukb_pqtl.gtex_coloc_count > 0 && prof.ukb_pqtl.gtex_coloc_max_pph4 != null
              ? `GTEx tissue eQTL colocalization: ${prof.ukb_pqtl.gtex_coloc_count} tissues (max PP.H4=${prof.ukb_pqtl.gtex_coloc_max_pph4.toFixed(3)}, ${prof.ukb_pqtl.gtex_coloc_concordant ?? 'colocalized'})`
              : '',
            prof.ukb_pqtl.sex_dimorphic && prof.ukb_pqtl.age_sex_beta != null && prof.ukb_pqtl.age_sex_log10p != null
              ? `human Age*Sex dimorphic plasma aging (beta=${prof.ukb_pqtl.age_sex_beta >= 0 ? '+' : ''}${prof.ukb_pqtl.age_sex_beta.toFixed(4)}, -log10P=${prof.ukb_pqtl.age_sex_log10p.toFixed(1)})`
              : '',
          ].filter(Boolean).join('; ') || `Assayed in UKB-PPP (${prof.ukb_pqtl.ukb_protein_id})`)
        : 'Not assayed on UKB-PPP Olink Explore 3072 panel'
    }`,
    `- **Empirical human CRISPRi Perturb-seq knockdown (Replogle 2022 Cell, CC BY 4.0):** ${
      prof.perturbseq
        ? `assayed in ${prof.perturbseq.cell_lines.join('/')} (primary ${prof.perturbseq.primary_cell_line}, ${prof.perturbseq.cells_filtered} cells${
            prof.perturbseq.on_target_fold_expr != null ? `, on-target fold=${prof.perturbseq.on_target_fold_expr.toFixed(2)}` : ''
          }, ${prof.perturbseq.de_gene_count} genome-wide DE genes, ${prof.perturbseq.aging_genes_shifted} HALO aging genes shifted |Z| >= 0.5); SenMayo SASP knockdown shift: ${prof.perturbseq.senmayo_down} down vs ${prof.perturbseq.senmayo_up} up; CellAge induces-senescence shift: ${prof.perturbseq.cellage_induces_down} down vs ${prof.perturbseq.cellage_induces_up} up${
            prof.perturbseq.signor_tested > 0
              ? `; SIGNOR 1-hop empirical concordance: ${prof.perturbseq.signor_concordant}/${prof.perturbseq.signor_tested}`
              : ''
          }`
        : 'Not perturbed in Replogle 2022 RPE1/K562 CRISPRi Perturb-seq screens'
    }`,
    `- **Human aging clinical trials (ClinicalTrials.gov v2, Public Domain):** ${
      prof.clinical_trials
        ? `${prof.clinical_trials.total_trials} interventional trials (${prof.clinical_trials.aging_specific_trials} direct aging/frailty/older-adult, ${prof.clinical_trials.active_trials} active, ${prof.clinical_trials.completed_trials} completed, ${prof.clinical_trials.stopped_trials} stopped${
            prof.clinical_trials.safety_stopped ? `, ${prof.clinical_trials.safety_stopped} safety-stopped` : ''
          }${
            prof.clinical_trials.efficacy_stopped ? `, ${prof.clinical_trials.efficacy_stopped} efficacy-stopped` : ''
          }); drugs: ${prof.clinical_trials.matched_drugs.slice(0, 5).join(', ')}${
            prof.clinical_trials.why_stopped_samples.length
              ? `; stop notes: ${prof.clinical_trials.why_stopped_samples.slice(0, 2).map(w => `${w.nct} [${w.category}]: ${w.reason}`).join('; ')}`
              : ''
          }`
        : 'No matched interventional aging/age-disease trials on ClinicalTrials.gov'
    }`,
    `- **Human causal aging genetics (Timmers 2020 SMR, McCartney 2021 clocks, Morseburg 2025 UKB; CC BY 4.0):** ${
      prof.causal_genetics
        ? `tier=${prof.causal_genetics.tier}${
            prof.causal_genetics.smr_direction && prof.causal_genetics.smr_z != null
              ? `; SMR-HEIDI ${prof.causal_genetics.smr_mode} Z=${prof.causal_genetics.smr_z >= 0 ? '+' : ''}${prof.causal_genetics.smr_z.toFixed(2)} (${prof.causal_genetics.smr_direction.replaceAll('_', ' ')}${
                  prof.causal_genetics.age_shift_role ? `, age-shift=${prof.causal_genetics.age_shift_role.replaceAll('_', ' ')}` : ''
                })`
              : ''
          }${
            prof.causal_genetics.epigenetic_clocks.length
              ? `; epigenetic clock GWAS/mQTL: ${prof.causal_genetics.epigenetic_clocks.join(', ')}`
              : ''
          }${
            prof.causal_genetics.proteomic_g2g_score != null
              ? `; UKB proteomic-age G2G rank ${prof.causal_genetics.proteomic_g2g_rank} (score ${prof.causal_genetics.proteomic_g2g_score.toFixed(2)})`
              : ''
          }${
            prof.causal_genetics.exwas_p != null && prof.causal_genetics.exwas_beta != null
              ? `; exploratory UKB ExWAS ${prof.causal_genetics.exwas_mask} beta=${prof.causal_genetics.exwas_beta >= 0 ? '+' : ''}${prof.causal_genetics.exwas_beta.toFixed(2)} (nominal p=${prof.causal_genetics.exwas_p.toExponential(2)})`
              : ''
          }`
        : 'No signal in Timmers 2020 / McCartney 2021 / Morseburg 2025 human aging genetics'
    }`,
    `- **Mouse ortholog max sequence identity:** ${clin?.mouse_ortholog_pct != null ? `${clin.mouse_ortholog_pct}%` : 'n/a'}`,
    `- **Mammalian mouse knockout model (IMPC/MGI via Open Targets 26.09, strictly non-human):** ${
      prof.mouse_ko
        ? `${prof.mouse_ko.phenotype_count} phenotypes across ${prof.mouse_ko.model_count} models; ${
            prof.mouse_ko.developmental_lethal
              ? 'DEVELOPMENTALLY LETHAL (consider inducible/conditional Cre or chemical probe)'
              : 'viable adult knockout'
          }${
            prof.mouse_ko.lifespan_extended
              ? `; EXTENDED LIFESPAN (${prof.mouse_ko.aging_lifespan_phenotypes.join(', ')})`
              : prof.mouse_ko.premature_aging_or_short_life
                ? `; premature aging/short life (${prof.mouse_ko.aging_lifespan_phenotypes.slice(0, 3).join(', ')})`
                : ''
          }${prof.mouse_ko.top_phenotypes.length ? `; exemplars: ${prof.mouse_ko.top_phenotypes.slice(0, 4).join(', ')}` : ''}`
        : 'No IMPC/MGI mouse knockout phenotype recorded'
    }`,
    `- **High-quality selective wet-lab chemical probes (${clin?.hq_probes?.length ?? 0}):** ${clin?.hq_probes?.join(', ') || 'None listed in Chemical Probes Portal / Open Targets'}`,
    `- **SIGNOR chemical modulators (${chemicals.length}):** ${chemicals.length ? chemicals.slice(0, 6).map(c => `${c.compound} (${c.polarity}${c.drugage ? `; DrugAge ${c.drugage.significant_increases}/${c.drugage.assays} sig+` : ''})`).join('; ') : 'None in SIGNOR 4.0'}`,
    '',
    '## 4. Directed SIGNOR 4.0 Causal Signaling and Feedback Loops',
    `- **BioGRID multi-validated physical partners:** ${prof.biogrid_partners}`,
    `- **SIGNOR directed causal degree:** ${causalIn.length} upstream regulators, ${causalOut.length} downstream aging targets`,
  );

  if (causalIn.length) {
    lines.push('- **Top upstream regulators:** ' + causalIn.slice(0, 8).map(e => `${e.from} ${e.polarity} ${sym}${e.mechanisms[0] ? ` (${e.mechanisms[0]})` : ''}`).join('; '));
  }
  if (causalOut.length) {
    lines.push('- **Top downstream aging targets:** ' + causalOut.slice(0, 8).map(e => `${sym} ${e.polarity} ${e.to}${e.mechanisms[0] ? ` (${e.mechanisms[0]})` : ''}`).join('; '));
  }
  if (loops.length) {
    lines.push(`- **Signed feedback loops involving ${sym} (${loops.length} shown):**`);
    for (const lp of loops) {
      lines.push(`  - [${lp.loop_type}] ${lp.nodes.join(' -> ')}`);
    }
  } else {
    lines.push(`- **Signed feedback loops involving ${sym}:** None (2-to-3-node cycles in SIGNOR 4.0)`);
  }

  const stRes = computeTargetStressTest(cross, sym, 'inhibit');
  lines.push(
    '',
    '## 5. Sources and Research-Use Notice',
    'Generated deterministically from HALO pinned releases: GenAge 21 (CC BY 3.0), CellAge 3 & CellSignatures (CC BY 3.0), SenMayo 2022 (CC BY 4.0), LongevityMap 3 (CC BY 3.0), DrugAge 5 (CC BY 3.0), BioGRID 4.4.244 (MIT), Reactome 98 (CC0), SIGNOR 4.0 (CC BY 4.0), Open Targets Platform 26.09 (CC0 1.0) and NCBI ClinVar (Public Domain). Research catalogue only; not for clinical decision-making.',
  );

  if (!('error' in stRes)) {
    const bp = stRes.blueprint;
    const riskChecks = stRes.checks.filter(c => c.status === 'fail' || c.status === 'caution');
    const repurpTxt = bp.recommended_repurposing_drugs.map(d => `${d.compound} (${d.max_stage})`).join(', ') || 'None';
    const probesTxt = bp.wet_lab_chemical_probes.join(', ') || 'None';
    const toxTxt = bp.toxicity_monitor_cells.map(t => `${t.label} (${t.ncpm.toFixed(1)} nCPM)`).join(', ') || 'None >= 15 nCPM';
    const pdBio = bp.human_pd_biomarkers;
    const downPd = pdBio.downstream_counter_aging_plasma.map(p => `${p.symbol} (${p.predicted_state})`).join(', ') || 'None';
    const directPlTxt = pdBio.direct_plasma
      ? `${pdBio.direct_plasma.direction.replaceAll('_', ' ')}${pdBio.direct_plasma.organ_clock ? `, ${pdBio.direct_plasma.organ_clock} clock` : ''}${pdBio.direct_plasma.protage ? ', UKB ProtAge' : ''}`
      : 'Not in panel';

    lines.push(
      '',
      '## 6. Target Risk Check & Experimental Blueprint',
      `- **Default perturbation audited:** Inhibit ${sym}`,
      `- **Overall verdict:** \`${stRes.verdict}\` (${stRes.counts.pass} pass, ${stRes.counts.caution} caution, ${stRes.counts.fail} fail, ${stRes.counts.unknown} unmeasured)`,
      `- **Summary:** ${stRes.summary}`,
    );
    if (riskChecks.length > 0) {
      lines.push(`- **Flagged risk checks (${riskChecks.length}):**`);
      for (const chk of riskChecks) {
        lines.push(`  - [${chk.status.toUpperCase()}] ${chk.label}: ${chk.headline}`);
      }
    } else {
      lines.push('- **Flagged risk checks:** None');
    }
    lines.push(
      `- **Non-oncology repurposing candidates:** ${repurpTxt}`,
      `- **Selective wet-lab chemical probes:** ${probesTxt}`,
      `- **Critical single-cell toxicity monitoring (>= 15 nCPM, HPA 26.0):** ${toxTxt}`,
      `- **Human PD biomarkers:** direct plasma (${directPlTxt}); DNAm mortality CpGs=${pdBio.direct_dnam_mortality_cpgs}, Horvath=${pdBio.direct_dnam_clocks.horvath_cpgs}, cAge=${pdBio.direct_dnam_clocks.cage_clock_count}; downstream counter-aging plasma: ${downPd}`,
    );
    if (bp.compartment_warning) {
      lines.push(`- **Compartment warning:** ${bp.compartment_warning}`);
    }
    if (bp.human_intervention_note) {
      lines.push(`- **Human interventional benchmarks (MetaMEx 2020 & Gill 2022):** ${bp.human_intervention_note}`);
    }
    if (bp.senepy_note) {
      lines.push(`- **In-vivo single-cell senescence (SenePy 2025):** ${bp.senepy_note}`);
    }
    if (bp.sc_immune_clock_note) {
      lines.push(`- **Single-cell human immune aging clock (Li 2025):** ${bp.sc_immune_clock_note}`);
    }
    if (bp.aging_wave_note) {
      lines.push(`- **Nonlinear human aging wave (Shen 2024):** ${bp.aging_wave_note}`);
    }
    if (bp.centenarian_note) {
      lines.push(`- **Centenarian plasma proteome (SWISS100 / Delhaes 2026):** ${bp.centenarian_note}`);
    }
    if (bp.chip_note) {
      lines.push(`- **Clonal hematopoiesis guard (Kar 2022 UKB N=200,453):** ${bp.chip_note}`);
    }
    if (bp.multi_ancestry_clock_note) {
      lines.push(`- **Multi-ancestry organ plasma clock (Wang 2026 N=48,393):** ${bp.multi_ancestry_clock_note}`);
    }
    if (bp.telomere_note) {
      lines.push(`- **Telomere length genetics (Codd 2021 UKB N=472,174):** ${bp.telomere_note}`);
    }
    if (bp.muscle_sc_note) {
      lines.push(`- **Skeletal muscle single-cell aging (Kedlian 2024):** ${bp.muscle_sc_note}`);
    }
    if (bp.sasp_secretome_note) {
      lines.push(`- **Secreted SASP proteome (Basisty 2020):** ${bp.sasp_secretome_note}`);
    }
    if (bp.brain_seaad_note) {
      lines.push(`- **Aged-brain vulnerable neurons (SEA-AD 2024):** ${bp.brain_seaad_note}`);
    }
    if (bp.organ_sc_note) {
      lines.push(`- **Organ single-cell aging (Read 2024 / Whytock 2024 / Sole-Boldo 2020):** ${bp.organ_sc_note}`);
    }
    if (bp.dna_genome_note) {
      lines.push(`- **DNA & gene therapy profile:** ${bp.dna_genome_note}`);
    }
    lines.push(
      `- **Preclinical mouse strategy (non-human IMPC/MGI):** ${bp.preclinical_mouse_strategy}`,
      `- **SIGNOR negative rebound loops:** ${bp.rebound_loop_count}`,
      '',
    );
  } else {
    lines.push('');
  }

  return { symbol: sym, markdown: lines.join('\n') };
}

function fmtSigned(n: number): string {
  return n > 0 ? `+${n}` : `${n}`;
}

export function buildComboDossierMarkdown(combo: ComboCascadeResult): string {
  const sa = combo.safety_audit;
  const aLincs = combo.arm_a.summary.lincs_empirical;
  const bLincs = combo.arm_b.summary.lincs_empirical;
  const lines: string[] = [
    `# HALO Translational Combination Dossier: ${combo.arm_a.label} + ${combo.arm_b.label}`,
    '',
    `- **Overall 3-pillar human safety verdict:** ${sa.overall_flag.replaceAll('_', ' ').toUpperCase()}`,
    `- **Signaling scope:** ${combo.depth}-hop SIGNOR 4.0 (${combo.direct_only ? 'direct edges only' : 'all curated causal edges'})`,
    `- **Union aging genes reached:** ${combo.summary.union_genes} (${combo.summary.convergent} convergent, ${combo.summary.opposing} opposing, ${combo.summary.only_a} Arm A only, ${combo.summary.only_b} Arm B only)`,
    `- **Feedback-loop interception:** Arm B intercepts ${combo.summary.loops_a_intercepted_by_b} Arm A loops; Arm A intercepts ${combo.summary.loops_b_intercepted_by_a} Arm B loops`,
    `- **Reactome hallmark expansion:** ${combo.hallmark_expansion.total_union} processes (${combo.hallmark_expansion.shared.length} shared, ${combo.hallmark_expansion.only_a.length} Arm A only, ${combo.hallmark_expansion.only_b.length} Arm B only)`,
    '',
    '## 1. Three-Pillar Human Combination Safety Audit',
    '',
  ];

  if (sa.warnings.length) {
    lines.push('### Safety & Pharmacokinetic Warnings', '');
    for (const w of sa.warnings) lines.push(`- ${w}`);
    lines.push('');
  }
  if (sa.strengths.length) {
    lines.push('### Safety Strengths & Readiness', '');
    for (const s of sa.strengths) lines.push(`- ${s}`);
    lines.push('');
  }

  lines.push('### Pillar 1: Critical Human Single-Cell Exposure (HPA 26.0)', '');
  lines.push('| Cell type | Arm A peak (nCPM) | Arm B peak (nCPM) | Overlap risk | Severity |');
  lines.push('| --- | --- | --- | --- | --- |');
  for (const row of sa.single_cell_exposure) {
    const aTxt = row.arm_a_gene ? `${row.arm_a_gene} (${row.arm_a_max_ncpm.toFixed(1)})` : '0.0';
    const bTxt = row.arm_b_gene ? `${row.arm_b_gene} (${row.arm_b_max_ncpm.toFixed(1)})` : '0.0';
    lines.push(`| ${row.label} | ${aTxt} | ${bTxt} | ${row.overlapping_risk ? 'YES' : 'no'} | ${row.severity} |`);
  }

  lines.push('', '### Pillar 2: Post-Marketing FDA FAERS & Regulatory Warnings (Open Targets 26.09 / ChEMBL)', '');
  lines.push(`- **Shared FDA FAERS signals:** ${(sa.shared_faers_events ?? []).length ? (sa.shared_faers_events ?? []).join(', ') : 'None in top-12 per-drug FAERS profiles'}`);
  if (sa.arm_a_pv) {
    lines.push(`- **Arm A (${sa.arm_a_pv.chembl_id}):** withdrawn=${sa.arm_a_pv.withdrawn ? 'YES' : 'no'}, black-box=${sa.arm_a_pv.black_box_warning ? 'YES' : 'no'}, FAERS signals=${sa.arm_a_pv.faers_total_signals}, ClinPGx variants=${sa.arm_a_pv.pgx_variant_count}`);
  }
  if (sa.arm_b_pv) {
    lines.push(`- **Arm B (${sa.arm_b_pv.chembl_id}):** withdrawn=${sa.arm_b_pv.withdrawn ? 'YES' : 'no'}, black-box=${sa.arm_b_pv.black_box_warning ? 'YES' : 'no'}, FAERS signals=${sa.arm_b_pv.faers_total_signals}, ClinPGx variants=${sa.arm_b_pv.pgx_variant_count}`);
  }

  lines.push('', '### Pillar 3: Pharmacogenomic / PK Clearance & Transporter Overlap (ClinPGx)', '');
  lines.push(`- **Shared PK/ADME genes:** ${(sa.shared_pk_genes ?? []).length ? (sa.shared_pk_genes ?? []).join(', ') : 'None detected across ClinPGx CYP/UGT/transporter records'}`);
  const bbbA = combo.arm_a.summary.bbb_permeability;
  const bbbB = combo.arm_b.summary.bbb_permeability;
  if (bbbA || bbbB) {
    lines.push('', '### Experimental Blood-Brain Barrier Permeability (B3DB, CC0 1.0)', '');
    if (bbbA) lines.push(`- **Arm A (${combo.arm_a.label}):** ${bbbA.bbb_class}${bbbA.logbb != null ? ` (logBB ${bbbA.logbb.toFixed(2)})` : ''}`);
    if (bbbB) lines.push(`- **Arm B (${combo.arm_b.label}):** ${bbbB.bbb_class}${bbbB.logbb != null ? ` (logBB ${bbbB.logbb.toFixed(2)})` : ''}`);
  }

  if (aLincs || bLincs) {
    lines.push('', '## 2. Empirical Human Cell-Line Grounding (NIH LINCS L1000 x GTEx v8 x MetaMEx)', '');
    for (const [tag, lbl, rec] of [
      ['Arm A', combo.arm_a.label, aLincs],
      ['Arm B', combo.arm_b.label, bLincs],
    ] as const) {
      if (!rec) continue;
      const ex = rec.exercise_concordance;
      const exTxt = ex
        ? `; MetaMEx exercise/disuse: TR ${fmtSigned(ex.tr_net)} (${ex.tr_concordant}/${ex.tr_discordant}), Inactivity reversal ${fmtSigned(ex.in_net)} (${ex.in_reverses} rev / ${ex.in_mimics} mimic) [${ex.flag.replaceAll('_', ' ')}]`
        : '';
      lines.push(
        `- **${tag} (${lbl} / L1000 ${rec.lincs_name}):** reverses [${rec.reverses_organs.join(', ') || 'none'}], aggravates [${rec.aggravates_organs.join(', ') || 'none'}], SenMayo SASP net ${fmtSigned(rec.senmayo_net)}${exTxt}`,
      );
    }
  }

  lines.push('', '## 3. Human Clinical Trial Pharmacodynamic (PD) Biomarkers', '');
  const plasma = sa.trial_pd_readouts.counter_aging_plasma.slice(0, 12);
  if (plasma.length) {
    lines.push('### Counter-Aging Circulating Plasma Proteins (Oh 2023 / UKB ProtAge)', '');
    lines.push('| Gene | Predicted state | Plasma age trend | Organ clock | UKB ProtAge |');
    lines.push('| --- | --- | --- | --- | --- |');
    for (const p of plasma) {
      lines.push(`| ${p.symbol} | ${p.state} | ${p.plasma_direction} | ${p.organ_clock ?? 'systemic'} | ${p.protage ? 'yes' : 'no'} |`);
    }
    lines.push('');
  }
  const dnam = sa.trial_pd_readouts.mortality_or_clock_dnam.slice(0, 10);
  if (dnam.length) {
    lines.push('### DNA Methylation Mortality & Clock Genes (Bernabeu 2023 / Horvath 2013)', '');
    lines.push('| Gene | Mortality CpGs | Horvath CpGs | cAge clock probes |');
    lines.push('| --- | ---: | ---: | ---: |');
    for (const d of dnam) {
      lines.push(`| ${d.symbol} | ${d.mortality_cpgs} | ${d.horvath_cpgs} | ${d.cage_clock_count} |`);
    }
    lines.push('');
  }

  lines.push(
    '---',
    'Generated locally by HALO (https://bioassembly.github.io/halo/). Primary open sources: SIGNOR 4.0 (CC BY 4.0), Human Protein Atlas 26.0 (CC BY 4.0), Open Targets 26.09 / ChEMBL / FAERS / ClinPGx (CC0 1.0), GTEx v8 (CC BY 4.0), NIH LINCS L1000 (Public Domain), MetaMEx (Pillon et al., Nature Communications 2020, DOI: 10.1038/s41467-019-13869-w, CC BY 4.0), Gill et al. (eLife 2022, DOI: 10.7554/eLife.71624, CC BY 4.0), Oh et al. (Nature 2023, CC BY 4.0), Bernabeu et al. (Genome Medicine 2023, CC BY 4.0).',
  );
  return lines.join('\n') + '\n';
}

export function buildOrganPairDossierMarkdown(
  anchor: OrganBalanceDrugRow,
  hit: OrganBalancePartnerHit,
): string {
  const b = hit.partner;
  const lines: string[] = [
    `# HALO Cross-Organ Balancing Pair Dossier: ${anchor.compound} + ${b.compound}`,
    '',
    `- **Anchor:** ${anchor.compound} (reverses ${anchor.reversed_count} organs, aggravates ${anchor.aggravated_count}: ${anchor.aggravates_organs.join(', ') || 'none'})`,
    `- **Partner:** ${b.compound} (${b.max_stage ?? b.indication_scope}; targets: ${b.targets.join(', ') || 'LINCS-profiled'})`,
    `- **Organs rescued:** ${hit.rescued_organs.join(', ') || 'none'} (aggravated organ count reduced by ${hit.aggravated_reduction})`,
    `- **Combined profile:** reverses ${hit.combined_reverses.length} organs (${hit.combined_reverses.join(', ') || 'none'}), aggravates ${hit.combined_aggravates.length} (${hit.combined_aggravates.join(', ') || 'none'}), net score ${fmtSigned(hit.combined_net)}`,
    `- **3-pillar combination safety verdict:** ${hit.combo_safety_risk.toUpperCase()}`,
    `- **Pillar 1 (HPA single-cell overlap):** ${hit.overlapping_tissues.join(', ') || 'None >= 15 nCPM'}`,
    `- **Pillar 2 (Shared FDA FAERS signals):** ${hit.shared_faers_events.join(', ') || 'None in top-12'}`,
    `- **Pillar 3 (Shared ClinPGx PK/ADME genes):** ${hit.shared_pk_genes.join(', ') || 'None detected'}`,
    `- **Blood-brain barrier permeability (B3DB):** Anchor=${anchor.bbb ? `${anchor.bbb.bbb_class}${anchor.bbb.logbb != null ? ` (logBB ${anchor.bbb.logbb.toFixed(2)})` : ''}` : 'unmeasured'}, Partner=${b.bbb ? `${b.bbb.bbb_class}${b.bbb.logbb != null ? ` (logBB ${b.bbb.logbb.toFixed(2)})` : ''}` : 'unmeasured'}`,
    '',
    '## 10-Organ GTEx v8 x NIH LINCS L1000 Balance Table',
    '',
    '| Organ | Anchor score | Partner score | Combined score | Status |',
    '| --- | ---: | ---: | ---: | --- |',
  ];
  for (const o of BALANCE_ORGANS) {
    const sa = anchor.organ_scores[o] ?? 0;
    const sb = b.organ_scores[o] ?? 0;
    const sc = hit.combined_scores[o] ?? 0;
    const status = hit.rescued_organs.includes(o)
      ? 'Rescued'
      : sc >= 2
        ? 'Reverses aging'
        : sc <= -2
          ? 'Aggravated'
          : 'Neutral';
    lines.push(`| ${o} | ${fmtSigned(sa)} | ${fmtSigned(sb)} | ${fmtSigned(sc)} | ${status} |`);
  }

  lines.push('', '## Human Exercise & Disuse Concordance (MetaMEx, 66 Human Trials)', '');
  for (const [role, drug] of [['Anchor', anchor], ['Partner', b]] as const) {
    const ex = drug.exercise_concordance;
    if (ex) {
      lines.push(
        `- **${role} (${drug.compound}):** Resistance training net ${fmtSigned(ex.tr_net)} (${ex.tr_concordant} concordant / ${ex.tr_discordant} discordant), Physical inactivity reversal ${fmtSigned(ex.in_net)} (${ex.in_reverses} rev / ${ex.in_mimics} mimic) -> **${ex.flag.replaceAll('_', ' ')}**`,
      );
    }
  }

  lines.push(
    '',
    '---',
    'Generated locally by HALO (https://bioassembly.github.io/halo/). Sources: GTEx v8 (CC BY 4.0), NIH LINCS L1000 (Public Domain), Open Targets 26.09 / ChEMBL / FAERS / ClinPGx (CC0 1.0), Human Protein Atlas 26.0 (CC BY 4.0), MetaMEx (Pillon et al., Nature Communications 2020, DOI: 10.1038/s41467-019-13869-w, CC BY 4.0).',
  );
  return lines.join('\n') + '\n';
}

export function buildRegimenDossierMarkdown(
  regimen: OptimalRegimenHit,
  goal: RegimenGoal,
): string {
  const a = regimen.drug_a;
  const b = regimen.drug_b;
  const goalLabels: Record<RegimenGoal, string> = {
    whole_body: 'Whole-body healthy aging (0 aggravated organs, muscle-sparing)',
    brain_cns: 'Brain & CNS protection (requires BBB+ brain-reversing arm)',
    senomorphic: 'Senomorphic & muscle-sparing (maximizes SenMayo SASP suppression)',
  };
  const lines: string[] = [
    `# HALO Optimal 2-Drug Clinical Regimen Dossier: ${a.compound} + ${b.compound}`,
    '',
    `- **Optimization goal:** ${goalLabels[goal]}`,
    `- **Arm A:** ${a.compound} (${a.max_stage ?? a.indication_scope}${a.non_oncology ? ', non-oncology' : ''}; targets: ${a.targets.join(', ') || 'LINCS-profiled'})`,
    `- **Arm B:** ${b.compound} (${b.max_stage ?? b.indication_scope}${b.non_oncology ? ', non-oncology' : ''}; targets: ${b.targets.join(', ') || 'LINCS-profiled'})`,
    `- **Three-pillar human safety status:** CLEAN (zero shared targets, zero HPA single-cell overlap >= 15 nCPM, zero shared top-12 FDA FAERS signals, zero shared ClinPGx PK/ADME clearance/transporter genes)`,
    `- **Combined organ balance:** reverses ${regimen.combined_reverses.length} organs (${regimen.combined_reverses.join(', ') || 'none'}), aggravates ${regimen.combined_aggravates.length} (${regimen.combined_aggravates.join(', ') || 'none'}), net organ score ${fmtSigned(regimen.combined_net)}`,
    `- **Combined SenMayo SASP suppression net:** ${fmtSigned(regimen.combined_senmayo_net)}`,
    `- **BBB+ brain reversal coverage:** ${regimen.bbb_brain_covered ? 'YES' : 'No'} (Arm A=${a.bbb ? a.bbb.bbb_class : 'unmeasured'}, Arm B=${b.bbb ? b.bbb.bbb_class : 'unmeasured'})`,
    '',
    '## 10-Organ GTEx v8 x NIH LINCS L1000 Regimen Table',
    '',
    '| Organ | Arm A score | Arm B score | Combined score | Status |',
    '| --- | ---: | ---: | ---: | --- |',
  ];
  for (const o of BALANCE_ORGANS) {
    const sa = a.organ_scores[o] ?? 0;
    const sb = b.organ_scores[o] ?? 0;
    const sc = regimen.combined_scores[o] ?? 0;
    const status = sc >= 2 ? 'Reverses aging' : sc <= -2 ? 'Aggravated' : 'Neutral';
    lines.push(`| ${o} | ${fmtSigned(sa)} | ${fmtSigned(sb)} | ${fmtSigned(sc)} | ${status} |`);
  }
  lines.push('', '## Human Exercise & Disuse Check (MetaMEx, 66 Human Trials)', '');
  for (const [role, drug] of [['Arm A', a], ['Arm B', b]] as const) {
    const ex = drug.exercise_concordance;
    if (ex) {
      lines.push(
        `- **${role} (${drug.compound}):** Resistance training net ${fmtSigned(ex.tr_net)}, Inactivity reversal ${fmtSigned(ex.in_net)} -> **${ex.flag.replaceAll('_', ' ')}**`,
      );
    }
  }
  lines.push(
    '',
    '---',
    'Generated locally by HALO (https://bioassembly.github.io/halo/). Research catalogue only; not for clinical decision-making. Sources: GTEx v8 (CC BY 4.0), NIH LINCS L1000 (Public Domain), Open Targets 26.09 / ChEMBL / FAERS / ClinPGx (CC0 1.0), Human Protein Atlas 26.0 (CC BY 4.0), B3DB (Meng et al., Scientific Data 2021, DOI: 10.1038/s41597-021-01069-5, CC0 1.0), MetaMEx (Pillon et al., Nature Communications 2020, DOI: 10.1038/s41467-019-13869-w, CC BY 4.0).',
  );
  return lines.join('\n') + '\n';
}
