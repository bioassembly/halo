import type { CrossSourceIndex, GeneProfile } from './api';
import { computeCrosstalkAnalysis } from './crosstalk';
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
      '## 6. Adversarial Stress Test & Experimental Blueprint',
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
