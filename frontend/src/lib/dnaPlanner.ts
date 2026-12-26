/**
 * Deterministic client-side HALO DNA & Genome Profile engine.
 *
 * Mirrors halo_aging/dna_planner.py identically using factual,
 * non-prescriptive evidence labels across all 1,060 HALO genes.
 */
import type { CrossSourceIndex, GeneProfile, MammalSomaticRateRow } from './api';

export type DnaProfileKey =
  | 'variant_locus'
  | 'repair_protective'
  | 'age_elevated'
  | 'constrained_somatic'
  | 'grch38_mapped';

export interface DnaProfileMeta {
  label: string;
  description: string;
  tone: 'good' | 'info' | 'accent' | 'warn' | 'neutral';
}

export const PROFILE_META: Record<DnaProfileKey, DnaProfileMeta> = {
  variant_locus: {
    label: 'Human variant locus',
    description: 'Mapped human longevity, telomere, or mtDNA genetic locus',
    tone: 'accent',
  },
  repair_protective: {
    label: 'Repair / protective',
    description: 'DNA repair crew, mtDNA biogenesis, progeroid gene, protective SMR, or centenarian preserved',
    tone: 'good',
  },
  age_elevated: {
    label: 'Age-elevated / SASP',
    description: 'Aging-upward plasma, core SASP, universal senescence, or damaging SMR',
    tone: 'info',
  },
  constrained_somatic: {
    label: 'Constrained / somatic',
    description: 'Essential gene, cancer driver, LOEUF < 0.35, or somatic tissue mutations',
    tone: 'warn',
  },
  grch38_mapped: {
    label: 'GRCh38 mapped',
    description: 'Coordinates and coding size mapped on GRCh38',
    tone: 'neutral',
  },
};

export const AAV_FIT_LABELS: Record<string, string> = {
  single_aav: 'Single AAV (<=3.3 kb)',
  tight_single_aav: 'Tight single AAV (3.3-4.0 kb)',
  dual_aav_or_mrna: 'Dual AAV / mRNA (4.0-7.5 kb)',
  crispr_only: '>7.5 kb (exceeds AAV)',
  ncrna_compact: 'Compact ncRNA',
  unknown: 'Size unmapped',
};

export const DNA_CREW_LABELS: Record<string, string> = {
  double_strand_break: 'Double-strand break repair',
  nucleotide_excision: 'Nucleotide excision repair (NER)',
  base_excision: 'Base excision repair (BER)',
  damage_bypass_checkpoint: 'Damage checkpoint & bypass',
  mismatch_and_crosslink: 'Mismatch & crosslink repair',
  chromatin_remodeling: 'Chromatin remodeling',
  telomere_maintenance: 'Telomere maintenance',
  mitochondrial_biogenesis: 'Mitochondrial biogenesis',
};

export const SOMATIC_TISSUE_LABELS: Record<string, string> = {
  blood: 'Blood (CHIP / HSCs)',
  oral_epithelium: 'Oral epithelium',
  esophagus: 'Esophagus',
  stomach: 'Stomach lining',
  bladder: 'Bladder urothelium',
  male_germline: 'Male germline (sperm)',
};

export type GenomicRegimeKey =
  | 'safe_editable'
  | 'locked_clonal'
  | 'essential_hub'
  | 'peripheral';

export const REGIME_META: Record<GenomicRegimeKey, { label: string; short: string; color: string; tone: DnaProfileMeta['tone']; description: string }> = {
  safe_editable: {
    label: 'Safe editable subspace',
    short: 'Safe editable',
    color: '#15803d',
    tone: 'good',
    description: 'Relaxed coding constraint (LOEUF >= 0.35), zero somatic clonal selection, non-essential, rich cis-regulatory elements',
  },
  locked_clonal: {
    label: 'Locked clonal driver',
    short: 'Locked clonal',
    color: '#b91c1c',
    tone: 'warn',
    description: 'Positively selected normal-tissue somatic clone driver or cancer driver; direct editing carries clonal expansion risk',
  },
  essential_hub: {
    label: 'Essential developmental hub',
    short: 'Essential hub',
    color: '#b45309',
    tone: 'accent',
    description: 'High evolutionary constraint (LOEUF < 0.35) or DepMap core essential gene',
  },
  peripheral: {
    label: 'Peripheral aging locus',
    short: 'Peripheral',
    color: '#64748b',
    tone: 'neutral',
    description: 'Moderate or lower regulatory density without core clonal or essential flags',
  },
};

export interface GeneDnaPlanRow {
  entrez: string;
  id: string;
  symbol: string;
  chromosome: string;
  locus: string;
  biotype: string;
  canonical_transcript: string;
  protein_aa: number | null;
  cds_bp: number | null;
  aav_fit: string;
  aav_fit_label: string;
  dna_profile: DnaProfileKey;
  profile_label: string;
  profile_tone: DnaProfileMeta['tone'];
  evidence_summary: string;
  safety_context: string[];
  safety_flag_count: number;
  dna_crews: string[];
  is_dna_repair: boolean;
  is_chromatin: boolean;
  is_telomere_crew: boolean;
  is_mito_biogenesis: boolean;
  progeroid_syndromes: string[];
  mtdna_effect: string | null;
  mtdna_exwas_p: number | null;
  mtdna_gwas_p: number | null;
  somatic_stomach_muts: number;
  somatic_stomach_donors: number;
  chip_somatic_carriers: number;
  somatic_tissues: string[];
  somatic_pos_tissues: string[];
  somatic_tissue_count: number;
  exon_count: number;
  clinvar_path_total: number;
  clinvar_abe: number;
  clinvar_cbe: number;
  clinvar_prime: number;
  clinvar_structural: number;
  longevity_variant_count: number;
  aging_cpg_count: number;
  promoter_cpg_count: number;
  sarkar_cell_types: string[];
  sarkar_direction: string | null;
  gill_mptr_state: string | null;
  consensus_cell_reset: boolean;
  mammal_evolution_class: string | null;
  mammal_min_p: number | null;
  mortality_cpgs: number;
  longevitymap_sig: number;
  smr_direction: string | null;
  sc_organs: string[];
  sc_organ_count: number;
  dna_evidence_tags: string[];
  dna_signal_count: number;
  layer_count: number;
  genomic_regime: GenomicRegimeKey;
  genomic_regime_label: string;
  uncapped_ccre_count: number;
  ccre_per_10kb: number | null;
  rejuvenation_priority: number;
  epigenetic_guide_count: number;
  clean_organ_enhancers: string[];
  damage_cpg_count: number;
  adapt_cpg_count: number;
  loeuf: number | null;
}

export interface DnaPlanResult {
  summary: {
    total_genes: number;
    matched_genes: number;
    profile_counts: Record<DnaProfileKey, number>;
    regime_counts: Record<GenomicRegimeKey, number>;
    epigenetic_guide_genes: number;
    organ_enhancer_genes: number;
    damage_cpg_genes: number;
    aav_counts: Record<string, number>;
    dna_repair_genes: number;
    chromatin_genes: number;
    progeroid_genes: number;
    mtdna_genes: number;
    somatic_tissue_genes: number;
    pan_tissue_somatic_genes: number;
    multi_tissue_somatic_genes: number;
    somatic_tissues_profiled: number;
    base_editable_clinvar_genes: number;
    promoter_cpg_genes: number;
    consensus_reset_genes: number;
    mammal_evolution_genes: number;
    mammal_somatic_species: number;
  };
  mammal_somatic_rates: MammalSomaticRateRow[];
  total: number;
  limit: number;
  offset: number;
  rows: GeneDnaPlanRow[];
}

export interface DnaPlanQuery {
  profile?: string;
  regime?: string;
  epigenetic_guides_only?: boolean;
  organ_enhancer?: string;
  damage_cpg_only?: boolean;
  aav_fit?: string;
  dna_crew?: string;
  progeroid_only?: boolean;
  mtdna_only?: boolean;
  somatic_only?: boolean;
  somatic_tissue?: string;
  base_editable_only?: boolean;
  promoter_cpg_only?: boolean;
  reprogramming_only?: boolean;
  consensus_reset_only?: boolean;
  mammal_evo?: string;
  q?: string;
  limit?: number;
  offset?: number;
}

export function planGeneDna(entrez: string, prof: GeneProfile): GeneDnaPlanRow {
  const sym = prof.symbol;
  const gid = prof.id;
  const dna = prof.dna_arch ?? null;
  const locSum = prof.dna_locus_summary ?? null;
  const clin = prof.clinical ?? null;
  const cg = prof.causal_genetics ?? null;
  const lm = prof.longevitymap ?? null;
  const tg = prof.telomere_genetics ?? null;
  const chip = prof.chip ?? null;
  const stis = prof.somatic_tissue ?? null;
  const panSom = prof.pan_tissue_somatic ?? [];
  const mtdna = prof.mtdna_genetics ?? null;
  const trep = prof.transient_reprogramming ?? null;
  const hiv = prof.human_interventions ?? null;
  const mevo = prof.mammal_evolution ?? null;
  const ep = prof.epigenetic_methylation ?? null;
  const ps = prof.perturbseq ?? null;
  const pb = prof.plasma_biomarker ?? null;
  const cp = prof.centenarian_proteome ?? null;
  const sasp = prof.sasp_secretome ?? null;
  const sp = prof.senepy ?? null;
  const gr = prof.genomic_regime ?? null;
  const epiGuideCount = prof.epigenetic_guide_count ?? 0;
  const regimeKey = (gr?.regime && gr.regime in REGIME_META ? gr.regime : 'peripheral') as GenomicRegimeKey;

  const aavFit = dna?.aav_fit || 'unknown';
  const cdsBp = dna?.cds_bp ?? null;
  const chrom = dna?.chromosome || '';
  const startBp = dna?.start_bp ?? null;
  const endBp = dna?.end_bp ?? null;
  const strand = dna?.strand || '';
  const locus = chrom && startBp != null && endBp != null
    ? `chr${chrom}:${startBp.toLocaleString('en-US')}-${endBp.toLocaleString('en-US')} (${strand})`
    : '';

  const loeuf = clin?.gnomad_loeuf ?? null;
  const isEssential = Boolean(clin?.is_essential);
  const isCancer = Boolean(clin?.is_cancer_driver);
  const chipCarriers = chip?.somatic_carriers ?? 0;
  const stomachDonors = stis?.donor_count ?? 0;
  const stomachMuts = stis?.somatic_mut_count ?? 0;
  const somaticTissues = panSom.map((x) => x.tissue).filter(Boolean);
  const somaticPosTissues = panSom.filter((x) => x.positively_selected).map((x) => x.tissue);
  const extraPosTissues = somaticPosTissues.filter((t) => t !== 'blood' && t !== 'stomach');
  const clinvarPathTotal = locSum?.clinvar_path_total ?? 0;
  const clinvarAbe = locSum?.clinvar_abe ?? 0;
  const clinvarCbe = locSum?.clinvar_cbe ?? 0;
  const clinvarPrime = locSum?.clinvar_prime ?? 0;
  const clinvarStructural = locSum?.clinvar_structural ?? 0;
  const longevityVariantCount = locSum?.longevity_variants ?? 0;
  const agingCpgCount = locSum?.aging_cpgs ?? 0;
  const promoterCpgCount = locSum?.promoter_cpgs ?? 0;
  const exonCount = locSum?.exon_count ?? 0;
  const progeroid = dna?.progeroid_syndromes ? [...dna.progeroid_syndromes] : [];
  const saspInducer = Boolean(ps && (ps.senmayo_up - ps.senmayo_down) >= 3);

  const safetyContext: string[] = [];
  if (isEssential) safetyContext.push('DepMap essential gene');
  if (isCancer) safetyContext.push('IntOGen cancer driver');
  if (loeuf != null && loeuf < 0.35) safetyContext.push(`gnomAD LOEUF ${loeuf.toFixed(2)}`);
  if (chipCarriers > 0) safetyContext.push(`Blood CHIP (${chipCarriers.toLocaleString('en-US')} UKB carriers)`);
  if (stomachDonors >= 2) safetyContext.push(`Stomach somatic (${stomachMuts} muts, ${stomachDonors} donors)`);
  if (somaticTissues.length >= 2) {
    const tNames = somaticTissues.map((t) => (SOMATIC_TISSUE_LABELS[t] ?? t).split(' (')[0].toLowerCase()).join(', ');
    safetyContext.push(`Pan-tissue somatic clones (${somaticTissues.length} tissues: ${tNames})`);
  } else if (extraPosTissues.length > 0) {
    const tNames = extraPosTissues.map((t) => (SOMATIC_TISSUE_LABELS[t] ?? t).split(' (')[0].toLowerCase()).join(', ');
    safetyContext.push(`Normal-tissue positive selection (${tNames})`);
  }
  if (progeroid.length > 0) safetyContext.push(`ClinVar: ${progeroid[0]}`);
  if (tg?.pleiotropy_flag === 'cancer_lengthening_risk') safetyContext.push('Telomere cancer pleiotropy (Codd 2021)');
  else if (tg?.pleiotropy_flag === 'attrition_cad_fibrosis_risk') safetyContext.push('Telomere shortening pleiotropy (Codd 2021)');
  if (saspInducer) safetyContext.push('Perturb-seq SASP increase');
  if ((clin?.safety_liability_count ?? 0) > 0) safetyContext.push(`Open Targets safety flags (${clin!.safety_liability_count})`);

  const highConstraintOrSomatic = isCancer || isEssential || chipCarriers >= 5 || stomachDonors >= 3 || somaticPosTissues.length >= 2;
  const hasVariantLocus = Boolean(
    (lm?.significant ?? 0) >= 1
    || tg?.causal_prioritized
    || tg?.rare_lof_sig === 'bonferroni'
    || mtdna?.in_chong_gwas
    || mtdna?.in_gupta_heteroplasmy
    || (mtdna?.in_chong_exwas && mtdna.exwas_p != null && mtdna.exwas_p < 1e-4)
  );

  const ageElevatedFacts: string[] = [];
  if (cg?.smr_direction === 'damaging_higher_expr') ageElevatedFacts.push('SMR damaging higher expression (Timmers 2020)');
  if (pb?.direction === 'increases') ageElevatedFacts.push('Rises in aging plasma');
  if (sasp?.core_sasp_3inducers) ageElevatedFacts.push('Core SASP secretome');
  if (sp?.universal_human) ageElevatedFacts.push('Universal SenePy marker');
  if (prof.cellage_effect === 'Induces' && prof.cellage_cancer === 'No') ageElevatedFacts.push('Induces non-cancer senescence');

  const repairProtectiveFacts: string[] = [];
  if (progeroid.length > 0) repairProtectiveFacts.push(`${progeroid[0]} (ClinVar)`);
  if (cg?.smr_direction === 'protective_higher_expr') repairProtectiveFacts.push('SMR protective higher expression (Timmers 2020)');
  if (dna?.is_dna_repair) repairProtectiveFacts.push('DNA repair crew (Reactome 98)');
  if (dna?.is_mito_biogenesis) repairProtectiveFacts.push('Mitochondrial biogenesis');
  if (cp?.centenarian_class === 'youth_preserved') repairProtectiveFacts.push('Centenarian youth-preserved (SWISS100)');
  if (pb?.direction === 'decreases') repairProtectiveFacts.push('Declines in aging plasma');
  if (mevo?.dir_3l === 'constrained' || mevo?.dir_ell === 'constrained') repairProtectiveFacts.push('Constrained across 61 mammals');
  if (prof.cellage_effect === 'Inhibits' && prof.cellage_cancer === 'No') repairProtectiveFacts.push('Inhibits non-cancer senescence');

  let dnaProfile: DnaProfileKey;
  if (highConstraintOrSomatic && progeroid.length === 0) {
    dnaProfile = 'constrained_somatic';
  } else if (hasVariantLocus) {
    dnaProfile = 'variant_locus';
  } else if (repairProtectiveFacts.length > 0 && repairProtectiveFacts.length >= ageElevatedFacts.length) {
    dnaProfile = 'repair_protective';
  } else if (ageElevatedFacts.length > 0) {
    dnaProfile = 'age_elevated';
  } else if (loeuf != null && loeuf < 0.35) {
    dnaProfile = 'constrained_somatic';
  } else {
    dnaProfile = 'grch38_mapped';
  }

  const consensusReset = Boolean(trep && hiv?.mptr_state);
  const dnaEvidenceTags: string[] = [];
  if (dna?.is_dna_repair) dnaEvidenceTags.push('DNA repair');
  if (dna?.is_chromatin) dnaEvidenceTags.push('Chromatin');
  if (dna?.is_telomere_crew || tg) dnaEvidenceTags.push('Telomere');
  if (dna?.is_mito_biogenesis || mtdna) dnaEvidenceTags.push('mtDNA');
  if (progeroid.length > 0) dnaEvidenceTags.push('Progeroid syndrome');
  if (consensusReset) dnaEvidenceTags.push('Consensus cell reset');
  else if (trep) dnaEvidenceTags.push('Sarkar 2020 reset');
  else if (hiv?.mptr_state) dnaEvidenceTags.push('Gill 2022 reset');
  if (ep && (ep.mortality_cpgs > 0 || ep.horvath_cpgs.length > 0 || ep.cage_clock_count > 0)) {
    dnaEvidenceTags.push('DNAm clock / mortality');
  }
  if (promoterCpgCount > 0) dnaEvidenceTags.push(`Promoter aging CpGs (${promoterCpgCount})`);
  if (clinvarAbe + clinvarCbe > 0) dnaEvidenceTags.push(`ClinVar base-editable (${(clinvarAbe + clinvarCbe).toLocaleString('en-US')})`);
  if (somaticTissues.length >= 2) dnaEvidenceTags.push(`Pan-tissue somatic (${somaticTissues.length} tissues)`);
  else if (chipCarriers > 0 || stomachMuts > 0 || somaticTissues.length === 1) dnaEvidenceTags.push('Somatic mutations');
  if (mevo) {
    const lbl = mevo.evolution_class === 'constrained_long_lived'
      ? 'Mammal constrained'
      : mevo.evolution_class === 'accelerated_long_lived'
        ? 'Mammal accelerated'
        : 'Mammal dual longevity';
    dnaEvidenceTags.push(lbl);
  }
  if ((lm?.significant ?? 0) >= 1) dnaEvidenceTags.push(`LongevityMap (${lm!.significant} sig)`);

  const summaryBits: string[] = [];
  if (progeroid.length > 0) summaryBits.push(progeroid[0]);
  if ((lm?.significant ?? 0) >= 1) summaryBits.push(`${lm!.significant} LongevityMap ${lm!.significant === 1 ? 'study' : 'studies'}`);
  if (tg?.causal_prioritized || tg?.rare_lof_sig === 'bonferroni') summaryBits.push('Causal telomere locus (Codd 2021)');
  if (mtdna) summaryBits.push('UKB mtDNA control');
  if (dna?.is_dna_repair) summaryBits.push('DNA repair crew');
  else if (dna?.is_mito_biogenesis) summaryBits.push('mtDNA biogenesis');
  if (consensusReset) summaryBits.push('Consensus cell reset (Sarkar + Gill)');
  if (chipCarriers > 0) summaryBits.push(`Blood CHIP (${chipCarriers.toLocaleString('en-US')} carriers)`);
  if (stomachDonors >= 2) summaryBits.push(`Stomach somatic (${stomachDonors} donors)`);
  if (summaryBits.length === 0) {
    if (repairProtectiveFacts.length > 0) summaryBits.push(repairProtectiveFacts[0]);
    else if (ageElevatedFacts.length > 0) summaryBits.push(ageElevatedFacts[0]);
    else if (isCancer) summaryBits.push('IntOGen cancer driver');
    else if (isEssential) summaryBits.push('DepMap essential gene');
    else if (loeuf != null && loeuf < 0.35) summaryBits.push(`gnomAD LOEUF ${loeuf.toFixed(2)}`);
    else summaryBits.push('GRCh38 coordinates and coding size mapped');
  }
  const evidenceSummary = summaryBits.slice(0, 2).join('; ') + (summaryBits.length > 2 ? ` (+${summaryBits.length - 2} more)` : '');
  const aavFitLbl = AAV_FIT_LABELS[aavFit] ?? aavFit;
  const scOrgans = prof.sc_organs ? [...prof.sc_organs] : [];

  return {
    entrez,
    id: gid,
    symbol: sym,
    chromosome: chrom,
    locus,
    biotype: dna?.biotype || '',
    canonical_transcript: dna?.canonical_transcript || '',
    protein_aa: dna?.protein_aa ?? null,
    cds_bp: cdsBp,
    aav_fit: aavFit,
    aav_fit_label: aavFitLbl,
    dna_profile: dnaProfile,
    profile_label: PROFILE_META[dnaProfile].label,
    profile_tone: PROFILE_META[dnaProfile].tone,
    evidence_summary: evidenceSummary,
    safety_context: safetyContext,
    safety_flag_count: safetyContext.length,
    dna_crews: dna?.dna_crews ? [...dna.dna_crews] : [],
    is_dna_repair: Boolean(dna?.is_dna_repair),
    is_chromatin: Boolean(dna?.is_chromatin),
    is_telomere_crew: Boolean(dna?.is_telomere_crew),
    is_mito_biogenesis: Boolean(dna?.is_mito_biogenesis),
    progeroid_syndromes: progeroid,
    mtdna_effect: mtdna?.mtdna_effect ?? null,
    mtdna_exwas_p: mtdna?.exwas_p ?? null,
    mtdna_gwas_p: mtdna?.gwas_p ?? null,
    somatic_stomach_muts: stomachMuts,
    somatic_stomach_donors: stomachDonors,
    chip_somatic_carriers: chipCarriers,
    somatic_tissues: somaticTissues,
    somatic_pos_tissues: somaticPosTissues,
    somatic_tissue_count: somaticTissues.length,
    exon_count: exonCount,
    clinvar_path_total: clinvarPathTotal,
    clinvar_abe: clinvarAbe,
    clinvar_cbe: clinvarCbe,
    clinvar_prime: clinvarPrime,
    clinvar_structural: clinvarStructural,
    longevity_variant_count: longevityVariantCount,
    aging_cpg_count: agingCpgCount,
    promoter_cpg_count: promoterCpgCount,
    sarkar_cell_types: trep?.cell_types ? [...trep.cell_types] : [],
    sarkar_direction: trep?.reprog_direction ?? null,
    gill_mptr_state: hiv?.mptr_state ?? null,
    consensus_cell_reset: consensusReset,
    mammal_evolution_class: mevo?.evolution_class ?? null,
    mammal_min_p: mevo?.min_p ?? null,
    mortality_cpgs: ep?.mortality_cpgs ?? 0,
    longevitymap_sig: lm?.significant ?? 0,
    smr_direction: cg?.smr_direction ?? null,
    sc_organs: scOrgans,
    sc_organ_count: scOrgans.length,
    dna_evidence_tags: dnaEvidenceTags,
    dna_signal_count: dnaEvidenceTags.length,
    layer_count: prof.layer_count ?? 0,
    genomic_regime: regimeKey,
    genomic_regime_label: REGIME_META[regimeKey].label,
    uncapped_ccre_count: gr?.ccre_uncapped ?? 0,
    ccre_per_10kb: gr?.ccre_density_10kb ?? null,
    rejuvenation_priority: gr?.score ?? 0,
    epigenetic_guide_count: epiGuideCount,
    clean_organ_enhancers: prof.clean_organ_enhancers ? [...prof.clean_organ_enhancers] : [],
    damage_cpg_count: prof.causal_cpg_summary?.damage_count ?? 0,
    adapt_cpg_count: prof.causal_cpg_summary?.adapt_count ?? 0,
    loeuf,
  };
}

export function computeDnaPlan(cross: CrossSourceIndex, query: DnaPlanQuery = {}): DnaPlanResult {
  const normProfile = (query.profile || '').trim().toLowerCase();
  const normRegime = (query.regime || '').trim().toLowerCase();
  const normOrgEnh = (query.organ_enhancer || '').trim().toLowerCase();
  const normAav = (query.aav_fit || '').trim().toLowerCase();
  const normCrew = (query.dna_crew || '').trim().toLowerCase();
  const normSom = (query.somatic_tissue || '').trim().toLowerCase();
  const normEvo = (query.mammal_evo || '').trim().toLowerCase();
  const needle = (query.q || '').trim().toLowerCase();

  const allPlans = Object.entries(cross.gene_profiles).map(([ent, prof]) => planGeneDna(ent, prof));

  const profileCounts: Record<DnaProfileKey, number> = {
    variant_locus: 0,
    repair_protective: 0,
    age_elevated: 0,
    constrained_somatic: 0,
    grch38_mapped: 0,
  };
  const regimeCounts: Record<GenomicRegimeKey, number> = {
    safe_editable: 0,
    locked_clonal: 0,
    essential_hub: 0,
    peripheral: 0,
  };
  const aavCounts: Record<string, number> = {};
  for (const row of allPlans) {
    profileCounts[row.dna_profile] += 1;
    regimeCounts[row.genomic_regime] += 1;
    aavCounts[row.aav_fit] = (aavCounts[row.aav_fit] ?? 0) + 1;
  }

  const filtered = allPlans.filter((row) => {
    if (normProfile && row.dna_profile !== normProfile) return false;
    if (normRegime && row.genomic_regime !== normRegime) return false;
    if (query.epigenetic_guides_only && row.epigenetic_guide_count === 0) return false;
    if (normOrgEnh === 'any' && row.clean_organ_enhancers.length === 0) return false;
    if (normOrgEnh && normOrgEnh !== 'any' && !row.clean_organ_enhancers.includes(normOrgEnh)) return false;
    if (query.damage_cpg_only && row.damage_cpg_count === 0) return false;
    if (normAav && row.aav_fit !== normAav) return false;
    if (normCrew === 'any_repair' && !row.is_dna_repair) return false;
    if (normCrew && normCrew !== 'any_repair' && !row.dna_crews.includes(normCrew)) return false;
    if (query.progeroid_only && row.progeroid_syndromes.length === 0) return false;
    if (query.mtdna_only && !row.mtdna_effect && !row.is_mito_biogenesis) return false;
    if (query.somatic_only && row.somatic_tissue_count === 0 && row.somatic_stomach_muts === 0 && row.chip_somatic_carriers === 0) return false;
    if (normSom === 'any' && row.somatic_tissue_count === 0) return false;
    if (normSom === 'multi_tissue' && row.somatic_tissue_count < 2) return false;
    if (normSom && normSom !== 'any' && normSom !== 'multi_tissue' && !row.somatic_tissues.includes(normSom)) return false;
    if (query.base_editable_only && (row.clinvar_abe + row.clinvar_cbe) === 0) return false;
    if (query.promoter_cpg_only && row.promoter_cpg_count === 0) return false;
    if (query.reprogramming_only && row.sarkar_cell_types.length === 0 && !row.gill_mptr_state) return false;
    if (query.consensus_reset_only && !row.consensus_cell_reset) return false;
    if (normEvo === 'any' && !row.mammal_evolution_class) return false;
    if (normEvo && normEvo !== 'any' && row.mammal_evolution_class !== normEvo) return false;
    if (needle) {
      const hay = [
        row.symbol,
        row.entrez,
        row.locus,
        row.aav_fit_label,
        row.evidence_summary,
        ...row.progeroid_syndromes,
        ...row.dna_evidence_tags,
      ];
      if (!hay.some((v) => String(v).toLowerCase().includes(needle))) return false;
    }
    return true;
  });

  const profileOrder: Record<DnaProfileKey, number> = {
    variant_locus: 0,
    repair_protective: 1,
    age_elevated: 2,
    constrained_somatic: 3,
    grch38_mapped: 4,
  };
  filtered.sort((a, b) => (
    (normRegime === 'safe_editable' ? (b.rejuvenation_priority - a.rejuvenation_priority) : 0)
    || (b.epigenetic_guide_count - a.epigenetic_guide_count)
    || (b.dna_signal_count - a.dna_signal_count)
    || (profileOrder[a.dna_profile] - profileOrder[b.dna_profile])
    || (b.sc_organ_count - a.sc_organ_count)
    || (b.layer_count - a.layer_count)
    || (a.symbol < b.symbol ? -1 : a.symbol > b.symbol ? 1 : 0)
  ));

  const lim = Math.max(1, Math.min(1060, query.limit ?? 50));
  const off = Math.max(0, query.offset ?? 0);

  return {
    summary: {
      total_genes: allPlans.length,
      matched_genes: filtered.length,
      profile_counts: profileCounts,
      regime_counts: regimeCounts,
      epigenetic_guide_genes: allPlans.filter((r) => r.epigenetic_guide_count > 0).length,
      organ_enhancer_genes: allPlans.filter((r) => r.clean_organ_enhancers.length > 0).length,
      damage_cpg_genes: allPlans.filter((r) => r.damage_cpg_count > 0).length,
      aav_counts: aavCounts,
      dna_repair_genes: allPlans.filter((r) => r.is_dna_repair).length,
      chromatin_genes: allPlans.filter((r) => r.is_chromatin).length,
      progeroid_genes: allPlans.filter((r) => r.progeroid_syndromes.length > 0).length,
      mtdna_genes: allPlans.filter((r) => Boolean(r.mtdna_effect) || r.is_mito_biogenesis).length,
      somatic_tissue_genes: allPlans.filter((r) => r.somatic_stomach_muts > 0).length,
      pan_tissue_somatic_genes: allPlans.filter((r) => r.somatic_tissue_count > 0).length,
      multi_tissue_somatic_genes: allPlans.filter((r) => r.somatic_tissue_count >= 2).length,
      somatic_tissues_profiled: Object.keys(SOMATIC_TISSUE_LABELS).length,
      base_editable_clinvar_genes: allPlans.filter((r) => (r.clinvar_abe + r.clinvar_cbe) > 0).length,
      promoter_cpg_genes: allPlans.filter((r) => r.promoter_cpg_count > 0).length,
      consensus_reset_genes: allPlans.filter((r) => r.consensus_cell_reset).length,
      mammal_evolution_genes: allPlans.filter((r) => Boolean(r.mammal_evolution_class)).length,
      mammal_somatic_species: (cross.mammal_somatic_rates ?? []).length,
    },
    mammal_somatic_rates: cross.mammal_somatic_rates ?? [],
    total: filtered.length,
    limit: lim,
    offset: off,
    rows: filtered.slice(off, off + lim),
  };
}

export function geneDnaBlueprintMarkdown(row: GeneDnaPlanRow): string {
  const lines = [
    `# HALO DNA & Genome Profile: ${row.symbol}`,
    '',
    `- **GRCh38 locus:** ${row.locus || 'Not mapped'}`,
    `- **Canonical transcript:** ${row.canonical_transcript || 'Not mapped'} (${row.biotype || 'protein_coding'})`,
    `- **Coding DNA size:** ${row.cds_bp != null ? `${row.cds_bp.toLocaleString('en-US')} bp (${row.protein_aa ?? '?'} aa)` : 'Non-coding RNA'}`,
    `- **Vector capacity:** ${row.aav_fit_label}`,
    `- **Evidence profile:** ${row.profile_label}`,
    `- **Summary:** ${row.evidence_summary}`,
    '',
    '## Evidence Signals',
    ...(row.dna_evidence_tags.length > 0
      ? row.dna_evidence_tags.map((t) => `- ${t}`)
      : ['- GRCh38 coordinates and coding size mapped']),
    '',
    '## Safety Context',
    ...(row.safety_context.length > 0
      ? row.safety_context.map((g) => `- ${g}`)
      : ['- No essential-gene, cancer-driver, CHIP, or progeroid flags recorded']),
    '',
  ];
  if (row.sc_organs.length > 0) {
    lines.push(`## Aging Human Organs (${row.sc_organ_count}/6 single-cell atlases)`);
    lines.push(`- ${row.sc_organs.join(', ')}`);
    lines.push('');
  }
  lines.push(
    '> Research use only. Compiled directly from HALO pinned open-license datasets.',
  );
  return lines.join('\n') + '\n';
}
