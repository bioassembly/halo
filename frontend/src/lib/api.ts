import * as snapshot from "./snapshot";
import { isPages } from "./site";

export const API_BASE: string =
  import.meta.env.PUBLIC_HALO_API_URL || (typeof window !== 'undefined' && !import.meta.env.DEV
    ? window.location.origin : 'http://127.0.0.1:8000');

export interface Evidence {
  source?: string;
  pmid?: string;
  doi?: string;
  species?: string;
  study_type?: string;
  quote?: string;
  url?: string;
  summary?: string;
  reported_effect?: string;
  senescence_type?: string;
  cancer_cell?: string;
  inclusion_basis?: string;
  source_id?: string;
  experimental_method?: string;
  throughput?: string;
  publication_author?: string;
  source_database?: string;
  source_participants?: string[];
}

export interface Entity {
  id: string;
  label: string;
  type: string;
  halo_id?: string;
  name?: string;
  aliases?: string[];
  ids?: Record<string, string>;
}

export interface Relation {
  id: string;
  from: string;
  to: string;
  type: string;
  confidence: number | null;
  evidence: Evidence[];
  curator_status: string;
  extraction_method?: string;
  symmetric?: boolean;
}

export interface EntityDetail {
  entity: Entity;
  relations: Relation[];
  labels: Record<string, string>;
}

export interface GraphSnapshot {
  entities: Entity[];
  relations: Relation[];
}

export type AssayKind = 'biochemical' | 'direct' | 'complex';

export interface MapRelation extends Pick<Relation, 'id' | 'from' | 'to' | 'type' | 'extraction_method'> {
  records: number;
  publications: number;
  assay_kind?: AssayKind;
  methods?: string[];
  effect?: string;
  basis?: string;
}

export interface MapSnapshot {
  entities: Entity[];
  relations: MapRelation[];
}

export interface StudyPair {
  relation_id: string;
  genes: [string, string];
  pmid: string;
  assays: number;
  cellage_genes: string[];
}

export interface CrossSourceProcess {
  id: string;
  name: string;
}

export interface CrossSourceReactionMeta {
  name: string;
  diagram: string;
  glyph: string;
  catalysts?: string[];
  stimulators?: string[];
  inhibitors?: string[];
}

export interface LongevityMapSummary {
  studies: number;
  significant: number;
  non_significant: number;
  populations: string[];
  pmids: string[];
}

export interface ExpressionSignature {
  direction: 'overexpressed' | 'underexpressed';
  overexpressed: number;
  underexpressed: number;
  p_value: number;
}

export interface ClinicalDrug {
  name: string;
  stage: string;
  id: string;
}

export interface ClinicalProfile {
  ensembl_id: string;
  is_essential: boolean | null;
  sm_tractable: boolean;
  ab_tractable: boolean;
  protac_tractable: boolean;
  sm_buckets: string[];
  max_clinical_stage: string | null;
  clinical_drug_count: number;
  top_drugs: ClinicalDrug[];
  safety_liability_count: number;
  safety_events: string[];
  clinvar_count: number;
  clinvar_diseases: string[];
  gnomad_loeuf?: number | null;
  hq_probes?: string[];
  is_secreted?: boolean;
  is_membrane?: boolean;
  is_cancer_driver?: boolean;
  tissue_specificity?: number | null;
  mouse_ortholog_pct?: number | null;
  subcellular_locations?: string[];
  indication_scope?: 'non_oncology_approved' | 'non_oncology_clinical' | 'oncology_only' | 'unspecified' | string;
  non_oncology_max_stage?: string | null;
  non_oncology_drug_count?: number;
  oncology_only_drug_count?: number;
  non_oncology_areas?: string[];
  top_non_oncology_drugs?: string[];
}

export interface SenMayoAnnotation {
  classification: string;
  state: 'Secreted' | 'Transmembrane' | 'Intracellular' | string;
}

export interface SenMayoPanelEntry {
  symbol: string;
  halo_symbol: string | null;
  entrez: string | null;
  classification: string;
  state: string;
}

export interface AgeDiseaseHit {
  id: string;
  name: string;
  g: number | null;
  c: number | null;
}

export interface AgeDiseaseMeta {
  id: string;
  name: string;
  category: string;
  gene_count: number;
  genetic_count: number;
  clinical_count: number;
}

export interface MouseKnockoutProfile {
  phenotype_count: number;
  model_count: number;
  has_mortality_aging: boolean;
  developmental_lethal: boolean;
  lifespan_extended: boolean;
  premature_aging_or_short_life: boolean;
  organ_systems: string[];
  aging_lifespan_phenotypes: string[];
  lethality_phenotypes: string[];
  top_phenotypes: string[];
}

export interface TissueExpressionProfile {
  breadth: 'organ_specific' | 'selective' | 'ubiquitous' | 'low_baseline' | string;
  expressed_organs: number;
  top_organ: string | null;
  top_organ_tpm: number;
  enriched_organs: string[];
  organs: Record<string, number>;
}

export interface PlasmaBiomarkerProfile {
  direction: 'increases' | 'decreases' | 'invariant' | 'protage_only' | string;
  age_beta: number | null;
  age_qval: number | null;
  organ_clock: string | null;
  organ_clock_coef: number | null;
  protage: boolean;
  protage20: boolean;
  sources: string[];
}

export interface ClinicalTrialSample {
  nct: string;
  status: string;
  phase: string;
  scope: 'AGING' | 'AGE_DISEASE' | string;
  drug: string;
  title: string;
}

export interface ClinicalTrialStopNote {
  nct: string;
  category: 'safety_toxicity' | 'lack_of_efficacy' | 'enrollment_accrual' | 'funding_business' | 'other' | string;
  drug: string;
  reason: string;
}

export interface ClinicalTrialsProfile {
  matched_drugs: string[];
  total_trials: number;
  aging_specific_trials: number;
  active_trials: number;
  completed_trials: number;
  stopped_trials: number;
  safety_stopped: number;
  efficacy_stopped: number;
  enrollment_or_funding_stopped: number;
  max_phase: string | null;
  sample_ncts: ClinicalTrialSample[];
  why_stopped_samples: ClinicalTrialStopNote[];
}

export interface CausalAgingGeneticsProfile {
  tier: 'causal_mr' | 'gwas_coloc' | 'exploratory_exwas' | string;
  study_count: number;
  smr_mode: string | null;
  smr_z: number | null;
  smr_p: number | null;
  smr_fdr: number | null;
  heidi_p: number | null;
  smr_direction: 'protective_higher_expr' | 'damaging_higher_expr' | string | null;
  smr_tissues: string[];
  age_expr_dir: 'up_with_age' | 'down_with_age' | string | null;
  age_shift_role: 'damaging_shift' | 'adaptive_shift' | string | null;
  epigenetic_clocks: string[];
  epigenetic_best_p: number | null;
  epigenetic_mqtl_pph4: number | null;
  proteomic_g2g_rank: number | null;
  proteomic_g2g_score: number | null;
  proteomic_g2g_signal: string | null;
  proteomic_g2g_qtl: string[];
  exwas_beta: number | null;
  exwas_p: number | null;
  exwas_mask: string | null;
}

export interface DrugMoaEntry {
  name: string;
  action: string;
  stage: string;
}

export interface DrugMoaProfile {
  direction: 'inhibitor_only' | 'agonist_only' | 'bidirectional' | 'modulator_other' | string;
  inhibitor_count: number;
  agonist_count: number;
  other_count: number;
  action_types: string[];
  top_inhibitors: DrugMoaEntry[];
  top_agonists: DrugMoaEntry[];
  smr_alignment?: 'concordant' | 'discordant' | 'bidirectional_choice' | null;
  plasma_alignment?: 'counter_aging' | 'pro_aging_caution' | 'bidirectional_choice' | null;
  senescence_alignment?: 'anti_senescence_aligned' | 'pro_senescence_caution' | 'bidirectional_choice' | null;
}

export interface SingleCellProfile {
  tau: number;
  breadth: 'cell_type_specific' | 'lineage_enriched' | 'broad' | 'not_detected' | string;
  detected_cell_types: number;
  total_cell_types: number;
  dominant_lineage: string;
  top_cell_type: string | null;
  top_ncpm: number;
  top_cells: { cell: string; ncpm: number }[];
  cells: Record<string, number>;
}

export interface StructuralDruggabilityProfile {
  uniprot_id: string;
  protein_length: number;
  protein_class: string;
  pdb_count: number;
  alphafold_id: string | null;
  alphafold_version: number | null;
  mean_plddt: number | null;
  very_high_pct: number | null;
  confident_pct: number | null;
  low_pct: number | null;
  disordered_pct: number | null;
  structural_class: 'well_ordered' | 'mixed_domain' | 'highly_disordered' | 'no_model';
}

export interface GenDrProfile {
  species_count: number;
  record_count: number;
  species: string[];
  model_genes: string[];
}

export interface AgingTranscriptomicsProfile {
  blood_direction: 'replicated_up' | 'replicated_down' | null;
  blood_meta_z: number | null;
  blood_meta_p: number | null;
  brain_direction: 'up' | 'down' | 'mixed' | null;
  brain_regions: string[];
  immune_subsets: string[];
  gtex_age_tissue_count: number;
  gtex_max_age_r2: number | null;
  gtex_top_tissues: { tissue: string; age_r2: number }[];
  age_heteroscedasticity: boolean;
  het_tissues: string[];
  plasma_mrna_concordance: 'concordant_up' | 'concordant_down' | 'discordant' | null;
}

export interface EpigeneticMethylationProfile {
  tier: 'mortality_ewas' | 'clock_cpg' | 'linear_age_ewas' | 'nonlinear_age_ewas';
  linear_age_cpgs: number;
  linear_direction: 'hypermethylated' | 'hypomethylated' | 'mixed' | null;
  top_linear_cpg: string | null;
  nonlinear_age_cpgs: number;
  top_nonlinear_cpg: string | null;
  mortality_cpgs: number;
  top_mortality_cpg: string | null;
  mortality_max_abs_loghr: number | null;
  horvath_cpgs: { cpg: string; coef: number }[];
  cage_clock_count: number;
  cage_clock_cpgs: string[];
}

export interface UkbPqtlProfile {
  ukb_protein_id: string;
  age_beta: number | null;
  age_log10p: number | null;
  age_direction: 'increases' | 'decreases' | null;
  sex_male_beta: number | null;
  sex_log10p: number | null;
  bmi_beta: number | null;
  age_sex_beta: number | null;
  age_sex_log10p: number | null;
  sex_dimorphic: boolean;
  cis_pqtl_rsid: string | null;
  cis_pqtl_beta: number | null;
  cis_pqtl_log10p: number | null;
  has_cis_pqtl: boolean;
  cis_h2: number | null;
  total_h2: number | null;
  gtex_coloc_count: number;
  gtex_coloc_max_pph4: number | null;
  gtex_coloc_tissues: string[];
  gtex_coloc_concordant: string | null;
}

export interface PerturbSeqProfile {
  cell_lines: string[];
  primary_cell_line: string;
  has_rpe1_non_cancer: boolean;
  cells_filtered: number;
  on_target_fold_expr: number | null;
  energy_test_p: number | null;
  de_gene_count: number;
  strong_transcriptome_hit: boolean;
  aging_genes_shifted: number;
  senmayo_down: number;
  senmayo_up: number;
  senmayo_net_suppression: number;
  cellage_induces_down: number;
  cellage_induces_up: number;
  cellage_inhibits_down: number;
  cellage_inhibits_up: number;
  signor_tested: number;
  signor_concordant: number;
  signor_discordant: number;
  top_down_aging: { symbol: string; z: number }[];
  top_up_aging: { symbol: string; z: number }[];
}

export interface TissueAgingProfile {
  up_organs: string[];
  down_organs: string[];
  mixed_organs: string[];
  organ_count: number;
  discordant: boolean;
}

export interface OrganAgingSignature {
  up: string[];
  down: string[];
  mixed: string[];
  late_up: string[];
  late_down: string[];
}

export interface ExerciseConcordance {
  tr_concordant: number;
  tr_discordant: number;
  tr_net: number;
  in_reverses: number;
  in_mimics: number;
  in_net: number;
  flag: 'exercise_mimetic' | 'disuse_mimetic' | 'opposes_training' | 'neutral';
}

export interface SenePyProfile {
  cell_type_count: number;
  tissue_count: number;
  tissues: string[];
  cell_types: string[];
  hippocampus_senescent: boolean;
  universal_human: boolean;
  universal_qval: number | null;
}

export interface ScImmuneClockProfile {
  lineage_count: number;
  lineages: string[];
  direction: 'accelerates_immune_age' | 'youthful_immune' | 'lineage_divergent' | string;
  dominant_lineage: string;
  dominant_coef: number;
  weights: Record<string, number>;
}

export interface AgingWaveProfile {
  omics_layers: string[];
  primary_cluster: number | null;
  primary_membership: number | null;
  all_clusters: string[];
  trajectory_pattern: 'rapid_rise_60' | 'rapid_drop_60' | 'rise_to_50_decline_56' | 'nonlinear_other' | 'crest_only' | string;
  crest_44: boolean;
  crest_60: boolean;
  wave_class: 'both_44_and_60' | 'crest_44_only' | 'crest_60_only' | 'clustered_only' | string;
}

export interface CentenarianProteomeProfile {
  olink_assay: string;
  uniprot_id: string;
  panel: string;
  gh_log2fc: number;
  gh_padj: number;
  gh_sig: boolean;
  ch_log2fc: number;
  ch_padj: number;
  ch_sig: boolean;
  cg_log2fc: number;
  cg_padj: number;
  cg_sig: boolean;
  replicated_3sites: boolean;
  centenarian_class: 'youth_preserved' | 'shared_geriatric_aging' | 'centenarian_extreme' | 'centenarian_only' | 'age_invariant' | string;
}

export interface ChipProfile {
  somatic_carriers: number;
  median_vaf: number | null;
  magma_trait: string | null;
  magma_p: number | null;
  magma_gw_sig: boolean;
  smr_trait: string | null;
  smr_p: number | null;
  st31_prioritized: boolean;
  chip_role: 'somatic_and_germline' | 'somatic_driver' | 'germline_prioritized' | 'germline_suggestive' | string;
}

export interface DrugSenolyticProfile {
  source_name: string;
  senolytic_class: 'peer_reviewed_senolytic' | 'patent_claim_senolytic' | 'screened_negative' | string;
  is_senolytic: boolean;
  evidence_source: string;
  library: string;
}

export interface MultiAncestryClockProfile {
  organ_enrichment: string;
  in_organ_clock: boolean;
  in_organismal_clock: boolean;
  clock_organs: string[];
  pc1_organ: string | null;
  pc1_ukb: number | null;
  pc1_ckb: number | null;
  pc1_nhs: number | null;
  cohorts_measured: string[];
}

export interface TelomereGeneticsProfile {
  locus_ids: string[];
  sentinel_rsids: string[];
  gwas_sentinel: boolean;
  causal_prioritized: boolean;
  evidence_tiers: string[];
  vep_impact: string[];
  eqtl_strong_tissues: number;
  best_gwas_beta: number | null;
  best_gwas_p: number | null;
  rare_lof_beta: number | null;
  rare_lof_p: number | null;
  rare_lof_sig: 'bonferroni' | 'nominal' | 'tested_ns' | 'not_tested' | string;
  rare_lof_carriers: number;
  lof_direction: 'lengthens' | 'shortens' | null;
  pleiotropy_flag: 'cancer_lengthening_risk' | 'attrition_cad_fibrosis_risk' | 'telomere_regulator' | string;
}

export interface MuscleSingleCellProfile {
  n_sc_celltypes: number;
  n_sn_celltypes: number;
  n_total_hits: number;
  n_up: number;
  n_down: number;
  consensus_direction: 'up' | 'down' | 'mixed' | string;
  compartments: Record<string, string>;
  musc_direction: 'up' | 'down' | 'mixed' | null;
  myofiber_direction: 'up' | 'down' | 'mixed' | null;
  nmj_changed: boolean;
  top_celltypes: string[];
  max_abs_log2fc: number;
  max_ltsr: number;
}

export interface SaspSecretomeProfile {
  uniprot_id: string;
  n_sig_conditions: number;
  n_up_conditions: number;
  n_down_conditions: number;
  ir_fib_log2fc: number | null;
  ras_fib_log2fc: number | null;
  atv_fib_log2fc: number | null;
  ir_epi_log2fc: number | null;
  ir_exo_log2fc: number | null;
  ras_exo_log2fc: number | null;
  max_up_log2fc: number | null;
  min_qvalue: number | null;
  core_sasp_3inducers: boolean;
  exosome_cargo: boolean;
  exosome_up: boolean;
  sasp_class: 'core_soluble_sasp' | 'exosome_sasp' | 'inducer_specific_sasp' | 'senescence_depleted' | string;
  conditions_up: string[];
}

export interface BrainSeaAdProfile {
  sst_enrichment: number | null;
  pvalb_enrichment: number | null;
  max_abs_enrichment: number;
  neuron_vulnerability: 'dual_enriched' | 'dual_depleted' | 'sst_or_pvalb_enriched' | 'sst_or_pvalb_depleted' | 'discordant_interneuron' | 'pathology_module_only' | string;
  pathology_modules: string[];
  is_microglia_plaque: boolean;
  is_interferon_brain: boolean;
  is_ad_gwas: boolean;
}

export interface HeartSingleCellAging {
  in_primary_snrna: boolean;
  in_meta_snrna: boolean;
  in_snatac_motif: boolean;
  n_celltypes_rna: number;
  n_celltypes_atac: number;
  consensus_direction: 'up' | 'down' | 'mixed' | 'atac_only' | string;
  cardiomyocyte_dir: string | null;
  fibroblast_dir: string | null;
  vascular_dir: string | null;
  immune_dir: string | null;
  compartments: Record<string, string>;
  top_celltypes: string[];
  max_abs_coef_rna: number | null;
  min_qval: number | null;
}

export interface AdiposeSingleCellAging {
  n_celltypes: number;
  n_up: number;
  n_down: number;
  consensus_direction: 'up' | 'down' | 'mixed' | string;
  preadipocyte_dir: string | null;
  adipocyte_dir: string | null;
  stem_dir: string | null;
  vascular_dir: string | null;
  macrophage_dir: string | null;
  celltypes_detail: Record<string, string>;
  max_abs_log2fc: number;
  min_padj: number | null;
  whr_correlated: boolean;
}

export interface SkinSingleCellAging {
  n_subpops: number;
  n_up: number;
  n_down: number;
  consensus_direction: 'up' | 'down' | 'mixed' | string;
  reticular_dir: string | null;
  proinf_dir: string | null;
  papillary_dir: string | null;
  mesenchymal_dir: string | null;
  subpops_detail: Record<string, string>;
  max_abs_logfc: number;
  min_padj: number | null;
  bonferroni_sig: boolean;
}

export interface GeneDnaArchitecture {
  ensembl_id: string | null;
  chromosome: string | null;
  start_bp: number | null;
  end_bp: number | null;
  strand: string | null;
  genomic_kb: number | null;
  biotype: string;
  canonical_transcript: string | null;
  protein_aa: number | null;
  cds_bp: number | null;
  aav_fit: 'single_aav' | 'tight_single_aav' | 'dual_aav_or_mrna' | 'crispr_only' | 'ncrna_compact' | 'unknown' | string;
  dna_crews: string[];
  is_dna_repair: boolean;
  is_chromatin: boolean;
  is_telomere_crew: boolean;
  is_mito_biogenesis: boolean;
  progeroid_syndromes: string[];
}

export interface MtDnaGeneticsProfile {
  in_chong_gwas: boolean;
  in_chong_exwas: boolean;
  in_gupta_heteroplasmy: boolean;
  exwas_carriers: number | null;
  exwas_beta: number | null;
  exwas_p: number | null;
  gwas_p: number | null;
  mtdna_effect: 'lof_increases_mtdna_cn' | 'lof_decreases_mtdna_cn' | 'gwas_or_heteroplasmy_locus' | string;
  gupta_traits: string[];
}

export interface SomaticTissueMutationProfile {
  organ: string;
  in_targeted_panel: boolean;
  somatic_mut_count: number;
  donor_count: number;
  mutation_types: Record<string, number>;
}

export interface PanTissueSomaticEntry {
  tissue: 'blood' | 'oral_epithelium' | 'esophagus' | 'stomach' | 'bladder' | 'male_germline' | string;
  tissue_label: string;
  study: string;
  doi: string;
  mut_count: number;
  donor_or_carrier_count: number | null;
  dnds_omega: number | null;
  q_value: number | null;
  positively_selected: boolean;
  notes: string;
}

export interface DnaLocusSummary {
  transcript_id: string;
  tss_bp: number;
  exon_count: number;
  clinvar_path_total: number;
  clinvar_abe: number;
  clinvar_cbe: number;
  clinvar_prime: number;
  clinvar_structural: number;
  longevity_variants: number;
  aging_cpgs: number;
  promoter_cpgs: number;
}

export interface DnaGuideDesign {
  goal: 'revert_pathogenic' | 'install_allele' | string;
  mode: 'ABE_NGG' | 'ABE_NG' | 'CBE_NGG' | 'CBE_NG' | 'PE_NGG' | 'no_canonical_pam' | string;
  cas: string;
  strand: '+' | '-' | '';
  spacer: string;
  pam: string;
  win_pos: number | null;
  bystanders: number | null;
  bystander_pos: number[];
  pe_nick: number | null;
  gc: number | null;
  poly_t: boolean;
  n_guides: number;
  ctx: string;
}

export interface DnaRegulatoryCcre {
  acc: string;
  cls: 'PLS' | 'pELS' | 'dELS' | 'CTCF-only' | 'DNase-H3K4me3' | string;
  ctcf: boolean;
  start: number;
  end: number;
  rel_tss: number;
  ov: string[];
}

export interface DnaLocusSite {
  type: 'clinvar_pathogenic' | 'longevity_variant' | 'aging_cpg';
  id: string;
  rsid: string;
  pos: number;
  end: number;
  ref: string;
  alt: string;
  label: string;
  edit_class:
    | 'abe_compatible'
    | 'cbe_compatible'
    | 'prime_edit_short'
    | 'structural_large'
    | 'human_longevity_allele'
    | 'epigenetic_cpg_hyper'
    | 'epigenetic_cpg_hypo';
  region: 'promoter_2kb' | 'cds_exon' | 'exon_or_utr' | 'intron' | 'distal';
  tier: string;
  detail: string;
  source: string;
  ref_link: string;
  guide?: DnaGuideDesign;
}

export interface EpigeneticGuideDesign {
  target_id: string;
  target_kind: 'aging_cpg' | 'encode_ccre' | string;
  element_class: string;
  center_bp: number;
  modality: string;
  goal: string;
  pam_class: 'SpCas9_NGG' | 'SpCas9_NG' | string;
  strand: '+' | '-' | string;
  spacer: string;
  pam: string;
  cut_pos_bp: number;
  dist_bp: number;
  gc: number;
  poly_t: boolean;
  score: number;
  n_guides: number;
  oligo_fwd: string;
  oligo_rev: string;
  annotation: string;
}

export interface GenomicRegimeProfile {
  regime: 'locked_clonal' | 'essential_hub' | 'safe_editable' | 'peripheral' | string;
  loeuf: number | null;
  ccre_uncapped: number;
  ccre_pls: number;
  ccre_pels: number;
  ccre_dels: number;
  ccre_ctcf: number;
  ccre_density_10kb: number;
  in_closed_loop: boolean;
  somatic_tissues: number;
  is_cancer_driver: boolean;
  is_essential: boolean;
  reprog_any: boolean;
  reprog_consensus: boolean;
  crispri_sasp: 'suppressor' | 'neutral' | 'inducer' | 'untested' | string;
  single_aav: boolean;
  score: number;
}

export interface DnaTfMotifHit {
  target_id: string;
  matrix_id: string;
  tf: string;
  halo_sym: string;
  role: string;
  strand: '+' | '-' | string;
  rel_bp: number;
  score: number;
  seq: string;
  ov_cpg: boolean;
  ov_guide: boolean;
}

export interface OrganEnhancerGuideDesign {
  organ: string;
  pam_class: 'SpCas9_NGG' | 'SpCas9_NG' | string;
  strand: '+' | '-' | string;
  spacer: string;
  pam: string;
  cut_bp: number;
  dist_bp: number;
  gc: number;
  poly_t: boolean;
  seed_clean: boolean;
  score: number;
  n_guides: number;
  oligo_fwd: string;
  oligo_rev: string;
  tfs: string[];
}

export interface Dna3dEnhancerLink {
  id: string;
  start: number;
  end: number;
  cls: string;
  dist_tss: number;
  organs: string[];
  score: number;
  abc: number;
  contact: number;
  byst_n: number;
  byst: string[];
  byst_ess: string[];
  ccre: string[];
  spec: 'organ_specific_clean' | 'organ_specific_shared_enhancer' | 'multi_organ_clean' | 'broad_or_pleiotropic' | string;
  guide?: OrganEnhancerGuideDesign;
}

export interface DnaCausalCpgClockSite {
  probe: string;
  pos: number;
  cls: string;
  dam: number | null;
  adapt: number | null;
  caus: number | null;
  dir: string;
  spacer: string;
  pam: string;
  oligo_fwd: string;
  oligo_rev: string;
}

export interface CausalCpgSummary {
  damage_count: number;
  adapt_count: number;
  causage_count: number;
  probes: string[];
}

export interface DnaCrispriEnhancerHit {
  start: number;
  end: number;
  cell: string;
  ds: string;
  ref: string;
  eff: number | null;
  padj: string;
  sig: boolean;
  reg: boolean;
  dist: number;
  re2g: string[];
  ccre: string;
}

export interface HumanAgingSplicingEvent {
  ev: string;
  type: string;
  label: string;
  start: number;
  end: number;
  n_ds: number;
  n_in: number;
  n_out: number;
  n_as: number;
  dir: string;
}

export interface CrispriEnhancerSummary {
  tested: number;
  positive: number;
  re2g_validated: number;
  best_effect_pct: number | null;
  cells: string[];
}

export interface AgingSplicingSummary {
  events: number;
  max_tissues: number;
  multi_tissue: number;
  types: string[];
  direction: string;
}

export interface GeneDnaLocus {
  transcript_id: string;
  chromosome: string;
  strand: string;
  tx_start: number;
  tx_end: number;
  tss_bp: number;
  cds_start: number | null;
  cds_end: number | null;
  exon_count: number;
  exons: [number, number][];
  clinvar_path_total: number;
  clinvar_abe: number;
  clinvar_cbe: number;
  clinvar_prime: number;
  clinvar_structural: number;
  sites: DnaLocusSite[];
  ccres?: DnaRegulatoryCcre[];
  epigenetic_guides?: EpigeneticGuideDesign[];
  tf_motifs?: DnaTfMotifHit[];
  enhancer_links_3d?: Dna3dEnhancerLink[];
  causal_cpgs?: DnaCausalCpgClockSite[];
  crispri_enhancers?: DnaCrispriEnhancerHit[];
  aging_splicing?: HumanAgingSplicingEvent[];
}

export interface MammalSomaticRateRow {
  species: string;
  sbs_per_genome_per_year: number;
  adult_mass_g: number | null;
  max_longevity_yr: number | null;
  lifespan_80_yr: number | null;
  end_of_lifespan_burden: number | null;
}

export interface TransientReprogrammingProfile {
  cell_types: string[];
  fibroblast_ratio: number | null;
  fibroblast_p: number | null;
  fibroblast_rejuv_overlap: boolean;
  endothelial_ratio: number | null;
  endothelial_p: number | null;
  endothelial_rejuv_overlap: boolean;
  reprog_direction: 'up' | 'down' | 'mixed' | string;
}

export interface MammalLongevityEvolutionProfile {
  rho_3l: number | null;
  p_3l: number | null;
  padj_3l: number | null;
  dir_3l: 'constrained' | 'accelerated' | null;
  rho_ell: number | null;
  p_ell: number | null;
  padj_ell: number | null;
  dir_ell: 'constrained' | 'accelerated' | null;
  evolution_class: 'constrained_long_lived' | 'accelerated_long_lived' | 'dual_longevity_signal' | string;
  min_p: number | null;
}

export interface DrugBbbProfile {
  compound_key?: string;
  b3db_name?: string;
  pubchem_cid?: string | null;
  bbb_class: 'BBB+' | 'BBB-';
  logbb: number | null;
  group: string | null;
}

export interface HumanInterventionsProfile {
  metamex: {
    modalities: Record<string, { logfc: number; fdr: number }>;
    gtex_muscle_aging: 'up' | 'down' | null;
    aging_relation: string | null;
  } | null;
  mptr_state: 'temp_down' | 'temp_up' | 'persistent' | null;
}

export interface LincsDrugProfile {
  compound_key: string;
  alt_keys: string[];
  halo_compound: string;
  lincs_name: string;
  catalog_sources: string[];
  max_stage: string | null;
  up_genes: string[];
  down_genes: string[];
  senmayo_down: number;
  senmayo_up: number;
  senmayo_net: number;
  organ_scores: Record<string, number>;
  reverses_organs: string[];
  aggravates_organs: string[];
  exercise_concordance?: ExerciseConcordance | null;
}

export interface DrugPharmacovigilanceProfile {
  compound_key: string;
  chembl_id: string;
  drug_type: string | null;
  max_stage: string | null;
  withdrawn: boolean;
  black_box_warning: boolean;
  warning_count: number;
  toxicity_classes: string[];
  warning_summary: string | null;
  faers_total_signals: number;
  top_faers_events: { name: string; llr: number }[];
  pgx_variant_count: number;
  pgx_genes: string[];
}

export interface CompactDrugPv {
  chembl_id: string;
  withdrawn: boolean;
  black_box_warning: boolean;
  toxicity_classes: string[];
  faers_total_signals: number;
  top_faers_events: { name: string; llr: number }[];
  pgx_variant_count: number;
  pgx_genes?: string[];
}

export interface GeneProfile {
  id: string;
  symbol: string;
  genage_basis: string | null;
  cellage_effect: 'Induces' | 'Inhibits' | 'Unclear' | 'Mixed' | null;
  cellage_cancer: 'Yes' | 'No' | 'Mixed' | null;
  cellage_types: string[];
  processes: string[];
  reaction_count: number;
  biogrid_partners: number;
  longevitymap?: LongevityMapSummary | null;
  expression_signature?: ExpressionSignature | null;
  senmayo?: SenMayoAnnotation | null;
  age_diseases?: AgeDiseaseHit[];
  age_disease_count?: number;
  causal_out?: number;
  causal_in?: number;
  switchpoint_count?: number;
  chemical_count?: number;
  has_drugage?: boolean;
  clinical?: ClinicalProfile | null;
  mouse_ko?: MouseKnockoutProfile | null;
  tissue_expression?: TissueExpressionProfile | null;
  plasma_biomarker?: PlasmaBiomarkerProfile | null;
  clinical_trials?: ClinicalTrialsProfile | null;
  causal_genetics?: CausalAgingGeneticsProfile | null;
  drug_moa?: DrugMoaProfile | null;
  single_cell?: SingleCellProfile | null;
  structure?: StructuralDruggabilityProfile | null;
  gendr?: GenDrProfile | null;
  aging_transcriptomics?: AgingTranscriptomicsProfile | null;
  epigenetic_methylation?: EpigeneticMethylationProfile | null;
  ukb_pqtl?: UkbPqtlProfile | null;
  perturbseq?: PerturbSeqProfile | null;
  tissue_aging?: TissueAgingProfile | null;
  human_interventions?: HumanInterventionsProfile | null;
  senepy?: SenePyProfile | null;
  sc_immune_clock?: ScImmuneClockProfile | null;
  aging_wave?: AgingWaveProfile | null;
  centenarian_proteome?: CentenarianProteomeProfile | null;
  chip?: ChipProfile | null;
  multi_ancestry_clock?: MultiAncestryClockProfile | null;
  telomere_genetics?: TelomereGeneticsProfile | null;
  muscle_sc?: MuscleSingleCellProfile | null;
  sasp_secretome?: SaspSecretomeProfile | null;
  brain_seaad?: BrainSeaAdProfile | null;
  heart_sc?: HeartSingleCellAging | null;
  adipose_sc?: AdiposeSingleCellAging | null;
  skin_sc?: SkinSingleCellAging | null;
  sc_organs?: string[];
  sc_organ_count?: number;
  dna_arch?: GeneDnaArchitecture | null;
  dna_locus_summary?: DnaLocusSummary | null;
  mtdna_genetics?: MtDnaGeneticsProfile | null;
  somatic_tissue?: SomaticTissueMutationProfile | null;
  pan_tissue_somatic?: PanTissueSomaticEntry[] | null;
  transient_reprogramming?: TransientReprogrammingProfile | null;
  mammal_evolution?: MammalLongevityEvolutionProfile | null;
  genomic_regime?: GenomicRegimeProfile | null;
  epigenetic_guide_count?: number;
  tf_motif_count?: number;
  top_tf_motifs?: string[];
  enhancer_3d_count?: number;
  clean_organ_enhancers?: string[];
  causal_cpg_summary?: CausalCpgSummary | null;
  crispri_enhancer_summary?: CrispriEnhancerSummary | null;
  aging_splicing_summary?: AgingSplicingSummary | null;
  layer_count?: number;
}

export interface ReactionPair {
  relation_id: string;
  genes: [string, string];
  entrez: [string, string];
  category: 'opposing' | 'concordant' | 'genage_gap' | 'genage_pair' | 'unclear';
  effects: [string | null, string | null];
  cancer_cells: [string | null, string | null];
  context_match: 'both_non_cancer' | 'both_cancer' | 'mixed' | 'incomplete';
  assays: number;
  papers: number;
  low_throughput_assays: number;
  methods: string[];
  reaction_count: number;
  shared_reactions: string[];
  shared_pmids: string[];
}

export interface GapCandidate {
  id: string;
  symbol: string;
  entrez: string;
  inclusion_basis: string;
  co_reaction_count: number;
  co_reaction_partners: { symbol: string; effect: string; papers: number; reactions: number }[];
  total_cellage_partners: number;
  inducing_partners: number;
  inhibiting_partners: number;
  processes: string[];
}

export interface SwitchpointReaction {
  id: string;
  name: string;
  diagram: string;
  glyph: string;
  induces: string[];
  inhibits: string[];
  unclear: string[];
  genage_only: string[];
  biogrid_opposing_pairs: number;
}

export interface ProcessBridge {
  relation_id: string;
  genes: [string, string];
  processes: [string[], string[]];
  effects: [string | null, string | null];
  assays: number;
  papers: number;
}

export type CausalPolarity = 'activates' | 'inhibits' | 'mixed' | 'unknown';

export interface CausalInteraction {
  from: string;
  to: string;
  from_id: string;
  to_id: string;
  from_entrez: string;
  to_entrez: string;
  polarity: CausalPolarity;
  effects: string[];
  mechanisms: string[];
  residues: string[];
  direct: boolean;
  records: number;
  pmids: string[];
  signor_ids: string[];
  in_biogrid: boolean;
  biogrid_relation_id: string | null;
  senescence_effects: [string | null, string | null];
}

export interface DrugAgeSummary {
  name: string;
  assays: number;
  significant_increases: number;
  max_avg_change_percent: number | null;
  species: string[];
  itp: boolean;
  itp_cohorts?: number;
  itp_sig_increases?: number;
  itp_sig_decreases?: number;
  itp_male_best_pct?: number | null;
  itp_female_best_pct?: number | null;
  itp_verdict?: 'positive' | 'sex_dimorphic' | 'decreased' | 'non_significant' | null;
}

export interface ChemicalModulator {
  compound: string;
  db: string;
  compound_id: string;
  gene: string;
  gene_id: string;
  entrez: string;
  polarity: CausalPolarity;
  effects: string[];
  mechanisms: string[];
  direct: boolean;
  records: number;
  pmids: string[];
  drugage: DrugAgeSummary | null;
}

export interface ClinicalDrugTarget {
  gene_id: string;
  symbol: string;
  entrez: string;
  polarity: CausalPolarity;
  action_type: string;
  stage: string;
}

export interface ClinicalDrugEntry {
  compound: string;
  chembl_id: string;
  max_stage: string;
  indication_scope: 'non_oncology_approved' | 'non_oncology_clinical' | 'oncology_only' | 'unspecified' | string;
  non_oncology: boolean;
  drugage: DrugAgeSummary | null;
  targets: ClinicalDrugTarget[];
}

export interface NiaItpOutcome {
  compound: string;
  verdict: 'positive' | 'sex_dimorphic' | 'non_significant' | 'decreased';
  cohorts: number;
  sig_increases: number;
  sig_decreases: number;
  male_best_pct: number | null;
  female_best_pct: number | null;
  max_pct: number | null;
  pmids: string[];
}

export interface CrossSourceIndex {
  sources: {
    genage: { build: number };
    cellage: { build: number };
    cellage_signatures?: { build: number; license: string };
    longevitymap?: { build: number; license: string };
    biogrid: { release: string };
    reactome: { release: number; diagrams: number };
    signor?: { release: string; license: string };
    drugage?: { build: number; license: string };
    clinvar?: { build: string; license: string };
    opentargets?: { release: string; license: string };
    senmayo?: { release: string; license: string; total_genes: number; atlas_matched: number };
    age_disease_proxies?: { release: string; license: string; diseases: number; genes: number; rows: number };
    tissue_aging_degs?: { release: string; license: string; rows: number; genes: number; organs: number; discordant_genes: number };
    lincs_l1000_drugs?: { release: string; license: string; compounds: number; clinical_drugs: number; signor_modulators: number; drugage_compounds: number; cross_organ_tradeoffs: number };
    drug_pharmacovigilance?: { release: string; license: string; compounds: number; withdrawn: number; black_box_warning: number; with_faers: number; with_pgx: number };
    metamex_exercise?: { release: string; license: string; genes: number; significant_genes: number; tr_sig: number; ta_sig: number; in_sig: number; exercise_mimetic_drugs: number; disuse_mimetic_drugs: number };
    mptr_reprogramming?: { release: string; license: string; genes: number; temp_down: number; temp_up: number; persistent: number };
    senepy_single_cell?: { release: string; license: string; genes: number; universal_human: number; hippocampus_senescent: number; multi_tissue: number };
    drug_bbb_permeability?: { release: string; license: string; compounds: number; bbb_plus: number; bbb_minus: number; with_logbb: number };
    sc_immune_clocks?: { release: string; license: string; genes: number; multi_lineage: number; accelerates: number; youthful: number; divergent: number };
    nonlinear_aging_waves?: { release: string; license: string; genes: number; crest_44: number; crest_60: number; both_crests: number; rapid_rise_60: number; rapid_drop_60: number };
    centenarian_proteome?: { release: string; license: string; genes: number; youth_preserved: number; shared_geriatric_aging: number; centenarian_extreme: number; replicated_3sites: number };
    chip_clonal_hematopoiesis?: { release: string; license: string; genes: number; somatic_drivers: number; germline_gw_sig: number };
    drug_senolytic_ground_truth?: { release: string; license: string; compounds: number; peer_reviewed: number; patent_claimed: number; screened_negatives: number };
    multi_ancestry_organ_clocks?: { release: string; license: string; genes: number; organ_clock_proteins: number; organismal_clock_proteins: number; any_clock_proteins: number; cross_ancestry_pc1: number };
    telomere_genetics?: { release: string; license: string; genes: number; causal_prioritized: number; rare_lof_sig: number; cancer_lengthening: number; attrition_shortening: number };
    muscle_single_cell_aging?: { release: string; license: string; genes: number; sc_genes: number; sn_genes: number; musc_genes: number; myofiber_genes: number; nmj_genes: number };
    sasp_secretome_proteomics?: { release: string; license: string; genes: number; up_any: number; core_sasp: number; exosome_up: number; depleted: number };
    brain_vulnerable_neurons?: { release: string; license: string; genes: number; dual_enriched: number; dual_depleted: number; microglia_plaque: number; interferon_brain: number; ad_gwas: number };
    heart_single_cell_aging?: { release: string; license: string; genes: number; primary_snrna: number; meta_snrna: number; snatac_motif: number; cardiomyocyte_genes: number; fibroblast_genes: number; vascular_genes: number; immune_genes: number };
    adipose_single_cell_aging?: { release: string; license: string; genes: number; preadipocyte_genes: number; adipocyte_genes: number; stem_genes: number; vascular_genes: number; macrophage_genes: number; whr_correlated: number };
    skin_single_cell_aging?: { release: string; license: string; genes: number; reticular_genes: number; proinf_genes: number; papillary_genes: number; mesenchymal_genes: number; bonferroni_sig: number };
    gene_dna_architecture?: { release: string; license: string; genes: number; single_aav: number; tight_single_aav: number; dual_aav_or_mrna: number; crispr_only: number; dna_repair: number; chromatin: number; telomere_crew: number; mito_biogenesis: number; progeroid: number };
    gene_exon_loci?: { release: string; license: string; genes: number; clinvar_genes: number; clinvar_total: number; clinvar_abe: number; clinvar_cbe: number; clinvar_prime: number };
    dna_variants_and_cpgs?: { release: string; license: string; markers: number; clinvar_markers: number; longevity_markers: number; cpg_markers: number; promoter_cpgs: number };
    dna_regulatory_ccres?: { release: string; license: string; elements: number; genes: number; pls_promoters: number; enhancers: number; marker_overlaps: number };
    dna_guide_designs?: { release: string; license: string; variants: number; be_ngg: number; be_ng: number; be_zero_bystander: number; pe_ngg: number };
    genomic_regimes?: { release: string; license: string; genes: number; safe_editable: number; locked_clonal: number; essential_hub: number; peripheral: number; uncapped_ccres_total: number };
    dna_epigenetic_guides?: { release: string; license: string; guides: number; genes: number; cpg_guides: number; ccre_guides: number; spcas9_ngg: number };
    dna_tf_motifs?: { release: string; license: string; hits: number; genes: number; matrices: number; cpg_spanning: number; guide_overlapping: number };
    dna_3d_enhancer_links?: { release: string; license: string; links: number; genes: number; organs: number; organ_specific_clean: number; genes_with_clean_organ: number; zero_bystander: number; essential_bystander_flagged: number };
    dna_organ_enhancer_guides?: { release: string; license: string; guides: number; genes: number; spcas9_ngg: number; seed_clean: number; organs: number; mapped_pairs: number };
    dna_causal_cpg_clocks?: { release: string; license: string; probes: number; damage_probes: number; adapt_probes: number; causage_probes: number; halo_genes: number; damage_guides: number };
    dna_crispri_enhancers?: { release: string; license: string; perturbations: number; genes: number; positive_enhancers: number; positive_genes: number; re2g_validated: number; cell_types: number };
    human_aging_splicing?: { release: string; license: string; events: number; genes: number; multi_tissue: number; skipped_exons: number; retained_introns: number };
    pan_tissue_somatic_clones?: { release: string; license: string; rows: number; genes: number; tissues: number; multi_tissue_genes: number; positively_selected_genes: number };
    mtdna_genetics?: { release: string; license: string; genes: number; chong_gwas: number; chong_exwas: number; gupta_heteroplasmy: number; lof_increases: number; lof_decreases: number };
    somatic_tissue_mutations?: { release: string; license: string; genes: number; total_mutations: number; recurrent_multi_donor: number };
    mammal_somatic_rates?: { release: string; license: string; species: number; human_rate: number | null; mouse_rate: number | null };
    transient_reprogramming?: { release: string; license: string; genes: number; fibroblast: number; endothelial: number; both_celltypes: number; consensus_with_gill: number };
    mammal_longevity_evolution?: { release: string; license: string; genes: number; constrained: number; accelerated: number; dual_signal: number };
  };
  summary?: {
    pan_organ_single_cell?: {
      organs_profiled: number;
      covered_genes: number;
      multi_organ_4plus: number;
      multi_organ_5plus: number;
      all_6_organs: number;
    };
    dna_summary?: {
      single_aav_genes: number;
      dna_repair_genes: number;
      progeroid_genes: number;
      mtdna_genes: number;
      somatic_stomach_genes: number;
      consensus_reset_genes: number;
      mammal_evolution_genes: number;
      mammal_somatic_species: number;
    };
  };
  processes: CrossSourceProcess[];
  age_diseases?: AgeDiseaseMeta[];
  reactions: Record<string, CrossSourceReactionMeta>;
  gene_profiles: Record<string, GeneProfile>;
  senmayo_panel?: SenMayoPanelEntry[];
  reaction_pairs: ReactionPair[];
  gap_candidates: GapCandidate[];
  switchpoint_reactions: SwitchpointReaction[];
  process_bridges: ProcessBridge[];
  causal_interactions?: CausalInteraction[];
  chemical_modulators?: ChemicalModulator[];
  clinical_drugs?: ClinicalDrugEntry[];
  nia_itp_outcomes?: NiaItpOutcome[];
  organ_aging_signatures?: Record<string, OrganAgingSignature>;
  lincs_l1000_drugs?: Record<string, LincsDrugProfile>;
  drug_pharmacovigilance?: Record<string, DrugPharmacovigilanceProfile>;
  drug_bbb?: Record<string, DrugBbbProfile>;
  drug_senolytics?: Record<string, DrugSenolyticProfile>;
  mammal_somatic_rates?: MammalSomaticRateRow[];
}

export interface SearchResponse {
  mode: string;
  rows: Relation[];
  total: number;
  offset: number;
  answer_card: { bullets: { text: string; edge: string; from_id: string; from_label: string; pmid: string | null;
    doi?: string; url?: string; source: string }[] };
  refused?: boolean;
  message?: string;
}

async function get<T>(path: string, params: Record<string, string | number> = {}): Promise<T> {
  const url = new URL(path, API_BASE);
  for (const [k, v] of Object.entries(params)) if (v !== '' && v !== undefined) url.searchParams.set(k, String(v));
  const res = await fetch(url);
  if (!res.ok) throw new Error(`HALO API ${res.status} on ${path}`);
  return res.json() as Promise<T>;
}

async function post<T>(path: string, body: unknown, token?: string): Promise<T> {
  const res = await fetch(new URL(path, API_BASE).toString(), {
    method: 'POST',
    headers: {
      'Content-Type': 'application/json',
      ...(token ? { Authorization: `Bearer ${token}` } : {})
    },
    body: JSON.stringify(body)
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({}));
    throw new Error(typeof err.detail === 'string' ? err.detail : (err.detail?.violations?.join(', ') || 'HTTP ' + res.status));
  }
  return (await res.json()) as T;
}

let crossSourcePending: Promise<CrossSourceIndex> | undefined;
let dnaLociPending: Promise<Record<string, GeneDnaLocus>> | undefined;

export const api = {
  health: () => get<{ status: string }>('/healthz'),
  map: (): Promise<MapSnapshot> => isPages ? snapshot.map() : get<MapSnapshot>('/api/v1/export/map'),
  studyPairs: () => isPages ? snapshot.browseData<StudyPair[]>('study-pairs.json')
    : get<StudyPair[]>('/api/v1/export/study-pairs'),
  crossSource: (): Promise<CrossSourceIndex> => crossSourcePending ??= (
    isPages ? snapshot.browseData<CrossSourceIndex>('cross-source.json')
      : get<CrossSourceIndex>('/api/v1/export/cross-source')
  ).catch(error => {
    crossSourcePending = undefined;
    throw error;
  }),
  dnaLoci: (): Promise<Record<string, GeneDnaLocus>> => dnaLociPending ??= (
    isPages ? snapshot.browseData<Record<string, GeneDnaLocus>>('dna-loci.json')
      : get<Record<string, GeneDnaLocus>>('/api/v1/dna/loci')
  ).catch(error => {
    dnaLociPending = undefined;
    throw error;
  }),
  entities: (q = '', type = '', page = 1, size = 100) =>
    isPages ? snapshot.entities(q, type, page, size) : get<{ data: Entity[]; total: number }>('/api/v1/entities', { q, type, page, size }),
  entity: (eid: string) =>
    isPages ? snapshot.entity(eid) : get<EntityDetail>(`/api/v1/entities/${encodeURIComponent(eid)}`),
  coverage: async () => {
    if (isPages) {
      const graph = await snapshot.map();
      return { genes: graph.entities.filter(e => e.type === 'Gene').length, records: graph.relations.length };
    }
    const [entities, relations] = await Promise.all([
      get<{ total: number }>('/api/v1/entities', { type: 'Gene', size: 1 }),
      get<{ total: number }>('/api/v1/relations', { limit: 1 })
    ]);
    return { genes: entities.total, records: relations.total };
  },
  search: (query: string, offset: number, limit: number) =>
    isPages ? snapshot.search(query, offset, limit)
      : post<SearchResponse>('/api/v1/search', { query, offset, limit }),
  exportGraph: async (format: string) => {
    if (isPages) return snapshot.download(format);
    const payload = await post<{ content?: string }>('/api/v1/export', { format });
    return payload.content ?? JSON.stringify(payload, null, 2);
  },
  login: (email: string, password: string) =>
    post<{ access_token: string; role: string }>('/api/v1/auth/login', { email, password }),
  reviewQueue: (token: string) =>
    fetch(new URL('/api/v1/admin/review', API_BASE).toString(), {
      headers: { Authorization: `Bearer ${token}` }
    }).then(async (r) => {
      if (!r.ok) throw new Error(`review queue ${r.status}`);
      return (await r.json()) as { pending: Relation[] };
    }),
  reviewDecide: (id: string, decision: string, token: string, note = '') =>
    post<{ id: string; status: string }>(
      `/api/v1/admin/review/${encodeURIComponent(id)}`,
      { decision, note },
      token
    )
};
