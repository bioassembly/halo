/**
 * Deterministic client-side HALO DNA Editing & Gene Therapy Planner.
 *
 * Mirrors halo_aging/dna_planner.py identically so GitHub Pages static mode
 * and the FastAPI / MCP / CLI server produce matching plain-English DNA plans.
 */
import type { CrossSourceIndex, GeneProfile, MammalSomaticRateRow } from './api';

export type DnaActionKey =
  | 'boost_aav_or_crispra'
  | 'silence_crispri'
  | 'base_or_prime_edit'
  | 'do_not_knock_out'
  | 'research_needed';

export interface DnaActionMeta {
  label: string;
  plain_english: string;
  tone: 'good' | 'info' | 'accent' | 'danger' | 'neutral';
}

export const ACTION_META: Record<DnaActionKey, DnaActionMeta> = {
  boost_aav_or_crispra: {
    label: 'Boost / restore gene',
    plain_english: 'Add a healthy copy or gently turn up this gene',
    tone: 'good',
  },
  silence_crispri: {
    label: 'Turn down (CRISPRi)',
    plain_english: 'Dial down an overactive aging gene without cutting DNA',
    tone: 'info',
  },
  base_or_prime_edit: {
    label: 'Rewrite DNA letter',
    plain_english: 'Use base or prime editing to swap in a protective human version',
    tone: 'accent',
  },
  do_not_knock_out: {
    label: 'High-risk: do not break',
    plain_english: 'Essential cell gene, cancer driver, or mutates in aging tissues',
    tone: 'danger',
  },
  research_needed: {
    label: 'Needs human direction',
    plain_english: 'DNA size and safety are mapped, but human causal direction is still open',
    tone: 'neutral',
  },
};

export const AAV_FIT_LABELS: Record<string, string> = {
  single_aav: 'Fits one AAV (<=3.3 kb)',
  tight_single_aav: 'Tight single AAV (3.3-4.0 kb)',
  dual_aav_or_mrna: 'Needs dual AAV or mRNA (4.0-7.5 kb)',
  crispr_only: 'Too large for AAV (>7.5 kb, use CRISPRa/i)',
  ncrna_compact: 'Compact non-coding RNA (fits one AAV)',
  unknown: 'Size pending',
};

export const DNA_CREW_LABELS: Record<string, string> = {
  double_strand_break: 'Double-strand DNA break repair',
  nucleotide_excision: 'Bulky DNA damage repair (NER)',
  base_excision: 'Single-letter DNA repair (BER)',
  damage_bypass_checkpoint: 'DNA damage alarm & bypass',
  mismatch_and_crosslink: 'Mismatch & crosslink repair',
  chromatin_remodeling: 'DNA packaging & chromatin',
  telomere_maintenance: 'Chromosome cap (telomere) crew',
  mitochondrial_biogenesis: 'Cell battery (mtDNA) builder',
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
  recommended_action: DnaActionKey;
  action_label: string;
  action_tone: DnaActionMeta['tone'];
  delivery_tool: string;
  plain_english_why: string;
  safety_guards: string[];
  safety_guard_count: number;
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
}

export interface DnaPlanResult {
  summary: {
    total_genes: number;
    matched_genes: number;
    action_counts: Record<DnaActionKey, number>;
    aav_counts: Record<string, number>;
    dna_repair_genes: number;
    chromatin_genes: number;
    progeroid_genes: number;
    mtdna_genes: number;
    somatic_tissue_genes: number;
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
  action?: string;
  aav_fit?: string;
  dna_crew?: string;
  progeroid_only?: boolean;
  mtdna_only?: boolean;
  somatic_only?: boolean;
  reprogramming_only?: boolean;
  consensus_reset_only?: boolean;
  mammal_evo?: string;
  q?: string;
  limit?: number;
  offset?: number;
}

function deliveryTool(action: DnaActionKey, aavFit: string): string {
  if (action === 'do_not_knock_out') return 'Safety guard: do not cut or knock out directly';
  if (action === 'base_or_prime_edit') return 'Base or prime editing (exact DNA letter rewrite)';
  if (action === 'silence_crispri') return 'CRISPRi or epigenetic off-switch (no DNA cuts)';
  if (action === 'boost_aav_or_crispra') {
    if (aavFit === 'single_aav') return 'Single AAV gene delivery (fits easily, <=3.3 kb)';
    if (aavFit === 'tight_single_aav') return 'Tight single AAV (needs compact promoter, 3.3-4.0 kb)';
    if (aavFit === 'dual_aav_or_mrna') return 'Dual AAV or LNP-mRNA delivery (4.0-7.5 kb)';
    if (aavFit === 'crispr_only') return 'CRISPRa gene booster (too large for AAV, >7.5 kb)';
    if (aavFit === 'ncrna_compact') return 'Compact RNA or single AAV delivery';
    return 'CRISPRa gene booster or LNP-mRNA delivery';
  }
  if (aavFit === 'single_aav') return 'Fits single AAV (confirm human direction first)';
  if (aavFit === 'tight_single_aav') return 'Tight single AAV (confirm human direction first)';
  if (aavFit === 'dual_aav_or_mrna') return 'Dual AAV or mRNA size (confirm human direction first)';
  return 'CRISPRa/i size (confirm human direction first)';
}

export function planGeneDna(entrez: string, prof: GeneProfile): GeneDnaPlanRow {
  const sym = prof.symbol;
  const gid = prof.id;
  const dna = prof.dna_arch ?? null;
  const clin = prof.clinical ?? null;
  const cg = prof.causal_genetics ?? null;
  const lm = prof.longevitymap ?? null;
  const tg = prof.telomere_genetics ?? null;
  const chip = prof.chip ?? null;
  const stis = prof.somatic_tissue ?? null;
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
  const progeroid = dna?.progeroid_syndromes ? [...dna.progeroid_syndromes] : [];
  const saspInducer = Boolean(ps && (ps.senmayo_up - ps.senmayo_down) >= 3);

  const safetyGuards: string[] = [];
  if (isEssential) safetyGuards.push('Essential cell survival gene (DepMap)');
  if (isCancer) safetyGuards.push('Human cancer driver (do not knock out)');
  if (loeuf != null && loeuf < 0.35) safetyGuards.push(`Intolerant to breaking in humans (gnomAD LOEUF ${loeuf.toFixed(2)})`);
  if (chipCarriers > 0) safetyGuards.push(`Mutates in aging human blood (CHIP: ${chipCarriers.toLocaleString('en-US')} UKB carriers)`);
  if (stomachDonors >= 2) safetyGuards.push(`Mutates in normal aging stomach (${stomachMuts} muts across ${stomachDonors} donors)`);
  if (progeroid.length > 0) safetyGuards.push(`Premature-aging / DNA-instability syndrome (${progeroid[0]})`);
  if (tg?.pleiotropy_flag === 'cancer_lengthening_risk') safetyGuards.push('Telomere cancer-risk trade-off (Codd 2021)');
  else if (tg?.pleiotropy_flag === 'attrition_cad_fibrosis_risk') safetyGuards.push('Telomere shortening & heart/fibrosis trade-off (Codd 2021)');
  if (saspInducer) safetyGuards.push('Knockdown triggers inflammatory SASP in human cells (Perturb-seq)');
  if ((clin?.safety_liability_count ?? 0) > 0) safetyGuards.push(`Open Targets clinical safety flags (${clin!.safety_liability_count})`);

  const highRiskSomaticOrCancer = isCancer || chipCarriers >= 5 || stomachDonors >= 3;
  const hasVariantAnchor = Boolean(
    (lm?.significant ?? 0) >= 1
    || tg?.causal_prioritized
    || tg?.rare_lof_sig === 'bonferroni'
    || mtdna?.in_chong_gwas
    || mtdna?.in_gupta_heteroplasmy
    || (mtdna?.in_chong_exwas && mtdna.exwas_p != null && mtdna.exwas_p < 1e-4)
  );

  const damagingSignals: string[] = [];
  if (cg?.smr_direction === 'damaging_higher_expr') damagingSignals.push('higher human expression causally shortens lifespan (Timmers 2020)');
  if (pb?.direction === 'increases') damagingSignals.push('rises in aging human blood plasma');
  if (sasp?.core_sasp_3inducers) damagingSignals.push('core secreted SASP protein across 3 senescence triggers');
  if (sp?.universal_human) damagingSignals.push('universal in-vivo human senescent-cell marker (SenePy)');
  if (prof.cellage_effect === 'Induces' && prof.cellage_cancer === 'No') damagingSignals.push('induces senescence in normal human cells (CellAge)');

  const protectiveSignals: string[] = [];
  if (cg?.smr_direction === 'protective_higher_expr') protectiveSignals.push('higher human expression causally extends lifespan (Timmers 2020)');
  if (dna?.is_dna_repair) protectiveSignals.push('part of human DNA repair crew (Reactome 98)');
  if (dna?.is_mito_biogenesis) protectiveSignals.push('builds cell batteries / mitochondrial DNA (Reactome 98)');
  if (progeroid.length > 0) protectiveSignals.push(`loss causes human premature aging (${progeroid[0]})`);
  if (cp?.centenarian_class === 'youth_preserved') protectiveSignals.push('preserved at youthful levels in 100+ year old humans (SWISS100)');
  if (pb?.direction === 'decreases') protectiveSignals.push('declines with age in human blood plasma');
  if (mevo?.dir_3l === 'constrained' || mevo?.dir_ell === 'constrained') protectiveSignals.push('tightly protected across 61 long-lived mammals (Kowalczyk 2020)');
  if (prof.cellage_effect === 'Inhibits' && prof.cellage_cancer === 'No') protectiveSignals.push('protects normal human cells against senescence (CellAge)');

  const safeToSilence = (loeuf == null || loeuf >= 0.35) && !saspInducer;
  const aavFitLbl = AAV_FIT_LABELS[aavFit] ?? aavFit;

  let action: DnaActionKey;
  let why: string;

  if (highRiskSomaticOrCancer) {
    action = 'do_not_knock_out';
    const reasons: string[] = [];
    if (isCancer) reasons.push('it is a known human cancer driver');
    if (chipCarriers >= 5) reasons.push(`somatic mutations expand in aging blood (${chipCarriers.toLocaleString('en-US')} UKB carriers)`);
    if (stomachDonors >= 3) reasons.push(`it repeatedly mutates in normal aging stomach lining (${stomachDonors} donors)`);
    why = `Keep ${sym} guarded: ${reasons.join(' and ')}.`;
  } else if (progeroid.length > 0 && !isEssential) {
    if (hasVariantAnchor) {
      action = 'base_or_prime_edit';
      why = `Target exact DNA letter repair in ${sym}: broken copies cause ${progeroid[0]}, and human variant genetics are mapped.`;
    } else {
      action = 'boost_aav_or_crispra';
      why = `Restore healthy ${sym} levels (${aavFitLbl.toLowerCase()}): loss causes ${progeroid[0]}.`;
    }
  } else if (isEssential) {
    action = 'do_not_knock_out';
    why = `Do not break ${sym}: human cells require it to survive (DepMap essential gene).`;
  } else if (cg?.smr_direction === 'damaging_higher_expr' && safeToSilence) {
    action = 'silence_crispri';
    why = `Safely dial down ${sym} without cutting DNA: ${damagingSignals[0]} and human DNA loss tolerance is acceptable.`;
  } else if (cg?.smr_direction === 'protective_higher_expr') {
    action = 'boost_aav_or_crispra';
    why = `Boost ${sym} (${aavFitLbl.toLowerCase()}): ${protectiveSignals[0]}.`;
  } else if (hasVariantAnchor && !saspInducer) {
    action = 'base_or_prime_edit';
    const anchors: string[] = [];
    if ((lm?.significant ?? 0) >= 1) anchors.push(`${lm!.significant} significant human longevity variant study(ies)`);
    if (tg?.causal_prioritized || tg?.rare_lof_sig === 'bonferroni') anchors.push('causal human telomere genetics (Codd 2021)');
    if (mtdna?.in_chong_gwas || mtdna?.in_gupta_heteroplasmy || (mtdna?.in_chong_exwas && (mtdna.exwas_p ?? 1) < 1e-4)) {
      anchors.push('human mitochondrial DNA genetic control (UKB)');
    }
    why = `Prefer exact DNA letter editing in ${sym}: backed by ${anchors.join(' and ')}.`;
  } else if (protectiveSignals.length > 0 && (protectiveSignals.length >= damagingSignals.length || (loeuf != null && loeuf < 0.35))) {
    action = 'boost_aav_or_crispra';
    why = `Restore or gently boost ${sym}: ${protectiveSignals[0]}.`;
  } else if (damagingSignals.length > 0 && safeToSilence) {
    action = 'silence_crispri';
    why = `Dial down ${sym} with reversible CRISPRi/epigenetic silencing: ${damagingSignals[0]}.`;
  } else if (loeuf != null && loeuf < 0.35) {
    action = 'do_not_knock_out';
    why = `Handle ${sym} cautiously: human populations rarely tolerate loss of this gene (gnomAD LOEUF ${loeuf.toFixed(2)}).`;
  } else {
    action = 'research_needed';
    why = `${sym} is mapped on GRCh38 (${aavFitLbl.toLowerCase()}), but needs clearer human causal direction before editing.`;
  }

  const consensusReset = Boolean(trep && hiv?.mptr_state);
  const dnaEvidenceTags: string[] = [];
  if (dna?.is_dna_repair) dnaEvidenceTags.push('DNA repair crew');
  if (dna?.is_chromatin) dnaEvidenceTags.push('DNA packaging');
  if (dna?.is_telomere_crew || tg) dnaEvidenceTags.push('Telomere DNA');
  if (dna?.is_mito_biogenesis || mtdna) dnaEvidenceTags.push('Cell battery (mtDNA)');
  if (progeroid.length > 0) dnaEvidenceTags.push('Premature-aging gene');
  if (consensusReset) dnaEvidenceTags.push('Consensus cell reset');
  else if (trep) dnaEvidenceTags.push('Human cell reset (Sarkar)');
  else if (hiv?.mptr_state) dnaEvidenceTags.push('Human cell reset (Gill)');
  if (ep && (ep.mortality_cpgs > 0 || ep.horvath_cpgs.length > 0 || ep.cage_clock_count > 0)) {
    dnaEvidenceTags.push('DNA methylation clock');
  }
  if (chipCarriers > 0 || stomachMuts > 0) dnaEvidenceTags.push('Aging somatic mutations');
  if (mevo) {
    const lbl = mevo.evolution_class === 'constrained_long_lived'
      ? 'Protected in long-lived mammals'
      : mevo.evolution_class === 'accelerated_long_lived'
        ? 'Rapidly evolved in long-lived mammals'
        : 'Dual mammal longevity evolution';
    dnaEvidenceTags.push(lbl);
  }
  if ((lm?.significant ?? 0) >= 1) dnaEvidenceTags.push('Human longevity DNA variant');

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
    recommended_action: action,
    action_label: ACTION_META[action].label,
    action_tone: ACTION_META[action].tone,
    delivery_tool: deliveryTool(action, aavFit),
    plain_english_why: why,
    safety_guards: safetyGuards,
    safety_guard_count: safetyGuards.length,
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
  };
}

export function computeDnaPlan(cross: CrossSourceIndex, query: DnaPlanQuery = {}): DnaPlanResult {
  const normAction = (query.action || '').trim().toLowerCase();
  const normAav = (query.aav_fit || '').trim().toLowerCase();
  const normCrew = (query.dna_crew || '').trim().toLowerCase();
  const normEvo = (query.mammal_evo || '').trim().toLowerCase();
  const needle = (query.q || '').trim().toLowerCase();

  const allPlans = Object.entries(cross.gene_profiles).map(([ent, prof]) => planGeneDna(ent, prof));

  const actionCounts: Record<DnaActionKey, number> = {
    boost_aav_or_crispra: 0,
    silence_crispri: 0,
    base_or_prime_edit: 0,
    do_not_knock_out: 0,
    research_needed: 0,
  };
  const aavCounts: Record<string, number> = {};
  for (const row of allPlans) {
    actionCounts[row.recommended_action] += 1;
    aavCounts[row.aav_fit] = (aavCounts[row.aav_fit] ?? 0) + 1;
  }

  const filtered = allPlans.filter((row) => {
    if (normAction && row.recommended_action !== normAction) return false;
    if (normAav && row.aav_fit !== normAav) return false;
    if (normCrew === 'any_repair' && !row.is_dna_repair) return false;
    if (normCrew && normCrew !== 'any_repair' && !row.dna_crews.includes(normCrew)) return false;
    if (query.progeroid_only && row.progeroid_syndromes.length === 0) return false;
    if (query.mtdna_only && !row.mtdna_effect && !row.is_mito_biogenesis) return false;
    if (query.somatic_only && row.somatic_stomach_muts === 0 && row.chip_somatic_carriers === 0) return false;
    if (query.reprogramming_only && row.sarkar_cell_types.length === 0 && !row.gill_mptr_state) return false;
    if (query.consensus_reset_only && !row.consensus_cell_reset) return false;
    if (normEvo === 'any' && !row.mammal_evolution_class) return false;
    if (normEvo && normEvo !== 'any' && row.mammal_evolution_class !== normEvo) return false;
    if (needle) {
      const hay = [
        row.symbol,
        row.entrez,
        row.locus,
        row.delivery_tool,
        row.plain_english_why,
        ...row.progeroid_syndromes,
        ...row.dna_evidence_tags,
      ];
      if (!hay.some((v) => String(v).toLowerCase().includes(needle))) return false;
    }
    return true;
  });

  const actionPriority: Record<DnaActionKey, number> = {
    boost_aav_or_crispra: 0,
    base_or_prime_edit: 1,
    silence_crispri: 2,
    do_not_knock_out: 3,
    research_needed: 4,
  };
  filtered.sort((a, b) => (
    (b.dna_signal_count - a.dna_signal_count)
    || (actionPriority[a.recommended_action] - actionPriority[b.recommended_action])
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
      action_counts: actionCounts,
      aav_counts: aavCounts,
      dna_repair_genes: allPlans.filter((r) => r.is_dna_repair).length,
      chromatin_genes: allPlans.filter((r) => r.is_chromatin).length,
      progeroid_genes: allPlans.filter((r) => r.progeroid_syndromes.length > 0).length,
      mtdna_genes: allPlans.filter((r) => Boolean(r.mtdna_effect) || r.is_mito_biogenesis).length,
      somatic_tissue_genes: allPlans.filter((r) => r.somatic_stomach_muts > 0).length,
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
    `# HALO DNA Editing & Delivery Blueprint: ${row.symbol}`,
    '',
    `- **GRCh38 address:** ${row.locus || 'Not mapped'}`,
    `- **Canonical transcript:** ${row.canonical_transcript || 'Not mapped'} (${row.biotype || 'protein_coding'})`,
    `- **Coding DNA size:** ${row.cds_bp != null ? `${row.cds_bp.toLocaleString('en-US')} bp (${row.protein_aa ?? '?'} aa)` : 'Non-coding RNA'}`,
    `- **AAV delivery fit:** ${row.aav_fit_label}`,
    `- **Recommended DNA approach:** ${row.action_label}`,
    `- **Suggested genetic tool:** ${row.delivery_tool}`,
    `- **Why (plain English):** ${row.plain_english_why}`,
    '',
    '## DNA Evidence Signals',
    ...(row.dna_evidence_tags.length > 0
      ? row.dna_evidence_tags.map((t) => `- ${t}`)
      : ['- GRCh38 gene size and safety baseline mapped']),
    '',
    '## Safety Guardrails',
    ...(row.safety_guards.length > 0
      ? row.safety_guards.map((g) => `- ${g}`)
      : ['- No high-risk essential, cancer-driver, CHIP, or progeroid guardrails flagged in HALO']),
    '',
  ];
  if (row.sc_organs.length > 0) {
    lines.push(`## Aging Human Organs Affected (${row.sc_organ_count}/6 single-cell atlases)`);
    lines.push(`- ${row.sc_organs.join(', ')}`);
    lines.push('');
  }
  lines.push(
    '> Research use only. Generated deterministically by HALO from pinned open-license human and comparative DNA datasets.',
  );
  return lines.join('\n') + '\n';
}
