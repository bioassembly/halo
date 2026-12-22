import type { CrossSourceIndex, GeneProfile } from './api';
import { computeCausalCascade } from './cascade';

export type StressCheckStatus = 'pass' | 'caution' | 'fail' | 'unknown';
export type StressVerdict = 'ready' | 'caution' | 'high_risk';

export interface StressTestCheck {
  id:
    | 'causal_genetics'
    | 'clinical_scope'
    | 'moa_plasma_fit'
    | 'trial_failures'
    | 'essentiality_constraint'
    | 'single_cell_toxicity'
    | 'structural_druggability'
    | 'compartment_concordance'
    | 'mouse_ko_viability'
    | 'signaling_rebound';
  label: string;
  status: StressCheckStatus;
  headline: string;
  detail: string;
}

export interface StressTestBlueprint {
  recommended_repurposing_drugs: {
    compound: string;
    chembl_id: string;
    max_stage: string;
    action_type: string;
    non_oncology: boolean;
  }[];
  wet_lab_chemical_probes: string[];
  primary_assay_cell_types: { cell: string; ncpm: number }[];
  toxicity_monitor_cells: {
    cell_type: 'platelets' | 'cardiomyocytes' | 'brain_neurons' | 'hepatocytes';
    label: string;
    ncpm: number;
  }[];
  human_pd_biomarkers: {
    direct_plasma: {
      direction: string;
      organ_clock: string | null;
      protage: boolean;
    } | null;
    direct_dnam_mortality_cpgs: number;
    direct_dnam_clocks: {
      horvath_cpgs: number;
      cage_clock_count: number;
    };
    downstream_counter_aging_plasma: {
      symbol: string;
      predicted_state: 'increased' | 'decreased';
      plasma_direction: string;
      organ_clock: string | null;
      protage: boolean;
    }[];
  };
  compartment_warning: string | null;
  sex_dimorphic_note: string | null;
  cross_organ_discordance_note?: string | null;
  human_intervention_note?: string | null;
  senepy_note?: string | null;
  sc_immune_clock_note?: string | null;
  aging_wave_note?: string | null;
  centenarian_note?: string | null;
  chip_note?: string | null;
  multi_ancestry_clock_note?: string | null;
  telomere_note?: string | null;
  muscle_sc_note?: string | null;
  sasp_secretome_note?: string | null;
  brain_seaad_note?: string | null;
  organ_sc_note?: string | null;
  dna_genome_note?: string | null;
  ukb_cis_pqtl_instrument: string | null;
  empirical_crispri: {
    primary_cell_line: string;
    has_rpe1_non_cancer: boolean;
    de_gene_count: number;
    aging_genes_shifted: number;
    senmayo_down: number;
    senmayo_up: number;
    signor_concordant: number;
    signor_tested: number;
    sasp_induction_caution: boolean;
  } | null;
  preclinical_mouse_strategy: string;
  rebound_loop_count: number;
}

export interface TargetStressTestResult {
  gene: string;
  id: string;
  entrez: string;
  action: 'inhibit' | 'activate';
  verdict: StressVerdict;
  counts: { pass: number; caution: number; fail: number; unknown: number };
  summary: string;
  checks: StressTestCheck[];
  blueprint: StressTestBlueprint;
}

const CRITICAL_CELL_TYPES: readonly ['platelets' | 'cardiomyocytes' | 'brain_neurons' | 'hepatocytes', string][] = [
  ['platelets', 'Platelets'],
  ['cardiomyocytes', 'Cardiomyocytes'],
  ['brain_neurons', 'Brain neurons'],
  ['hepatocytes', 'Hepatocytes'],
];

function cmpAscii(a: string, b: string): number {
  return a < b ? -1 : a > b ? 1 : 0;
}

function fmtExp2(val: number): string {
  return val.toExponential(2).replace(/e([+-])(\d)$/, 'e$10$2');
}

function singleCellNcpm(prof: GeneProfile, cellType: string): number {
  const sc = prof.single_cell;
  if (!sc) return 0;
  if (sc.cells && Object.prototype.hasOwnProperty.call(sc.cells, cellType) && sc.cells[cellType] != null) {
    return Math.round(Number(sc.cells[cellType]) * 10) / 10;
  }
  for (const item of sc.top_cells ?? []) {
    if ((item.cell ?? '').trim().toLowerCase() === cellType) {
      return Math.round(Number(item.ncpm ?? 0) * 10) / 10;
    }
  }
  return 0;
}

export function computeTargetStressTest(
  cross: CrossSourceIndex,
  geneIdOrSymbol: string,
  action: 'inhibit' | 'activate' = 'inhibit',
): TargetStressTestResult | { error: string } {
  const normAction: 'inhibit' | 'activate' = action === 'activate' ? 'activate' : 'inhibit';
  const needle = (geneIdOrSymbol ?? '').trim().toLowerCase();
  if (!needle) return { error: 'Provide a gene symbol, HALO ID or NCBI Gene ID.' };

  let entrez = '';
  let prof: GeneProfile | undefined;
  for (const [ent, p] of Object.entries(cross.gene_profiles)) {
    if (p.symbol.toLowerCase() === needle || p.id.toLowerCase() === needle || ent.toLowerCase() === needle) {
      entrez = ent;
      prof = p;
      break;
    }
  }
  if (!prof) return { error: `No HALO atlas gene matches: ${geneIdOrSymbol.trim()}` };

  const sym = prof.symbol;
  const gid = prof.id;
  const clin = prof.clinical ?? null;
  const cg = prof.causal_genetics ?? null;
  const dm = prof.drug_moa ?? null;
  const pb = prof.plasma_biomarker ?? null;
  const ct = prof.clinical_trials ?? null;
  const sc = prof.single_cell ?? null;
  const st = prof.structure ?? null;
  const tx = prof.aging_transcriptomics ?? null;
  const ep = prof.epigenetic_methylation ?? null;
  const mko = prof.mouse_ko ?? null;
  const ukb = prof.ukb_pqtl ?? null;
  const ps = prof.perturbseq ?? null;

  const checks: StressTestCheck[] = [];

  let ukbCisNote = '';
  if (ukb && ukb.has_cis_pqtl) {
    const rsLabel = ukb.cis_pqtl_rsid || 'cis-pQTL';
    const lpTxt = ukb.cis_pqtl_log10p != null ? `, -log10P=${ukb.cis_pqtl_log10p.toFixed(1)}` : '';
    const h2Txt = ukb.cis_h2 != null ? `, cis h2=${ukb.cis_h2.toFixed(3)}` : '';
    const colocTxt = ukb.gtex_coloc_count > 0 && ukb.gtex_coloc_max_pph4 != null
      ? `; GTEx eQTL colocalization in ${ukb.gtex_coloc_count} tissues (max PP.H4=${ukb.gtex_coloc_max_pph4.toFixed(3)})`
      : '';
    ukbCisNote = ` UKB-PPP N=54,219 provides a genome-wide cis-pQTL MR instrument (${rsLabel}${lpTxt}${h2Txt})${colocTxt}.`;
  }

  // 1. Human causal genetics
  if (cg && cg.tier === 'causal_mr') {
    const smrDir = cg.smr_direction;
    const smrMode = cg.smr_mode || 'SMR';
    const statsTxt = cg.smr_z != null && cg.smr_fdr != null
      ? `${smrMode}, Z=${cg.smr_z >= 0 ? '+' : ''}${cg.smr_z.toFixed(2)}, FDR=${cg.smr_fdr.toFixed(4)}`
      : smrMode;
    if (smrDir === 'damaging_higher_expr') {
      if (normAction === 'inhibit') {
        checks.push({
          id: 'causal_genetics',
          label: 'Human causal genetics',
          status: 'pass',
          headline: 'Human SMR supports inhibition (higher expression is damaging)',
          detail: `Timmers 2020 SMR-HEIDI (${statsTxt}) links higher ${sym} expression to shorter healthspan/lifespan; inhibiting ${sym} aligns with human causal genetics.`,
        });
      } else {
        checks.push({
          id: 'causal_genetics',
          label: 'Human causal genetics',
          status: 'fail',
          headline: 'Human SMR opposes activation (higher expression is damaging)',
          detail: `Timmers 2020 SMR-HEIDI (${statsTxt}) links higher ${sym} expression to shorter healthspan/lifespan; activating ${sym} opposes human causal genetics.`,
        });
      }
    } else if (smrDir === 'protective_higher_expr') {
      const adaptiveNote = cg.age_shift_role === 'adaptive_shift' ? ', consistent with an adaptive age shift' : '';
      if (normAction === 'inhibit') {
        checks.push({
          id: 'causal_genetics',
          label: 'Human causal genetics',
          status: 'fail',
          headline: 'Adaptive/protective SMR trap: human genetics opposes inhibition',
          detail: `Timmers 2020 SMR-HEIDI (${statsTxt}) links higher ${sym} expression to longer healthspan/lifespan${adaptiveNote}; inhibiting ${sym} risks blocking a protective mechanism.`,
        });
      } else {
        checks.push({
          id: 'causal_genetics',
          label: 'Human causal genetics',
          status: 'pass',
          headline: 'Human SMR supports activation (higher expression is protective)',
          detail: `Timmers 2020 SMR-HEIDI (${statsTxt}) links higher ${sym} expression to longer healthspan/lifespan${adaptiveNote}; activating ${sym} aligns with human causal genetics.`,
        });
      }
    } else {
      checks.push({
        id: 'causal_genetics',
        label: 'Human causal genetics',
        status: 'caution',
        headline: 'Human SMR signal recorded without resolved direction',
        detail: `Timmers 2020 SMR-HEIDI (${statsTxt}) flags ${sym}, but directional guidance is not resolved.`,
      });
    }
  } else if (cg && (cg.tier === 'gwas_coloc' || cg.tier === 'exploratory_exwas')) {
    if (cg.tier === 'gwas_coloc') {
      const parts: string[] = [];
      if (cg.epigenetic_clocks.length > 0) parts.push(`epigenetic clock GWAS/mQTL (${cg.epigenetic_clocks.join(', ')})`);
      if (cg.proteomic_g2g_score != null) parts.push(`UKB proteomic-age G2G rank ${cg.proteomic_g2g_rank} (score ${cg.proteomic_g2g_score.toFixed(2)})`);
      checks.push({
        id: 'causal_genetics',
        label: 'Human causal genetics',
        status: 'caution',
        headline: 'Associative human aging clock GWAS or proteomic-age locus',
        detail: `Associative human genetics recorded (${parts.join('; ') || 'GWAS/coloc'}), without FDR-significant SMR-HEIDI causal confirmation.`,
      });
    } else {
      const pTxt = cg.exwas_p != null ? `p=${fmtExp2(cg.exwas_p)}` : 'nominal p';
      checks.push({
        id: 'causal_genetics',
        label: 'Human causal genetics',
        status: 'caution',
        headline: 'Exploratory UKB rare-variant ExWAS signal only',
        detail: `Nominal UK Biobank rare-variant ExWAS signal (${cg.exwas_mask || 'ExWAS'}, ${pTxt}); lacks FDR-significant SMR-HEIDI causal confirmation.${ukbCisNote}`,
      });
    }
  } else if (ukb && ukb.has_cis_pqtl) {
    checks.push({
      id: 'causal_genetics',
      label: 'Human causal genetics',
      status: 'caution',
      headline: 'UKB-PPP cis-pQTL MR instrument ready (no longevity SMR yet)',
      detail: `No longevity SMR-HEIDI outcome recorded yet, but${ukbCisNote}`,
    });
  } else {
    checks.push({
      id: 'causal_genetics',
      label: 'Human causal genetics',
      status: 'unknown',
      headline: 'No human causal aging genetics recorded',
      detail: 'No signal in Timmers 2020 SMR-HEIDI, McCartney 2021 epigenetic clock GWAS/mQTL, Morseburg 2025 UKB or Sun 2023 UKB-PPP cis-pQTL datasets.',
    });
  }

  // 2. Clinical druggability & trial scope
  if (!clin) {
    checks.push({
      id: 'clinical_scope',
      label: 'Clinical druggability & trial scope',
      status: 'unknown',
      headline: 'No Open Targets clinical profile mapped',
      detail: 'No Open Targets 26.09 tractability or clinical drug profile is mapped for this gene.',
    });
  } else {
    const scope = clin.indication_scope;
    const mods = [
      clin.sm_tractable && 'small molecule',
      clin.ab_tractable && 'antibody',
      clin.protac_tractable && 'PROTAC',
    ].filter(Boolean) as string[];
    if (scope === 'non_oncology_approved' || scope === 'non_oncology_clinical') {
      checks.push({
        id: 'clinical_scope',
        label: 'Clinical druggability & trial scope',
        status: 'pass',
        headline: 'Non-oncology clinical drug precedence',
        detail: `Open Targets / ChEMBL scope is ${scope.replaceAll('_', ' ')} (${clin.non_oncology_drug_count ?? 0} non-oncology drugs, max stage ${clin.max_clinical_stage || 'clinical'}).`,
      });
    } else if (scope === 'oncology_only') {
      checks.push({
        id: 'clinical_scope',
        label: 'Clinical druggability & trial scope',
        status: 'caution',
        headline: 'Oncology-only clinical precedence (repurposing caution)',
        detail: `All ${clin.oncology_only_drug_count ?? 0} clinical drugs are restricted to oncology indications; chronic geroscience dosing requires safety de-risking.`,
      });
    } else if ((clin.clinical_drug_count ?? 0) > 0) {
      checks.push({
        id: 'clinical_scope',
        label: 'Clinical druggability & trial scope',
        status: 'caution',
        headline: 'Clinical drug recorded with unspecified therapeutic scope',
        detail: `${clin.clinical_drug_count} clinical drug(s) recorded (max stage ${clin.max_clinical_stage || 'clinical'}), but non-oncology trial scope is unspecified.`,
      });
    } else if (mods.length > 0) {
      checks.push({
        id: 'clinical_scope',
        label: 'Clinical druggability & trial scope',
        status: 'caution',
        headline: 'Preclinical target with tractable modality',
        detail: `No clinical-stage drugs yet, but Open Targets flags tractability for ${mods.join(', ')}.`,
      });
    } else {
      checks.push({
        id: 'clinical_scope',
        label: 'Clinical druggability & trial scope',
        status: 'fail',
        headline: 'No clinical drugs and no tractability modality flagged',
        detail: 'No clinical-stage drugs and no small-molecule, antibody or PROTAC tractability flagged in Open Targets 26.09.',
      });
    }
  }

  // 3. Drug MoA vs human plasma aging
  const pdir = pb?.direction ?? null;
  const moaAlign = dm?.plasma_alignment ?? null;
  if (normAction === 'inhibit' && pdir === 'increases') {
    const moaNote = (moaAlign === 'counter_aging' || moaAlign === 'bidirectional_choice')
      ? ' Confirmed by ChEMBL inhibitor/bidirectional MoA alignment.'
      : '';
    checks.push({
      id: 'moa_plasma_fit',
      label: 'Drug MoA vs human plasma aging',
      status: 'pass',
      headline: 'Inhibition counters age-increasing human plasma protein',
      detail: `${sym} rises with human age in blood plasma (Oh 2023 / UKB ProtAge), so inhibiting ${sym} is counter-aging.${moaNote}`,
    });
  } else if (normAction === 'activate' && pdir === 'decreases') {
    const moaNote = (moaAlign === 'counter_aging' || moaAlign === 'bidirectional_choice')
      ? ' Confirmed by ChEMBL agonist/bidirectional MoA alignment.'
      : '';
    checks.push({
      id: 'moa_plasma_fit',
      label: 'Drug MoA vs human plasma aging',
      status: 'pass',
      headline: 'Activation counters age-decreasing human plasma protein',
      detail: `${sym} declines with human age in blood plasma (Oh 2023 / UKB ProtAge), so activating ${sym} is counter-aging.${moaNote}`,
    });
  } else if (normAction === 'inhibit' && pdir === 'decreases') {
    checks.push({
      id: 'moa_plasma_fit',
      label: 'Drug MoA vs human plasma aging',
      status: 'fail',
      headline: 'Inhibiting an age-decreasing plasma protein (pro-aging caution)',
      detail: `${sym} already declines with human age in blood plasma; inhibiting ${sym} moves circulating levels further in the aged direction.`,
    });
  } else if (normAction === 'activate' && pdir === 'increases') {
    checks.push({
      id: 'moa_plasma_fit',
      label: 'Drug MoA vs human plasma aging',
      status: 'fail',
      headline: 'Activating an age-increasing plasma protein (pro-aging caution)',
      detail: `${sym} rises with human age in blood plasma; activating ${sym} moves circulating levels further in the aged direction.`,
    });
  } else if (moaAlign === 'pro_aging_caution') {
    checks.push({
      id: 'moa_plasma_fit',
      label: 'Drug MoA vs human plasma aging',
      status: 'fail',
      headline: 'Clinical drug MoA opposes human plasma aging slope',
      detail: 'Available ChEMBL clinical drug mechanisms are flagged as pro-aging against human plasma aging trajectories.',
    });
  } else if (pb) {
    checks.push({
      id: 'moa_plasma_fit',
      label: 'Drug MoA vs human plasma aging',
      status: 'caution',
      headline: 'Measured in human plasma without clear directional age slope',
      detail: `${sym} is quantified in human blood plasma (${(pdir || 'measured').replaceAll('_', ' ')}), without a directional aging slope for counter-aging verification.`,
    });
  } else {
    checks.push({
      id: 'moa_plasma_fit',
      label: 'Drug MoA vs human plasma aging',
      status: 'unknown',
      headline: 'Not quantified in human plasma aging panels',
      detail: 'Not present in Oh 2023 Nature or UK Biobank ProtAge circulating human plasma aging panels.',
    });
  }

  // 4. ClinicalTrials.gov stop history
  if (!ct) {
    checks.push({
      id: 'trial_failures',
      label: 'ClinicalTrials.gov stop history',
      status: 'unknown',
      headline: 'No matched aging or age-disease trials',
      detail: 'No interventional aging or age-related disease trials matched in ClinicalTrials.gov v2.',
    });
  } else {
    const saf = ct.safety_stopped ?? 0;
    const eff = ct.efficacy_stopped ?? 0;
    const whyList = ct.why_stopped_samples ?? [];
    if (saf > 0) {
      const stopRow = whyList.find(w => w.category === 'safety_toxicity') ?? whyList[0] ?? null;
      const nct = stopRow?.nct ?? '';
      const reason = (stopRow?.reason ?? '').slice(0, 120);
      const nctHead = nct ? `, e.g. ${nct}` : '';
      const noteTail = (nct && reason) ? ` (${nct}: ${reason})` : nct ? ` (${nct})` : '';
      checks.push({
        id: 'trial_failures',
        label: 'ClinicalTrials.gov stop history',
        status: 'fail',
        headline: `Safety-stopped clinical trial recorded (${saf} stopped${nctHead})`,
        detail: `ClinicalTrials.gov v2 lists ${saf} safety/toxicity-stopped trial(s) among ${ct.total_trials} matched trials${noteTail}.`,
      });
    } else if (eff > 0) {
      const stopRow = whyList.find(w => w.category === 'lack_of_efficacy') ?? whyList[0] ?? null;
      const nct = stopRow?.nct ?? '';
      const nctHead = nct ? `, e.g. ${nct}` : '';
      const nctDetail = nct ? ` (e.g. ${nct})` : '';
      checks.push({
        id: 'trial_failures',
        label: 'ClinicalTrials.gov stop history',
        status: 'caution',
        headline: `Efficacy-stopped clinical trial recorded (${eff} stopped${nctHead})`,
        detail: `ClinicalTrials.gov v2 lists ${eff} lack-of-efficacy stop(s) among ${ct.total_trials} matched trials${nctDetail}, with 0 safety stops.`,
      });
    } else {
      checks.push({
        id: 'trial_failures',
        label: 'ClinicalTrials.gov stop history',
        status: 'pass',
        headline: `No safety or efficacy stops across ${ct.total_trials} matched trials`,
        detail: `ClinicalTrials.gov v2 records ${ct.total_trials} matched trial(s) (${ct.aging_specific_trials} direct aging/older-adult) with 0 safety and 0 efficacy stops.`,
      });
    }
  }

  // 5. Human essentiality, LOEUF & safety liabilities
  if (!clin) {
    checks.push({
      id: 'essentiality_constraint',
      label: 'Human essentiality, LOEUF & safety liabilities',
      status: 'unknown',
      headline: 'Human essentiality and safety data not mapped',
      detail: 'No Open Targets DepMap essentiality, gnomAD LOEUF or safety liability record is available.',
    });
  } else {
    const isEss = clin.is_essential;
    const loeuf = clin.gnomad_loeuf ?? null;
    const cancerDrv = Boolean(clin.is_cancer_driver);
    const safCnt = clin.safety_liability_count ?? 0;
    const safEvs = clin.safety_events ?? [];
    if (isEss === true || (loeuf !== null && loeuf < 0.25 && cancerDrv)) {
      const reasons: string[] = [];
      if (isEss === true) reasons.push('DepMap CRISPR essential in human cells');
      if (loeuf !== null && loeuf < 0.25 && cancerDrv) {
        reasons.push(`strongly LoF-constrained cancer driver (gnomAD LOEUF ${loeuf.toFixed(3)})`);
      } else if (loeuf !== null) {
        reasons.push(`gnomAD LOEUF ${loeuf.toFixed(3)}`);
      }
      if (safCnt > 0) reasons.push(`${safCnt} Open Targets safety flag(s): ${safEvs.slice(0, 3).join(', ')}`);
      checks.push({
        id: 'essentiality_constraint',
        label: 'Human essentiality, LOEUF & safety liabilities',
        status: 'fail',
        headline: 'Essential human gene or strongly constrained cancer driver',
        detail: `${sym} is flagged for ${reasons.join('; ')}.`,
      });
    } else if ((loeuf !== null && loeuf < 0.35) || cancerDrv || safCnt > 0) {
      const flags: string[] = [];
      if (loeuf !== null && loeuf < 0.35) flags.push(`strong LoF constraint (gnomAD LOEUF ${loeuf.toFixed(3)})`);
      if (cancerDrv) flags.push('human cancer driver (IntOGen)');
      if (safCnt > 0) flags.push(`${safCnt} Open Targets safety liability flag(s): ${safEvs.slice(0, 3).join(', ')}`);
      checks.push({
        id: 'essentiality_constraint',
        label: 'Human essentiality, LOEUF & safety liabilities',
        status: 'caution',
        headline: 'Constraint, cancer-driver or Open Targets safety flag',
        detail: `DepMap essentiality is ${isEss === false ? 'non-essential' : 'not assessed'}, but flagged for ${flags.join('; ')}.`,
      });
    } else if (isEss === false) {
      const loeufTxt = loeuf !== null ? `, gnomAD LOEUF ${loeuf.toFixed(3)}` : '';
      checks.push({
        id: 'essentiality_constraint',
        label: 'Human essentiality, LOEUF & safety liabilities',
        status: 'pass',
        headline: 'Non-essential in DepMap with clean Open Targets safety profile',
        detail: `DepMap non-essential${loeufTxt}, not a cancer driver and 0 Open Targets curated safety liabilities.`,
      });
    } else {
      checks.push({
        id: 'essentiality_constraint',
        label: 'Human essentiality, LOEUF & safety liabilities',
        status: 'unknown',
        headline: 'DepMap essentiality not assessed',
        detail: 'DepMap essentiality is not recorded and no LOEUF, cancer-driver or Open Targets safety flags were triggered.',
      });
    }
  }

  // 6. Single-cell toxicity exposure (HPA 26.0)
  const critValues = CRITICAL_CELL_TYPES.map(([cell_type, label]) => ({
    cell_type,
    label,
    ncpm: singleCellNcpm(prof, cell_type),
  }));
  if (!sc) {
    checks.push({
      id: 'single_cell_toxicity',
      label: 'Single-cell toxicity exposure (HPA 26.0)',
      status: 'unknown',
      headline: 'No HPA 26.0 single-cell expression record',
      detail: 'Not mapped in the Human Protein Atlas 26.0 155-cell-type atlas.',
    });
  } else {
    const peakCell = [...critValues].sort((a, b) => (b.ncpm - a.ncpm) || cmpAscii(a.cell_type, b.cell_type))[0];
    const allFourTxt = critValues.map(c => `${c.label.toLowerCase()} ${c.ncpm.toFixed(1)}`).join(', ');
    if (peakCell.ncpm >= 100) {
      checks.push({
        id: 'single_cell_toxicity',
        label: 'Single-cell toxicity exposure (HPA 26.0)',
        status: 'fail',
        headline: `High critical-cell exposure in ${peakCell.label.toLowerCase()} (${peakCell.ncpm.toFixed(1)} nCPM)`,
        detail: `Peak HPA 26.0 critical-cell expression is ${peakCell.ncpm.toFixed(1)} nCPM in ${peakCell.label.toLowerCase()} (${allFourTxt} nCPM).`,
      });
    } else if (peakCell.ncpm >= 25) {
      checks.push({
        id: 'single_cell_toxicity',
        label: 'Single-cell toxicity exposure (HPA 26.0)',
        status: 'caution',
        headline: `Moderate critical-cell exposure in ${peakCell.label.toLowerCase()} (${peakCell.ncpm.toFixed(1)} nCPM)`,
        detail: `Peak HPA 26.0 critical-cell expression is ${peakCell.ncpm.toFixed(1)} nCPM in ${peakCell.label.toLowerCase()} (${allFourTxt} nCPM).`,
      });
    } else {
      checks.push({
        id: 'single_cell_toxicity',
        label: 'Single-cell toxicity exposure (HPA 26.0)',
        status: 'pass',
        headline: `Low critical-cell baseline expression (peak ${peakCell.ncpm.toFixed(1)} nCPM)`,
        detail: `All four critical HPA 26.0 cell types are below 25 nCPM (${allFourTxt} nCPM).`,
      });
    }
  }

  // 7. AlphaFold v6 3D structural order
  if (!st) {
    checks.push({
      id: 'structural_druggability',
      label: 'AlphaFold v6 3D structural order',
      status: 'unknown',
      headline: 'No UniProt / AlphaFold v6 structure mapped',
      detail: 'Not mapped in UniProtKB Swiss-Prot / AlphaFold DB v6.',
    });
  } else {
    const sclass = st.structural_class;
    const plddt = st.mean_plddt;
    const dis = st.disordered_pct;
    const pdbs = st.pdb_count ?? 0;
    const metrics = (plddt != null && dis != null)
      ? `mean pLDDT ${plddt.toFixed(1)}, disordered ${(dis * 100).toFixed(1)}%, ${pdbs} PDB structures`
      : `${pdbs} PDB structures`;
    if (sclass === 'well_ordered') {
      checks.push({
        id: 'structural_druggability',
        label: 'AlphaFold v6 3D structural order',
        status: 'pass',
        headline: 'Well-ordered 3D structure',
        detail: `AlphaFold DB v6 classifies ${sym} as well ordered (${metrics}).`,
      });
    } else if (sclass === 'mixed_domain') {
      checks.push({
        id: 'structural_druggability',
        label: 'AlphaFold v6 3D structural order',
        status: 'caution',
        headline: 'Mixed ordered and disordered domains',
        detail: `AlphaFold DB v6 classifies ${sym} as mixed domain (${metrics}); target pocket design should focus on structured domains.`,
      });
    } else if (sclass === 'highly_disordered') {
      checks.push({
        id: 'structural_druggability',
        label: 'AlphaFold v6 3D structural order',
        status: 'fail',
        headline: 'Highly disordered protein (difficult small-molecule pocket)',
        detail: `AlphaFold DB v6 classifies ${sym} as highly disordered (${metrics}); conventional small-molecule pocket drugging is challenging.`,
      });
    } else {
      checks.push({
        id: 'structural_druggability',
        label: 'AlphaFold v6 3D structural order',
        status: 'unknown',
        headline: 'No AlphaFold v6 model classification',
        detail: `UniProt ${st.uniprot_id || 'n/a'} has no AlphaFold v6 structural order model (${metrics}).`,
      });
    }
  }

  // 8. Blood mRNA vs plasma protein concordance
  const conc = tx?.plasma_mrna_concordance ?? null;
  if (conc === 'discordant') {
    const bdir = (tx?.blood_direction ?? '').replaceAll('_', ' ');
    checks.push({
      id: 'compartment_concordance',
      label: 'Blood mRNA vs plasma protein concordance',
      status: 'caution',
      headline: 'Blood mRNA and circulating plasma protein age in opposite directions',
      detail: `Do not use whole-blood mRNA (${bdir}) as a PD proxy for circulating ${sym} plasma protein; measure circulating plasma protein directly.`,
    });
  } else if (conc === 'concordant_up' || conc === 'concordant_down') {
    checks.push({
      id: 'compartment_concordance',
      label: 'Blood mRNA vs plasma protein concordance',
      status: 'pass',
      headline: 'Whole-blood mRNA and plasma protein age concordantly',
      detail: `Peters 2015 whole-blood mRNA and Oh 2023 circulating plasma protein share the same aging direction (${conc.replaceAll('_', ' ')}).`,
    });
  } else {
    checks.push({
      id: 'compartment_concordance',
      label: 'Blood mRNA vs plasma protein concordance',
      status: 'unknown',
      headline: 'No paired blood mRNA vs plasma protein comparison',
      detail: 'Requires both replicated Peters 2015 whole-blood aging mRNA and Oh 2023 circulating plasma protein slope.',
    });
  }

  // 9. Non-human mouse KO viability (IMPC/MGI)
  if (!mko) {
    checks.push({
      id: 'mouse_ko_viability',
      label: 'Non-human mouse KO viability (IMPC/MGI)',
      status: 'unknown',
      headline: 'No non-human IMPC/MGI mouse knockout record',
      detail: 'No mammalian mouse knockout phenotype recorded in Open Targets IMPC/MGI (strictly non-human model data).',
    });
  } else if (mko.developmental_lethal === true) {
    checks.push({
      id: 'mouse_ko_viability',
      label: 'Non-human mouse KO viability (IMPC/MGI)',
      status: 'caution',
      headline: 'Non-human mouse knockout is developmentally lethal',
      detail: `IMPC/MGI records developmental lethality across ${mko.model_count} non-human mouse model(s); use adult inducible/conditional knockdown or pharmacology.`,
    });
  } else if (mko.lifespan_extended) {
    const phenos = (mko.aging_lifespan_phenotypes ?? []).slice(0, 3).join(', ');
    checks.push({
      id: 'mouse_ko_viability',
      label: 'Non-human mouse KO viability (IMPC/MGI)',
      status: 'pass',
      headline: 'Non-human mouse knockout is viable with extended lifespan',
      detail: `IMPC/MGI records viable non-human adult knockout with extended lifespan (${phenos}). Keep non-human mouse models separate from human genetics.`,
    });
  } else {
    checks.push({
      id: 'mouse_ko_viability',
      label: 'Non-human mouse KO viability (IMPC/MGI)',
      status: 'pass',
      headline: 'Non-human mouse knockout is viable',
      detail: `IMPC/MGI records viable non-human adult knockout (${mko.phenotype_count} phenotypes across ${mko.model_count} models). Keep non-human mouse models separate from human genetics.`,
    });
  }

  // 10. SIGNOR feedback loops & NIA ITP context
  const casc = computeCausalCascade(cross, { gene: sym, action: normAction, depth: 2 });
  const totalReached = 'error' in casc ? 0 : casc.summary.total_reached;
  const negLoops = 'error' in casc
    ? []
    : casc.feedback_loops
        .filter(lp => lp.loop_type === 'negative')
        .map(lp => lp.nodes)
        .sort((a, b) => (a.length - b.length) || cmpAscii(a.join('>'), b.join('>')));
  const linkedChems = (cross.chemical_modulators ?? []).filter(c => c.gene_id === gid);
  const itpVerdicts = [...new Set(
    linkedChems
      .map(c => c.drugage?.itp_verdict)
      .filter((v): v is NonNullable<typeof v> => Boolean(v)),
  )].sort(cmpAscii);
  const hasNegItp = itpVerdicts.some(v => v === 'non_significant' || v === 'decreased');
  const hasPosItp = itpVerdicts.some(v => v === 'positive' || v === 'sex_dimorphic');
  const causalOut = prof.causal_out ?? 0;

  if (negLoops.length > 0 || hasNegItp) {
    const notes: string[] = [];
    if (negLoops.length > 0) {
      const ex = negLoops[0].join(' -> ');
      const plural = negLoops.length !== 1 ? 's' : '';
      notes.push(`${negLoops.length} negative SIGNOR feedback loop${plural} (e.g. ${ex})`);
    }
    if (hasNegItp) {
      notes.push(`non-human NIA ITP mouse verdict: ${itpVerdicts.map(v => v.replaceAll('_', ' ')).join(', ')}`);
    }
    checks.push({
      id: 'signaling_rebound',
      label: 'SIGNOR feedback loops & NIA ITP context',
      status: 'caution',
      headline: negLoops.length > 0
        ? `${negLoops.length} negative SIGNOR feedback loop${negLoops.length !== 1 ? 's' : ''} detected`
        : 'Linked compound non-significant or decreased in non-human NIA ITP',
      detail: `2-hop SIGNOR cascade reaches ${totalReached} aging genes with ${notes.join('; ')}. Consider orthogonal combination partners to counter rebound.`,
    });
  } else if (causalOut > 0 || hasPosItp) {
    const itpNote = hasPosItp
      ? ` Linked non-human NIA ITP verdict: ${itpVerdicts.map(v => v.replaceAll('_', ' ')).join(', ')}.`
      : '';
    checks.push({
      id: 'signaling_rebound',
      label: 'SIGNOR feedback loops & NIA ITP context',
      status: 'pass',
      headline: 'No negative SIGNOR feedback loops detected',
      detail: `2-hop SIGNOR 4.0 cascade reaches ${totalReached} downstream aging genes with 0 negative feedback loops returning to ${sym}.${itpNote}`,
    });
  } else if (linkedChems.length > 0) {
    checks.push({
      id: 'signaling_rebound',
      label: 'SIGNOR feedback loops & NIA ITP context',
      status: 'pass',
      headline: 'SIGNOR modulator recorded with 0 negative feedback loops',
      detail: `${linkedChems.length} curated SIGNOR modulator(s) linked to ${sym} and 0 negative feedback loops detected.`,
    });
  } else {
    checks.push({
      id: 'signaling_rebound',
      label: 'SIGNOR feedback loops & NIA ITP context',
      status: 'unknown',
      headline: 'No outgoing SIGNOR causal edges or modulators mapped',
      detail: `${sym} has 0 outgoing SIGNOR 4.0 causal edges and no linked SIGNOR/NIA ITP chemical modulators in this snapshot.`,
    });
  }

  const counts = {
    pass: checks.filter(c => c.status === 'pass').length,
    caution: checks.filter(c => c.status === 'caution').length,
    fail: checks.filter(c => c.status === 'fail').length,
    unknown: checks.filter(c => c.status === 'unknown').length,
  };
  const verdict: StressVerdict = counts.fail >= 2
    ? 'high_risk'
    : (counts.fail === 1 || counts.caution >= 3)
      ? 'caution'
      : 'ready';
  const verb = normAction === 'inhibit' ? 'inhibiting' : 'activating';
  const verdictPhrase = verdict === 'ready'
    ? 'Translational readiness clear'
    : verdict === 'caution'
      ? 'Proceed with targeted de-risking'
      : 'High translational risk';
  const summary = `${verdictPhrase} for ${verb} ${sym}: ${counts.pass} pass, ${counts.caution} caution, ${counts.fail} fail, ${counts.unknown} unmeasured across 10 checks.`;

  // Wet-Lab & Phase 1/2 Trial Blueprint
  const wantPol = normAction === 'inhibit' ? 'inhibits' : 'activates';
  const repurposingDrugs: StressTestBlueprint['recommended_repurposing_drugs'] = [];
  for (const d of cross.clinical_drugs ?? []) {
    if (!d.non_oncology) continue;
    const matchedT = d.targets.find(t => t.gene_id === gid && t.polarity === wantPol);
    if (matchedT) {
      repurposingDrugs.push({
        compound: d.compound,
        chembl_id: d.chembl_id,
        max_stage: d.max_stage,
        action_type: matchedT.action_type,
        non_oncology: true,
      });
      if (repurposingDrugs.length >= 5) break;
    }
  }

  const downstreamPlasma: StressTestBlueprint['human_pd_biomarkers']['downstream_counter_aging_plasma'] = [];
  if (!('error' in casc)) {
    for (const r of casc.affected) {
      const pd = r.plasma_direction;
      const stPred = r.predicted_state;
      if ((pd === 'increases' && stPred === 'decreased') || (pd === 'decreases' && stPred === 'increased')) {
        downstreamPlasma.push({
          symbol: r.symbol,
          predicted_state: stPred,
          plasma_direction: pd,
          organ_clock: r.plasma_organ_clock ?? null,
          protage: Boolean(r.plasma_protage),
        });
      }
    }
    downstreamPlasma.sort((a, b) =>
      Number(!a.protage) - Number(!b.protage)
      || Number(a.organ_clock === null) - Number(b.organ_clock === null)
      || cmpAscii(a.symbol, b.symbol),
    );
  }

  const compartmentWarning = (tx && tx.plasma_mrna_concordance === 'discordant')
    ? `Blood mRNA (${(tx.blood_direction ?? '').replaceAll('_', ' ')}) and circulating plasma protein age in opposite directions for ${sym}; measure plasma protein directly instead of using whole-blood mRNA as a PD proxy.`
    : null;

  const mouseStrategy = !mko
    ? 'No non-human IMPC/MGI mouse knockout record; verify target conservation and tolerability in pilot adult mouse studies before chronic testing.'
    : mko.developmental_lethal === true
      ? 'Non-human IMPC/MGI mouse knockout is developmentally lethal; use adult-onset inducible/conditional knockdown (e.g., tamoxifen-Cre) or selective pharmacology instead of constitutive KO.'
      : mko.lifespan_extended
        ? 'Non-human IMPC/MGI mouse knockout is viable with extended lifespan recorded; both constitutive knockout and adult pharmacological dosing are tractable preclinical validation routes.'
        : 'Non-human IMPC/MGI mouse knockout is viable; adult pharmacological dosing or knockout validation is feasible without constitutive developmental lethality.';

  const sexDimorphicNote = (ukb && ukb.sex_dimorphic && ukb.age_sex_beta != null && ukb.age_sex_log10p != null)
    ? `UKB-PPP N=54,219 records significant human Age*Sex plasma dimorphism for ${sym} (beta=${ukb.age_sex_beta >= 0 ? '+' : ''}${ukb.age_sex_beta.toFixed(4)}, -log10P=${ukb.age_sex_log10p.toFixed(1)}); stratify Phase 1/2 enrollment and PD readouts by biological sex.`
    : null;
  const ta = prof.tissue_aging;
  const crossOrganDiscordanceNote = ta?.discordant
    ? `GTEx v8 age-decade DEGs show opposite chronological aging directions across human organs for ${sym} (up with age in ${ta.up_organs.join(', ')}; down with age in ${ta.down_organs.join(', ')}); prefer organ-selective delivery or monitor opposing-organ biomarkers.`
    : null;
  const hiv = prof.human_interventions;
  const ivParts: string[] = [];
  if (hiv?.metamex) {
    const mods = hiv.metamex.modalities ?? {};
    const labels: [string, string][] = [
      ['tr', 'Resistance training'],
      ['ta', 'Endurance training'],
      ['in', 'Physical inactivity'],
      ['aa', 'Acute aerobic'],
      ['ar', 'Acute resistance'],
    ];
    const sigTxts = labels
      .filter(([k]) => Boolean(mods[k]))
      .slice(0, 3)
      .map(([k, lbl]) => `${lbl} ${mods[k].logfc >= 0 ? '+' : ''}${mods[k].logfc.toFixed(2)} (FDR ${mods[k].fdr < 0.001 ? mods[k].fdr.toExponential(1) : mods[k].fdr.toFixed(3)})`);
    if (sigTxts.length) {
      const rel = hiv.metamex.aging_relation ? ` [${hiv.metamex.aging_relation.replaceAll('_', ' ')} vs GTEx muscle aging]` : '';
      ivParts.push(`MetaMEx human skeletal muscle: ${sigTxts.join(', ')}${rel}`);
    }
  }
  if (hiv?.mptr_state) {
    const mptrMap: Record<string, string> = {
      temp_down: 'temporarily downregulated during OSKM transient reprogramming',
      temp_up: 'temporarily upregulated during OSKM transient reprogramming',
      persistent: 'persistently expressed somatic-identity gene during OSKM reprogramming',
    };
    ivParts.push(`Gill 2022 eLife: ${mptrMap[hiv.mptr_state] ?? hiv.mptr_state}`);
  }
  const humanInterventionNote = ivParts.length ? `${ivParts.join('; ')}.` : null;
  const sp = prof.senepy;
  const senepyNote = sp
    ? `SenePy 2025 in-vivo human scRNA-seq: senescent in ${sp.cell_type_count} primary human cell types across ${sp.tissue_count} tissues (${sp.tissues.slice(0, 5).join(', ')})${sp.universal_human && sp.universal_qval != null ? ` [Universal Human SenePy q=${sp.universal_qval.toExponential(2)}]` : ''}${sp.hippocampus_senescent ? ' [includes human hippocampus]' : ''}.`
    : null;
  const sic = prof.sc_immune_clock;
  const scImmuneClockNote = sic
    ? `Li 2025 Nature Aging single-cell immune clock: ${sic.direction.replaceAll('_', ' ')} across ${sic.lineage_count} human immune lineage(s) (${Object.entries(sic.weights).map(([k, v]) => `${k} ${v >= 0 ? '+' : ''}${v.toFixed(2)}`).join(', ')}).`
    : null;
  const aw = prof.aging_wave;
  let agingWaveNote: string | null = null;
  if (aw) {
    const waveMap: Record<string, string> = {
      both_44_and_60: 'both Age ~44 (Crest 1) and Age ~60 (Crest 2) nonlinear waves',
      crest_44_only: 'Age ~44 mid-life nonlinear wave (Crest 1 only)',
      crest_60_only: 'Age ~60 late-life nonlinear wave (Crest 2 only)',
      clustered_only: 'longitudinal nonlinear trajectory cluster',
    };
    const patMap: Record<string, string> = {
      rapid_rise_60: 'rapid rise after age ~55-60',
      rapid_drop_60: 'rapid drop after age ~60',
      rise_to_50_decline_56: 'rise to age 50 then decline to 56',
    };
    const wLbl = waveMap[aw.wave_class] ?? aw.wave_class;
    const pLbl = patMap[aw.trajectory_pattern] ?? '';
    const clTxt = `${aw.primary_cluster != null ? `Cluster ${aw.primary_cluster}` : 'Crest pathway'}${pLbl ? ` (${pLbl})` : ''}`;
    agingWaveNote = `Shen 2024 Nature Aging: ${wLbl}; ${clTxt}.`;
  }
  const cp = prof.centenarian_proteome;
  let centenarianNote: string | null = null;
  if (cp) {
    const cMap: Record<string, string> = {
      youth_preserved: 'youth-preserved in 100+y centenarians vs. hospitalized 80-90y geriatric patients',
      shared_geriatric_aging: 'shared chronological aging shift in both 80-90y geriatric and 100+y centenarians',
      centenarian_extreme: 'further shifted in 100+y centenarians beyond 80-90y geriatric levels',
      centenarian_only: 'centenarian-specific plasma shift',
      age_invariant: 'age-invariant across healthy, geriatric, and centenarian cohorts',
    };
    const cLbl = cMap[cp.centenarian_class] ?? cp.centenarian_class;
    const f2 = (n: number) => `${n >= 0 ? '+' : ''}${n.toFixed(2)}`;
    const repTxt = cp.replicated_3sites ? ' [replicated across 3 sites]' : '';
    centenarianNote = `SWISS100 centenarian plasma proteome (Delhaes 2026 Aging Cell): ${cLbl} (Geriatric vs Healthy ${f2(cp.gh_log2fc)}, Centenarian vs Healthy ${f2(cp.ch_log2fc)}, Centenarian vs Geriatric ${f2(cp.cg_log2fc)} log2FC)${repTxt}.`;
  }
  const ch = prof.chip;
  let chipNote: string | null = null;
  if (ch) {
    const parts: string[] = [];
    if (ch.somatic_carriers > 0) {
      const vafTxt = ch.median_vaf != null ? ` (median VAF ${ch.median_vaf.toFixed(2)})` : '';
      parts.push(`somatic CHIP driver in ${ch.somatic_carriers.toLocaleString('en-US')} UKB carriers${vafTxt}`);
    }
    if (ch.magma_gw_sig && ch.magma_p != null) {
      parts.push(`genome-wide germline CHIP susceptibility (${ch.magma_trait}, MAGMA p=${fmtExp2(ch.magma_p)})`);
    } else if (ch.st31_prioritized) {
      parts.push('multi-method prioritized germline CHIP locus (ST31)');
    } else if (ch.smr_p != null) {
      parts.push(`suggestive CHIP SMR (${ch.smr_trait}, p=${fmtExp2(ch.smr_p)})`);
    } else if (ch.magma_p != null) {
      parts.push(`suggestive germline CHIP MAGMA (${ch.magma_trait}, p=${fmtExp2(ch.magma_p)})`);
    }
    chipNote = `Kar 2022 Nature Genetics clonal hematopoiesis (UKB N=200,453): ${parts.join('; ')}; screen older trial participants for somatic CHIP clone expansion if modulating this pathway.`;
  }
  const mac = prof.multi_ancestry_clock;
  let multiAncestryClockNote: string | null = null;
  if (mac && (mac.in_organ_clock || mac.in_organismal_clock)) {
    const mcParts: string[] = [];
    if (mac.clock_organs.length) mcParts.push(`organ-specific clock (${mac.clock_organs.join(', ')})`);
    if (mac.in_organismal_clock) mcParts.push('organismal plasma clock');
    const pc1Txt = (mac.pc1_ukb != null && mac.pc1_ckb != null && mac.pc1_nhs != null)
      ? `; cross-ancestry ${mac.pc1_organ} PC1 |loading| UKB=${Math.abs(mac.pc1_ukb).toFixed(2)}, CKB=${Math.abs(mac.pc1_ckb).toFixed(2)}, NHS=${Math.abs(mac.pc1_nhs).toFixed(2)}`
      : '';
    multiAncestryClockNote = `Wang 2026 Nature Aging multi-ancestry plasma clocks (N=48,393 across UKB, CKB, NHS): ${mcParts.join(' and ')}${pc1Txt}.`;
  }
  const tg = prof.telomere_genetics;
  let telomereNote: string | null = null;
  if (tg) {
    const tgParts: string[] = [];
    if ((tg.rare_lof_sig === 'bonferroni' || tg.rare_lof_sig === 'nominal') && tg.rare_lof_beta != null && tg.rare_lof_p != null) {
      const sigLbl = tg.rare_lof_sig === 'bonferroni' ? 'Bonferroni-significant' : 'nominal';
      tgParts.push(
        `${sigLbl} UKB N=200k rare-LoF burden (${tg.rare_lof_beta >= 0 ? '+' : ''}${tg.rare_lof_beta.toFixed(3)} SD LTL, p=${fmtExp2(tg.rare_lof_p)}, ${tg.rare_lof_carriers} carriers)`,
      );
    }
    if (tg.causal_prioritized) tgParts.push('fine-mapped causal LTL locus');
    else if (tg.gwas_sentinel) tgParts.push('genome-wide LTL sentinel locus');
    if (tg.eqtl_strong_tissues > 0) tgParts.push(`strong eQTL coloc in ${tg.eqtl_strong_tissues} tissues`);
    const pleioWarn = tg.pleiotropy_flag === 'cancer_lengthening_risk'
      ? ' Inhibiting mimics telomere-lengthening human LoF; monitor proliferative cancer/CHIP pleiotropy (Codd 2021 N=437k MR +1 SD LTL: sarcoma OR 2.52, thyroid OR 2.39, kidney OR 2.12, leukaemia OR 1.86, melanoma OR 1.56).'
      : tg.pleiotropy_flag === 'attrition_cad_fibrosis_risk'
        ? ' Inhibiting mimics telomere-shortening human LoF; monitor telomere attrition, coronary artery disease (MR OR 0.87 per +1 SD LTL) and cirrhosis/fibrosis risk (MR OR 0.79 per +1 SD LTL).'
        : ' Track leukocyte telomere length (LTL) as a human pharmacodynamic/safety biomarker.';
    telomereNote = `Codd 2021 Nature Genetics telomere genetics (UKB N=472,174): ${tgParts.join('; ')}.${pleioWarn}`;
  }
  const msc = prof.muscle_sc;
  let muscleScNote: string | null = null;
  if (msc) {
    const compTxt = Object.entries(msc.compartments || {}).map(([k, v]) => `${k} (${v})`).join(', ');
    const nmjTxt = msc.nmj_changed ? '; includes NMJ/MTJ/Schwann aging shift' : '';
    const topTxt = (msc.top_celltypes || []).slice(0, 3).join('; ');
    muscleScNote = `Kedlian 2024 Nature Aging human skeletal muscle single-cell atlas (${msc.n_sc_celltypes} scRNA, ${msc.n_sn_celltypes} snRNA cell types): ${compTxt}${nmjTxt} (top: ${topTxt}).`;
  }
  const ss = prof.sasp_secretome;
  let saspSecretomeNote: string | null = null;
  if (ss) {
    const clsMap: Record<string, string> = {
      core_soluble_sasp: 'core soluble SASP secreted across all 3 fibroblast inducers (IR, RAS, ATV)',
      exosome_sasp: 'exosome SASP cargo upregulated',
      inducer_specific_sasp: 'inducer-specific secreted SASP protein',
      senescence_depleted: 'depleted in senescent secretome',
    };
    const clsLbl = clsMap[ss.sasp_class] ?? ss.sasp_class;
    const upTxt = ss.max_up_log2fc != null ? `; max log2FC ${ss.max_up_log2fc >= 0 ? '+' : ''}${ss.max_up_log2fc.toFixed(2)}` : '';
    const condTxt = ss.conditions_up.length ? ` (${ss.conditions_up.join(', ')})` : '';
    saspSecretomeNote = `Basisty 2020 SASP Atlas proteomics (PLOS Biology, CC0 1.0): ${clsLbl} (${ss.n_up_conditions} up / ${ss.n_down_conditions} down of ${ss.n_sig_conditions} significant conditions${condTxt}${upTxt}).`;
  }
  const bs = prof.brain_seaad;
  let brainSeaAdNote: string | null = null;
  if (bs) {
    const bParts: string[] = [];
    if (bs.sst_enrichment != null && bs.pvalb_enrichment != null) {
      const fS = `${bs.sst_enrichment >= 0 ? '+' : ''}${bs.sst_enrichment.toFixed(2)}`;
      const fP = `${bs.pvalb_enrichment >= 0 ? '+' : ''}${bs.pvalb_enrichment.toFixed(2)}`;
      bParts.push(`${bs.neuron_vulnerability.replaceAll('_', ' ')} (Sst ${fS}, Pvalb ${fP})`);
    }
    if (bs.pathology_modules.length) bParts.push(`modules: ${bs.pathology_modules.join(', ')}`);
    brainSeaAdNote = `SEA-AD human cortical atlas (Gabitto 2024 Nature Neuroscience, CC BY 4.0): ${bParts.join('; ')}.`;
  }
  const hsc = prof.heart_sc;
  const adsc = prof.adipose_sc;
  const sksc = prof.skin_sc;
  const scOrgs = prof.sc_organs ?? [];
  const scOrgN = prof.sc_organ_count ?? scOrgs.length;
  const oscParts: string[] = [];
  if (scOrgN >= 2) {
    oscParts.push(`Multi-organ single-cell aging (${scOrgN}/6 organs: ${scOrgs.join(', ')})`);
  }
  if (hsc) {
    const hLbls: string[] = [];
    if (hsc.cardiomyocyte_dir) hLbls.push('cardiomyocyte');
    if (hsc.fibroblast_dir) hLbls.push('fibroblast');
    if (hsc.vascular_dir) hLbls.push('vascular');
    if (hsc.immune_dir) hLbls.push('immune');
    if (hsc.in_snatac_motif) hLbls.push('snATAC motif');
    const hTxt = hLbls.length ? hLbls.join('/') : 'cardiac cell types';
    oscParts.push(`Heart (Read 2024): ${hTxt} (${hsc.consensus_direction || 'mixed'})`);
  }
  if (adsc) {
    const aCts = Object.keys(adsc.celltypes_detail ?? {}).slice(0, 3).join('/') || 'adipose clusters';
    const whr = adsc.whr_correlated ? ', WHR-correlated' : '';
    oscParts.push(`Adipose (Whytock 2024): ${aCts} (${adsc.consensus_direction || 'mixed'}${whr})`);
  }
  if (sksc) {
    const sCts = Object.keys(sksc.subpops_detail ?? {}).slice(0, 3).join('/') || 'dermal fibroblasts';
    oscParts.push(`Skin (Sole-Boldo 2020): ${sCts} (${sksc.consensus_direction || 'mixed'})`);
  }
  const organScNote = oscParts.length ? `${oscParts.join('; ')}.` : null;
  const da = prof.dna_arch;
  const locSum = prof.dna_locus_summary;
  const mt = prof.mtdna_genetics;
  const stis = prof.somatic_tissue;
  const panSom = prof.pan_tissue_somatic ?? [];
  const trep = prof.transient_reprogramming;
  const mevo = prof.mammal_evolution;
  const dnaParts: string[] = [];
  if (da) {
    const fitMap: Record<string, string> = {
      single_aav: 'fits single AAV (<=3.3 kb)',
      tight_single_aav: 'tight single AAV (3.3-4.0 kb)',
      dual_aav_or_mrna: 'dual AAV or LNP-mRNA (4.0-7.5 kb)',
      crispr_only: 'too large for AAV (>7.5 kb, CRISPRa/i)',
      ncrna_compact: 'compact non-coding RNA',
    };
    const fitLbl = fitMap[da.aav_fit] ?? (da.aav_fit || 'mapped');
    const cdsTxt = da.cds_bp != null ? `${da.cds_bp.toLocaleString('en-US')} bp CDS` : 'ncRNA';
    const chrTxt = da.chromosome ? `chr${da.chromosome}` : 'GRCh38';
    dnaParts.push(`${chrTxt} (${cdsTxt}, ${fitLbl})`);
    if (da.dna_crews.length) {
      dnaParts.push(`crews: ${da.dna_crews.slice(0, 3).map(c => c.replaceAll('_', ' ')).join(', ')}`);
    }
    if (da.progeroid_syndromes.length) {
      dnaParts.push(`ClinVar progeroid/DNA-instability: ${da.progeroid_syndromes[0]}`);
    }
  }
  if (locSum && locSum.clinvar_path_total > 0) {
    dnaParts.push(
      `ClinVar GRCh38 pathogenic: ${locSum.clinvar_path_total.toLocaleString('en-US')} `
      + `(${locSum.clinvar_abe} ABE, ${locSum.clinvar_cbe} CBE, ${locSum.clinvar_prime} prime/indel)`,
    );
  }
  if (locSum && locSum.promoter_cpgs > 0) {
    dnaParts.push(`promoter aging CpGs (+-2 kb TSS): ${locSum.promoter_cpgs}`);
  }
  if (mt) {
    dnaParts.push(`mtDNA nuclear control (UKB): ${(mt.mtdna_effect || '').replaceAll('_', ' ')}`);
  }
  if (panSom.length >= 2) {
    const tLbls = panSom.map(x => (x.tissue_label || x.tissue).split(' (')[0].toLowerCase()).join(', ');
    dnaParts.push(`pan-tissue normal somatic clones (${panSom.length} tissues: ${tLbls})`);
  } else if (stis) {
    dnaParts.push(`normal aging stomach somatic mutations (Coorens 2025): ${stis.somatic_mut_count} muts in ${stis.donor_count} donor(s)`);
  } else if (panSom.length === 1) {
    const x = panSom[0];
    dnaParts.push(`normal ${(x.tissue_label || x.tissue).toLowerCase()} somatic selection (${x.study})`);
  }
  if (trep) {
    dnaParts.push(`transient OSKMLN cell reset (Sarkar 2020): ${trep.cell_types.join(', ')} (${trep.reprog_direction})`);
  }
  if (mevo) {
    dnaParts.push(`61-mammal longevity evolution [non-human comparative] (Kowalczyk 2020): ${(mevo.evolution_class || '').replaceAll('_', ' ')}`);
  }
  const dnaGenomeNote = dnaParts.length ? `${dnaParts.join('; ')}.` : null;
  const ukbCisInstrument = (ukb && ukb.has_cis_pqtl && ukb.cis_pqtl_log10p != null)
    ? (ukb.cis_pqtl_rsid || `cis-pQTL (-log10P=${ukb.cis_pqtl_log10p.toFixed(1)})`)
    : null;
  const empiricalCrispri = ps
    ? {
        primary_cell_line: ps.primary_cell_line,
        has_rpe1_non_cancer: Boolean(ps.has_rpe1_non_cancer),
        de_gene_count: ps.de_gene_count,
        aging_genes_shifted: ps.aging_genes_shifted,
        senmayo_down: ps.senmayo_down,
        senmayo_up: ps.senmayo_up,
        signor_concordant: ps.signor_concordant,
        signor_tested: ps.signor_tested,
        sasp_induction_caution: normAction === 'inhibit' && (ps.senmayo_up - ps.senmayo_down) >= 3,
      }
    : null;

  const blueprint: StressTestBlueprint = {
    recommended_repurposing_drugs: repurposingDrugs,
    wet_lab_chemical_probes: (clin?.hq_probes ?? []).slice(0, 5),
    primary_assay_cell_types: (sc?.top_cells ?? []).slice(0, 3).map(c => ({
      cell: c.cell,
      ncpm: Math.round(Number(c.ncpm) * 10) / 10,
    })),
    toxicity_monitor_cells: critValues
      .filter(c => c.ncpm >= 15)
      .sort((a, b) => (b.ncpm - a.ncpm) || cmpAscii(a.cell_type, b.cell_type)),
    human_pd_biomarkers: {
      direct_plasma: pb
        ? { direction: pb.direction, organ_clock: pb.organ_clock ?? null, protage: Boolean(pb.protage) }
        : null,
      direct_dnam_mortality_cpgs: ep?.mortality_cpgs ?? 0,
      direct_dnam_clocks: {
        horvath_cpgs: ep?.horvath_cpgs?.length ?? 0,
        cage_clock_count: ep?.cage_clock_count ?? 0,
      },
      downstream_counter_aging_plasma: downstreamPlasma.slice(0, 6),
    },
    compartment_warning: compartmentWarning,
    sex_dimorphic_note: sexDimorphicNote,
    cross_organ_discordance_note: crossOrganDiscordanceNote,
    human_intervention_note: humanInterventionNote,
    senepy_note: senepyNote,
    sc_immune_clock_note: scImmuneClockNote,
    aging_wave_note: agingWaveNote,
    centenarian_note: centenarianNote,
    chip_note: chipNote,
    multi_ancestry_clock_note: multiAncestryClockNote,
    telomere_note: telomereNote,
    muscle_sc_note: muscleScNote,
    sasp_secretome_note: saspSecretomeNote,
    brain_seaad_note: brainSeaAdNote,
    organ_sc_note: organScNote,
    dna_genome_note: dnaGenomeNote,
    ukb_cis_pqtl_instrument: ukbCisInstrument,
    empirical_crispri: empiricalCrispri,
    preclinical_mouse_strategy: mouseStrategy,
    rebound_loop_count: negLoops.length,
  };

  return {
    gene: sym,
    id: gid,
    entrez,
    action: normAction,
    verdict,
    counts,
    summary,
    checks,
    blueprint,
  };
}
