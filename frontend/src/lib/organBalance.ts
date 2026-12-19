import type { CompactDrugPv, CrossSourceIndex, DrugBbbProfile, DrugSenolyticProfile, ExerciseConcordance, GeneProfile } from './api';
import { canonicalCompoundKey, compactDrugPv, lookupDrugBbb, lookupDrugPv, lookupDrugSenolytic, sharedFaersEvents, sharedPkGenes } from './enrichment';

export const BALANCE_ORGANS = [
  'brain',
  'heart',
  'vascular',
  'lung',
  'liver',
  'kidney',
  'muscle',
  'adipose',
  'immune',
  'skin',
] as const;

export type BalanceOrganKey = (typeof BALANCE_ORGANS)[number];

const CRITICAL_HPA_CELLS: readonly [string, string][] = [
  ['platelets', 'Platelets'],
  ['cardiomyocytes', 'Cardiomyocytes'],
  ['brain_neurons', 'Brain neurons'],
  ['hepatocytes', 'Hepatocytes'],
];

const STAGE_RANK: Record<string, number> = {
  APPROVAL: 5,
  PHASE_4: 4,
  PHASE_3: 3,
  PHASE_2_3: 2,
  PHASE_2: 2,
  PHASE_1_2: 1,
  PHASE_1: 1,
};

export interface OrganBalanceDrugRow {
  compound_key: string;
  compound: string;
  lincs_name: string;
  catalog_sources: string[];
  is_clinical: boolean;
  max_stage: string | null;
  non_oncology: boolean;
  indication_scope: string;
  targets: string[];
  safety_risk: 'low' | 'moderate' | 'high';
  safety_flags: string[];
  pv: CompactDrugPv | null;
  bbb?: DrugBbbProfile | null;
  senolytic?: DrugSenolyticProfile | null;
  exercise_concordance?: ExerciseConcordance | null;
  senmayo_down: number;
  senmayo_up: number;
  senmayo_net: number;
  organ_scores: Record<BalanceOrganKey, number>;
  reverses_organs: string[];
  aggravates_organs: string[];
  reversed_count: number;
  aggravated_count: number;
  total_organ_net: number;
}

export interface OrganBalancePartnerHit {
  partner: OrganBalanceDrugRow;
  rescued_organs: string[];
  combined_scores: Record<BalanceOrganKey, number>;
  combined_reverses: string[];
  combined_aggravates: string[];
  combined_net: number;
  aggravated_reduction: number;
  overlapping_tissues: string[];
  shared_faers_events: string[];
  shared_pk_genes: string[];
  combo_safety_risk: 'low' | 'moderate' | 'high';
}

export interface OrganBalanceSummary {
  total_compounds: number;
  clinical_compounds: number;
  non_oncology_compounds: number;
  cross_organ_tradeoffs: number;
  zero_aggravation_broad: number;
  zero_aggravation_clinical: number;
  exercise_mimetics: number;
  disuse_mimetics: number;
  bbb_plus: number;
  bbb_minus: number;
  senolytics_peer_reviewed: number;
  senolytics_patent: number;
}

export interface OrganBalanceResult {
  mode: 'single_audit' | 'partner_balance';
  summary: OrganBalanceSummary;
  anchor: OrganBalanceDrugRow | null;
  rows: OrganBalanceDrugRow[];
  partners: OrganBalancePartnerHit[];
  matched: number;
}

export type RegimenGoal = 'whole_body' | 'brain_cns' | 'senomorphic';

export interface OptimalRegimenHit {
  drug_a: OrganBalanceDrugRow;
  drug_b: OrganBalanceDrugRow;
  combined_scores: Record<BalanceOrganKey, number>;
  combined_reverses: string[];
  combined_aggravates: string[];
  combined_net: number;
  combined_senmayo_net: number;
  bbb_brain_covered: boolean;
  three_pillar_clean: boolean;
}

export interface OptimalRegimensResult {
  goal: RegimenGoal;
  approved_only: boolean;
  non_oncology_only: boolean;
  exclude_boxed_or_withdrawn: boolean;
  eligible_clinical_drugs: number;
  total_clean_pairs: number;
  regimens: OptimalRegimenHit[];
}

interface InternalMeta {
  non_oncology: boolean;
  indication_scope: string;
  targets: { gene_id: string; symbol: string; polarity: string }[];
  safety_risk: 'low' | 'moderate' | 'high';
  safety_flags: string[];
  cell_peaks: Record<string, number>;
  target_ids: Set<string>;
}

function buildCompoundMeta(cross: CrossSourceIndex): Map<string, InternalMeta> {
  const profById = new Map<string, GeneProfile>(
    Object.values(cross.gene_profiles).map(p => [p.id, p]),
  );
  const meta = new Map<string, InternalMeta>();

  for (const cd of cross.clinical_drugs ?? []) {
    const key = canonicalCompoundKey(cd.compound);
    const existing = meta.get(key);
    const targets = (cd.targets ?? []).map(t => ({
      gene_id: t.gene_id,
      symbol: t.symbol,
      polarity: t.polarity ?? 'unknown',
    }));
    if (!existing) {
      meta.set(key, {
        non_oncology: Boolean(cd.non_oncology),
        indication_scope: cd.indication_scope || 'unspecified',
        targets,
        safety_risk: 'low',
        safety_flags: [],
        cell_peaks: {},
        target_ids: new Set(),
      });
    } else {
      if (cd.non_oncology) {
        existing.non_oncology = true;
        if (existing.indication_scope !== 'non_oncology_approved' && existing.indication_scope !== 'non_oncology_clinical') {
          existing.indication_scope = cd.indication_scope || existing.indication_scope;
        }
      }
      const seen = new Set(existing.targets.map(t => `${t.gene_id}|${t.polarity}`));
      for (const t of targets) {
        const k = `${t.gene_id}|${t.polarity}`;
        if (!seen.has(k)) {
          seen.add(k);
          existing.targets.push(t);
        }
      }
    }
  }

  for (const cm of cross.chemical_modulators ?? []) {
    const key = canonicalCompoundKey(cm.compound);
    let rec = meta.get(key);
    if (!rec) {
      rec = {
        non_oncology: false,
        indication_scope: 'preclinical',
        targets: [],
        safety_risk: 'low',
        safety_flags: [],
        cell_peaks: {},
        target_ids: new Set(),
      };
      meta.set(key, rec);
    }
    if (!rec.targets.some(t => t.gene_id === cm.gene_id && t.polarity === cm.polarity)) {
      rec.targets.push({ gene_id: cm.gene_id, symbol: cm.gene, polarity: cm.polarity });
    }
  }

  for (const rec of meta.values()) {
    const highFlags: string[] = [];
    const modFlags: string[] = [];
    const peaks: Record<string, number> = {};
    for (const [ck] of CRITICAL_HPA_CELLS) peaks[ck] = 0;

    for (const t of rec.targets) {
      rec.target_ids.add(t.gene_id);
      const prof = profById.get(t.gene_id);
      if (!prof) continue;
      for (const [ckey, clabel] of CRITICAL_HPA_CELLS) {
        const val = Number(prof.single_cell?.cells?.[ckey] ?? 0);
        if (val > peaks[ckey]) peaks[ckey] = val;
        if (val >= 50) highFlags.push(`${clabel} ${Math.round(val)} nCPM (${prof.symbol})`);
        else if (val >= 15) modFlags.push(`${clabel} ${Math.round(val)} nCPM (${prof.symbol})`);
      }
      if ((prof.clinical_trials?.safety_stopped ?? 0) > 0) {
        highFlags.push(`Safety-stopped trial (${prof.symbol})`);
      }
      if (t.polarity === 'inhibits' && prof.clinical?.is_essential === true) {
        modFlags.push(`Essential gene (${prof.symbol})`);
      }
      if ((prof.clinical?.safety_liability_count ?? 0) > 0) {
        modFlags.push(`OT safety flag (${prof.symbol})`);
      }
    }
    rec.safety_flags = [...new Set([...highFlags, ...modFlags])].slice(0, 3);
    rec.safety_risk = highFlags.length > 0 || modFlags.length >= 2 ? 'high' : modFlags.length === 1 ? 'moderate' : 'low';
    rec.cell_peaks = peaks;
  }
  return meta;
}

export function solveOrganDrugBalance(
  cross: CrossSourceIndex,
  options: {
    anchor?: string;
    organ?: string;
    clinicalOnly?: boolean;
    nonOncologyOnly?: boolean;
    zeroAggravation?: boolean;
    excludeHighRisk?: boolean;
    excludeBoxedOrWithdrawn?: boolean;
    exerciseFilter?: 'all' | 'exercise_mimetic' | 'no_disuse_mimic';
    bbbFilter?: '' | 'BBB+' | 'BBB-';
    senolyticFilter?: '' | 'peer_reviewed' | 'any_senolytic' | 'negative';
    search?: string;
    limit?: number;
  } = {},
): OrganBalanceResult {
  const lincsMap = cross.lincs_l1000_drugs ?? {};
  const metaMap = buildCompoundMeta(cross);
  const lookup = new Map<string, string>();
  const enriched = new Map<string, { row: OrganBalanceDrugRow; cellPeaks: Record<string, number>; targetIds: Set<string> }>();

  for (const [key, rec] of Object.entries(lincsMap)) {
    lookup.set(key, key);
    for (const alt of rec.alt_keys ?? []) lookup.set(alt, key);
    const lkey = canonicalCompoundKey(rec.lincs_name);
    if (!lookup.has(lkey)) lookup.set(lkey, key);
    const hkey = canonicalCompoundKey(rec.halo_compound);
    if (!lookup.has(hkey)) lookup.set(hkey, key);

    let m = metaMap.get(key);
    if (!m) {
      for (const alt of rec.alt_keys ?? []) {
        if (metaMap.has(alt)) { m = metaMap.get(alt); break; }
      }
    }
    if (!m) m = metaMap.get(lkey);

    const scores = {} as Record<BalanceOrganKey, number>;
    let totalNet = 0;
    for (const o of BALANCE_ORGANS) {
      const val = Number(rec.organ_scores?.[o] ?? 0);
      scores[o] = val;
      totalNet += val;
    }
    const isClin = rec.catalog_sources.includes('clinical');
    const pvFull = lookupDrugPv(cross, rec.halo_compound) ?? lookupDrugPv(cross, rec.lincs_name);
    const pv = compactDrugPv(pvFull);
    const bbb = lookupDrugBbb(cross, rec.halo_compound) ?? lookupDrugBbb(cross, rec.lincs_name);
    const senolytic = lookupDrugSenolytic(cross, rec.halo_compound) ?? lookupDrugSenolytic(cross, rec.lincs_name);
    let risk: 'low' | 'moderate' | 'high' = m?.safety_risk ?? 'low';
    let flags = [...(m?.safety_flags ?? [])];
    if (pv?.withdrawn) {
      risk = 'high';
      flags = ['Market withdrawn', ...flags].slice(0, 3);
    } else if (pv?.black_box_warning) {
      if (risk === 'low') risk = 'moderate';
      flags = ['FDA black-box warning', ...flags].slice(0, 3);
    }
    const row: OrganBalanceDrugRow = {
      compound_key: key,
      compound: rec.halo_compound,
      lincs_name: rec.lincs_name,
      catalog_sources: [...rec.catalog_sources],
      is_clinical: isClin,
      max_stage: rec.max_stage || pvFull?.max_stage || null,
      non_oncology: Boolean(m?.non_oncology),
      indication_scope: m?.indication_scope ?? (rec.catalog_sources.includes('drugage') ? 'drugage' : 'preclinical'),
      targets: (m?.targets ?? []).slice(0, 4).map(t => t.symbol),
      safety_risk: risk,
      safety_flags: flags,
      pv,
      bbb,
      senolytic,
      exercise_concordance: rec.exercise_concordance ?? null,
      senmayo_down: rec.senmayo_down,
      senmayo_up: rec.senmayo_up,
      senmayo_net: rec.senmayo_net,
      organ_scores: scores,
      reverses_organs: [...rec.reverses_organs],
      aggravates_organs: [...rec.aggravates_organs],
      reversed_count: rec.reverses_organs.length,
      aggravated_count: rec.aggravates_organs.length,
      total_organ_net: totalNet,
    };
    enriched.set(key, {
      row,
      cellPeaks: m?.cell_peaks ?? {},
      targetIds: m?.target_ids ?? new Set(),
    });
  }

  const allEntries = [...enriched.values()];
  const summary: OrganBalanceSummary = {
    total_compounds: allEntries.length,
    clinical_compounds: allEntries.filter(e => e.row.is_clinical).length,
    non_oncology_compounds: allEntries.filter(e => e.row.non_oncology).length,
    cross_organ_tradeoffs: allEntries.filter(e => e.row.reversed_count > 0 && e.row.aggravated_count > 0).length,
    zero_aggravation_broad: allEntries.filter(e => e.row.aggravated_count === 0 && e.row.reversed_count >= 2).length,
    zero_aggravation_clinical: allEntries.filter(e => e.row.is_clinical && e.row.aggravated_count === 0 && e.row.reversed_count >= 2).length,
    exercise_mimetics: allEntries.filter(e => e.row.exercise_concordance?.flag === 'exercise_mimetic').length,
    disuse_mimetics: allEntries.filter(e => e.row.exercise_concordance?.flag === 'disuse_mimetic').length,
    bbb_plus: allEntries.filter(e => e.row.bbb?.bbb_class === 'BBB+').length,
    bbb_minus: allEntries.filter(e => e.row.bbb?.bbb_class === 'BBB-').length,
    senolytics_peer_reviewed: allEntries.filter(e => e.row.senolytic?.senolytic_class === 'peer_reviewed_senolytic').length,
    senolytics_patent: allEntries.filter(e => e.row.senolytic?.senolytic_class === 'patent_claim_senolytic').length,
  };

  const organNorm = (options.organ ?? '').trim().toLowerCase() as BalanceOrganKey | '';
  const needle = (options.search ?? '').trim().toLowerCase();
  const limit = options.limit ?? 40;
  const anchorRaw = (options.anchor ?? '').trim();

  if (anchorRaw) {
    const akey = lookup.get(canonicalCompoundKey(anchorRaw));
    const anchorEntry = akey ? enriched.get(akey) : undefined;
    if (!anchorEntry) {
      return { mode: 'partner_balance', summary, anchor: null, rows: [], partners: [], matched: 0 };
    }
    const a = anchorEntry.row;
    const aggA = new Set(a.aggravates_organs);
    const riskOrder = { low: 0, moderate: 1, high: 2 };
    const partners: OrganBalancePartnerHit[] = [];

    for (const [bkey, bEntry] of enriched.entries()) {
      if (bkey === akey) continue;
      const b = bEntry.row;
      if (options.clinicalOnly && !b.is_clinical) continue;
      if (options.nonOncologyOnly && !b.non_oncology) continue;
      if (options.excludeHighRisk && b.safety_risk === 'high') continue;
      if (options.excludeBoxedOrWithdrawn && b.pv && (b.pv.withdrawn || b.pv.black_box_warning)) continue;
      if (options.exerciseFilter === 'exercise_mimetic' && b.exercise_concordance?.flag !== 'exercise_mimetic') continue;
      if (options.exerciseFilter === 'no_disuse_mimic' && b.exercise_concordance?.flag === 'disuse_mimetic') continue;
      if (options.bbbFilter && b.bbb?.bbb_class !== options.bbbFilter) continue;
      if (organNorm && b.organ_scores[organNorm] < 2) continue;
      if (needle && !b.compound.toLowerCase().includes(needle) && !b.lincs_name.toLowerCase().includes(needle) && !b.targets.some(t => t.toLowerCase().includes(needle))) continue;
      if (anchorEntry.targetIds.size > 0 && bEntry.targetIds.size > 0 && [...anchorEntry.targetIds].some(id => bEntry.targetIds.has(id))) continue;

      const rescued = [...aggA].filter(o => b.organ_scores[o as BalanceOrganKey] >= 2).sort();
      const combScores = {} as Record<BalanceOrganKey, number>;
      const combRev: string[] = [];
      const combAgg: string[] = [];
      let combNet = 0;
      for (const o of BALANCE_ORGANS) {
        const v = a.organ_scores[o] + b.organ_scores[o];
        combScores[o] = v;
        combNet += v;
        if (v >= 2) combRev.push(o);
        else if (v <= -2) combAgg.push(o);
      }
      if (aggA.size > 0) {
        if (rescued.length === 0 || combAgg.length >= aggA.size) continue;
      } else {
        if (combAgg.length > 0 || combRev.length <= a.reversed_count) continue;
      }
      const overlaps: string[] = [];
      for (const [ckey, clabel] of CRITICAL_HPA_CELLS) {
        if ((anchorEntry.cellPeaks[ckey] ?? 0) >= 15 && (bEntry.cellPeaks[ckey] ?? 0) >= 15) {
          overlaps.push(clabel);
        }
      }
      const sFaers = sharedFaersEvents(a.pv, b.pv);
      const sPk = sharedPkGenes(a.pv, b.pv);
      const worstArm = riskOrder[a.safety_risk] >= riskOrder[b.safety_risk] ? a.safety_risk : b.safety_risk;
      const comboRisk: 'low' | 'moderate' | 'high' = overlaps.length > 0 || b.pv?.withdrawn
        ? 'high'
        : (sFaers.length > 0 || sPk.length > 0) && worstArm === 'low'
          ? 'moderate'
          : worstArm;
      partners.push({
        partner: b,
        rescued_organs: rescued,
        combined_scores: combScores,
        combined_reverses: combRev,
        combined_aggravates: combAgg,
        combined_net: combNet,
        aggravated_reduction: aggA.size - combAgg.length,
        overlapping_tissues: overlaps,
        shared_faers_events: sFaers.slice(0, 6),
        shared_pk_genes: sPk.slice(0, 6),
        combo_safety_risk: comboRisk,
      });
    }

    partners.sort((x, y) =>
      Number(Boolean(x.partner.pv?.withdrawn)) - Number(Boolean(y.partner.pv?.withdrawn))
      || Number(x.overlapping_tissues.length > 0) - Number(y.overlapping_tissues.length > 0)
      || Number(x.shared_faers_events.length > 0) - Number(y.shared_faers_events.length > 0)
      || Number(x.shared_pk_genes.length > 0) - Number(y.shared_pk_genes.length > 0)
      || x.combined_aggravates.length - y.combined_aggravates.length
      || y.rescued_organs.length - x.rescued_organs.length
      || Number(y.partner.non_oncology) - Number(x.partner.non_oncology)
      || riskOrder[x.combo_safety_risk] - riskOrder[y.combo_safety_risk]
      || y.combined_reverses.length - x.combined_reverses.length
      || y.combined_net - x.combined_net
      || x.partner.compound.localeCompare(y.partner.compound),
    );
    return {
      mode: 'partner_balance',
      summary,
      anchor: a,
      rows: [],
      partners: partners.slice(0, limit),
      matched: partners.length,
    };
  }

  const rows = allEntries
    .map(e => e.row)
    .filter(r => {
      if (options.clinicalOnly && !r.is_clinical) return false;
      if (options.nonOncologyOnly && !r.non_oncology) return false;
      if (options.zeroAggravation && r.aggravated_count > 0) return false;
      if (options.excludeHighRisk && r.safety_risk === 'high') return false;
      if (options.excludeBoxedOrWithdrawn && r.pv && (r.pv.withdrawn || r.pv.black_box_warning)) return false;
      if (options.exerciseFilter === 'exercise_mimetic' && r.exercise_concordance?.flag !== 'exercise_mimetic') return false;
      if (options.exerciseFilter === 'no_disuse_mimic' && r.exercise_concordance?.flag === 'disuse_mimetic') return false;
      if (options.bbbFilter && r.bbb?.bbb_class !== options.bbbFilter) return false;
      if (options.senolyticFilter === 'peer_reviewed' && r.senolytic?.senolytic_class !== 'peer_reviewed_senolytic') return false;
      if (options.senolyticFilter === 'any_senolytic' && r.senolytic?.senolytic_class !== 'peer_reviewed_senolytic' && r.senolytic?.senolytic_class !== 'patent_claim_senolytic') return false;
      if (options.senolyticFilter === 'negative' && r.senolytic?.senolytic_class !== 'screened_negative') return false;
      if (organNorm && r.organ_scores[organNorm] < 2) return false;
      if (needle && !r.compound.toLowerCase().includes(needle) && !r.lincs_name.toLowerCase().includes(needle) && !r.targets.some(t => t.toLowerCase().includes(needle))) return false;
      return true;
    })
    .sort((a, b) =>
      (organNorm ? b.organ_scores[organNorm] - a.organ_scores[organNorm] : 0)
      || a.aggravated_count - b.aggravated_count
      || b.reversed_count - a.reversed_count
      || b.total_organ_net - a.total_organ_net
      || Number(b.non_oncology) - Number(a.non_oncology)
      || b.senmayo_net - a.senmayo_net
      || (STAGE_RANK[b.max_stage ?? ''] ?? 0) - (STAGE_RANK[a.max_stage ?? ''] ?? 0)
      || a.compound.localeCompare(b.compound),
    );

  return {
    mode: 'single_audit',
    summary,
    anchor: null,
    rows: rows.slice(0, limit),
    partners: [],
    matched: rows.length,
  };
}

function cmpTupleDesc(a: number[], b: number[]): number {
  for (let i = 0; i < Math.min(a.length, b.length); i++) {
    if (a[i] !== b[i]) return b[i] - a[i];
  }
  return 0;
}

export function solveOptimalRegimens(
  cross: CrossSourceIndex,
  options: {
    goal?: RegimenGoal;
    approvedOnly?: boolean;
    nonOncologyOnly?: boolean;
    excludeBoxedOrWithdrawn?: boolean;
    limit?: number;
  } = {},
): OptimalRegimensResult {
  const goal: RegimenGoal = options.goal ?? 'whole_body';
  const approvedOnly = options.approvedOnly ?? true;
  const nonOncologyOnly = options.nonOncologyOnly ?? false;
  const excludeBoxedOrWithdrawn = options.excludeBoxedOrWithdrawn ?? true;
  const limit = Math.max(1, Math.min(50, options.limit ?? 15));

  const audit = solveOrganDrugBalance(cross, {
    clinicalOnly: true,
    nonOncologyOnly,
    excludeHighRisk: true,
    excludeBoxedOrWithdrawn,
    limit: 600,
  });
  const metaMap = buildCompoundMeta(cross);
  const pool: {
    row: OrganBalanceDrugRow;
    targets: Set<string>;
    cellPeaks: Record<string, number>;
  }[] = [];

  for (const row of audit.rows) {
    if (approvedOnly && row.max_stage !== 'APPROVAL' && row.max_stage !== 'PHASE_4') continue;
    if (row.pv?.withdrawn) continue;
    const m = metaMap.get(row.compound_key) ?? metaMap.get(canonicalCompoundKey(row.lincs_name));
    pool.push({
      row,
      targets: new Set(row.targets),
      cellPeaks: m?.cell_peaks ?? {},
    });
  }

  const rawPairs: { score: number[]; hit: OptimalRegimenHit }[] = [];
  for (let i = 0; i < pool.length; i++) {
    const a = pool[i];
    const ra = a.row;
    const exA = ra.exercise_concordance?.flag;
    for (let j = i + 1; j < pool.length; j++) {
      const b = pool[j];
      const rb = b.row;
      if (a.targets.size > 0 && b.targets.size > 0 && [...a.targets].some(t => b.targets.has(t))) continue;
      if (sharedFaersEvents(ra.pv, rb.pv).length > 0 || sharedPkGenes(ra.pv, rb.pv).length > 0) continue;
      let hpaOverlap = false;
      for (const [ck] of CRITICAL_HPA_CELLS) {
        if ((a.cellPeaks[ck] ?? 0) >= 15 && (b.cellPeaks[ck] ?? 0) >= 15) {
          hpaOverlap = true;
          break;
        }
      }
      if (hpaOverlap) continue;

      const comb = {} as Record<BalanceOrganKey, number>;
      const rev: string[] = [];
      const agg: string[] = [];
      let net = 0;
      for (const o of BALANCE_ORGANS) {
        const v = ra.organ_scores[o] + rb.organ_scores[o];
        comb[o] = v;
        net += v;
        if (v >= 2) rev.push(o);
        else if (v <= -2) agg.push(o);
      }
      const sasp = ra.senmayo_net + rb.senmayo_net;
      const exB = rb.exercise_concordance?.flag;
      const bbbBrain = (ra.bbb?.bbb_class === 'BBB+' && ra.organ_scores.brain >= 2)
        || (rb.bbb?.bbb_class === 'BBB+' && rb.organ_scores.brain >= 2);
      const nonOncSum = Number(ra.non_oncology) + Number(rb.non_oncology);

      let score: number[];
      if (goal === 'whole_body') {
        if (agg.length > 0 || exA === 'disuse_mimetic' || exB === 'disuse_mimetic' || rev.length < 3) continue;
        score = [rev.length, net, sasp, Number(bbbBrain), nonOncSum];
      } else if (goal === 'brain_cns') {
        if (!bbbBrain || comb.brain < 2 || agg.length > 1) continue;
        score = [comb.brain, -agg.length, rev.length, net, sasp];
      } else {
        if (exA === 'disuse_mimetic' || exB === 'disuse_mimetic' || sasp < 2 || agg.length > 1) continue;
        score = [sasp, -agg.length, rev.length, net, nonOncSum];
      }

      rawPairs.push({
        score,
        hit: {
          drug_a: ra,
          drug_b: rb,
          combined_scores: comb,
          combined_reverses: rev,
          combined_aggravates: agg,
          combined_net: net,
          combined_senmayo_net: sasp,
          bbb_brain_covered: bbbBrain,
          three_pillar_clean: true,
        },
      });
    }
  }

  rawPairs.sort((x, y) =>
    cmpTupleDesc(x.score, y.score)
    || x.hit.drug_a.compound.localeCompare(y.hit.drug_a.compound)
    || x.hit.drug_b.compound.localeCompare(y.hit.drug_b.compound),
  );

  const regimens: OptimalRegimenHit[] = [];
  const used = new Map<string, number>();
  for (const item of rawPairs) {
    const ka = item.hit.drug_a.compound_key;
    const kb = item.hit.drug_b.compound_key;
    if ((used.get(ka) ?? 0) >= 2 || (used.get(kb) ?? 0) >= 2) continue;
    used.set(ka, (used.get(ka) ?? 0) + 1);
    used.set(kb, (used.get(kb) ?? 0) + 1);
    regimens.push(item.hit);
    if (regimens.length >= limit) break;
  }

  return {
    goal,
    approved_only: approvedOnly,
    non_oncology_only: nonOncologyOnly,
    exclude_boxed_or_withdrawn: excludeBoxedOrWithdrawn,
    eligible_clinical_drugs: pool.length,
    total_clean_pairs: rawPairs.length,
    regimens,
  };
}
