import type { CausalInteraction, CausalPolarity, CompactDrugPv, CrossSourceIndex, DrugAgeSummary, DrugBbbProfile, DrugPharmacovigilanceProfile, ExerciseConcordance } from './api';
import { buildLincsLookup, canonicalCompoundKey, compactDrugPv, lookupDrugBbb, lookupDrugPv, sharedFaersEvents, sharedPkGenes } from './enrichment';

export type PredictedState = 'increased' | 'decreased' | 'conflicting';

export interface CascadeStep {
  from: string;
  to: string;
  polarity: CausalPolarity;
  mechanisms: string[];
  residues: string[];
  direct: boolean;
  pmids: string[];
}

export interface CascadeSeed {
  id: string;
  symbol: string;
  entrez: string;
  initial_sign: number;
  initial_state: PredictedState;
  polarity: CausalPolarity;
  mechanisms: string[];
  pmids: string[];
}

export interface CascadeFeedbackLoop {
  length: number;
  loop_type: 'negative' | 'positive' | 'ambiguous';
  nodes: string[];
  steps: CascadeStep[];
}

export interface CascadeAffectedGene {
  id: string;
  symbol: string;
  entrez: string;
  hop: number;
  predicted_state: PredictedState;
  cellage_effect: string | null;
  cellage_cancer: string | null;
  expression_signature: string | null;
  longevitymap_significant: number;
  plasma_direction?: string | null;
  plasma_organ_clock?: string | null;
  plasma_protage?: boolean;
  processes: string[];
  paths: CascadeStep[][];
}

export interface OrganAgingImpact {
  organ: string;
  reversed: number;
  aggravated: number;
  net: number;
  reversed_genes: string[];
  aggravated_genes: string[];
}

export interface CascadeLincsEmpirical {
  lincs_name: string;
  up_count: number;
  down_count: number;
  senmayo_down: number;
  senmayo_up: number;
  senmayo_net: number;
  organ_scores: Record<string, number>;
  reverses_organs: string[];
  aggravates_organs: string[];
  exercise_concordance?: ExerciseConcordance | null;
  concordant_genes: string[];
  discordant_genes: string[];
}

export interface MultiTargetSpec {
  gene: string;
  action: 'inhibit' | 'activate';
}

export interface CascadeResult {
  mode: 'gene' | 'compound' | 'multi_target';
  action: 'inhibit' | 'activate' | 'compound' | 'multi_target';
  depth: number;
  direct_only: boolean;
  compound: {
    compound: string;
    db: string;
    compound_id: string;
    drugage: DrugAgeSummary | null;
    source?: 'signor' | 'chembl_clinical';
    max_stage?: string;
    non_oncology?: boolean;
  } | null;
  seeds: CascadeSeed[];
  disclaimer: string;
  summary: {
    total_reached: number;
    hop1_count: number;
    hop2_count: number;
    increased: number;
    decreased: number;
    conflicting: number;
    feedback_loops: number;
    senescence_balance: {
      induces_increased: number;
      induces_decreased: number;
      inhibits_increased: number;
      inhibits_decreased: number;
      conflicting: number;
    };
    organ_aging_profile?: OrganAgingImpact[];
    lincs_empirical?: CascadeLincsEmpirical | null;
    pharmacovigilance?: DrugPharmacovigilanceProfile | null;
    bbb_permeability?: DrugBbbProfile | null;
    plasma_pd_readouts?: {
      measured: number;
      age_associated: number;
      counter_aging: number;
      pro_aging: number;
      top_readouts: {
        symbol: string;
        predicted_state: PredictedState;
        plasma_direction: string;
        organ_clock: string | null;
        protage: boolean;
      }[];
    };
  };
  reached_processes: { id: string; name: string; count: number }[];
  switchpoint_reactions: { id: string; name: string; diagram: string; glyph: string; matched_genes: string[] }[];
  feedback_loops: CascadeFeedbackLoop[];
  edges: {
    from: string;
    to: string;
    from_id: string;
    to_id: string;
    polarity: CausalPolarity;
    mechanisms: string[];
    residues: string[];
    direct: boolean;
    pmids: string[];
  }[];
  affected: CascadeAffectedGene[];
}

function edgeSign(polarity: CausalPolarity): number {
  if (polarity === 'activates') return 1;
  if (polarity === 'inhibits') return -1;
  return 0;
}

function stateLabel(signs: Set<number>): PredictedState {
  if (signs.has(0) || (signs.has(1) && signs.has(-1))) return 'conflicting';
  if (signs.has(1)) return 'increased';
  if (signs.has(-1)) return 'decreased';
  return 'conflicting';
}

function toStep(e: CausalInteraction): CascadeStep {
  return {
    from: e.from,
    to: e.to,
    polarity: e.polarity,
    mechanisms: e.mechanisms,
    residues: e.residues,
    direct: e.direct,
    pmids: e.pmids.slice(0, 2),
  };
}

export function computeCausalCascade(
  cross: CrossSourceIndex,
  opts: { gene?: string; compound?: string; targets?: MultiTargetSpec[]; action?: 'inhibit' | 'activate'; depth?: 1 | 2; directOnly?: boolean },
): CascadeResult | { error: string } {
  const depth = opts.depth === 1 ? 1 : 2;
  const directOnly = Boolean(opts.directOnly);
  const action = opts.action === 'activate' ? 'activate' : 'inhibit';

  const profiles = cross.gene_profiles;
  const bySymbol = new Map<string, [string, typeof profiles[string]]>();
  const byId = new Map<string, [string, typeof profiles[string]]>();
  for (const [entrez, prof] of Object.entries(profiles)) {
    bySymbol.set(prof.symbol.toLowerCase(), [entrez, prof]);
    byId.set(prof.id.toLowerCase(), [entrez, prof]);
  }

  const edges = (cross.causal_interactions ?? []).filter(e => !directOnly || e.direct);
  const adj = new Map<string, CausalInteraction[]>();
  for (const edge of edges) {
    let list = adj.get(edge.from_id);
    if (!list) { list = []; adj.set(edge.from_id, list); }
    list.push(edge);
  }

  const seeds: CascadeSeed[] = [];
  let seedMode: 'gene' | 'compound' | 'multi_target' = 'gene';
  let compoundInfo: CascadeResult['compound'] = null;

  if (opts.targets && opts.targets.length > 0) {
    seedMode = 'multi_target';
    const cleaned = opts.targets.filter(t => t.gene.trim().length > 0);
    if (!cleaned.length) return { error: 'Add at least one target gene to simulate a multi-target stack.' };
    if (cleaned.length > 6) return { error: 'Custom multi-target perturbation supports at most 6 targets.' };
    const bySeedId = new Map<string, CascadeSeed>();
    for (const item of cleaned) {
      const key = item.gene.trim().toLowerCase();
      const hit = bySymbol.get(key) ?? byId.get(key) ?? (profiles[item.gene.trim()] ? [item.gene.trim(), profiles[item.gene.trim()]] as const : undefined);
      if (!hit) return { error: `No atlas gene matches target "${item.gene.trim()}".` };
      const [entrez, prof] = hit;
      const initSign = item.action === 'activate' ? 1 : -1;
      const existing = bySeedId.get(prof.id);
      if (existing) {
        if (existing.initial_sign !== initSign) {
          existing.initial_sign = 0;
          existing.initial_state = 'conflicting';
          existing.polarity = 'mixed';
        }
        continue;
      }
      bySeedId.set(prof.id, {
        id: prof.id,
        symbol: prof.symbol,
        entrez,
        initial_sign: initSign,
        initial_state: initSign < 0 ? 'decreased' : 'increased',
        polarity: initSign < 0 ? 'inhibits' : 'activates',
        mechanisms: [],
        pmids: [],
      });
    }
    seeds.push(...bySeedId.values());
  } else if (opts.compound?.trim()) {
    seedMode = 'compound';
    const needle = opts.compound.trim().toLowerCase();
    const matches = (cross.chemical_modulators ?? []).filter(
      c => c.compound.toLowerCase() === needle || c.drugage?.name.toLowerCase() === needle,
    );
    if (matches.length) {
      compoundInfo = {
        compound: matches[0].compound,
        db: matches[0].db,
        compound_id: matches[0].compound_id,
        drugage: matches[0].drugage,
        source: 'signor',
      };
      for (const m of matches) {
        const sign = edgeSign(m.polarity);
        seeds.push({
          id: m.gene_id,
          symbol: m.gene,
          entrez: m.entrez,
          initial_sign: sign,
          initial_state: stateLabel(new Set([sign])),
          polarity: m.polarity,
          mechanisms: m.mechanisms,
          pmids: m.pmids.slice(0, 3),
        });
      }
    } else {
      const clinMatch = (cross.clinical_drugs ?? []).find(
        d => d.compound.toLowerCase() === needle
          || d.drugage?.name.toLowerCase() === needle
          || (d.chembl_id && d.chembl_id.toLowerCase() === needle),
      );
      if (!clinMatch) return { error: `No curated SIGNOR modulator or ChEMBL clinical drug matches "${opts.compound.trim()}".` };
      compoundInfo = {
        compound: clinMatch.compound,
        db: 'ChEMBL',
        compound_id: clinMatch.chembl_id,
        drugage: clinMatch.drugage,
        source: 'chembl_clinical',
        max_stage: clinMatch.max_stage,
        non_oncology: clinMatch.non_oncology,
      };
      for (const t of clinMatch.targets) {
        const sign = edgeSign(t.polarity);
        seeds.push({
          id: t.gene_id,
          symbol: t.symbol,
          entrez: t.entrez,
          initial_sign: sign,
          initial_state: stateLabel(new Set([sign])),
          polarity: t.polarity,
          mechanisms: t.action_type ? [t.action_type.toLowerCase()] : [],
          pmids: [],
        });
      }
    }
  } else if (opts.gene?.trim()) {
    const key = opts.gene.trim().toLowerCase();
    const hit = bySymbol.get(key) ?? byId.get(key) ?? (profiles[opts.gene.trim()] ? [opts.gene.trim(), profiles[opts.gene.trim()]] as const : undefined);
    if (!hit) return { error: `No atlas gene matches "${opts.gene.trim()}".` };
    const [entrez, prof] = hit;
    const initSign = action === 'inhibit' ? -1 : 1;
    seeds.push({
      id: prof.id,
      symbol: prof.symbol,
      entrez,
      initial_sign: initSign,
      initial_state: initSign < 0 ? 'decreased' : 'increased',
      polarity: initSign < 0 ? 'inhibits' : 'activates',
      mechanisms: [],
      pmids: [],
    });
  } else {
    return { error: 'Select a gene or curated compound.' };
  }

  const seedIds = new Set(seeds.map(s => s.id));
  const reachedHop = new Map<string, number>();
  const reachedSigns = new Map<string, Set<number>>();
  const reachedPaths = new Map<string, CausalInteraction[][]>();

  const addReach = (nid: string, hop: number, sig: number, path: CausalInteraction[]) => {
    reachedHop.set(nid, hop);
    let sset = reachedSigns.get(nid);
    if (!sset) { sset = new Set(); reachedSigns.set(nid, sset); }
    sset.add(sig);
    let plist = reachedPaths.get(nid);
    if (!plist) { plist = []; reachedPaths.set(nid, plist); }
    if (plist.length < 4) plist.push(path);
  };

  for (const seed of seeds) {
    if (seedMode === 'compound') reachedHop.set(seed.id, 0);
    for (const edge of adj.get(seed.id) ?? []) {
      if (seedIds.has(edge.to_id)) continue;
      const sig = seed.initial_sign * edgeSign(edge.polarity);
      addReach(edge.to_id, 1, sig, [edge]);
    }
  }

  if (depth >= 2) {
    const hop1 = [...reachedHop.entries()].filter(([, h]) => h === 1).map(([id]) => id).sort();
    const hop1Set = new Set(hop1);
    for (const nodeId of hop1) {
      const nodeSigns = reachedSigns.get(nodeId) ?? new Set([0]);
      const repPath = reachedPaths.get(nodeId)![0];
      for (const edge of adj.get(nodeId) ?? []) {
        if (seedIds.has(edge.to_id) || hop1Set.has(edge.to_id)) continue;
        for (const nsig of nodeSigns) {
          addReach(edge.to_id, 2, nsig * edgeSign(edge.polarity), [...repPath, edge]);
        }
      }
    }
  }

  // Signed 2-node and 3-node feedback loops returning to any seed
  const loops: CascadeFeedbackLoop[] = [];
  const seenLoops = new Set<string>();
  for (const seed of seeds) {
    const sid = seed.id;
    for (const e1 of adj.get(sid) ?? []) {
      const mid = e1.to_id;
      if (mid === sid) continue;
      for (const e2 of adj.get(mid) ?? []) {
        if (e2.to_id === sid) {
          const k = `${sid}|${mid}`;
          if (!seenLoops.has(k)) {
            seenLoops.add(k);
            const prod = edgeSign(e1.polarity) * edgeSign(e2.polarity);
            loops.push({
              length: 2,
              loop_type: prod < 0 ? 'negative' : prod > 0 ? 'positive' : 'ambiguous',
              nodes: [e1.from, e1.to, e2.to],
              steps: [toStep(e1), toStep(e2)],
            });
          }
        } else if (e2.to_id !== mid) {
          for (const e3 of adj.get(e2.to_id) ?? []) {
            if (e3.to_id === sid) {
              const k = `${sid}|${mid}|${e2.to_id}`;
              if (!seenLoops.has(k)) {
                seenLoops.add(k);
                const prod = edgeSign(e1.polarity) * edgeSign(e2.polarity) * edgeSign(e3.polarity);
                loops.push({
                  length: 3,
                  loop_type: prod < 0 ? 'negative' : prod > 0 ? 'positive' : 'ambiguous',
                  nodes: [e1.from, e1.to, e2.to, e3.to],
                  steps: [toStep(e1), toStep(e2), toStep(e3)],
                });
              }
            }
          }
        }
      }
    }
  }
  loops.sort((a, b) => a.length - b.length || Number(a.loop_type !== 'negative') - Number(b.loop_type !== 'negative') || a.nodes.join('>').localeCompare(b.nodes.join('>')));

  const affected: CascadeAffectedGene[] = [];
  const balance = { induces_increased: 0, induces_decreased: 0, inhibits_increased: 0, inhibits_decreased: 0, conflicting: 0 };
  const procHits = new Map<string, number>();
  const usedEdges = new Map<string, CascadeResult['edges'][number]>();
  const affectedSyms = new Set<string>();

  for (const [nid, hop] of reachedHop.entries()) {
    if (hop === 0) continue;
    const hit = byId.get(nid.toLowerCase());
    if (!hit) continue;
    const [entrez, prof] = hit;
    const state = stateLabel(reachedSigns.get(nid) ?? new Set([0]));
    const eff = prof.cellage_effect;
    if (state === 'conflicting') balance.conflicting += 1;
    else if (eff === 'Induces' && state === 'increased') balance.induces_increased += 1;
    else if (eff === 'Induces' && state === 'decreased') balance.induces_decreased += 1;
    else if (eff === 'Inhibits' && state === 'increased') balance.inhibits_increased += 1;
    else if (eff === 'Inhibits' && state === 'decreased') balance.inhibits_decreased += 1;

    for (const pid of prof.processes) procHits.set(pid, (procHits.get(pid) ?? 0) + 1);
    affectedSyms.add(prof.symbol);

    const paths = (reachedPaths.get(nid) ?? []).slice(0, 3).map(path => {
      for (const step of path) {
        usedEdges.set(`${step.from_id}|${step.to_id}`, {
          from: step.from,
          to: step.to,
          from_id: step.from_id,
          to_id: step.to_id,
          polarity: step.polarity,
          mechanisms: step.mechanisms,
          residues: step.residues,
          direct: step.direct,
          pmids: step.pmids.slice(0, 2),
        });
      }
      return path.map(toStep);
    });

    const pb = prof.plasma_biomarker;
    affected.push({
      id: nid,
      symbol: prof.symbol,
      entrez,
      hop,
      predicted_state: state,
      cellage_effect: eff,
      cellage_cancer: prof.cellage_cancer,
      expression_signature: prof.expression_signature?.direction ?? null,
      longevitymap_significant: prof.longevitymap?.significant ?? 0,
      plasma_direction: pb?.direction ?? null,
      plasma_organ_clock: pb?.organ_clock ?? null,
      plasma_protage: pb?.protage ?? false,
      processes: prof.processes,
      paths,
    });
  }

  affected.sort((a, b) =>
    a.hop - b.hop
    || Number(a.predicted_state === 'conflicting') - Number(b.predicted_state === 'conflicting')
    || (b.paths[0]?.reduce((n, s) => n + s.pmids.length, 0) ?? 0) - (a.paths[0]?.reduce((n, s) => n + s.pmids.length, 0) ?? 0)
    || a.symbol.localeCompare(b.symbol),
  );

  const procNames = new Map(cross.processes.map(p => [p.id, p.name]));
  const reachedProcesses = [...procHits.entries()]
    .map(([id, count]) => ({ id, name: procNames.get(id) ?? id, count }))
    .sort((a, b) => b.count - a.count || a.name.localeCompare(b.name));

  const allSyms = new Set([...affectedSyms, ...seeds.map(s => s.symbol)]);
  const switchpoints = cross.switchpoint_reactions
    .map(rxn => ({
      id: rxn.id,
      name: rxn.name,
      diagram: rxn.diagram,
      glyph: rxn.glyph,
      matched_genes: [...new Set([...rxn.induces, ...rxn.inhibits].filter(s => allSyms.has(s)))].sort(),
    }))
    .filter(r => r.matched_genes.length >= 2)
    .sort((a, b) => b.matched_genes.length - a.matched_genes.length || a.name.localeCompare(b.name));

  const plasmaMeasured = affected.filter(r => Boolean(r.plasma_direction));
  const plasmaAgeHits = plasmaMeasured.filter(
    r => r.plasma_direction === 'increases' || r.plasma_direction === 'decreases' || r.plasma_direction === 'protage_only',
  );
  const plasmaCounter = plasmaAgeHits.filter(
    r => (r.plasma_direction === 'increases' && r.predicted_state === 'decreased')
      || (r.plasma_direction === 'decreases' && r.predicted_state === 'increased'),
  );
  const plasmaPro = plasmaAgeHits.filter(
    r => (r.plasma_direction === 'increases' && r.predicted_state === 'increased')
      || (r.plasma_direction === 'decreases' && r.predicted_state === 'decreased'),
  );

  const stateBySym = new Map<string, PredictedState>();
  for (const s of seeds) stateBySym.set(s.symbol, s.initial_state);
  for (const r of affected) stateBySym.set(r.symbol, r.predicted_state);

  const organAgingProfile: OrganAgingImpact[] = [];
  for (const [organ, sig] of Object.entries(cross.organ_aging_signatures ?? {})) {
    const rev: string[] = [];
    const agg: string[] = [];
    for (const sym of sig.up ?? []) {
      const st = stateBySym.get(sym);
      if (st === 'decreased') rev.push(sym);
      else if (st === 'increased') agg.push(sym);
    }
    for (const sym of sig.down ?? []) {
      const st = stateBySym.get(sym);
      if (st === 'increased') rev.push(sym);
      else if (st === 'decreased') agg.push(sym);
    }
    if (!rev.length && !agg.length) continue;
    rev.sort();
    agg.sort();
    organAgingProfile.push({
      organ,
      reversed: rev.length,
      aggravated: agg.length,
      net: rev.length - agg.length,
      reversed_genes: rev.slice(0, 8),
      aggravated_genes: agg.slice(0, 8),
    });
  }
  organAgingProfile.sort((a, b) => b.net - a.net || b.reversed - a.reversed || a.organ.localeCompare(b.organ));

  let lincsEmpirical: CascadeLincsEmpirical | null = null;
  if (seedMode === 'compound' && compoundInfo) {
    const lincsLookup = buildLincsLookup(cross);
    const lrec = lincsLookup.get(canonicalCompoundKey(compoundInfo.compound));
    if (lrec) {
      const upSet = new Set(lrec.up_genes);
      const dnSet = new Set(lrec.down_genes);
      const conc: string[] = [];
      const disc: string[] = [];
      for (const [sym, pred] of stateBySym.entries()) {
        if (pred === 'increased') {
          if (upSet.has(sym)) conc.push(sym);
          else if (dnSet.has(sym)) disc.push(sym);
        } else if (pred === 'decreased') {
          if (dnSet.has(sym)) conc.push(sym);
          else if (upSet.has(sym)) disc.push(sym);
        }
      }
      conc.sort();
      disc.sort();
      lincsEmpirical = {
        lincs_name: lrec.lincs_name,
        up_count: lrec.up_genes.length,
        down_count: lrec.down_genes.length,
        senmayo_down: lrec.senmayo_down,
        senmayo_up: lrec.senmayo_up,
        senmayo_net: lrec.senmayo_net,
        organ_scores: lrec.organ_scores,
        reverses_organs: lrec.reverses_organs,
        aggravates_organs: lrec.aggravates_organs,
        exercise_concordance: lrec.exercise_concordance ?? null,
        concordant_genes: conc,
        discordant_genes: disc,
      };
    }
  }

  const pharmacovigilance = seedMode === 'compound' && compoundInfo
    ? lookupDrugPv(cross, compoundInfo.compound)
    : null;
  const bbbPermeability = seedMode === 'compound' && compoundInfo
    ? lookupDrugBbb(cross, compoundInfo.compound)
    : null;

  return {
    mode: seedMode,
    action: seedMode === 'gene' ? action : seedMode,
    depth,
    direct_only: directOnly,
    compound: compoundInfo,
    seeds,
    disclaimer: 'Signed propagation traces curated SIGNOR 4.0 human causal edges and does not model cell-type stoichiometry, kinetics or clinical outcomes.',
    summary: {
      total_reached: affected.length,
      hop1_count: affected.filter(r => r.hop === 1).length,
      hop2_count: affected.filter(r => r.hop === 2).length,
      increased: affected.filter(r => r.predicted_state === 'increased').length,
      decreased: affected.filter(r => r.predicted_state === 'decreased').length,
      conflicting: affected.filter(r => r.predicted_state === 'conflicting').length,
      feedback_loops: loops.length,
      senescence_balance: balance,
      organ_aging_profile: organAgingProfile,
      lincs_empirical: lincsEmpirical,
      pharmacovigilance,
      bbb_permeability: bbbPermeability,
      plasma_pd_readouts: {
        measured: plasmaMeasured.length,
        age_associated: plasmaAgeHits.length,
        counter_aging: plasmaCounter.length,
        pro_aging: plasmaPro.length,
        top_readouts: [...plasmaCounter, ...plasmaPro].slice(0, 8).map(r => ({
          symbol: r.symbol,
          predicted_state: r.predicted_state,
          plasma_direction: r.plasma_direction!,
          organ_clock: r.plasma_organ_clock ?? null,
          protage: Boolean(r.plasma_protage),
        })),
      },
    },
    reached_processes: reachedProcesses,
    switchpoint_reactions: switchpoints.slice(0, 20),
    feedback_loops: loops.slice(0, 25),
    edges: [...usedEdges.values()].sort((a, b) => a.from.localeCompare(b.from) || a.to.localeCompare(b.to)),
    affected,
  };
}

export type ComboCategory = 'convergent' | 'opposing' | 'mixed_shared' | 'only_a' | 'only_b';

export interface ComboArmSpec {
  mode: 'gene' | 'compound' | 'multi_target';
  gene: string;
  compound: string;
  action: 'inhibit' | 'activate';
  targets?: MultiTargetSpec[];
}

export interface ComboLoopIntercept {
  source_arm: string;
  partner_arm: string;
  loop_type: 'negative' | 'positive' | 'ambiguous';
  length: number;
  nodes: string[];
  intercepted_nodes: {
    symbol: string;
    source_state: PredictedState | null;
    partner_state: PredictedState;
    partner_hop: number;
    opposes: boolean;
  }[];
  has_opposing_intercept: boolean;
  pmids: string[];
}

export interface ComboGeneRow {
  id: string;
  symbol: string;
  entrez: string;
  category: ComboCategory;
  arm_a_hop: number | null;
  arm_a_state: PredictedState | null;
  arm_b_hop: number | null;
  arm_b_state: PredictedState | null;
  in_intercepted_loop: boolean;
  cellage_effect: string | null;
  cellage_cancer: string | null;
  clinical_stage: string | null;
  processes: string[];
  arm_a_path: CascadeStep[];
  arm_b_path: CascadeStep[];
}

export interface ComboSingleCellExposure {
  cell_type: 'platelets' | 'cardiomyocytes' | 'brain_neurons' | 'hepatocytes';
  label: string;
  arm_a_max_ncpm: number;
  arm_a_gene: string | null;
  arm_b_max_ncpm: number;
  arm_b_gene: string | null;
  overlapping_risk: boolean;
  severity: 'low' | 'moderate' | 'high';
}

export interface ComboTrialStop {
  arm: 'arm_a' | 'arm_b';
  symbol: string;
  safety_stopped: number;
  efficacy_stopped: number;
  top_nct: string;
}

export interface ComboSafetyAudit {
  overall_flag: 'clear' | 'caution' | 'high_risk';
  warnings: string[];
  strengths: string[];
  single_cell_exposure: ComboSingleCellExposure[];
  shared_safety_events: string[];
  arm_a_safety_events: string[];
  arm_b_safety_events: string[];
  shared_faers_events?: string[];
  shared_pk_genes?: string[];
  arm_a_pv?: CompactDrugPv | null;
  arm_b_pv?: CompactDrugPv | null;
  trial_stops: ComboTrialStop[];
  essential_seeds: { arm_a: string[]; arm_b: string[] };
  oncology_only_seeds: { arm_a: string[]; arm_b: string[] };
  mouse_lethal_seeds: { arm_a: string[]; arm_b: string[]; both_arms: boolean };
  trial_pd_readouts: {
    counter_aging_plasma: {
      symbol: string;
      state: 'increased' | 'decreased';
      plasma_direction: string;
      organ_clock: string | null;
      protage: boolean;
    }[];
    mortality_or_clock_dnam: {
      symbol: string;
      mortality_cpgs: number;
      horvath_cpgs: number;
      cage_clock_count: number;
    }[];
  };
}

export interface ComboCascadeResult {
  depth: 1 | 2;
  direct_only: boolean;
  arm_a: {
    label: string;
    mode: CascadeResult['mode'];
    action: CascadeResult['action'];
    compound: CascadeResult['compound'];
    seeds: CascadeSeed[];
    summary: CascadeResult['summary'];
  };
  arm_b: {
    label: string;
    mode: CascadeResult['mode'];
    action: CascadeResult['action'];
    compound: CascadeResult['compound'];
    seeds: CascadeSeed[];
    summary: CascadeResult['summary'];
  };
  disclaimer: string;
  summary: {
    union_genes: number;
    shared_genes: number;
    convergent: number;
    opposing: number;
    mixed_shared: number;
    only_a: number;
    only_b: number;
    loops_a_intercepted_by_b: number;
    loops_b_intercepted_by_a: number;
    convergent_senescence_balance: {
      induces_increased: number;
      induces_decreased: number;
      inhibits_increased: number;
      inhibits_decreased: number;
    };
  };
  hallmark_expansion: {
    total_union: number;
    shared: { id: string; name: string }[];
    only_a: { id: string; name: string }[];
    only_b: { id: string; name: string }[];
  };
  loop_interceptions: {
    a_intercepted_by_b: ComboLoopIntercept[];
    b_intercepted_by_a: ComboLoopIntercept[];
  };
  safety_audit: ComboSafetyAudit;
  edges: (CascadeResult['edges'][number] & { arms: ('arm_a' | 'arm_b')[] })[];
  genes: ComboGeneRow[];
}

const CRITICAL_CELL_TYPES: readonly [ComboSingleCellExposure['cell_type'], string][] = [
  ['platelets', 'Platelets'],
  ['cardiomyocytes', 'Cardiomyocytes'],
  ['brain_neurons', 'Brain neurons'],
  ['hepatocytes', 'Hepatocytes'],
];

function cmpAscii(a: string, b: string): number {
  return a < b ? -1 : a > b ? 1 : 0;
}

function singleCellNcpm(prof: CrossSourceIndex['gene_profiles'][string], cellType: string): number {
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

function buildCombinationSafetyAudit(
  resA: CascadeResult,
  resB: CascadeResult,
  combinedGenes: ComboGeneRow[],
  byId: Map<string, [string, CrossSourceIndex['gene_profiles'][string]]>,
): ComboSafetyAudit {
  const seedProfsA = resA.seeds
    .map(s => byId.get(s.id)?.[1])
    .filter((p): p is CrossSourceIndex['gene_profiles'][string] => Boolean(p))
    .sort((a, b) => cmpAscii(a.symbol, b.symbol));
  const seedProfsB = resB.seeds
    .map(s => byId.get(s.id)?.[1])
    .filter((p): p is CrossSourceIndex['gene_profiles'][string] => Boolean(p))
    .sort((a, b) => cmpAscii(a.symbol, b.symbol));

  const armPeak = (profs: CrossSourceIndex['gene_profiles'][string][], cellType: string) => {
    let bestVal = 0;
    let bestGene: string | null = null;
    for (const prof of profs) {
      const val = singleCellNcpm(prof, cellType);
      if (val > bestVal) {
        bestVal = val;
        bestGene = prof.symbol;
      }
    }
    return { max: Math.round(bestVal * 10) / 10, gene: bestGene };
  };

  const single_cell_exposure: ComboSingleCellExposure[] = CRITICAL_CELL_TYPES.map(([cell_type, label]) => {
    const aPeak = armPeak(seedProfsA, cell_type);
    const bPeak = armPeak(seedProfsB, cell_type);
    const overlapping_risk = aPeak.max >= 15 && bPeak.max >= 15;
    const peak = Math.max(aPeak.max, bPeak.max);
    const severity: ComboSingleCellExposure['severity'] = (peak >= 50 || overlapping_risk)
      ? 'high'
      : peak >= 15
        ? 'moderate'
        : 'low';
    return {
      cell_type,
      label,
      arm_a_max_ncpm: aPeak.max,
      arm_a_gene: aPeak.gene,
      arm_b_max_ncpm: bPeak.max,
      arm_b_gene: bPeak.gene,
      overlapping_risk,
      severity,
    };
  });

  const arm_a_safety_events = [...new Set(seedProfsA.flatMap(p => p.clinical?.safety_events ?? []))].sort(cmpAscii);
  const arm_b_safety_events = [...new Set(seedProfsB.flatMap(p => p.clinical?.safety_events ?? []))].sort(cmpAscii);
  const bSafetySet = new Set(arm_b_safety_events);
  const shared_safety_events = arm_a_safety_events.filter(ev => bSafetySet.has(ev));

  const trial_stops: ComboTrialStop[] = [];
  for (const [armTag, profs] of [['arm_a', seedProfsA], ['arm_b', seedProfsB]] as const) {
    for (const prof of profs) {
      const ct = prof.clinical_trials;
      const saf = ct?.safety_stopped ?? 0;
      const eff = ct?.efficacy_stopped ?? 0;
      if (saf > 0 || eff > 0) {
        const whyList = ct?.why_stopped_samples ?? [];
        let topNct = '';
        if (saf > 0) topNct = whyList.find(w => w.category === 'safety_toxicity')?.nct ?? '';
        if (!topNct && eff > 0) topNct = whyList.find(w => w.category === 'lack_of_efficacy')?.nct ?? '';
        if (!topNct && whyList.length > 0) topNct = whyList[0].nct ?? '';
        if (!topNct && (ct?.sample_ncts?.length ?? 0) > 0) topNct = ct!.sample_ncts[0].nct ?? '';
        trial_stops.push({
          arm: armTag,
          symbol: prof.symbol,
          safety_stopped: saf,
          efficacy_stopped: eff,
          top_nct: topNct,
        });
      }
    }
  }

  const essential_seeds = {
    arm_a: seedProfsA.filter(p => p.clinical?.is_essential === true).map(p => p.symbol),
    arm_b: seedProfsB.filter(p => p.clinical?.is_essential === true).map(p => p.symbol),
  };
  const oncology_only_seeds = {
    arm_a: seedProfsA.filter(p => p.clinical?.indication_scope === 'oncology_only').map(p => p.symbol),
    arm_b: seedProfsB.filter(p => p.clinical?.indication_scope === 'oncology_only').map(p => p.symbol),
  };
  const lethalA = seedProfsA.filter(p => p.mouse_ko?.developmental_lethal === true).map(p => p.symbol);
  const lethalB = seedProfsB.filter(p => p.mouse_ko?.developmental_lethal === true).map(p => p.symbol);
  const mouse_lethal_seeds = {
    arm_a: lethalA,
    arm_b: lethalB,
    both_arms: lethalA.length > 0 && lethalB.length > 0,
  };

  const counter_aging_plasma: ComboSafetyAudit['trial_pd_readouts']['counter_aging_plasma'] = [];
  const mortality_or_clock_dnam: ComboSafetyAudit['trial_pd_readouts']['mortality_or_clock_dnam'] = [];
  for (const row of combinedGenes) {
    const prof = byId.get(row.id)?.[1];
    if (!prof) continue;
    if (row.category === 'convergent' || row.category === 'only_a' || row.category === 'only_b') {
      const state = (row.arm_a_state === 'increased' || row.arm_a_state === 'decreased')
        ? row.arm_a_state
        : row.arm_b_state;
      const pb = prof.plasma_biomarker;
      if (pb && (state === 'increased' || state === 'decreased')) {
        const pdir = pb.direction;
        if ((pdir === 'increases' && state === 'decreased') || (pdir === 'decreases' && state === 'increased')) {
          counter_aging_plasma.push({
            symbol: prof.symbol,
            state,
            plasma_direction: pdir,
            organ_clock: pb.organ_clock ?? null,
            protage: Boolean(pb.protage),
          });
        }
      }
    }
    const ep = prof.epigenetic_methylation;
    if (ep) {
      const mort = ep.mortality_cpgs ?? 0;
      const horvath = ep.horvath_cpgs?.length ?? 0;
      const cage = ep.cage_clock_count ?? 0;
      if (mort > 0 || horvath > 0 || cage > 0) {
        mortality_or_clock_dnam.push({
          symbol: prof.symbol,
          mortality_cpgs: mort,
          horvath_cpgs: horvath,
          cage_clock_count: cage,
        });
      }
    }
  }
  counter_aging_plasma.sort((a, b) =>
    Number(!a.protage) - Number(!b.protage)
    || Number(a.organ_clock === null) - Number(b.organ_clock === null)
    || cmpAscii(a.symbol, b.symbol),
  );
  mortality_or_clock_dnam.sort((a, b) =>
    (b.mortality_cpgs - a.mortality_cpgs)
    || (b.horvath_cpgs - a.horvath_cpgs)
    || (b.cage_clock_count - a.cage_clock_count)
    || cmpAscii(a.symbol, b.symbol),
  );

  const isHighRisk = single_cell_exposure.some(e => e.overlapping_risk)
    || single_cell_exposure.some(e => Math.max(e.arm_a_max_ncpm, e.arm_b_max_ncpm) >= 100)
    || shared_safety_events.length > 0
    || trial_stops.some(t => t.safety_stopped > 0)
    || (essential_seeds.arm_a.length > 0 && essential_seeds.arm_b.length > 0);
  const isCaution = single_cell_exposure.some(e => e.severity === 'moderate' || e.severity === 'high')
    || trial_stops.some(t => t.efficacy_stopped > 0)
    || essential_seeds.arm_a.length > 0
    || essential_seeds.arm_b.length > 0
    || oncology_only_seeds.arm_a.length > 0
    || oncology_only_seeds.arm_b.length > 0
    || mouse_lethal_seeds.both_arms;
  const overall_flag: ComboSafetyAudit['overall_flag'] = isHighRisk ? 'high_risk' : isCaution ? 'caution' : 'clear';

  const warnings: string[] = [];
  for (const e of single_cell_exposure) {
    if (e.overlapping_risk) {
      warnings.push(
        `Overlapping ${e.label.toLowerCase()} exposure: ${e.arm_a_gene} (${e.arm_a_max_ncpm.toFixed(1)} nCPM) and ${e.arm_b_gene} (${e.arm_b_max_ncpm.toFixed(1)} nCPM).`,
      );
    } else {
      const peakVal = Math.max(e.arm_a_max_ncpm, e.arm_b_max_ncpm);
      const peakGene = e.arm_a_max_ncpm >= e.arm_b_max_ncpm ? e.arm_a_gene : e.arm_b_gene;
      if (peakVal >= 100 && peakGene) {
        warnings.push(`High ${e.label.toLowerCase()} baseline expression on ${peakGene} (${peakVal.toFixed(1)} nCPM).`);
      } else if (e.severity === 'high' && peakGene) {
        warnings.push(`Elevated ${e.label.toLowerCase()} baseline expression on ${peakGene} (${peakVal.toFixed(1)} nCPM).`);
      }
    }
  }
  if (shared_safety_events.length > 0) {
    warnings.push(`Shared Open Targets safety liabilities on both arms: ${shared_safety_events.join(', ')}.`);
  }
  for (const t of trial_stops) {
    if (t.safety_stopped > 0) {
      const nctNote = t.top_nct ? `, e.g. ${t.top_nct}` : '';
      const plural = t.safety_stopped !== 1 ? 's' : '';
      warnings.push(`ClinicalTrials.gov safety stop on ${t.symbol} (${t.safety_stopped} trial${plural}${nctNote}).`);
    }
    if (t.efficacy_stopped > 0) {
      const nctNote = t.top_nct ? `, e.g. ${t.top_nct}` : '';
      const plural = t.efficacy_stopped !== 1 ? 's' : '';
      warnings.push(`ClinicalTrials.gov efficacy stop on ${t.symbol} (${t.efficacy_stopped} trial${plural}${nctNote}).`);
    }
  }
  if (essential_seeds.arm_a.length > 0 && essential_seeds.arm_b.length > 0) {
    warnings.push(
      `Both arms hit DepMap essential genes (${essential_seeds.arm_a.join(', ')} and ${essential_seeds.arm_b.join(', ')}).`,
    );
  } else if (essential_seeds.arm_a.length > 0 || essential_seeds.arm_b.length > 0) {
    const allEss = [...new Set([...essential_seeds.arm_a, ...essential_seeds.arm_b])].sort(cmpAscii);
    warnings.push(`DepMap essential seed target: ${allEss.join(', ')}.`);
  }
  if (oncology_only_seeds.arm_a.length > 0 || oncology_only_seeds.arm_b.length > 0) {
    const allOnc = [...new Set([...oncology_only_seeds.arm_a, ...oncology_only_seeds.arm_b])].sort(cmpAscii);
    warnings.push(`Oncology-only clinical precedence on seed target: ${allOnc.join(', ')}.`);
  }
  if (mouse_lethal_seeds.both_arms) {
    warnings.push(
      `Non-human IMPC/MGI mouse knockout lethality on both arms (${mouse_lethal_seeds.arm_a.join(', ')} and ${mouse_lethal_seeds.arm_b.join(', ')}).`,
    );
  }

  const pvA = resA.summary.pharmacovigilance ?? null;
  const pvB = resB.summary.pharmacovigilance ?? null;
  const shared_faers_events = sharedFaersEvents(pvA, pvB);
  const shared_pk_genes = sharedPkGenes(pvA, pvB);
  let finalFlag = overall_flag;
  if (pvA?.withdrawn && resA.compound) {
    warnings.push(`Arm A drug (${resA.compound.compound}) has a ChEMBL market withdrawal warning.`);
    finalFlag = 'high_risk';
  }
  if (pvB?.withdrawn && resB.compound) {
    warnings.push(`Arm B drug (${resB.compound.compound}) has a ChEMBL market withdrawal warning.`);
    finalFlag = 'high_risk';
  }
  if (pvA?.black_box_warning && resA.compound) {
    const tox = pvA.toxicity_classes.length ? ` (${pvA.toxicity_classes.slice(0, 3).join(', ')})` : '';
    warnings.push(`Arm A drug (${resA.compound.compound}) carries an FDA Black-Box Warning${tox}.`);
  }
  if (pvB?.black_box_warning && resB.compound) {
    const tox = pvB.toxicity_classes.length ? ` (${pvB.toxicity_classes.slice(0, 3).join(', ')})` : '';
    warnings.push(`Arm B drug (${resB.compound.compound}) carries an FDA Black-Box Warning${tox}.`);
  }
  if (shared_faers_events.length > 0) {
    warnings.push(`Shared FDA FAERS post-marketing adverse-event signals on both drugs: ${shared_faers_events.slice(0, 5).join(', ')}.`);
    if (finalFlag === 'clear') finalFlag = 'caution';
  }
  if (shared_pk_genes.length > 0) {
    warnings.push(
      `Shared ClinPGx PK/ADME clearance or transporter genes on both drugs (${shared_pk_genes.slice(0, 6).join(', ')}); monitor drug-drug pharmacokinetic interaction and plasma exposure.`,
    );
    if (finalFlag === 'clear') finalFlag = 'caution';
  }

  const strengths: string[] = [];
  if (shared_safety_events.length === 0) {
    strengths.push('No shared Open Targets safety liabilities across Arm A and Arm B seed targets.');
  }
  if (!single_cell_exposure.some(e => e.overlapping_risk)) {
    strengths.push('No overlapping critical single-cell toxicity exposure (>= 15 nCPM on both arms).');
  }
  if (pvA && pvB && shared_pk_genes.length === 0) {
    strengths.push('No shared ClinPGx CYP450 or transporter PK genes between Arm A and Arm B.');
  }
  if (!trial_stops.some(t => t.safety_stopped > 0)) {
    strengths.push('No safety-stopped ClinicalTrials.gov aging/age-disease trials on direct seed targets.');
  }
  if (essential_seeds.arm_a.length === 0 && essential_seeds.arm_b.length === 0) {
    strengths.push('Direct seed targets are non-essential in DepMap.');
  }
  if (oncology_only_seeds.arm_a.length === 0 && oncology_only_seeds.arm_b.length === 0) {
    strengths.push('No oncology-only seed targets.');
  }
  if (counter_aging_plasma.length > 0) {
    const plural = counter_aging_plasma.length !== 1 ? 's' : '';
    strengths.push(`${counter_aging_plasma.length} counter-aging blood plasma PD readout${plural} available for human trials.`);
  }
  if (mortality_or_clock_dnam.length > 0) {
    const plural = mortality_or_clock_dnam.length !== 1 ? 's' : '';
    strengths.push(`${mortality_or_clock_dnam.length} reached DNA methylation mortality or epigenetic clock gene${plural}.`);
  }

  return {
    overall_flag: finalFlag,
    warnings,
    strengths,
    single_cell_exposure,
    shared_safety_events,
    arm_a_safety_events,
    arm_b_safety_events,
    shared_faers_events,
    shared_pk_genes,
    arm_a_pv: compactDrugPv(pvA),
    arm_b_pv: compactDrugPv(pvB),
    trial_stops,
    essential_seeds,
    oncology_only_seeds,
    mouse_lethal_seeds,
    trial_pd_readouts: {
      counter_aging_plasma,
      mortality_or_clock_dnam,
    },
  };
}

export function computeCombinationCascade(
  cross: CrossSourceIndex,
  armA: ComboArmSpec,
  armB: ComboArmSpec,
  depth: 1 | 2 = 2,
  directOnly = false,
): ComboCascadeResult | { error: string } {
  const resA = computeCausalCascade(cross, {
    gene: armA.mode === 'gene' ? armA.gene : undefined,
    compound: armA.mode === 'compound' ? armA.compound : undefined,
    targets: armA.mode === 'multi_target' ? armA.targets : undefined,
    action: armA.action,
    depth,
    directOnly,
  });
  if ('error' in resA) return { error: `Arm A: ${resA.error}` };

  const resB = computeCausalCascade(cross, {
    gene: armB.mode === 'gene' ? armB.gene : undefined,
    compound: armB.mode === 'compound' ? armB.compound : undefined,
    targets: armB.mode === 'multi_target' ? armB.targets : undefined,
    action: armB.action,
    depth,
    directOnly,
  });
  if ('error' in resB) return { error: `Arm B: ${resB.error}` };

  const byId = new Map<string, [string, CrossSourceIndex['gene_profiles'][string]]>();
  for (const [entrez, prof] of Object.entries(cross.gene_profiles)) {
    byId.set(prof.id, [entrez, prof]);
  }
  const procNames = new Map(cross.processes.map(p => [p.id, p.name]));

  const armLabel = (res: CascadeResult) =>
    res.mode === 'compound' && res.compound
      ? res.compound.compound
      : res.mode === 'multi_target'
        ? res.seeds.slice(0, 4).map(s => `${s.symbol}${s.initial_state === 'decreased' ? '-' : '+'}`).join(' + ')
        : `${res.action === 'inhibit' ? 'Inhibit' : 'Activate'} ${res.seeds[0].symbol}`;

  const nodeMap = (res: CascadeResult) => {
    const out = new Map<string, { hop: number; state: PredictedState; paths: CascadeStep[][] }>();
    for (const s of res.seeds) out.set(s.id, { hop: 0, state: s.initial_state, paths: [] });
    for (const r of res.affected) {
      if (!out.has(r.id)) out.set(r.id, { hop: r.hop, state: r.predicted_state, paths: r.paths.slice(0, 2) });
    }
    return out;
  };

  const mapA = nodeMap(resA);
  const mapB = nodeMap(resB);
  const labelA = armLabel(resA);
  const labelB = armLabel(resB);

  const findInterceptions = (
    srcRes: CascadeResult,
    srcLabel: string,
    srcMap: ReturnType<typeof nodeMap>,
    partnerLabel: string,
    partnerMap: ReturnType<typeof nodeMap>,
  ): ComboLoopIntercept[] => {
    const seedSyms = new Set(srcRes.seeds.map(s => s.symbol));
    const partnerBySym = new Map<string, { hop: number; state: PredictedState }>();
    const srcBySym = new Map<string, { hop: number; state: PredictedState }>();
    for (const [nid, info] of partnerMap.entries()) {
      const hit = byId.get(nid);
      if (hit) partnerBySym.set(hit[1].symbol, info);
    }
    for (const [nid, info] of srcMap.entries()) {
      const hit = byId.get(nid);
      if (hit) srcBySym.set(hit[1].symbol, info);
    }

    const hits: ComboLoopIntercept[] = [];
    for (const loop of srcRes.feedback_loops) {
      const uniqueNonSeed = [...new Set(loop.nodes)].filter(n => !seedSyms.has(n));
      const intercepted: ComboLoopIntercept['intercepted_nodes'] = [];
      for (const sym of uniqueNonSeed) {
        const pInfo = partnerBySym.get(sym);
        if (!pInfo) continue;
        const sState = srcBySym.get(sym)?.state ?? null;
        const opposes = (sState === 'increased' && pInfo.state === 'decreased')
          || (sState === 'decreased' && pInfo.state === 'increased');
        intercepted.push({
          symbol: sym,
          source_state: sState,
          partner_state: pInfo.state,
          partner_hop: pInfo.hop,
          opposes,
        });
      }
      if (intercepted.length > 0) {
        const pmids = [...new Set(loop.steps.flatMap(s => s.pmids))].sort((x, y) => Number(x) - Number(y)).slice(0, 4);
        hits.push({
          source_arm: srcLabel,
          partner_arm: partnerLabel,
          loop_type: loop.loop_type,
          length: loop.length,
          nodes: loop.nodes,
          intercepted_nodes: intercepted,
          has_opposing_intercept: intercepted.some(n => n.opposes),
          pmids,
        });
      }
    }
    hits.sort((a, b) =>
      Number(!a.has_opposing_intercept) - Number(!b.has_opposing_intercept)
      || Number(a.loop_type !== 'negative') - Number(b.loop_type !== 'negative')
      || a.length - b.length
      || a.nodes.join('>').localeCompare(b.nodes.join('>')),
    );
    return hits;
  };

  const intAB = findInterceptions(resA, labelA, mapA, labelB, mapB);
  const intBA = findInterceptions(resB, labelB, mapB, labelA, mapA);
  const loopInterceptSyms = new Set(
    [...intAB, ...intBA].flatMap(item => item.intercepted_nodes.map(n => n.symbol)),
  );

  const genes: ComboGeneRow[] = [];
  const counts: Record<ComboCategory, number> = { convergent: 0, opposing: 0, mixed_shared: 0, only_a: 0, only_b: 0 };
  const senConv = { induces_increased: 0, induces_decreased: 0, inhibits_increased: 0, inhibits_decreased: 0 };

  const allNids = [...new Set([...mapA.keys(), ...mapB.keys()])].sort();
  for (const nid of allNids) {
    const hit = byId.get(nid);
    if (!hit) continue;
    const [entrez, prof] = hit;
    const ia = mapA.get(nid);
    const ib = mapB.get(nid);
    const sa = ia?.state ?? null;
    const sb = ib?.state ?? null;
    let category: ComboCategory;
    if (ia && ib) {
      if (sa === sb && (sa === 'increased' || sa === 'decreased')) {
        category = 'convergent';
        if (prof.cellage_effect === 'Induces' && sa === 'increased') senConv.induces_increased += 1;
        else if (prof.cellage_effect === 'Induces' && sa === 'decreased') senConv.induces_decreased += 1;
        else if (prof.cellage_effect === 'Inhibits' && sa === 'increased') senConv.inhibits_increased += 1;
        else if (prof.cellage_effect === 'Inhibits' && sa === 'decreased') senConv.inhibits_decreased += 1;
      } else if ((sa === 'increased' && sb === 'decreased') || (sa === 'decreased' && sb === 'increased')) {
        category = 'opposing';
      } else {
        category = 'mixed_shared';
      }
    } else if (ia) {
      category = 'only_a';
    } else {
      category = 'only_b';
    }
    counts[category] += 1;
    genes.push({
      id: nid,
      symbol: prof.symbol,
      entrez,
      category,
      arm_a_hop: ia?.hop ?? null,
      arm_a_state: sa,
      arm_b_hop: ib?.hop ?? null,
      arm_b_state: sb,
      in_intercepted_loop: loopInterceptSyms.has(prof.symbol),
      cellage_effect: prof.cellage_effect,
      cellage_cancer: prof.cellage_cancer,
      clinical_stage: prof.clinical?.max_clinical_stage ?? null,
      processes: prof.processes,
      arm_a_path: ia?.paths[0] ?? [],
      arm_b_path: ib?.paths[0] ?? [],
    });
  }

  const catOrder: Record<ComboCategory, number> = { opposing: 0, convergent: 1, mixed_shared: 2, only_a: 3, only_b: 4 };
  genes.sort((a, b) =>
    catOrder[a.category] - catOrder[b.category]
    || Number(!a.in_intercepted_loop) - Number(!b.in_intercepted_loop)
    || Math.min(a.arm_a_hop ?? 9, a.arm_b_hop ?? 9) - Math.min(b.arm_a_hop ?? 9, b.arm_b_hop ?? 9)
    || a.symbol.localeCompare(b.symbol),
  );

  const procsA = new Set(resA.reached_processes.map(p => p.id));
  const procsB = new Set(resB.reached_processes.map(p => p.id));
  const toProcList = (ids: string[]) => ids
    .map(id => ({ id, name: procNames.get(id) ?? id }))
    .sort((a, b) => a.name.localeCompare(b.name));

  const edgeMap = new Map<string, CascadeResult['edges'][number] & { arms: ('arm_a' | 'arm_b')[] }>();
  for (const [armTag, res] of [['arm_a', resA], ['arm_b', resB]] as const) {
    for (const edge of res.edges) {
      const k = `${edge.from_id}|${edge.to_id}`;
      const existing = edgeMap.get(k);
      if (!existing) edgeMap.set(k, { ...edge, arms: [armTag] });
      else if (!existing.arms.includes(armTag)) existing.arms.push(armTag);
    }
  }

  const safety_audit = buildCombinationSafetyAudit(resA, resB, genes, byId);

  return {
    depth,
    direct_only: directOnly,
    arm_a: { label: labelA, mode: resA.mode, action: resA.action, compound: resA.compound, seeds: resA.seeds, summary: resA.summary },
    arm_b: { label: labelB, mode: resB.mode, action: resB.action, compound: resB.compound, seeds: resB.seeds, summary: resB.summary },
    disclaimer: 'Dual-perturbation comparison overlays two curated SIGNOR 4.0 human causal cascades without modeling dose ratios, pharmacokinetics or synergistic kinetics.',
    summary: {
      union_genes: genes.length,
      shared_genes: counts.convergent + counts.opposing + counts.mixed_shared,
      convergent: counts.convergent,
      opposing: counts.opposing,
      mixed_shared: counts.mixed_shared,
      only_a: counts.only_a,
      only_b: counts.only_b,
      loops_a_intercepted_by_b: intAB.length,
      loops_b_intercepted_by_a: intBA.length,
      convergent_senescence_balance: senConv,
    },
    hallmark_expansion: {
      total_union: new Set([...procsA, ...procsB]).size,
      shared: toProcList([...procsA].filter(id => procsB.has(id))),
      only_a: toProcList([...procsA].filter(id => !procsB.has(id))),
      only_b: toProcList([...procsB].filter(id => !procsA.has(id))),
    },
    loop_interceptions: {
      a_intercepted_by_b: intAB.slice(0, 20),
      b_intercepted_by_a: intBA.slice(0, 20),
    },
    safety_audit,
    edges: [...edgeMap.values()].sort((a, b) => a.from.localeCompare(b.from) || a.to.localeCompare(b.to)),
    genes,
  };
}

export interface CompoundScreenRow {
  compound: string;
  db: string;
  compound_id: string;
  drugage: DrugAgeSummary | null;
  targets: { symbol: string; id: string; polarity: CausalPolarity }[];
  reached_genes: number;
  hallmarks_reached: number;
  increased: number;
  decreased: number;
  conflicting: number;
  feedback_loops: number;
  senescence_anti: number;
  senescence_pro: number;
  senmayo_down: number;
  senmayo_up: number;
  processes: string[];
  partner_metrics?: {
    opposing_loop_hits: number;
    total_loop_hits: number;
    convergent_genes: number;
    opposing_genes: number;
    unique_added_genes: number;
    hallmarks_added: number;
    shared_direct_target: boolean;
  };
}

export interface CompoundScreenResult {
  depth: 1 | 2;
  total_compounds: number;
  matched: number;
  anchor: {
    compound: string;
    drugage: DrugAgeSummary | null;
    targets: { symbol: string; id: string; polarity: CausalPolarity }[];
    reached_genes: number;
    hallmarks_reached: number;
    feedback_loops: number;
  } | null;
  rows: CompoundScreenRow[];
}

export type ScreenSortKey = 'hallmarks' | 'genes' | 'senmayo' | 'anti_senescence' | 'low_loops' | 'loops' | 'breadth' | 'convergent';

export function computeCompoundScreen(
  cross: CrossSourceIndex,
  opts: {
    anchorCompound?: string;
    excludeSharedTarget?: boolean;
    drugageOnly?: boolean;
    hallmark?: string;
    q?: string;
    sort?: ScreenSortKey;
    depth?: 1 | 2;
  } = {},
): CompoundScreenResult | { error: string } {
  const depth: 1 | 2 = opts.depth === 1 ? 1 : 2;
  const excludeShared = opts.excludeSharedTarget ?? true;
  const byId = new Map<string, CrossSourceIndex['gene_profiles'][string]>();
  for (const prof of Object.values(cross.gene_profiles)) byId.set(prof.id, prof);

  const adj = new Map<string, CausalInteraction[]>();
  for (const edge of cross.causal_interactions ?? []) {
    let list = adj.get(edge.from_id);
    if (!list) { list = []; adj.set(edge.from_id, list); }
    list.push(edge);
  }

  const byCompound = new Map<string, NonNullable<CrossSourceIndex['chemical_modulators']>>();
  for (const m of cross.chemical_modulators ?? []) {
    let list = byCompound.get(m.compound);
    if (!list) { list = []; byCompound.set(m.compound, list); }
    list.push(m);
  }

  interface InternalProfile {
    compound: string;
    db: string;
    compound_id: string;
    drugage: DrugAgeSummary | null;
    targets: { symbol: string; id: string; polarity: CausalPolarity }[];
    seedIds: Set<string>;
    stateMap: Map<string, PredictedState>;
    processes: Set<string>;
    reached_genes: number;
    increased: number;
    decreased: number;
    conflicting: number;
    loopTuples: string[][];
    senescence_anti: number;
    senescence_pro: number;
    senmayo_down: number;
    senmayo_up: number;
  }

  const allProfiles = new Map<string, InternalProfile>();
  for (const [cname, mods] of byCompound.entries()) {
    const seedIds = new Set<string>();
    const stateMap = new Map<string, PredictedState>();
    const seeds = mods.map(m => {
      const s = edgeSign(m.polarity);
      seedIds.add(m.gene_id);
      stateMap.set(m.gene_id, stateLabel(new Set([s])));
      return { id: m.gene_id, symbol: m.gene, sign: s, polarity: m.polarity };
    });

    const reachedSigns = new Map<string, Set<number>>();
    const hop1 = new Set<string>();
    const addSign = (nid: string, sig: number) => {
      let set = reachedSigns.get(nid);
      if (!set) { set = new Set(); reachedSigns.set(nid, set); }
      set.add(sig);
    };

    for (const seed of seeds) {
      for (const e of adj.get(seed.id) ?? []) {
        if (seedIds.has(e.to_id)) continue;
        hop1.add(e.to_id);
        addSign(e.to_id, seed.sign * edgeSign(e.polarity));
      }
    }
    if (depth >= 2) {
      for (const nid of hop1) {
        const nsigns = reachedSigns.get(nid) ?? new Set([0]);
        for (const e of adj.get(nid) ?? []) {
          if (seedIds.has(e.to_id) || hop1.has(e.to_id)) continue;
          const es = edgeSign(e.polarity);
          for (const ns of nsigns) addSign(e.to_id, ns * es);
        }
      }
    }

    const processes = new Set<string>();
    let inc = 0, dec = 0, conf = 0, antiSen = 0, proSen = 0, smDown = 0, smUp = 0;
    for (const [nid, signs] of reachedSigns.entries()) {
      const st = stateLabel(signs);
      stateMap.set(nid, st);
      if (st === 'increased') inc += 1;
      else if (st === 'decreased') dec += 1;
      else conf += 1;
      const prof = byId.get(nid);
      if (!prof) continue;
      for (const pid of prof.processes) processes.add(pid);
      if (st === 'increased') {
        if (prof.cellage_effect === 'Inhibits') antiSen += 1;
        else if (prof.cellage_effect === 'Induces') proSen += 1;
        if (prof.senmayo) smUp += 1;
      } else if (st === 'decreased') {
        if (prof.cellage_effect === 'Induces') antiSen += 1;
        else if (prof.cellage_effect === 'Inhibits') proSen += 1;
        if (prof.senmayo) smDown += 1;
      }
    }

    const loopTuples: string[][] = [];
    const seenLoops = new Set<string>();
    for (const seed of seeds) {
      for (const e1 of adj.get(seed.id) ?? []) {
        const mid = e1.to_id;
        if (mid === seed.id) continue;
        for (const e2 of adj.get(mid) ?? []) {
          if (e2.to_id === seed.id) {
            const k = `${seed.id}|${mid}`;
            if (!seenLoops.has(k)) { seenLoops.add(k); loopTuples.push([e1.from, e1.to]); }
          } else if (e2.to_id !== mid) {
            for (const e3 of adj.get(e2.to_id) ?? []) {
              if (e3.to_id === seed.id) {
                const k3 = `${seed.id}|${mid}|${e2.to_id}`;
                if (!seenLoops.has(k3)) { seenLoops.add(k3); loopTuples.push([e1.from, e1.to, e2.to]); }
              }
            }
          }
        }
      }
    }

    allProfiles.set(cname, {
      compound: cname,
      db: mods[0].db,
      compound_id: mods[0].compound_id,
      drugage: mods[0].drugage,
      targets: seeds.map(s => ({ symbol: s.symbol, id: s.id, polarity: s.polarity })),
      seedIds,
      stateMap,
      processes,
      reached_genes: reachedSigns.size,
      increased: inc,
      decreased: dec,
      conflicting: conf,
      loopTuples,
      senescence_anti: antiSen,
      senescence_pro: proSen,
      senmayo_down: smDown,
      senmayo_up: smUp,
    });
  }

  let anchorProf: InternalProfile | null = null;
  if (opts.anchorCompound?.trim()) {
    const needle = opts.anchorCompound.trim().toLowerCase();
    for (const p of allProfiles.values()) {
      if (p.compound.toLowerCase() === needle || p.drugage?.name.toLowerCase() === needle) {
        anchorProf = p;
        break;
      }
    }
    if (!anchorProf) return { error: `No curated SIGNOR compound matches anchor "${opts.anchorCompound.trim()}".` };
  }

  const anchorSymState = new Map<string, PredictedState>();
  const anchorSeedSyms = new Set<string>();
  if (anchorProf) {
    for (const t of anchorProf.targets) anchorSeedSyms.add(t.symbol);
    for (const [nid, st] of anchorProf.stateMap.entries()) {
      const p = byId.get(nid);
      if (p) anchorSymState.set(p.symbol, st);
    }
  }

  const term = (opts.q ?? '').trim().toLowerCase();
  const rows: CompoundScreenRow[] = [];
  for (const prof of allProfiles.values()) {
    if (anchorProf && prof.compound === anchorProf.compound) continue;
    const sharesTarget = anchorProf ? [...prof.seedIds].some(id => anchorProf!.seedIds.has(id)) : false;
    if (anchorProf && excludeShared && sharesTarget) continue;
    if (opts.drugageOnly && !prof.drugage) continue;
    if (opts.hallmark && !prof.processes.has(opts.hallmark)) continue;
    if (term) {
      const hit = prof.compound.toLowerCase().includes(term)
        || (prof.drugage?.name.toLowerCase().includes(term) ?? false)
        || prof.targets.some(t => t.symbol.toLowerCase().includes(term));
      if (!hit) continue;
    }

    const row: CompoundScreenRow = {
      compound: prof.compound,
      db: prof.db,
      compound_id: prof.compound_id,
      drugage: prof.drugage,
      targets: prof.targets,
      reached_genes: prof.reached_genes,
      hallmarks_reached: prof.processes.size,
      increased: prof.increased,
      decreased: prof.decreased,
      conflicting: prof.conflicting,
      feedback_loops: prof.loopTuples.length,
      senescence_anti: prof.senescence_anti,
      senescence_pro: prof.senescence_pro,
      senmayo_down: prof.senmayo_down,
      senmayo_up: prof.senmayo_up,
      processes: [...prof.processes].sort(),
    };

    if (anchorProf) {
      const candSymState = new Map<string, PredictedState>();
      for (const [nid, st] of prof.stateMap.entries()) {
        const p = byId.get(nid);
        if (p) candSymState.set(p.symbol, st);
      }
      let oppLoops = 0, totLoops = 0;
      for (const lp of anchorProf.loopTuples) {
        const nonSeed = lp.filter(s => !anchorSeedSyms.has(s));
        let hitAny = false, hitOpp = false;
        for (const sym of nonSeed) {
          const pst = candSymState.get(sym);
          if (!pst) continue;
          hitAny = true;
          const ast = anchorSymState.get(sym);
          if ((ast === 'increased' && pst === 'decreased') || (ast === 'decreased' && pst === 'increased')) {
            hitOpp = true;
          }
        }
        if (hitAny) totLoops += 1;
        if (hitOpp) oppLoops += 1;
      }
      let conv = 0, opp = 0, uniqueB = 0;
      for (const [nid, stB] of prof.stateMap.entries()) {
        const stA = anchorProf.stateMap.get(nid);
        if (!stA) { uniqueB += 1; continue; }
        if (stA === stB && (stA === 'increased' || stA === 'decreased')) conv += 1;
        else if ((stA === 'increased' && stB === 'decreased') || (stA === 'decreased' && stB === 'increased')) opp += 1;
      }
      let hallmarksAdded = 0;
      for (const pid of prof.processes) if (!anchorProf.processes.has(pid)) hallmarksAdded += 1;
      row.partner_metrics = {
        opposing_loop_hits: oppLoops,
        total_loop_hits: totLoops,
        convergent_genes: conv,
        opposing_genes: opp,
        unique_added_genes: uniqueB,
        hallmarks_added: hallmarksAdded,
        shared_direct_target: sharesTarget,
      };
    }
    rows.push(row);
  }

  const sort = opts.sort ?? (anchorProf ? 'loops' : 'hallmarks');
  if (anchorProf) {
    if (sort === 'breadth') {
      rows.sort((a, b) =>
        (b.partner_metrics!.unique_added_genes - a.partner_metrics!.unique_added_genes)
        || (b.partner_metrics!.hallmarks_added - a.partner_metrics!.hallmarks_added)
        || (b.partner_metrics!.opposing_loop_hits - a.partner_metrics!.opposing_loop_hits)
        || a.compound.localeCompare(b.compound));
    } else if (sort === 'convergent') {
      rows.sort((a, b) =>
        (b.partner_metrics!.convergent_genes - a.partner_metrics!.convergent_genes)
        || (b.partner_metrics!.opposing_loop_hits - a.partner_metrics!.opposing_loop_hits)
        || a.compound.localeCompare(b.compound));
    } else {
      rows.sort((a, b) =>
        (b.partner_metrics!.opposing_loop_hits - a.partner_metrics!.opposing_loop_hits)
        || (b.partner_metrics!.total_loop_hits - a.partner_metrics!.total_loop_hits)
        || (b.partner_metrics!.convergent_genes - a.partner_metrics!.convergent_genes)
        || (b.partner_metrics!.unique_added_genes - a.partner_metrics!.unique_added_genes)
        || a.compound.localeCompare(b.compound));
    }
  } else {
    if (sort === 'senmayo') {
      rows.sort((a, b) => (b.senmayo_down - a.senmayo_down) || (a.senmayo_up - b.senmayo_up) || (b.hallmarks_reached - a.hallmarks_reached) || a.compound.localeCompare(b.compound));
    } else if (sort === 'anti_senescence') {
      rows.sort((a, b) => ((b.senescence_anti - b.senescence_pro) - (a.senescence_anti - a.senescence_pro)) || (b.senescence_anti - a.senescence_anti) || a.compound.localeCompare(b.compound));
    } else if (sort === 'genes') {
      rows.sort((a, b) => (b.reached_genes - a.reached_genes) || (b.hallmarks_reached - a.hallmarks_reached) || a.compound.localeCompare(b.compound));
    } else if (sort === 'low_loops') {
      rows.sort((a, b) => (a.feedback_loops - b.feedback_loops) || (b.hallmarks_reached - a.hallmarks_reached) || (b.reached_genes - a.reached_genes) || a.compound.localeCompare(b.compound));
    } else {
      rows.sort((a, b) => (b.hallmarks_reached - a.hallmarks_reached) || (b.reached_genes - a.reached_genes) || a.compound.localeCompare(b.compound));
    }
  }

  return {
    depth,
    total_compounds: allProfiles.size,
    matched: rows.length,
    anchor: anchorProf ? {
      compound: anchorProf.compound,
      drugage: anchorProf.drugage,
      targets: anchorProf.targets,
      reached_genes: anchorProf.reached_genes,
      hallmarks_reached: anchorProf.processes.size,
      feedback_loops: anchorProf.loopTuples.length,
    } : null,
    rows,
  };
}
