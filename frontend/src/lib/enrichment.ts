import type {
  CausalInteraction,
  ChemicalModulator,
  CompactDrugPv,
  CrossSourceIndex,
  DrugBbbProfile,
  DrugPharmacovigilanceProfile,
  DrugSenolyticProfile,
  GapCandidate,
  GeneProfile,
  LincsDrugProfile,
  MapSnapshot,
} from './api';
import { resolveGene } from './reactionGenes';

export interface EnrichmentRow {
  id: string;
  name: string;
  overlap: number;
  background: number;
  fold_enrichment: number;
  p_value: number;
  fdr: number;
  genes: string[];
}

export interface SwitchpointHit {
  id: string;
  name: string;
  diagram: string;
  glyph: string;
  matched_genes: string[];
  matched_induces: string[];
  matched_inhibits: string[];
  total_induces: number;
  total_inhibits: number;
}

export interface InternalPhysicalPair {
  relation_id: string;
  genes: [string, string];
  assays: number;
  papers: number;
}

export interface SenMayoBenchmark {
  panel_size: number;
  atlas_panel_overlap: number;
  total_matched: number;
  atlas_matched: {
    symbol: string;
    id: string;
    state: string;
    classification: string;
    cellage_effect: string | null;
    clinical_stage: string | null;
  }[];
  external_sasp_matched: {
    symbol: string;
    state: string;
    classification: string;
  }[];
}

export interface UpstreamRegulatorHit {
  symbol: string;
  id: string;
  in_query: boolean;
  total_hits: number;
  activates_genes: string[];
  inhibits_genes: string[];
  mixed_genes: string[];
}

export interface LincsListConcordance {
  lincs_name: string;
  down_in_query: string[];
  up_in_query: string[];
  net_suppression: number;
  senmayo_net: number;
  reverses_organs: string[];
  aggravates_organs: string[];
  concordance: 'confirmed' | 'mixed' | 'divergent' | 'no_overlap';
}

export interface LincsSignatureConcordance {
  lincs_name: string;
  reverses_up: string[];
  reverses_down: string[];
  aggravates_up: string[];
  aggravates_down: string[];
  total_reversed: number;
  total_aggravated: number;
  net_reversal: number;
  senmayo_net: number;
  reverses_organs: string[];
  aggravates_organs: string[];
  concordance: 'confirmed' | 'mixed' | 'divergent' | 'no_overlap';
}

export interface LincsEmpiricalHit {
  compound: string;
  lincs_name: string;
  compound_key: string;
  catalog_sources: string[];
  is_clinical: boolean;
  max_stage: string | null;
  reverses_up: string[];
  reverses_down: string[];
  aggravates_up: string[];
  aggravates_down: string[];
  total_reversed: number;
  total_aggravated: number;
  net_reversal: number;
  bidirectional: boolean;
  senmayo_net: number;
  reverses_organs: string[];
  aggravates_organs: string[];
  exercise_concordance?: LincsDrugProfile['exercise_concordance'];
  bbb?: DrugBbbProfile | null;
  pv?: CompactDrugPv | null;
}

export interface RepurposingCompoundHit {
  compound: string;
  db: string;
  compound_id: string;
  is_clinical: boolean;
  max_stage: string | null;
  non_oncology: boolean;
  drugage: ChemicalModulator['drugage'];
  targets: { symbol: string; polarity: CausalInteraction['polarity'] }[];
  decreased_genes: string[];
  increased_genes: string[];
  conflicting_genes: string[];
  total_directional: number;
  lincs?: LincsListConcordance | null;
  pv?: CompactDrugPv | null;
  safety_risk: 'low' | 'moderate' | 'high';
  safety_flags: string[];
  crispri_sasp: 'suppresses' | 'induces' | null;
}

export interface HumanInterventionOverlap {
  id: string;
  label: string;
  overlap: number;
  background: number;
  p_value: number;
  genes: string[];
}

export interface BidirectionalInterventionAlignment {
  id: string;
  label: string;
  concordant: number;
  opposite: number;
  net: number;
  concordant_genes: string[];
  opposite_genes: string[];
}

export interface GeneSetEnrichment {
  background: { universe_size: number; description: string };
  input_count: number;
  matched_count: number;
  matched_genes: GeneProfile[];
  unmatched_terms: string[];
  senescence_enrichment: EnrichmentRow[];
  genage_basis_enrichment: EnrichmentRow[];
  process_enrichment: EnrichmentRow[];
  organ_enrichment: EnrichmentRow[];
  human_intervention_alignment?: HumanInterventionOverlap[];
  single_cell_and_wave_enrichment?: EnrichmentRow[];
  switchpoint_reactions: SwitchpointHit[];
  gap_candidates_hit: GapCandidate[];
  internal_causal_edges: CausalInteraction[];
  internal_physical_pairs: InternalPhysicalPair[];
  chemical_modulators: ChemicalModulator[];
  upstream_regulators: UpstreamRegulatorHit[];
  repurposing_compounds: RepurposingCompoundHit[];
  senmayo_benchmark: SenMayoBenchmark;
}

// Precompute log-factorials up to 1,200 for exact double-precision hypergeometric p-values.
const logFact: number[] = [0];
for (let i = 1; i <= 1200; i++) {
  logFact[i] = logFact[i - 1] + Math.log(i);
}

function logChoose(n: number, k: number): number {
  if (k < 0 || k > n) return -Infinity;
  return logFact[n] - logFact[k] - logFact[n - k];
}

export function fisherRightTail(overlap: number, setSize: number, querySize: number, universe: number): number {
  if (overlap <= 0 || setSize <= 0 || querySize <= 0 || universe <= 0) return 1;
  const maxK = Math.min(setSize, querySize);
  const logDenom = logChoose(universe, querySize);
  const terms: number[] = [];
  let maxLog = -Infinity;
  for (let k = overlap; k <= maxK; k++) {
    const val = logChoose(setSize, k) + logChoose(universe - setSize, querySize - k) - logDenom;
    terms.push(val);
    if (val > maxLog) maxLog = val;
  }
  if (!Number.isFinite(maxLog)) return 0;
  let sum = 0;
  for (const val of terms) sum += Math.exp(val - maxLog);
  return Math.min(1, Math.exp(maxLog) * sum);
}

export function benjaminiHochberg(pValues: number[]): number[] {
  const m = pValues.length;
  if (!m) return [];
  const indexed = pValues.map((p, i) => ({ p, i })).sort((a, b) => a.p - b.p);
  const out = new Array<number>(m).fill(1);
  let running = 1;
  for (let r = m - 1; r >= 0; r--) {
    const rank = r + 1;
    running = Math.min(running, (indexed[r].p * m) / rank);
    out[indexed[r].i] = Math.min(1, running);
  }
  return out;
}

const CRITICAL_HPA_CELLS: readonly [string, string][] = [
  ['platelets', 'Platelets'],
  ['cardiomyocytes', 'Cardiomyocytes'],
  ['brain_neurons', 'Brain neurons'],
  ['hepatocytes', 'Hepatocytes'],
];

const HUMAN_AGING_ORGANS: readonly { key: string; label: string; clocks: string[] }[] = [
  { key: 'brain', label: 'Brain', clocks: ['brain'] },
  { key: 'immune', label: 'Immune & blood', clocks: ['immune'] },
  { key: 'vascular', label: 'Vascular & artery', clocks: ['artery'] },
  { key: 'heart', label: 'Heart', clocks: ['heart'] },
  { key: 'liver', label: 'Liver', clocks: ['liver'] },
  { key: 'kidney', label: 'Kidney', clocks: ['kidney'] },
  { key: 'lung', label: 'Lung', clocks: ['lung'] },
  { key: 'muscle', label: 'Skeletal muscle', clocks: ['muscle'] },
  { key: 'adipose', label: 'Adipose', clocks: ['adipose'] },
  { key: 'skin', label: 'Skin', clocks: [] },
];

const SALT_SUFFIX_RE = /\s+(anhydrous|hydrochloride|dihydrochloride|mesylate|dimesylate|maleate|sodium|disodium|potassium|sulfate|citrate|carbonate|fumarate|tartrate|tosylate|calcium|acetate|benzoate|phosphate|pamoate|pidolate|propanediol|l-proline|hemifumarate|succinate|malate|besylate|bromide|chloride|nitrate|gluconate|lactate|oxalate|triflate|tromethamine|olamine|meglumine)$/i;

export function canonicalCompoundKey(raw: string): string {
  let k = raw.trim().toLowerCase();
  // Strip up to two trailing salt/formulation words so e.g. Lithium carbonate & Lithium citrate merge cleanly.
  for (let i = 0; i < 2; i++) {
    const next = k.replace(SALT_SUFFIX_RE, '').trim();
    if (next === k || next.length < 4) break;
    k = next;
  }
  return k;
}

const PV_SYNONYMS: Record<string, string> = {
  sirolimus: 'rapamycin',
  rapamycin: 'sirolimus',
  'acetylsalicylic acid': 'aspirin',
  aspirin: 'acetylsalicylic acid',
};

export function lookupDrugPv(
  cross: CrossSourceIndex,
  compoundName: string,
): DrugPharmacovigilanceProfile | null {
  const pvMap = cross.drug_pharmacovigilance;
  if (!pvMap) return null;
  const key = canonicalCompoundKey(compoundName);
  if (pvMap[key]) return pvMap[key];
  const alt = PV_SYNONYMS[key];
  if (alt && pvMap[alt]) return pvMap[alt];
  return null;
}

export function lookupDrugBbb(
  cross: CrossSourceIndex,
  compoundName: string,
): DrugBbbProfile | null {
  const bbbMap = cross.drug_bbb;
  if (!bbbMap) return null;
  const key = canonicalCompoundKey(compoundName);
  if (bbbMap[key]) return bbbMap[key];
  const alt = PV_SYNONYMS[key];
  if (alt && bbbMap[alt]) return bbbMap[alt];
  return null;
}

export function lookupDrugSenolytic(
  cross: CrossSourceIndex,
  compoundName: string,
): DrugSenolyticProfile | null {
  const senMap = cross.drug_senolytics;
  if (!senMap) return null;
  const key = canonicalCompoundKey(compoundName);
  if (senMap[key]) return senMap[key];
  const alt = PV_SYNONYMS[key];
  if (alt && senMap[alt]) return senMap[alt];
  return null;
}

export function compactDrugPv(pv: DrugPharmacovigilanceProfile | null): CompactDrugPv | null {
  if (!pv) return null;
  return {
    chembl_id: pv.chembl_id,
    withdrawn: pv.withdrawn,
    black_box_warning: pv.black_box_warning,
    toxicity_classes: pv.toxicity_classes.slice(0, 4),
    faers_total_signals: pv.faers_total_signals,
    top_faers_events: pv.top_faers_events.slice(0, 5),
    pgx_variant_count: pv.pgx_variant_count,
    pgx_genes: pv.pgx_genes.slice(0, 10),
  };
}

const PK_ADME_PREFIXES = [
  'CYP', 'UGT', 'SLCO', 'SLC', 'ABCB', 'ABCG', 'ABCC', 'NAT',
  'TPMT', 'DPYD', 'NUDT15', 'COMT', 'VKORC1', 'G6PD', 'CES',
  'SULT', 'FMO', 'GST', 'NR1I2', 'POR',
];

export function sharedPkGenes(
  pvA: DrugPharmacovigilanceProfile | CompactDrugPv | null,
  pvB: DrugPharmacovigilanceProfile | CompactDrugPv | null,
): string[] {
  if (!pvA || !pvB) return [];
  const isPk = (g: string) => PK_ADME_PREFIXES.some(p => g.startsWith(p));
  const aSet = new Set((pvA.pgx_genes ?? []).filter(isPk));
  const out: string[] = [];
  for (const g of pvB.pgx_genes ?? []) {
    if (isPk(g) && aSet.has(g)) out.push(g);
  }
  return [...new Set(out)].sort();
}

export function sharedFaersEvents(
  pvA: DrugPharmacovigilanceProfile | CompactDrugPv | null,
  pvB: DrugPharmacovigilanceProfile | CompactDrugPv | null,
): string[] {
  if (!pvA || !pvB) return [];
  const aMap = new Map<string, string>();
  for (const e of pvA.top_faers_events ?? []) aMap.set(e.name.toLowerCase(), e.name);
  const shared: string[] = [];
  for (const e of pvB.top_faers_events ?? []) {
    const hit = aMap.get(e.name.toLowerCase());
    if (hit) shared.push(hit);
  }
  return [...new Set(shared)].sort();
}

export function buildLincsLookup(cross: CrossSourceIndex): Map<string, LincsDrugProfile> {
  const lookup = new Map<string, LincsDrugProfile>();
  for (const [key, rec] of Object.entries(cross.lincs_l1000_drugs ?? {})) {
    lookup.set(key, rec);
    for (const alt of rec.alt_keys ?? []) lookup.set(alt, rec);
    const lkey = canonicalCompoundKey(rec.lincs_name);
    if (!lookup.has(lkey)) lookup.set(lkey, rec);
  }
  return lookup;
}

function scoreLincsBidirectional(
  rec: LincsDrugProfile,
  upSyms: Set<string>,
  downSyms: Set<string>,
): LincsSignatureConcordance {
  const upSet = new Set(rec.up_genes);
  const dnSet = new Set(rec.down_genes);
  const revUp = [...upSyms].filter(g => dnSet.has(g)).sort();
  const revDn = [...downSyms].filter(g => upSet.has(g)).sort();
  const aggUp = [...upSyms].filter(g => upSet.has(g)).sort();
  const aggDn = [...downSyms].filter(g => dnSet.has(g)).sort();
  const totRev = revUp.length + revDn.length;
  const totAgg = aggUp.length + aggDn.length;
  const net = totRev - totAgg;
  const concordance: LincsSignatureConcordance['concordance'] =
    net >= 2 || (totRev >= 2 && totAgg === 0)
      ? 'confirmed'
      : net <= -2
        ? 'divergent'
        : totRev + totAgg > 0
          ? 'mixed'
          : 'no_overlap';
  return {
    lincs_name: rec.lincs_name,
    reverses_up: revUp,
    reverses_down: revDn,
    aggravates_up: aggUp,
    aggravates_down: aggDn,
    total_reversed: totRev,
    total_aggravated: totAgg,
    net_reversal: net,
    senmayo_net: rec.senmayo_net,
    reverses_organs: rec.reverses_organs,
    aggravates_organs: rec.aggravates_organs,
    concordance,
  };
}

export function formatCompoundName(raw: string): string {
  const trimmed = raw.trim();
  if (!trimmed) return '';
  let out = trimmed;
  if (trimmed.length >= 5 && trimmed === trimmed.toUpperCase() && /[A-Z]{4,}/.test(trimmed) && !/^(CID|CHEMBL|NSC|BAY|BMS|GSK|LY|MK|PF|SB|VX)\b/.test(trimmed)) {
    out = trimmed.toLowerCase();
    for (let i = 0; i < 2; i++) {
      const stripped = out.replace(SALT_SUFFIX_RE, '').trim();
      if (stripped === out || stripped.length < 4) break;
      out = stripped;
    }
    out = out.replace(/^[a-z]/, c => c.toUpperCase());
  }
  if (out.length > 42) return out.slice(0, 39).trimEnd() + '...';
  return out;
}

export function formatClinicalStage(stage: string | null): string {
  if (!stage) return 'Research';
  const map: Record<string, string> = {
    APPROVAL: 'Approved',
    PHASE_4: 'Approved',
    PHASE_3: 'Phase 3',
    PHASE_2_3: 'Phase 2/3',
    PHASE_2: 'Phase 2',
    PHASE_1_2: 'Phase 1/2',
    PHASE_1: 'Phase 1',
  };
  return map[stage] ?? stage.replaceAll('_', ' ');
}

interface UnifiedCompoundSeed {
  compound: string;
  db: string;
  compound_id: string;
  is_clinical: boolean;
  max_stage: string | null;
  non_oncology: boolean;
  drugage: ChemicalModulator['drugage'];
  targets: { gene_id: string; symbol: string; polarity: CausalInteraction['polarity'] }[];
}

function buildUnifiedCompoundCatalog(cross: CrossSourceIndex): UnifiedCompoundSeed[] {
  const byKey = new Map<string, UnifiedCompoundSeed>();
  for (const cd of cross.clinical_drugs ?? []) {
    const directional = cd.targets.filter(t => t.polarity === 'activates' || t.polarity === 'inhibits');
    if (!directional.length) continue;
    const key = canonicalCompoundKey(cd.compound);
    const existing = byKey.get(key);
    if (existing) {
      // Prefer the higher clinical stage (or shorter parent name) when collapsing salt forms.
      if (clinicalStageRank(cd.max_stage) > clinicalStageRank(existing.max_stage)
        || (clinicalStageRank(cd.max_stage) === clinicalStageRank(existing.max_stage) && cd.compound.length < existing.compound.length)) {
        existing.compound = cd.compound;
        existing.compound_id = cd.chembl_id;
        existing.max_stage = cd.max_stage;
      }
      if (cd.non_oncology) existing.non_oncology = true;
      if (!existing.drugage && cd.drugage) existing.drugage = cd.drugage;
      const seen = new Set(existing.targets.map(t => `${t.gene_id}:${t.polarity}`));
      for (const t of directional) {
        if (!seen.has(`${t.gene_id}:${t.polarity}`)) {
          seen.add(`${t.gene_id}:${t.polarity}`);
          existing.targets.push({ gene_id: t.gene_id, symbol: t.symbol, polarity: t.polarity });
        }
      }
      continue;
    }
    byKey.set(key, {
      compound: cd.compound,
      db: 'ChEMBL',
      compound_id: cd.chembl_id,
      is_clinical: true,
      max_stage: cd.max_stage,
      non_oncology: cd.non_oncology,
      drugage: cd.drugage,
      targets: directional.map(t => ({ gene_id: t.gene_id, symbol: t.symbol, polarity: t.polarity })),
    });
  }

  const signorByName = new Map<string, ChemicalModulator[]>();
  for (const m of cross.chemical_modulators ?? []) {
    let list = signorByName.get(m.compound);
    if (!list) { list = []; signorByName.set(m.compound, list); }
    list.push(m);
  }
  for (const [cname, mods] of signorByName.entries()) {
    const key = canonicalCompoundKey(cname);
    const existing = byKey.get(key);
    if (existing) {
      const seen = new Set(existing.targets.map(t => `${t.gene_id}:${t.polarity}`));
      for (const m of mods) {
        if ((m.polarity === 'activates' || m.polarity === 'inhibits') && !seen.has(`${m.gene_id}:${m.polarity}`)) {
          seen.add(`${m.gene_id}:${m.polarity}`);
          existing.targets.push({ gene_id: m.gene_id, symbol: m.gene, polarity: m.polarity });
        }
      }
      if (!existing.drugage && mods[0].drugage) existing.drugage = mods[0].drugage;
    } else {
      byKey.set(key, {
        compound: cname,
        db: mods[0].db,
        compound_id: mods[0].compound_id,
        is_clinical: false,
        max_stage: null,
        non_oncology: false,
        drugage: mods[0].drugage,
        targets: mods.map(m => ({ gene_id: m.gene_id, symbol: m.gene, polarity: m.polarity })),
      });
    }
  }
  return [...byKey.values()];
}

function assessCompoundSafety(
  targets: { gene_id: string; symbol: string; polarity: CausalInteraction['polarity'] }[],
  profById: Map<string, GeneProfile>,
): { safety_risk: 'low' | 'moderate' | 'high'; safety_flags: string[]; crispri_sasp: 'suppresses' | 'induces' | null } {
  const highFlags: string[] = [];
  const modFlags: string[] = [];
  let suppresses = false;
  let induces = false;

  for (const t of targets) {
    const prof = profById.get(t.gene_id);
    if (!prof) continue;
    for (const [cellKey, cellLabel] of CRITICAL_HPA_CELLS) {
      const ncpm = Number(prof.single_cell?.cells?.[cellKey] ?? 0);
      if (ncpm >= 50) highFlags.push(`${cellLabel} ${Math.round(ncpm)} nCPM (${prof.symbol})`);
      else if (ncpm >= 15) modFlags.push(`${cellLabel} ${Math.round(ncpm)} nCPM (${prof.symbol})`);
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
    if (t.polarity === 'inhibits' && prof.perturbseq) {
      if (prof.perturbseq.senmayo_net_suppression > 0) suppresses = true;
      else if (prof.perturbseq.senmayo_net_suppression < 0) induces = true;
    }
  }

  const safety_flags = [...new Set([...highFlags, ...modFlags])].slice(0, 4);
  const safety_risk: 'low' | 'moderate' | 'high' = highFlags.length > 0 || modFlags.length >= 2
    ? 'high'
    : modFlags.length === 1
      ? 'moderate'
      : 'low';
  const crispri_sasp = suppresses ? 'suppresses' : induces ? 'induces' : null;
  return { safety_risk, safety_flags, crispri_sasp };
}

function clinicalStageRank(stage: string | null): number {
  if (stage === 'APPROVAL' || stage === 'PHASE_4') return 4;
  if (stage === 'PHASE_3') return 3;
  if (stage === 'PHASE_2' || stage === 'PHASE_2_3') return 2;
  if (stage === 'PHASE_1' || stage === 'PHASE_1_2') return 1;
  return 0;
}

export function parseGeneInput(raw: string): string[] {
  const tokens: string[] = [];
  const seen = new Set<string>();
  const stripped = raw
    .split(/\r?\n/)
    .filter(line => !line.trimStart().startsWith('#'))
    .join('\n');
  for (const piece of stripped.split(/[\s,;\t]+/)) {
    const clean = piece.trim();
    if (!clean) continue;
    const key = clean.toLowerCase();
    if (!seen.has(key)) {
      seen.add(key);
      tokens.push(clean);
    }
  }
  return tokens;
}

export function computeGeneSetEnrichment(
  rawTerms: string[],
  cross: CrossSourceIndex,
  map?: MapSnapshot,
): GeneSetEnrichment {
  const profiles = cross.gene_profiles;
  const universe = Object.keys(profiles).length;
  const byId = new Map<string, string>();
  for (const [entrez, prof] of Object.entries(profiles)) {
    byId.set(prof.id.toLowerCase(), entrez);
    byId.set(prof.symbol.toLowerCase(), entrez);
    byId.set(entrez, entrez);
  }

  const matchedEntrez = new Set<string>();
  const unmatched: string[] = [];
  for (const token of rawTerms) {
    const direct = byId.get(token.toLowerCase()) ?? resolveGene(token);
    if (direct && profiles[direct]) matchedEntrez.add(direct);
    else unmatched.push(token);
  }

  const matchedGenes = [...matchedEntrez]
    .map(e => profiles[e])
    .sort((a, b) => a.symbol.localeCompare(b.symbol, 'en'));
  const matchedIds = new Set(matchedGenes.map(g => g.id));
  const matchedSyms = new Set(matchedGenes.map(g => g.symbol));
  const qSize = matchedEntrez.size;

  const scoreGroups = (groups: [string, string, Set<string>][]): EnrichmentRow[] => {
    const rows = groups.map(([id, name, bgSet]) => {
      const overlapIds = [...matchedEntrez]
        .filter(e => bgSet.has(e))
        .sort((a, b) => profiles[a].symbol.localeCompare(profiles[b].symbol, 'en'));
      const k = overlapIds.length;
      const m = bgSet.size;
      const expected = universe && qSize ? (qSize * m) / universe : 0;
      const fold = expected > 0 ? Math.round((k / expected) * 100) / 100 : 0;
      const pValue = qSize && k ? fisherRightTail(k, m, qSize, universe) : 1;
      return {
        id,
        name,
        overlap: k,
        background: m,
        fold_enrichment: fold,
        p_value: pValue,
        fdr: 1,
        genes: overlapIds.map(e => profiles[e].symbol),
      };
    });
    const qvals = benjaminiHochberg(rows.map(r => r.p_value));
    rows.forEach((row, idx) => { row.fdr = qvals[idx]; });
    return rows.sort((a, b) => a.p_value - b.p_value || b.overlap - a.overlap || a.name.localeCompare(b.name, 'en'));
  };

  const allEntries = Object.entries(profiles);
  const senescenceEnrichment = scoreGroups([
    ['induces', 'Induces cellular senescence (CellAge)', new Set(allEntries.filter(([, p]) => p.cellage_effect === 'Induces').map(([e]) => e))],
    ['inhibits', 'Inhibits cellular senescence (CellAge)', new Set(allEntries.filter(([, p]) => p.cellage_effect === 'Inhibits').map(([e]) => e))],
    ['unclear', 'Unclear senescence effect (CellAge)', new Set(allEntries.filter(([, p]) => p.cellage_effect === 'Unclear' || p.cellage_effect === 'Mixed').map(([e]) => e))],
    ['non_cancer', 'Tested in non-cancer cells (CellAge)', new Set(allEntries.filter(([, p]) => p.cellage_cancer === 'No').map(([e]) => e))],
    ['cancer', 'Tested in cancer cells (CellAge)', new Set(allEntries.filter(([, p]) => p.cellage_cancer === 'Yes').map(([e]) => e))],
    ['genage', 'Listed in GenAge Human', new Set(allEntries.filter(([, p]) => Boolean(p.genage_basis)).map(([e]) => e))],
    ['genage_only', 'GenAge Human without CellAge record', new Set(allEntries.filter(([, p]) => Boolean(p.genage_basis && !p.cellage_effect)).map(([e]) => e))],
    ['senmayo', 'SenMayo in-vivo SASP signature (Saul et al., 2022)', new Set(allEntries.filter(([, p]) => Boolean(p.senmayo)).map(([e]) => e))],
  ]);

  const basisSets = new Map<string, Set<string>>();
  for (const [entrez, prof] of allEntries) {
    if (!prof.genage_basis) continue;
    for (const part of prof.genage_basis.split(',')) {
      const tag = part.trim();
      if (!tag) continue;
      let set = basisSets.get(tag);
      if (!set) { set = new Set(); basisSets.set(tag, set); }
      set.add(entrez);
    }
  }
  const genageBasisEnrichment = scoreGroups(
    [...basisSets.entries()].sort((a, b) => a[0].localeCompare(b[0])).map(([tag, set]) => [tag, `GenAge basis: ${tag}`, set]),
  );

  const procSets = new Map<string, Set<string>>();
  for (const [entrez, prof] of allEntries) {
    for (const pid of prof.processes) {
      let set = procSets.get(pid);
      if (!set) { set = new Set(); procSets.set(pid, set); }
      set.add(entrez);
    }
  }
  const processEnrichment = scoreGroups(
    cross.processes.map(p => [p.id, p.name, procSets.get(p.id) ?? new Set<string>()]),
  );

  const organEnrichment = scoreGroups(
    HUMAN_AGING_ORGANS.map(org => [
      org.key,
      org.label,
      new Set(
        allEntries
          .filter(([, p]) => {
            const enriched = p.tissue_expression?.enriched_organs ?? [];
            const clock = (p.plasma_biomarker?.organ_clock ?? '').toLowerCase();
            return enriched.includes(org.key) || (clock !== '' && org.clocks.includes(clock));
          })
          .map(([e]) => e),
      ),
    ]),
  );

  const switchpointsHit: SwitchpointHit[] = [];
  for (const rxn of cross.switchpoint_reactions) {
    const members = [...rxn.induces, ...rxn.inhibits, ...rxn.unclear, ...rxn.genage_only];
    const hits = [...new Set(members.filter(sym => matchedSyms.has(sym)))].sort();
    if (!hits.length) continue;
    switchpointsHit.push({
      id: rxn.id,
      name: rxn.name,
      diagram: rxn.diagram,
      glyph: rxn.glyph,
      matched_genes: hits,
      matched_induces: rxn.induces.filter(sym => matchedSyms.has(sym)).sort(),
      matched_inhibits: rxn.inhibits.filter(sym => matchedSyms.has(sym)).sort(),
      total_induces: rxn.induces.length,
      total_inhibits: rxn.inhibits.length,
    });
  }
  switchpointsHit.sort((a, b) =>
    Number(b.matched_induces.length > 0 && b.matched_inhibits.length > 0)
      - Number(a.matched_induces.length > 0 && a.matched_inhibits.length > 0)
    || b.matched_genes.length - a.matched_genes.length
    || a.name.localeCompare(b.name, 'en'),
  );

  const gapHits = cross.gap_candidates.filter(row => matchedEntrez.has(row.entrez));
  const internalCausal = (cross.causal_interactions ?? []).filter(
    edge => matchedIds.has(edge.from_id) && matchedIds.has(edge.to_id),
  );

  const entityLabels = new Map((map?.entities ?? []).map(e => [e.id, e.label]));
  const internalPhysical: InternalPhysicalPair[] = [];
  for (const rel of map?.relations ?? []) {
    if (rel.extraction_method !== 'biogrid_release') continue;
    if (matchedIds.has(rel.from) && matchedIds.has(rel.to)) {
      const pair = [entityLabels.get(rel.from) ?? rel.from, entityLabels.get(rel.to) ?? rel.to].sort() as [string, string];
      internalPhysical.push({
        relation_id: rel.id,
        genes: pair,
        assays: rel.records,
        papers: rel.publications,
      });
    }
  }
  internalPhysical.sort((a, b) => b.papers - a.papers || b.assays - a.assays || a.genes[0].localeCompare(b.genes[0]));

  const chemicalModulators = (cross.chemical_modulators ?? []).filter(row => matchedIds.has(row.gene_id));

  // Upstream 1-hop SIGNOR master regulators & 2-hop compound reversibility
  const edgeSign = (pol: CausalInteraction['polarity']) => (pol === 'activates' ? 1 : pol === 'inhibits' ? -1 : 0);
  const stateOf = (signs: Set<number>): 'increased' | 'decreased' | 'conflicting' => {
    if (signs.has(0) || (signs.has(1) && signs.has(-1))) return 'conflicting';
    if (signs.has(1)) return 'increased';
    if (signs.has(-1)) return 'decreased';
    return 'conflicting';
  };

  const adj = new Map<string, CausalInteraction[]>();
  const regMap = new Map<string, { symbol: string; id: string; act: Set<string>; inh: Set<string>; mix: Set<string> }>();
  for (const edge of cross.causal_interactions ?? []) {
    let list = adj.get(edge.from_id);
    if (!list) { list = []; adj.set(edge.from_id, list); }
    list.push(edge);
    if (matchedIds.has(edge.to_id)) {
      let entry = regMap.get(edge.from_id);
      if (!entry) {
        entry = { symbol: edge.from, id: edge.from_id, act: new Set(), inh: new Set(), mix: new Set() };
        regMap.set(edge.from_id, entry);
      }
      if (edge.polarity === 'activates') entry.act.add(edge.to);
      else if (edge.polarity === 'inhibits') entry.inh.add(edge.to);
      else entry.mix.add(edge.to);
    }
  }
  const upstreamRegulators: UpstreamRegulatorHit[] = [];
  for (const entry of regMap.values()) {
    const act = [...entry.act].sort();
    const inh = [...entry.inh].sort();
    const mix = [...entry.mix].sort();
    const total = act.length + inh.length + mix.length;
    if (total < 2 && qSize >= 4) continue;
    upstreamRegulators.push({
      symbol: entry.symbol,
      id: entry.id,
      in_query: matchedIds.has(entry.id),
      total_hits: total,
      activates_genes: act,
      inhibits_genes: inh,
      mixed_genes: mix,
    });
  }
  upstreamRegulators.sort((a, b) => b.total_hits - a.total_hits || b.activates_genes.length - a.activates_genes.length || a.symbol.localeCompare(b.symbol));

  const symById = new Map(Object.values(profiles).map(p => [p.id, p.symbol]));
  const profById = new Map(Object.values(profiles).map(p => [p.id, p]));
  const catalog = buildUnifiedCompoundCatalog(cross);
  const lincsLookup = buildLincsLookup(cross);
  const repurposingCompounds: RepurposingCompoundHit[] = [];
  if (qSize >= 2) {
    for (const entry of catalog) {
      const seedIds = new Set(entry.targets.map(t => t.gene_id));
      const stMap = new Map<string, 'increased' | 'decreased' | 'conflicting'>();
      for (const t of entry.targets) stMap.set(t.gene_id, stateOf(new Set([edgeSign(t.polarity)])));
      const rs = new Map<string, Set<number>>();
      const hop1 = new Set<string>();
      const addSig = (nid: string, sig: number) => {
        let s = rs.get(nid);
        if (!s) { s = new Set(); rs.set(nid, s); }
        s.add(sig);
      };
      for (const t of entry.targets) {
        const s0 = edgeSign(t.polarity);
        for (const e of adj.get(t.gene_id) ?? []) {
          if (!seedIds.has(e.to_id)) {
            hop1.add(e.to_id);
            addSig(e.to_id, s0 * edgeSign(e.polarity));
          }
        }
      }
      for (const nid of hop1) {
        const nsigns = rs.get(nid) ?? new Set([0]);
        for (const e of adj.get(nid) ?? []) {
          if (!seedIds.has(e.to_id) && !hop1.has(e.to_id)) {
            const es = edgeSign(e.polarity);
            for (const ns of nsigns) addSig(e.to_id, ns * es);
          }
        }
      }
      for (const [nid, signs] of rs.entries()) stMap.set(nid, stateOf(signs));
      const dec: string[] = [], inc: string[] = [], conf: string[] = [];
      for (const nid of matchedIds) {
        const sym = symById.get(nid);
        const st = stMap.get(nid);
        if (!sym || !st) continue;
        if (st === 'decreased') dec.push(sym);
        else if (st === 'increased') inc.push(sym);
        else conf.push(sym);
      }
      if (dec.length + inc.length < 2) continue;
      dec.sort(); inc.sort(); conf.sort();
      const safety = assessCompoundSafety(entry.targets, profById);
      const pvRec = lookupDrugPv(cross, entry.compound);
      if (pvRec?.withdrawn) {
        safety.safety_risk = 'high';
        safety.safety_flags = ['Market withdrawn', ...safety.safety_flags].slice(0, 4);
      } else if (pvRec?.black_box_warning) {
        if (safety.safety_risk === 'low') safety.safety_risk = 'moderate';
        safety.safety_flags = ['FDA black-box warning', ...safety.safety_flags].slice(0, 4);
      }
      const lincsRec = lincsLookup.get(canonicalCompoundKey(entry.compound));
      let lincsInfo: LincsListConcordance | null = null;
      if (lincsRec) {
        const lDn = [...matchedSyms].filter(s => lincsRec.down_genes.includes(s)).sort();
        const lUp = [...matchedSyms].filter(s => lincsRec.up_genes.includes(s)).sort();
        const lNet = lDn.length - lUp.length;
        const lConc: LincsListConcordance['concordance'] =
          lNet >= 2 || (lDn.length >= 2 && lUp.length === 0)
            ? 'confirmed'
            : lNet <= -2
              ? 'divergent'
              : (lDn.length || lUp.length)
                ? 'mixed'
                : 'no_overlap';
        lincsInfo = {
          lincs_name: lincsRec.lincs_name,
          down_in_query: lDn,
          up_in_query: lUp,
          net_suppression: lNet,
          senmayo_net: lincsRec.senmayo_net,
          reverses_organs: lincsRec.reverses_organs,
          aggravates_organs: lincsRec.aggravates_organs,
          concordance: lConc,
        };
      }
      repurposingCompounds.push({
        compound: entry.compound,
        db: entry.db,
        compound_id: entry.compound_id,
        is_clinical: entry.is_clinical,
        max_stage: entry.max_stage,
        non_oncology: entry.non_oncology,
        drugage: entry.drugage,
        targets: entry.targets.map(t => ({ symbol: t.symbol, polarity: t.polarity })),
        decreased_genes: dec,
        increased_genes: inc,
        conflicting_genes: conf,
        total_directional: dec.length + inc.length,
        lincs: lincsInfo,
        pv: compactDrugPv(pvRec),
        safety_risk: safety.safety_risk,
        safety_flags: safety.safety_flags,
        crispri_sasp: safety.crispri_sasp,
      });
    }
    repurposingCompounds.sort((a, b) =>
      b.decreased_genes.length - a.decreased_genes.length
      || b.total_directional - a.total_directional
      || clinicalStageRank(b.max_stage) - clinicalStageRank(a.max_stage)
      || Number(!a.drugage) - Number(!b.drugage)
      || a.compound.localeCompare(b.compound),
    );
  }

  const rawUpper = new Set(rawTerms.map(t => t.trim().toUpperCase()).filter(Boolean));
  const matchedSymsUpper = new Set([...matchedSyms].map(s => s.toUpperCase()));
  const panel = cross.senmayo_panel ?? [];
  const atlasMatchedSm: SenMayoBenchmark['atlas_matched'] = [];
  const externalMatchedSm: SenMayoBenchmark['external_sasp_matched'] = [];
  for (const entry of panel) {
    const symUp = entry.symbol.toUpperCase();
    const haloUp = (entry.halo_symbol ?? '').toUpperCase();
    const hit = rawUpper.has(symUp) || (haloUp && matchedSymsUpper.has(haloUp)) || (entry.entrez && matchedEntrez.has(entry.entrez));
    if (!hit) continue;
    if (entry.entrez && profiles[entry.entrez]) {
      const prof = profiles[entry.entrez];
      atlasMatchedSm.push({
        symbol: entry.halo_symbol ?? entry.symbol,
        id: prof.id,
        state: entry.state,
        classification: entry.classification,
        cellage_effect: prof.cellage_effect,
        clinical_stage: prof.clinical?.max_clinical_stage ?? null,
      });
    } else {
      externalMatchedSm.push({
        symbol: entry.symbol,
        state: entry.state,
        classification: entry.classification,
      });
    }
  }

  const humanInterventionAlignment: HumanInterventionOverlap[] = (
    [
      ['metamex_tr', 'Human resistance training (MetaMEx TR, FDR < 0.05)', (p: GeneProfile) => Boolean(p.human_interventions?.metamex?.modalities?.tr)],
      ['metamex_ta', 'Human endurance training (MetaMEx TA, FDR < 0.05)', (p: GeneProfile) => Boolean(p.human_interventions?.metamex?.modalities?.ta)],
      ['metamex_in', 'Human physical inactivity / bed rest (MetaMEx IN, FDR < 0.05)', (p: GeneProfile) => Boolean(p.human_interventions?.metamex?.modalities?.in)],
      ['mptr_oskm', 'Human OSKM partial reprogramming (Gill 2022 eLife)', (p: GeneProfile) => Boolean(p.human_interventions?.mptr_state)],
    ] as const
  ).map(([id, label, cond]) => {
    const bg = Object.entries(profiles).filter(([, p]) => cond(p)).map(([e]) => e);
    const ov = bg.filter(e => matchedEntrez.has(e));
    return {
      id,
      label,
      overlap: ov.length,
      background: bg.length,
      p_value: Number(fisherRightTail(ov.length, bg.length, qSize, universe).toFixed(6)),
      genes: ov.map(e => profiles[e].symbol).sort().slice(0, 12),
    };
  });

  const scWaveRaw: EnrichmentRow[] = (
    [
      ['senepy_universal', 'Universal human single-cell senescence (SenePy 2025)', (p: GeneProfile) => Boolean(p.senepy?.universal_human)],
      ['senepy_hippocampus', 'Human hippocampus senescent cells (SenePy 2025)', (p: GeneProfile) => Boolean(p.senepy?.hippocampus_senescent)],
      ['senepy_multi_tissue', 'Multi-tissue in-vivo senescence (SenePy 2025)', (p: GeneProfile) => (p.senepy?.tissue_count ?? 0) >= 2],
      ['sc_immune_multi', 'Multi-lineage single-cell immune clocks (Li 2025)', (p: GeneProfile) => (p.sc_immune_clock?.lineage_count ?? 0) >= 2],
      ['sc_immune_divergent', 'Lineage-divergent immune clock genes (Li 2025)', (p: GeneProfile) => p.sc_immune_clock?.direction === 'lineage_divergent'],
      ['shen_crest_44', 'Age ~44 mid-life aging wave (Shen 2024 Crest 1)', (p: GeneProfile) => Boolean(p.aging_wave?.crest_44)],
      ['shen_crest_60', 'Age ~60 late-life aging wave (Shen 2024 Crest 2)', (p: GeneProfile) => Boolean(p.aging_wave?.crest_60)],
      ['shen_rapid_rise_60', 'Age-60 rapid-rise clusters 2 & 5 (Shen 2024)', (p: GeneProfile) => p.aging_wave?.trajectory_pattern === 'rapid_rise_60'],
      ['centenarian_youth', 'Youth-preserved in 100+y centenarians (SWISS100)', (p: GeneProfile) => p.centenarian_proteome?.centenarian_class === 'youth_preserved'],
      ['codd_telomere', 'Causal human telomere length genetics (Codd 2021 N=472k)', (p: GeneProfile) => Boolean(p.telomere_genetics)],
      ['kedlian_musc', 'Human MuSC muscle stem cell aging (Kedlian 2024)', (p: GeneProfile) => Boolean(p.muscle_sc?.musc_direction)],
      ['kedlian_myofibers', 'Human skeletal myofiber aging (Kedlian 2024)', (p: GeneProfile) => Boolean(p.muscle_sc?.myofiber_direction)],
      ['kedlian_nmj', 'Human muscle NMJ / Schwann aging (Kedlian 2024)', (p: GeneProfile) => Boolean(p.muscle_sc?.nmj_changed)],
      ['basisty_core_sasp', 'Core secreted SASP proteins across IR/RAS/ATV (Basisty 2020)', (p: GeneProfile) => Boolean(p.sasp_secretome?.core_sasp_3inducers)],
      ['basisty_exosome_sasp', 'Exosome SASP cargo upregulated (Basisty 2020)', (p: GeneProfile) => Boolean(p.sasp_secretome?.exosome_up)],
      ['seaad_vulnerable_neurons', 'SEA-AD vulnerable Sst/Pvalb brain neurons (Gabitto 2024)', (p: GeneProfile) => ['dual_enriched', 'dual_depleted', 'sst_or_pvalb_enriched', 'sst_or_pvalb_depleted', 'discordant_interneuron'].includes(p.brain_seaad?.neuron_vulnerability ?? '')],
      ['heart_sc_aging', 'Heart snRNA+snATAC aging (Read 2024)', (p: GeneProfile) => Boolean(p.heart_sc)],
      ['adipose_sc_aging', 'Adipose snRNA aging (Whytock 2024)', (p: GeneProfile) => Boolean(p.adipose_sc)],
      ['skin_sc_aging', 'Skin fibroblast scRNA aging (Sole-Boldo 2020)', (p: GeneProfile) => Boolean(p.skin_sc)],
      ['pan_organ_sc_4plus', 'Pan-organ single-cell aging (4+ of 6 organs)', (p: GeneProfile) => (p.sc_organ_count ?? 0) >= 4],
      ['dna_repair_crew', 'Human DNA repair crew (Reactome 98)', (p: GeneProfile) => Boolean(p.dna_arch?.is_dna_repair)],
      ['clinvar_base_editable', 'ClinVar base-editable aging loci (ABE / CBE GRCh38)', (p: GeneProfile) => ((p.dna_locus_summary?.clinvar_abe ?? 0) + (p.dna_locus_summary?.clinvar_cbe ?? 0)) > 0],
      ['promoter_aging_cpg', 'Promoter aging / mortality CpG sites (+-2 kb TSS)', (p: GeneProfile) => (p.dna_locus_summary?.promoter_cpgs ?? 0) > 0],
      ['pan_tissue_somatic_driver', 'Pan-tissue normal human somatic clone drivers (2+ tissues)', (p: GeneProfile) => (p.pan_tissue_somatic?.length ?? 0) >= 2],
      ['mtdna_nuclear_control', 'Nuclear control of mitochondrial DNA (Chong 2022 / Gupta 2023)', (p: GeneProfile) => Boolean(p.mtdna_genetics)],
      ['consensus_cell_reset', 'Consensus human cell reset (Sarkar 2020 + Gill 2022)', (p: GeneProfile) => Boolean(p.transient_reprogramming && p.human_interventions?.mptr_state)],
      ['mammal_longevity_dna', 'Long-lived mammal DNA constraint (Kowalczyk 2020, 61 mammals)', (p: GeneProfile) => ['constrained_long_lived', 'dual_longevity_signal'].includes(p.mammal_evolution?.evolution_class ?? '')],
    ] as const
  ).map(([id, name, cond]) => {
    const bg = Object.entries(profiles).filter(([, p]) => cond(p)).map(([e]) => e);
    const ov = bg.filter(e => matchedEntrez.has(e));
    const expected = universe > 0 ? (qSize * bg.length) / universe : 0;
    return {
      id,
      name,
      overlap: ov.length,
      background: bg.length,
      fold_enrichment: expected > 0 ? ov.length / expected : 0,
      p_value: fisherRightTail(ov.length, bg.length, qSize, universe),
      fdr: 1,
      genes: ov.map(e => profiles[e].symbol).sort().slice(0, 12),
    };
  });
  const scWaveFdrs = benjaminiHochberg(scWaveRaw.map(r => r.p_value));
  const singleCellAndWaveEnrichment = scWaveRaw
    .map((r, i) => ({ ...r, fdr: scWaveFdrs[i] }))
    .sort((a, b) => a.p_value - b.p_value || b.overlap - a.overlap || a.id.localeCompare(b.id));

  return {
    background: {
      universe_size: universe,
      description: "Conditional on HALO's 1,060 human aging and cellular senescence atlas genes (exact one-sided Fisher test with Benjamini-Hochberg FDR).",
    },
    input_count: rawTerms.length,
    matched_count: qSize,
    matched_genes: matchedGenes,
    unmatched_terms: unmatched,
    senescence_enrichment: senescenceEnrichment,
    genage_basis_enrichment: genageBasisEnrichment,
    process_enrichment: processEnrichment,
    organ_enrichment: organEnrichment,
    human_intervention_alignment: humanInterventionAlignment,
    single_cell_and_wave_enrichment: singleCellAndWaveEnrichment,
    switchpoint_reactions: switchpointsHit.slice(0, 30),
    gap_candidates_hit: gapHits,
    internal_causal_edges: internalCausal,
    internal_physical_pairs: internalPhysical,
    chemical_modulators: chemicalModulators,
    upstream_regulators: upstreamRegulators.slice(0, 15),
    repurposing_compounds: (() => {
      const clinAll = repurposingCompounds.filter(c => c.is_clinical);
      const topClin = clinAll.slice(0, 25);
      const seen = new Set(topClin.map(c => c.compound));
      const extraSafe = clinAll.filter(c => c.safety_risk !== 'high' && !seen.has(c.compound)).slice(0, 15);
      const research = repurposingCompounds.filter(c => !c.is_clinical).slice(0, 15);
      return [...topClin, ...extraSafe, ...research];
    })(),
    senmayo_benchmark: {
      panel_size: panel.length,
      atlas_panel_overlap: panel.filter(e => Boolean(e.entrez)).length,
      total_matched: atlasMatchedSm.length + externalMatchedSm.length,
      atlas_matched: atlasMatchedSm,
      external_sasp_matched: externalMatchedSm,
    },
  };
}

export interface BidirectionalCompoundHit {
  compound: string;
  db: string;
  compound_id: string;
  is_clinical: boolean;
  max_stage: string | null;
  non_oncology: boolean;
  drugage: ChemicalModulator['drugage'];
  targets: { symbol: string; polarity: CausalInteraction['polarity'] }[];
  reverses_up: string[];
  reverses_down: string[];
  aggravates_up: string[];
  aggravates_down: string[];
  conflicting_genes: string[];
  total_reversed: number;
  total_aggravated: number;
  net_reversal: number;
  bidirectional: boolean;
  lincs?: LincsSignatureConcordance | null;
  pv?: CompactDrugPv | null;
  safety_risk: 'low' | 'moderate' | 'high';
  safety_flags: string[];
  crispri_sasp: 'suppresses' | 'induces' | null;
}

export interface BidirectionalRegulatorHit {
  symbol: string;
  id: string;
  role: 'signature_driver' | 'signature_repressor';
  recommended_action: 'inhibit' | 'activate';
  bidirectional: boolean;
  net_alignment: number;
  driver_score: number;
  repressor_score: number;
  activates_up: string[];
  inhibits_down: string[];
  inhibits_up: string[];
  activates_down: string[];
}

export interface BidirectionalComboHit {
  drug_a: string;
  drug_b: string;
  stage_a: string | null;
  stage_b: string | null;
  targets_a: string[];
  targets_b: string[];
  reverses_up: string[];
  reverses_down: string[];
  total_reversed: number;
  total_aggravated: number;
  net_reversal: number;
  synergy_gain: number;
  safety_risk: 'low' | 'moderate' | 'high';
  overlapping_tissues: string[];
  shared_faers_events?: string[];
  shared_pk_genes?: string[];
  safety_flags: string[];
}

export interface BidirectionalSignatureResult {
  background: { universe_size: number; description: string };
  summary: {
    up_input: number;
    down_input: number;
    up_matched: number;
    down_matched: number;
    overlap_excluded: string[];
    up_unmatched: string[];
    down_unmatched: string[];
    up_senmayo_matched: number;
    down_senmayo_matched: number;
    bidirectional_compounds: number;
    total_reversing_compounds: number;
    lincs_empirical_found: number;
    master_regulators_found: number;
  };
  human_intervention_alignment?: BidirectionalInterventionAlignment[];
  up_enrichment: {
    senescence: EnrichmentRow[];
    processes: EnrichmentRow[];
    organs: EnrichmentRow[];
    senmayo_matched: number;
  };
  down_enrichment: {
    senescence: EnrichmentRow[];
    processes: EnrichmentRow[];
    organs: EnrichmentRow[];
    senmayo_matched: number;
  };
  reversing_compounds: BidirectionalCompoundHit[];
  lincs_empirical_compounds: LincsEmpiricalHit[];
  reversing_combinations: BidirectionalComboHit[];
  master_regulators: BidirectionalRegulatorHit[];
  matched_profiles?: GeneProfile[];
}

export function computeBidirectionalSignature(
  upTerms: string[],
  downTerms: string[],
  cross: CrossSourceIndex,
  map?: MapSnapshot,
): BidirectionalSignatureResult {
  const profiles = cross.gene_profiles;
  const byTerm = new Map<string, string>();
  for (const [entrez, prof] of Object.entries(profiles)) {
    byTerm.set(prof.symbol.toLowerCase(), entrez);
    byTerm.set(prof.id.toLowerCase(), entrez);
    byTerm.set(entrez, entrez);
  }
  for (const entity of map?.entities ?? []) {
    const entrez = entity.ids?.entrez;
    if (!entrez || !profiles[entrez]) continue;
    byTerm.set(entity.label.toLowerCase(), entrez);
    for (const alias of entity.aliases ?? []) byTerm.set(alias.toLowerCase(), entrez);
  }

  const resolveList = (terms: string[]) => {
    const matched = new Map<string, GeneProfile>();
    const unmatched: string[] = [];
    for (const tok of terms) {
      const e = byTerm.get(tok.toLowerCase());
      if (e && profiles[e]) matched.set(profiles[e].id, profiles[e]);
      else unmatched.push(tok);
    }
    return { matched, unmatched };
  };

  const upRes = resolveList(upTerms);
  const downRes = resolveList(downTerms);

  const overlapIds = new Set([...upRes.matched.keys()].filter(id => downRes.matched.has(id)));
  const overlapSyms = [...overlapIds].map(id => upRes.matched.get(id)!.symbol).sort();
  const pureUpIds = new Set([...upRes.matched.keys()].filter(id => !overlapIds.has(id)));
  const pureDownIds = new Set([...downRes.matched.keys()].filter(id => !overlapIds.has(id)));

  const upPureSyms = [...pureUpIds].map(id => upRes.matched.get(id)!.symbol).sort();
  const downPureSyms = [...pureDownIds].map(id => downRes.matched.get(id)!.symbol).sort();

  const upEnr = computeGeneSetEnrichment(upPureSyms, cross, map);
  const downEnr = computeGeneSetEnrichment(downPureSyms, cross, map);

  const edgeSign = (pol: CausalInteraction['polarity']) => (pol === 'activates' ? 1 : pol === 'inhibits' ? -1 : 0);
  const stateOf = (signs: Set<number>): 'increased' | 'decreased' | 'conflicting' => {
    if (signs.has(0) || (signs.has(1) && signs.has(-1))) return 'conflicting';
    if (signs.has(1)) return 'increased';
    if (signs.has(-1)) return 'decreased';
    return 'conflicting';
  };

  const adj = new Map<string, CausalInteraction[]>();
  const regMap = new Map<string, {
    symbol: string; id: string;
    actUp: Set<string>; inhUp: Set<string>; actDn: Set<string>; inhDn: Set<string>;
  }>();

  for (const edge of cross.causal_interactions ?? []) {
    let list = adj.get(edge.from_id);
    if (!list) { list = []; adj.set(edge.from_id, list); }
    list.push(edge);
    if (pureUpIds.has(edge.to_id) || pureDownIds.has(edge.to_id)) {
      let rec = regMap.get(edge.from_id);
      if (!rec) {
        rec = {
          symbol: edge.from,
          id: edge.from_id,
          actUp: new Set(),
          inhUp: new Set(),
          actDn: new Set(),
          inhDn: new Set(),
        };
        regMap.set(edge.from_id, rec);
      }
      if (pureUpIds.has(edge.to_id)) {
        if (edge.polarity === 'activates') rec.actUp.add(edge.to);
        else if (edge.polarity === 'inhibits') rec.inhUp.add(edge.to);
      } else {
        if (edge.polarity === 'activates') rec.actDn.add(edge.to);
        else if (edge.polarity === 'inhibits') rec.inhDn.add(edge.to);
      }
    }
  }

  const masterRegulators: BidirectionalRegulatorHit[] = [];
  for (const rec of regMap.values()) {
    const actUp = [...rec.actUp].sort();
    const inhUp = [...rec.inhUp].sort();
    const actDn = [...rec.actDn].sort();
    const inhDn = [...rec.inhDn].sort();
    const driverScore = actUp.length + inhDn.length;
    const repressorScore = inhUp.length + actDn.length;
    if (Math.max(driverScore, repressorScore) < 2) continue;
    const isDriver = driverScore >= repressorScore;
    masterRegulators.push({
      symbol: rec.symbol,
      id: rec.id,
      role: isDriver ? 'signature_driver' : 'signature_repressor',
      recommended_action: isDriver ? 'inhibit' : 'activate',
      bidirectional: isDriver ? (actUp.length > 0 && inhDn.length > 0) : (inhUp.length > 0 && actDn.length > 0),
      net_alignment: isDriver ? driverScore - repressorScore : repressorScore - driverScore,
      driver_score: driverScore,
      repressor_score: repressorScore,
      activates_up: actUp,
      inhibits_down: inhDn,
      inhibits_up: inhUp,
      activates_down: actDn,
    });
  }
  masterRegulators.sort((a, b) =>
    Number(b.bidirectional) - Number(a.bidirectional)
    || b.net_alignment - a.net_alignment
    || Math.max(b.driver_score, b.repressor_score) - Math.max(a.driver_score, a.repressor_score)
    || a.symbol.localeCompare(b.symbol),
  );

  const symById = new Map(Object.values(profiles).map(p => [p.id, p.symbol]));
  const profById = new Map(Object.values(profiles).map(p => [p.id, p]));
  const catalog = buildUnifiedCompoundCatalog(cross);
  const lincsLookup = buildLincsLookup(cross);
  const pureUpSymSet = new Set(upPureSyms);
  const pureDownSymSet = new Set(downPureSyms);

  const reversingCompounds: BidirectionalCompoundHit[] = [];
  const stateByCmp = new Map<string, Map<string, 'increased' | 'decreased' | 'conflicting'>>();
  const seedIdsByCmp = new Map<string, Set<string>>();
  if (pureUpIds.size + pureDownIds.size >= 2) {
    for (const entry of catalog) {
      const seedIds = new Set(entry.targets.map(t => t.gene_id));
      const stMap = new Map<string, 'increased' | 'decreased' | 'conflicting'>();
      for (const t of entry.targets) stMap.set(t.gene_id, stateOf(new Set([edgeSign(t.polarity)])));
      const rs = new Map<string, Set<number>>();
      const hop1 = new Set<string>();
      const addSig = (nid: string, sig: number) => {
        let s = rs.get(nid);
        if (!s) { s = new Set(); rs.set(nid, s); }
        s.add(sig);
      };
      for (const t of entry.targets) {
        const s0 = edgeSign(t.polarity);
        for (const e of adj.get(t.gene_id) ?? []) {
          if (!seedIds.has(e.to_id)) {
            hop1.add(e.to_id);
            addSig(e.to_id, s0 * edgeSign(e.polarity));
          }
        }
      }
      for (const nid of hop1) {
        const nsigns = rs.get(nid) ?? new Set([0]);
        for (const e of adj.get(nid) ?? []) {
          if (!seedIds.has(e.to_id) && !hop1.has(e.to_id)) {
            const es = edgeSign(e.polarity);
            for (const ns of nsigns) addSig(e.to_id, ns * es);
          }
        }
      }
      for (const [nid, signs] of rs.entries()) stMap.set(nid, stateOf(signs));

      const revUp: string[] = [];
      const revDn: string[] = [];
      const aggUp: string[] = [];
      const aggDn: string[] = [];
      const conf: string[] = [];
      for (const nid of pureUpIds) {
        const st = stMap.get(nid);
        const sym = symById.get(nid);
        if (!st || !sym) continue;
        if (st === 'decreased') revUp.push(sym);
        else if (st === 'increased') aggUp.push(sym);
        else conf.push(sym);
      }
      for (const nid of pureDownIds) {
        const st = stMap.get(nid);
        const sym = symById.get(nid);
        if (!st || !sym) continue;
        if (st === 'increased') revDn.push(sym);
        else if (st === 'decreased') aggDn.push(sym);
        else conf.push(sym);
      }
      const totRev = revUp.length + revDn.length;
      const totAgg = aggUp.length + aggDn.length;
      if (totRev < 2) continue;
      revUp.sort(); revDn.sort(); aggUp.sort(); aggDn.sort(); conf.sort();
      const safety = assessCompoundSafety(entry.targets, profById);
      const pvRec = lookupDrugPv(cross, entry.compound);
      if (pvRec?.withdrawn) {
        safety.safety_risk = 'high';
        safety.safety_flags = ['Market withdrawn', ...safety.safety_flags].slice(0, 4);
      } else if (pvRec?.black_box_warning) {
        if (safety.safety_risk === 'low') safety.safety_risk = 'moderate';
        safety.safety_flags = ['FDA black-box warning', ...safety.safety_flags].slice(0, 4);
      }
      const lincsRec = lincsLookup.get(canonicalCompoundKey(entry.compound));
      const lincsInfo = lincsRec ? scoreLincsBidirectional(lincsRec, pureUpSymSet, pureDownSymSet) : null;
      if (entry.is_clinical) {
        stateByCmp.set(entry.compound, stMap);
        seedIdsByCmp.set(entry.compound, seedIds);
      }
      reversingCompounds.push({
        compound: entry.compound,
        db: entry.db,
        compound_id: entry.compound_id,
        is_clinical: entry.is_clinical,
        max_stage: entry.max_stage,
        non_oncology: entry.non_oncology,
        drugage: entry.drugage,
        targets: entry.targets.map(t => ({ symbol: t.symbol, polarity: t.polarity })),
        reverses_up: revUp,
        reverses_down: revDn,
        aggravates_up: aggUp,
        aggravates_down: aggDn,
        conflicting_genes: conf,
        total_reversed: totRev,
        total_aggravated: totAgg,
        net_reversal: totRev - totAgg,
        bidirectional: revUp.length > 0 && revDn.length > 0,
        lincs: lincsInfo,
        pv: compactDrugPv(pvRec),
        safety_risk: safety.safety_risk,
        safety_flags: safety.safety_flags,
        crispri_sasp: safety.crispri_sasp,
      });
    }
    reversingCompounds.sort((a, b) =>
      Number(b.bidirectional) - Number(a.bidirectional)
      || b.net_reversal - a.net_reversal
      || b.total_reversed - a.total_reversed
      || clinicalStageRank(b.max_stage) - clinicalStageRank(a.max_stage)
      || Number(b.lincs?.concordance === 'confirmed') - Number(a.lincs?.concordance === 'confirmed')
      || Number(!a.drugage) - Number(!b.drugage)
      || a.compound.localeCompare(b.compound),
    );
  }

  // Empirical LINCS L1000 human mRNA reversal screen across all 587 matched HALO drugs.
  const lincsEmpiricalCompounds: LincsEmpiricalHit[] = [];
  if (pureUpSymSet.size + pureDownSymSet.size >= 2) {
    for (const lrec of Object.values(cross.lincs_l1000_drugs ?? {})) {
      const scored = scoreLincsBidirectional(lrec, pureUpSymSet, pureDownSymSet);
      if (scored.net_reversal < 2 || scored.total_reversed < 2) continue;
      lincsEmpiricalCompounds.push({
        compound: lrec.halo_compound,
        lincs_name: lrec.lincs_name,
        compound_key: lrec.compound_key,
        catalog_sources: lrec.catalog_sources,
        is_clinical: lrec.catalog_sources.includes('clinical'),
        max_stage: lrec.max_stage,
        reverses_up: scored.reverses_up,
        reverses_down: scored.reverses_down,
        aggravates_up: scored.aggravates_up,
        aggravates_down: scored.aggravates_down,
        total_reversed: scored.total_reversed,
        total_aggravated: scored.total_aggravated,
        net_reversal: scored.net_reversal,
        bidirectional: scored.reverses_up.length > 0 && scored.reverses_down.length > 0,
        senmayo_net: lrec.senmayo_net,
        reverses_organs: lrec.reverses_organs,
        aggravates_organs: lrec.aggravates_organs,
        exercise_concordance: lrec.exercise_concordance ?? null,
        bbb: lookupDrugBbb(cross, lrec.halo_compound) ?? lookupDrugBbb(cross, lrec.lincs_name),
        pv: compactDrugPv(lookupDrugPv(cross, lrec.halo_compound)),
      });
    }
    lincsEmpiricalCompounds.sort((a, b) =>
      Number(b.bidirectional) - Number(a.bidirectional)
      || b.net_reversal - a.net_reversal
      || b.total_reversed - a.total_reversed
      || clinicalStageRank(b.max_stage) - clinicalStageRank(a.max_stage)
      || a.compound.localeCompare(b.compound),
    );
  }

  // Deterministic 2-drug clinical combination solver with HPA cross-tissue toxicity overlap check.
  const reversingCombinations: BidirectionalComboHit[] = [];
  const clinPool = (() => {
    const all = reversingCompounds.filter(c => c.is_clinical && c.net_reversal >= 1);
    // Keep top 12 overall + up to 8 lower-risk clinical drugs so safe pairs are explored too.
    const head = all.slice(0, 12);
    const seen = new Set(head.map(c => c.compound));
    const safeExtra = all.filter(c => c.safety_risk !== 'high' && !seen.has(c.compound)).slice(0, 8);
    return [...head, ...safeExtra];
  })();
  const tissuePeak = (seedIds: Set<string>, cellKey: string) => {
    let best = 0;
    for (const id of seedIds) {
      const val = Number(profById.get(id)?.single_cell?.cells?.[cellKey] ?? 0);
      if (val > best) best = val;
    }
    return best;
  };
  const mergeState = (
    a?: 'increased' | 'decreased' | 'conflicting',
    b?: 'increased' | 'decreased' | 'conflicting',
  ): 'increased' | 'decreased' | 'conflicting' | undefined => {
    if (!a) return b;
    if (!b) return a;
    if (a === b) return a;
    return 'conflicting';
  };
  const rawCombos: BidirectionalComboHit[] = [];
  for (let i = 0; i < clinPool.length; i++) {
    const a = clinPool[i];
    const seedsA = seedIdsByCmp.get(a.compound);
    const mapA = stateByCmp.get(a.compound);
    if (!seedsA || !mapA) continue;
    for (let j = i + 1; j < clinPool.length; j++) {
      const b = clinPool[j];
      const seedsB = seedIdsByCmp.get(b.compound);
      const mapB = stateByCmp.get(b.compound);
      if (!seedsB || !mapB) continue;
      // Skip redundant drugs sharing any primary target.
      if ([...seedsA].some(id => seedsB.has(id))) continue;
      const revUp: string[] = [];
      const revDn: string[] = [];
      let agg = 0;
      for (const nid of pureUpIds) {
        const st = mergeState(mapA.get(nid), mapB.get(nid));
        const sym = symById.get(nid);
        if (!st || !sym) continue;
        if (st === 'decreased') revUp.push(sym);
        else if (st === 'increased') agg += 1;
      }
      for (const nid of pureDownIds) {
        const st = mergeState(mapA.get(nid), mapB.get(nid));
        const sym = symById.get(nid);
        if (!st || !sym) continue;
        if (st === 'increased') revDn.push(sym);
        else if (st === 'decreased') agg += 1;
      }
      const totRev = revUp.length + revDn.length;
      const net = totRev - agg;
      const gain = net - Math.max(a.net_reversal, b.net_reversal);
      if (gain < 2 || totRev < 4) continue;
      const overlapping: string[] = [];
      for (const [cellKey, cellLabel] of CRITICAL_HPA_CELLS) {
        if (tissuePeak(seedsA, cellKey) >= 15 && tissuePeak(seedsB, cellKey) >= 15) {
          overlapping.push(cellLabel);
        }
      }
      const pvA = lookupDrugPv(cross, a.compound);
      const pvB = lookupDrugPv(cross, b.compound);
      const sFaers = sharedFaersEvents(pvA, pvB);
      const sPk = sharedPkGenes(pvA, pvB);
      const flags = [
        ...overlapping.map(t => `Overlapping ${t.toLowerCase()} exposure`),
        ...(sPk.length ? [`Shared PK/ADME: ${sPk.slice(0, 3).join(', ')}`] : []),
        ...(sFaers.length ? [`Shared FAERS: ${sFaers.slice(0, 2).join(', ')}`] : []),
        ...a.safety_flags.slice(0, 1),
        ...b.safety_flags.slice(0, 1),
      ];
      const riskOrder = { low: 0, moderate: 1, high: 2 };
      const worstArm = riskOrder[a.safety_risk] >= riskOrder[b.safety_risk] ? a.safety_risk : b.safety_risk;
      const comboRisk: 'low' | 'moderate' | 'high' = overlapping.length > 0
        ? 'high'
        : (sFaers.length > 0 || sPk.length > 0) && worstArm === 'low'
          ? 'moderate'
          : worstArm;
      revUp.sort(); revDn.sort();
      rawCombos.push({
        drug_a: a.compound,
        drug_b: b.compound,
        stage_a: a.max_stage,
        stage_b: b.max_stage,
        targets_a: a.targets.slice(0, 3).map(t => t.symbol),
        targets_b: b.targets.slice(0, 3).map(t => t.symbol),
        reverses_up: revUp,
        reverses_down: revDn,
        total_reversed: totRev,
        total_aggravated: agg,
        net_reversal: net,
        synergy_gain: gain,
        safety_risk: comboRisk,
        overlapping_tissues: overlapping,
        shared_faers_events: sFaers.slice(0, 6),
        shared_pk_genes: sPk.slice(0, 6),
        safety_flags: [...new Set(flags)].slice(0, 3),
      });
    }
  }
  const comboRiskRank = { low: 0, moderate: 1, high: 2 };
  rawCombos.sort((x, y) =>
    Number(x.overlapping_tissues.length > 0) - Number(y.overlapping_tissues.length > 0)
    || comboRiskRank[x.safety_risk] - comboRiskRank[y.safety_risk]
    || y.net_reversal - x.net_reversal
    || y.synergy_gain - x.synergy_gain
    || (clinicalStageRank(y.stage_a) + clinicalStageRank(y.stage_b)) - (clinicalStageRank(x.stage_a) + clinicalStageRank(x.stage_b))
    || x.drug_a.localeCompare(y.drug_a),
  );
  // Cap any single drug at 2 pairs and deduplicate identical target-pair mechanisms (keeping highest stage).
  const pairUsage = new Map<string, number>();
  const seenMech = new Set<string>();
  for (const combo of rawCombos) {
    if (reversingCombinations.length >= 8) break;
    const mechKey = [combo.targets_a.join(','), combo.targets_b.join(',')].sort().join('||');
    if (seenMech.has(mechKey)) continue;
    const ua = pairUsage.get(combo.drug_a) ?? 0;
    const ub = pairUsage.get(combo.drug_b) ?? 0;
    if (ua >= 2 || ub >= 2) continue;
    seenMech.add(mechKey);
    pairUsage.set(combo.drug_a, ua + 1);
    pairUsage.set(combo.drug_b, ub + 1);
    reversingCombinations.push(combo);
  }

  const upSetUpper = new Set(upPureSyms.map(s => s.toUpperCase()));
  const dnSetUpper = new Set(downPureSyms.map(s => s.toUpperCase()));
  const buildDirRef = (mod: 'tr' | 'ta' | 'in') => {
    const u = new Set<string>();
    const d = new Set<string>();
    for (const p of Object.values(profiles)) {
      const m = p.human_interventions?.metamex?.modalities?.[mod];
      if (!m) continue;
      if (m.logfc > 0) u.add(p.symbol.toUpperCase());
      else if (m.logfc < 0) d.add(p.symbol.toUpperCase());
    }
    return { u, d };
  };
  const mptrU = new Set<string>();
  const mptrD = new Set<string>();
  for (const p of Object.values(profiles)) {
    const st = p.human_interventions?.mptr_state;
    if (st === 'temp_up') mptrU.add(p.symbol.toUpperCase());
    else if (st === 'temp_down') mptrD.add(p.symbol.toUpperCase());
  }
  const scoreDir = (id: string, label: string, refU: Set<string>, refD: Set<string>): BidirectionalInterventionAlignment => {
    const same = [...upSetUpper].filter(s => refU.has(s)).concat([...dnSetUpper].filter(s => refD.has(s))).sort();
    const opp = [...upSetUpper].filter(s => refD.has(s)).concat([...dnSetUpper].filter(s => refU.has(s))).sort();
    return {
      id,
      label,
      concordant: same.length,
      opposite: opp.length,
      net: same.length - opp.length,
      concordant_genes: same.slice(0, 8),
      opposite_genes: opp.slice(0, 8),
    };
  };
  const trRef = buildDirRef('tr');
  const taRef = buildDirRef('ta');
  const inRef = buildDirRef('in');
  const biInterventions: BidirectionalInterventionAlignment[] = [
    scoreDir('metamex_tr', 'Human resistance training (MetaMEx TR)', trRef.u, trRef.d),
    scoreDir('metamex_ta', 'Human endurance training (MetaMEx TA)', taRef.u, taRef.d),
    scoreDir('metamex_in', 'Human physical inactivity (MetaMEx IN)', inRef.u, inRef.d),
    scoreDir('mptr_oskm', 'Human OSKM partial reprogramming (Gill 2022)', mptrU, mptrD),
  ];

  return {
    background: upEnr.background,
    summary: {
      up_input: upTerms.length,
      down_input: downTerms.length,
      up_matched: pureUpIds.size,
      down_matched: pureDownIds.size,
      overlap_excluded: overlapSyms,
      up_unmatched: upRes.unmatched,
      down_unmatched: downRes.unmatched,
      up_senmayo_matched: upEnr.senmayo_benchmark.total_matched,
      down_senmayo_matched: downEnr.senmayo_benchmark.total_matched,
      bidirectional_compounds: reversingCompounds.filter(c => c.bidirectional).length,
      total_reversing_compounds: reversingCompounds.length,
      lincs_empirical_found: lincsEmpiricalCompounds.length,
      master_regulators_found: masterRegulators.length,
    },
    human_intervention_alignment: biInterventions,
    up_enrichment: {
      senescence: upEnr.senescence_enrichment,
      processes: upEnr.process_enrichment.filter(r => r.overlap > 0),
      organs: upEnr.organ_enrichment.filter(r => r.overlap > 0),
      senmayo_matched: upEnr.senmayo_benchmark.total_matched,
    },
    down_enrichment: {
      senescence: downEnr.senescence_enrichment,
      processes: downEnr.process_enrichment.filter(r => r.overlap > 0),
      organs: downEnr.organ_enrichment.filter(r => r.overlap > 0),
      senmayo_matched: downEnr.senmayo_benchmark.total_matched,
    },
    reversing_compounds: (() => {
      const clinAll = reversingCompounds.filter(c => c.is_clinical);
      const topClin = clinAll.slice(0, 30);
      const seen = new Set(topClin.map(c => c.compound));
      const extraSafe = clinAll.filter(c => c.safety_risk !== 'high' && !seen.has(c.compound)).slice(0, 15);
      const research = reversingCompounds.filter(c => !c.is_clinical).slice(0, 20);
      return [...topClin, ...extraSafe, ...research];
    })(),
    lincs_empirical_compounds: lincsEmpiricalCompounds.slice(0, 20),
    reversing_combinations: reversingCombinations,
    master_regulators: masterRegulators.slice(0, 20),
    matched_profiles: [...upEnr.matched_genes, ...downEnr.matched_genes],
  };
}

export function computeMultiOmicEnrichment(
  cross: CrossSourceIndex,
  matchedSymbols: string[],
): EnrichmentRow[] {
  const profiles = Object.values(cross.gene_profiles);
  const universe = profiles.length;
  const querySet = new Set(matchedSymbols.map(s => s.toUpperCase()));
  const qSize = querySet.size;
  if (qSize === 0 || universe === 0) return [];

  const tracks: { id: string; name: string; test: (p: GeneProfile) => boolean }[] = [
    {
      id: 'plasma_age',
      name: 'Human plasma aging biomarkers (Oh 2023 + UKB ProtAge)',
      test: p => Boolean(p.plasma_biomarker && ['increases', 'decreases', 'protage_only'].includes(p.plasma_biomarker.direction)),
    },
    {
      id: 'plasma_up',
      name: 'Circulating plasma proteins increasing with age (Oh 2023)',
      test: p => p.plasma_biomarker?.direction === 'increases',
    },
    {
      id: 'plasma_down',
      name: 'Circulating plasma proteins decreasing with age (Oh 2023)',
      test: p => p.plasma_biomarker?.direction === 'decreases',
    },
    {
      id: 'blood_mrna',
      name: 'Whole-blood aging mRNA replicated (Peters 2015 N=14,983)',
      test: p => Boolean(p.aging_transcriptomics?.blood_direction),
    },
    {
      id: 'brain_mrna',
      name: 'Human brain aging mRNA replicated (Peters 2015)',
      test: p => Boolean(p.aging_transcriptomics?.brain_direction),
    },
    {
      id: 'dnam_mortality',
      name: 'DNA methylation all-cause mortality CpGs (Bernabeu 2023 N=18,413)',
      test: p => (p.epigenetic_methylation?.mortality_cpgs ?? 0) > 0,
    },
    {
      id: 'dnam_aging',
      name: 'DNA methylation aging EWAS & clocks (Bernabeu 2023 + Horvath)',
      test: p => Boolean(p.epigenetic_methylation),
    },
    {
      id: 'causal_genetics',
      name: 'Human causal aging genetics (SMR / Clock GWAS / UKB)',
      test: p => Boolean(p.causal_genetics),
    },
    {
      id: 'ukb_cis_pqtl',
      name: 'UKB-PPP N=54,219 cis-pQTL MR instruments (Sun 2023)',
      test: p => Boolean(p.ukb_pqtl?.has_cis_pqtl),
    },
    {
      id: 'ukb_sex_dimorphic',
      name: 'UKB-PPP N=54,219 human Age*Sex dimorphic plasma proteins (Sun 2023)',
      test: p => Boolean(p.ukb_pqtl?.sex_dimorphic),
    },
    {
      id: 'crispri_rpe1',
      name: 'Empirical diploid non-cancer RPE1 CRISPRi Perturb-seq (Replogle 2022)',
      test: p => Boolean(p.perturbseq?.has_rpe1_non_cancer),
    },
    {
      id: 'crispri_strong_hit',
      name: 'Strong CRISPRi transcriptome reprogramming hits (Replogle 2022)',
      test: p => Boolean(p.perturbseq?.strong_transcriptome_hit),
    },
    {
      id: 'well_ordered_pdb',
      name: 'Well-ordered 3D structures with PDBs (AlphaFold v6)',
      test: p => p.structure?.structural_class === 'well_ordered' && (p.structure?.pdb_count ?? 0) > 0,
    },
    {
      id: 'clinical_non_essential',
      name: 'Clinical-stage DepMap non-essential drug targets (Open Targets)',
      test: p => Boolean(p.clinical && p.clinical.clinical_drug_count > 0 && p.clinical.is_essential === false),
    },
    {
      id: 'senepy_universal',
      name: 'Universal human single-cell senescence (SenePy 2025)',
      test: p => Boolean(p.senepy?.universal_human),
    },
    {
      id: 'senepy_hippocampus',
      name: 'Human hippocampus senescent cells (SenePy 2025)',
      test: p => Boolean(p.senepy?.hippocampus_senescent),
    },
    {
      id: 'sc_immune_multi',
      name: 'Multi-lineage single-cell immune clocks (Li 2025)',
      test: p => (p.sc_immune_clock?.lineage_count ?? 0) >= 2,
    },
    {
      id: 'sc_immune_divergent',
      name: 'Lineage-divergent immune clock genes (Li 2025)',
      test: p => p.sc_immune_clock?.direction === 'lineage_divergent',
    },
    {
      id: 'shen_crest_44',
      name: 'Age ~44 mid-life aging wave (Shen 2024 Crest 1)',
      test: p => Boolean(p.aging_wave?.crest_44),
    },
    {
      id: 'shen_crest_60',
      name: 'Age ~60 late-life aging wave (Shen 2024 Crest 2)',
      test: p => Boolean(p.aging_wave?.crest_60),
    },
    {
      id: 'shen_rapid_rise_60',
      name: 'Age-60 rapid-rise clusters 2 & 5 (Shen 2024)',
      test: p => p.aging_wave?.trajectory_pattern === 'rapid_rise_60',
    },
    {
      id: 'centenarian_youth',
      name: 'Youth-preserved in 100+y centenarians (SWISS100)',
      test: p => p.centenarian_proteome?.centenarian_class === 'youth_preserved',
    },
    {
      id: 'codd_telomere',
      name: 'Causal human telomere length genetics (Codd 2021 N=472k)',
      test: p => Boolean(p.telomere_genetics),
    },
    {
      id: 'kedlian_musc',
      name: 'Human MuSC muscle stem cell aging (Kedlian 2024)',
      test: p => Boolean(p.muscle_sc?.musc_direction),
    },
    {
      id: 'kedlian_myofibers',
      name: 'Human skeletal myofiber aging (Kedlian 2024)',
      test: p => Boolean(p.muscle_sc?.myofiber_direction),
    },
    {
      id: 'kedlian_nmj',
      name: 'Human muscle NMJ / Schwann aging (Kedlian 2024)',
      test: p => Boolean(p.muscle_sc?.nmj_changed),
    },
    {
      id: 'basisty_core_sasp',
      name: 'Core secreted SASP proteins across IR/RAS/ATV (Basisty 2020)',
      test: p => Boolean(p.sasp_secretome?.core_sasp_3inducers),
    },
    {
      id: 'basisty_exosome_sasp',
      name: 'Exosome SASP cargo upregulated (Basisty 2020)',
      test: p => Boolean(p.sasp_secretome?.exosome_up),
    },
    {
      id: 'seaad_vulnerable_neurons',
      name: 'SEA-AD vulnerable Sst/Pvalb brain neurons (Gabitto 2024)',
      test: p => ['dual_enriched', 'dual_depleted', 'sst_or_pvalb_enriched', 'sst_or_pvalb_depleted', 'discordant_interneuron'].includes(p.brain_seaad?.neuron_vulnerability ?? ''),
    },
    {
      id: 'heart_sc_aging',
      name: 'Heart snRNA+snATAC aging (Read 2024)',
      test: p => Boolean(p.heart_sc),
    },
    {
      id: 'adipose_sc_aging',
      name: 'Adipose snRNA aging (Whytock 2024)',
      test: p => Boolean(p.adipose_sc),
    },
    {
      id: 'skin_sc_aging',
      name: 'Skin fibroblast scRNA aging (Sole-Boldo 2020)',
      test: p => Boolean(p.skin_sc),
    },
    {
      id: 'pan_organ_sc_4plus',
      name: 'Pan-organ single-cell aging (4+ of 6 organs)',
      test: p => (p.sc_organ_count ?? 0) >= 4,
    },
    {
      id: 'dna_repair_crew',
      name: 'Human DNA repair crew (Reactome 98)',
      test: p => Boolean(p.dna_arch?.is_dna_repair),
    },
    {
      id: 'clinvar_base_editable',
      name: 'ClinVar base-editable aging loci (ABE / CBE GRCh38)',
      test: p => ((p.dna_locus_summary?.clinvar_abe ?? 0) + (p.dna_locus_summary?.clinvar_cbe ?? 0)) > 0,
    },
    {
      id: 'promoter_aging_cpg',
      name: 'Promoter aging / mortality CpG sites (+-2 kb TSS)',
      test: p => (p.dna_locus_summary?.promoter_cpgs ?? 0) > 0,
    },
    {
      id: 'pan_tissue_somatic_driver',
      name: 'Pan-tissue normal human somatic clone drivers (2+ tissues)',
      test: p => (p.pan_tissue_somatic?.length ?? 0) >= 2,
    },
    {
      id: 'mtdna_nuclear_control',
      name: 'Nuclear control of mitochondrial DNA (Chong 2022 / Gupta 2023)',
      test: p => Boolean(p.mtdna_genetics),
    },
    {
      id: 'consensus_cell_reset',
      name: 'Consensus human cell reset (Sarkar 2020 + Gill 2022)',
      test: p => Boolean(p.transient_reprogramming && p.human_interventions?.mptr_state),
    },
    {
      id: 'mammal_longevity_dna',
      name: 'Long-lived mammal DNA constraint (Kowalczyk 2020, 61 mammals)',
      test: p => ['constrained_long_lived', 'dual_longevity_signal'].includes(p.mammal_evolution?.evolution_class ?? ''),
    },
  ];

  const raw = tracks.map(tr => {
    const bgGenes: string[] = [];
    const hitGenes: string[] = [];
    for (const p of profiles) {
      if (!tr.test(p)) continue;
      bgGenes.push(p.symbol);
      if (querySet.has(p.symbol.toUpperCase())) hitGenes.push(p.symbol);
    }
    const bg = bgGenes.length;
    const ov = hitGenes.length;
    const expected = (bg * qSize) / universe;
    const fold = expected > 0 ? ov / expected : 0;
    const pval = fisherRightTail(ov, bg, qSize, universe);
    hitGenes.sort();
    return {
      id: tr.id,
      name: tr.name,
      overlap: ov,
      background: bg,
      fold_enrichment: fold,
      p_value: pval,
      fdr: 1,
      genes: hitGenes,
    };
  });

  const fdrs = benjaminiHochberg(raw.map(r => r.p_value));
  return raw
    .map((r, i) => ({ ...r, fdr: fdrs[i] }))
    .filter(r => r.overlap > 0)
    .sort((a, b) => a.p_value - b.p_value || b.overlap - a.overlap);
}

function fmtMdP(p: number): string {
  if (p >= 0.01) return p.toFixed(3);
  if (p >= 0.0001) return p.toFixed(4);
  return p.toExponential(2);
}

export function buildEnrichmentDossierMarkdown(
  res: GeneSetEnrichment,
  multiOmic: EnrichmentRow[],
): string {
  const lines: string[] = [
    '# HALO Gene-Set Aging Enrichment Report',
    '',
    `- Input genes: ${res.input_count} (${res.matched_count} matched in HALO's ${res.background.universe_size.toLocaleString('en-US')}-gene aging atlas)`,
    `- SenMayo SASP overlap: ${res.senmayo_benchmark.total_matched} of ${res.senmayo_benchmark.panel_size} (${res.senmayo_benchmark.atlas_matched.length} in HALO atlas)`,
    `- Internal SIGNOR signaling edges: ${res.internal_causal_edges.length}; BioGRID physical pairs: ${res.internal_physical_pairs.length}`,
    '',
    '## 1. Reactome Aging Hallmarks',
    '',
  ];
  const procs = res.process_enrichment.filter(r => r.overlap > 0).slice(0, 10);
  if (procs.length) {
    lines.push('| Hallmark | Overlap | Fold | BH-FDR | Genes |');
    lines.push('| --- | ---: | ---: | ---: | --- |');
    for (const r of procs) {
      lines.push(`| ${r.name} | ${r.overlap}/${r.background} | ${r.fold_enrichment.toFixed(1)}x | ${fmtMdP(r.fdr)} | ${r.genes.slice(0, 8).join(', ')} |`);
    }
  } else {
    lines.push('No matched genes map to the 14 Reactome aging processes.');
  }

  lines.push('', '## 2. Human Aging Organs (GTEx + Oh 2023)', '');
  const organs = res.organ_enrichment.filter(r => r.overlap > 0).slice(0, 8);
  if (organs.length) {
    lines.push('| Organ | Overlap | Fold | BH-FDR | Genes |');
    lines.push('| --- | ---: | ---: | ---: | --- |');
    for (const r of organs) {
      lines.push(`| ${r.name} | ${r.overlap}/${r.background} | ${r.fold_enrichment.toFixed(1)}x | ${fmtMdP(r.fdr)} | ${r.genes.slice(0, 8).join(', ')} |`);
    }
  } else {
    lines.push('No organ-enriched aging gene overlaps.');
  }

  const sigMarkers = [...res.senescence_enrichment, ...multiOmic]
    .filter(r => r.overlap > 0 && r.fdr < 0.05)
    .sort((a, b) => a.fdr - b.fdr)
    .slice(0, 10);
  if (sigMarkers.length) {
    lines.push('', '## 3. Significant Senescence & Multi-Omic Markers (FDR < 0.05)', '');
    lines.push('| Marker | Overlap | Fold | BH-FDR |');
    lines.push('| --- | ---: | ---: | ---: |');
    for (const r of sigMarkers) {
      lines.push(`| ${r.name} | ${r.overlap}/${r.background} | ${r.fold_enrichment.toFixed(1)}x | ${fmtMdP(r.fdr)} |`);
    }
  }

  const clin = res.repurposing_compounds.filter(c => c.is_clinical).slice(0, 12);
  lines.push('', '## 4. Candidate Clinical Drugs (1-to-2-Step SIGNOR Signaling)', '');
  if (clin.length) {
    lines.push('| Drug | Stage | Human safety | Decreased | Increased | Targets |');
    lines.push('| --- | --- | --- | ---: | ---: | --- |');
    for (const c of clin) {
      const safetyText = c.safety_flags.length ? `${c.safety_risk} (${c.safety_flags.slice(0, 2).join('; ')})` : c.safety_risk;
      lines.push(`| ${formatCompoundName(c.compound)} | ${formatClinicalStage(c.max_stage)} | ${safetyText} | ${c.decreased_genes.length} | ${c.increased_genes.length} | ${c.targets.map(t => `${t.symbol}:${t.polarity}`).join(', ')} |`);
    }
  } else {
    lines.push('No clinical drugs reached at least two matched genes within 1 to 2 signaling steps.');
  }

  lines.push('', '---', 'Generated locally by HALO (https://bioassembly.github.io/halo/). Sources: Reactome 98, SIGNOR 4.0, Open Targets 26.09, HPA 26.0, GenAge 21, CellAge 3, SenMayo, Oh 2023, Sun 2023, Replogle 2022.');
  return lines.join('\n') + '\n';
}

export function buildSignatureDossierMarkdown(res: BidirectionalSignatureResult): string {
  const lines: string[] = [
    '# HALO Up / Down DEG Signature Reversal Report',
    '',
    `- Up-regulated matched: ${res.summary.up_matched} of ${res.summary.up_input} (SenMayo SASP: ${res.summary.up_senmayo_matched})`,
    `- Down-regulated matched: ${res.summary.down_matched} of ${res.summary.down_input} (SenMayo SASP: ${res.summary.down_senmayo_matched})`,
    `- Clinical candidate drugs scored: ${res.reversing_compounds.filter(c => c.is_clinical).length}; upstream regulators: ${res.master_regulators.length}`,
    '',
    '## 1. Top Clinical Drugs Predicted to Reverse This Signature',
    '',
  ];
  const clin = res.reversing_compounds.filter(c => c.is_clinical).slice(0, 15);
  if (clin.length) {
    lines.push('| Drug | Stage | SIGNOR net | LINCS L1000 mRNA | Human safety | Targets |');
    lines.push('| --- | --- | ---: | --- | --- | --- |');
    for (const c of clin) {
      const safetyText = c.safety_flags.length ? `${c.safety_risk} (${c.safety_flags[0]})` : c.safety_risk;
      const lincsText = c.lincs && c.lincs.concordance !== 'no_overlap'
        ? `${c.lincs.concordance} (${c.lincs.net_reversal >= 0 ? `+${c.lincs.net_reversal}` : c.lincs.net_reversal})`
        : 'not profiled';
      lines.push(`| ${formatCompoundName(c.compound)} | ${formatClinicalStage(c.max_stage)} | ${c.net_reversal > 0 ? `+${c.net_reversal}` : c.net_reversal} | ${lincsText} | ${safetyText} | ${c.targets.map(t => `${t.symbol}:${t.polarity}`).join(', ')} |`);
    }
  } else {
    lines.push('No clinical drugs met the 2-gene reversal threshold.');
  }

  if (res.lincs_empirical_compounds.length) {
    lines.push('', '## 2. Empirical Human Cell-Line Reversal (NIH LINCS L1000)', '');
    lines.push('| Compound | Catalog | L1000 net | Reverses organs (GTEx) | Aggravates organs (GTEx) |');
    lines.push('| --- | --- | ---: | --- | --- |');
    for (const c of res.lincs_empirical_compounds.slice(0, 12)) {
      lines.push(`| ${formatCompoundName(c.compound)} | ${c.catalog_sources.join(', ')} | +${c.net_reversal} | ${c.reverses_organs.join(', ') || 'none'} | ${c.aggravates_organs.join(', ') || 'none'} |`);
    }
  }

  if (res.reversing_combinations.length) {
    lines.push('', '## 3. Synergistic 2-Drug Clinical Combinations', '');
    lines.push('| Pair | Net | Gain | Human safety | Targets |');
    lines.push('| --- | ---: | ---: | --- | --- |');
    for (const c of res.reversing_combinations) {
      const safetyText = c.safety_flags.length ? `${c.safety_risk} (${c.safety_flags[0]})` : c.safety_risk;
      lines.push(`| ${formatCompoundName(c.drug_a)} + ${formatCompoundName(c.drug_b)} | +${c.net_reversal} | +${c.synergy_gain} | ${safetyText} | ${c.targets_a.join(', ')} + ${c.targets_b.join(', ')} |`);
    }
  }

  lines.push('', '## 4. Upstream Regulators', '');
  if (res.master_regulators.length) {
    lines.push('| Regulator | Role | Recommended test | Net score |');
    lines.push('| --- | --- | --- | ---: |');
    for (const r of res.master_regulators.slice(0, 12)) {
      lines.push(`| ${r.symbol} | ${r.role === 'signature_driver' ? 'Driver' : 'Repressor'} | ${r.recommended_action} ${r.symbol} | ${r.net_alignment} |`);
    }
  }

  const sigOrgansUp = res.up_enrichment.organs.filter(r => r.fdr < 0.05);
  const sigOrgansDn = res.down_enrichment.organs.filter(r => r.fdr < 0.05);
  if (sigOrgansUp.length || sigOrgansDn.length) {
    lines.push('', '## 5. Significant Human Aging Organs (FDR < 0.05)', '');
    for (const o of sigOrgansUp) lines.push(`- Up-regulated: **${o.name}** (${o.overlap}/${o.background}, ${o.fold_enrichment.toFixed(1)}x, FDR ${fmtMdP(o.fdr)})`);
    for (const o of sigOrgansDn) lines.push(`- Down-regulated: **${o.name}** (${o.overlap}/${o.background}, ${o.fold_enrichment.toFixed(1)}x, FDR ${fmtMdP(o.fdr)})`);
  }

  lines.push('', '---', 'Generated locally by HALO (https://bioassembly.github.io/halo/). Sources: SIGNOR 4.0, Open Targets 26.09, HPA 26.0, GTEx v8, NIH LINCS L1000, Oh 2023, Sun 2023, Replogle 2022, Reactome 98.');
  return lines.join('\n') + '\n';
}
