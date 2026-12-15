import type {
  CausalInteraction,
  ChemicalModulator,
  CrossSourceIndex,
  GapCandidate,
  GeneProfile,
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

export interface RepurposingCompoundHit {
  compound: string;
  db: string;
  compound_id: string;
  drugage: ChemicalModulator['drugage'];
  targets: { symbol: string; polarity: CausalInteraction['polarity'] }[];
  decreased_genes: string[];
  increased_genes: string[];
  conflicting_genes: string[];
  total_directional: number;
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
  const byCmp = new Map<string, ChemicalModulator[]>();
  for (const m of cross.chemical_modulators ?? []) {
    let list = byCmp.get(m.compound);
    if (!list) { list = []; byCmp.set(m.compound, list); }
    list.push(m);
  }
  const repurposingCompounds: RepurposingCompoundHit[] = [];
  if (qSize >= 2) {
    for (const [cname, mods] of byCmp.entries()) {
      const seedIds = new Set(mods.map(m => m.gene_id));
      const stMap = new Map<string, 'increased' | 'decreased' | 'conflicting'>();
      for (const m of mods) stMap.set(m.gene_id, stateOf(new Set([edgeSign(m.polarity)])));
      const rs = new Map<string, Set<number>>();
      const hop1 = new Set<string>();
      const addSig = (nid: string, sig: number) => {
        let s = rs.get(nid);
        if (!s) { s = new Set(); rs.set(nid, s); }
        s.add(sig);
      };
      for (const m of mods) {
        const s0 = edgeSign(m.polarity);
        for (const e of adj.get(m.gene_id) ?? []) {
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
      repurposingCompounds.push({
        compound: cname,
        db: mods[0].db,
        compound_id: mods[0].compound_id,
        drugage: mods[0].drugage,
        targets: mods.map(m => ({ symbol: m.gene, polarity: m.polarity })),
        decreased_genes: dec,
        increased_genes: inc,
        conflicting_genes: conf,
        total_directional: dec.length + inc.length,
      });
    }
    repurposingCompounds.sort((a, b) =>
      b.decreased_genes.length - a.decreased_genes.length
      || b.total_directional - a.total_directional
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
    switchpoint_reactions: switchpointsHit.slice(0, 30),
    gap_candidates_hit: gapHits,
    internal_causal_edges: internalCausal,
    internal_physical_pairs: internalPhysical,
    chemical_modulators: chemicalModulators,
    upstream_regulators: upstreamRegulators.slice(0, 15),
    repurposing_compounds: repurposingCompounds.slice(0, 15),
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
    master_regulators_found: number;
  };
  up_enrichment: {
    senescence: EnrichmentRow[];
    processes: EnrichmentRow[];
    senmayo_matched: number;
  };
  down_enrichment: {
    senescence: EnrichmentRow[];
    processes: EnrichmentRow[];
    senmayo_matched: number;
  };
  reversing_compounds: BidirectionalCompoundHit[];
  master_regulators: BidirectionalRegulatorHit[];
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
  const byCmp = new Map<string, ChemicalModulator[]>();
  for (const m of cross.chemical_modulators ?? []) {
    let list = byCmp.get(m.compound);
    if (!list) { list = []; byCmp.set(m.compound, list); }
    list.push(m);
  }

  const reversingCompounds: BidirectionalCompoundHit[] = [];
  if (pureUpIds.size + pureDownIds.size >= 2) {
    for (const [cname, mods] of byCmp.entries()) {
      const seedIds = new Set(mods.map(m => m.gene_id));
      const stMap = new Map<string, 'increased' | 'decreased' | 'conflicting'>();
      for (const m of mods) stMap.set(m.gene_id, stateOf(new Set([edgeSign(m.polarity)])));
      const rs = new Map<string, Set<number>>();
      const hop1 = new Set<string>();
      const addSig = (nid: string, sig: number) => {
        let s = rs.get(nid);
        if (!s) { s = new Set(); rs.set(nid, s); }
        s.add(sig);
      };
      for (const m of mods) {
        const s0 = edgeSign(m.polarity);
        for (const e of adj.get(m.gene_id) ?? []) {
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
      reversingCompounds.push({
        compound: cname,
        db: mods[0].db,
        compound_id: mods[0].compound_id,
        drugage: mods[0].drugage,
        targets: mods.map(m => ({ symbol: m.gene, polarity: m.polarity })),
        reverses_up: revUp,
        reverses_down: revDn,
        aggravates_up: aggUp,
        aggravates_down: aggDn,
        conflicting_genes: conf,
        total_reversed: totRev,
        total_aggravated: totAgg,
        net_reversal: totRev - totAgg,
        bidirectional: revUp.length > 0 && revDn.length > 0,
      });
    }
    reversingCompounds.sort((a, b) =>
      Number(b.bidirectional) - Number(a.bidirectional)
      || b.net_reversal - a.net_reversal
      || b.total_reversed - a.total_reversed
      || Number(!a.drugage) - Number(!b.drugage)
      || a.compound.localeCompare(b.compound),
    );
  }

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
      master_regulators_found: masterRegulators.length,
    },
    up_enrichment: {
      senescence: upEnr.senescence_enrichment,
      processes: upEnr.process_enrichment.filter(r => r.overlap > 0),
      senmayo_matched: upEnr.senmayo_benchmark.total_matched,
    },
    down_enrichment: {
      senescence: downEnr.senescence_enrichment,
      processes: downEnr.process_enrichment.filter(r => r.overlap > 0),
      senmayo_matched: downEnr.senmayo_benchmark.total_matched,
    },
    reversing_compounds: reversingCompounds.slice(0, 25),
    master_regulators: masterRegulators.slice(0, 20),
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
