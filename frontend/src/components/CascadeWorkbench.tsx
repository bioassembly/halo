import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { api, type CausalPolarity, type ClinicalDrugEntry, type CrossSourceIndex } from '../lib/api';
import './cascadeDiagram.css';
import { countLabel } from '../lib/assays';
import {
  computeCausalCascade,
  computeCombinationCascade,
  computeCompoundScreen,
  type CascadeResult,
  type ComboArmSpec,
  type ComboCascadeResult,
  type ComboCategory,
  type ComboSafetyAudit,
  type MultiTargetSpec,
  type PredictedState,
  type ScreenSortKey,
} from '../lib/cascade';
import { downloadText } from '../lib/download';
import { buildComboDossierMarkdown } from '../lib/dossier';
import { formatCompoundName } from '../lib/enrichment';
import { buildSubnetworkGraphML, type GraphMLEdge, type GraphMLNode } from '../lib/graphml';
import { atlasSelectionPath, entityPath, genePairPath, isPages, sitePath } from '../lib/site';

const presets: { label: string; mode: 'gene' | 'compound'; value: string; action?: 'inhibit' | 'activate' }[] = [
  { label: 'Rapamycin (sirolimus)', mode: 'compound', value: 'sirolimus' },
  { label: 'Metformin', mode: 'compound', value: 'metformin' },
  { label: 'Trametinib', mode: 'compound', value: 'trametinib' },
  { label: 'Inhibit MTOR', mode: 'gene', value: 'MTOR', action: 'inhibit' },
  { label: 'Activate SIRT1', mode: 'gene', value: 'SIRT1', action: 'activate' },
  { label: 'Inhibit CDK2', mode: 'gene', value: 'CDK2', action: 'inhibit' },
  { label: 'Activate TP53', mode: 'gene', value: 'TP53', action: 'activate' },
];

const comboPresets: { label: string; a: ComboArmSpec; b: ComboArmSpec }[] = [
  {
    label: 'Rapamycin + Trametinib',
    a: { mode: 'compound', gene: 'MTOR', compound: 'sirolimus', action: 'inhibit' },
    b: { mode: 'compound', gene: 'MAP2K1', compound: 'trametinib', action: 'inhibit' },
  },
  {
    label: 'Everolimus + Trametinib',
    a: { mode: 'compound', gene: 'MTOR', compound: 'everolimus', action: 'inhibit' },
    b: { mode: 'compound', gene: 'MAP2K1', compound: 'trametinib', action: 'inhibit' },
  },
  {
    label: 'Rapamycin + Metformin',
    a: { mode: 'compound', gene: 'MTOR', compound: 'sirolimus', action: 'inhibit' },
    b: { mode: 'compound', gene: 'PRKAA2', compound: 'metformin', action: 'activate' },
  },
  {
    label: 'Everolimus + Metformin',
    a: { mode: 'compound', gene: 'MTOR', compound: 'everolimus', action: 'inhibit' },
    b: { mode: 'compound', gene: 'PRKAA2', compound: 'metformin', action: 'activate' },
  },
  {
    label: 'Inhibit MTOR + Activate SIRT1',
    a: { mode: 'gene', gene: 'MTOR', compound: 'sirolimus', action: 'inhibit' },
    b: { mode: 'gene', gene: 'SIRT1', compound: 'metformin', action: 'activate' },
  },
  {
    label: 'Navitoclax (BCL2/BCL2L1) + Dasatinib-like (SRC/ABL1)',
    a: {
      mode: 'multi_target',
      gene: 'BCL2',
      compound: 'sirolimus',
      action: 'inhibit',
      targets: [{ gene: 'BCL2', action: 'inhibit' }, { gene: 'BCL2L1', action: 'inhibit' }],
    },
    b: {
      mode: 'multi_target',
      gene: 'SRC',
      compound: 'trametinib',
      action: 'inhibit',
      targets: [{ gene: 'SRC', action: 'inhibit' }, { gene: 'ABL1', action: 'inhibit' }],
    },
  },
  {
    label: 'Rapamycin + Longevity stack (SIRT1+, PRKAA2+)',
    a: { mode: 'compound', gene: 'MTOR', compound: 'sirolimus', action: 'inhibit' },
    b: {
      mode: 'multi_target',
      gene: 'SIRT1',
      compound: 'metformin',
      action: 'activate',
      targets: [{ gene: 'SIRT1', action: 'activate' }, { gene: 'PRKAA2', action: 'activate' }],
    },
  },
  {
    label: 'Anakinra (IL1R1) + Rapamycin (MTOR)',
    a: { mode: 'compound', gene: 'IL1R1', compound: 'ANAKINRA', action: 'inhibit' },
    b: { mode: 'compound', gene: 'MTOR', compound: 'sirolimus', action: 'inhibit' },
  },
  {
    label: 'Bempedoic acid (ACLY) + Metformin',
    a: { mode: 'compound', gene: 'ACLY', compound: 'BEMPEDOIC ACID', action: 'inhibit' },
    b: { mode: 'compound', gene: 'PRKAA2', compound: 'metformin', action: 'activate' },
  },
];

interface GroupedDrugOptions {
  approvedNonOnc: ClinicalDrugEntry[];
  clinicalNonOnc: ClinicalDrugEntry[];
  signor: { name: string; drugage?: string }[];
  oncologyOnly: ClinicalDrugEntry[];
  otherClinical: ClinicalDrugEntry[];
}

function formatClinicalStage(stage: string): string {
  switch (stage) {
    case 'APPROVAL': return 'Approved';
    case 'PHASE_4': return 'Phase 4';
    case 'PHASE_3': return 'Phase 3';
    case 'PHASE_2_3': return 'Phase 2/3';
    case 'PHASE_2': return 'Phase 2';
    case 'PHASE_1_2': return 'Phase 1/2';
    case 'PHASE_1': return 'Phase 1';
    default: return stage ? stage.toLowerCase().replaceAll('_', ' ') : 'Clinical';
  }
}

function clinicalDrugLabel(d: ClinicalDrugEntry): string {
  const syms = d.targets.slice(0, 3).map(t => t.symbol).join(', ');
  const extra = d.targets.length > 3 ? ` +${d.targets.length - 3}` : '';
  return `${formatCompoundName(d.compound)} (${syms}${extra}, ${formatClinicalStage(d.max_stage)})`;
}

const multiPresets: { label: string; targets: MultiTargetSpec[] }[] = [
  {
    label: 'Navitoclax senolytic (BCL2 + BCL2L1)',
    targets: [{ gene: 'BCL2', action: 'inhibit' }, { gene: 'BCL2L1', action: 'inhibit' }],
  },
  {
    label: 'Dasatinib-like (SRC + ABL1)',
    targets: [{ gene: 'SRC', action: 'inhibit' }, { gene: 'ABL1', action: 'inhibit' }],
  },
  {
    label: 'SASP kinase block (JAK2 + TYK2 + MAPK14)',
    targets: [{ gene: 'JAK2', action: 'inhibit' }, { gene: 'TYK2', action: 'inhibit' }, { gene: 'MAPK14', action: 'inhibit' }],
  },
  {
    label: 'Longevity stack (MTOR-, SIRT1+, PRKAA2+)',
    targets: [{ gene: 'MTOR', action: 'inhibit' }, { gene: 'SIRT1', action: 'activate' }, { gene: 'PRKAA2', action: 'activate' }],
  },
];

function encodeTargetsParam(list: MultiTargetSpec[]): string {
  return list.filter(t => t.gene.trim()).map(t => `${t.action}:${t.gene.trim()}`).join(',');
}

function decodeTargetsParam(raw: string | null): MultiTargetSpec[] | null {
  if (!raw?.trim()) return null;
  const out: MultiTargetSpec[] = [];
  for (const part of raw.split(',')) {
    const trimmed = part.trim();
    if (!trimmed) continue;
    const idx = trimmed.indexOf(':');
    if (idx > 0) {
      const head = trimmed.slice(0, idx).toLowerCase();
      const sym = trimmed.slice(idx + 1).trim();
      if (sym && (head === 'inhibit' || head === 'activate')) {
        out.push({ gene: sym, action: head });
      }
    } else {
      out.push({ gene: trimmed, action: 'inhibit' });
    }
  }
  return out.length ? out.slice(0, 6) : null;
}

const paperUrl = (pmid: string) => 'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(pmid) + '/';

function serializeTsv(rows: (string | number | null | undefined)[][]) {
  return rows.map(fields => fields.map(v => {
    const s = v == null ? '' : String(v);
    return /[\t\n\r"]/.test(s) ? '"' + s.replaceAll('"', '""') + '"' : s;
  }).join('\t')).join('\n') + '\n';
}

function encodeArmParam(arm: ComboArmSpec): string {
  if (arm.mode === 'multi_target') return `stack:${encodeTargetsParam(arm.targets ?? [])}`;
  return arm.mode === 'compound' ? `compound:${arm.compound}` : `${arm.action}:${arm.gene}`;
}

function decodeArmParam(raw: string | null, fallback: ComboArmSpec): ComboArmSpec {
  if (!raw) return fallback;
  if (raw.toLowerCase().startsWith('stack:')) {
    const parsed = decodeTargetsParam(raw.slice(6));
    if (parsed?.length) return { ...fallback, mode: 'multi_target', targets: parsed };
    return fallback;
  }
  const idx = raw.indexOf(':');
  if (idx < 1) return fallback;
  const head = raw.slice(0, idx).toLowerCase();
  const tail = raw.slice(idx + 1).trim();
  if (!tail) return fallback;
  if (head === 'compound') return { ...fallback, mode: 'compound', compound: tail };
  if (head === 'inhibit' || head === 'activate') return { ...fallback, mode: 'gene', gene: tail, action: head };
  return fallback;
}

const stateColors: Record<PredictedState, { fill: string; stroke: string; text: string; label: string }> = {
  increased: { fill: '#ecfdf3', stroke: '#15803d', text: '#166534', label: 'Predicted increased' },
  decreased: { fill: '#fef2f2', stroke: '#c81e1e', text: '#991b1b', label: 'Predicted decreased' },
  conflicting: { fill: '#faf5ff', stroke: '#a21caf', text: '#86198f', label: 'Conflicting paths' },
};

const edgeColors: Record<CausalPolarity, { color: string; dash?: string; badge: string }> = {
  activates: { color: '#15803d', badge: '+' },
  inhibits: { color: '#c81e1e', dash: '7 3 2 3', badge: '−' },
  mixed: { color: '#a21caf', dash: '6 3 3 3', badge: '±' },
  unknown: { color: '#64748b', dash: '3 3', badge: '?' },
};

const comboCatLabels: Record<ComboCategory, string> = {
  convergent: 'Convergent (same direction)',
  opposing: 'Opposing / buffering',
  mixed_shared: 'Shared (conflicting)',
  only_a: 'Arm A only',
  only_b: 'Arm B only',
};

export default function CascadeWorkbench() {
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [failed, setFailed] = useState(false);
  const [tab, setTab] = useState<'single' | 'combo' | 'screen'>('single');

  // Single perturbation & custom multi-target state
  const [mode, setMode] = useState<'gene' | 'compound' | 'multi_target'>('gene');
  const [gene, setGene] = useState('MTOR');
  const [compound, setCompound] = useState('sirolimus');
  const [multiTargets, setMultiTargets] = useState<MultiTargetSpec[]>(multiPresets[0].targets);
  const [action, setAction] = useState<'inhibit' | 'activate'>('inhibit');
  const [depth, setDepth] = useState<1 | 2>(2);
  const [directOnly, setDirectOnly] = useState(false);
  const [hopFilter, setHopFilter] = useState<'' | '1' | '2'>('');
  const [stateFilter, setStateFilter] = useState<'' | PredictedState>('');
  const [search, setSearch] = useState('');

  // Dual-arm combination state
  const [armA, setArmA] = useState<ComboArmSpec>(comboPresets[0].a);
  const [armB, setArmB] = useState<ComboArmSpec>(comboPresets[0].b);
  const [comboFilter, setComboFilter] = useState<'' | ComboCategory | 'loop'>('');
  const [comboSearch, setComboSearch] = useState('');

  // Compound screener & orthogonal partner recommender state
  const [screenAnchor, setScreenAnchor] = useState('');
  const [excludeShared, setExcludeShared] = useState(true);
  const [screenDrugAgeOnly, setScreenDrugAgeOnly] = useState(false);
  const [screenHallmark, setScreenHallmark] = useState('');
  const [screenSearch, setScreenSearch] = useState('');
  const [screenSort, setScreenSort] = useState<ScreenSortKey>('hallmarks');
  const [screenLimit, setScreenLimit] = useState(40);

  useEffect(() => {
    let active = true;
    api.crossSource()
      .then(data => { if (active) setCross(data); })
      .catch(() => { if (active) setFailed(true); });
    const params = new URLSearchParams(location.search);
    const pTab = params.get('tab');
    const pDepth = params.get('depth');
    if (pDepth === '1' || pDepth === '2') setDepth(Number(pDepth) as 1 | 2);

    if (pTab === 'combo') {
      setTab('combo');
      setArmA(decodeArmParam(params.get('a'), comboPresets[0].a));
      setArmB(decodeArmParam(params.get('b'), comboPresets[0].b));
    } else if (pTab === 'screen') {
      setTab('screen');
      const pAnchor = params.get('anchor')?.trim() ?? '';
      if (pAnchor) {
        setScreenAnchor(pAnchor);
        setScreenSort('loops');
      }
    } else {
      const pTargets = decodeTargetsParam(params.get('targets'));
      const pComp = params.get('compound')?.trim();
      const pGene = params.get('gene')?.trim();
      const pAction = params.get('action');
      if (pTargets) {
        setMode('multi_target');
        setMultiTargets(pTargets);
      } else if (pComp) {
        setMode('compound');
        setCompound(pComp);
      } else if (pGene) {
        setMode('gene');
        setGene(pGene);
      }
      if (pAction === 'activate' || pAction === 'inhibit') setAction(pAction);
    }
    return () => { active = false; };
  }, []);

  const syncSingleUrl = (
    nextMode: 'gene' | 'compound' | 'multi_target',
    nextGene: string,
    nextCompound: string,
    nextAction: 'inhibit' | 'activate',
    nextDepth: 1 | 2,
    nextTargets: MultiTargetSpec[] = multiTargets,
  ) => {
    const url = new URL(location.href);
    url.searchParams.delete('tab');
    url.searchParams.delete('a');
    url.searchParams.delete('b');
    url.searchParams.delete('gene');
    url.searchParams.delete('compound');
    url.searchParams.delete('targets');
    url.searchParams.delete('action');
    if (nextMode === 'multi_target') {
      const encoded = encodeTargetsParam(nextTargets);
      if (encoded) url.searchParams.set('targets', encoded);
    } else if (nextMode === 'compound') {
      url.searchParams.set('compound', nextCompound);
    } else {
      url.searchParams.set('gene', nextGene);
      url.searchParams.set('action', nextAction);
    }
    url.searchParams.set('depth', String(nextDepth));
    history.replaceState(null, '', url);
  };

  const syncComboUrl = (nextA: ComboArmSpec, nextB: ComboArmSpec, nextDepth: 1 | 2) => {
    const url = new URL(location.href);
    url.searchParams.delete('gene');
    url.searchParams.delete('compound');
    url.searchParams.delete('action');
    url.searchParams.delete('anchor');
    url.searchParams.set('tab', 'combo');
    url.searchParams.set('a', encodeArmParam(nextA));
    url.searchParams.set('b', encodeArmParam(nextB));
    url.searchParams.set('depth', String(nextDepth));
    history.replaceState(null, '', url);
  };

  const syncScreenUrl = (nextAnchor: string) => {
    const url = new URL(location.href);
    url.searchParams.delete('gene');
    url.searchParams.delete('compound');
    url.searchParams.delete('action');
    url.searchParams.delete('a');
    url.searchParams.delete('b');
    url.searchParams.set('tab', 'screen');
    if (nextAnchor.trim()) url.searchParams.set('anchor', nextAnchor.trim());
    else url.searchParams.delete('anchor');
    history.replaceState(null, '', url);
  };

  const causalGenes = useMemo(() => {
    if (!cross?.causal_interactions) return [];
    const out = new Set<string>();
    for (const e of cross.causal_interactions) out.add(e.from);
    return [...out].sort();
  }, [cross]);

  const compoundOptions = useMemo(() => {
    if (!cross?.chemical_modulators) return [];
    const seen = new Map<string, { name: string; drugage?: string }>();
    for (const c of cross.chemical_modulators) {
      const k = c.compound.toLowerCase();
      if (!seen.has(k)) seen.set(k, { name: c.compound, drugage: c.drugage?.name });
    }
    return [...seen.values()];
  }, [cross]);

  const drugGroups = useMemo<GroupedDrugOptions>(() => {
    const signorSet = new Set(compoundOptions.map(c => c.name.toLowerCase()));
    const approvedNonOnc: ClinicalDrugEntry[] = [];
    const clinicalNonOnc: ClinicalDrugEntry[] = [];
    const oncologyOnly: ClinicalDrugEntry[] = [];
    const otherClinical: ClinicalDrugEntry[] = [];
    for (const d of cross?.clinical_drugs ?? []) {
      if (signorSet.has(d.compound.toLowerCase())) continue;
      if (d.indication_scope === 'non_oncology_approved') approvedNonOnc.push(d);
      else if (d.indication_scope === 'non_oncology_clinical') clinicalNonOnc.push(d);
      else if (d.indication_scope === 'oncology_only') oncologyOnly.push(d);
      else otherClinical.push(d);
    }
    return { approvedNonOnc, clinicalNonOnc, signor: compoundOptions, oncologyOnly, otherClinical };
  }, [cross, compoundOptions]);

  const computed = useMemo(() => {
    if (!cross || tab !== 'single') return undefined;
    return computeCausalCascade(cross, {
      gene: mode === 'gene' ? gene : undefined,
      compound: mode === 'compound' ? compound : undefined,
      targets: mode === 'multi_target' ? multiTargets : undefined,
      action,
      depth,
      directOnly,
    });
  }, [cross, tab, mode, gene, compound, multiTargets, action, depth, directOnly]);

  const result = computed && !('error' in computed) ? computed : undefined;
  const errorMsg = computed && 'error' in computed ? computed.error : '';

  const computedCombo = useMemo(() => {
    if (!cross || tab !== 'combo') return undefined;
    return computeCombinationCascade(cross, armA, armB, depth, directOnly);
  }, [cross, tab, armA, armB, depth, directOnly]);

  const comboResult = computedCombo && !('error' in computedCombo) ? computedCombo : undefined;
  const comboError = computedCombo && 'error' in computedCombo ? computedCombo.error : '';

  const computedScreen = useMemo(() => {
    if (!cross || tab !== 'screen') return undefined;
    return computeCompoundScreen(cross, {
      anchorCompound: screenAnchor,
      excludeSharedTarget: excludeShared,
      drugageOnly: screenDrugAgeOnly,
      hallmark: screenHallmark,
      q: screenSearch,
      sort: screenSort,
      depth,
    });
  }, [cross, tab, screenAnchor, excludeShared, screenDrugAgeOnly, screenHallmark, screenSearch, screenSort, depth]);

  const screenResult = computedScreen && !('error' in computedScreen) ? computedScreen : undefined;
  const screenError = computedScreen && 'error' in computedScreen ? computedScreen.error : '';

  const filteredAffected = useMemo(() => {
    if (!result) return [];
    const term = search.trim().toLowerCase();
    return result.affected.filter(row => {
      if (hopFilter && String(row.hop) !== hopFilter) return false;
      if (stateFilter && row.predicted_state !== stateFilter) return false;
      if (!term) return true;
      return row.symbol.toLowerCase().includes(term)
        || (row.cellage_effect ?? '').toLowerCase().includes(term)
        || row.paths.some(p => p.some(s => s.from.toLowerCase().includes(term) || s.mechanisms.some(m => m.toLowerCase().includes(term))));
    });
  }, [result, hopFilter, stateFilter, search]);

  const filteredComboGenes = useMemo(() => {
    if (!comboResult) return [];
    const term = comboSearch.trim().toLowerCase();
    return comboResult.genes.filter(row => {
      if (comboFilter === 'loop' && !row.in_intercepted_loop) return false;
      if (comboFilter && comboFilter !== 'loop' && row.category !== comboFilter) return false;
      if (!term) return true;
      return row.symbol.toLowerCase().includes(term)
        || (row.cellage_effect ?? '').toLowerCase().includes(term)
        || (row.clinical_stage ?? '').toLowerCase().includes(term);
    });
  }, [comboResult, comboFilter, comboSearch]);

  const exportTsv = () => {
    if (!result) return;
    const header = ['gene', 'hop', 'predicted_state', 'cellage_effect', 'cellage_cancer', 'expression_signature', 'longevitymap_sig', 'primary_path', 'pmids'];
    const body = filteredAffected.map(row => [
      row.symbol,
      row.hop,
      row.predicted_state,
      row.cellage_effect ?? '',
      row.cellage_cancer ?? '',
      row.expression_signature ?? '',
      row.longevitymap_significant,
      row.paths[0]?.map(s => `${s.from} ${s.polarity} ${s.to}`).join(' -> ') ?? '',
      [...new Set(row.paths[0]?.flatMap(s => s.pmids) ?? [])].join('|'),
    ]);
    const tag = (result.mode === 'compound' ? result.compound?.compound : result.seeds[0]?.symbol) ?? 'cascade';
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', `halo-cascade-${tag.toLowerCase().replace(/[^a-z0-9]+/g, '-')}.tsv`);
  };

  const exportSingleGraphML = () => {
    if (!result || !cross) return;
    const nodes: GraphMLNode[] = [];
    const edges: GraphMLEdge[] = [];
    if (result.mode === 'compound' && result.compound) {
      const cid = `compound:${result.compound.compound_id || result.compound.compound.toLowerCase().replace(/[^a-z0-9]+/g, '_')}`;
      nodes.push({ id: cid, symbol: result.compound.compound, role: 'compound' });
      for (const s of result.seeds) {
        edges.push({
          source: cid,
          target: s.id,
          source_layer: result.compound.source === 'chembl_clinical' ? 'ChEMBL_clinical' : 'SIGNOR_chemical',
          polarity: s.polarity,
          mechanisms: s.mechanisms.join('|'),
          pmids: s.pmids.join('|'),
        });
      }
    }
    for (const s of result.seeds) {
      const prof = cross.gene_profiles[s.entrez];
      nodes.push({
        id: s.id,
        symbol: s.symbol,
        entrez: s.entrez,
        role: 'seed',
        predicted_state: s.initial_state,
        cellage_effect: prof?.cellage_effect ?? '',
        clinical_stage: prof?.clinical?.max_clinical_stage ?? '',
      });
    }
    for (const row of result.affected) {
      const prof = cross.gene_profiles[row.entrez];
      nodes.push({
        id: row.id,
        symbol: row.symbol,
        entrez: row.entrez,
        role: `hop_${row.hop}`,
        predicted_state: row.predicted_state,
        cellage_effect: row.cellage_effect ?? '',
        clinical_stage: prof?.clinical?.max_clinical_stage ?? '',
      });
    }
    for (const e of result.edges) {
      edges.push({
        source: e.from_id,
        target: e.to_id,
        source_layer: 'SIGNOR_causal',
        polarity: e.polarity,
        mechanisms: e.mechanisms.join('|'),
        residues: e.residues.join('|'),
        pmids: e.pmids.join('|'),
      });
    }
    const tag = (result.mode === 'compound' ? result.compound?.compound : result.seeds[0]?.symbol) ?? 'cascade';
    const xml = buildSubnetworkGraphML(`halo_cascade_${tag.toLowerCase().replace(/[^a-z0-9]+/g, '_')}`, nodes, edges, true);
    downloadText(xml, 'application/graphml+xml;charset=utf-8', `halo-cascade-${tag.toLowerCase().replace(/[^a-z0-9]+/g, '-')}.graphml`);
  };

  const exportComboTsv = () => {
    if (!comboResult) return;
    const header = ['gene', 'ncbi_gene_id', 'category', 'arm_a_hop', 'arm_a_state', 'arm_b_hop', 'arm_b_state', 'in_intercepted_loop', 'cellage_effect', 'clinical_stage'];
    const body = filteredComboGenes.map(g => [
      g.symbol,
      g.entrez,
      g.category,
      g.arm_a_hop ?? '',
      g.arm_a_state ?? '',
      g.arm_b_hop ?? '',
      g.arm_b_state ?? '',
      g.in_intercepted_loop ? 'YES' : 'NO',
      g.cellage_effect ?? '',
      g.clinical_stage ?? '',
    ]);
    const slug = `${comboResult.arm_a.label}-${comboResult.arm_b.label}`.toLowerCase().replace(/[^a-z0-9]+/g, '-');
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', `halo-combo-${slug}.tsv`);
  };

  const exportComboGraphML = () => {
    if (!comboResult) return;
    const nodes: GraphMLNode[] = comboResult.genes.map(g => ({
      id: g.id,
      symbol: g.symbol,
      entrez: g.entrez,
      role: g.category,
      arm_a_state: g.arm_a_state ?? '',
      arm_b_state: g.arm_b_state ?? '',
      cellage_effect: g.cellage_effect ?? '',
      clinical_stage: g.clinical_stage ?? '',
    }));
    const edges: GraphMLEdge[] = comboResult.edges.map(e => ({
      source: e.from_id,
      target: e.to_id,
      source_layer: 'SIGNOR_causal',
      polarity: e.polarity,
      mechanisms: e.mechanisms.join('|'),
      residues: e.residues.join('|'),
      pmids: e.pmids.join('|'),
      arm: e.arms.join('+'),
    }));
    const slug = `${comboResult.arm_a.label}-${comboResult.arm_b.label}`.toLowerCase().replace(/[^a-z0-9]+/g, '-');
    const xml = buildSubnetworkGraphML(`halo_combo_${slug.replaceAll('-', '_')}`, nodes, edges, true);
    downloadText(xml, 'application/graphml+xml;charset=utf-8', `halo-combo-${slug}.graphml`);
  };

  if (failed) return <p role="alert">Unable to load SIGNOR causal signaling data. <a href={sitePath('cascade/')}>Retry</a></p>;
  if (!cross) return <p role="status">Loading SIGNOR causal network…</p>;

  const topGenes = result ? [
    ...result.seeds.map(s => s.symbol),
    ...result.affected.slice(0, 45).map(a => a.symbol),
  ].slice(0, 50) : [];
  const topIds = result ? [
    ...result.seeds.map(s => s.id),
    ...result.affected.slice(0, 45).map(a => a.id),
  ].slice(0, 50) : [];

  const comboHighlightIds = comboResult
    ? comboResult.genes.filter(g => g.category === 'convergent' || g.category === 'opposing').slice(0, 50).map(g => g.id)
    : [];

  return <div className="cascade-shell">
    <datalist id="cascade-genes">{causalGenes.map(g => <option key={g} value={g} />)}</datalist>
    <datalist id="cascade-compounds">
      {compoundOptions.map(c => (
        <option key={c.name} value={c.name}>{c.drugage ? `${c.name} (DrugAge: ${c.drugage})` : c.name}</option>
      ))}
    </datalist>

    <div className="cascade-tabs" role="tablist" aria-label="Signaling analysis mode">
      <button
        type="button"
        role="tab"
        aria-selected={tab === 'single'}
        onClick={() => { setTab('single'); syncSingleUrl(mode, gene, compound, action, depth); }}
      >
        Single gene or drug
      </button>
      <button
        type="button"
        role="tab"
        aria-selected={tab === 'combo'}
        onClick={() => { setTab('combo'); syncComboUrl(armA, armB, depth); }}
      >
        Drug combination
      </button>
      <button
        type="button"
        role="tab"
        aria-selected={tab === 'screen'}
        onClick={() => { setTab('screen'); syncScreenUrl(screenAnchor); }}
      >
        Compound screen ({compoundOptions.length})
      </button>
    </div>

    {tab === 'single' ? <>
      <div className="cascade-presets">
        <span>Presets:</span>
        {presets.map(p => (
          <button key={p.label} type="button" onClick={() => {
            setMode(p.mode);
            if (p.mode === 'compound') {
              setCompound(p.value);
              syncSingleUrl('compound', gene, p.value, action, depth);
            } else {
              setGene(p.value);
              const act = p.action ?? 'inhibit';
              setAction(act);
              syncSingleUrl('gene', p.value, compound, act, depth);
            }
            setHopFilter('');
            setStateFilter('');
          }}>{p.label}</button>
        ))}
      </div>

      <div className="cascade-controls" role="region" aria-label="Signaling parameters">
        <div className="mode-toggle" role="group" aria-label="Input source">
          <button type="button" aria-pressed={mode === 'gene'} onClick={() => { setMode('gene'); syncSingleUrl('gene', gene, compound, action, depth); }}>Gene</button>
          <button type="button" aria-pressed={mode === 'compound'} onClick={() => { setMode('compound'); syncSingleUrl('compound', gene, compound, action, depth); }}>Curated compound</button>
          <button type="button" aria-pressed={mode === 'multi_target'} onClick={() => { setMode('multi_target'); syncSingleUrl('multi_target', gene, compound, action, depth, multiTargets); }}>Multi-target stack</button>
        </div>

        {mode === 'gene' ? <>
          <label>Target gene
            <input type="search" value={gene} list="cascade-genes" onChange={e => { setGene(e.target.value); syncSingleUrl('gene', e.target.value, compound, action, depth); }} />
          </label>
          <label>Direction
            <select value={action} onChange={e => { const a = e.target.value as 'inhibit' | 'activate'; setAction(a); syncSingleUrl('gene', gene, compound, a, depth); }}>
              <option value="inhibit">Inhibit / knock down (−)</option>
              <option value="activate">Activate / overexpress (+)</option>
            </select>
          </label>
        </> : mode === 'compound' ? (
          <label>Drug or curated compound
            <DrugSelect
              value={compound}
              groups={drugGroups}
              onChange={next => { setCompound(next); syncSingleUrl('compound', gene, next, action, depth); }}
            />
          </label>
        ) : (
          <div className="multi-target-builder" aria-label="Custom multi-target polypharmacology builder">
            <div className="multi-preset-row">
              <span>Polypharmacology presets:</span>
              {multiPresets.map(mp => (
                <button
                  key={mp.label}
                  type="button"
                  onClick={() => {
                    setMultiTargets(mp.targets);
                    syncSingleUrl('multi_target', gene, compound, action, depth, mp.targets);
                    setHopFilter('');
                    setStateFilter('');
                  }}
                >
                  {mp.label}
                </button>
              ))}
            </div>
            <div className="multi-target-rows">
              {multiTargets.map((row, idx) => (
                <div key={`mt-${idx}`} className="multi-target-row">
                  <select
                    aria-label={`Target ${idx + 1} direction`}
                    value={row.action}
                    onChange={e => {
                      const next = multiTargets.map((t, i) => i === idx ? { ...t, action: e.target.value as 'inhibit' | 'activate' } : t);
                      setMultiTargets(next);
                      syncSingleUrl('multi_target', gene, compound, action, depth, next);
                    }}
                  >
                    <option value="inhibit">Inhibit (−)</option>
                    <option value="activate">Activate (+)</option>
                  </select>
                  <input
                    type="search"
                    aria-label={`Target ${idx + 1} gene`}
                    list="cascade-genes"
                    placeholder="Gene symbol (e.g. BCL2)"
                    value={row.gene}
                    onChange={e => {
                      const next = multiTargets.map((t, i) => i === idx ? { ...t, gene: e.target.value } : t);
                      setMultiTargets(next);
                      syncSingleUrl('multi_target', gene, compound, action, depth, next);
                    }}
                  />
                  {multiTargets.length > 1 && (
                    <button
                      type="button"
                      aria-label={`Remove target ${idx + 1}`}
                      onClick={() => {
                        const next = multiTargets.filter((_, i) => i !== idx);
                        setMultiTargets(next);
                        syncSingleUrl('multi_target', gene, compound, action, depth, next);
                      }}
                    >
                      ×
                    </button>
                  )}
                </div>
              ))}
              {multiTargets.length < 6 && (
                <button
                  type="button"
                  className="multi-add-btn"
                  onClick={() => {
                    const next = [...multiTargets, { gene: '', action: 'inhibit' as const }];
                    setMultiTargets(next);
                  }}
                >
                  + Add target
                </button>
              )}
            </div>
          </div>
        )}

        <label>Path depth
          <select value={depth} onChange={e => { const d = Number(e.target.value) as 1 | 2; setDepth(d); syncSingleUrl(mode, gene, compound, action, d); }}>
            <option value={1}>1 hop (direct targets)</option>
            <option value={2}>2 hops (downstream)</option>
          </select>
        </label>

        <label className="direct-check">
          <input type="checkbox" checked={directOnly} onChange={e => setDirectOnly(e.target.checked)} /> Direct SIGNOR edges only
        </label>
      </div>

      {errorMsg && <p role="alert">{errorMsg}</p>}

      {result && <>
        <div className="cascade-summary">
          <div>
            <h2 className="cascade-title">
              {result.mode === 'compound'
                ? (result.compound?.compound_id
                  ? `${result.compound.compound} (${result.compound.db}: ${result.compound.compound_id})`
                  : `${result.compound?.compound} (${result.compound?.db})`)
                : result.mode === 'multi_target'
                  ? `Custom multi-target stack (${result.seeds.map(s => `${s.initial_sign < 0 ? 'inhibit' : s.initial_sign > 0 ? 'activate' : 'mixed'} ${s.symbol}`).join(' + ')})`
                  : `${result.action === 'inhibit' ? 'Inhibit' : 'Activate'} ${result.seeds[0].symbol}`}
            </h2>
            {result.compound?.source === 'chembl_clinical' && (
              <p className="chembl-drug-note">
                Open Targets / ChEMBL clinical drug ({formatClinicalStage(result.compound.max_stage ?? '')},{' '}
                {result.compound.non_oncology ? 'non-oncology precedence' : 'oncology-only or unspecified scope'}).
                {' '}Direct targets: {result.seeds.map(s => `${s.symbol} (${s.polarity})`).join(', ')}.
              </p>
            )}
            {result.compound?.drugage && (
              <p className="drugage-note">
                HAGR DrugAge ({result.compound.drugage.name}): {result.compound.drugage.significant_increases} of {result.compound.drugage.assays} model-organism assays increased lifespan
                {result.compound.drugage.max_avg_change_percent !== null ? ` (max +${result.compound.drugage.max_avg_change_percent}%)` : ''} in {result.compound.drugage.species.join(', ')}.
                {result.compound.drugage.itp_verdict && (
                  <>
                    {' '}NIA ITP multi-site UM-HET3 mice:{' '}
                    <strong>{result.compound.drugage.itp_verdict.replaceAll('_', ' ')}</strong>
                    {` (${result.compound.drugage.itp_sig_increases ?? 0}/${result.compound.drugage.itp_cohorts ?? 0} significant cohorts`
                      + (result.compound.drugage.itp_female_best_pct != null ? `, F best ${result.compound.drugage.itp_female_best_pct >= 0 ? '+' : ''}${result.compound.drugage.itp_female_best_pct}%` : '')
                      + (result.compound.drugage.itp_male_best_pct != null ? `, M best ${result.compound.drugage.itp_male_best_pct >= 0 ? '+' : ''}${result.compound.drugage.itp_male_best_pct}%` : '')
                      + ')'}.
                  </>
                )}
              </p>
            )}
            <p className="cascade-stats" role="status">
              Reaches <strong>{countLabel(result.summary.total_reached, 'downstream aging gene')}</strong> ({result.summary.hop1_count} at hop 1, {result.summary.hop2_count} at hop 2):{' '}
              <strong className="st-up">{result.summary.increased} predicted increased</strong>,{' '}
              <strong className="st-down">{result.summary.decreased} predicted decreased</strong>,{' '}
              <strong className="st-conflict">{result.summary.conflicting} conflicting</strong>.{' '}
              Detected <strong>{countLabel(result.summary.feedback_loops, 'signed feedback loop')}</strong>.
              {result.summary.plasma_pd_readouts && result.summary.plasma_pd_readouts.age_associated > 0 && (
                <>
                  {' '}Reaches <strong>{result.summary.plasma_pd_readouts.age_associated}</strong> age-associated human plasma biomarkers
                  ({result.summary.plasma_pd_readouts.counter_aging} counter-aging, {result.summary.plasma_pd_readouts.pro_aging} pro-aging
                  {result.summary.plasma_pd_readouts.top_readouts.length > 0
                    ? `: ${result.summary.plasma_pd_readouts.top_readouts.slice(0, 5).map(r => r.symbol).join(', ')}`
                    : ''}).
                </>
              )}
            </p>
            {(() => {
              const inhibitedPs = result.seeds
                .filter(s => s.initial_sign < 0)
                .map(s => ({ seed: s, ps: cross.gene_profiles[s.entrez]?.perturbseq ?? null }))
                .filter((item): item is { seed: typeof result.seeds[number]; ps: NonNullable<typeof item.ps> } => Boolean(item.ps));
              if (!inhibitedPs.length) return null;
              return (
                <div className="chembl-drug-note" role="note">
                  <strong>Empirical human CRISPRi knockdown (Replogle 2022):</strong>{' '}
                  {inhibitedPs.map(({ seed, ps }, idx) => (
                    <span key={seed.entrez}>
                      {idx > 0 && ' | '}
                      {seed.symbol} ({ps.primary_cell_line}{ps.has_rpe1_non_cancer ? ', non-cancer' : ''}): {ps.de_gene_count} DE genes, {ps.aging_genes_shifted} aging genes shifted, SenMayo SASP {ps.senmayo_down} down / {ps.senmayo_up} up
                      {ps.signor_tested > 0 ? `, SIGNOR 1-hop ${ps.signor_concordant}/${ps.signor_tested} concordant` : ''}
                    </span>
                  ))}
                </div>
              );
            })()}
            {result.summary.lincs_empirical && (() => {
              const le = result.summary.lincs_empirical;
              const tested = le.concordant_genes.length + le.discordant_genes.length;
              return (
                <div className="chembl-drug-note lincs-note" role="note">
                  <strong>Empirical human cell-line mRNA (NIH LINCS L1000: {le.lincs_name}):</strong>{' '}
                  <span>{le.up_count} up / {le.down_count} down HALO genes</span>
                  {'; '}
                  <span>SenMayo SASP {le.senmayo_down} down / {le.senmayo_up} up (net {le.senmayo_net >= 0 ? `+${le.senmayo_net}` : le.senmayo_net})</span>
                  {tested > 0 && (
                    <span>
                      ; SIGNOR concordance {le.concordant_genes.length}/{tested}
                      {le.concordant_genes.length > 0 ? ` (confirmed: ${le.concordant_genes.slice(0, 6).join(', ')})` : ''}
                      {le.discordant_genes.length > 0 ? `; opposite in L1000: ${le.discordant_genes.slice(0, 5).join(', ')}` : ''}
                    </span>
                  )}
                  {(le.reverses_organs.length > 0 || le.aggravates_organs.length > 0) && (
                    <div className="organ-impact-pills">
                      <span className="organ-impact-lbl">GTEx v8 organ trade-offs (L1000):</span>
                      {le.reverses_organs.map(o => (
                        <span key={`rev-${o}`} className="org-chip org-chip-pos">
                          Reverses {o} ({le.organ_scores[o] > 0 ? `+${le.organ_scores[o]}` : le.organ_scores[o]})
                        </span>
                      ))}
                      {le.aggravates_organs.map(o => (
                        <span key={`agg-${o}`} className="org-chip org-chip-neg">
                          Aggravates {o} ({le.organ_scores[o]})
                        </span>
                      ))}
                      {le.aggravates_organs.length > 0 && result.compound && (
                        <a
                          className="organ-balance-link"
                          href={sitePath(`organs/?view=balance&anchor=${encodeURIComponent(result.compound.compound)}`)}
                        >
                          Find organ-balancing partners
                        </a>
                      )}
                    </div>
                  )}
                  {le.exercise_concordance && (le.exercise_concordance.tr_concordant + le.exercise_concordance.tr_discordant > 0 || le.exercise_concordance.in_reverses + le.exercise_concordance.in_mimics > 0) && (() => {
                    const ex = le.exercise_concordance;
                    return (
                      <div className="organ-impact-pills">
                        <span className="organ-impact-lbl">MetaMEx human muscle check (66 trials):</span>
                        {ex.flag === 'disuse_mimetic' && (
                          <span className="org-chip org-chip-neg">
                            Mimics human inactivity (IN {ex.in_net}: {ex.in_reverses} rev / {ex.in_mimics} mimic)
                          </span>
                        )}
                        {ex.flag === 'exercise_mimetic' && (
                          <span className="org-chip org-chip-pos">
                            Exercise mimetic (TR {ex.tr_net >= 0 ? `+${ex.tr_net}` : ex.tr_net}, IN {ex.in_net >= 0 ? `+${ex.in_net}` : ex.in_net})
                          </span>
                        )}
                        {ex.flag === 'opposes_training' && (
                          <span className="org-chip org-chip-neg">
                            Opposes resistance training (TR {ex.tr_net})
                          </span>
                        )}
                        {ex.flag === 'neutral' && (
                          <span className="org-chip org-chip-neu">
                            TR {ex.tr_net >= 0 ? `+${ex.tr_net}` : ex.tr_net} ({ex.tr_concordant}/{ex.tr_discordant}), IN {ex.in_net >= 0 ? `+${ex.in_net}` : ex.in_net} ({ex.in_reverses} rev / {ex.in_mimics} mimic)
                          </span>
                        )}
                      </div>
                    );
                  })()}
                </div>
              );
            })()}
            {result.summary.pharmacovigilance && (() => {
              const pv = result.summary.pharmacovigilance;
              return (
                <div className="chembl-drug-note pv-note" role="note">
                  <strong>Human clinical pharmacovigilance (Open Targets 26.09 / {pv.chembl_id}):</strong>{' '}
                  {pv.withdrawn && <span className="org-chip org-chip-neg">Market withdrawn</span>}
                  {pv.black_box_warning && (
                    <>
                      {' '}<span className="org-chip org-chip-neg">FDA Black-Box Warning</span>
                      {pv.toxicity_classes.length > 0 ? ` (${pv.toxicity_classes.slice(0, 4).join(', ')})` : ''}
                    </>
                  )}
                  {!pv.withdrawn && !pv.black_box_warning && <span>No ChEMBL withdrawal or black-box warning</span>}
                  {pv.faers_total_signals > 0 && (
                    <span>
                      ; FDA FAERS ({pv.faers_total_signals} signals): {pv.top_faers_events.slice(0, 5).map(e => e.name).join(', ')}
                    </span>
                  )}
                  {pv.pgx_variant_count > 0 && (
                    <span>
                      ; ClinPGx ({pv.pgx_variant_count} variants{pv.pgx_genes.length > 0 ? `: ${pv.pgx_genes.slice(0, 4).join(', ')}` : ''})
                    </span>
                  )}
                  .
                </div>
              );
            })()}
            {result.summary.bbb_permeability && (() => {
              const bbb = result.summary.bbb_permeability;
              const isPlus = bbb.bbb_class === 'BBB+';
              return (
                <div className="chembl-drug-note" role="note">
                  <strong>Blood-brain barrier permeability (B3DB, CC0):</strong>{' '}
                  <span className={`org-chip ${isPlus ? 'org-chip-pos' : 'org-chip-neu'}`}>
                    {bbb.bbb_class} ({isPlus ? 'CNS-penetrant' : 'peripherally restricted'})
                  </span>
                  {bbb.logbb != null && <span> (experimental logBB {bbb.logbb.toFixed(2)})</span>}
                  {bbb.group && <span> [B3DB tier {bbb.group}]</span>}
                  .
                </div>
              );
            })()}
            {result.summary.organ_aging_profile && result.summary.organ_aging_profile.length > 0 && (
              <div className="organ-impact-pills" aria-label="10-organ GTEx v8 aging impact">
                <span className="organ-impact-lbl">SIGNOR 10-organ GTEx v8 aging balance:</span>
                {result.summary.organ_aging_profile.map(o => (
                  <span
                    key={o.organ}
                    className={`org-chip ${o.net > 0 ? 'org-chip-pos' : o.net < 0 ? 'org-chip-neg' : 'org-chip-neu'}`}
                    title={`Reversed: ${o.reversed_genes.join(', ') || 'none'} | Aggravated: ${o.aggravated_genes.join(', ') || 'none'}`}
                  >
                    {o.organ} {o.net > 0 ? `+${o.net}` : o.net} ({o.reversed} rev / {o.aggravated} agg)
                  </span>
                ))}
              </div>
            )}
            <p className="cascade-caveat">
              {result.summary.total_reached === 0
                ? 'Direct target(s) have no outgoing SIGNOR 4.0 causal edges in this snapshot. '
                : ''}
              {result.disclaimer}
            </p>
          </div>
          <div className="cascade-actions">
            {result.mode === 'compound' && result.compound && result.compound.source !== 'chembl_clinical' && (
              <button type="button" onClick={() => {
                setTab('screen');
                setScreenAnchor(result.compound!.compound);
                setScreenSort('loops');
                syncScreenUrl(result.compound!.compound);
              }}>Find orthogonal partners</button>
            )}
            {topGenes.length > 0 && <>
              <a href={sitePath('enrich/?genes=' + encodeURIComponent(topGenes.join(',')))}>Enrich reached genes</a>
              <a href={atlasSelectionPath(topIds, true)}>Highlight on Atlas</a>
            </>}
            <button type="button" onClick={exportSingleGraphML}>Download subnetwork (GraphML)</button>
            <button type="button" onClick={exportTsv}>Download table (TSV)</button>
            <button type="button" onClick={() => downloadText(JSON.stringify(result, null, 2) + '\n', 'application/json', 'halo-causal-cascade.json')}>Download JSON</button>
          </div>
        </div>

        <div id="cascade-diagram-wrap">
          <CascadeDiagram
            result={result}
            onFocusGene={sym => {
              setTab('single');
              setMode('gene');
              setGene(sym);
              setAction('inhibit');
              syncSingleUrl('gene', sym, compound, 'inhibit', depth);
            }}
          />
        </div>

        <div className="cascade-grid">
          <section aria-labelledby="sen-balance-title">
            <h3 id="sen-balance-title">CellAge senescence polarity impact</h3>
            <div className="table-scroll">
              <table className="data-table" aria-labelledby="sen-balance-title">
                <thead><tr><th scope="col">CellAge gene class</th><th scope="col">Predicted increased</th><th scope="col">Predicted decreased</th></tr></thead>
                <tbody>
                  <tr><th scope="row">Induces senescence</th><td>{result.summary.senescence_balance.induces_increased}</td><td>{result.summary.senescence_balance.induces_decreased}</td></tr>
                  <tr><th scope="row">Inhibits senescence</th><td>{result.summary.senescence_balance.inhibits_increased}</td><td>{result.summary.senescence_balance.inhibits_decreased}</td></tr>
                </tbody>
              </table>
            </div>
            {result.reached_processes.length > 0 && <>
              <h4>Reached Reactome aging processes ({result.reached_processes.length})</h4>
              <ul className="compact-list">{result.reached_processes.slice(0, 8).map(p => (
                <li key={p.id}><strong>{p.name}</strong> ({countLabel(p.count, 'gene')})</li>
              ))}</ul>
            </>}
          </section>

          <section aria-labelledby="loops-title">
            <h3 id="loops-title">Detected signed feedback loops ({result.feedback_loops.length})</h3>
            {result.feedback_loops.length > 0 ? <ul className="compact-list">
              {result.feedback_loops.slice(0, 10).map((loop, i) => <li key={`${loop.nodes.join('-')}-${i}`}>
                <span className={`loop-tag loop-${loop.loop_type}`}>{loop.loop_type} feedback</span>{' '}
                {loop.steps.map((s, si) => <span key={`${s.from}-${s.to}`}>
                  {si === 0 && <strong>{s.from}</strong>}
                  {' '}<em>--[{s.polarity}]--&gt;</em>{' '}
                  <strong>{s.to}</strong>
                </span>)}
                <small>{loop.steps.flatMap(s => s.pmids).slice(0, 3).map((pmid, pi) => <span key={pmid}>
                  {pi > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
                </span>)}</small>
              </li>)}
            </ul> : <p>No 2-node or 3-node signed feedback loops return to the perturbed seed gene(s) in SIGNOR 4.0.</p>}
          </section>
        </div>

        <section className="cascade-table-section" aria-labelledby="affected-heading">
          <h3 id="affected-heading">Downstream aging genes ({filteredAffected.length} of {result.affected.length})</h3>
          <div className="table-filters">
            <label>Filter gene or mechanism <input type="search" value={search} onChange={e => setSearch(e.target.value)} /></label>
            <label>Hop <select value={hopFilter} onChange={e => setHopFilter(e.target.value as '' | '1' | '2')}>
              <option value="">All hops</option>
              <option value="1">Hop 1 ({result.summary.hop1_count})</option>
              <option value="2">Hop 2 ({result.summary.hop2_count})</option>
            </select></label>
            <label>Predicted state <select value={stateFilter} onChange={e => setStateFilter(e.target.value as '' | PredictedState)}>
              <option value="">All states</option>
              <option value="increased">Predicted increased ({result.summary.increased})</option>
              <option value="decreased">Predicted decreased ({result.summary.decreased})</option>
              <option value="conflicting">Conflicting ({result.summary.conflicting})</option>
            </select></label>
          </div>
          <div className="table-scroll">
            <table className="data-table" aria-labelledby="affected-heading">
              <thead><tr>
                <th scope="col">Gene</th>
                <th scope="col">Hop</th>
                <th scope="col">Predicted state</th>
                <th scope="col">CellAge &amp; genetics</th>
                <th scope="col">Curated SIGNOR path</th>
              </tr></thead>
              <tbody>{filteredAffected.slice(0, 60).map(row => <tr key={row.id}>
                <th scope="row">
                  <a href={sitePath(`?view=atlas&node=${encodeURIComponent(row.id)}`)}>{row.symbol}</a>
                  <small><a href={entityPath(row.id)}>Records</a></small>
                </th>
                <td>Hop {row.hop}</td>
                <td><span className={`state-pill state-${row.predicted_state}`}>{row.predicted_state}</span></td>
                <td>
                  {row.cellage_effect ? `${row.cellage_effect} (${row.cellage_cancer === 'No' ? 'non-cancer' : row.cellage_cancer === 'Yes' ? 'cancer' : 'mixed'})` : 'No CellAge'}
                  {row.longevitymap_significant > 0 && <small>LongevityMap: {row.longevitymap_significant} sig human</small>}
                </td>
                <td>{row.paths.slice(0, 2).map((path, pi) => <div className="path-line" key={pi}>
                  {path.map((s, si) => <span key={`${s.from}-${s.to}`}>
                    {si === 0 && <a href={genePairPath(s.from, s.to)}>{s.from}</a>}
                    {' '}<span className={`pol-inline pol-${s.polarity}`}>--[{s.polarity}{s.mechanisms[0] ? ', ' + s.mechanisms[0] : ''}{s.residues[0] ? ' ' + s.residues[0] : ''}]--&gt;</span>{' '}
                    <strong>{s.to}</strong>
                  </span>)}
                  <small>{[...new Set(path.flatMap(s => s.pmids))].slice(0, 3).map((pmid, k) => <span key={pmid}>
                    {k > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
                  </span>)}</small>
                </div>)}</td>
              </tr>)}</tbody>
            </table>
          </div>
        </section>
      </>}
    </> : tab === 'combo' ? <>
      <div className="cascade-presets">
        <span>Combination presets:</span>
        {comboPresets.map(p => (
          <button key={p.label} type="button" onClick={() => {
            setArmA(p.a);
            setArmB(p.b);
            setComboFilter('');
            syncComboUrl(p.a, p.b, depth);
          }}>{p.label}</button>
        ))}
      </div>

      <div className="combo-controls" role="region" aria-label="Drug combination parameters">
        <ArmEditor
          title="Arm A"
          arm={armA}
          drugGroups={drugGroups}
          onChange={next => { setArmA(next); syncComboUrl(next, armB, depth); }}
        />
        <ArmEditor
          title="Arm B"
          arm={armB}
          drugGroups={drugGroups}
          onChange={next => { setArmB(next); syncComboUrl(armA, next, depth); }}
        />
        <div className="combo-shared-opts">
          <label>Path depth
            <select value={depth} onChange={e => { const d = Number(e.target.value) as 1 | 2; setDepth(d); syncComboUrl(armA, armB, d); }}>
              <option value={1}>1 hop</option>
              <option value={2}>2 hops</option>
            </select>
          </label>
          <label className="direct-check">
            <input type="checkbox" checked={directOnly} onChange={e => setDirectOnly(e.target.checked)} /> Direct SIGNOR edges only
          </label>
        </div>
      </div>

      {comboError && <p role="alert">{comboError}</p>}

      {comboResult && <>
        <div className="cascade-summary">
          <div>
            <h2 className="cascade-title">{comboResult.arm_a.label} + {comboResult.arm_b.label}</h2>
            <p className="cascade-stats" role="status">
              Combined reach: <strong>{countLabel(comboResult.summary.union_genes, 'aging gene')}</strong> across{' '}
              <strong>{comboResult.hallmark_expansion.total_union} of 14 Reactome processes</strong> ({comboResult.summary.only_a} unique to Arm A, {comboResult.summary.only_b} unique to Arm B).{' '}
              Shared overlap: <strong className="st-up">{comboResult.summary.convergent} convergent</strong>,{' '}
              <strong className="st-down">{comboResult.summary.opposing} opposing/buffering</strong>,{' '}
              <strong className="st-conflict">{comboResult.summary.mixed_shared} conflicting</strong>.{' '}
              Feedback-loop interception: <strong>{comboResult.summary.loops_a_intercepted_by_b}</strong> Arm A loops modulated by Arm B ({comboResult.summary.loops_b_intercepted_by_a} reverse).
            </p>
            <p className="cascade-caveat">{comboResult.disclaimer}</p>
          </div>
          <div className="cascade-actions">
            {comboHighlightIds.length > 0 && (
              <a href={atlasSelectionPath(comboHighlightIds, true)}>Highlight overlap on Atlas</a>
            )}
            <button type="button" onClick={() => {
              const slug = `${comboResult.arm_a.label}-${comboResult.arm_b.label}`.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
              downloadText(buildComboDossierMarkdown(comboResult), 'text/markdown;charset=utf-8', `halo-combo-dossier-${slug}.md`);
            }}>Download dossier (MD)</button>
            <button type="button" onClick={exportComboGraphML}>Download subnetwork (GraphML)</button>
            <button type="button" onClick={exportComboTsv}>Download table (TSV)</button>
            <button type="button" onClick={() => downloadText(JSON.stringify(comboResult, null, 2) + '\n', 'application/json', 'halo-combo-cascade.json')}>Download JSON</button>
          </div>
        </div>

        <ComboSafetyAuditCard
          audit={comboResult.safety_audit}
          armALabel={comboResult.arm_a.label}
          armBLabel={comboResult.arm_b.label}
        />

        <ComboDiagram
          result={comboResult}
          onFocusGene={sym => {
            setTab('single');
            setMode('gene');
            setGene(sym);
            setAction('inhibit');
            syncSingleUrl('gene', sym, compound, 'inhibit', depth);
          }}
        />

        <div className="cascade-grid">
          <section aria-labelledby="combo-intercept-title">
            <h3 id="combo-intercept-title">
              Feedback-loop interception ({comboResult.loop_interceptions.a_intercepted_by_b.length + comboResult.loop_interceptions.b_intercepted_by_a.length})
            </h3>
            <p className="combo-note">Signed feedback loops triggered by one arm whose non-seed nodes are modulated by the partner arm. Opposing hits indicate where the partner counters a loop node in the opposite direction.</p>
            {(comboResult.loop_interceptions.a_intercepted_by_b.length > 0 || comboResult.loop_interceptions.b_intercepted_by_a.length > 0) ? (
              <ul className="compact-list">
                {[...comboResult.loop_interceptions.a_intercepted_by_b.slice(0, 6), ...comboResult.loop_interceptions.b_intercepted_by_a.slice(0, 4)].map((hit, i) => (
                  <li key={`${hit.source_arm}-${hit.nodes.join('-')}-${i}`}>
                    <span className={`loop-tag loop-${hit.loop_type}`}>{hit.loop_type}</span>{' '}
                    <strong>{hit.source_arm} loop:</strong> {hit.nodes.join(' -> ')}
                    <small>
                      Intercepted by <strong>{hit.partner_arm}</strong> at:{' '}
                      {hit.intercepted_nodes.map((n, ni) => (
                        <span key={n.symbol}>
                          {ni > 0 && '; '}
                          <strong>{n.symbol}</strong> ({hit.source_arm}: {n.source_state ?? 'n/a'} vs {hit.partner_arm}: {n.partner_state}{n.opposes ? ', OPPOSING' : ''})
                        </span>
                      ))}
                      {hit.pmids.length > 0 && <> ({hit.pmids.slice(0, 2).map((pmid, pi) => (
                        <span key={pmid}>{pi > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a></span>
                      ))})</>}
                    </small>
                  </li>
                ))}
              </ul>
            ) : <p>Neither arm reaches a non-seed node inside the other arm's 2-to-3-node feedback loops.</p>}
          </section>

          <section aria-labelledby="combo-hallmark-title">
            <h3 id="combo-hallmark-title">Convergent senescence shift &amp; hallmark breadth</h3>
            <div className="table-scroll">
              <table className="data-table" aria-labelledby="combo-hallmark-title">
                <thead><tr><th scope="col">Convergent CellAge class</th><th scope="col">Both increase</th><th scope="col">Both decrease</th></tr></thead>
                <tbody>
                  <tr><th scope="row">Induces senescence</th><td>{comboResult.summary.convergent_senescence_balance.induces_increased}</td><td>{comboResult.summary.convergent_senescence_balance.induces_decreased}</td></tr>
                  <tr><th scope="row">Inhibits senescence</th><td>{comboResult.summary.convergent_senescence_balance.inhibits_increased}</td><td>{comboResult.summary.convergent_senescence_balance.inhibits_decreased}</td></tr>
                </tbody>
              </table>
            </div>
            <h4>Reactome process coverage ({comboResult.hallmark_expansion.total_union} of 14)</h4>
            <ul className="compact-list">
              <li><strong>Shared ({comboResult.hallmark_expansion.shared.length}):</strong> {comboResult.hallmark_expansion.shared.map(p => p.name).join(', ') || 'None'}</li>
              {comboResult.hallmark_expansion.only_a.length > 0 && (
                <li><strong>Added by {comboResult.arm_a.label} ({comboResult.hallmark_expansion.only_a.length}):</strong> {comboResult.hallmark_expansion.only_a.map(p => p.name).join(', ')}</li>
              )}
              {comboResult.hallmark_expansion.only_b.length > 0 && (
                <li><strong>Added by {comboResult.arm_b.label} ({comboResult.hallmark_expansion.only_b.length}):</strong> {comboResult.hallmark_expansion.only_b.map(p => p.name).join(', ')}</li>
              )}
            </ul>
          </section>
        </div>

        <section className="cascade-table-section" aria-labelledby="combo-genes-heading">
          <h3 id="combo-genes-heading">Gene-by-gene combination comparison ({filteredComboGenes.length} of {comboResult.genes.length})</h3>
          <div className="table-filters">
            <label>Filter gene, CellAge or clinical stage <input type="search" value={comboSearch} onChange={e => setComboSearch(e.target.value)} /></label>
            <label>Interaction class
              <select value={comboFilter} onChange={e => setComboFilter(e.target.value as '' | ComboCategory | 'loop')}>
                <option value="">All genes ({comboResult.genes.length})</option>
                <option value="convergent">Convergent ({comboResult.summary.convergent})</option>
                <option value="opposing">Opposing / buffering ({comboResult.summary.opposing})</option>
                <option value="loop">Inside intercepted feedback loops</option>
                <option value="mixed_shared">Shared conflicting ({comboResult.summary.mixed_shared})</option>
                <option value="only_a">Arm A only ({comboResult.summary.only_a})</option>
                <option value="only_b">Arm B only ({comboResult.summary.only_b})</option>
              </select>
            </label>
          </div>
          <div className="table-scroll">
            <table className="data-table" aria-labelledby="combo-genes-heading">
              <thead><tr>
                <th scope="col">Gene</th>
                <th scope="col">Combination class</th>
                <th scope="col">{comboResult.arm_a.label}</th>
                <th scope="col">{comboResult.arm_b.label}</th>
                <th scope="col">CellAge &amp; clinical</th>
              </tr></thead>
              <tbody>{filteredComboGenes.slice(0, 60).map(row => <tr key={row.id}>
                <th scope="row">
                  <a href={sitePath(`?view=atlas&node=${encodeURIComponent(row.id)}`)}>{row.symbol}</a>
                  <small><a href={entityPath(row.id)}>Records</a></small>
                </th>
                <td>
                  <span className={`combo-pill combo-${row.category}`}>{comboCatLabels[row.category]}</span>
                  {row.in_intercepted_loop && <small className="loop-hit-note">Feedback-loop node</small>}
                </td>
                <td>{row.arm_a_state ? <>
                  <span className={`state-pill state-${row.arm_a_state}`}>{row.arm_a_state}</span>
                  <small>{row.arm_a_hop === 0 ? 'Direct target' : `Hop ${row.arm_a_hop}`}</small>
                </> : 'Not reached'}</td>
                <td>{row.arm_b_state ? <>
                  <span className={`state-pill state-${row.arm_b_state}`}>{row.arm_b_state}</span>
                  <small>{row.arm_b_hop === 0 ? 'Direct target' : `Hop ${row.arm_b_hop}`}</small>
                </> : 'Not reached'}</td>
                <td>
                  {row.cellage_effect ? `${row.cellage_effect} (${row.cellage_cancer === 'No' ? 'non-cancer' : row.cellage_cancer === 'Yes' ? 'cancer' : 'mixed'})` : 'No CellAge'}
                  {row.clinical_stage && <small>Open Targets: {row.clinical_stage === 'APPROVAL' ? 'Approved drug' : row.clinical_stage.replaceAll('_', ' ')}</small>}
                </td>
              </tr>)}</tbody>
            </table>
          </div>
        </section>
      </>}
    </> : null}

    {tab === 'screen' && <>
      <div className="cascade-presets">
        <span>Partner recommender presets:</span>
        <button type="button" onClick={() => { setScreenAnchor(''); setScreenSort('hallmarks'); setScreenLimit(40); syncScreenUrl(''); }}>
          All {compoundOptions.length} compounds
        </button>
        {['sirolimus', 'everolimus', 'trametinib', 'metformin'].map(anc => (
          <button key={anc} type="button" onClick={() => { setScreenAnchor(anc); setScreenSort('loops'); setScreenLimit(40); syncScreenUrl(anc); }}>
            Best orthogonal partners for {anc}
          </button>
        ))}
      </div>

      <div className="cascade-controls" role="region" aria-label="Compound screening parameters">
        <label>Partner search anchor (optional)
          <input
            type="search"
            value={screenAnchor}
            list="cascade-compounds"
            placeholder="Blank = screen all 226 compounds"
            onChange={e => {
              const v = e.target.value;
              setScreenAnchor(v);
              setScreenSort(v.trim() ? 'loops' : 'hallmarks');
              setScreenLimit(40);
              syncScreenUrl(v);
            }}
          />
        </label>
        <label>Filter compound or target gene
          <input type="search" value={screenSearch} placeholder="e.g. PIK3CA, TNF, chloroquine" onChange={e => { setScreenSearch(e.target.value); setScreenLimit(40); }} />
        </label>
        <label>Reaches Reactome hallmark
          <select value={screenHallmark} onChange={e => { setScreenHallmark(e.target.value); setScreenLimit(40); }}>
            <option value="">Any of 14 processes</option>
            {cross.processes.map(p => <option key={p.id} value={p.id}>{p.name}</option>)}
          </select>
        </label>
        <label>Sort by
          <select value={screenSort} onChange={e => setScreenSort(e.target.value as ScreenSortKey)}>
            {screenAnchor.trim() ? <>
              <option value="loops">Opposing feedback-loop interceptions</option>
              <option value="convergent">Convergent reinforcing targets</option>
              <option value="breadth">Unique aging genes added</option>
            </> : <>
              <option value="hallmarks">Reactome hallmarks reached</option>
              <option value="genes">Aging genes reached</option>
              <option value="senmayo">SenMayo SASP suppressed</option>
              <option value="anti_senescence">Anti-senescence shift</option>
              <option value="low_loops">Lowest feedback loops</option>
            </>}
          </select>
        </label>
        <label className="direct-check">
          <input type="checkbox" checked={screenDrugAgeOnly} onChange={e => { setScreenDrugAgeOnly(e.target.checked); setScreenLimit(40); }} /> DrugAge compounds only (11)
        </label>
        {screenAnchor.trim() && (
          <label className="direct-check">
            <input type="checkbox" checked={excludeShared} onChange={e => { setExcludeShared(e.target.checked); setScreenLimit(40); }} /> Exclude shared direct target (orthogonal only)
          </label>
        )}
      </div>

      {screenError && <p role="alert">{screenError}</p>}

      {screenResult && <>
        <div className="cascade-summary">
          <div>
            <h2 className="cascade-title">
              {screenResult.anchor
                ? `Orthogonal partner screen for ${screenResult.anchor.compound} (${screenResult.anchor.feedback_loops} feedback loops, ${screenResult.anchor.reached_genes} reached)`
                : `Curated SIGNOR compound-to-hallmark screen (${screenResult.total_compounds} compounds)`}
            </h2>
            <p className="cascade-stats" role="status">
              Showing <strong>{countLabel(screenResult.matched, 'matching compound')}</strong> at depth {screenResult.depth}.{' '}
              {screenResult.anchor
                ? 'Ranked by curated SIGNOR feedback-loop nodes modulated in the opposite direction, convergent target reinforcement and unique aging genes added.'
                : 'Each row traces 1-to-2-hop signed SIGNOR 4.0 propagation across the 14 Reactome aging processes, CellAge polarity and SenMayo SASP genes.'}
            </p>
          </div>
          <div className="cascade-actions">
            <a
              href={isPages ? sitePath('data/compound-hallmark-screen.tsv') : sitePath('api/v1/export/cross-source/compound-hallmark-screen.tsv')}
              download="compound-hallmark-screen.tsv"
            >
              Full screen (TSV)
            </a>
            <button type="button" onClick={() => {
              const header = screenResult.anchor
                ? ['compound', 'targets', 'opposing_loop_hits', 'total_loop_hits', 'convergent_genes', 'opposing_genes', 'unique_added_genes', 'hallmarks_reached', 'drugage']
                : ['compound', 'targets', 'hallmarks_reached', 'reached_genes', 'senescence_anti', 'senescence_pro', 'senmayo_down', 'feedback_loops', 'drugage'];
              const body = screenResult.rows.map(r => screenResult.anchor
                ? [r.compound, r.targets.map(t => `${t.symbol}:${t.polarity}`).join('|'), r.partner_metrics?.opposing_loop_hits ?? 0, r.partner_metrics?.total_loop_hits ?? 0, r.partner_metrics?.convergent_genes ?? 0, r.partner_metrics?.opposing_genes ?? 0, r.partner_metrics?.unique_added_genes ?? 0, r.hallmarks_reached, r.drugage?.name ?? '']
                : [r.compound, r.targets.map(t => `${t.symbol}:${t.polarity}`).join('|'), r.hallmarks_reached, r.reached_genes, r.senescence_anti, r.senescence_pro, r.senmayo_down, r.feedback_loops, r.drugage?.name ?? '']);
              downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-compound-screen.tsv');
            }}>Download filtered (TSV)</button>
          </div>
        </div>

        <div className="table-scroll">
          <table className="data-table" aria-label="Curated SIGNOR compound screening table">
            <thead><tr>
              <th scope="col">Compound</th>
              <th scope="col">Direct SIGNOR target(s)</th>
              {screenResult.anchor ? <>
                <th scope="col">Feedback-loop interception</th>
                <th scope="col">Overlap &amp; added breadth</th>
              </> : <>
                <th scope="col">Hallmarks &amp; genes</th>
                <th scope="col">Senescence &amp; SenMayo SASP</th>
                <th scope="col">Feedback loops</th>
              </>}
              <th scope="col">Action</th>
            </tr></thead>
            <tbody>{screenResult.rows.slice(0, screenLimit).map(row => {
              const label = formatCompoundName(row.compound);
              return <tr key={row.compound}>
              <th scope="row">
                <span title={label !== row.compound ? row.compound : undefined}>{label}</span>
                <small>{row.db}: {row.compound_id}{row.drugage ? `; DrugAge (${row.drugage.significant_increases}/${row.drugage.assays} sig+)` : ''}</small>
              </th>
              <td>{row.targets.map((t, i) => <span key={t.id}>
                {i > 0 && ', '}<a href={entityPath(t.id)}>{t.symbol}</a> ({t.polarity})
              </span>)}</td>
              {screenResult.anchor && row.partner_metrics ? <>
                <td>
                  <strong>{row.partner_metrics.opposing_loop_hits} opposing</strong> / {row.partner_metrics.total_loop_hits} total
                  <small>of {screenResult.anchor.compound}'s {screenResult.anchor.feedback_loops} loops</small>
                </td>
                <td>
                  {row.partner_metrics.convergent_genes} convergent, {row.partner_metrics.opposing_genes} opposing
                  <small>+{row.partner_metrics.unique_added_genes} unique genes (+{row.partner_metrics.hallmarks_added} hallmarks)</small>
                </td>
              </> : <>
                <td>
                  <strong>{row.hallmarks_reached}/14 hallmarks</strong>
                  <small>{row.reached_genes} genes (+{row.increased}, -{row.decreased}, {row.conflicting} conflict)</small>
                </td>
                <td>
                  Anti-sen: {row.senescence_anti} vs Pro-sen: {row.senescence_pro}
                  <small>SenMayo SASP: {row.senmayo_down} down, {row.senmayo_up} up</small>
                </td>
                <td>{row.feedback_loops}</td>
              </>}
              <td>
                {screenResult.anchor ? (
                  <button type="button" onClick={() => {
                    const nextA: ComboArmSpec = { mode: 'compound', gene: 'MTOR', compound: screenResult.anchor!.compound, action: 'inhibit' };
                    const nextB: ComboArmSpec = { mode: 'compound', gene: 'MAP2K1', compound: row.compound, action: 'inhibit' };
                    setArmA(nextA);
                    setArmB(nextB);
                    setTab('combo');
                    syncComboUrl(nextA, nextB, depth);
                  }}>Simulate combo</button>
                ) : (
                  <button type="button" onClick={() => {
                    setMode('compound');
                    setCompound(row.compound);
                    setTab('single');
                    syncSingleUrl('compound', gene, row.compound, action, depth);
                  }}>Simulate</button>
                )}
              </td>
            </tr>;
            })}</tbody>
          </table>
        </div>
        {screenLimit < screenResult.rows.length && (
          <p><button type="button" onClick={() => setScreenLimit(screenLimit + 40)}>Show more compounds ({screenResult.rows.length - screenLimit} remaining)</button></p>
        )}
      </>}
    </>}
  </div>;
}

function DrugSelect({
  value,
  groups,
  onChange,
}: {
  value: string;
  groups: GroupedDrugOptions;
  onChange: (next: string) => void;
}) {
  const normalized = useMemo(() => {
    const low = value.trim().toLowerCase();
    for (const c of groups.signor) {
      if (c.name.toLowerCase() === low || c.drugage?.toLowerCase() === low) return c.name;
    }
    for (const list of [groups.approvedNonOnc, groups.clinicalNonOnc, groups.oncologyOnly, groups.otherClinical]) {
      for (const d of list) {
        if (d.compound.toLowerCase() === low || d.drugage?.name.toLowerCase() === low || (d.chembl_id && d.chembl_id.toLowerCase() === low)) {
          return d.compound;
        }
      }
    }
    return value;
  }, [value, groups]);

  const knownValue = useMemo(() => {
    if (groups.signor.some(c => c.name === normalized)) return true;
    return [groups.approvedNonOnc, groups.clinicalNonOnc, groups.oncologyOnly, groups.otherClinical]
      .some(list => list.some(d => d.compound === normalized));
  }, [normalized, groups]);

  return <select value={normalized} onChange={e => onChange(e.target.value)}>
    {!knownValue && normalized && <option value={normalized}>{normalized}</option>}
    <optgroup label="Approved non-oncology drugs (ChEMBL)">
      {groups.approvedNonOnc.map(d => (
        <option key={`ano-${d.compound}`} value={d.compound}>{clinicalDrugLabel(d)}</option>
      ))}
    </optgroup>
    <optgroup label="Clinical Phase 1-3 non-oncology (ChEMBL)">
      {groups.clinicalNonOnc.map(d => (
        <option key={`cno-${d.compound}`} value={d.compound}>{clinicalDrugLabel(d)}</option>
      ))}
    </optgroup>
    <optgroup label="SIGNOR curated modulators">
      {groups.signor.map(c => {
        const label = formatCompoundName(c.name);
        return <option key={`sig-${c.name}`} value={c.name}>{c.drugage ? `${label} (DrugAge: ${c.drugage})` : label}</option>;
      })}
    </optgroup>
    <optgroup label="Oncology-only clinical drugs (ChEMBL)">
      {groups.oncologyOnly.map(d => (
        <option key={`onc-${d.compound}`} value={d.compound}>{clinicalDrugLabel(d)}</option>
      ))}
    </optgroup>
    {groups.otherClinical.length > 0 && (
      <optgroup label="Other clinical drugs (ChEMBL)">
        {groups.otherClinical.map(d => (
          <option key={`oth-${d.compound}`} value={d.compound}>{clinicalDrugLabel(d)}</option>
        ))}
      </optgroup>
    )}
  </select>;
}

const auditFlagMeta: Record<ComboSafetyAudit['overall_flag'], { label: string }> = {
  clear: { label: 'Clear' },
  caution: { label: 'Caution' },
  high_risk: { label: 'High risk' },
};

function ComboSafetyAuditCard({
  audit,
  armALabel,
  armBLabel,
}: {
  audit: ComboSafetyAudit;
  armALabel: string;
  armBLabel: string;
}) {
  const verdict = auditFlagMeta[audit.overall_flag];
  const plasma = audit.trial_pd_readouts.counter_aging_plasma;
  const dnam = audit.trial_pd_readouts.mortality_or_clock_dnam;

  return <section className="safety-audit-card" aria-labelledby="safety-audit-heading">
    <div className="safety-audit-head">
      <h3 id="safety-audit-heading">Combination Safety &amp; Trial-Readiness Audit</h3>
      <span className={`audit-pill audit-${audit.overall_flag}`}>{verdict.label}</span>
    </div>

    {(audit.warnings.length > 0 || audit.strengths.length > 0) && (
      <div className="audit-notes-grid">
        {audit.warnings.length > 0 && (
          <div className="audit-notes-col audit-warnings">
            <h4>Safety flags ({audit.warnings.length})</h4>
            <ul className="compact-list">
              {audit.warnings.map((w, i) => <li key={`w-${i}`}>{w}</li>)}
            </ul>
          </div>
        )}
        {audit.strengths.length > 0 && (
          <div className="audit-notes-col audit-strengths">
            <h4>Favorable signals ({audit.strengths.length})</h4>
            <ul className="compact-list">
              {audit.strengths.map((s, i) => <li key={`s-${i}`}>{s}</li>)}
            </ul>
          </div>
        )}
      </div>
    )}

    <div className="audit-body-grid">
      <div>
        <h4>Critical single-cell toxicity exposure (HPA 26.0, direct seeds)</h4>
        <div className="table-scroll">
          <table className="data-table audit-sc-table" aria-label="Critical single-cell toxicity exposure">
            <thead>
              <tr>
                <th scope="col">Cell type</th>
                <th scope="col">{armALabel} peak nCPM</th>
                <th scope="col">{armBLabel} peak nCPM</th>
                <th scope="col">Status</th>
              </tr>
            </thead>
            <tbody>
              {audit.single_cell_exposure.map(row => (
                <tr key={row.cell_type}>
                  <th scope="row">{row.label}</th>
                  <td>{row.arm_a_gene ? `${row.arm_a_max_ncpm.toFixed(1)} (${row.arm_a_gene})` : '0.0'}</td>
                  <td>{row.arm_b_gene ? `${row.arm_b_max_ncpm.toFixed(1)} (${row.arm_b_gene})` : '0.0'}</td>
                  <td>
                    <span className={`audit-sev audit-sev-${row.severity}`}>{row.severity}</span>
                    {row.overlapping_risk && <span className="audit-overlap-badge">Overlap</span>}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>

      <div className="audit-meta-stack">
        <h4>Seed target clinical, genetic and non-human flags</h4>
        <dl className="audit-dl">
          <dt>Open Targets safety events</dt>
          <dd>
            {audit.shared_safety_events.length > 0 ? (
              <strong className="st-down">Shared on both arms: {audit.shared_safety_events.join(', ')}. </strong>
            ) : null}
            {audit.arm_a_safety_events.length > 0 || audit.arm_b_safety_events.length > 0 ? (
              <span>
                Arm A: {audit.arm_a_safety_events.join(', ') || 'none'}. Arm B: {audit.arm_b_safety_events.join(', ') || 'none'}.
              </span>
            ) : 'None recorded on direct seeds.'}
          </dd>
          <dt>FDA FAERS &amp; ClinPGx PK/ADME overlap</dt>
          <dd>
            {(audit.shared_pk_genes ?? []).length > 0 && (
              <strong className="st-down">Shared PK/ADME ({(audit.shared_pk_genes ?? []).join(', ')}). </strong>
            )}
            {(audit.shared_faers_events ?? []).length > 0 && (
              <span>Shared FAERS: {(audit.shared_faers_events ?? []).slice(0, 4).join(', ')}. </span>
            )}
            {(audit.shared_pk_genes ?? []).length === 0 && (audit.shared_faers_events ?? []).length === 0 && (
              <span>No shared top-12 FAERS signals or ClinPGx CYP/transporter genes detected.</span>
            )}
          </dd>

          <dt>ClinicalTrials.gov stops</dt>
          <dd>
            {audit.trial_stops.length > 0 ? audit.trial_stops.map((t, idx) => (
              <span key={`${t.arm}-${t.symbol}`} className="audit-stop-item">
                {idx > 0 && '; '}
                <strong>{t.symbol}</strong> ({t.safety_stopped > 0 ? `${t.safety_stopped} safety` : ''}{t.safety_stopped > 0 && t.efficacy_stopped > 0 ? ', ' : ''}{t.efficacy_stopped > 0 ? `${t.efficacy_stopped} efficacy` : ''})
                {t.top_nct && (
                  <> (<a href={`https://clinicaltrials.gov/study/${encodeURIComponent(t.top_nct)}`} target="_blank" rel="noreferrer">{t.top_nct}</a>)</>
                )}
              </span>
            )) : 'No safety or efficacy trial stops recorded on direct seeds.'}
          </dd>

          <dt>DepMap essentiality and oncology scope</dt>
          <dd>
            DepMap essential: {audit.essential_seeds.arm_a.length || audit.essential_seeds.arm_b.length
              ? `Arm A (${audit.essential_seeds.arm_a.join(', ') || 'none'}), Arm B (${audit.essential_seeds.arm_b.join(', ') || 'none'})`
              : 'none'}.
            {' '}Oncology-only seeds: {audit.oncology_only_seeds.arm_a.length || audit.oncology_only_seeds.arm_b.length
              ? `Arm A (${audit.oncology_only_seeds.arm_a.join(', ') || 'none'}), Arm B (${audit.oncology_only_seeds.arm_b.join(', ') || 'none'})`
              : 'none'}.
          </dd>

          <dt>Non-human mouse KO lethality (IMPC/MGI)</dt>
          <dd>
            {audit.mouse_lethal_seeds.arm_a.length || audit.mouse_lethal_seeds.arm_b.length ? (
              <>
                {audit.mouse_lethal_seeds.both_arms && <strong className="st-down">Both arms mouse-lethal: </strong>}
                Arm A ({audit.mouse_lethal_seeds.arm_a.join(', ') || 'none'}), Arm B ({audit.mouse_lethal_seeds.arm_b.join(', ') || 'none'}). Strictly non-human developmental knockout data.
              </>
            ) : 'No developmental mouse lethality recorded on direct seeds (non-human IMPC/MGI).'}
          </dd>
        </dl>
      </div>
    </div>

    <div className="audit-pd-section">
      <h4>Measurable human trial PD readouts (blood plasma and DNA methylation)</h4>
      <div className="audit-pd-group">
        <span className="audit-pd-label">Counter-aging plasma biomarkers ({plasma.length}):</span>
        {plasma.length > 0 ? (
          <div className="audit-chip-row">
            {plasma.slice(0, 12).map(p => (
              <span key={`pl-${p.symbol}`} className="audit-chip audit-chip-plasma">
                <strong>{p.symbol}</strong> {p.state === 'decreased' ? 'down' : 'up'}
                {p.protage ? ' (ProtAge)' : p.organ_clock ? ` (${p.organ_clock} clock)` : ''}
              </span>
            ))}
            {plasma.length > 12 && <span className="audit-chip-more">+{plasma.length - 12} more</span>}
          </div>
        ) : <span className="audit-pd-empty">None reached in counter-aging direction.</span>}
      </div>
      <div className="audit-pd-group">
        <span className="audit-pd-label">DNAm mortality and clock genes ({dnam.length}):</span>
        {dnam.length > 0 ? (
          <div className="audit-chip-row">
            {dnam.slice(0, 12).map(d => (
              <span key={`dm-${d.symbol}`} className="audit-chip audit-chip-dnam">
                <strong>{d.symbol}</strong>
                {d.mortality_cpgs > 0 ? ` (${d.mortality_cpgs} mort CpG)` : d.horvath_cpgs > 0 ? ` (${d.horvath_cpgs} Horvath)` : ` (${d.cage_clock_count} cAge)`}
              </span>
            ))}
            {dnam.length > 12 && <span className="audit-chip-more">+{dnam.length - 12} more</span>}
          </div>
        ) : <span className="audit-pd-empty">None reached in this cascade.</span>}
      </div>
    </div>
  </section>;
}

function ArmEditor({
  title,
  arm,
  drugGroups,
  onChange,
}: {
  title: string;
  arm: ComboArmSpec;
  drugGroups: GroupedDrugOptions;
  onChange: (next: ComboArmSpec) => void;
}) {
  const defaultStack: MultiTargetSpec[] = title === 'Arm A'
    ? [{ gene: 'BCL2', action: 'inhibit' }, { gene: 'BCL2L1', action: 'inhibit' }]
    : [{ gene: 'SRC', action: 'inhibit' }, { gene: 'ABL1', action: 'inhibit' }];
  const encoded = encodeTargetsParam(arm.targets?.length ? arm.targets : defaultStack);
  const [stackDraft, setStackDraft] = useState(encoded);
  useEffect(() => {
    setStackDraft(encoded);
  }, [encoded]);
  return <fieldset className="arm-fieldset">
    <legend>{title}</legend>
    <div className="mode-toggle" role="group" aria-label={`${title} source`}>
      <button type="button" aria-pressed={arm.mode === 'compound'} onClick={() => onChange({ ...arm, mode: 'compound' })}>Compound</button>
      <button type="button" aria-pressed={arm.mode === 'gene'} onClick={() => onChange({ ...arm, mode: 'gene' })}>Gene</button>
      <button type="button" aria-pressed={arm.mode === 'multi_target'} onClick={() => onChange({ ...arm, mode: 'multi_target', targets: arm.targets?.length ? arm.targets : defaultStack })}>Multi-target</button>
    </div>
    {arm.mode === 'compound' ? (
      <label>{title} drug or compound
        <DrugSelect value={arm.compound} groups={drugGroups} onChange={next => onChange({ ...arm, compound: next })} />
      </label>
    ) : arm.mode === 'multi_target' ? (
      <label>{title} targets (action:GENE, comma-separated)
        <input
          type="text"
          value={stackDraft}
          placeholder="inhibit:BCL2,inhibit:BCL2L1"
          onChange={e => {
            const raw = e.target.value;
            setStackDraft(raw);
            const parsed = decodeTargetsParam(raw);
            if (parsed?.length) onChange({ ...arm, targets: parsed });
          }}
        />
      </label>
    ) : <>
      <label>{title} gene
        <input type="search" value={arm.gene} list="cascade-genes" onChange={e => onChange({ ...arm, gene: e.target.value })} />
      </label>
      <label>{title} action
        <select value={arm.action} onChange={e => onChange({ ...arm, action: e.target.value as 'inhibit' | 'activate' })}>
          <option value="inhibit">Inhibit (−)</option>
          <option value="activate">Activate (+)</option>
        </select>
      </label>
    </>}
  </fieldset>;
}

function useDiagramCamera(width: number, height: number, resetKey: string) {
  const canvasRef = useRef<HTMLDivElement>(null);
  const svgRef = useRef<SVGSVGElement>(null);
  const [zoom, setZoom] = useState(1);
  const [pan, setPan] = useState({ x: 0, y: 0 });
  const [isPanning, setIsPanning] = useState(false);
  const [isFullscreen, setIsFullscreen] = useState(false);
  const zoomRef = useRef(1);
  const panRef = useRef({ x: 0, y: 0 });
  const dragRef = useRef<{ pointerId: number; startX: number; startY: number; origX: number; origY: number; moved: boolean } | null>(null);
  const movedRecentlyRef = useRef(false);

  zoomRef.current = zoom;
  panRef.current = pan;

  useEffect(() => {
    setZoom(1);
    setPan({ x: 0, y: 0 });
  }, [resetKey]);

  useEffect(() => {
    if (!isFullscreen) return;
    const prevOverflow = document.body.style.overflow;
    document.body.style.overflow = 'hidden';
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') setIsFullscreen(false);
    };
    window.addEventListener('keydown', onKey);
    return () => {
      document.body.style.overflow = prevOverflow;
      window.removeEventListener('keydown', onKey);
    };
  }, [isFullscreen]);

  const clientToSvg = useCallback((clientX: number, clientY: number) => {
    const svg = svgRef.current;
    if (!svg) return { x: width / 2, y: height / 2 };
    const rect = svg.getBoundingClientRect();
    const scale = Math.min(rect.width / width, rect.height / height) || 1;
    const renderW = width * scale;
    const renderH = height * scale;
    const ox = rect.left + (rect.width - renderW) / 2;
    const oy = rect.top + (rect.height - renderH) / 2;
    return {
      x: (clientX - ox) / scale,
      y: (clientY - oy) / scale,
    };
  }, [width, height]);

  const zoomAt = useCallback((nextRaw: number, sx: number, sy: number) => {
    const prevZoom = zoomRef.current;
    const nextZoom = Math.max(0.5, Math.min(3, Math.round(nextRaw * 100) / 100));
    if (nextZoom === prevZoom) return;
    const cx = width / 2;
    const cy = height / 2;
    const prevPan = panRef.current;
    const nextPanX = (sx - cx) - ((sx - cx - prevPan.x) / prevZoom) * nextZoom;
    const nextPanY = (sy - cy) - ((sy - cy - prevPan.y) / prevZoom) * nextZoom;
    setZoom(nextZoom);
    setPan({ x: nextPanX, y: nextPanY });
  }, [width, height]);

  useEffect(() => {
    const el = canvasRef.current;
    if (!el) return;
    const onWheel = (e: WheelEvent) => {
      e.preventDefault();
      const factor = e.deltaY < 0 ? 1.15 : 1 / 1.15;
      const pt = clientToSvg(e.clientX, e.clientY);
      zoomAt(zoomRef.current * factor, pt.x, pt.y);
    };
    el.addEventListener('wheel', onWheel, { passive: false });
    return () => el.removeEventListener('wheel', onWheel);
  }, [clientToSvg, zoomAt]);

  const onPointerDown = (e: React.PointerEvent<HTMLDivElement>) => {
    if (e.button !== 0) return;
    const target = e.target as HTMLElement | null;
    if (target?.closest('button, a, .cascade-node, .cascade-dock, .cascade-inspector')) return;
    const pt = clientToSvg(e.clientX, e.clientY);
    dragRef.current = {
      pointerId: e.pointerId,
      startX: pt.x,
      startY: pt.y,
      origX: panRef.current.x,
      origY: panRef.current.y,
      moved: false,
    };
    e.currentTarget.setPointerCapture(e.pointerId);
    setIsPanning(true);
  };

  const onPointerMove = (e: React.PointerEvent<HTMLDivElement>) => {
    const d = dragRef.current;
    if (!d || d.pointerId !== e.pointerId) return;
    const pt = clientToSvg(e.clientX, e.clientY);
    const dx = pt.x - d.startX;
    const dy = pt.y - d.startY;
    if (Math.hypot(dx, dy) > 3) d.moved = true;
    setPan({ x: d.origX + dx, y: d.origY + dy });
  };

  const onPointerUp = (e: React.PointerEvent<HTMLDivElement>) => {
    const d = dragRef.current;
    if (!d || d.pointerId !== e.pointerId) return;
    movedRecentlyRef.current = d.moved;
    dragRef.current = null;
    setIsPanning(false);
    if (e.currentTarget.hasPointerCapture(e.pointerId)) {
      e.currentTarget.releasePointerCapture(e.pointerId);
    }
  };

  const cx = width / 2;
  const cy = height / 2;
  const cameraTransform = `translate(${(cx + pan.x).toFixed(2)} ${(cy + pan.y).toFixed(2)}) scale(${zoom.toFixed(3)}) translate(${(-cx).toFixed(2)} ${(-cy).toFixed(2)})`;

  const exportCleanSvg = (filename: string) => {
    if (!svgRef.current) return;
    const clone = svgRef.current.cloneNode(true) as SVGSVGElement;
    clone.removeAttribute('style');
    const cam = clone.querySelector('[data-camera-root]');
    if (cam) cam.removeAttribute('transform');
    const bg = clone.querySelector('[data-svg-bg]');
    if (bg) bg.setAttribute('fill', '#ffffff');
    downloadText(new XMLSerializer().serializeToString(clone), 'image/svg+xml;charset=utf-8', filename);
  };

  return {
    canvasRef,
    svgRef,
    zoom,
    isPanning,
    isFullscreen,
    setIsFullscreen,
    cameraTransform,
    movedRecentlyRef,
    zoomIn: () => zoomAt(zoomRef.current + (zoomRef.current < 1 ? 0.25 : 0.35), cx, cy),
    zoomOut: () => zoomAt(zoomRef.current - (zoomRef.current <= 1 ? 0.25 : 0.35), cx, cy),
    reset: () => { setZoom(1); setPan({ x: 0, y: 0 }); },
    onPointerDown,
    onPointerMove,
    onPointerUp,
    exportCleanSvg,
  };
}

function bezierLink(x1: number, y1: number, x2: number, y2: number): string {
  const dx = (x2 - x1) * 0.45;
  return `M ${x1} ${y1} C ${x1 + dx} ${y1}, ${x2 - dx} ${y2}, ${x2} ${y2}`;
}

function ComboDiagram({ result, onFocusGene }: { result: ComboCascadeResult; onFocusGene: (symbol: string) => void }) {
  const convergent = result.genes.filter(g => g.category === 'convergent').slice(0, 8);
  const opposing = result.genes.filter(g => g.category === 'opposing').slice(0, 8);
  const rows = Math.max(convergent.length, opposing.length, 3);
  const width = 880;
  const rowGap = 32;
  const topY = 58;
  const plotH = Math.max(210, topY + rows * rowGap + 24);
  const height = plotH + 46;
  const midY = topY + ((rows - 1) * rowGap) / 2;

  const cam = useDiagramCamera(width, height, `${result.arm_a.label}|${result.arm_b.label}`);
  const [hoveredId, setHoveredId] = useState<string | null>(null);
  const [pinnedId, setPinnedId] = useState<string | null>(null);

  useEffect(() => {
    setHoveredId(null);
    setPinnedId(null);
  }, [result.arm_a.label, result.arm_b.label]);

  const activeId = pinnedId ?? hoveredId;
  const activeItem = activeId ? [...convergent, ...opposing].find(g => g.id === activeId) ?? null : null;

  const armAX = 105;
  const convX = 355;
  const oppX = 560;
  const armBX = 775;

  const placeCol = <T,>(items: T[], x: number) => {
    const span = (items.length - 1) * rowGap;
    const startY = topY + ((rows - 1) * rowGap - span) / 2;
    return items.map((item, idx) => ({ item, x, y: startY + idx * rowGap }));
  };

  const placedConv = placeCol(convergent, convX);
  const placedOpp = placeCol(opposing, oppX);

  const stateStroke = (s: PredictedState | null) =>
    s === 'increased' ? '#15803d' : s === 'decreased' ? '#c81e1e' : '#a21caf';

  const selectNode = (id: string) => {
    if (cam.movedRecentlyRef.current) return;
    setPinnedId(prev => (prev === id ? null : id));
  };

  return <figure className={`cascade-figure${cam.isFullscreen ? ' is-fullscreen' : ''}`} data-fullscreen={cam.isFullscreen ? 'true' : undefined}>
    <div className="cascade-figure-head">
      <span>Combination overlap preview (top {convergent.length} convergent and {opposing.length} opposing/buffering genes)</span>
      <div className="cascade-figure-head-actions">
        <button type="button" onClick={() => cam.exportCleanSvg('halo-combo-cascade.svg')}>Download combination diagram (SVG)</button>
        {cam.isFullscreen && (
          <button type="button" onClick={() => cam.setIsFullscreen(false)}>Exit fullscreen</button>
        )}
      </div>
    </div>
    <div
      ref={cam.canvasRef}
      className="cascade-canvas"
      data-panning={cam.isPanning ? 'true' : undefined}
      onPointerDown={cam.onPointerDown}
      onPointerMove={cam.onPointerMove}
      onPointerUp={cam.onPointerUp}
      onPointerCancel={cam.onPointerUp}
      onClick={e => {
        if (!cam.movedRecentlyRef.current && !(e.target as HTMLElement | null)?.closest('.cascade-node, .cascade-inspector, .cascade-dock')) {
          setPinnedId(null);
        }
      }}
    >
      <svg ref={cam.svgRef} width={width} height={height} viewBox={`0 0 ${width} ${height}`} role="img"
        aria-label="Drug combination overlap diagram" fontFamily="Arial, Helvetica, sans-serif">
        <g data-camera-root="true" transform={cam.cameraTransform}>
          <rect data-svg-bg="true" width={width} height={height} fill="transparent" />
          <text x={armAX} y={26} textAnchor="middle" fontSize={11} fontWeight={700} fill="#18334b">Arm A</text>
          <text x={convX} y={26} textAnchor="middle" fontSize={11} fontWeight={700} fill="#166534">Convergent ({result.summary.convergent})</text>
          <text x={oppX} y={26} textAnchor="middle" fontSize={11} fontWeight={700} fill="#9a3412">Opposing / buffering ({result.summary.opposing})</text>
          <text x={armBX} y={26} textAnchor="middle" fontSize={11} fontWeight={700} fill="#18334b">Arm B</text>

          {placedConv.map(({ item, x, y }) => {
            const dim = activeId != null && activeId !== item.id;
            return <g key={`ce-${item.id}`} opacity={dim ? 0.18 : 1}>
              <path d={bezierLink(armAX + 66, midY, x - 58, y)} fill="none" stroke={stateStroke(item.arm_a_state)} strokeWidth={activeId === item.id ? 2.4 : 1.6} opacity={0.78} />
              <path d={bezierLink(x + 58, y, armBX - 66, midY)} fill="none" stroke={stateStroke(item.arm_b_state)} strokeWidth={activeId === item.id ? 2.4 : 1.6} opacity={0.55} strokeDasharray="5 3" />
            </g>;
          })}
          {placedOpp.map(({ item, x, y }) => {
            const dim = activeId != null && activeId !== item.id;
            return <g key={`oe-${item.id}`} opacity={dim ? 0.18 : 1}>
              <path d={bezierLink(armAX + 66, midY, x - 58, y)} fill="none" stroke={stateStroke(item.arm_a_state)} strokeWidth={activeId === item.id ? 2.4 : 1.5} opacity={0.52} strokeDasharray="5 3" />
              <path d={bezierLink(x + 58, y, armBX - 66, midY)} fill="none" stroke={stateStroke(item.arm_b_state)} strokeWidth={activeId === item.id ? 2.5 : 1.8} opacity={0.85} />
            </g>;
          })}

          <rect x={armAX - 66} y={midY - 22} width={132} height={44} rx={6} fill="#eaf4f6" stroke="#2b5f73" strokeWidth={2} />
          <text x={armAX} y={midY - 2} textAnchor="middle" fontSize={11.5} fontWeight={700} fill="#18334b">
            {result.arm_a.label.length > 16 ? result.arm_a.label.slice(0, 15) + '…' : result.arm_a.label}
          </text>
          <text x={armAX} y={midY + 13} textAnchor="middle" fontSize={9.5} fill="#52656d">
            {result.arm_a.summary.total_reached} reached
          </text>

          <rect x={armBX - 66} y={midY - 22} width={132} height={44} rx={6} fill="#eef2ff" stroke="#3730a3" strokeWidth={2} />
          <text x={armBX} y={midY - 2} textAnchor="middle" fontSize={11.5} fontWeight={700} fill="#1e1b4b">
            {result.arm_b.label.length > 16 ? result.arm_b.label.slice(0, 15) + '…' : result.arm_b.label}
          </text>
          <text x={armBX} y={midY + 13} textAnchor="middle" fontSize={9.5} fill="#4338ca">
            {result.arm_b.summary.total_reached} reached
          </text>

          {placedConv.map(({ item, x, y }) => {
            const st = stateColors[item.arm_a_state ?? 'conflicting'];
            const dim = activeId != null && activeId !== item.id;
            return <g
              key={`cn-${item.id}`}
              className="cascade-node"
              role="button"
              tabIndex={0}
              aria-label={`Inspect ${item.symbol} convergent node`}
              opacity={dim ? 0.35 : 1}
              onMouseEnter={() => setHoveredId(item.id)}
              onMouseLeave={() => setHoveredId(prev => (prev === item.id ? null : prev))}
              onClick={() => selectNode(item.id)}
              onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); selectNode(item.id); } }}
            >
              <rect x={x - 58} y={y - 12} width={116} height={24} rx={5} fill={st.fill} stroke={st.stroke} strokeWidth={activeId === item.id ? 2.6 : item.in_intercepted_loop ? 2.2 : 1.4} />
              <text x={x} y={y + 3.5} textAnchor="middle" fontSize={10.5} fontWeight={700} fill={st.text}>
                {item.symbol} ({item.arm_a_state === 'increased' ? '++' : '−−'})
              </text>
            </g>;
          })}

          {placedOpp.map(({ item, x, y }) => {
            const dim = activeId != null && activeId !== item.id;
            return <g
              key={`on-${item.id}`}
              className="cascade-node"
              role="button"
              tabIndex={0}
              aria-label={`Inspect ${item.symbol} opposing node`}
              opacity={dim ? 0.35 : 1}
              onMouseEnter={() => setHoveredId(item.id)}
              onMouseLeave={() => setHoveredId(prev => (prev === item.id ? null : prev))}
              onClick={() => selectNode(item.id)}
              onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); selectNode(item.id); } }}
            >
              <rect x={x - 58} y={y - 12} width={116} height={24} rx={5} fill="#fff7ed" stroke="#c2410c" strokeWidth={activeId === item.id ? 2.6 : item.in_intercepted_loop ? 2.2 : 1.5} />
              <text x={x} y={y + 3.5} textAnchor="middle" fontSize={10.5} fontWeight={700} fill="#9a3412">
                {item.symbol} ({item.arm_a_state === 'increased' ? '+/−' : '−/+'})
              </text>
            </g>;
          })}

          <g transform={`translate(20 ${plotH + 14})`} fontSize={10.5} fill="#2b3d45">
            <rect x={0} y={-9} width={12} height={10} rx={2} fill="#ecfdf3" stroke="#15803d" strokeWidth={1.5} />
            <text x={17} y={0}>Both increase (++)</text>
            <rect x={140} y={-9} width={12} height={10} rx={2} fill="#fef2f2" stroke="#c81e1e" strokeWidth={1.5} />
            <text x={157} y={0}>Both decrease (−−)</text>
            <rect x={285} y={-9} width={12} height={10} rx={2} fill="#fff7ed" stroke="#c2410c" strokeWidth={1.5} />
            <text x={302} y={0}>Opposing / buffering (A/B)</text>
            <text x={475} y={0} fill="#52656d">Bold outline = feedback-loop node</text>
            <text x={0} y={20} fontSize={10} fill="#52656d">Source: HALO combination signaling from SIGNOR 4.0 (CC BY 4.0) and CellAge 3.</text>
          </g>
        </g>
      </svg>

      {activeItem && (
        <div className="cascade-inspector" role="region" aria-label={`Details for ${activeItem.symbol}`}>
          <div className="cascade-inspector-head">
            <strong>{activeItem.symbol}</strong>
            {pinnedId && (
              <button type="button" className="cascade-inspector-close" onClick={() => setPinnedId(null)} aria-label="Close node details">x</button>
            )}
          </div>
          <p>{comboCatLabels[activeItem.category]}{activeItem.in_intercepted_loop ? ' (intercepted feedback loop)' : ''}</p>
          <p>Arm A: {activeItem.arm_a_state ?? 'none'} | Arm B: {activeItem.arm_b_state ?? 'none'}</p>
          {activeItem.cellage_effect && <p>CellAge: {activeItem.cellage_effect} senescence</p>}
          <div className="cascade-inspector-actions">
            <a href={entityPath(activeItem.id)}>Open gene page</a>
            <button type="button" onClick={() => { cam.setIsFullscreen(false); onFocusGene(activeItem.symbol); }}>Trace {activeItem.symbol}</button>
          </div>
        </div>
      )}

      <span className="cascade-hint">Drag to pan, scroll to zoom, click any gene node</span>

      <div className="cascade-dock" role="toolbar" aria-label="Combination diagram camera controls">
        <button type="button" onClick={cam.zoomOut} aria-label="Zoom out">-</button>
        <span className="cascade-dock-zoom" aria-live="polite">{Math.round(cam.zoom * 100)}%</span>
        <button type="button" onClick={cam.zoomIn} aria-label="Zoom in">+</button>
        <span className="cascade-dock-sep" aria-hidden="true" />
        <button type="button" onClick={cam.reset}>Reset</button>
        <button type="button" onClick={() => cam.setIsFullscreen(v => !v)}>
          {cam.isFullscreen ? 'Exit' : 'Fullscreen'}
        </button>
      </div>
    </div>
  </figure>;
}

function CascadeDiagram({ result, onFocusGene }: { result: CascadeResult; onFocusGene: (symbol: string) => void }) {
  const hop1 = result.affected.filter(r => r.hop === 1).slice(0, 12);
  const hop1Ids = new Set(hop1.map(r => r.id));
  const hop2Pool = result.affected.filter(
    r => r.hop === 2 && r.paths.some(p => p.length === 2 && hop1Ids.has('gene:' + p[0].to.toLowerCase())),
  );
  // Distribute displayed hop-2 targets round-robin across hop-1 parents so the diagram shows multi-branch flow.
  const byParent = new Map<string, typeof hop2Pool>();
  for (const node of hop2Pool) {
    const parent = node.paths[0]?.[0]?.to ?? '';
    const list = byParent.get(parent) ?? [];
    list.push(node);
    byParent.set(parent, list);
  }
  const hop2: typeof hop2Pool = [];
  const parentOrder = hop1.map(n => n.symbol).filter(s => byParent.has(s));
  for (let round = 0; hop2.length < 14 && parentOrder.length > 0; round++) {
    let added = false;
    for (const parent of parentOrder) {
      const candidate = byParent.get(parent)?.[round];
      if (candidate && hop2.length < 14) {
        hop2.push(candidate);
        added = true;
      }
    }
    if (!added) break;
  }
  const visibleSeeds = result.seeds.slice(0, 6);

  const colX = result.mode === 'compound' ? [85, 290, 560, 820] : [115, 430, 760];
  const width = result.mode === 'compound' ? 920 : 880;
  const maxRows = Math.max(visibleSeeds.length, hop1.length, hop2.length, 3);
  const rowGap = 36;
  const topY = 58;
  const plotH = Math.max(220, topY + maxRows * rowGap + 24);
  const height = plotH + 46;

  const resetKey = `${result.mode}|${result.action}|${result.seeds.map(s => s.symbol).join(',')}`;
  const cam = useDiagramCamera(width, height, resetKey);
  const [hoveredSym, setHoveredSym] = useState<string | null>(null);
  const [pinnedSym, setPinnedSym] = useState<string | null>(null);

  useEffect(() => {
    setHoveredSym(null);
    setPinnedSym(null);
  }, [resetKey]);

  const placeColumn = <T,>(items: T[], x: number) => {
    const span = (items.length - 1) * rowGap;
    const startY = topY + ((maxRows - 1) * rowGap - span) / 2;
    return items.map((item, idx) => ({ item, x, y: startY + idx * rowGap }));
  };

  const seedIdx = result.mode === 'compound' ? 1 : 0;
  const hop1Idx = seedIdx + 1;
  const hop2Idx = hop1Idx + 1;

  const placedSeeds = placeColumn(visibleSeeds, colX[seedIdx]);
  const placedHop1 = placeColumn(hop1, colX[hop1Idx]);
  const placedHop2 = placeColumn(hop2, colX[hop2Idx]);

  const posBySymbol = new Map<string, { x: number; y: number }>();
  placedSeeds.forEach(n => posBySymbol.set(n.item.symbol, { x: n.x, y: n.y }));
  placedHop1.forEach(n => posBySymbol.set(n.item.symbol, { x: n.x, y: n.y }));
  placedHop2.forEach(n => posBySymbol.set(n.item.symbol, { x: n.x, y: n.y }));

  const drawnEdges: { key: string; fromSym: string; toSym: string; x1: number; y1: number; x2: number; y2: number; polarity: CausalPolarity }[] = [];
  if (result.mode === 'compound' && result.compound) {
    const cy = topY + ((maxRows - 1) * rowGap) / 2;
    for (const s of placedSeeds) {
      drawnEdges.push({
        key: `cmp-${s.item.symbol}`,
        fromSym: '__compound__',
        toSym: s.item.symbol,
        x1: colX[0] + 58,
        y1: cy,
        x2: s.x - 52,
        y2: s.y,
        polarity: s.item.polarity,
      });
    }
  }
  const seen = new Set<string>();
  for (const node of [...hop1, ...hop2]) {
    const p = node.paths[0];
    if (!p) continue;
    for (const step of p) {
      const k = `${step.from}|${step.to}`;
      if (seen.has(k)) continue;
      const a = posBySymbol.get(step.from);
      const b = posBySymbol.get(step.to);
      if (a && b) {
        seen.add(k);
        drawnEdges.push({
          key: k,
          fromSym: step.from,
          toSym: step.to,
          x1: a.x + 52,
          y1: a.y,
          x2: b.x - 52,
          y2: b.y,
          polarity: step.polarity,
        });
      }
    }
  }

  const activeSym = pinnedSym ?? hoveredSym;
  const connectedSyms = useMemo(() => {
    if (!activeSym) return null;
    const set = new Set<string>([activeSym]);
    for (const e of drawnEdges) {
      if (e.fromSym === activeSym) set.add(e.toSym);
      if (e.toSym === activeSym) set.add(e.fromSym);
    }
    return set;
  }, [activeSym, drawnEdges]);

  const activeNodeInfo = useMemo(() => {
    if (!activeSym) return null;
    const aff = [...hop1, ...hop2].find(n => n.symbol === activeSym);
    if (aff) {
      return {
        id: aff.id,
        symbol: aff.symbol,
        role: `Hop ${aff.hop} target (${stateColors[aff.predicted_state].label.toLowerCase()})`,
        detail: aff.cellage_effect ? `CellAge: ${aff.cellage_effect} senescence` : 'No CellAge senescence annotation',
      };
    }
    const seed = visibleSeeds.find(s => s.symbol === activeSym);
    if (seed) {
      return {
        id: seed.id,
        symbol: seed.symbol,
        role: `Perturbed seed (${seed.initial_state})`,
        detail: `Initial polarity: ${seed.polarity}`,
      };
    }
    return null;
  }, [activeSym, hop1, hop2, visibleSeeds]);

  const selectNode = (sym: string) => {
    if (cam.movedRecentlyRef.current) return;
    setPinnedSym(prev => (prev === sym ? null : sym));
  };

  return <figure className={`cascade-figure${cam.isFullscreen ? ' is-fullscreen' : ''}`} data-fullscreen={cam.isFullscreen ? 'true' : undefined}>
    <div className="cascade-figure-head">
      <span>Signed signaling preview (top {hop1.length} hop-1 and {hop2.length} hop-2 targets)</span>
      <div className="cascade-figure-head-actions">
        <button type="button" onClick={() => cam.exportCleanSvg('halo-causal-cascade.svg')}>Download diagram (SVG)</button>
        {cam.isFullscreen && (
          <button type="button" onClick={() => cam.setIsFullscreen(false)}>Exit fullscreen</button>
        )}
      </div>
    </div>
    <div
      ref={cam.canvasRef}
      className="cascade-canvas"
      data-panning={cam.isPanning ? 'true' : undefined}
      onPointerDown={cam.onPointerDown}
      onPointerMove={cam.onPointerMove}
      onPointerUp={cam.onPointerUp}
      onPointerCancel={cam.onPointerUp}
      onClick={e => {
        if (!cam.movedRecentlyRef.current && !(e.target as HTMLElement | null)?.closest('.cascade-node, .cascade-inspector, .cascade-dock')) {
          setPinnedSym(null);
        }
      }}
    >
      <svg ref={cam.svgRef} width={width} height={height} viewBox={`0 0 ${width} ${height}`} role="img"
        aria-label="Signed signaling diagram" fontFamily="Arial, Helvetica, sans-serif">
        <g data-camera-root="true" transform={cam.cameraTransform}>
          <rect data-svg-bg="true" width={width} height={height} fill="transparent" />
          <text x={colX[seedIdx]} y={26} textAnchor="middle" fontSize={11} fontWeight={700} fill="#52656d">
            {result.mode === 'compound' ? 'Curated targets' : result.mode === 'multi_target' ? 'Perturbed targets' : 'Starting gene'}
          </text>
          {result.mode === 'compound' && <text x={colX[0]} y={26} textAnchor="middle" fontSize={11} fontWeight={700} fill="#52656d">Compound</text>}
          {hop1.length > 0 && <text x={colX[hop1Idx]} y={26} textAnchor="middle" fontSize={11} fontWeight={700} fill="#52656d">Hop 1</text>}
          {hop2.length > 0 && <text x={colX[hop2Idx]} y={26} textAnchor="middle" fontSize={11} fontWeight={700} fill="#52656d">Hop 2</text>}

          {drawnEdges.map(edge => {
            const st = edgeColors[edge.polarity];
            const mx = (edge.x1 + edge.x2) / 2;
            const my = (edge.y1 + edge.y2) / 2;
            const focused = activeSym != null && (edge.fromSym === activeSym || edge.toSym === activeSym);
            const dim = activeSym != null && !focused;
            return <g key={edge.key} opacity={dim ? 0.16 : 1}>
              <path d={bezierLink(edge.x1, edge.y1, edge.x2, edge.y2)} fill="none"
                stroke={st.color} strokeWidth={focused ? 2.5 : 1.7} strokeDasharray={st.dash} opacity={focused ? 0.96 : 0.8} />
              <circle cx={mx} cy={my} r={5.5} fill={st.color} />
              <text x={mx} y={my + 3.2} textAnchor="middle" fontSize={9.5} fontWeight={700} fill="#fff">{st.badge}</text>
            </g>;
          })}

          {result.mode === 'compound' && result.compound && (() => {
            const cy = topY + ((maxRows - 1) * rowGap) / 2;
            const label = result.compound.compound.length > 14 ? result.compound.compound.slice(0, 13) + '…' : result.compound.compound;
            return <g>
              <rect x={colX[0] - 58} y={cy - 16} width={116} height={32} rx={6} fill="#eaf4f6" stroke="#2b5f73" strokeWidth={2} />
              <text x={colX[0]} y={cy + 4} textAnchor="middle" fontSize={11.5} fontWeight={700} fill="#18334b">{label}</text>
            </g>;
          })()}

          {placedSeeds.map(({ item, x, y }) => {
            const st = stateColors[item.initial_state];
            const dim = connectedSyms != null && !connectedSyms.has(item.symbol);
            return <g
              key={`seed-${item.id}`}
              className="cascade-node"
              role="button"
              tabIndex={0}
              aria-label={`Inspect seed gene ${item.symbol}`}
              opacity={dim ? 0.3 : 1}
              onMouseEnter={() => setHoveredSym(item.symbol)}
              onMouseLeave={() => setHoveredSym(prev => (prev === item.symbol ? null : prev))}
              onClick={() => selectNode(item.symbol)}
              onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); selectNode(item.symbol); } }}
            >
              <rect x={x - 52} y={y - 14} width={104} height={28} rx={5} fill={st.fill} stroke={st.stroke} strokeWidth={activeSym === item.symbol ? 2.8 : 2.2} />
              <text x={x} y={y + 4} textAnchor="middle" fontSize={11.5} fontWeight={700} fill={st.text}>{item.symbol}</text>
            </g>;
          })}

          {[...placedHop1, ...placedHop2].map(({ item, x, y }) => {
            const st = stateColors[item.predicted_state];
            const dim = connectedSyms != null && !connectedSyms.has(item.symbol);
            return <g
              key={item.id}
              className="cascade-node"
              role="button"
              tabIndex={0}
              aria-label={`Inspect downstream gene ${item.symbol}`}
              opacity={dim ? 0.28 : 1}
              onMouseEnter={() => setHoveredSym(item.symbol)}
              onMouseLeave={() => setHoveredSym(prev => (prev === item.symbol ? null : prev))}
              onClick={() => selectNode(item.symbol)}
              onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); selectNode(item.symbol); } }}
            >
              <rect x={x - 52} y={y - 13} width={104} height={26} rx={5} fill={st.fill} stroke={st.stroke} strokeWidth={activeSym === item.symbol ? 2.6 : 1.5} />
              <text x={x} y={y + 3.5} textAnchor="middle" fontSize={11} fontWeight={600} fill={st.text}>{item.symbol}</text>
            </g>;
          })}

          <g transform={`translate(20 ${plotH + 14})`} fontSize={10.5} fill="#2b3d45">
            <rect x={0} y={-9} width={12} height={10} rx={2} fill="#ecfdf3" stroke="#15803d" strokeWidth={1.5} />
            <text x={17} y={0}>Predicted increased</text>
            <rect x={140} y={-9} width={12} height={10} rx={2} fill="#fef2f2" stroke="#c81e1e" strokeWidth={1.5} />
            <text x={157} y={0}>Predicted decreased</text>
            <rect x={285} y={-9} width={12} height={10} rx={2} fill="#faf5ff" stroke="#a21caf" strokeWidth={1.5} />
            <text x={302} y={0}>Conflicting paths</text>
            <line x1={420} x2={446} y1={-4} y2={-4} stroke="#15803d" strokeWidth={2} />
            <text x={452} y={0}>SIGNOR activates (+)</text>
            <line x1={585} x2={611} y1={-4} y2={-4} stroke="#c81e1e" strokeWidth={2} strokeDasharray="7 3 2 3" />
            <text x={617} y={0}>SIGNOR inhibits (−)</text>
            <text x={0} y={20} fontSize={10} fill="#52656d">Source: HALO signed signaling from SIGNOR 4.0 (CC BY 4.0) and CellAge 3.</text>
          </g>
        </g>
      </svg>

      {activeNodeInfo && (
        <div className="cascade-inspector" role="region" aria-label={`Details for ${activeNodeInfo.symbol}`}>
          <div className="cascade-inspector-head">
            <strong>{activeNodeInfo.symbol}</strong>
            {pinnedSym && (
              <button type="button" className="cascade-inspector-close" onClick={() => setPinnedSym(null)} aria-label="Close node details">x</button>
            )}
          </div>
          <p>{activeNodeInfo.role}</p>
          <p>{activeNodeInfo.detail}</p>
          <div className="cascade-inspector-actions">
            <a href={entityPath(activeNodeInfo.id)}>Open gene page</a>
            <button type="button" onClick={() => { cam.setIsFullscreen(false); onFocusGene(activeNodeInfo.symbol); }}>Trace {activeNodeInfo.symbol}</button>
          </div>
        </div>
      )}

      <span className="cascade-hint">Drag to pan, scroll to zoom, click any gene node</span>

      <div className="cascade-dock" role="toolbar" aria-label="Signaling diagram camera controls">
        <button type="button" onClick={cam.zoomOut} aria-label="Zoom out">-</button>
        <span className="cascade-dock-zoom" aria-live="polite">{Math.round(cam.zoom * 100)}%</span>
        <button type="button" onClick={cam.zoomIn} aria-label="Zoom in">+</button>
        <span className="cascade-dock-sep" aria-hidden="true" />
        <button type="button" onClick={cam.reset}>Reset</button>
        <button type="button" onClick={() => cam.setIsFullscreen(v => !v)}>
          {cam.isFullscreen ? 'Exit' : 'Fullscreen'}
        </button>
      </div>
    </div>
  </figure>;
}
