import './geneNetwork.css';
import { memo, useEffect, useLayoutEffect, useMemo, useRef, useState, type MouseEvent, type PointerEvent } from 'react';
import diagrams from '../data/pathways.json';
import { api, type GeneProfile } from '../lib/api';
import { assignedGenes, pathwayById, pathwayFamilies, pathways, reactionUrl, release } from '../lib/atlasPathways';
import { downloadText } from '../lib/download';
import type { GraphIndex } from '../lib/graphLayout';
import { geneLabelSize, networkFigure, networkLabels, segment, type NetworkNode } from '../lib/networkFigure';
import { atlasSelectionPath, entityPath, genePairPath, sitePath } from '../lib/site';

const number = (n: number) => n.toLocaleString('en-US');
const count = (n: number, word: string) => number(n) + ' ' + word + (n === 1 ? '' : 's');
const dragThreshold = 6;
const zoomStep = .25;
const maxZoom = 4;
const highlightColor = '#794477';
type ColorMode = 'senescence' | 'regime' | 'enhancers_3d' | 'sc_organs' | 'senepy' | 'aging_waves' | 'source' | 'clinical' | 'plasma' | 'trials' | 'causal' | 'transcriptomics' | 'cross_organ' | 'interventions' | 'methylation' | 'structure';

const colorLegend: Record<ColorMode, { key: string; label: string; fill: string; stroke: string }[]> = {
  senescence: [
    { key: 'induces', label: 'Induces senescence', fill: '#c44d34', stroke: '#8f3320' },
    { key: 'inhibits', label: 'Inhibits senescence', fill: '#1d6f7a', stroke: '#134d55' },
    { key: 'unclear', label: 'Unclear effect', fill: '#7b568a', stroke: '#583b64' },
    { key: 'genage-only', label: 'GenAge only', fill: '#c08218', stroke: '#895b0d' },
  ],
  regime: [
    { key: 'safe_editable', label: 'Safe editable subspace (381)', fill: '#15803d', stroke: '#0f5c2c' },
    { key: 'locked_clonal', label: 'Locked clonal driver (139)', fill: '#b91c1c', stroke: '#7f1d1d' },
    { key: 'essential_hub', label: 'Essential developmental hub (289)', fill: '#b45309', stroke: '#78350f' },
    { key: 'peripheral', label: 'Peripheral aging locus (251)', fill: '#94a3b8', stroke: '#64748b' },
  ],
  enhancers_3d: [
    { key: 'clean-multi-org', label: '2+ clean 1-organ 3D enhancers', fill: '#15803d', stroke: '#0f5c2c' },
    { key: 'clean-single-org', label: '1 clean 1-organ 3D enhancer', fill: '#0f766e', stroke: '#115e59' },
    { key: 'shared-3d', label: 'Multi-organ / shared 3D enhancers', fill: '#2563eb', stroke: '#1d4ed8' },
    { key: 'none', label: 'No ENCODE4 rE2G 3D enhancer mapped', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  sc_organs: [
    { key: 'pan-organ', label: 'Pan-organ driver (4-6 SC organs)', fill: '#7b2cbf', stroke: '#541b85' },
    { key: 'multi-organ', label: 'Multi-organ (2-3 SC organs)', fill: '#0f766e', stroke: '#115e59' },
    { key: 'single-organ', label: 'Single SC organ (1/6)', fill: '#2563eb', stroke: '#1d4ed8' },
    { key: 'none', label: 'Not in 6-organ SC cohorts', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  senepy: [
    { key: 'universal', label: 'Universal human senescent (SenePy)', fill: '#b91c1c', stroke: '#7f1d1d' },
    { key: 'hippocampus', label: 'Human hippocampus senescent', fill: '#7b2cbf', stroke: '#541b85' },
    { key: 'multi-tissue', label: 'Multi-tissue senescent (2+ organs)', fill: '#0f766e', stroke: '#115e59' },
    { key: 'single-tissue', label: 'Single-tissue senescent', fill: '#c08218', stroke: '#895b0d' },
    { key: 'none', label: 'Not in SenePy 45 human cell types', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  aging_waves: [
    { key: 'both-crests', label: 'Both Age ~44 & ~60 waves', fill: '#7b2cbf', stroke: '#541b85' },
    { key: 'crest-44', label: 'Age ~44 mid-life wave only', fill: '#2563eb', stroke: '#1d4ed8' },
    { key: 'crest-60', label: 'Age ~60 late-life wave only', fill: '#c44d34', stroke: '#8f3320' },
    { key: 'clustered', label: 'Clustered nonlinear (other)', fill: '#c08218', stroke: '#895b0d' },
    { key: 'none', label: 'Not in Shen 2024 waves', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  source: [
    { key: 'both', label: 'GenAge and CellAge', fill: '#5e4b8b', stroke: '#413263' },
    { key: 'genage-only', label: 'GenAge only', fill: '#c08218', stroke: '#895b0d' },
    { key: 'cellage-only', label: 'CellAge only', fill: '#1d6f7a', stroke: '#134d55' },
  ],
  clinical: [
    { key: 'non-onc-approved', label: 'Non-oncology approved', fill: '#15803d', stroke: '#0f5c2c' },
    { key: 'non-onc-clinical', label: 'Non-oncology Phase 1-3', fill: '#2563eb', stroke: '#1d4ed8' },
    { key: 'oncology-only', label: 'Oncology-only clinical', fill: '#d97706', stroke: '#9a5204' },
    { key: 'preclinical', label: 'Preclinical', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  plasma: [
    { key: 'increases', label: 'Increases with age', fill: '#c44d34', stroke: '#8f3320' },
    { key: 'decreases', label: 'Decreases with age', fill: '#1d6f7a', stroke: '#134d55' },
    { key: 'invariant', label: 'Invariant / ProtAge', fill: '#7b568a', stroke: '#583b64' },
    { key: 'unmeasured', label: 'Not in plasma panel', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  trials: [
    { key: 'stopped-flag', label: 'Safety / efficacy stopped', fill: '#c81e1e', stroke: '#8b1414' },
    { key: 'aging-trial', label: 'Direct aging trial', fill: '#15803d', stroke: '#0f5c2c' },
    { key: 'age-disease', label: 'Age-disease trial', fill: '#2563eb', stroke: '#1d4ed8' },
    { key: 'no-trial', label: 'No matched trial', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  causal: [
    { key: 'damaging-mr', label: 'Damaging SMR', fill: '#c44d34', stroke: '#8f3320' },
    { key: 'protective-mr', label: 'Protective / adaptive SMR', fill: '#15803d', stroke: '#0f5c2c' },
    { key: 'clock-gwas', label: 'Clock GWAS / UKB G2G', fill: '#6d28d9', stroke: '#4c1d95' },
    { key: 'exwas', label: 'Exploratory ExWAS', fill: '#c08218', stroke: '#895b0d' },
    { key: 'none', label: 'No signal', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  transcriptomics: [
    { key: 'blood-up', label: 'Blood mRNA up (N=14,983)', fill: '#c44d34', stroke: '#8f3320' },
    { key: 'blood-down', label: 'Blood mRNA down (N=14,983)', fill: '#1d6f7a', stroke: '#134d55' },
    { key: 'gtex-multi', label: 'GTEx V8 multi-tissue (3+)', fill: '#6d28d9', stroke: '#4c1d95' },
    { key: 'gtex-other', label: 'GTEx 1-2 tissues / het.', fill: '#c08218', stroke: '#895b0d' },
    { key: 'none', label: 'No aging mRNA signal', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  cross_organ: [
    { key: 'discordant', label: 'Cross-organ discordant (flips)', fill: '#7b2cbf', stroke: '#541b85' },
    { key: 'up-organs', label: 'Up with age (GTEx v8)', fill: '#c44d34', stroke: '#8f3320' },
    { key: 'down-organs', label: 'Down with age (GTEx v8)', fill: '#1d6f7a', stroke: '#134d55' },
    { key: 'mixed', label: 'Mixed decade signal', fill: '#c08218', stroke: '#895b0d' },
    { key: 'none', label: 'Not in GTEx aging DEGs', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  interventions: [
    { key: 'exercise-rev', label: 'Exercise reverses muscle aging', fill: '#0f766e', stroke: '#115e59' },
    { key: 'inactivity', label: 'Human physical inactivity (IN)', fill: '#c44d34', stroke: '#8f3320' },
    { key: 'oskm', label: 'OSKM reprogramming (Gill 2022)', fill: '#7b2cbf', stroke: '#541b85' },
    { key: 'exercise-other', label: 'Human exercise-responsive (MetaMEx)', fill: '#2563eb', stroke: '#1d4ed8' },
    { key: 'none', label: 'No MetaMEx / OSKM shift', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  methylation: [
    { key: 'mortality', label: 'All-cause mortality CpG', fill: '#c81e1e', stroke: '#8b1414' },
    { key: 'clock', label: 'Horvath / cAge clock CpG', fill: '#6d28d9', stroke: '#4c1d95' },
    { key: 'linear', label: 'Linear age EWAS', fill: '#2563eb', stroke: '#1d4ed8' },
    { key: 'nonlinear', label: 'Non-linear CpG^2 EWAS', fill: '#0f766e', stroke: '#115e59' },
    { key: 'none', label: 'No EWAS / clock CpG', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
  structure: [
    { key: 'well-ordered', label: 'Well-ordered (AlphaFold v6)', fill: '#15803d', stroke: '#0f5c2c' },
    { key: 'mixed', label: 'Mixed order / disorder', fill: '#c08218', stroke: '#895b0d' },
    { key: 'disordered', label: 'Highly disordered', fill: '#c44d34', stroke: '#8f3320' },
    { key: 'none', label: 'No model', fill: '#dce4e8', stroke: '#9aaab4' },
  ],
};

function geneColor(mode: ColorMode, profile: GeneProfile | undefined, degree: number) {
  if (!profile) {
    return {
      group: undefined,
      fill: '#dce4e8',
      stroke: '#9aaab4',
      strokeWidth: degree ? .7 : 1.1,
    };
  }
  const palette = colorLegend[mode];
  let key: string;
  if (mode === 'senescence') {
    key = profile.cellage_effect === 'Induces' ? 'induces'
      : profile.cellage_effect === 'Inhibits' ? 'inhibits'
      : profile.cellage_effect ? 'unclear' : 'genage-only';
  } else if (mode === 'regime') {
    key = profile.genomic_regime?.regime ?? 'peripheral';
  } else if (mode === 'enhancers_3d') {
    const cleanN = profile.clean_organ_enhancers?.length ?? 0;
    const total3d = profile.enhancer_3d_count ?? 0;
    key = cleanN >= 2 ? 'clean-multi-org' : cleanN === 1 ? 'clean-single-org' : total3d > 0 ? 'shared-3d' : 'none';
  } else if (mode === 'sc_organs') {
    const n = profile.sc_organ_count ?? 0;
    key = n >= 4 ? 'pan-organ' : n >= 2 ? 'multi-organ' : n === 1 ? 'single-organ' : 'none';
  } else if (mode === 'senepy') {
    const sp = profile.senepy;
    key = sp?.universal_human ? 'universal'
      : sp?.hippocampus_senescent ? 'hippocampus'
      : (sp?.tissue_count ?? 0) >= 2 ? 'multi-tissue'
      : sp ? 'single-tissue' : 'none';
  } else if (mode === 'aging_waves') {
    const aw = profile.aging_wave;
    key = aw?.wave_class === 'both_44_and_60' ? 'both-crests'
      : aw?.wave_class === 'crest_44_only' ? 'crest-44'
      : aw?.wave_class === 'crest_60_only' ? 'crest-60'
      : aw ? 'clustered' : 'none';
  } else if (mode === 'source') {
    key = profile.genage_basis && profile.cellage_effect ? 'both'
      : profile.genage_basis ? 'genage-only' : 'cellage-only';
  } else if (mode === 'clinical') {
    const scope = profile.clinical?.indication_scope;
    key = scope === 'non_oncology_approved' ? 'non-onc-approved'
      : scope === 'non_oncology_clinical' ? 'non-onc-clinical'
      : scope === 'oncology_only' ? 'oncology-only'
      : (profile.clinical?.clinical_drug_count ?? 0) > 0 ? 'non-onc-clinical' : 'preclinical';
  } else if (mode === 'plasma') {
    const dir = profile.plasma_biomarker?.direction;
    key = dir === 'increases' ? 'increases'
      : dir === 'decreases' ? 'decreases'
      : profile.plasma_biomarker ? 'invariant' : 'unmeasured';
  } else if (mode === 'trials') {
    const ct = profile.clinical_trials;
    key = ct && (ct.safety_stopped > 0 || ct.efficacy_stopped > 0) ? 'stopped-flag'
      : ct && ct.aging_specific_trials > 0 ? 'aging-trial'
      : ct ? 'age-disease' : 'no-trial';
  } else if (mode === 'causal') {
    const cg = profile.causal_genetics;
    key = cg?.tier === 'causal_mr'
      ? (cg.smr_direction === 'damaging_higher_expr' ? 'damaging-mr' : 'protective-mr')
      : cg?.tier === 'gwas_coloc' ? 'clock-gwas'
      : cg?.tier === 'exploratory_exwas' ? 'exwas' : 'none';
  } else if (mode === 'transcriptomics') {
    const tx = profile.aging_transcriptomics;
    key = tx?.blood_direction === 'replicated_up' ? 'blood-up'
      : tx?.blood_direction === 'replicated_down' ? 'blood-down'
      : (tx?.gtex_age_tissue_count ?? 0) >= 3 ? 'gtex-multi'
      : tx ? 'gtex-other' : 'none';
  } else if (mode === 'cross_organ') {
    const ta = profile.tissue_aging;
    key = ta?.discordant ? 'discordant'
      : (ta?.up_organs.length ?? 0) > 0 ? 'up-organs'
      : (ta?.down_organs.length ?? 0) > 0 ? 'down-organs'
      : ta ? 'mixed' : 'none';
  } else if (mode === 'interventions') {
    const hiv = profile.human_interventions;
    const mm = hiv?.metamex;
    const rel = mm?.aging_relation ?? '';
    key = rel.includes('reversed_by_exercise') ? 'exercise-rev'
      : Boolean(mm?.modalities?.in) ? 'inactivity'
      : hiv?.mptr_state ? 'oskm'
      : mm ? 'exercise-other' : 'none';
  } else if (mode === 'methylation') {
    const ep = profile.epigenetic_methylation;
    key = (ep?.mortality_cpgs ?? 0) > 0 ? 'mortality'
      : ep && (ep.horvath_cpgs.length > 0 || ep.cage_clock_count > 0) ? 'clock'
      : (ep?.linear_age_cpgs ?? 0) > 0 ? 'linear'
      : ep ? 'nonlinear' : 'none';
  } else {
    const st = profile.structure?.structural_class;
    key = st === 'well_ordered' ? 'well-ordered'
      : st === 'mixed_domain' ? 'mixed'
      : st === 'highly_disordered' ? 'disordered' : 'none';
  }
  const swatch = palette.find(item => item.key === key) ?? palette[0];
  return { group: swatch.key, fill: swatch.fill, stroke: swatch.stroke, strokeWidth: degree ? .7 : 1.1 };
}

function toggleGene(ids: Set<string>, id: string) {
  const next = new Set(ids);
  if (!next.delete(id)) next.add(id);
  return next;
}

function readHighlights(graph: GraphIndex) {
  const params = new URLSearchParams(typeof location === 'undefined' ? '' : location.search);
  const ids = new Set(params.getAll('highlight').filter(id => graph.entities.get(id)?.type === 'Gene'));
  return { ids, only: ids.size > 0 && params.get('scope') === 'highlighted' };
}

function visibleCenter(start: number, size: number, windowSize: number) {
  const first = Math.max(0, -start);
  const last = Math.min(size, windowSize - start);
  return first < last ? (first + last) / 2 : size / 2;
}

function geneUrl(id: string, filter: string) {
  return sitePath('?' + new URLSearchParams({ view: 'atlas', ...(filter ? { reactome: filter } : {}), node: id }));
}

type OpenGene = (id: string, origin: HTMLAnchorElement | SVGAElement, keyboard: boolean) => void;

function openGene(event: MouseEvent<SVGAElement | HTMLAnchorElement>, id: string, onGene: OpenGene) {
  if (event.button !== 0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
  event.preventDefault();
  const link = event.currentTarget;
  const origin = link.hasAttribute('data-label-for')
    ? link.closest('svg')?.querySelector<SVGAElement>('[data-gene="' + CSS.escape(id) + '"]') ?? link : link;
  onGene(id, origin, event.detail === 0);
}

export default function GeneNetwork({ graph, filter = '', hidden, onPathway, onGene }: {
  graph: GraphIndex; filter?: string; hidden: boolean; onPathway: (id: string) => void; onGene: OpenGene;
}) {
  const viewport = useRef<HTMLDivElement>(null);
  const drawing = useRef<SVGSVGElement>(null);
  const scroll = useRef({ left: 0, top: 0 });
  const drag = useRef<{ id: number; x: number; y: number; left: number; top: number }>();
  const dragged = useRef(false);
  const [size, setSize] = useState({ width: 900, height: 0 });
  const [offset, setOffset] = useState(scroll.current);
  const [zoom, setZoom] = useState(1);
  const [allLabels, setAllLabels] = useState(false);
  const [colorMode, setColorMode] = useState<ColorMode>('senescence');
  const [profiles, setProfiles] = useState<Record<string, GeneProfile>>();
  useEffect(() => {
    if (profiles) return;
    let active = true;
    api.crossSource().then(data => { if (active) setProfiles(data.gene_profiles); }).catch(() => {});
    return () => { active = false; };
  }, [profiles]);
  const [hovered, setHovered] = useState('');
  const [focusedGene, setFocusedGene] = useState('');
  const [listOpen, setListOpen] = useState(false);
  const [comparisonQuery, setComparisonQuery] = useState('');
  const [{ ids: highlighted, only }, setHighlights] = useState(() => readHighlights(graph));
  useEffect(() => {
    const restore = () => setHighlights(readHighlights(graph));
    window.addEventListener('popstate', restore);
    return () => window.removeEventListener('popstate', restore);
  }, [graph]);
  const changeHighlights = (ids: Set<string>, limit: boolean) => {
    const nextOnly = limit && ids.size > 0;
    if (only !== nextOnly) resetView();
    setHighlights({ ids, only: nextOnly });
    history.replaceState(history.state, '', atlasSelectionPath(ids, nextOnly, location.search) + location.hash);
  };
  const [hiddenGenes, setHiddenGenes] = useState(() => new Set<string>());
  const included = only ? highlighted : undefined;
  const visibleAtlasGenes = useMemo(() => new Set([...graph.entities.values()]
    .filter(gene => gene.type === 'Gene' && !hiddenGenes.has(gene.id) && (!included || included.has(gene.id)))),
    [graph, hiddenGenes, included]);
  const pathwayCounts = useMemo(() => {
    const countsByEntrez = new Map<string, number>();
    for (const gene of visibleAtlasGenes) {
      const entrez = gene.ids?.entrez ?? '';
      countsByEntrez.set(entrez, (countsByEntrez.get(entrez) ?? 0) + 1);
    }
    return new Map(pathways.map(({ id, genes }) => [id,
      Object.keys(genes).reduce((total, entrez) => total + (countsByEntrez.get(entrez) ?? 0), 0)]));
  }, [visibleAtlasGenes]);
  const selected = pathwayById.get(filter);
  const pathwayGenes = useMemo(() => [...graph.entities.values()].filter(gene => {
    if (gene.type !== 'Gene') return false;
    const entrez = gene.ids?.entrez ?? '';
    if (selected) return Object.hasOwn(selected.genes, entrez);
    return filter !== 'unassigned' || !assignedGenes.has(entrez);
  }).sort((a, b) => a.label.localeCompare(b.label)), [graph, filter, selected]);
  const { genes, pairs } = useMemo(() => {
    const genes = pathwayGenes.filter(gene => visibleAtlasGenes.has(gene));
    const ids = new Set(genes.map(gene => gene.id));
    return { genes, pairs: graph.pairs.filter(pair => ids.has(pair.from) && ids.has(pair.to)) };
  }, [pathwayGenes, graph, visibleAtlasGenes]);
  const comparisonId = useMemo(() => {
    const symbol = comparisonQuery.trim().toLowerCase();
    if (!symbol) return undefined;
    return pathwayGenes.find(gene => gene.label.toLowerCase() === symbol)?.id
      ?? [...highlighted, ...hiddenGenes].find(id => graph.entities.get(id)?.label.toLowerCase() === symbol);
  }, [comparisonQuery, pathwayGenes, highlighted, hiddenGenes, graph]);
  const comparisonHidden = !!comparisonId && hiddenGenes.has(comparisonId);
  const comparisonHighlighted = !!comparisonId && !comparisonHidden && highlighted.has(comparisonId);
  const comparisonOptions = useMemo(() => pathwayGenes.map(gene => <option key={gene.id} value={gene.label} />), [pathwayGenes]);
  const highlightedNames = useMemo(() => genes.filter(gene => highlighted.has(gene.id)).map(gene => gene.label), [genes, highlighted]);
  const hiddenNames = useMemo(() => pathwayGenes.filter(gene => hiddenGenes.has(gene.id)).map(gene => gene.label), [pathwayGenes, hiddenGenes]);
  const allHighlightedGenes = useMemo(
    () => [...highlighted]
      .map(id => graph.entities.get(id))
      .filter((gene): gene is NonNullable<typeof gene> => Boolean(gene && gene.type === 'Gene'))
      .sort((a, b) => a.label.localeCompare(b.label)),
    [graph, highlighted],
  );
  const allHiddenGenes = useMemo(
    () => [...hiddenGenes]
      .map(id => graph.entities.get(id))
      .filter((gene): gene is NonNullable<typeof gene> => Boolean(gene && gene.type === 'Gene'))
      .sort((a, b) => a.label.localeCompare(b.label)),
    [graph, hiddenGenes],
  );
  const clearHighlights = () => {
    changeHighlights(new Set(), false);
    if (comparisonId && highlighted.has(comparisonId)) setComparisonQuery('');
  };
  const removeHighlight = (id: string) => {
    const next = new Set(highlighted);
    next.delete(id);
    changeHighlights(next, only);
    if (comparisonId === id) setComparisonQuery('');
  };
  const restoreHidden = (id?: string) => {
    if (!id) {
      setHiddenGenes(new Set());
      if (comparisonId && hiddenGenes.has(comparisonId)) setComparisonQuery('');
      return;
    }
    setHiddenGenes(prev => {
      const next = new Set(prev);
      next.delete(id);
      return next;
    });
    if (comparisonId === id) setComparisonQuery('');
  };
  const width = Math.max(160, size.width);
  const overview = useMemo(() => networkFigure(genes, pairs, width), [genes, pairs, width]);
  const getSpacedFigure = useMemo(() => {
    let spaced: ReturnType<typeof networkFigure> | undefined;
    return () => spaced ??= networkFigure(genes, pairs, width, true);
  }, [genes, pairs, width]);
  const figure = allLabels && !overview.small ? getSpacedFigure() : overview;
  const activeGene = focusedGene || hovered;
  const labelFocus = allLabels ? '' : activeGene;
  const labels = useMemo(() => networkLabels(figure, allLabels, zoom, { ...offset, ...size }, labelFocus, highlighted),
    [figure, allLabels, zoom, offset, size, labelFocus, highlighted]);

  const rememberScroll = (el: HTMLDivElement) => {
    if (!el.clientWidth) return;
    const next = { left: el.scrollLeft, top: el.scrollTop };
    scroll.current = next;
    setOffset(previous => previous.left === next.left && previous.top === next.top ? previous : next);
  };

  useEffect(() => {
    const el = viewport.current!;
    const resize = () => {
      if (el.clientWidth) setSize({ width: el.clientWidth, height: el.clientHeight });
    };
    resize();
    const observer = new ResizeObserver(resize);
    observer.observe(el);
    return () => observer.disconnect();
  }, []);
  useLayoutEffect(() => {
    setHovered('');
    setFocusedGene('');
    setZoom(1);
    scroll.current = { left: 0, top: 0 };
    setOffset(scroll.current);
    viewport.current!.scrollTo(0, 0);
  }, [filter]);
  useLayoutEffect(() => {
    if (hidden) return;
    const el = viewport.current!;
    el.scrollTo(scroll.current);
    rememberScroll(el);
  }, [hidden, zoom, figure]);
  useLayoutEffect(() => {
    const svg = drawing.current!;
    if (!svg.querySelector('[data-gene][tabindex="0"]')) {
      svg.querySelector('[data-gene]')?.setAttribute('tabindex', '0');
    }
  }, [genes]);

  const panTo = (left: number, top: number) => {
    const el = viewport.current!;
    el.scrollTo(left, top);
    rememberScroll(el);
  };
  const zoomBy = (step: number) => {
    const el = viewport.current!;
    const bounds = el.getBoundingClientRect();
    const x = visibleCenter(bounds.left, el.clientWidth, window.innerWidth);
    const y = visibleCenter(bounds.top, el.clientHeight, window.innerHeight);
    const next = Math.min(maxZoom, Math.max(1, zoom + step));
    const scale = next / zoom;
    scroll.current = { left: (el.scrollLeft + x) * scale - x, top: (el.scrollTop + y) * scale - y };
    setZoom(next);
  };
  const resetView = () => { setZoom(1); panTo(0, 0); };
  const changeLabelMode = (next: boolean) => {
    if (next === allLabels) return;
    if (!overview.small) {
      const el = viewport.current!;
      const bounds = el.getBoundingClientRect();
      const x = visibleCenter(bounds.left, el.clientWidth, window.innerWidth);
      const y = visibleCenter(bounds.top, el.clientHeight, window.innerHeight);
      const plotX = (el.scrollLeft + x) / zoom;
      const plotY = (el.scrollTop + y) / zoom;
      // The spaced layout moves individual genes, so carry a gene across the switch.
      let anchor = figure.nodes[0];
      let closest = Infinity;
      for (const node of figure.nodes) {
        const distance = (node.x - plotX) ** 2 + (node.y - plotY) ** 2;
        if (distance < closest) {
          anchor = node;
          closest = distance;
        }
      }
      const nextFigure = next ? getSpacedFigure() : overview;
      const point = nextFigure.points.get(anchor.gene.id)!;
      scroll.current = { left: point.x * zoom - x, top: point.y * zoom - y };
    }
    setAllLabels(next);
  };

  const startDrag = (event: PointerEvent<SVGSVGElement>) => {
    if (!event.isPrimary || event.button !== 0) return;
    const el = viewport.current!;
    drag.current = { id: event.pointerId, x: event.clientX, y: event.clientY, left: el.scrollLeft, top: el.scrollTop };
    dragged.current = false;
    // Capture on the original mark so a tap still activates its link.
    (event.target as Element).setPointerCapture(event.pointerId);
  };
  const moveDrag = (event: PointerEvent<SVGSVGElement>) => {
    const start = drag.current;
    if (!start || start.id !== event.pointerId) return;
    const dx = event.clientX - start.x;
    const dy = event.clientY - start.y;
    if (!dragged.current) {
      if (Math.hypot(dx, dy) < dragThreshold) return;
      dragged.current = true;
      event.currentTarget.setAttribute('data-panning', '');
      setHovered('');
    }
    panTo(start.left - dx, start.top - dy);
  };
  const endDrag = (event: PointerEvent<SVGSVGElement>) => {
    if (drag.current?.id !== event.pointerId) return;
    drag.current = undefined;
    event.currentTarget.removeAttribute('data-panning');
  };
  const highlightedEdges = useMemo(() => highlighted.size
    ? pairs.filter(pair => highlighted.has(pair.from) || highlighted.has(pair.to))
      .map(pair => segment(figure.points.get(pair.from)!, figure.points.get(pair.to)!)).join('')
    : '', [figure.points, highlighted, pairs]);
  const neighbors = figure.adjacent.get(activeGene);
  const singlePair = genes.length === 2 && pairs.length === 1 ? pairs[0] : undefined;
  const focused = graph.entities.get(activeGene);
  const scrollable = zoom > 1 || figure.width > width || figure.height > overview.height;
  const markScale = allLabels ? zoom : 1;
  const matchingDiagram = diagrams.pathways.find(item => item.reactome === filter);
  const title = selected?.name ?? (filter === 'unassigned' ? 'Genes outside the selected pathways'
    : only ? 'Highlighted gene network' : 'Human aging gene network');
  const source = 'BioGRID 4.4.244 · GenAge 21 · CellAge 3' + (selected ? ' · Reactome ' + release + ' (' + selected.id + ')' : '');
  const exportFigure = () => {
    const svg = drawing.current!.cloneNode(true) as SVGSVGElement;
    const exportWidth = Math.max(600, figure.width, 16 + title.length * 9);
    svg.removeAttribute('aria-labelledby');
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', title);
    const scale = allLabels && !figure.small ? zoom : 1;
    svg.setAttribute('width', String(exportWidth * scale));
    svg.setAttribute('height', String((figure.height + 78) * scale));
    svg.setAttribute('viewBox', [0, -38, exportWidth, figure.height + 78].join(' '));
    svg.removeAttribute('style');
    svg.removeAttribute('data-zoomed');
    svg.removeAttribute('data-panning');
    svg.querySelectorAll('[data-focus]').forEach(el => el.remove());
    svg.querySelector('[data-assay-target]')?.remove();
    svg.querySelector('[data-network-labels]')?.remove();
    svg.querySelectorAll('a').forEach(a => {
      if (!a.hasAttribute('data-gene')) { a.replaceWith(...a.childNodes); return; }
      const group = document.createElementNS(svg.namespaceURI, 'g');
      for (const name of ['data-gene', 'data-degree']) group.setAttribute(name, a.getAttribute(name)!);
      group.append(...a.childNodes);
      a.replaceWith(group);
    });
    svg.querySelectorAll('[tabindex]').forEach(el => el.removeAttribute('tabindex'));
    const exportLabels = networkLabels(figure, allLabels, scale,
      { left: 0, top: 0, width: figure.width * scale, height: figure.height * scale }, '', highlighted);
    for (const { gene, x, y, anchor } of exportLabels) {
      const text = document.createElementNS(svg.namespaceURI, 'text');
      text.setAttribute('x', String(x));
      text.setAttribute('y', String(y));
      text.setAttribute('text-anchor', anchor);
      text.setAttribute('font-size', String(geneLabelSize / scale));
      text.setAttribute('font-weight', '600');
      text.setAttribute('paint-order', 'stroke');
      text.setAttribute('stroke', 'white');
      text.setAttribute('stroke-width', String(3.5 / scale));
      text.setAttribute('stroke-linejoin', 'round');
      if (highlighted.has(gene.id)) text.setAttribute('fill', highlightColor);
      text.textContent = gene.label;
      svg.append(text);
    }
    const line = (text: string, y: number, size: number) => {
      const label = document.createElementNS('http://www.w3.org/2000/svg', 'text');
      label.setAttribute('x', '12'); label.setAttribute('y', String(y));
      label.setAttribute('font-size', String(size)); label.textContent = text; svg.append(label);
    };
    line(title, -18, 16);
    line(count(genes.length, 'gene') + ' · ' + count(pairs.length, 'physical association'), figure.height + 13, 12);
    const legendItems = profiles ? colorLegend[colorMode] : undefined;
    if (legendItems) {
      let x = 12;
      for (const item of legendItems) {
        const dot = document.createElementNS('http://www.w3.org/2000/svg', 'circle');
        dot.setAttribute('cx', String(x + 4)); dot.setAttribute('cy', String(figure.height + 27)); dot.setAttribute('r', '4');
        dot.setAttribute('fill', item.fill); dot.setAttribute('stroke', item.stroke); svg.append(dot);
        const txt = document.createElementNS('http://www.w3.org/2000/svg', 'text');
        txt.setAttribute('x', String(x + 12)); txt.setAttribute('y', String(figure.height + 31));
        txt.setAttribute('font-size', '10'); txt.textContent = item.label; svg.append(txt);
        x += 24 + item.label.length * 5.8;
      }
      svg.setAttribute('height', String((figure.height + 92) * scale));
      svg.setAttribute('viewBox', [0, -38, exportWidth, figure.height + 92].join(' '));
      line(source, figure.height + 46, 10);
    } else {
      line(source, figure.height + 31, 10);
    }
    downloadText(new XMLSerializer().serializeToString(svg), 'image/svg+xml;charset=utf-8',
      'halo-' + (selected?.id ?? (filter || 'gene-network')) + (only ? '-highlighted' : '') + '.svg');
  };
  return <div className="gene-network" hidden={hidden}>
    <div className="network-tools">
      <div><label htmlFor="network-pathway">Reactome pathway</label>
        <select id="network-pathway" value={filter} onChange={e => onPathway(e.target.value)}>
          <option value="">All atlas genes</option>
          <option value="unassigned">Genes outside the selected pathways</option>
          {pathwayFamilies.map(({ root, descendants }) => <optgroup label={root.name} key={root.id}>
            {[root, ...descendants].map(item => <option key={item.id} value={item.id}>{item.name} ({pathwayCounts.get(item.id)})</option>)}
          </optgroup>)}
        </select>
      </div>
      <p>{pathways.length} pathways across {pathwayFamilies.length} selected processes include {number(assignedGenes.size)} of {number(graph.genes)} atlas genes.</p>
    </div>
    <div className="network-comparison">
      <div>
        <label htmlFor="network-comparison-gene">Highlight or hide a gene</label>
        <input id="network-comparison-gene" list="network-comparison-options" placeholder="Symbol" autoComplete="off"
          value={comparisonQuery} onChange={e => setComparisonQuery(e.target.value)}
          onKeyDown={e => {
            if (e.key === 'Enter' && comparisonId && !comparisonHidden) {
              e.preventDefault();
              changeHighlights(toggleGene(highlighted, comparisonId), only);
            } else if (e.key === 'Escape') {
              setComparisonQuery('');
            }
          }} />
        <datalist id="network-comparison-options">{comparisonOptions}</datalist>
        <button type="button" disabled={!comparisonId || comparisonHidden}
          aria-pressed={comparisonHighlighted}
          title={comparisonHighlighted ? 'Click to remove highlight' : 'Highlight gene on the map'}
          onClick={() => comparisonId && changeHighlights(toggleGene(highlighted, comparisonId), only)}>Highlight</button>
        <button type="button" disabled={!comparisonId}
          onClick={() => comparisonId && setHiddenGenes(ids => toggleGene(ids, comparisonId))}>
          {comparisonHidden ? 'Restore' : 'Hide'}
        </button>
        {highlighted.size > 0 && <button type="button" onClick={() => changeHighlights(highlighted, !only)}>
          {only ? 'Show all genes in view' : 'Show only highlighted genes'}</button>}
        {highlighted.size > 0 && <button type="button" className="net-reset-btn" onClick={clearHighlights}>
          Clear highlights</button>}
        {hiddenGenes.size > 0 && <button type="button" className="net-reset-btn" onClick={() => restoreHidden()}>
          Restore hidden</button>}
        {highlightedNames.length === 2 && <a href={genePairPath(highlightedNames[0], highlightedNames[1])}>
          Compare {highlightedNames.join(' and ')}</a>}
      </div>
      <div className="network-status-row">
        <p role="status">{[
          highlightedNames.length
            ? 'Highlighted ' + highlightedNames.join(', ')
            : allHighlightedGenes.length
              ? 'Highlighted outside view: ' + allHighlightedGenes.map(g => g.label).join(', ')
              : '',
          hiddenNames.length ? 'Hidden ' + hiddenNames.join(', ') : '',
        ].filter(Boolean).join('; ')}</p>
        {(allHighlightedGenes.length > 0 || allHiddenGenes.length > 0) && (
          <div className="network-active-chips" role="group" aria-label="Remove highlighted or hidden genes">
            {allHighlightedGenes.slice(0, 12).map(gene => (
              <button
                key={`hl-${gene.id}`}
                type="button"
                className="net-chip net-chip-hl"
                aria-label={`Remove highlight for ${gene.label}`}
                onClick={() => removeHighlight(gene.id)}
              >
                {gene.label} <span aria-hidden="true">&times;</span>
              </button>
            ))}
            {allHighlightedGenes.length > 12 && (
              <span className="net-chip-more">+{allHighlightedGenes.length - 12} more</span>
            )}
            {allHiddenGenes.slice(0, 12).map(gene => (
              <button
                key={`hd-${gene.id}`}
                type="button"
                className="net-chip net-chip-hd"
                aria-label={`Restore hidden gene ${gene.label}`}
                onClick={() => restoreHidden(gene.id)}
              >
                Hidden: {gene.label} <span aria-hidden="true">&times;</span>
              </button>
            ))}
            {allHiddenGenes.length > 12 && (
              <span className="net-chip-more">+{allHiddenGenes.length - 12} hidden</span>
            )}
          </div>
        )}
      </div>
    </div>
    <div className="network-heading">
      <div><h2 id="network-title">{title}</h2>
        <p aria-live="polite">{count(genes.length, 'gene')} · {count(pairs.length, 'physical association')}</p>
      </div>
      <div className="network-display">
        <label htmlFor="network-color-mode">Color genes by
          <select id="network-color-mode" value={colorMode} onChange={e => setColorMode(e.target.value as ColorMode)}>
            <option value="senescence">Senescence effect</option>
            <option value="regime">Constraint-Plasticity Regime (381 safe editable)</option>
            <option value="enhancers_3d">ENCODE4 3D organ enhancers (548 single-organ)</option>
            <option value="sc_organs">6-Organ Single-Cell Convergence</option>
            <option value="senepy">In-vivo single-cell senescence (SenePy 2025)</option>
            <option value="aging_waves">Nonlinear aging waves (Age 44 &amp; 60, Shen 2024)</option>
            <option value="source">Database coverage</option>
            <option value="clinical">Clinical druggability</option>
            <option value="plasma">Blood plasma aging</option>
            <option value="trials">Aging clinical trials</option>
            <option value="causal">Causal aging genetics</option>
            <option value="transcriptomics">Human aging mRNA</option>
            <option value="cross_organ">Cross-organ aging (GTEx v8)</option>
            <option value="interventions">Human exercise &amp; OSKM (MetaMEx / Gill 2022)</option>
            <option value="methylation">DNA methylation clocks &amp; mortality</option>
            <option value="structure">AlphaFold 3D structure</option>
          </select>
        </label>
        <label htmlFor="network-label-mode">Gene labels
          <select id="network-label-mode" value={allLabels ? 'all' : 'overview'} onChange={e => changeLabelMode(e.target.value === 'all')}>
            <option value="overview">Overview</option>
            <option value="all">All labels</option>
          </select>
        </label>
      </div>
    </div>
    {selected && <p className="network-sources"><a href={'https://reactome.org/content/detail/' + selected.id}>{selected.id} at Reactome</a>
      <a href={reactionUrl(selected.id)}>Reactome diagram and reactions</a>
      {matchingDiagram && <a href={sitePath('?pathway=' + matchingDiagram.id)}>Simplified diagram</a>}</p>}
    <p className="network-pan-hint" id="network-pan-hint">{genes.length
      ? 'Drag to pan, or focus the map and use the arrow keys.'
      : 'No genes visible in this view.'}</p>
    <div className="network-map" hidden={!genes.length}>
      <div className="network-viewport" id="network-plot" ref={viewport} style={{maxHeight: overview.height + 2}}
        role="region" tabIndex={0} aria-label="Gene network figure" aria-describedby="network-pan-hint"
        onScroll={e => rememberScroll(e.currentTarget)}
        onKeyDown={e => {
          if (e.target !== e.currentTarget || e.altKey || e.ctrlKey || e.metaKey) return;
          const step = 48;
          const moves: Record<string, [number, number]> = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] };
          const move = moves[e.key];
          if (!move) return;
          e.preventDefault();
          panTo(e.currentTarget.scrollLeft + move[0], e.currentTarget.scrollTop + move[1]);
        }}>
        <svg ref={drawing} className="gene-network-svg" role="group" aria-labelledby="network-title" aria-describedby="network-description"
          data-zoomed={scrollable ? '' : undefined}
          xmlns="http://www.w3.org/2000/svg" width={figure.width * zoom} height={figure.height * zoom}
          viewBox={'0 0 ' + figure.width + ' ' + figure.height} fontFamily="Arial, Helvetica, sans-serif" fill="#223645"
          onPointerDown={startDrag} onPointerMove={moveDrag}
          onPointerUp={endDrag} onPointerCancel={endDrag} onLostPointerCapture={endDrag}
          onDragStart={e => e.preventDefault()}
          onClickCapture={e => {
            if (dragged.current && e.detail !== 0) {
              dragged.current = false;
              e.preventDefault();
              e.stopPropagation();
            }
          }}
          onPointerOver={e => {
            if (drag.current && dragged.current) return;
            const mark = (e.target as Element).closest('[data-gene], [data-label-for]');
            setHovered(mark?.getAttribute('data-gene') ?? mark?.getAttribute('data-label-for') ?? '');
          }}
          onFocus={e => {
            const anchor = (e.target as Element).closest('a[data-gene]');
            if (!anchor) { setFocusedGene(''); return; }
            e.currentTarget.querySelector('[data-gene][tabindex="0"]')?.setAttribute('tabindex', '-1');
            anchor.setAttribute('tabindex', '0');
            setFocusedGene(anchor.getAttribute('data-gene')!);
          }}
          onPointerLeave={() => setHovered('')} onBlur={e => { if (!e.currentTarget.contains(e.relatedTarget as Node)) setFocusedGene(''); }}
          onKeyDown={e => {
            const i = genes.findIndex(gene => gene.id === (e.target as Element).closest('[data-gene]')?.getAttribute('data-gene'));
            if (i < 0) return;
            const next = ({ ArrowRight: i + 1, ArrowDown: i + 1, ArrowLeft: i - 1, ArrowUp: i - 1, Home: 0, End: genes.length - 1 } as Record<string, number>)[e.key];
            if (next === undefined) return;
            e.preventDefault();
            drawing.current?.querySelector<SVGAElement>('[data-gene="' + CSS.escape(genes[(next + genes.length) % genes.length].id) + '"]')?.focus();
          }}>
          <title>{title}</title>
          <desc id="network-description">Each circle is one gene. Each line is a physical association reported by BioGRID. Arrow keys move between genes alphabetically. Enter opens a gene.</desc>
          <rect width="100%" height="100%" fill="white" />
          <path data-pairs={pairs.length} d={figure.edges} fill="none" stroke={figure.small ? '#788d99' : '#9babb5'}
            strokeWidth={figure.small ? 1.7 : .65} opacity={figure.small ? 1 : (figure.within ? .1 : .49)} />
          {figure.within && <path d={figure.within} fill="none" stroke="#90a3af" strokeWidth=".68" opacity=".39" />}
          {!!figure.isolated && <g>
            <line x1="12" x2={figure.width - 12} y1={figure.split + 2} y2={figure.split + 2} stroke="#d6dfe3" />
            <text x="16" y={figure.split + 24} fontSize="12" fill="#455965">{count(figure.isolated, 'gene')} without a pair in view</text>
          </g>}
          {neighbors && <path data-focus="" fill="none" stroke="#366e82" strokeWidth="1.6" pointerEvents="none"
            d={[...neighbors].map(id => segment(figure.points.get(activeGene)!, figure.points.get(id)!)).join('')} />}
          {highlightedEdges && <path d={highlightedEdges} fill="none" stroke={highlightColor} strokeWidth="1.8" pointerEvents="none" />}
          {singlePair && <a className="network-pair-link" href={entityPath(singlePair.from, singlePair.id)}
            aria-label={`View ${count(singlePair.records, 'assay')} for ${genes[0].label} and ${genes[1].label}`}>
            <path data-assay-target="" d={figure.edges} fill="none" stroke="transparent" strokeWidth="24" pointerEvents="stroke" />
            <text x={(figure.points.get(singlePair.from)!.x + figure.points.get(singlePair.to)!.x) / 2}
              y={figure.points.get(singlePair.from)!.y - 10} textAnchor="middle" fontSize="12" fill="#2b5f73">
              {count(singlePair.records, 'assay')} in {count(singlePair.publications, 'paper')}
            </text>
          </a>}
          <GeneMarks key={filter} nodes={figure.nodes} small={figure.small} scale={markScale} filter={filter} highlighted={highlighted}
            colorMode={colorMode} profiles={profiles} onGene={onGene} />
          {neighbors && <g data-focus="" pointerEvents="none" fill="none" stroke="#366e82">
            {[...neighbors].map(id => { const p = figure.points.get(id)!; return <circle key={id} cx={p.x} cy={p.y} r={4.8 / markScale} />; })}
            <circle cx={figure.points.get(activeGene)!.x} cy={figure.points.get(activeGene)!.y}
              r={(highlighted.has(activeGene) ? 9.5 : 6.2) / markScale} strokeWidth={2 / markScale} />
          </g>}
          <g data-network-labels="">{labels.map(({ gene, x, y, anchor }) => <a key={gene.id} href={geneUrl(gene.id, filter)}
            data-label-for={gene.id} tabIndex={-1} aria-hidden="true" onClick={e => openGene(e, gene.id, onGene)}>
            <text x={x} y={y} textAnchor={anchor} fontWeight="600" fontSize={geneLabelSize / zoom}
              fill={highlighted.has(gene.id) ? highlightColor : undefined}
              paintOrder="stroke" stroke="white" strokeWidth={3.5 / zoom} strokeLinejoin="round">{gene.label}</text>
          </a>)}</g>
        </svg>
      </div>
      <div className="network-controls">
        <div className="network-zoom" role="group" aria-label="Map zoom controls">
          <button type="button" aria-label="Zoom in" aria-controls="network-plot"
            disabled={zoom === maxZoom} onClick={() => zoomBy(zoomStep)}>+</button>
          <button type="button" aria-label="Zoom out" aria-controls="network-plot"
            disabled={zoom === 1} onClick={() => zoomBy(-zoomStep)}>−</button>
          <span aria-live="polite">{Math.round(zoom * 100)}%</span>
          <button type="button" aria-label="Reset view" title="Reset zoom and pan" aria-controls="network-plot" onClick={resetView}>Reset</button>
        </div>
      </div>
    </div>
    <div className="network-footer">
      <span className="network-legend">
        {colorLegend[colorMode].map(item => <span className="legend-swatch" key={item.key}>
          <i style={{ background: item.fill, border: `1px solid ${item.stroke}` }} /> {item.label}
        </span>)}
        <span className="legend-swatch"><i className="association" /> BioGRID physical association</span>
      </span>
      <span className="network-context">{focused && neighbors ? focused.label + ' · ' + count(neighbors.size, 'partner') + ' in view' : 'Select a gene to view its connections.'}</span>
      <button type="button" onClick={exportFigure}>Download figure (SVG)</button>
    </div>
    <details className="network-directory" onToggle={e => setListOpen(e.currentTarget.open)}>
      <summary>Gene index ({number(genes.length)})</summary>
      {listOpen && <ul>{genes.map(gene => <li key={gene.id}><a href={geneUrl(gene.id, filter)} onClick={e => openGene(e, gene.id, onGene)}>{gene.label}</a></li>)}</ul>}
    </details>
  </div>;
}


// Keep the thousand gene marks stable while the pointer moves between neighborhoods.
const GeneMarks = memo(function GeneMarks({ nodes, small, scale, filter, highlighted, colorMode, profiles, onGene }: {
  nodes: NetworkNode[]; small: boolean; scale: number; filter: string; highlighted: Set<string>;
  colorMode: ColorMode; profiles?: Record<string, GeneProfile>; onGene: OpenGene;
}) {
  return <g>{nodes.map(({ gene, x, y, degree }) => {
    const style = geneColor(colorMode, profiles?.[gene.ids?.entrez ?? ''], degree);
    return <a key={gene.id} data-gene={gene.id} data-degree={degree}
      data-color-group={style.group}
      data-highlighted={highlighted.has(gene.id) ? '' : undefined}
      href={geneUrl(gene.id, filter)} aria-label={gene.label} tabIndex={-1}
      onClick={e => openGene(e, gene.id, onGene)}>
      <title>{gene.label} · {count(degree, 'partner')} in this view</title>
      <circle cx={x} cy={y} r={(small ? 9 : 4.5) / scale} fill="transparent" />
      <circle cx={x} cy={y} r={(small ? 4.5 : degree ? Math.min(4.7, 1.8 + Math.sqrt(degree) * .20) : 2.7) / scale}
        fill={style.fill} stroke={style.stroke} strokeWidth={style.strokeWidth / scale} />
      {highlighted.has(gene.id) && <circle cx={x} cy={y} r={(small ? 7 : 6.2) / scale} fill="none"
        stroke={highlightColor} strokeWidth={2 / scale} pointerEvents="none" />}
    </a>;
  })}</g>;
});
