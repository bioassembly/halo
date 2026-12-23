import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type GeneProfile } from '../lib/api';
import { computeDiscoveryFrontier } from '../lib/discoveryFrontier';
import { buildTargetDossierMarkdown } from '../lib/dossier';
import { downloadText } from '../lib/download';
import { readShortlist, subscribeShortlist, toggleShortlistGene } from '../lib/shortlist';
import { atlasSelectionPath, entityPath, isPages, sitePath } from '../lib/site';
import { computeTargetStressTest } from '../lib/stressTest';

interface TargetRow extends GeneProfile {
  entrez: string;
}

type SortKey = 'layers' | 'clinical' | 'causal' | 'longevitymap' | 'switchpoints' | 'biogrid' | 'symbol';
const pageSize = 30;

function serializeTsv(rows: (string | number | null | undefined)[][]) {
  return rows.map(fields => fields.map(v => {
    const s = v == null ? '' : String(v);
    return /[\t\n\r"]/.test(s) ? '"' + s.replaceAll('"', '""') + '"' : s;
  }).join('\t')).join('\n') + '\n';
}

function formatP(value: number) {
  if (value >= 0.01) return value.toFixed(3);
  if (value >= 0.0001) return value.toFixed(4);
  return value.toExponential(1);
}

function formatStage(stage: string | null | undefined) {
  if (!stage) return '';
  if (stage === 'APPROVAL') return 'Approved drug';
  return stage.replaceAll('_', ' ').replace(/^PHASE/i, 'Phase');
}

function formatScopeLabel(scope: string | null | undefined) {
  if (!scope) return '';
  const map: Record<string, string> = {
    non_oncology_approved: 'Non-oncology approved',
    non_oncology_clinical: 'Non-oncology clinical',
    oncology_only: 'Oncology-only',
    unspecified_clinical: 'Clinical (unspecified)',
    preclinical: 'Preclinical',
  };
  return map[scope] ?? scope.replaceAll('_', ' ');
}

function capFirst(s: string) {
  return s ? s.charAt(0).toUpperCase() + s.slice(1) : s;
}

interface FilterState {
  q: string;
  longevitymap: '' | 'any' | 'significant';
  cellageEffect: '' | 'Induces' | 'Inhibits' | 'Unclear' | 'genage_only';
  nonCancerOnly: boolean;
  expression: '' | 'any' | 'overexpressed' | 'underexpressed';
  senmayo: '' | 'any' | 'Secreted' | 'Transmembrane' | 'Intracellular';
  disease: string;
  process: string;
  clinicalStage: '' | 'approved' | 'clinical' | 'sm_tractable' | 'ab_tractable' | 'non_oncology_approved' | 'non_oncology_clinical' | 'oncology_only';
  nonEssentialOnly: boolean;
  noSafetyFlags: boolean;
  excludeCancerDrivers: boolean;
  hasHqProbe: boolean;
  compartment: '' | 'secreted' | 'membrane';
  hasClinvar: boolean;
  hasCausal: boolean;
  hasSwitchpoint: boolean;
  hasChemical: boolean;
  hasDrugAge: boolean;
  mouseKo: '' | 'any' | 'viable' | 'lethal' | 'extended_lifespan' | 'premature_aging' | 'mortality_aging';
  organ: string;
  plasma: '' | 'any' | 'age_associated' | 'increases' | 'decreases' | 'organ_clock' | 'protage' | 'multi_ancestry_clock';
  trials: '' | 'any' | 'aging_specific' | 'active' | 'stopped' | 'safety_stopped' | 'efficacy_stopped';
  causalGenetics: '' | 'any' | 'causal_mr' | 'damaging_shift' | 'adaptive_shift' | 'epigenetic_clock' | 'proteomic_gwas' | 'exploratory_exwas';
  moa: '' | 'inhibitor' | 'agonist' | 'bidirectional' | 'plasma_aligned' | 'smr_aligned';
  singleCell: '' | 'cell_type_specific' | 'lineage_enriched' | 'immune' | 'stromal_fibroblast' | 'vascular' | 'neural' | 'cardiac_muscle' | 'metabolic_hepatic' | 'pulmonary' | 'renal' | 'stem_progenitor' | 'low_cardio_neuro';
  structure: '' | 'well_ordered' | 'mixed_domain' | 'highly_disordered' | 'has_pdb' | 'kinase' | 'receptor_channel' | 'enzyme' | 'transcription_chromatin' | 'secreted_ligand' | 'chaperone';
  hasGendr: boolean;
  transcriptomics: '' | 'replicated_blood' | 'replicated_up' | 'replicated_down' | 'brain_aging' | 'gtex_multi_tissue' | 'heteroscedastic' | 'plasma_discordant';
  methylation: '' | 'any' | 'mortality_ewas' | 'horvath_clock' | 'cage_clock' | 'linear_age' | 'hypermethylated' | 'hypomethylated' | 'nonlinear_age';
  pqtl: '' | 'any' | 'cis_pqtl' | 'gtex_coloc' | 'sex_dimorphic' | 'ukb_age_up' | 'ukb_age_down';
  perturbseq: '' | 'any' | 'rpe1_non_cancer' | 'strong_hit' | 'sasp_suppressor' | 'sasp_inducer' | 'signor_validated';
  senepy: '' | 'any' | 'universal' | 'hippocampus' | 'multi_tissue';
  interventions: '' | 'metamex_tr' | 'metamex_in' | 'reverses_muscle_aging' | 'mptr_oskm';
  scImmune: '' | 'any' | 'multi_lineage' | 'accelerates' | 'youthful' | 'divergent';
  agingWave: '' | 'any' | 'crest_44' | 'crest_60' | 'crest_44_only' | 'crest_60_only' | 'both_crests' | 'rapid_rise_60' | 'rapid_drop_60';
  centenarian: '' | 'any' | 'youth_preserved' | 'shared_geriatric_aging' | 'centenarian_extreme' | 'replicated_3sites';
  chip: '' | 'any' | 'somatic_driver' | 'germline_prioritized';
  telomere: '' | 'any' | 'causal_prioritized' | 'rare_lof' | 'cancer_lengthening' | 'attrition_shortening';
  muscleSc: '' | 'any' | 'musc' | 'myofibers' | 'nmj' | 'stroma' | 'vascular' | 'immune';
  saspSecretome: '' | 'any' | 'core_sasp' | 'exosome_up' | 'secreted_up' | 'depleted';
  brainSeaAd: '' | 'any' | 'dual_enriched' | 'dual_depleted' | 'enriched' | 'depleted' | 'microglia_plaque' | 'interferon_brain' | 'ad_gwas';
  organSc: '' | 'heart_any' | 'heart_cardiomyocyte' | 'heart_fibroblast' | 'heart_vascular' | 'heart_atac' | 'adipose_any' | 'adipose_preadipocyte' | 'adipose_mature' | 'adipose_stem' | 'adipose_vascular' | 'skin_any' | 'skin_reticular' | 'skin_proinf' | 'skin_papillary' | 'skin_mesenchymal' | 'pan_organ_4plus' | 'pan_organ_5plus';
  dnaLayer: '' | 'single_aav' | 'dna_repair' | 'chromatin' | 'progeroid' | 'mtdna' | 'somatic_stomach' | 'sarkar_reprog' | 'consensus_reprog' | 'mammal_constrained' | 'mammal_accelerated';
  sort: SortKey;
}

const defaultFilters: FilterState = {
  q: '',
  longevitymap: '',
  cellageEffect: '',
  nonCancerOnly: false,
  expression: '',
  senmayo: '',
  disease: '',
  process: '',
  clinicalStage: '',
  nonEssentialOnly: false,
  noSafetyFlags: false,
  excludeCancerDrivers: false,
  hasHqProbe: false,
  compartment: '',
  hasClinvar: false,
  hasCausal: false,
  hasSwitchpoint: false,
  hasChemical: false,
  hasDrugAge: false,
  mouseKo: '',
  organ: '',
  plasma: '',
  trials: '',
  causalGenetics: '',
  moa: '',
  singleCell: '',
  structure: '',
  hasGendr: false,
  transcriptomics: '',
  methylation: '',
  pqtl: '',
  perturbseq: '',
  senepy: '',
  interventions: '',
  scImmune: '',
  agingWave: '',
  centenarian: '',
  chip: '',
  telomere: '',
  muscleSc: '',
  saspSecretome: '',
  brainSeaAd: '',
  organSc: '',
  dnaLayer: '',
  sort: 'layers',
};

const presets: { label: string; apply: () => Partial<FilterState> }[] = [
  {
    label: 'Approved-drug, non-essential targets with human genetics',
    apply: () => ({ clinicalStage: 'approved', nonEssentialOnly: true, longevitymap: 'significant', sort: 'layers' }),
  },
  {
    label: 'Clinical, non-essential, zero-safety-flag non-cancer senescence',
    apply: () => ({ clinicalStage: 'clinical', nonEssentialOnly: true, noSafetyFlags: true, nonCancerOnly: true, sort: 'clinical' }),
  },
  {
    label: 'SenMayo in-vivo SASP targets with clinical drugs',
    apply: () => ({ senmayo: 'any', clinicalStage: 'clinical', sort: 'clinical' }),
  },
  {
    label: 'Multi-disease (3+ age indications), non-essential + approved drug',
    apply: () => ({ disease: 'multi3', clinicalStage: 'approved', nonEssentialOnly: true, sort: 'clinical' }),
  },
  {
    label: 'Human genetics + non-cancer senescence + compound',
    apply: () => ({ longevitymap: 'significant', nonCancerOnly: true, hasChemical: true, sort: 'layers' }),
  },
  {
    label: 'GenAge-only genes differentially expressed in senescence',
    apply: () => ({ cellageEffect: 'genage_only', expression: 'any', sort: 'layers' }),
  },
  {
    label: 'DrugAge-linked targets in opposing switchpoints',
    apply: () => ({ hasSwitchpoint: true, hasDrugAge: true, sort: 'switchpoints' }),
  },
  {
    label: 'Clinical targets with blood-accessible plasma aging biomarkers',
    apply: () => ({ clinicalStage: 'non_oncology_clinical', plasma: 'age_associated', nonEssentialOnly: true, sort: 'clinical' }),
  },
  {
    label: 'Direct aging clinical trials (ClinicalTrials.gov)',
    apply: () => ({ trials: 'aging_specific', sort: 'clinical' }),
  },
  {
    label: 'Human causal aging genetics (SMR or clock GWAS)',
    apply: () => ({ causalGenetics: 'causal_mr', sort: 'layers' }),
  },
  {
    label: 'Universal in-vivo human senescence (SenePy 2025) + clinical drugs',
    apply: () => ({ senepy: 'universal', clinicalStage: 'clinical', sort: 'clinical' }),
  },
  {
    label: 'Youth-preserved in 100+y human centenarians (SWISS100)',
    apply: () => ({ centenarian: 'youth_preserved', sort: 'layers' }),
  },
  {
    label: 'Age ~60 late-life rapid-rise targets (Shen 2024) + non-oncology drugs',
    apply: () => ({ agingWave: 'rapid_rise_60', clinicalStage: 'non_oncology_clinical', sort: 'clinical' }),
  },
  {
    label: 'Lineage-divergent single-cell immune aging clocks (Li 2025)',
    apply: () => ({ scImmune: 'divergent', sort: 'layers' }),
  },
  {
    label: 'UKB cis-pQTL MR instruments + non-oncology approved drugs',
    apply: () => ({ pqtl: 'cis_pqtl', clinicalStage: 'non_oncology_approved', nonEssentialOnly: true, sort: 'layers' }),
  },
];

export default function TargetWorkbench() {
  const [data, setData] = useState<CrossSourceIndex>();
  const [failed, setFailed] = useState(false);
  const [filters, setFilters] = useState<FilterState>(defaultFilters);
  const [presetKey, setPresetKey] = useState('');
  const [selectedId, setSelectedId] = useState<string | null>(null);
  const [limit, setLimit] = useState(pageSize);
  const [pinnedIds, setPinnedIds] = useState<Set<string>>(() => new Set());
  const [viewMode, setViewMode] = useState<'browse' | 'frontier'>('browse');
  const [frontierMinLines, setFrontierMinLines] = useState(3);
  const [frontierMaxFails, setFrontierMaxFails] = useState(0);

  useEffect(() => {
    setPinnedIds(new Set(readShortlist().map(g => g.id)));
    return subscribeShortlist(items => setPinnedIds(new Set(items.map(g => g.id))));
  }, []);

  useEffect(() => {
    if (!selectedId) return;
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') setSelectedId(null);
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [selectedId]);

  useEffect(() => {
    let active = true;
    api.crossSource()
      .then(result => { if (active) setData(result); })
      .catch(() => { if (active) setFailed(true); });
    const params = new URLSearchParams(location.search);
    if (params.get('view') === 'frontier') setViewMode('frontier');
    const patch: Partial<FilterState> = {};
    const qParam = params.get('q')?.trim();
    const disParam = params.get('disease')?.trim();
    const procParam = params.get('process')?.trim();
    const clinParam = params.get('clinical')?.trim();
    const smParam = params.get('senmayo')?.trim();
    const plasmaParam = params.get('plasma')?.trim();
    const trialsParam = params.get('trials')?.trim();
    const cgParam = params.get('causal_genetics')?.trim();
    const moaParam = params.get('moa')?.trim();
    const scParam = params.get('single_cell')?.trim();
    const strParam = params.get('structure')?.trim();
    const gdParam = params.get('has_gendr')?.trim();
    const txParam = params.get('transcriptomics')?.trim();
    const epParam = params.get('methylation')?.trim();
    const pqtlParam = params.get('pqtl')?.trim();
    const psParam = params.get('perturbseq')?.trim();
    const spParam = params.get('senepy')?.trim();
    const ivParam = params.get('interventions')?.trim();
    const sicParam = params.get('sc_immune')?.trim();
    const awParam = params.get('aging_wave')?.trim();
    const cpParam = params.get('centenarian')?.trim();
    const chipParam = params.get('chip')?.trim();
    const telParam = params.get('telomere')?.trim();
    const mscParam = params.get('muscle_sc')?.trim();
    const saspParam = params.get('sasp_secretome')?.trim();
    const seaParam = params.get('brain_seaad')?.trim();
    const oscParam = params.get('organ_sc')?.trim();
    if (qParam) patch.q = qParam;
    if (disParam) patch.disease = disParam;
    if (procParam) patch.process = procParam;
    if (
      clinParam === 'approved' || clinParam === 'clinical' || clinParam === 'sm_tractable' || clinParam === 'ab_tractable'
      || clinParam === 'non_oncology_approved' || clinParam === 'non_oncology_clinical' || clinParam === 'oncology_only'
    ) {
      patch.clinicalStage = clinParam;
    }
    if (smParam === 'any' || smParam === 'Secreted' || smParam === 'Transmembrane' || smParam === 'Intracellular') {
      patch.senmayo = smParam;
    }
    if (
      plasmaParam === 'any' || plasmaParam === 'age_associated' || plasmaParam === 'increases'
      || plasmaParam === 'decreases' || plasmaParam === 'organ_clock' || plasmaParam === 'protage'
      || plasmaParam === 'multi_ancestry_clock'
    ) {
      patch.plasma = plasmaParam;
    }
    if (
      trialsParam === 'any' || trialsParam === 'aging_specific' || trialsParam === 'active'
      || trialsParam === 'stopped' || trialsParam === 'safety_stopped' || trialsParam === 'efficacy_stopped'
    ) {
      patch.trials = trialsParam;
    }
    if (
      cgParam === 'any' || cgParam === 'causal_mr' || cgParam === 'damaging_shift'
      || cgParam === 'adaptive_shift' || cgParam === 'epigenetic_clock'
      || cgParam === 'proteomic_gwas' || cgParam === 'exploratory_exwas'
    ) {
      patch.causalGenetics = cgParam;
    }
    if (
      moaParam === 'inhibitor' || moaParam === 'agonist' || moaParam === 'bidirectional'
      || moaParam === 'plasma_aligned' || moaParam === 'smr_aligned'
    ) {
      patch.moa = moaParam;
    }
    if (
      scParam === 'cell_type_specific' || scParam === 'lineage_enriched' || scParam === 'immune'
      || scParam === 'stromal_fibroblast' || scParam === 'vascular' || scParam === 'neural'
      || scParam === 'cardiac_muscle' || scParam === 'metabolic_hepatic' || scParam === 'pulmonary'
      || scParam === 'renal' || scParam === 'stem_progenitor' || scParam === 'low_cardio_neuro'
    ) {
      patch.singleCell = scParam;
    }
    if (
      strParam === 'well_ordered' || strParam === 'mixed_domain' || strParam === 'highly_disordered'
      || strParam === 'has_pdb' || strParam === 'kinase' || strParam === 'receptor_channel'
      || strParam === 'enzyme' || strParam === 'transcription_chromatin' || strParam === 'secreted_ligand'
      || strParam === 'chaperone'
    ) {
      patch.structure = strParam;
    }
    if (gdParam === 'true' || gdParam === '1') {
      patch.hasGendr = true;
    }
    if (
      txParam === 'replicated_blood' || txParam === 'replicated_up' || txParam === 'replicated_down'
      || txParam === 'brain_aging' || txParam === 'gtex_multi_tissue' || txParam === 'heteroscedastic'
      || txParam === 'plasma_discordant'
    ) {
      patch.transcriptomics = txParam;
    }
    if (
      epParam === 'any' || epParam === 'mortality_ewas' || epParam === 'horvath_clock' || epParam === 'cage_clock'
      || epParam === 'linear_age' || epParam === 'hypermethylated' || epParam === 'hypomethylated' || epParam === 'nonlinear_age'
    ) {
      patch.methylation = epParam;
    }
    if (
      pqtlParam === 'any' || pqtlParam === 'cis_pqtl' || pqtlParam === 'gtex_coloc'
      || pqtlParam === 'sex_dimorphic' || pqtlParam === 'ukb_age_up' || pqtlParam === 'ukb_age_down'
    ) {
      patch.pqtl = pqtlParam;
    }
    if (
      psParam === 'any' || psParam === 'rpe1_non_cancer' || psParam === 'strong_hit'
      || psParam === 'sasp_suppressor' || psParam === 'sasp_inducer' || psParam === 'signor_validated'
    ) {
      patch.perturbseq = psParam;
    }
    if (spParam === 'any' || spParam === 'universal' || spParam === 'hippocampus' || spParam === 'multi_tissue') {
      patch.senepy = spParam;
    }
    if (
      ivParam === 'metamex_tr' || ivParam === 'metamex_in'
      || ivParam === 'reverses_muscle_aging' || ivParam === 'mptr_oskm'
    ) {
      patch.interventions = ivParam;
    }
    if (
      sicParam === 'any' || sicParam === 'multi_lineage'
      || sicParam === 'accelerates' || sicParam === 'youthful' || sicParam === 'divergent'
    ) {
      patch.scImmune = sicParam;
    }
    if (
      awParam === 'any' || awParam === 'crest_44' || awParam === 'crest_60'
      || awParam === 'crest_44_only' || awParam === 'crest_60_only' || awParam === 'both_crests'
      || awParam === 'rapid_rise_60' || awParam === 'rapid_drop_60'
    ) {
      patch.agingWave = awParam;
    }
    if (
      cpParam === 'any' || cpParam === 'youth_preserved' || cpParam === 'shared_geriatric_aging'
      || cpParam === 'centenarian_extreme' || cpParam === 'replicated_3sites'
    ) {
      patch.centenarian = cpParam;
    }
    if (chipParam === 'any' || chipParam === 'somatic_driver' || chipParam === 'germline_prioritized') {
      patch.chip = chipParam;
    }
    if (
      telParam === 'any' || telParam === 'causal_prioritized' || telParam === 'rare_lof'
      || telParam === 'cancer_lengthening' || telParam === 'attrition_shortening'
    ) {
      patch.telomere = telParam;
    }
    if (
      mscParam === 'any' || mscParam === 'musc' || mscParam === 'myofibers'
      || mscParam === 'nmj' || mscParam === 'stroma' || mscParam === 'vascular' || mscParam === 'immune'
    ) {
      patch.muscleSc = mscParam;
    }
    if (
      saspParam === 'any' || saspParam === 'core_sasp' || saspParam === 'exosome_up'
      || saspParam === 'secreted_up' || saspParam === 'depleted'
    ) {
      patch.saspSecretome = saspParam;
    }
    if (
      seaParam === 'any' || seaParam === 'dual_enriched' || seaParam === 'dual_depleted'
      || seaParam === 'enriched' || seaParam === 'depleted' || seaParam === 'microglia_plaque'
      || seaParam === 'interferon_brain' || seaParam === 'ad_gwas'
    ) {
      patch.brainSeaAd = seaParam;
    }
    if (
      oscParam === 'heart_any' || oscParam === 'heart_cardiomyocyte' || oscParam === 'heart_fibroblast'
      || oscParam === 'heart_vascular' || oscParam === 'heart_atac'
      || oscParam === 'adipose_any' || oscParam === 'adipose_preadipocyte' || oscParam === 'adipose_mature'
      || oscParam === 'adipose_stem' || oscParam === 'adipose_vascular'
      || oscParam === 'skin_any' || oscParam === 'skin_reticular' || oscParam === 'skin_proinf'
      || oscParam === 'skin_papillary' || oscParam === 'skin_mesenchymal'
      || oscParam === 'pan_organ_4plus' || oscParam === 'pan_organ_5plus'
    ) {
      patch.organSc = oscParam;
    }
    const dnaParam = params.get('dna_layer');
    if (
      dnaParam === 'single_aav' || dnaParam === 'dna_repair' || dnaParam === 'chromatin'
      || dnaParam === 'progeroid' || dnaParam === 'mtdna' || dnaParam === 'somatic_stomach'
      || dnaParam === 'sarkar_reprog' || dnaParam === 'consensus_reprog'
      || dnaParam === 'mammal_constrained' || dnaParam === 'mammal_accelerated'
    ) {
      patch.dnaLayer = dnaParam;
    }
    if (Object.keys(patch).length) setFilters(prev => ({ ...prev, ...patch }));
    return () => { active = false; };
  }, []);

  const update = (patch: Partial<FilterState>) => {
    setFilters(prev => {
      const next = { ...prev, ...patch };
      const url = new URL(location.href);
      for (const [k, v] of Object.entries({
        q: next.q.trim(),
        disease: next.disease,
        process: next.process,
        clinical: next.clinicalStage,
        senmayo: next.senmayo,
        plasma: next.plasma,
        trials: next.trials,
        causal_genetics: next.causalGenetics,
        moa: next.moa,
        single_cell: next.singleCell,
        structure: next.structure,
        has_gendr: next.hasGendr ? '1' : '',
        transcriptomics: next.transcriptomics,
        methylation: next.methylation,
        pqtl: next.pqtl,
        perturbseq: next.perturbseq,
        senepy: next.senepy,
        interventions: next.interventions,
        sc_immune: next.scImmune,
        aging_wave: next.agingWave,
        centenarian: next.centenarian,
        chip: next.chip,
        telomere: next.telomere,
        muscle_sc: next.muscleSc,
        sasp_secretome: next.saspSecretome,
        brain_seaad: next.brainSeaAd,
        organ_sc: next.organSc,
        dna_layer: next.dnaLayer,
      })) {
        if (v) url.searchParams.set(k, v);
        else url.searchParams.delete(k);
      }
      history.replaceState(null, '', url);
      return next;
    });
    setLimit(pageSize);
  };

  const allTargets = useMemo<TargetRow[]>(() => {
    if (!data) return [];
    return Object.entries(data.gene_profiles).map(([entrez, prof]) => ({ entrez, ...prof }));
  }, [data]);

  const procNames = useMemo(
    () => new Map((data?.processes ?? []).map(p => [p.id, p.name])),
    [data],
  );

  const filtered = useMemo(() => {
    const term = filters.q.trim().toLowerCase();
    const out = allTargets.filter(row => {
      const clin = row.clinical;
      if (filters.longevitymap === 'significant' && !(row.longevitymap && row.longevitymap.significant > 0)) return false;
      if (filters.longevitymap === 'any' && !row.longevitymap) return false;
      if (filters.cellageEffect === 'genage_only') {
        if (!(row.genage_basis && !row.cellage_effect)) return false;
      } else if (filters.cellageEffect && row.cellage_effect !== filters.cellageEffect) {
        return false;
      }
      if (filters.nonCancerOnly && row.cellage_cancer !== 'No') return false;
      if (filters.expression === 'any' && !row.expression_signature) return false;
      if ((filters.expression === 'overexpressed' || filters.expression === 'underexpressed')
        && row.expression_signature?.direction !== filters.expression) return false;
      if (filters.senmayo === 'any' && !row.senmayo) return false;
      if ((filters.senmayo === 'Secreted' || filters.senmayo === 'Transmembrane' || filters.senmayo === 'Intracellular')
        && row.senmayo?.state !== filters.senmayo) return false;
      const ageDis = row.age_diseases ?? [];
      if (filters.disease === 'multi3' && ageDis.length < 3) return false;
      if (filters.disease === 'any' && !ageDis.length) return false;
      if (filters.disease && filters.disease !== 'multi3' && filters.disease !== 'any'
        && !ageDis.some(d => d.id === filters.disease)) return false;
      if (filters.process && !row.processes.includes(filters.process)) return false;
      if (filters.clinicalStage === 'approved' && clin?.max_clinical_stage !== 'APPROVAL') return false;
      if (filters.clinicalStage === 'clinical' && !((clin?.clinical_drug_count ?? 0) > 0)) return false;
      if (filters.clinicalStage === 'sm_tractable' && !clin?.sm_tractable) return false;
      if (filters.clinicalStage === 'ab_tractable' && !clin?.ab_tractable) return false;
      if (filters.clinicalStage === 'non_oncology_approved' && clin?.indication_scope !== 'non_oncology_approved') return false;
      if (filters.clinicalStage === 'non_oncology_clinical' && clin?.indication_scope !== 'non_oncology_approved' && clin?.indication_scope !== 'non_oncology_clinical') return false;
      if (filters.clinicalStage === 'oncology_only' && clin?.indication_scope !== 'oncology_only') return false;
      if (filters.nonEssentialOnly && clin?.is_essential !== false) return false;
      if (filters.noSafetyFlags && (clin?.safety_liability_count ?? 0) > 0) return false;
      if (filters.excludeCancerDrivers && clin?.is_cancer_driver) return false;
      if (filters.hasHqProbe && !(clin?.hq_probes?.length)) return false;
      if (filters.compartment === 'secreted' && !clin?.is_secreted) return false;
      if (filters.compartment === 'membrane' && !clin?.is_membrane) return false;
      if (filters.hasClinvar && (clin?.clinvar_count ?? 0) === 0) return false;
      if (filters.hasCausal && ((row.causal_out ?? 0) + (row.causal_in ?? 0)) === 0) return false;
      if (filters.hasSwitchpoint && (row.switchpoint_count ?? 0) === 0) return false;
      if (filters.hasChemical && (row.chemical_count ?? 0) === 0) return false;
      if (filters.hasDrugAge && !row.has_drugage) return false;
      const mko = row.mouse_ko;
      if (filters.mouseKo === 'any' && !mko) return false;
      if (filters.mouseKo === 'viable' && !(mko && !mko.developmental_lethal)) return false;
      if (filters.mouseKo === 'lethal' && !(mko && mko.developmental_lethal)) return false;
      if (filters.mouseKo === 'extended_lifespan' && !(mko && mko.lifespan_extended)) return false;
      if (filters.mouseKo === 'premature_aging' && !(mko && mko.premature_aging_or_short_life)) return false;
      if (filters.mouseKo === 'mortality_aging' && !(mko && mko.has_mortality_aging)) return false;
      const te = row.tissue_expression;
      if (filters.organ === 'organ_specific' || filters.organ === 'selective' || filters.organ === 'ubiquitous' || filters.organ === 'low_baseline') {
        if (!(te && te.breadth === filters.organ)) return false;
      } else if (filters.organ) {
        if (!(te && (te.enriched_organs.includes(filters.organ) || te.top_organ === filters.organ))) return false;
      }
      const pb = row.plasma_biomarker;
      if (filters.plasma === 'any' && !pb) return false;
      if (filters.plasma === 'age_associated' && !(pb && (pb.direction === 'increases' || pb.direction === 'decreases' || pb.direction === 'protage_only'))) return false;
      if (filters.plasma === 'increases' && pb?.direction !== 'increases') return false;
      if (filters.plasma === 'decreases' && pb?.direction !== 'decreases') return false;
      if (filters.plasma === 'organ_clock' && !pb?.organ_clock) return false;
      if (filters.plasma === 'protage' && !pb?.protage) return false;
      const mac = row.multi_ancestry_clock;
      if (filters.plasma === 'multi_ancestry_clock' && !(mac && (mac.in_organ_clock || mac.in_organismal_clock))) return false;
      const ct = row.clinical_trials;
      if (filters.trials === 'any' && !ct) return false;
      if (filters.trials === 'aging_specific' && !((ct?.aging_specific_trials ?? 0) > 0)) return false;
      if (filters.trials === 'active' && !((ct?.active_trials ?? 0) > 0)) return false;
      if (filters.trials === 'stopped' && !((ct?.stopped_trials ?? 0) > 0)) return false;
      if (filters.trials === 'safety_stopped' && !((ct?.safety_stopped ?? 0) > 0)) return false;
      if (filters.trials === 'efficacy_stopped' && !((ct?.efficacy_stopped ?? 0) > 0)) return false;
      const cg = row.causal_genetics;
      if (filters.causalGenetics === 'any' && !cg) return false;
      if (filters.causalGenetics === 'causal_mr' && cg?.tier !== 'causal_mr') return false;
      if (filters.causalGenetics === 'damaging_shift' && cg?.age_shift_role !== 'damaging_shift') return false;
      if (filters.causalGenetics === 'adaptive_shift' && cg?.age_shift_role !== 'adaptive_shift') return false;
      if (filters.causalGenetics === 'epigenetic_clock' && !(cg?.epigenetic_clocks?.length)) return false;
      if (filters.causalGenetics === 'proteomic_gwas' && cg?.proteomic_g2g_score == null) return false;
      if (filters.causalGenetics === 'exploratory_exwas' && cg?.exwas_p == null) return false;
      const dm = row.drug_moa;
      if (filters.moa === 'inhibitor' && !(dm && (dm.direction === 'inhibitor_only' || dm.direction === 'bidirectional'))) return false;
      if (filters.moa === 'agonist' && !(dm && (dm.direction === 'agonist_only' || dm.direction === 'bidirectional'))) return false;
      if (filters.moa === 'bidirectional' && dm?.direction !== 'bidirectional') return false;
      if (filters.moa === 'plasma_aligned' && !(dm && (dm.plasma_alignment === 'counter_aging' || dm.plasma_alignment === 'bidirectional_choice'))) return false;
      if (filters.moa === 'smr_aligned' && !(dm && (dm.smr_alignment === 'concordant' || dm.smr_alignment === 'bidirectional_choice'))) return false;
      const sc = row.single_cell;
      if (filters.singleCell === 'cell_type_specific' && sc?.breadth !== 'cell_type_specific') return false;
      if (filters.singleCell === 'lineage_enriched' && sc?.breadth !== 'cell_type_specific' && sc?.breadth !== 'lineage_enriched') return false;
      if (
        (filters.singleCell === 'immune' || filters.singleCell === 'stromal_fibroblast' || filters.singleCell === 'vascular'
          || filters.singleCell === 'neural' || filters.singleCell === 'cardiac_muscle' || filters.singleCell === 'metabolic_hepatic'
          || filters.singleCell === 'pulmonary' || filters.singleCell === 'renal' || filters.singleCell === 'stem_progenitor')
        && sc?.dominant_lineage !== filters.singleCell
      ) return false;
      if (filters.singleCell === 'low_cardio_neuro' && !(sc && (sc.cells.cardiomyocytes ?? 999) < 10 && (sc.cells.brain_neurons ?? 999) < 10)) return false;
      const st = row.structure;
      if (
        (filters.structure === 'well_ordered' || filters.structure === 'mixed_domain' || filters.structure === 'highly_disordered')
        && st?.structural_class !== filters.structure
      ) return false;
      if (filters.structure === 'has_pdb' && !(st && st.pdb_count > 0)) return false;
      if (
        (filters.structure === 'kinase' || filters.structure === 'receptor_channel' || filters.structure === 'enzyme'
          || filters.structure === 'transcription_chromatin' || filters.structure === 'secreted_ligand' || filters.structure === 'chaperone')
        && st?.protein_class !== filters.structure
      ) return false;
      if (filters.hasGendr && !row.gendr) return false;
      const tx = row.aging_transcriptomics;
      if (filters.transcriptomics === 'replicated_blood' && !tx?.blood_direction) return false;
      if (filters.transcriptomics === 'replicated_up' && tx?.blood_direction !== 'replicated_up') return false;
      if (filters.transcriptomics === 'replicated_down' && tx?.blood_direction !== 'replicated_down') return false;
      if (filters.transcriptomics === 'brain_aging' && !tx?.brain_direction) return false;
      if (filters.transcriptomics === 'gtex_multi_tissue' && !(tx && tx.gtex_age_tissue_count >= 3)) return false;
      if (filters.transcriptomics === 'heteroscedastic' && !tx?.age_heteroscedasticity) return false;
      if (filters.transcriptomics === 'plasma_discordant' && tx?.plasma_mrna_concordance !== 'discordant') return false;
      const ep = row.epigenetic_methylation;
      if (filters.methylation === 'any' && !ep) return false;
      if (filters.methylation === 'mortality_ewas' && !((ep?.mortality_cpgs ?? 0) > 0)) return false;
      if (filters.methylation === 'horvath_clock' && !((ep?.horvath_cpgs?.length ?? 0) > 0)) return false;
      if (filters.methylation === 'cage_clock' && !((ep?.cage_clock_count ?? 0) > 0)) return false;
      if (filters.methylation === 'linear_age' && !((ep?.linear_age_cpgs ?? 0) > 0)) return false;
      if (filters.methylation === 'hypermethylated' && ep?.linear_direction !== 'hypermethylated') return false;
      if (filters.methylation === 'hypomethylated' && ep?.linear_direction !== 'hypomethylated') return false;
      if (filters.methylation === 'nonlinear_age' && !((ep?.nonlinear_age_cpgs ?? 0) > 0)) return false;
      const ukb = row.ukb_pqtl;
      if (filters.pqtl === 'any' && !ukb) return false;
      if (filters.pqtl === 'cis_pqtl' && !ukb?.has_cis_pqtl) return false;
      if (filters.pqtl === 'gtex_coloc' && !((ukb?.gtex_coloc_count ?? 0) > 0)) return false;
      if (filters.pqtl === 'sex_dimorphic' && !ukb?.sex_dimorphic) return false;
      if (filters.pqtl === 'ukb_age_up' && ukb?.age_direction !== 'increases') return false;
      if (filters.pqtl === 'ukb_age_down' && ukb?.age_direction !== 'decreases') return false;
      const ps = row.perturbseq;
      if (filters.perturbseq === 'any' && !ps) return false;
      if (filters.perturbseq === 'rpe1_non_cancer' && !ps?.has_rpe1_non_cancer) return false;
      if (filters.perturbseq === 'strong_hit' && !ps?.strong_transcriptome_hit) return false;
      if (filters.perturbseq === 'sasp_suppressor' && !((ps?.senmayo_net_suppression ?? 0) > 0)) return false;
      if (filters.perturbseq === 'sasp_inducer' && !((ps?.senmayo_net_suppression ?? 0) < 0)) return false;
      if (filters.perturbseq === 'signor_validated' && !((ps?.signor_concordant ?? 0) > 0)) return false;
      const sp = row.senepy;
      if (filters.senepy === 'any' && !sp) return false;
      if (filters.senepy === 'universal' && !sp?.universal_human) return false;
      if (filters.senepy === 'hippocampus' && !sp?.hippocampus_senescent) return false;
      if (filters.senepy === 'multi_tissue' && !((sp?.tissue_count ?? 0) >= 2)) return false;
      const hiv = row.human_interventions;
      const mmMods = hiv?.metamex?.modalities ?? {};
      const mmRel = hiv?.metamex?.aging_relation ?? '';
      if (filters.interventions === 'metamex_tr' && !mmMods.tr) return false;
      if (filters.interventions === 'metamex_in' && !mmMods.in) return false;
      if (filters.interventions === 'reverses_muscle_aging' && !mmRel.includes('reversed_by_exercise')) return false;
      if (filters.interventions === 'mptr_oskm' && !hiv?.mptr_state) return false;
      const sic = row.sc_immune_clock;
      if (filters.scImmune === 'any' && !sic) return false;
      if (filters.scImmune === 'multi_lineage' && !((sic?.lineage_count ?? 0) >= 2)) return false;
      if (filters.scImmune === 'accelerates' && sic?.direction !== 'accelerates_immune_age') return false;
      if (filters.scImmune === 'youthful' && sic?.direction !== 'youthful_immune') return false;
      if (filters.scImmune === 'divergent' && sic?.direction !== 'lineage_divergent') return false;
      const aw = row.aging_wave;
      if (filters.agingWave === 'any' && !aw) return false;
      if (filters.agingWave === 'crest_44' && !aw?.crest_44) return false;
      if (filters.agingWave === 'crest_60' && !aw?.crest_60) return false;
      if (filters.agingWave === 'crest_44_only' && aw?.wave_class !== 'crest_44_only') return false;
      if (filters.agingWave === 'crest_60_only' && aw?.wave_class !== 'crest_60_only') return false;
      if (filters.agingWave === 'both_crests' && aw?.wave_class !== 'both_44_and_60') return false;
      if (filters.agingWave === 'rapid_rise_60' && aw?.trajectory_pattern !== 'rapid_rise_60') return false;
      if (filters.agingWave === 'rapid_drop_60' && aw?.trajectory_pattern !== 'rapid_drop_60') return false;
      const cp = row.centenarian_proteome;
      if (filters.centenarian === 'any' && !cp) return false;
      if (filters.centenarian === 'youth_preserved' && cp?.centenarian_class !== 'youth_preserved') return false;
      if (filters.centenarian === 'shared_geriatric_aging' && cp?.centenarian_class !== 'shared_geriatric_aging') return false;
      if (filters.centenarian === 'centenarian_extreme' && cp?.centenarian_class !== 'centenarian_extreme') return false;
      if (filters.centenarian === 'replicated_3sites' && !cp?.replicated_3sites) return false;
      const ch = row.chip;
      if (filters.chip === 'any' && !ch) return false;
      if (filters.chip === 'somatic_driver' && !((ch?.somatic_carriers ?? 0) > 0)) return false;
      if (filters.chip === 'germline_prioritized' && !(ch?.magma_gw_sig || ch?.st31_prioritized)) return false;
      const tg = row.telomere_genetics;
      if (filters.telomere === 'any' && !tg) return false;
      if (filters.telomere === 'causal_prioritized' && !tg?.causal_prioritized) return false;
      if (filters.telomere === 'rare_lof' && !(tg && (tg.rare_lof_sig === 'bonferroni' || tg.rare_lof_sig === 'nominal'))) return false;
      if (filters.telomere === 'cancer_lengthening' && tg?.pleiotropy_flag !== 'cancer_lengthening_risk') return false;
      if (filters.telomere === 'attrition_shortening' && tg?.pleiotropy_flag !== 'attrition_cad_fibrosis_risk') return false;
      const msc = row.muscle_sc;
      if (filters.muscleSc === 'any' && !msc) return false;
      if (filters.muscleSc === 'musc' && !msc?.musc_direction) return false;
      if (filters.muscleSc === 'myofibers' && !msc?.myofiber_direction) return false;
      if (filters.muscleSc === 'nmj' && !msc?.nmj_changed) return false;
      if (filters.muscleSc === 'stroma' || filters.muscleSc === 'vascular' || filters.muscleSc === 'immune') {
        const keyCap = filters.muscleSc.charAt(0).toUpperCase() + filters.muscleSc.slice(1);
        if (!msc?.compartments?.[keyCap]) return false;
      }
      const ss = row.sasp_secretome;
      if (filters.saspSecretome === 'any' && !ss) return false;
      if (filters.saspSecretome === 'core_sasp' && !ss?.core_sasp_3inducers) return false;
      if (filters.saspSecretome === 'exosome_up' && !ss?.exosome_up) return false;
      if (filters.saspSecretome === 'secreted_up' && !((ss?.n_up_conditions ?? 0) > 0)) return false;
      if (filters.saspSecretome === 'depleted' && ss?.sasp_class !== 'senescence_depleted') return false;
      const bs = row.brain_seaad;
      if (filters.brainSeaAd === 'any' && !bs) return false;
      if (filters.brainSeaAd === 'dual_enriched' && bs?.neuron_vulnerability !== 'dual_enriched') return false;
      if (filters.brainSeaAd === 'dual_depleted' && bs?.neuron_vulnerability !== 'dual_depleted') return false;
      if (filters.brainSeaAd === 'enriched' && bs?.neuron_vulnerability !== 'dual_enriched' && bs?.neuron_vulnerability !== 'sst_or_pvalb_enriched') return false;
      if (filters.brainSeaAd === 'depleted' && bs?.neuron_vulnerability !== 'dual_depleted' && bs?.neuron_vulnerability !== 'sst_or_pvalb_depleted') return false;
      if (filters.brainSeaAd === 'microglia_plaque' && !bs?.is_microglia_plaque) return false;
      if (filters.brainSeaAd === 'interferon_brain' && !bs?.is_interferon_brain) return false;
      if (filters.brainSeaAd === 'ad_gwas' && !bs?.is_ad_gwas) return false;
      if (filters.organSc) {
        const hs = row.heart_sc;
        const ads = row.adipose_sc;
        const sks = row.skin_sc;
        const scN = row.sc_organ_count ?? 0;
        const osc = filters.organSc;
        const matchOsc = (
          (osc === 'heart_any' && Boolean(hs))
          || (osc === 'heart_cardiomyocyte' && Boolean(hs?.cardiomyocyte_dir))
          || (osc === 'heart_fibroblast' && Boolean(hs?.fibroblast_dir))
          || (osc === 'heart_vascular' && Boolean(hs?.vascular_dir))
          || (osc === 'heart_atac' && Boolean(hs?.in_snatac_motif))
          || (osc === 'adipose_any' && Boolean(ads))
          || (osc === 'adipose_preadipocyte' && Boolean(ads?.preadipocyte_dir))
          || (osc === 'adipose_mature' && Boolean(ads?.adipocyte_dir))
          || (osc === 'adipose_stem' && Boolean(ads?.stem_dir))
          || (osc === 'adipose_vascular' && Boolean(ads?.vascular_dir))
          || (osc === 'skin_any' && Boolean(sks))
          || (osc === 'skin_reticular' && Boolean(sks?.reticular_dir))
          || (osc === 'skin_proinf' && Boolean(sks?.proinf_dir))
          || (osc === 'skin_papillary' && Boolean(sks?.papillary_dir))
          || (osc === 'skin_mesenchymal' && Boolean(sks?.mesenchymal_dir))
          || (osc === 'pan_organ_4plus' && scN >= 4)
          || (osc === 'pan_organ_5plus' && scN >= 5)
        );
        if (!matchOsc) return false;
      }
      if (filters.dnaLayer) {
        const da = row.dna_arch;
        const mt = row.mtdna_genetics;
        const stis = row.somatic_tissue;
        const trep = row.transient_reprogramming;
        const mevo = row.mammal_evolution;
        const dl = filters.dnaLayer;
        const matchDna = (
          (dl === 'single_aav' && da?.aav_fit === 'single_aav')
          || (dl === 'dna_repair' && Boolean(da?.is_dna_repair))
          || (dl === 'chromatin' && Boolean(da?.is_chromatin))
          || (dl === 'progeroid' && Boolean(da?.progeroid_syndromes?.length))
          || (dl === 'mtdna' && Boolean(mt || da?.is_mito_biogenesis))
          || (dl === 'somatic_stomach' && Boolean(stis))
          || (dl === 'sarkar_reprog' && Boolean(trep))
          || (dl === 'consensus_reprog' && Boolean(trep && row.human_interventions?.mptr_state))
          || (dl === 'mammal_constrained' && ['constrained_long_lived', 'dual_longevity_signal'].includes(mevo?.evolution_class ?? ''))
          || (dl === 'mammal_accelerated' && ['accelerated_long_lived', 'dual_longevity_signal'].includes(mevo?.evolution_class ?? ''))
        );
        if (!matchDna) return false;
      }
      if (!term) return true;
      return [
        row.symbol,
        row.entrez,
        row.genage_basis ?? '',
        ...(row.longevitymap?.populations ?? []),
        ...(clin?.clinvar_diseases ?? []),
        ...(clin?.top_drugs.map(d => d.name) ?? []),
        ...(row.age_diseases?.map(d => d.name) ?? []),
      ].some(val => val.toLowerCase().includes(term));
    });

    out.sort((a, b) => {
      if (filters.sort === 'clinical') {
        const aApp = a.clinical?.max_clinical_stage === 'APPROVAL' ? 1 : 0;
        const bApp = b.clinical?.max_clinical_stage === 'APPROVAL' ? 1 : 0;
        return (bApp - aApp)
          || ((b.clinical?.clinical_drug_count ?? 0) - (a.clinical?.clinical_drug_count ?? 0))
          || ((b.layer_count ?? 0) - (a.layer_count ?? 0))
          || a.symbol.localeCompare(b.symbol);
      }
      if (filters.sort === 'causal') {
        return ((b.causal_out ?? 0) - (a.causal_out ?? 0))
          || (((b.causal_out ?? 0) + (b.causal_in ?? 0)) - ((a.causal_out ?? 0) + (a.causal_in ?? 0)))
          || a.symbol.localeCompare(b.symbol);
      }
      if (filters.sort === 'longevitymap') {
        return ((b.longevitymap?.significant ?? 0) - (a.longevitymap?.significant ?? 0))
          || ((b.longevitymap?.studies ?? 0) - (a.longevitymap?.studies ?? 0))
          || a.symbol.localeCompare(b.symbol);
      }
      if (filters.sort === 'switchpoints') {
        return ((b.switchpoint_count ?? 0) - (a.switchpoint_count ?? 0))
          || (b.reaction_count - a.reaction_count)
          || a.symbol.localeCompare(b.symbol);
      }
      if (filters.sort === 'biogrid') {
        return (b.biogrid_partners - a.biogrid_partners)
          || ((b.layer_count ?? 0) - (a.layer_count ?? 0))
          || a.symbol.localeCompare(b.symbol);
      }
      if (filters.sort === 'symbol') return a.symbol.localeCompare(b.symbol);
      return ((b.layer_count ?? 0) - (a.layer_count ?? 0))
        || (((b.causal_out ?? 0) + (b.causal_in ?? 0)) - ((a.causal_out ?? 0) + (a.causal_in ?? 0)))
        || (b.biogrid_partners - a.biogrid_partners)
        || a.symbol.localeCompare(b.symbol);
    });
    return out;
  }, [allTargets, filters]);

  const selectedTarget = useMemo(
    () => (selectedId ? allTargets.find(t => t.id === selectedId) : undefined),
    [allTargets, selectedId],
  );

  const selectedStress = useMemo(() => {
    if (!data || !selectedTarget) return null;
    const res = computeTargetStressTest(data, selectedTarget.id, 'inhibit');
    return 'error' in res ? null : res;
  }, [data, selectedTarget]);

  const frontier = useMemo(() => {
    if (!data || viewMode !== 'frontier') return null;
    return computeDiscoveryFrontier(data, {
      track: 'all',
      minLines: frontierMinLines,
      maxFails: frontierMaxFails,
      limit: 30,
    });
  }, [data, viewMode, frontierMinLines, frontierMaxFails]);

  const switchView = (mode: 'browse' | 'frontier') => {
    setViewMode(mode);
    const url = new URL(location.href);
    if (mode === 'frontier') url.searchParams.set('view', 'frontier');
    else url.searchParams.delete('view');
    history.replaceState(null, '', url);
  };

  const exportFiltered = () => {
    const header = [
      'gene_symbol', 'ncbi_gene_id', 'layer_count', 'genage_basis', 'cellage_effect', 'cellage_cancer',
      'senescence_expression', 'longevitymap_significant', 'longevitymap_studies',
      'max_clinical_stage', 'clinical_drug_count', 'depmap_essential', 'safety_liabilities', 'clinvar_diseases',
      'signor_causal_out', 'signor_causal_in', 'biogrid_partners', 'switchpoint_count',
      'chemical_modulators', 'has_drugage_modulator', 'reactome_processes',
    ];
    const body = filtered.map(r => [
      r.symbol, r.entrez, r.layer_count ?? 0, r.genage_basis ?? '', r.cellage_effect ?? '', r.cellage_cancer ?? '',
      r.expression_signature?.direction ?? '', r.longevitymap?.significant ?? 0, r.longevitymap?.studies ?? 0,
      r.clinical?.max_clinical_stage ?? '', r.clinical?.clinical_drug_count ?? 0,
      r.clinical?.is_essential === true ? 'YES' : r.clinical?.is_essential === false ? 'NO' : '',
      r.clinical?.safety_liability_count ?? 0, r.clinical?.clinvar_diseases.join('|') ?? '',
      r.causal_out ?? 0, r.causal_in ?? 0, r.biogrid_partners, r.switchpoint_count ?? 0,
      r.chemical_count ?? 0, r.has_drugage ? 'YES' : 'NO',
      r.processes.map(pid => procNames.get(pid) ?? pid).join('|'),
    ]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-filtered-targets.tsv');
  };

  if (failed) {
    return <p role="alert">Unable to load HALO target profiles. <a href={sitePath('targets/')}>Retry</a></p>;
  }
  if (!data) {
    return <p role="status">Loading 1,060 human aging targets…</p>;
  }

  const cohortSymbols = filtered.slice(0, 60).map(r => r.symbol);
  const cohortIds = filtered.slice(0, 60).map(r => r.id);
  const disNames = new Map((data.age_diseases ?? []).map(d => [d.id, d.name]));

  const advancedCount = [
    filters.longevitymap,
    filters.cellageEffect,
    filters.expression,
    filters.senmayo,
    filters.nonEssentialOnly,
    filters.noSafetyFlags,
    filters.excludeCancerDrivers,
    filters.hasHqProbe,
    filters.compartment,
    filters.hasClinvar,
    filters.nonCancerOnly,
    filters.hasCausal,
    filters.hasSwitchpoint,
    filters.hasChemical,
    filters.hasDrugAge,
    filters.mouseKo,
    filters.organ,
    filters.plasma,
    filters.trials,
    filters.causalGenetics,
    filters.moa,
    filters.singleCell,
    filters.structure,
    filters.hasGendr,
    filters.transcriptomics,
    filters.methylation,
    filters.pqtl,
    filters.perturbseq,
    filters.senepy,
    filters.interventions,
    filters.scImmune,
    filters.agingWave,
    filters.centenarian,
    filters.chip,
    filters.telomere,
    filters.muscleSc,
    filters.saspSecretome,
    filters.brainSeaAd,
    filters.organSc,
    filters.dnaLayer,
  ].filter(Boolean).length;

  const activeChips: { key: string; label: string; clear: () => void }[] = [];
  if (filters.q.trim()) activeChips.push({ key: 'q', label: `Search: "${filters.q.trim()}"`, clear: () => update({ q: '' }) });
  if (filters.clinicalStage) activeChips.push({ key: 'clin', label: `Clinical: ${filters.clinicalStage.replace('_', ' ')}`, clear: () => update({ clinicalStage: '' }) });
  if (filters.disease) activeChips.push({ key: 'dis', label: `Disease: ${filters.disease === 'multi3' ? '3+ age diseases' : filters.disease === 'any' ? 'Any age disease' : (disNames.get(filters.disease) ?? filters.disease)}`, clear: () => update({ disease: '' }) });
  if (filters.process) activeChips.push({ key: 'proc', label: `Hallmark: ${procNames.get(filters.process) ?? filters.process}`, clear: () => update({ process: '' }) });
  if (filters.longevitymap) activeChips.push({ key: 'lm', label: `LongevityMap: ${filters.longevitymap}`, clear: () => update({ longevitymap: '' }) });
  if (filters.cellageEffect) activeChips.push({ key: 'ca', label: `CellAge: ${filters.cellageEffect.replace('_', ' ')}`, clear: () => update({ cellageEffect: '' }) });
  if (filters.expression) activeChips.push({ key: 'exp', label: `Expression: ${filters.expression}`, clear: () => update({ expression: '' }) });
  if (filters.senmayo) activeChips.push({ key: 'sm', label: `SenMayo: ${filters.senmayo}`, clear: () => update({ senmayo: '' }) });
  if (filters.nonEssentialOnly) activeChips.push({ key: 'ne', label: 'Non-essential (DepMap)', clear: () => update({ nonEssentialOnly: false }) });
  if (filters.noSafetyFlags) activeChips.push({ key: 'sf', label: 'Zero safety liabilities', clear: () => update({ noSafetyFlags: false }) });
  if (filters.excludeCancerDrivers) activeChips.push({ key: 'cd', label: 'Exclude cancer drivers', clear: () => update({ excludeCancerDrivers: false }) });
  if (filters.hasHqProbe) activeChips.push({ key: 'pr', label: 'Has wet-lab probe', clear: () => update({ hasHqProbe: false }) });
  if (filters.compartment) activeChips.push({ key: 'comp', label: `Compartment: ${filters.compartment}`, clear: () => update({ compartment: '' }) });
  if (filters.hasClinvar) activeChips.push({ key: 'cv', label: 'Has ClinVar condition', clear: () => update({ hasClinvar: false }) });
  if (filters.nonCancerOnly) activeChips.push({ key: 'nc', label: 'Non-cancer CellAge only', clear: () => update({ nonCancerOnly: false }) });
  if (filters.hasCausal) activeChips.push({ key: 'cau', label: 'Has SIGNOR causal links', clear: () => update({ hasCausal: false }) });
  if (filters.hasSwitchpoint) activeChips.push({ key: 'sw', label: 'In switchpoint reaction', clear: () => update({ hasSwitchpoint: false }) });
  if (filters.hasChemical) activeChips.push({ key: 'ch', label: 'Has SIGNOR chemical', clear: () => update({ hasChemical: false }) });
  if (filters.hasDrugAge) activeChips.push({ key: 'da', label: 'Has DrugAge compound', clear: () => update({ hasDrugAge: false }) });
  if (filters.mouseKo) activeChips.push({ key: 'mko', label: `Mouse KO: ${filters.mouseKo.replaceAll('_', ' ')}`, clear: () => update({ mouseKo: '' }) });
  if (filters.organ) activeChips.push({ key: 'org', label: `Human organ: ${filters.organ.replaceAll('_', ' ')}`, clear: () => update({ organ: '' }) });
  if (filters.plasma) activeChips.push({ key: 'pl', label: `Plasma biomarker: ${filters.plasma.replaceAll('_', ' ')}`, clear: () => update({ plasma: '' }) });
  if (filters.trials) activeChips.push({ key: 'tr', label: `Clinical trials: ${filters.trials.replaceAll('_', ' ')}`, clear: () => update({ trials: '' }) });
  if (filters.causalGenetics) activeChips.push({ key: 'cg', label: `Causal aging genetics: ${filters.causalGenetics.replaceAll('_', ' ')}`, clear: () => update({ causalGenetics: '' }) });
  if (filters.moa) activeChips.push({ key: 'moa', label: `Drug MoA: ${filters.moa.replaceAll('_', ' ')}`, clear: () => update({ moa: '' }) });
  if (filters.singleCell) activeChips.push({ key: 'sc', label: `Single-cell: ${filters.singleCell.replaceAll('_', ' ')}`, clear: () => update({ singleCell: '' }) });
  if (filters.structure) activeChips.push({ key: 'st', label: `3D structure: ${filters.structure.replaceAll('_', ' ')}`, clear: () => update({ structure: '' }) });
  if (filters.hasGendr) activeChips.push({ key: 'gd', label: 'GenDR dietary restriction (non-human)', clear: () => update({ hasGendr: false }) });
  if (filters.transcriptomics) activeChips.push({ key: 'tx', label: `Aging mRNA: ${filters.transcriptomics.replaceAll('_', ' ')}`, clear: () => update({ transcriptomics: '' }) });
  if (filters.methylation) activeChips.push({ key: 'ep', label: `DNA methylation: ${filters.methylation.replaceAll('_', ' ')}`, clear: () => update({ methylation: '' }) });
  if (filters.pqtl) activeChips.push({ key: 'pqtl', label: `UKB-PPP pQTL: ${filters.pqtl.replaceAll('_', ' ')}`, clear: () => update({ pqtl: '' }) });
  if (filters.perturbseq) activeChips.push({ key: 'ps', label: `CRISPRi Perturb-seq: ${filters.perturbseq.replaceAll('_', ' ')}`, clear: () => update({ perturbseq: '' }) });
  if (filters.senepy) activeChips.push({ key: 'sp', label: `SenePy 2025: ${filters.senepy.replaceAll('_', ' ')}`, clear: () => update({ senepy: '' }) });
  if (filters.interventions) activeChips.push({ key: 'iv', label: `Human interventions: ${filters.interventions.replaceAll('_', ' ')}`, clear: () => update({ interventions: '' }) });
  if (filters.scImmune) activeChips.push({ key: 'sic', label: `Single-cell immune clock: ${filters.scImmune.replaceAll('_', ' ')}`, clear: () => update({ scImmune: '' }) });
  if (filters.agingWave) activeChips.push({ key: 'aw', label: `Aging wave (Shen 2024): ${filters.agingWave.replaceAll('_', ' ')}`, clear: () => update({ agingWave: '' }) });
  if (filters.centenarian) activeChips.push({ key: 'cp', label: `Centenarians (SWISS100): ${filters.centenarian.replaceAll('_', ' ')}`, clear: () => update({ centenarian: '' }) });
  if (filters.chip) activeChips.push({ key: 'chip', label: `CHIP (Kar 2022): ${filters.chip.replaceAll('_', ' ')}`, clear: () => update({ chip: '' }) });
  if (filters.telomere) activeChips.push({ key: 'tg', label: `Telomere genetics (Codd 2021): ${filters.telomere.replaceAll('_', ' ')}`, clear: () => update({ telomere: '' }) });
  if (filters.muscleSc) activeChips.push({ key: 'msc', label: `Muscle single-cell (Kedlian 2024): ${filters.muscleSc.replaceAll('_', ' ')}`, clear: () => update({ muscleSc: '' }) });
  if (filters.saspSecretome) activeChips.push({ key: 'sasp', label: `SASP secretome (Basisty 2020): ${filters.saspSecretome.replaceAll('_', ' ')}`, clear: () => update({ saspSecretome: '' }) });
  if (filters.brainSeaAd) activeChips.push({ key: 'sea', label: `Brain neurons (SEA-AD 2024): ${filters.brainSeaAd.replaceAll('_', ' ')}`, clear: () => update({ brainSeaAd: '' }) });
  if (filters.organSc) activeChips.push({ key: 'osc', label: `Organ single-cell: ${filters.organSc.replaceAll('_', ' ')}`, clear: () => update({ organSc: '' }) });
  if (filters.dnaLayer) activeChips.push({ key: 'dna', label: `DNA layer: ${filters.dnaLayer.replaceAll('_', ' ')}`, clear: () => update({ dnaLayer: '' }) });

  return <div className="targets-shell">
    <div className="target-mode-tabs" role="tablist" aria-label="Target workbench mode">
      <button
        type="button"
        role="tab"
        aria-selected={viewMode === 'browse'}
        onClick={() => switchView('browse')}
      >
        Browse &amp; filter ({allTargets.length.toLocaleString('en-US')})
      </button>
      <button
        type="button"
        role="tab"
        aria-selected={viewMode === 'frontier'}
        onClick={() => switchView('frontier')}
      >
        Discovery frontier
      </button>
    </div>

    {viewMode === 'frontier' && frontier && (
      <section className="frontier-panel" aria-label="Human aging discovery frontier">
        <div className="frontier-kpis">
          <div className="fr-kpi">
            <span className="fr-kpi-val">{frontier.summary.repurpose_total}</span>
            <span className="fr-kpi-lbl">Track 1: Ready-to-trial repurposing</span>
          </div>
          <div className="fr-kpi">
            <span className="fr-kpi-val">{frontier.summary.novel_total}</span>
            <span className="fr-kpi-lbl">Track 2: Un-drugged novel-drug frontier</span>
          </div>
          <div className="fr-kpi">
            <span className="fr-kpi-val">{frontier.summary.hallmarks_needing_novel_drugs}/{frontier.summary.total_hallmarks}</span>
            <span className="fr-kpi-lbl">Hallmarks needing new drugs</span>
          </div>
        </div>

        <div className="frontier-controls">
          <label>Min human aging lines (of 12)
            <select value={frontierMinLines} onChange={e => setFrontierMinLines(Number(e.target.value))}>
              <option value={2}>2 or more lines</option>
              <option value={3}>3 or more lines</option>
              <option value={4}>4 or more lines</option>
            </select>
          </label>
          <label>Max Risk-Check fails
            <select value={frontierMaxFails} onChange={e => setFrontierMaxFails(Number(e.target.value))}>
              <option value={0}>0 fails (strict)</option>
              <option value={1}>Up to 1 fail</option>
            </select>
          </label>
          <div className="frontier-actions">
            <button
              type="button"
              onClick={() => downloadText(frontier.markdown, 'text/markdown;charset=utf-8', 'halo-discovery-frontier.md')}
            >
              Download frontier brief (.md)
            </button>
            <a className="fr-bridge-link" href={sitePath('organs/?view=balance')}>Optimal 2-drug regimens</a>
          </div>
        </div>

        <div className="frontier-section">
          <h2>Track 1: Ready-to-trial human repurposing ({frontier.summary.repurpose_total})</h2>
          <p className="fr-lead">Non-oncology approved or clinical targets backed by multiple independent human aging datasets with {frontierMaxFails === 0 ? 'zero' : `at most ${frontierMaxFails}`} Risk-Check fail.</p>
          {frontier.repurpose_ready.length > 0 ? (
            <div className="table-scroll">
              <table className="data-table frontier-table" aria-label="Track 1 ready-to-trial repurposing targets">
                <thead>
                  <tr>
                    <th scope="col">Target</th>
                    <th scope="col">Risk Check</th>
                    <th scope="col">Human aging evidence ({frontierMinLines}+ / 12)</th>
                    <th scope="col">Approved / clinical drugs</th>
                    <th scope="col">Liquid-biopsy PD biomarkers</th>
                    <th scope="col">Inspect</th>
                  </tr>
                </thead>
                <tbody>
                  {frontier.repurpose_ready.map(r => (
                    <tr key={r.id}>
                      <th scope="row">
                        <a href={entityPath(r.id, 'risk-check')}>{r.symbol}</a>
                        <small>{formatScopeLabel(r.indication_scope)}</small>
                      </th>
                      <td>
                        <span className={`td-stress-pill td-stress-${r.verdict}`}>
                          {r.verdict === 'ready' ? 'Ready' : r.verdict === 'caution' ? 'Caution' : 'High risk'}
                        </span>
                        <small>{r.risk_counts.fail} {r.risk_counts.fail === 1 ? 'fail' : 'fails'}, {r.risk_counts.caution} {r.risk_counts.caution === 1 ? 'caution' : 'cautions'}</small>
                      </td>
                      <td>
                        <strong>{r.evidence_count}/12</strong>
                        {r.sc_organ_count >= 4 ? <small>{r.sc_organ_count}/6 SC organs</small> : null}
                        <div className="fr-chips">
                          {r.evidence_lines.map(k => <span key={k} className="fr-chip" title={frontier.evidence_line_catalog[k]}>{k.replaceAll('_', ' ')}</span>)}
                        </div>
                      </td>
                      <td>
                        {r.top_drugs.length > 0 ? r.top_drugs.slice(0, 3).map((d, idx) => (
                          <span key={d.name}>
                            {idx > 0 && ', '}
                            <a href={sitePath(`organs/?view=balance&drug=${encodeURIComponent(d.name)}`)}>{d.name}</a>
                          </span>
                        )) : 'n/a'}
                      </td>
                      <td>{r.pd_biomarkers.length > 0 ? r.pd_biomarkers.slice(0, 2).join('; ') : 'n/a'}</td>
                      <td><button type="button" onClick={() => setSelectedId(r.id)}>Details</button></td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          ) : <p>No Track 1 targets meet these thresholds.</p>}
        </div>

        <div className="frontier-section">
          <h2>Track 2: Un-drugged novel-drug frontier ({frontier.summary.novel_total})</h2>
          <p className="fr-lead">Non-essential, non-cancer-driver targets with zero Open Targets safety liabilities where new medicines could unlock aging biology left untouched by repurposing.</p>
          {frontier.novel_frontier.length > 0 ? (
            <div className="table-scroll">
              <table className="data-table frontier-table" aria-label="Track 2 un-drugged novel-drug frontier targets">
                <thead>
                  <tr>
                    <th scope="col">Target</th>
                    <th scope="col">Risk Check</th>
                    <th scope="col">Human aging evidence ({frontierMinLines}+ / 12)</th>
                    <th scope="col">Recommended modality</th>
                    <th scope="col">AlphaFold v6 &amp; probes</th>
                    <th scope="col">Liquid-biopsy PD biomarkers</th>
                    <th scope="col">Inspect</th>
                  </tr>
                </thead>
                <tbody>
                  {frontier.novel_frontier.map(r => (
                    <tr key={r.id}>
                      <th scope="row">
                        <a href={entityPath(r.id, 'risk-check')}>{r.symbol}</a>
                        <small>{formatScopeLabel(r.indication_scope)}</small>
                      </th>
                      <td>
                        <span className={`td-stress-pill td-stress-${r.verdict}`}>
                          {r.verdict === 'ready' ? 'Ready' : r.verdict === 'caution' ? 'Caution' : 'High risk'}
                        </span>
                        <small>{r.risk_counts.fail} {r.risk_counts.fail === 1 ? 'fail' : 'fails'}, {r.risk_counts.caution} {r.risk_counts.caution === 1 ? 'caution' : 'cautions'}</small>
                      </td>
                      <td>
                        <strong>{r.evidence_count}/12</strong>
                        {r.sc_organ_count >= 4 ? <small>{r.sc_organ_count}/6 SC organs</small> : null}
                        <div className="fr-chips">
                          {r.evidence_lines.map(k => <span key={k} className="fr-chip" title={frontier.evidence_line_catalog[k]}>{k.replaceAll('_', ' ')}</span>)}
                        </div>
                      </td>
                      <td><span className="fr-mod-badge">{r.recommended_modality}</span></td>
                      <td>
                        {r.structural_class ? r.structural_class.replaceAll('_', ' ') : 'n/a'}
                        {r.mean_plddt != null ? <small>pLDDT {r.mean_plddt.toFixed(1)}, {r.pdb_count} PDB</small> : null}
                        {r.hq_probes.length > 0 ? <small>Probe: {r.hq_probes.join(', ')}</small> : null}
                      </td>
                      <td>{r.pd_biomarkers.length > 0 ? r.pd_biomarkers.slice(0, 2).join('; ') : 'n/a'}</td>
                      <td><button type="button" onClick={() => setSelectedId(r.id)}>Details</button></td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          ) : <p>No Track 2 targets meet these thresholds.</p>}
        </div>

        <div className="frontier-section">
          <h2>14-hallmark translational gap map</h2>
          <p className="fr-lead">Highlights which aging hallmarks already have ready-to-trial repurposing candidates versus where new drugs must be invented.</p>
          <div className="fr-gap-grid">
            {frontier.hallmark_gap_map.map(h => (
              <div key={h.id} className={h.novel_drug_needed ? 'fr-gap-card fr-gap-missing' : 'fr-gap-card'}>
                <div className="fr-gap-head">
                  <strong>{h.name}</strong>
                  <span className={h.novel_drug_needed ? 'stage-tag stage-caution' : 'stage-tag stage-approved'}>
                    {h.novel_drug_needed ? 'New drug needed' : 'Repurpose ready'}
                  </span>
                </div>
                <small>Track 1: {h.repurpose_ready} | Track 2: {h.novel_frontier} ({h.total_genes} atlas genes)</small>
              </div>
            ))}
          </div>
        </div>
      </section>
    )}

    {viewMode === 'browse' && <>
    <div className="target-filters" role="region" aria-label="Target filter criteria">
      <label>Search
        <input type="search" value={filters.q} placeholder="Gene, drug or disease..." onChange={e => { setPresetKey(''); update({ q: e.target.value }); }} />
      </label>
      <label>Preset view
        <select
          aria-label="Preset view"
          value={presetKey}
          onChange={e => {
            const val = e.target.value;
            setPresetKey(val);
            const hit = presets.find(p => p.label === val);
            update(hit ? { ...defaultFilters, ...hit.apply() } : defaultFilters);
          }}
        >
          <option value="">All targets ({allTargets.length})</option>
          {presets.map(p => <option key={p.label} value={p.label}>{p.label}</option>)}
        </select>
      </label>
      <label>Clinical stage
        <select value={filters.clinicalStage} onChange={e => { setPresetKey(''); update({ clinicalStage: e.target.value as FilterState['clinicalStage'] }); }}>
          <option value="">Any ({allTargets.length})</option>
          <option value="non_oncology_approved">Non-oncology approved / Ph4 ({allTargets.filter(r => r.clinical?.indication_scope === 'non_oncology_approved').length})</option>
          <option value="non_oncology_clinical">Any non-oncology clinical ({allTargets.filter(r => r.clinical?.indication_scope === 'non_oncology_approved' || r.clinical?.indication_scope === 'non_oncology_clinical').length})</option>
          <option value="approved">Approved drug ({allTargets.filter(r => r.clinical?.max_clinical_stage === 'APPROVAL').length})</option>
          <option value="clinical">Clinical-stage drug ({allTargets.filter(r => (r.clinical?.clinical_drug_count ?? 0) > 0).length})</option>
          <option value="oncology_only">Oncology-only caution ({allTargets.filter(r => r.clinical?.indication_scope === 'oncology_only').length})</option>
          <option value="sm_tractable">Small-molecule tractable ({allTargets.filter(r => r.clinical?.sm_tractable).length})</option>
          <option value="ab_tractable">Antibody tractable ({allTargets.filter(r => r.clinical?.ab_tractable).length})</option>
        </select>
      </label>
      <label>Disease
        <select value={filters.disease} onChange={e => { setPresetKey(''); update({ disease: e.target.value }); }}>
          <option value="">Any</option>
          <option value="multi3">3+ age diseases ({allTargets.filter(r => (r.age_disease_count ?? 0) >= 3).length})</option>
          <option value="any">Any of 12 diseases ({allTargets.filter(r => (r.age_disease_count ?? 0) > 0).length})</option>
          {(data.age_diseases ?? []).map(d => <option key={d.id} value={d.id}>{d.name} ({d.gene_count})</option>)}
        </select>
      </label>
      <label>Hallmark
        <select value={filters.process} onChange={e => { setPresetKey(''); update({ process: e.target.value }); }}>
          <option value="">All 14 hallmarks</option>
          {data.processes.map(p => <option key={p.id} value={p.id}>{p.name}</option>)}
        </select>
      </label>
      <label>Sort by
        <select value={filters.sort} onChange={e => update({ sort: e.target.value as SortKey })}>
          <option value="layers">Evidence layers</option>
          <option value="clinical">Clinical stage</option>
          <option value="causal">SIGNOR targets</option>
          <option value="longevitymap">LongevityMap studies</option>
          <option value="switchpoints">Switchpoint reactions</option>
          <option value="biogrid">BioGRID partners</option>
          <option value="symbol">Symbol (A to Z)</option>
        </select>
      </label>

      <details className="more-filters">
        <summary>
          More filters
          {advancedCount > 0 && <span className="adv-badge">{advancedCount} active</span>}
        </summary>
        <div className="more-filters-groups">
          <div className="mf-group">
            <h3 className="mf-group-title">Genetics, senescence &amp; DNA</h3>
            <div className="more-filters-grid">
          <label>Human genetics (LongevityMap)
            <select value={filters.longevitymap} onChange={e => update({ longevitymap: e.target.value as FilterState['longevitymap'] })}>
              <option value="">Any</option>
              <option value="significant">Significant human longevity study ({allTargets.filter(r => (r.longevitymap?.significant ?? 0) > 0).length})</option>
              <option value="any">Any LongevityMap study ({allTargets.filter(r => r.longevitymap).length})</option>
            </select>
          </label>
          <label>Senescence perturbation (CellAge)
            <select value={filters.cellageEffect} onChange={e => update({ cellageEffect: e.target.value as FilterState['cellageEffect'] })}>
              <option value="">Any</option>
              <option value="Induces">Induces senescence</option>
              <option value="Inhibits">Inhibits senescence</option>
              <option value="Unclear">Unclear effect</option>
              <option value="genage_only">GenAge only (no CellAge record)</option>
            </select>
          </label>
          <label>Senescence expression (CellSignatures)
            <select value={filters.expression} onChange={e => update({ expression: e.target.value as FilterState['expression'] })}>
              <option value="">Any</option>
              <option value="any">Differentially expressed ({allTargets.filter(r => r.expression_signature).length})</option>
              <option value="overexpressed">Overexpressed ({allTargets.filter(r => r.expression_signature?.direction === 'overexpressed').length})</option>
              <option value="underexpressed">Underexpressed ({allTargets.filter(r => r.expression_signature?.direction === 'underexpressed').length})</option>
            </select>
          </label>
          <label>In-vivo SASP signature (SenMayo)
            <select value={filters.senmayo} onChange={e => update({ senmayo: e.target.value as FilterState['senmayo'] })}>
              <option value="">Any</option>
              <option value="any">In SenMayo ({allTargets.filter(r => r.senmayo).length})</option>
              <option value="Secreted">Secreted SASP ({allTargets.filter(r => r.senmayo?.state === 'Secreted').length})</option>
              <option value="Transmembrane">Transmembrane ({allTargets.filter(r => r.senmayo?.state === 'Transmembrane').length})</option>
              <option value="Intracellular">Intracellular ({allTargets.filter(r => r.senmayo?.state === 'Intracellular').length})</option>
            </select>
          </label>
          <label>Mouse knockout model (IMPC/MGI, non-human)
            <select value={filters.mouseKo} onChange={e => update({ mouseKo: e.target.value as FilterState['mouseKo'] })}>
              <option value="">Any</option>
              <option value="viable">Viable adult KO ({allTargets.filter(r => r.mouse_ko && !r.mouse_ko.developmental_lethal).length})</option>
              <option value="lethal">Developmentally lethal KO ({allTargets.filter(r => r.mouse_ko?.developmental_lethal).length})</option>
              <option value="extended_lifespan">Extended lifespan KO ({allTargets.filter(r => r.mouse_ko?.lifespan_extended).length})</option>
              <option value="premature_aging">Premature aging / short life ({allTargets.filter(r => r.mouse_ko?.premature_aging_or_short_life).length})</option>
              <option value="mortality_aging">Any mortality/aging phenotype ({allTargets.filter(r => r.mouse_ko?.has_mortality_aging).length})</option>
              <option value="any">Any IMPC/MGI mouse KO ({allTargets.filter(r => r.mouse_ko).length})</option>
            </select>
          </label>
            </div>
          </div>
          <div className="mf-group">
            <h3 className="mf-group-title">Organs, plasma &amp; single-cell</h3>
            <div className="more-filters-grid">
          <label>Human organ expression (GTEx)
            <select value={filters.organ} onChange={e => update({ organ: e.target.value })}>
              <option value="">Any organ</option>
              <option value="organ_specific">Organ-specific (&lt;=3 organs, {allTargets.filter(r => r.tissue_expression?.breadth === 'organ_specific').length})</option>
              <option value="selective">Selective (4 to 7 organs, {allTargets.filter(r => r.tissue_expression?.breadth === 'selective').length})</option>
              <option value="brain">Brain / CNS enriched</option>
              <option value="heart">Heart enriched</option>
              <option value="vascular">Vascular enriched</option>
              <option value="lung">Lung enriched</option>
              <option value="liver">Liver enriched</option>
              <option value="kidney">Kidney enriched</option>
              <option value="muscle">Skeletal muscle enriched</option>
              <option value="adipose">Adipose enriched</option>
              <option value="immune">Blood / Immune enriched</option>
              <option value="skin">Skin enriched</option>
            </select>
          </label>
          <label>Human plasma aging biomarker (Oh / UKB)
            <select value={filters.plasma} onChange={e => update({ plasma: e.target.value as FilterState['plasma'] })}>
              <option value="">Any</option>
              <option value="age_associated">Age-associated in plasma ({allTargets.filter(r => r.plasma_biomarker && r.plasma_biomarker.direction !== 'invariant').length})</option>
              <option value="increases">Increases with age in plasma ({allTargets.filter(r => r.plasma_biomarker?.direction === 'increases').length})</option>
              <option value="decreases">Decreases with age in plasma ({allTargets.filter(r => r.plasma_biomarker?.direction === 'decreases').length})</option>
              <option value="organ_clock">Organ plasma aging clock ({allTargets.filter(r => r.plasma_biomarker?.organ_clock).length})</option>
              <option value="protage">UKB ProtAge mortality clock ({allTargets.filter(r => r.plasma_biomarker?.protage).length})</option>
              <option value="multi_ancestry_clock">Multi-ancestry organ/organismal clock (Wang 2026, {allTargets.filter(r => Boolean(r.multi_ancestry_clock?.in_organ_clock || r.multi_ancestry_clock?.in_organismal_clock)).length})</option>
              <option value="any">Any plasma-measured protein ({allTargets.filter(r => r.plasma_biomarker).length})</option>
            </select>
          </label>
            </div>
          </div>
          <div className="mf-group">
            <h3 className="mf-group-title">Clinical, trials &amp; structure</h3>
            <div className="more-filters-grid">
          <label>Aging clinical trials (ClinicalTrials.gov)
            <select value={filters.trials} onChange={e => update({ trials: e.target.value as FilterState['trials'] })}>
              <option value="">Any</option>
              <option value="aging_specific">Direct aging / frailty trials ({allTargets.filter(r => (r.clinical_trials?.aging_specific_trials ?? 0) > 0).length})</option>
              <option value="active">Active / recruiting trials ({allTargets.filter(r => (r.clinical_trials?.active_trials ?? 0) > 0).length})</option>
              <option value="stopped">Has terminated / withdrawn trial ({allTargets.filter(r => (r.clinical_trials?.stopped_trials ?? 0) > 0).length})</option>
              <option value="safety_stopped">Stopped for safety / toxicity ({allTargets.filter(r => (r.clinical_trials?.safety_stopped ?? 0) > 0).length})</option>
              <option value="efficacy_stopped">Stopped for lack of efficacy ({allTargets.filter(r => (r.clinical_trials?.efficacy_stopped ?? 0) > 0).length})</option>
              <option value="any">Any matched aging / age-disease trial ({allTargets.filter(r => r.clinical_trials).length})</option>
            </select>
          </label>
          <label>Human causal aging genetics (CC BY 4.0)
            <select value={filters.causalGenetics} onChange={e => update({ causalGenetics: e.target.value as FilterState['causalGenetics'] })}>
              <option value="">Any</option>
              <option value="causal_mr">SMR-HEIDI causal longevity MR ({allTargets.filter(r => r.causal_genetics?.tier === 'causal_mr').length})</option>
              <option value="damaging_shift">Damaging age-expression shift ({allTargets.filter(r => r.causal_genetics?.age_shift_role === 'damaging_shift').length})</option>
              <option value="adaptive_shift">Adaptive / protective age shift ({allTargets.filter(r => r.causal_genetics?.age_shift_role === 'adaptive_shift').length})</option>
              <option value="epigenetic_clock">Epigenetic clock GWAS / mQTL ({allTargets.filter(r => r.causal_genetics?.epigenetic_clocks?.length).length})</option>
              <option value="proteomic_gwas">UKB proteomic-age G2G ({allTargets.filter(r => r.causal_genetics?.proteomic_g2g_score != null).length})</option>
              <option value="exploratory_exwas">Exploratory UKB ExWAS p &lt; 0.05 ({allTargets.filter(r => r.causal_genetics?.exwas_p != null).length})</option>
              <option value="any">Any human causal aging genetics ({allTargets.filter(r => r.causal_genetics).length})</option>
            </select>
          </label>
          <label>Clinical drug MoA &amp; direction (ChEMBL)
            <select value={filters.moa} onChange={e => update({ moa: e.target.value as FilterState['moa'] })}>
              <option value="">Any</option>
              <option value="inhibitor">Has clinical inhibitor / antagonist ({allTargets.filter(r => r.drug_moa?.direction === 'inhibitor_only' || r.drug_moa?.direction === 'bidirectional').length})</option>
              <option value="agonist">Has clinical agonist / activator ({allTargets.filter(r => r.drug_moa?.direction === 'agonist_only' || r.drug_moa?.direction === 'bidirectional').length})</option>
              <option value="bidirectional">Bidirectional (both inhibitor and agonist, {allTargets.filter(r => r.drug_moa?.direction === 'bidirectional').length})</option>
              <option value="plasma_aligned">Counter-aging vs human plasma trajectory ({allTargets.filter(r => r.drug_moa?.plasma_alignment === 'counter_aging' || r.drug_moa?.plasma_alignment === 'bidirectional_choice').length})</option>
              <option value="smr_aligned">Concordant with Timmers 2020 SMR ({allTargets.filter(r => r.drug_moa?.smr_alignment === 'concordant' || r.drug_moa?.smr_alignment === 'bidirectional_choice').length})</option>
            </select>
          </label>
          <label>Human single-cell specificity (HPA 26.0)
            <select value={filters.singleCell} onChange={e => update({ singleCell: e.target.value as FilterState['singleCell'] })}>
              <option value="">Any cell type</option>
              <option value="cell_type_specific">Cell-type specific (Tau &gt;= 0.85, {allTargets.filter(r => r.single_cell?.breadth === 'cell_type_specific').length})</option>
              <option value="lineage_enriched">Lineage-enriched or specific (Tau &gt;= 0.65, {allTargets.filter(r => r.single_cell?.breadth === 'cell_type_specific' || r.single_cell?.breadth === 'lineage_enriched').length})</option>
              <option value="low_cardio_neuro">Low cardiomyocyte &amp; neuron baseline (&lt;10 nCPM, {allTargets.filter(r => r.single_cell && (r.single_cell.cells.cardiomyocytes ?? 999) < 10 && (r.single_cell.cells.brain_neurons ?? 999) < 10).length})</option>
              <option value="immune">Immune / inflammaging lineage ({allTargets.filter(r => r.single_cell?.dominant_lineage === 'immune').length})</option>
              <option value="stromal_fibroblast">Stromal / fibroblast lineage ({allTargets.filter(r => r.single_cell?.dominant_lineage === 'stromal_fibroblast').length})</option>
              <option value="vascular">Vascular / endothelial lineage ({allTargets.filter(r => r.single_cell?.dominant_lineage === 'vascular').length})</option>
              <option value="neural">Neural / CNS lineage ({allTargets.filter(r => r.single_cell?.dominant_lineage === 'neural').length})</option>
              <option value="cardiac_muscle">Cardiac / muscle lineage ({allTargets.filter(r => r.single_cell?.dominant_lineage === 'cardiac_muscle').length})</option>
              <option value="metabolic_hepatic">Hepatic / metabolic lineage ({allTargets.filter(r => r.single_cell?.dominant_lineage === 'metabolic_hepatic').length})</option>
              <option value="stem_progenitor">Stem / progenitor lineage ({allTargets.filter(r => r.single_cell?.dominant_lineage === 'stem_progenitor').length})</option>
            </select>
          </label>
          <label>3D structure &amp; family (AlphaFold v6 / UniProt)
            <select value={filters.structure} onChange={e => update({ structure: e.target.value as FilterState['structure'] })}>
              <option value="">Any structure</option>
              <option value="well_ordered">Well-ordered (pLDDT &gt;= 75, &lt;25% disord., {allTargets.filter(r => r.structure?.structural_class === 'well_ordered').length})</option>
              <option value="mixed_domain">Mixed order/disorder ({allTargets.filter(r => r.structure?.structural_class === 'mixed_domain').length})</option>
              <option value="highly_disordered">Highly disordered (&gt;=50% or pLDDT &lt; 60, {allTargets.filter(r => r.structure?.structural_class === 'highly_disordered').length})</option>
              <option value="has_pdb">Has experimental PDB structure ({allTargets.filter(r => (r.structure?.pdb_count ?? 0) > 0).length})</option>
              <option value="kinase">Kinase ({allTargets.filter(r => r.structure?.protein_class === 'kinase').length})</option>
              <option value="receptor_channel">Receptor / channel ({allTargets.filter(r => r.structure?.protein_class === 'receptor_channel').length})</option>
              <option value="enzyme">Enzyme ({allTargets.filter(r => r.structure?.protein_class === 'enzyme').length})</option>
              <option value="transcription_chromatin">Transcription / chromatin ({allTargets.filter(r => r.structure?.protein_class === 'transcription_chromatin').length})</option>
              <option value="secreted_ligand">Secreted ligand ({allTargets.filter(r => r.structure?.protein_class === 'secreted_ligand').length})</option>
            </select>
          </label>
            </div>
          </div>
          <div className="mf-group">
            <h3 className="mf-group-title">Clocks, cohorts &amp; DNA</h3>
            <div className="more-filters-grid">
          <label>Human aging mRNA (Peters 2015 + GTEx V8)
            <select value={filters.transcriptomics} onChange={e => update({ transcriptomics: e.target.value as FilterState['transcriptomics'] })}>
              <option value="">Any aging mRNA</option>
              <option value="replicated_blood">Blood replicated (N=14,983, {allTargets.filter(r => Boolean(r.aging_transcriptomics?.blood_direction)).length})</option>
              <option value="replicated_up">Blood mRNA increases with age ({allTargets.filter(r => r.aging_transcriptomics?.blood_direction === 'replicated_up').length})</option>
              <option value="replicated_down">Blood mRNA decreases with age ({allTargets.filter(r => r.aging_transcriptomics?.blood_direction === 'replicated_down').length})</option>
              <option value="brain_aging">Brain aging replicated (cerebellum / cortex, {allTargets.filter(r => Boolean(r.aging_transcriptomics?.brain_direction)).length})</option>
              <option value="gtex_multi_tissue">GTEx V8 multi-tissue age variance (3+ tissues, {allTargets.filter(r => (r.aging_transcriptomics?.gtex_age_tissue_count ?? 0) >= 3).length})</option>
              <option value="heteroscedastic">Age-heteroscedastic (variance drift, {allTargets.filter(r => Boolean(r.aging_transcriptomics?.age_heteroscedasticity)).length})</option>
              <option value="plasma_discordant">Blood mRNA vs plasma protein discordant ({allTargets.filter(r => r.aging_transcriptomics?.plasma_mrna_concordance === 'discordant').length})</option>
            </select>
          </label>
          <label>DNA methylation clocks &amp; EWAS (Bernabeu 2023 + Horvath)
            <select value={filters.methylation} onChange={e => update({ methylation: e.target.value as FilterState['methylation'] })}>
              <option value="">Any methylation status</option>
              <option value="any">Any aging/mortality CpG ({allTargets.filter(r => Boolean(r.epigenetic_methylation)).length})</option>
              <option value="mortality_ewas">All-cause mortality EWAS CpG (N=18,413, {allTargets.filter(r => (r.epigenetic_methylation?.mortality_cpgs ?? 0) > 0).length})</option>
              <option value="horvath_clock">Horvath 2013 pan-tissue 353-CpG clock ({allTargets.filter(r => (r.epigenetic_methylation?.horvath_cpgs.length ?? 0) > 0).length})</option>
              <option value="cage_clock">Bernabeu cAge clock CpG ({allTargets.filter(r => (r.epigenetic_methylation?.cage_clock_count ?? 0) > 0).length})</option>
              <option value="linear_age">Linear age EWAS (p &lt; 3.6e-8, {allTargets.filter(r => (r.epigenetic_methylation?.linear_age_cpgs ?? 0) > 0).length})</option>
              <option value="hypermethylated">Hypermethylated with age ({allTargets.filter(r => r.epigenetic_methylation?.linear_direction === 'hypermethylated').length})</option>
              <option value="hypomethylated">Hypomethylated with age ({allTargets.filter(r => r.epigenetic_methylation?.linear_direction === 'hypomethylated').length})</option>
              <option value="nonlinear_age">Non-linear CpG^2 age drift ({allTargets.filter(r => (r.epigenetic_methylation?.nonlinear_age_cpgs ?? 0) > 0).length})</option>
            </select>
          </label>
          <label>UKB-PPP proteomics &amp; cis-pQTLs (N=54,219, Sun 2023)
            <select value={filters.pqtl} onChange={e => update({ pqtl: e.target.value as FilterState['pqtl'] })}>
              <option value="">Any UKB-PPP status</option>
              <option value="any">Assayed on Olink 3072 ({allTargets.filter(r => Boolean(r.ukb_pqtl)).length})</option>
              <option value="cis_pqtl">Primary cis-pQTL MR instrument ({allTargets.filter(r => Boolean(r.ukb_pqtl?.has_cis_pqtl)).length})</option>
              <option value="gtex_coloc">GTEx eQTL colocalized PP.H4 &gt;= 0.8 ({allTargets.filter(r => (r.ukb_pqtl?.gtex_coloc_count ?? 0) > 0).length})</option>
              <option value="sex_dimorphic">Human Age*Sex dimorphic aging ({allTargets.filter(r => Boolean(r.ukb_pqtl?.sex_dimorphic)).length})</option>
              <option value="ukb_age_up">UKB plasma increases with age ({allTargets.filter(r => r.ukb_pqtl?.age_direction === 'increases').length})</option>
              <option value="ukb_age_down">UKB plasma decreases with age ({allTargets.filter(r => r.ukb_pqtl?.age_direction === 'decreases').length})</option>
            </select>
          </label>
          <label>Human CRISPRi Perturb-seq (Replogle 2022)
            <select value={filters.perturbseq} onChange={e => update({ perturbseq: e.target.value as FilterState['perturbseq'] })}>
              <option value="">Any Perturb-seq status</option>
              <option value="any">Assayed in RPE1 / K562 ({allTargets.filter(r => Boolean(r.perturbseq)).length})</option>
              <option value="rpe1_non_cancer">Diploid non-cancer RPE1 ({allTargets.filter(r => Boolean(r.perturbseq?.has_rpe1_non_cancer)).length})</option>
              <option value="strong_hit">Strong transcriptome hit (p &lt; 0.01, 10+ DE, {allTargets.filter(r => Boolean(r.perturbseq?.strong_transcriptome_hit)).length})</option>
              <option value="sasp_suppressor">Knockdown suppresses SenMayo SASP ({allTargets.filter(r => (r.perturbseq?.senmayo_net_suppression ?? 0) > 0).length})</option>
              <option value="sasp_inducer">Knockdown induces SenMayo SASP ({allTargets.filter(r => (r.perturbseq?.senmayo_net_suppression ?? 0) < 0).length})</option>
              <option value="signor_validated">1-hop SIGNOR concordant knockdown ({allTargets.filter(r => (r.perturbseq?.signor_concordant ?? 0) > 0).length})</option>
            </select>
          </label>
          <label>In-vivo single-cell senescence (SenePy 2025)
            <select value={filters.senepy} onChange={e => update({ senepy: e.target.value as FilterState['senepy'] })}>
              <option value="">Any SenePy status</option>
              <option value="any">In primary human senescent cells ({allTargets.filter(r => Boolean(r.senepy)).length})</option>
              <option value="universal">Universal Human SenePy ({allTargets.filter(r => Boolean(r.senepy?.universal_human)).length})</option>
              <option value="hippocampus">Human hippocampus senescent ({allTargets.filter(r => Boolean(r.senepy?.hippocampus_senescent)).length})</option>
              <option value="multi_tissue">Multi-tissue (2+ human organs, {allTargets.filter(r => (r.senepy?.tissue_count ?? 0) >= 2).length})</option>
            </select>
          </label>
          <label>Human interventions (MetaMEx &amp; OSKM)
            <select value={filters.interventions} onChange={e => update({ interventions: e.target.value as FilterState['interventions'] })}>
              <option value="">Any human intervention</option>
              <option value="metamex_tr">Resistance training modulated ({allTargets.filter(r => Boolean(r.human_interventions?.metamex?.modalities?.tr)).length})</option>
              <option value="metamex_in">Physical inactivity / bed rest ({allTargets.filter(r => Boolean(r.human_interventions?.metamex?.modalities?.in)).length})</option>
              <option value="reverses_muscle_aging">Exercise reverses GTEx muscle aging ({allTargets.filter(r => (r.human_interventions?.metamex?.aging_relation ?? '').includes('reversed_by_exercise')).length})</option>
              <option value="mptr_oskm">Gill 2022 OSKM reprogramming ({allTargets.filter(r => Boolean(r.human_interventions?.mptr_state)).length})</option>
            </select>
          </label>
          <label>Single-cell immune clocks (Li 2025)
            <select value={filters.scImmune} onChange={e => update({ scImmune: e.target.value as FilterState['scImmune'] })}>
              <option value="">Any immune clock status</option>
              <option value="any">In 5-lineage human immune clocks ({allTargets.filter(r => Boolean(r.sc_immune_clock)).length})</option>
              <option value="multi_lineage">Multi-lineage (2+ immune cell types, {allTargets.filter(r => (r.sc_immune_clock?.lineage_count ?? 0) >= 2).length})</option>
              <option value="accelerates">Age-accelerating immune weight ({allTargets.filter(r => r.sc_immune_clock?.direction === 'accelerates_immune_age').length})</option>
              <option value="youthful">Youthful immune weight ({allTargets.filter(r => r.sc_immune_clock?.direction === 'youthful_immune').length})</option>
              <option value="divergent">Lineage-divergent across cell types ({allTargets.filter(r => r.sc_immune_clock?.direction === 'lineage_divergent').length})</option>
            </select>
          </label>
          <label>Nonlinear aging waves (Shen 2024)
            <select value={filters.agingWave} onChange={e => update({ agingWave: e.target.value as FilterState['agingWave'] })}>
              <option value="">Any aging wave</option>
              <option value="any">In Shen 2024 waves / clusters ({allTargets.filter(r => Boolean(r.aging_wave)).length})</option>
              <option value="crest_44">Age ~44 mid-life Crest 1 ({allTargets.filter(r => Boolean(r.aging_wave?.crest_44)).length})</option>
              <option value="crest_60">Age ~60 late-life Crest 2 ({allTargets.filter(r => Boolean(r.aging_wave?.crest_60)).length})</option>
              <option value="crest_44_only">Age ~44 only ({allTargets.filter(r => r.aging_wave?.wave_class === 'crest_44_only').length})</option>
              <option value="crest_60_only">Age ~60 only ({allTargets.filter(r => r.aging_wave?.wave_class === 'crest_60_only').length})</option>
              <option value="both_crests">Both Age ~44 &amp; ~60 ({allTargets.filter(r => r.aging_wave?.wave_class === 'both_44_and_60').length})</option>
              <option value="rapid_rise_60">Rapid rise after age 60 (Clusters 2 &amp; 5, {allTargets.filter(r => r.aging_wave?.trajectory_pattern === 'rapid_rise_60').length})</option>
              <option value="rapid_drop_60">Rapid drop after age 60 (Cluster 4, {allTargets.filter(r => r.aging_wave?.trajectory_pattern === 'rapid_drop_60').length})</option>
            </select>
          </label>
          <label>Centenarian plasma (SWISS100)
            <select value={filters.centenarian} onChange={e => update({ centenarian: e.target.value as FilterState['centenarian'] })}>
              <option value="">Any centenarian status</option>
              <option value="any">Quantified in SWISS100 ({allTargets.filter(r => Boolean(r.centenarian_proteome)).length})</option>
              <option value="youth_preserved">Youth-preserved in 100+y centenarians ({allTargets.filter(r => r.centenarian_proteome?.centenarian_class === 'youth_preserved').length})</option>
              <option value="shared_geriatric_aging">Shared geriatric aging ({allTargets.filter(r => r.centenarian_proteome?.centenarian_class === 'shared_geriatric_aging').length})</option>
              <option value="centenarian_extreme">Centenarian-extreme shift ({allTargets.filter(r => r.centenarian_proteome?.centenarian_class === 'centenarian_extreme').length})</option>
              <option value="replicated_3sites">Replicated across 3 Swiss sites ({allTargets.filter(r => Boolean(r.centenarian_proteome?.replicated_3sites)).length})</option>
            </select>
          </label>
          <label>Clonal hematopoiesis (CHIP, Kar 2022)
            <select value={filters.chip} onChange={e => update({ chip: e.target.value as FilterState['chip'] })}>
              <option value="">Any CHIP status</option>
              <option value="any">In Kar 2022 CHIP dataset ({allTargets.filter(r => Boolean(r.chip)).length})</option>
              <option value="somatic_driver">Somatic CHIP driver ({allTargets.filter(r => (r.chip?.somatic_carriers ?? 0) > 0).length})</option>
              <option value="germline_prioritized">Prioritized germline CHIP locus ({allTargets.filter(r => Boolean(r.chip?.magma_gw_sig || r.chip?.st31_prioritized)).length})</option>
            </select>
          </label>
          <label>Telomere genetics (Codd 2021 N=472k)
            <select value={filters.telomere} onChange={e => update({ telomere: e.target.value as FilterState['telomere'] })}>
              <option value="">Any telomere status</option>
              <option value="any">In Codd 2021 LTL dataset ({allTargets.filter(r => Boolean(r.telomere_genetics)).length})</option>
              <option value="causal_prioritized">Fine-mapped causal LTL locus ({allTargets.filter(r => Boolean(r.telomere_genetics?.causal_prioritized)).length})</option>
              <option value="rare_lof">Rare-LoF burden p &lt; 0.05 ({allTargets.filter(r => r.telomere_genetics?.rare_lof_sig === 'bonferroni' || r.telomere_genetics?.rare_lof_sig === 'nominal').length})</option>
              <option value="cancer_lengthening">Cancer-lengthening risk ({allTargets.filter(r => r.telomere_genetics?.pleiotropy_flag === 'cancer_lengthening_risk').length})</option>
              <option value="attrition_shortening">Attrition / CAD shortening risk ({allTargets.filter(r => r.telomere_genetics?.pleiotropy_flag === 'attrition_cad_fibrosis_risk').length})</option>
            </select>
          </label>
          <label>Skeletal muscle single-cell (Kedlian 2024)
            <select value={filters.muscleSc} onChange={e => update({ muscleSc: e.target.value as FilterState['muscleSc'] })}>
              <option value="">Any muscle sc/snRNA status</option>
              <option value="any">Any muscle aging cell type ({allTargets.filter(r => Boolean(r.muscle_sc)).length})</option>
              <option value="musc">MuSC muscle stem cells ({allTargets.filter(r => Boolean(r.muscle_sc?.musc_direction)).length})</option>
              <option value="myofibers">Skeletal myofibers ({allTargets.filter(r => Boolean(r.muscle_sc?.myofiber_direction)).length})</option>
              <option value="nmj">NMJ / MTJ / Schwann cells ({allTargets.filter(r => Boolean(r.muscle_sc?.nmj_changed)).length})</option>
              <option value="stroma">Stroma / fibroblast ({allTargets.filter(r => Boolean(r.muscle_sc?.compartments?.Stroma)).length})</option>
              <option value="vascular">Vascular / endothelial ({allTargets.filter(r => Boolean(r.muscle_sc?.compartments?.Vascular)).length})</option>
              <option value="immune">Muscle-resident immune ({allTargets.filter(r => Boolean(r.muscle_sc?.compartments?.Immune)).length})</option>
            </select>
          </label>
          <label>Secreted SASP proteome (Basisty 2020)
            <select value={filters.saspSecretome} onChange={e => update({ saspSecretome: e.target.value as FilterState['saspSecretome'] })}>
              <option value="">Any SASP secretome status</option>
              <option value="any">Detected in SASP Atlas ({allTargets.filter(r => Boolean(r.sasp_secretome)).length})</option>
              <option value="core_sasp">Core SASP (all 3 inducers, {allTargets.filter(r => Boolean(r.sasp_secretome?.core_sasp_3inducers)).length})</option>
              <option value="exosome_up">Exosome SASP cargo up ({allTargets.filter(r => Boolean(r.sasp_secretome?.exosome_up)).length})</option>
              <option value="secreted_up">Secreted up in 1+ condition ({allTargets.filter(r => (r.sasp_secretome?.n_up_conditions ?? 0) > 0).length})</option>
              <option value="depleted">Senescence-depleted ({allTargets.filter(r => r.sasp_secretome?.sasp_class === 'senescence_depleted').length})</option>
            </select>
          </label>
          <label>Brain aging neurons (SEA-AD 2024)
            <select value={filters.brainSeaAd} onChange={e => update({ brainSeaAd: e.target.value as FilterState['brainSeaAd'] })}>
              <option value="">Any SEA-AD brain status</option>
              <option value="any">In SEA-AD cortical atlas ({allTargets.filter(r => Boolean(r.brain_seaad)).length})</option>
              <option value="dual_enriched">Dual Sst+Pvalb enriched ({allTargets.filter(r => r.brain_seaad?.neuron_vulnerability === 'dual_enriched').length})</option>
              <option value="dual_depleted">Dual Sst+Pvalb depleted ({allTargets.filter(r => r.brain_seaad?.neuron_vulnerability === 'dual_depleted').length})</option>
              <option value="microglia_plaque">Microglia plaque-induced ({allTargets.filter(r => Boolean(r.brain_seaad?.is_microglia_plaque)).length})</option>
              <option value="interferon_brain">Interferon-stimulated brain ({allTargets.filter(r => Boolean(r.brain_seaad?.is_interferon_brain)).length})</option>
              <option value="ad_gwas">AD GWAS module ({allTargets.filter(r => Boolean(r.brain_seaad?.is_ad_gwas)).length})</option>
            </select>
          </label>
          <label>Organ single-cell aging
            <select aria-label="Organ single-cell aging" value={filters.organSc} onChange={e => update({ organSc: e.target.value as FilterState['organSc'] })}>
              <option value="">Any organ single-cell atlas</option>
              <optgroup label="Pan-organ convergence (6 organs)">
                <option value="pan_organ_4plus">4+ of 6 human organs ({allTargets.filter(r => (r.sc_organ_count ?? 0) >= 4).length})</option>
                <option value="pan_organ_5plus">5+ of 6 human organs ({allTargets.filter(r => (r.sc_organ_count ?? 0) >= 5).length})</option>
              </optgroup>
              <optgroup label="Heart snRNA + snATAC (Read 2024)">
                <option value="heart_any">Any heart cell type ({allTargets.filter(r => Boolean(r.heart_sc)).length})</option>
                <option value="heart_cardiomyocyte">Cardiomyocytes ({allTargets.filter(r => Boolean(r.heart_sc?.cardiomyocyte_dir)).length})</option>
                <option value="heart_fibroblast">Cardiac fibroblasts ({allTargets.filter(r => Boolean(r.heart_sc?.fibroblast_dir)).length})</option>
                <option value="heart_vascular">Cardiac endothelium/mural ({allTargets.filter(r => Boolean(r.heart_sc?.vascular_dir)).length})</option>
                <option value="heart_atac">snATAC age TF motifs ({allTargets.filter(r => Boolean(r.heart_sc?.in_snatac_motif)).length})</option>
              </optgroup>
              <optgroup label="Adipose snRNA (Whytock 2024)">
                <option value="adipose_any">Any adipose cluster ({allTargets.filter(r => Boolean(r.adipose_sc)).length})</option>
                <option value="adipose_preadipocyte">Pre-adipocytes ({allTargets.filter(r => Boolean(r.adipose_sc?.preadipocyte_dir)).length})</option>
                <option value="adipose_mature">Mature adipocytes ({allTargets.filter(r => Boolean(r.adipose_sc?.adipocyte_dir)).length})</option>
                <option value="adipose_stem">Adipose stem cells ({allTargets.filter(r => Boolean(r.adipose_sc?.stem_dir)).length})</option>
                <option value="adipose_vascular">Adipose vascular ({allTargets.filter(r => Boolean(r.adipose_sc?.vascular_dir)).length})</option>
              </optgroup>
              <optgroup label="Skin fibroblasts scRNA (Sole-Boldo 2020)">
                <option value="skin_any">Any dermal fibroblast ({allTargets.filter(r => Boolean(r.skin_sc)).length})</option>
                <option value="skin_reticular">Secretory-reticular ({allTargets.filter(r => Boolean(r.skin_sc?.reticular_dir)).length})</option>
                <option value="skin_proinf">Pro-inflammatory ({allTargets.filter(r => Boolean(r.skin_sc?.proinf_dir)).length})</option>
                <option value="skin_papillary">Secretory-papillary ({allTargets.filter(r => Boolean(r.skin_sc?.papillary_dir)).length})</option>
                <option value="skin_mesenchymal">Mesenchymal ({allTargets.filter(r => Boolean(r.skin_sc?.mesenchymal_dir)).length})</option>
              </optgroup>
            </select>
          </label>
          <label>DNA &amp; genome layers
            <select aria-label="DNA and genome layers" value={filters.dnaLayer} onChange={e => update({ dnaLayer: e.target.value as FilterState['dnaLayer'] })}>
              <option value="">Any DNA / genome layer</option>
              <option value="single_aav">Fits one AAV vector &lt;=3.3 kb ({allTargets.filter(r => r.dna_arch?.aav_fit === 'single_aav').length})</option>
              <option value="dna_repair">DNA repair crew (Reactome 98, {allTargets.filter(r => Boolean(r.dna_arch?.is_dna_repair)).length})</option>
              <option value="chromatin">DNA packaging / chromatin ({allTargets.filter(r => Boolean(r.dna_arch?.is_chromatin)).length})</option>
              <option value="progeroid">Premature-aging / progeroid (ClinVar, {allTargets.filter(r => Boolean(r.dna_arch?.progeroid_syndromes?.length)).length})</option>
              <option value="mtdna">Cell battery DNA / mtDNA (UKB, {allTargets.filter(r => Boolean(r.mtdna_genetics || r.dna_arch?.is_mito_biogenesis)).length})</option>
              <option value="somatic_stomach">Normal stomach somatic mutations (Coorens 2025, {allTargets.filter(r => Boolean(r.somatic_tissue)).length})</option>
              <option value="sarkar_reprog">Human transient mRNA reset (Sarkar 2020, {allTargets.filter(r => Boolean(r.transient_reprogramming)).length})</option>
              <option value="consensus_reprog">Consensus human cell reset (Sarkar + Gill, {allTargets.filter(r => Boolean(r.transient_reprogramming && r.human_interventions?.mptr_state)).length})</option>
              <option value="mammal_constrained">Protected in 61 long-lived mammals [non-human] ({allTargets.filter(r => ['constrained_long_lived', 'dual_longevity_signal'].includes(r.mammal_evolution?.evolution_class ?? '')).length})</option>
              <option value="mammal_accelerated">Adapted in 61 long-lived mammals [non-human] ({allTargets.filter(r => ['accelerated_long_lived', 'dual_longevity_signal'].includes(r.mammal_evolution?.evolution_class ?? '')).length})</option>
            </select>
          </label>
            </div>
          </div>
        </div>
        <div className="target-checks">
          <label><input type="checkbox" checked={filters.nonEssentialOnly} onChange={e => update({ nonEssentialOnly: e.target.checked })} /> Non-essential (DepMap)</label>
          <label><input type="checkbox" checked={filters.noSafetyFlags} onChange={e => update({ noSafetyFlags: e.target.checked })} /> Zero safety liabilities</label>
          <label><input type="checkbox" checked={filters.excludeCancerDrivers} onChange={e => update({ excludeCancerDrivers: e.target.checked })} /> Exclude cancer drivers</label>
          <label><input type="checkbox" checked={filters.hasHqProbe} onChange={e => update({ hasHqProbe: e.target.checked })} /> Has wet-lab probe (142)</label>
          <label><input type="checkbox" checked={filters.compartment === 'secreted'} onChange={e => update({ compartment: e.target.checked ? 'secreted' : '' })} /> Secreted protein (112)</label>
          <label><input type="checkbox" checked={filters.hasClinvar} onChange={e => update({ hasClinvar: e.target.checked })} /> Has ClinVar condition</label>
          <label><input type="checkbox" checked={filters.nonCancerOnly} onChange={e => update({ nonCancerOnly: e.target.checked })} /> Non-cancer CellAge only</label>
          <label><input type="checkbox" checked={filters.hasCausal} onChange={e => update({ hasCausal: e.target.checked })} /> Has SIGNOR causal links</label>
          <label><input type="checkbox" checked={filters.hasSwitchpoint} onChange={e => update({ hasSwitchpoint: e.target.checked })} /> In switchpoint reaction</label>
          <label><input type="checkbox" checked={filters.hasChemical} onChange={e => update({ hasChemical: e.target.checked })} /> Has SIGNOR chemical</label>
          <label><input type="checkbox" checked={filters.hasDrugAge} onChange={e => update({ hasDrugAge: e.target.checked })} /> Has DrugAge compound</label>
          <label><input type="checkbox" checked={filters.hasGendr} onChange={e => update({ hasGendr: e.target.checked })} /> GenDR dietary restriction (non-human, {allTargets.filter(r => Boolean(r.gendr)).length})</label>
        </div>
      </details>
    </div>

    {activeChips.length > 0 && (
      <div className="active-chips" role="region" aria-label="Active filters">
        {activeChips.map(chip => (
          <button key={chip.key} type="button" className="filter-chip" onClick={() => { setPresetKey(''); chip.clear(); }} aria-label={`Remove filter ${chip.label}`}>
            {chip.label} <span aria-hidden="true">x</span>
          </button>
        ))}
        <button type="button" onClick={() => { setPresetKey(''); update(defaultFilters); }}>Reset</button>
      </div>
    )}

    <div className="target-bar">
      <p role="status"><strong>{filtered.length.toLocaleString('en-US')} human aging {filtered.length === 1 ? 'target' : 'targets'}</strong></p>
      <div className="target-actions">
        {filtered.length > 0 && filtered.length <= 60 && (
          <>
            <a href={sitePath('enrich/?genes=' + encodeURIComponent(cohortSymbols.join(',')))}>Enrich cohort ({cohortSymbols.length})</a>
            <a href={atlasSelectionPath(cohortIds, true)}>View on Atlas</a>
          </>
        )}
        <button type="button" disabled={!filtered.length} onClick={exportFiltered}>Export TSV</button>
        <a href={sitePath('export/')}>All tables</a>
      </div>
    </div>

    {filtered.length > 0 ? <>
      <div className="table-scroll"><table className="data-table target-table" aria-label="Multi-layer human aging targets">
        <thead><tr>
          <th scope="col">Gene</th>
          <th scope="col">Data layers</th>
          <th scope="col">Clinical status</th>
          <th scope="col">Aging &amp; SASP</th>
          <th scope="col">Human genetics &amp; safety</th>
          <th scope="col">Organ &amp; model</th>
          <th scope="col" aria-label="Actions"></th>
        </tr></thead>
        <tbody>{filtered.slice(0, limit).map(row => {
          const cl = row.clinical;
          const mods = [cl?.sm_tractable && 'SM', cl?.ab_tractable && 'AB', cl?.protac_tractable && 'PROTAC'].filter(Boolean);
          const layerPct = Math.min(100, Math.max(10, (row.layer_count ?? 0) * 10));
          const stoppedSafety = (row.clinical_trials?.safety_stopped ?? 0) > 0;
          const saspSuppressor = (row.perturbseq?.senmayo_net_suppression ?? 0) > 0;
          return <tr key={row.id}>
            <th scope="row">
              <a href={sitePath(`?view=atlas&node=${encodeURIComponent(row.id)}`)}>{row.symbol}</a>
              <small>NCBI {row.entrez}</small>
            </th>
            <td>
              <div className="layer-meter">
                <strong>{row.layer_count ?? 0}/10</strong>
                <div className="layer-track" aria-hidden="true">
                  <div className="layer-fill" style={{ width: `${layerPct}%` }} />
                </div>
              </div>
            </td>
            <td>
              {cl && cl.clinical_drug_count > 0 ? <>
                <span className={`stage-tag ${cl.indication_scope === 'oncology_only' ? 'stage-caution' : cl.max_clinical_stage === 'APPROVAL' ? 'stage-approved' : 'stage-clinical'}`}>
                  {formatStage(cl.max_clinical_stage) || 'Clinical'} ({cl.clinical_drug_count})
                </span>
                <small>
                  {cl.indication_scope === 'oncology_only'
                    ? 'Oncology-only'
                    : cl.indication_scope === 'non_oncology_approved'
                      ? 'Non-oncology approved'
                      : cl.top_drugs[0]?.name ?? 'Clinical'}
                </small>
              </> : <>
                <span>{mods.length ? mods.join(', ') : 'Preclinical'}</span>
                <small>{cl?.hq_probes?.length ? `${cl.hq_probes.length} probe${cl.hq_probes.length === 1 ? '' : 's'}` : 'No clinical drug'}</small>
              </>}
            </td>
            <td>
              <span>{row.cellage_effect ? `${row.cellage_effect} (${row.cellage_cancer === 'No' ? 'non-cancer' : row.cellage_cancer === 'Yes' ? 'cancer' : 'mixed'})` : (row.genage_basis ? `GenAge: ${row.genage_basis}` : 'Atlas')}</span>
              <small>
                {saspSuppressor
                  ? <span className="stage-tag stage-crispri">CRISPRi suppresses SASP</span>
                  : row.senmayo
                    ? `SenMayo ${row.senmayo.state}`
                    : row.expression_signature
                      ? `${row.expression_signature.direction} in senescence`
                      : `${row.causal_out ?? 0} causal targets`}
              </small>
            </td>
            <td>
              <span>
                {row.longevitymap
                  ? `${row.longevitymap.significant}/${row.longevitymap.studies} longevity studies`
                  : (row.age_disease_count ?? 0) > 0
                    ? `${row.age_disease_count} age ${row.age_disease_count === 1 ? 'disease' : 'diseases'}`
                    : 'No longevity study'}
                {row.longevitymap && (row.age_disease_count ?? 0) > 0 ? `, ${row.age_disease_count} ${row.age_disease_count === 1 ? 'disease' : 'diseases'}` : ''}
              </span>
              <small>
                {stoppedSafety && <><span className="stage-tag stage-flag">Safety-stopped trial</span>{' '}</>}
                {cl?.is_essential === true ? 'Essential' : cl?.is_essential === false ? 'Non-essential' : 'n/a'}
                {cl?.gnomad_loeuf != null ? `, LOEUF ${cl.gnomad_loeuf.toFixed(2)}` : ''}
              </small>
            </td>
            <td>
              <span>{row.tissue_expression?.top_organ ? `${capFirst(row.tissue_expression.top_organ)} (${row.tissue_expression.breadth.replaceAll('_', ' ')})` : 'n/a'}</span>
              <small>{row.mouse_ko ? `Mouse KO: ${row.mouse_ko.developmental_lethal ? 'lethal' : 'viable'}` : 'No mouse KO'}</small>
            </td>
            <td>
              <div className="target-row-btns">
                <button
                  type="button"
                  className={pinnedIds.has(row.id) ? 'pin-btn pinned' : 'pin-btn'}
                  aria-pressed={pinnedIds.has(row.id)}
                  onClick={() => toggleShortlistGene({ id: row.id, symbol: row.symbol })}
                >
                  {pinnedIds.has(row.id) ? 'Pinned' : 'Pin'}
                </button>
                <button type="button" onClick={() => setSelectedId(row.id)}>Details</button>
              </div>
            </td>
          </tr>;
        })}</tbody>
      </table></div>
      {limit < filtered.length && <p><button type="button" onClick={() => setLimit(limit + pageSize)}>Show more ({filtered.length - limit} remaining)</button></p>}
    </> : <p>No targets match all selected criteria.</p>}
    </>}

    {selectedTarget && (
      <div className="gd-backdrop" role="presentation" onClick={e => { if (e.target === e.currentTarget) setSelectedId(null); }}>
        <aside className="gd-panel" role="dialog" aria-modal="true" aria-label={`Target profile for ${selectedTarget.symbol}`}>
          <div className="gd-head">
            <div>
              <h2>{selectedTarget.symbol}</h2>
              <p>NCBI {selectedTarget.entrez} | {selectedTarget.layer_count ?? 0}/10 human evidence layers</p>
            </div>
            <button type="button" className="qj-close" onClick={() => setSelectedId(null)} aria-label="Close target details">Close</button>
          </div>
          <div className="gd-body">
            <div className="sl-actions">
              <a className="sl-primary-link" href={sitePath(`?view=atlas&node=${encodeURIComponent(selectedTarget.id)}`)}>Atlas</a>
              <a className="sl-link" href={sitePath(`cascade/?gene=${encodeURIComponent(selectedTarget.symbol)}&action=inhibit`)}>Signaling</a>
              <a className="sl-link" href={entityPath(selectedTarget.id)}>Full records</a>
              <button
                type="button"
                className={pinnedIds.has(selectedTarget.id) ? 'pin-btn pinned' : 'pin-btn'}
                onClick={() => toggleShortlistGene({ id: selectedTarget.id, symbol: selectedTarget.symbol })}
              >
                {pinnedIds.has(selectedTarget.id) ? 'Pinned' : 'Pin'}
              </button>
              <button type="button" onClick={() => {
                const doc = buildTargetDossierMarkdown(data, selectedTarget.id);
                if (doc) downloadText(doc.markdown, 'text/markdown;charset=utf-8', `halo-dossier-${doc.symbol.toLowerCase()}.md`);
              }}>Dossier (.md)</button>
            </div>

            {selectedStress && (
              <div className="td-stress-bar" aria-label="Target risk check verdict">
                <span className={`td-stress-pill td-stress-${selectedStress.verdict}`}>
                  {selectedStress.verdict === 'ready' ? 'Ready' : selectedStress.verdict === 'caution' ? 'Caution' : 'High risk'}
                </span>
                <span className="td-stress-counts">
                  {selectedStress.counts.fail} fail, {selectedStress.counts.caution} caution, {selectedStress.counts.pass} pass
                </span>
                <a href={entityPath(selectedTarget.id, 'risk-check')}>Open full risk check &amp; blueprint</a>
              </div>
            )}

            {selectedTarget.clinical && (
              <section className="td-section">
                <h3>Clinical &amp; safety</h3>
                <dl className="td-dl">
                  <div><dt>Max stage</dt><dd>{formatStage(selectedTarget.clinical.max_clinical_stage) || 'Preclinical'} ({selectedTarget.clinical.clinical_drug_count} drugs)</dd></div>
                  {selectedTarget.clinical.indication_scope && (
                    <div><dt>Trial scope</dt><dd>{selectedTarget.clinical.indication_scope.replaceAll('_', ' ')} ({selectedTarget.clinical.non_oncology_drug_count ?? 0} non-onc, {selectedTarget.clinical.oncology_only_drug_count ?? 0} onc-only)</dd></div>
                  )}
                  {selectedTarget.drug_moa && (
                    <div>
                      <dt>Drug MoA polarity</dt>
                      <dd>
                        {selectedTarget.drug_moa.direction.replaceAll('_', ' ')} ({selectedTarget.drug_moa.inhibitor_count} inh, {selectedTarget.drug_moa.agonist_count} act)
                        {selectedTarget.drug_moa.plasma_alignment ? `, plasma: ${selectedTarget.drug_moa.plasma_alignment.replaceAll('_', ' ')}` : ''}
                        {selectedTarget.drug_moa.smr_alignment ? `, SMR: ${selectedTarget.drug_moa.smr_alignment.replaceAll('_', ' ')}` : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.clinical.top_drugs.length > 0 && (
                    <div>
                      <dt>Top drugs</dt>
                      <dd>
                        {selectedTarget.clinical.top_drugs.slice(0, 4).map((d, idx) => (
                          <span key={d.id}>
                            {idx > 0 && ', '}
                            <a href={sitePath(`organs/?view=balance&drug=${encodeURIComponent(d.name)}`)}>{d.name}</a>
                          </span>
                        ))}
                      </dd>
                    </div>
                  )}
                  <div><dt>DepMap / LOEUF</dt><dd>{selectedTarget.clinical.is_essential === true ? 'Essential' : selectedTarget.clinical.is_essential === false ? 'Non-essential' : 'n/a'}{selectedTarget.clinical.gnomad_loeuf != null ? `, LOEUF ${selectedTarget.clinical.gnomad_loeuf.toFixed(3)}` : ''}</dd></div>
                  <div><dt>Safety flags</dt><dd>{selectedTarget.clinical.safety_liability_count > 0 ? `${selectedTarget.clinical.safety_events.slice(0, 2).join(', ')}${selectedTarget.clinical.safety_events.length > 2 ? ` (+${selectedTarget.clinical.safety_events.length - 2} more)` : ''}` : 'None recorded'}</dd></div>
                  {(selectedTarget.clinical.hq_probes?.length ?? 0) > 0 && (
                    <div><dt>HQ probes</dt><dd>{selectedTarget.clinical.hq_probes!.join(', ')}</dd></div>
                  )}
                </dl>
              </section>
            )}

            <section className="td-section">
              <h3>Human genetics &amp; diseases</h3>
              <dl className="td-dl">
                <div><dt>LongevityMap</dt><dd>{selectedTarget.longevitymap ? `${selectedTarget.longevitymap.significant} significant / ${selectedTarget.longevitymap.studies} studies` : 'None'}</dd></div>
                <div><dt>ClinVar</dt><dd>{selectedTarget.clinical?.clinvar_count ? `${selectedTarget.clinical.clinvar_diseases.slice(0, 2).join('; ')}${selectedTarget.clinical.clinvar_diseases.length > 2 ? ` (+${selectedTarget.clinical.clinvar_diseases.length - 2} more)` : ''}` : 'None'}</dd></div>
                <div><dt>Age diseases</dt><dd>{selectedTarget.age_diseases?.length ? `${selectedTarget.age_diseases.slice(0, 3).map(d => d.name).join(', ')}${selectedTarget.age_diseases.length > 3 ? ` (+${selectedTarget.age_diseases.length - 3} more)` : ''}` : 'None'}</dd></div>
              </dl>
            </section>

            <section className="td-section">
              <h3>Aging, senescence &amp; signaling</h3>
              <dl className="td-dl">
                <div><dt>GenAge</dt><dd>{selectedTarget.genage_basis || 'Not listed'}</dd></div>
                <div><dt>CellAge</dt><dd>{selectedTarget.cellage_effect ? `${selectedTarget.cellage_effect} (${selectedTarget.cellage_cancer === 'No' ? 'non-cancer' : selectedTarget.cellage_cancer === 'Yes' ? 'cancer' : 'mixed'})` : 'None'}</dd></div>
                {selectedTarget.expression_signature && (
                  <div><dt>Expression</dt><dd>{selectedTarget.expression_signature.direction} (p={formatP(selectedTarget.expression_signature.p_value)})</dd></div>
                )}
                {selectedTarget.senmayo && (
                  <div><dt>SenMayo SASP</dt><dd>{selectedTarget.senmayo.state} ({selectedTarget.senmayo.classification})</dd></div>
                )}
                <div><dt>SIGNOR / DrugAge</dt><dd>{selectedTarget.causal_in ?? 0} in, {selectedTarget.causal_out ?? 0} out; {selectedTarget.chemical_count ?? 0} chemicals{selectedTarget.has_drugage ? ' (DrugAge)' : ''}</dd></div>
              </dl>
            </section>

            {(selectedTarget.senepy || selectedTarget.sc_immune_clock || selectedTarget.aging_wave || selectedTarget.centenarian_proteome || selectedTarget.human_interventions || selectedTarget.chip || selectedTarget.multi_ancestry_clock?.in_organ_clock || selectedTarget.multi_ancestry_clock?.in_organismal_clock || selectedTarget.telomere_genetics || selectedTarget.muscle_sc || selectedTarget.sasp_secretome || selectedTarget.brain_seaad) && (
              <section className="td-section">
                <h3>Human aging timing, single-cell &amp; centenarians</h3>
                <dl className="td-dl">
                  {selectedTarget.sasp_secretome && (
                    <div>
                      <dt>SASP proteome (Basisty 2020)</dt>
                      <dd>
                        {selectedTarget.sasp_secretome.sasp_class.replaceAll('_', ' ')} ({selectedTarget.sasp_secretome.n_up_conditions} up / {selectedTarget.sasp_secretome.n_down_conditions} down)
                        {selectedTarget.sasp_secretome.max_up_log2fc != null ? `, max ${selectedTarget.sasp_secretome.max_up_log2fc >= 0 ? '+' : ''}${selectedTarget.sasp_secretome.max_up_log2fc.toFixed(2)}` : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.brain_seaad && (
                    <div>
                      <dt>Brain neurons (SEA-AD 2024)</dt>
                      <dd>
                        {selectedTarget.brain_seaad.neuron_vulnerability.replaceAll('_', ' ')}
                        {selectedTarget.brain_seaad.sst_enrichment != null && selectedTarget.brain_seaad.pvalb_enrichment != null
                          ? ` (Sst ${selectedTarget.brain_seaad.sst_enrichment >= 0 ? '+' : ''}${selectedTarget.brain_seaad.sst_enrichment.toFixed(1)}, Pvalb ${selectedTarget.brain_seaad.pvalb_enrichment >= 0 ? '+' : ''}${selectedTarget.brain_seaad.pvalb_enrichment.toFixed(1)})`
                          : ''}
                        {selectedTarget.brain_seaad.pathology_modules.length > 0 ? ` [${selectedTarget.brain_seaad.pathology_modules.join(', ')}]` : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.telomere_genetics && (
                    <div>
                      <dt>Telomere (Codd 2021)</dt>
                      <dd>
                        {(selectedTarget.telomere_genetics.rare_lof_sig === 'bonferroni' || selectedTarget.telomere_genetics.rare_lof_sig === 'nominal') && selectedTarget.telomere_genetics.rare_lof_beta != null
                          ? `Rare-LoF ${selectedTarget.telomere_genetics.rare_lof_beta >= 0 ? '+' : ''}${selectedTarget.telomere_genetics.rare_lof_beta.toFixed(3)} SD LTL (${selectedTarget.telomere_genetics.rare_lof_sig})`
                          : selectedTarget.telomere_genetics.causal_prioritized
                            ? 'Fine-mapped causal LTL locus'
                            : 'GWAS sentinel'}
                        {selectedTarget.telomere_genetics.pleiotropy_flag === 'cancer_lengthening_risk' ? ' [Cancer-lengthening risk]' : ''}
                        {selectedTarget.telomere_genetics.pleiotropy_flag === 'attrition_cad_fibrosis_risk' ? ' [Attrition/CAD risk]' : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.muscle_sc && (
                    <div>
                      <dt>Muscle scRNA (Kedlian 2024)</dt>
                      <dd>
                        {selectedTarget.muscle_sc.n_sc_celltypes} scRNA, {selectedTarget.muscle_sc.n_sn_celltypes} snRNA
                        {Object.keys(selectedTarget.muscle_sc.compartments || {}).length > 0
                          ? `: ${Object.entries(selectedTarget.muscle_sc.compartments).map(([k, v]) => `${k} (${v})`).join(', ')}`
                          : ''}
                        {selectedTarget.muscle_sc.nmj_changed ? ' [NMJ/MTJ]' : ''}
                      </dd>
                    </div>
                  )}
                  {(selectedTarget.sc_organ_count ?? 0) >= 2 && (
                    <div>
                      <dt>Pan-organ SC aging</dt>
                      <dd>{selectedTarget.sc_organ_count}/6 human organs ({(selectedTarget.sc_organs ?? []).join(', ')})</dd>
                    </div>
                  )}
                  {selectedTarget.heart_sc && (
                    <div>
                      <dt>Heart SC (Read 2024)</dt>
                      <dd>
                        {selectedTarget.heart_sc.consensus_direction}
                        {Object.keys(selectedTarget.heart_sc.compartments || {}).length > 0
                          ? `: ${Object.entries(selectedTarget.heart_sc.compartments).map(([k, v]) => `${k} (${v})`).join(', ')}`
                          : ''}
                        {selectedTarget.heart_sc.in_snatac_motif ? ' [snATAC motif]' : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.adipose_sc && (
                    <div>
                      <dt>Adipose SC (Whytock 2024)</dt>
                      <dd>
                        {selectedTarget.adipose_sc.consensus_direction}
                        {Object.keys(selectedTarget.adipose_sc.celltypes_detail || {}).length > 0
                          ? `: ${Object.entries(selectedTarget.adipose_sc.celltypes_detail).map(([k, v]) => `${k} (${v})`).join(', ')}`
                          : ''}
                        {selectedTarget.adipose_sc.whr_correlated ? ' [WHR-corr]' : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.skin_sc && (
                    <div>
                      <dt>Skin SC (Sole-Boldo 2020)</dt>
                      <dd>
                        {selectedTarget.skin_sc.consensus_direction}
                        {Object.keys(selectedTarget.skin_sc.subpops_detail || {}).length > 0
                          ? `: ${Object.entries(selectedTarget.skin_sc.subpops_detail).map(([k, v]) => `${k} (${v})`).join(', ')}`
                          : ''}
                        {selectedTarget.skin_sc.bonferroni_sig ? ' [Bonferroni sig]' : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.dna_arch && (
                    <div>
                      <dt>DNA &amp; AAV fit (<a href={sitePath('dna/')}>DNA Workbench</a>)</dt>
                      <dd>
                        {selectedTarget.dna_arch.chromosome ? `chr${selectedTarget.dna_arch.chromosome}` : 'GRCh38'}
                        {selectedTarget.dna_arch.cds_bp != null ? ` (${selectedTarget.dna_arch.cds_bp.toLocaleString('en-US')} bp, ${selectedTarget.dna_arch.aav_fit.replaceAll('_', ' ')})` : ` (${selectedTarget.dna_arch.aav_fit.replaceAll('_', ' ')})`}
                        {selectedTarget.dna_arch.progeroid_syndromes.length > 0 ? ` | ${selectedTarget.dna_arch.progeroid_syndromes[0]}` : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.mtdna_genetics && (
                    <div>
                      <dt>mtDNA genetics (UKB)</dt>
                      <dd>{selectedTarget.mtdna_genetics.mtdna_effect.replaceAll('_', ' ')}</dd>
                    </div>
                  )}
                  {selectedTarget.somatic_tissue && (
                    <div>
                      <dt>Stomach somatic (Coorens 2025)</dt>
                      <dd>{selectedTarget.somatic_tissue.somatic_mut_count} muts in {selectedTarget.somatic_tissue.donor_count} normal donor(s)</dd>
                    </div>
                  )}
                  {selectedTarget.transient_reprogramming && (
                    <div>
                      <dt>Cell reset (Sarkar 2020)</dt>
                      <dd>
                        {selectedTarget.transient_reprogramming.cell_types.join(', ')} ({selectedTarget.transient_reprogramming.reprog_direction})
                        {selectedTarget.human_interventions?.mptr_state ? ' [consensus with Gill 2022]' : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.mammal_evolution && (
                    <div>
                      <dt>61-mammal DNA (non-human)</dt>
                      <dd>{selectedTarget.mammal_evolution.evolution_class.replaceAll('_', ' ')}</dd>
                    </div>
                  )}
                  {(selectedTarget.multi_ancestry_clock?.in_organ_clock || selectedTarget.multi_ancestry_clock?.in_organismal_clock) && (
                    <div>
                      <dt>Wang 2026 clocks (N=48k)</dt>
                      <dd>
                        {[
                          selectedTarget.multi_ancestry_clock.clock_organs.length ? `Organ: ${selectedTarget.multi_ancestry_clock.clock_organs.join(', ')}` : null,
                          selectedTarget.multi_ancestry_clock.in_organismal_clock ? 'Organismal' : null,
                          selectedTarget.multi_ancestry_clock.cohorts_measured.length === 3 ? 'UKB/CKB/NHS' : null,
                        ].filter(Boolean).join(' | ')}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.chip && (
                    <div>
                      <dt>CHIP (Kar 2022)</dt>
                      <dd>
                        {selectedTarget.chip.somatic_carriers > 0
                          ? `Somatic driver (${selectedTarget.chip.somatic_carriers.toLocaleString('en-US')} UKB carriers${selectedTarget.chip.median_vaf != null ? `, VAF ${selectedTarget.chip.median_vaf.toFixed(2)}` : ''})`
                          : selectedTarget.chip.chip_role.replaceAll('_', ' ')}
                        {selectedTarget.chip.magma_gw_sig ? ' [GW-sig germline]' : selectedTarget.chip.st31_prioritized ? ' [Prioritized germline]' : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.senepy && (
                    <div>
                      <dt>SenePy 2025</dt>
                      <dd>
                        {selectedTarget.senepy.cell_type_count} cell {selectedTarget.senepy.cell_type_count === 1 ? 'type' : 'types'} across {selectedTarget.senepy.tissue_count} {selectedTarget.senepy.tissue_count === 1 ? 'tissue' : 'tissues'}
                        {selectedTarget.senepy.universal_human ? ' [Universal human]' : ''}
                        {selectedTarget.senepy.hippocampus_senescent ? ' [Hippocampus]' : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.sc_immune_clock && (
                    <div>
                      <dt>Immune clock (Li 2025)</dt>
                      <dd>
                        {selectedTarget.sc_immune_clock.direction.replaceAll('_', ' ')} ({Object.entries(selectedTarget.sc_immune_clock.weights).map(([k, v]) => `${k} ${v >= 0 ? '+' : ''}${v.toFixed(2)}`).join(', ')})
                      </dd>
                    </div>
                  )}
                  {selectedTarget.aging_wave && (
                    <div>
                      <dt>Aging wave (Shen 2024)</dt>
                      <dd>
                        {selectedTarget.aging_wave.wave_class.replaceAll('_', ' ')}
                        {selectedTarget.aging_wave.primary_cluster != null ? ` (Cluster ${selectedTarget.aging_wave.primary_cluster}${selectedTarget.aging_wave.trajectory_pattern !== 'nonlinear_other' ? `, ${selectedTarget.aging_wave.trajectory_pattern.replaceAll('_', ' ')}` : ''})` : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.centenarian_proteome && (
                    <div>
                      <dt>Centenarians (SWISS100)</dt>
                      <dd>
                        {selectedTarget.centenarian_proteome.centenarian_class.replaceAll('_', ' ')} (G-H {selectedTarget.centenarian_proteome.gh_log2fc >= 0 ? '+' : ''}{selectedTarget.centenarian_proteome.gh_log2fc.toFixed(2)}, C-G {selectedTarget.centenarian_proteome.cg_log2fc >= 0 ? '+' : ''}{selectedTarget.centenarian_proteome.cg_log2fc.toFixed(2)} log2FC{selectedTarget.centenarian_proteome.replicated_3sites ? ', 3-site rep' : ''})
                      </dd>
                    </div>
                  )}
                  {selectedTarget.human_interventions?.metamex?.aging_relation && (
                    <div>
                      <dt>MetaMEx muscle</dt>
                      <dd>{selectedTarget.human_interventions.metamex.aging_relation.replaceAll('_', ' ')}</dd>
                    </div>
                  )}
                  {selectedTarget.human_interventions?.mptr_state && (
                    <div>
                      <dt>OSKM (Gill 2022)</dt>
                      <dd>{selectedTarget.human_interventions.mptr_state.replaceAll('_', ' ')}</dd>
                    </div>
                  )}
                </dl>
              </section>
            )}

            {selectedTarget.tissue_expression && (
              <section className="td-section">
                <h3>Human organ expression (GTEx)</h3>
                <p className="muted" style={{ margin: '0 0 8px', fontSize: '.84rem' }}>
                  {selectedTarget.tissue_expression.breadth.replaceAll('_', ' ')} ({selectedTarget.tissue_expression.expressed_organs}/10 aging organs &gt;= 1 TPM)
                </p>
                <div className="organ-bars">
                  {Object.entries(selectedTarget.tissue_expression.organs)
                    .sort((a, b) => b[1] - a[1])
                    .slice(0, 6)
                    .map(([org, tpm]) => {
                      const pct = Math.min(100, Math.round((tpm / Math.max(1, selectedTarget.tissue_expression!.top_organ_tpm)) * 100));
                      return <div key={org} className="organ-bar-row">
                        <span className="organ-name">{org}</span>
                        <span className="organ-track"><span className="organ-fill" style={{ width: `${pct}%` }} /></span>
                        <span className="organ-val">{tpm.toFixed(1)}</span>
                      </div>;
                    })}
                </div>
              </section>
            )}

            {selectedTarget.single_cell && (
              <section className="td-section">
                <h3>Human single-cell specificity (HPA 26.0)</h3>
                <dl className="td-dl">
                  <div>
                    <dt>Specificity (Tau)</dt>
                    <dd>
                      {selectedTarget.single_cell.tau.toFixed(2)} ({selectedTarget.single_cell.breadth.replaceAll('_', ' ')}, {selectedTarget.single_cell.detected_cell_types}/{selectedTarget.single_cell.total_cell_types} cell types)
                    </dd>
                  </div>
                  {selectedTarget.single_cell.top_cell_type && (
                    <div>
                      <dt>Peak cell type</dt>
                      <dd>{selectedTarget.single_cell.top_cell_type} ({selectedTarget.single_cell.top_ncpm.toFixed(1)} nCPM)</dd>
                    </div>
                  )}
                  <div>
                    <dt>Vital-cell baseline</dt>
                    <dd>
                      Cardiomyocytes {(selectedTarget.single_cell.cells.cardiomyocytes ?? 0).toFixed(1)}, brain neurons {(selectedTarget.single_cell.cells.brain_neurons ?? 0).toFixed(1)} nCPM
                    </dd>
                  </div>
                </dl>
              </section>
            )}

            {selectedTarget.structure && (
              <section className="td-section">
                <h3>3D structural druggability (AlphaFold v6 / UniProt)</h3>
                <dl className="td-dl">
                  <div>
                    <dt>Structural order</dt>
                    <dd>
                      {selectedTarget.structure.structural_class.replaceAll('_', ' ')} ({selectedTarget.structure.protein_class.replaceAll('_', ' ')}, {selectedTarget.structure.protein_length} aa)
                    </dd>
                  </div>
                  {selectedTarget.structure.mean_plddt != null && selectedTarget.structure.disordered_pct != null && (
                    <div>
                      <dt>AlphaFold v{selectedTarget.structure.alphafold_version ?? 6}</dt>
                      <dd>
                        Mean pLDDT {selectedTarget.structure.mean_plddt.toFixed(1)}, disordered {(selectedTarget.structure.disordered_pct * 100).toFixed(1)}%
                      </dd>
                    </div>
                  )}
                  <div>
                    <dt>Experimental PDBs</dt>
                    <dd>
                      {selectedTarget.structure.pdb_count} structures (
                      <a href={`https://alphafold.ebi.ac.uk/entry/${selectedTarget.structure.uniprot_id}`} target="_blank" rel="noreferrer">
                        AlphaFold {selectedTarget.structure.uniprot_id}
                      </a>)
                    </dd>
                  </div>
                </dl>
              </section>
            )}

            {selectedTarget.gendr && (
              <section className="td-section">
                <h3>Dietary restriction orthologs (HAGR GenDR 4, non-human)</h3>
                <dl className="td-dl">
                  <div>
                    <dt>Model organisms</dt>
                    <dd>{selectedTarget.gendr.species.join(', ')}</dd>
                  </div>
                  <div>
                    <dt>DR manipulation genes</dt>
                    <dd>{selectedTarget.gendr.model_genes.join(', ')}</dd>
                  </div>
                </dl>
              </section>
            )}

            {selectedTarget.plasma_biomarker && (
              <section className="td-section">
                <h3>Human plasma aging biomarker</h3>
                <dl className="td-dl">
                  <div>
                    <dt>Trajectory with age</dt>
                    <dd>
                      {selectedTarget.plasma_biomarker.direction.replaceAll('_', ' ')}
                      {selectedTarget.plasma_biomarker.age_qval != null ? ` (q=${selectedTarget.plasma_biomarker.age_qval.toExponential(1)})` : ''}
                    </dd>
                  </div>
                  {selectedTarget.plasma_biomarker.organ_clock && (
                    <div><dt>Organ plasma clock</dt><dd>{selectedTarget.plasma_biomarker.organ_clock}</dd></div>
                  )}
                  {selectedTarget.plasma_biomarker.protage && (
                    <div><dt>UKB ProtAge</dt><dd>{selectedTarget.plasma_biomarker.protage20 ? 'ProtAge20 core mortality biomarker' : 'ProtAge clock protein'}</dd></div>
                  )}
                </dl>
              </section>
            )}

            {selectedTarget.aging_transcriptomics && (
              <section className="td-section">
                <h3>Human aging mRNA (Peters 2015 + GTEx V8)</h3>
                <dl className="td-dl">
                  {selectedTarget.aging_transcriptomics.blood_direction && selectedTarget.aging_transcriptomics.blood_meta_z != null && (
                    <div>
                      <dt>Whole blood (N=14,983)</dt>
                      <dd>
                        {selectedTarget.aging_transcriptomics.blood_direction.replaceAll('_', ' ')} (Z={selectedTarget.aging_transcriptomics.blood_meta_z >= 0 ? '+' : ''}{selectedTarget.aging_transcriptomics.blood_meta_z.toFixed(2)})
                      </dd>
                    </div>
                  )}
                  {selectedTarget.aging_transcriptomics.brain_regions.length > 0 && (
                    <div>
                      <dt>Human brain aging</dt>
                      <dd>{selectedTarget.aging_transcriptomics.brain_regions.join(', ')}</dd>
                    </div>
                  )}
                  {selectedTarget.aging_transcriptomics.gtex_age_tissue_count > 0 && (
                    <div>
                      <dt>GTEx V8 age variance</dt>
                      <dd>
                        {selectedTarget.aging_transcriptomics.gtex_age_tissue_count} tissues
                        {selectedTarget.aging_transcriptomics.gtex_top_tissues.length > 0
                          ? ` (${selectedTarget.aging_transcriptomics.gtex_top_tissues.slice(0, 2).map(t => `${t.tissue} R2=${t.age_r2.toFixed(2)}`).join(', ')})`
                          : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.aging_transcriptomics.plasma_mrna_concordance && (
                    <div>
                      <dt>mRNA vs plasma protein</dt>
                      <dd>
                        {selectedTarget.aging_transcriptomics.plasma_mrna_concordance === 'discordant'
                          ? 'Discordant (blood mRNA and plasma protein shift in opposite directions)'
                          : selectedTarget.aging_transcriptomics.plasma_mrna_concordance.replaceAll('_', ' ')}
                      </dd>
                    </div>
                  )}
                </dl>
              </section>
            )}

            {selectedTarget.epigenetic_methylation && (
              <section className="td-section">
                <h3>Human DNA methylation aging &amp; clocks (Bernabeu 2023 + Horvath 2013)</h3>
                <dl className="td-dl">
                  {selectedTarget.epigenetic_methylation.mortality_cpgs > 0 && (
                    <div>
                      <dt>All-cause mortality EWAS</dt>
                      <dd>{selectedTarget.epigenetic_methylation.mortality_cpgs} CpGs (top {selectedTarget.epigenetic_methylation.top_mortality_cpg})</dd>
                    </div>
                  )}
                  {selectedTarget.epigenetic_methylation.horvath_cpgs.length > 0 && (
                    <div>
                      <dt>Horvath 2013 clock</dt>
                      <dd>{selectedTarget.epigenetic_methylation.horvath_cpgs.map(h => `${h.cpg} (${h.coef >= 0 ? '+' : ''}${h.coef.toFixed(3)})`).join(', ')}</dd>
                    </div>
                  )}
                  {selectedTarget.epigenetic_methylation.linear_age_cpgs > 0 && (
                    <div>
                      <dt>Linear age EWAS</dt>
                      <dd>{selectedTarget.epigenetic_methylation.linear_age_cpgs} CpGs ({selectedTarget.epigenetic_methylation.linear_direction}, top {selectedTarget.epigenetic_methylation.top_linear_cpg})</dd>
                    </div>
                  )}
                  {selectedTarget.epigenetic_methylation.nonlinear_age_cpgs > 0 && (
                    <div>
                      <dt>Non-linear CpG^2 EWAS</dt>
                      <dd>{selectedTarget.epigenetic_methylation.nonlinear_age_cpgs} CpGs (top {selectedTarget.epigenetic_methylation.top_nonlinear_cpg})</dd>
                    </div>
                  )}
                </dl>
              </section>
            )}

            {selectedTarget.ukb_pqtl && (
              <section className="td-section">
                <h3>UK Biobank Pharma Proteomics (N=54,219, Sun 2023)</h3>
                <dl className="td-dl">
                  {selectedTarget.ukb_pqtl.has_cis_pqtl && (
                    <div>
                      <dt>Primary cis-pQTL</dt>
                      <dd>
                        {selectedTarget.ukb_pqtl.cis_pqtl_rsid ?? 'cis-pQTL variant'}
                        {selectedTarget.ukb_pqtl.cis_pqtl_log10p != null ? ` (-log10P=${selectedTarget.ukb_pqtl.cis_pqtl_log10p.toFixed(1)})` : ''}
                        {selectedTarget.ukb_pqtl.cis_h2 != null ? `, cis h2=${selectedTarget.ukb_pqtl.cis_h2.toFixed(3)}` : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.ukb_pqtl.gtex_coloc_count > 0 && selectedTarget.ukb_pqtl.gtex_coloc_max_pph4 != null && (
                    <div>
                      <dt>GTEx eQTL coloc</dt>
                      <dd>{selectedTarget.ukb_pqtl.gtex_coloc_count} tissue(s), max PP.H4={selectedTarget.ukb_pqtl.gtex_coloc_max_pph4.toFixed(3)} ({selectedTarget.ukb_pqtl.gtex_coloc_concordant ?? 'colocalized'})</dd>
                    </div>
                  )}
                  {selectedTarget.ukb_pqtl.sex_dimorphic && selectedTarget.ukb_pqtl.age_sex_beta != null && selectedTarget.ukb_pqtl.age_sex_log10p != null && (
                    <div>
                      <dt>Human Age*Sex dimorphism</dt>
                      <dd>beta={selectedTarget.ukb_pqtl.age_sex_beta >= 0 ? '+' : ''}{selectedTarget.ukb_pqtl.age_sex_beta.toFixed(4)} (-log10P={selectedTarget.ukb_pqtl.age_sex_log10p.toFixed(1)})</dd>
                    </div>
                  )}
                </dl>
              </section>
            )}

            {selectedTarget.perturbseq && (
              <section className="td-section">
                <h3>Human CRISPRi Perturb-seq knockdown (Replogle 2022)</h3>
                <dl className="td-dl">
                  <div>
                    <dt>Assayed cell lines</dt>
                    <dd>
                      {selectedTarget.perturbseq.cell_lines.join(', ')} (primary {selectedTarget.perturbseq.primary_cell_line}
                      {selectedTarget.perturbseq.has_rpe1_non_cancer ? ', diploid non-cancer' : ''}, {selectedTarget.perturbseq.cells_filtered} cells)
                    </dd>
                  </div>
                  <div>
                    <dt>Transcriptome impact</dt>
                    <dd>
                      {selectedTarget.perturbseq.de_gene_count} DE genes, {selectedTarget.perturbseq.aging_genes_shifted} HALO aging genes shifted
                      {selectedTarget.perturbseq.on_target_fold_expr != null ? ` (on-target fold ${selectedTarget.perturbseq.on_target_fold_expr.toFixed(2)})` : ''}
                    </dd>
                  </div>
                  <div>
                    <dt>Empirical SenMayo SASP</dt>
                    <dd>{selectedTarget.perturbseq.senmayo_down} down / {selectedTarget.perturbseq.senmayo_up} up</dd>
                  </div>
                  {selectedTarget.perturbseq.signor_tested > 0 && (
                    <div>
                      <dt>SIGNOR 1-hop concordance</dt>
                      <dd>{selectedTarget.perturbseq.signor_concordant} / {selectedTarget.perturbseq.signor_tested} concordant</dd>
                    </div>
                  )}
                </dl>
              </section>
            )}

            {selectedTarget.clinical_trials && (
              <section className="td-section">
                <h3>ClinicalTrials.gov aging trials</h3>
                <dl className="td-dl">
                  <div>
                    <dt>Interventional trials</dt>
                    <dd>
                      {selectedTarget.clinical_trials.total_trials} total ({selectedTarget.clinical_trials.aging_specific_trials} aging-specific, {selectedTarget.clinical_trials.active_trials} active, {selectedTarget.clinical_trials.completed_trials} completed, {selectedTarget.clinical_trials.stopped_trials} stopped)
                    </dd>
                  </div>
                  {(selectedTarget.clinical_trials.safety_stopped > 0 || selectedTarget.clinical_trials.efficacy_stopped > 0) && (
                    <div>
                      <dt>Failure flags</dt>
                      <dd>
                        {[
                          selectedTarget.clinical_trials.safety_stopped > 0 && `${selectedTarget.clinical_trials.safety_stopped} safety/toxicity`,
                          selectedTarget.clinical_trials.efficacy_stopped > 0 && `${selectedTarget.clinical_trials.efficacy_stopped} lack of efficacy`,
                        ].filter(Boolean).join(', ')}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.clinical_trials.why_stopped_samples.length > 0 && (
                    <div>
                      <dt>Stop reason</dt>
                      <dd>
                        <a href={`https://clinicaltrials.gov/study/${selectedTarget.clinical_trials.why_stopped_samples[0].nct}`} target="_blank" rel="noreferrer">
                          {selectedTarget.clinical_trials.why_stopped_samples[0].nct}
                        </a>
                        {` (${selectedTarget.clinical_trials.why_stopped_samples[0].drug}): ${selectedTarget.clinical_trials.why_stopped_samples[0].reason}`}
                      </dd>
                    </div>
                  )}
                </dl>
              </section>
            )}

            {selectedTarget.causal_genetics && (
              <section className="td-section">
                <h3>Human causal aging genetics</h3>
                <dl className="td-dl">
                  <div><dt>Evidence tier</dt><dd>{selectedTarget.causal_genetics.tier.replaceAll('_', ' ')}</dd></div>
                  {selectedTarget.causal_genetics.smr_direction && selectedTarget.causal_genetics.smr_z != null && (
                    <div>
                      <dt>Timmers 2020 SMR</dt>
                      <dd>
                        {selectedTarget.causal_genetics.smr_mode} Z={selectedTarget.causal_genetics.smr_z >= 0 ? '+' : ''}{selectedTarget.causal_genetics.smr_z.toFixed(2)} ({selectedTarget.causal_genetics.smr_direction.replaceAll('_', ' ')})
                        {selectedTarget.causal_genetics.age_shift_role ? `, ${selectedTarget.causal_genetics.age_shift_role.replaceAll('_', ' ')}` : ''}
                      </dd>
                    </div>
                  )}
                  {selectedTarget.causal_genetics.epigenetic_clocks.length > 0 && (
                    <div><dt>Epigenetic clocks</dt><dd>{selectedTarget.causal_genetics.epigenetic_clocks.join(', ')}</dd></div>
                  )}
                  {selectedTarget.causal_genetics.proteomic_g2g_score != null && (
                    <div><dt>UKB proteomic G2G</dt><dd>Rank {selectedTarget.causal_genetics.proteomic_g2g_rank} (score {selectedTarget.causal_genetics.proteomic_g2g_score.toFixed(2)})</dd></div>
                  )}
                  {selectedTarget.causal_genetics.exwas_p != null && selectedTarget.causal_genetics.exwas_beta != null && (
                    <div><dt>UKB ExWAS (nominal)</dt><dd>{selectedTarget.causal_genetics.exwas_mask} beta={selectedTarget.causal_genetics.exwas_beta >= 0 ? '+' : ''}{selectedTarget.causal_genetics.exwas_beta.toFixed(2)} (p={selectedTarget.causal_genetics.exwas_p.toExponential(1)})</dd></div>
                  )}
                </dl>
              </section>
            )}

            {selectedTarget.mouse_ko && (
              <section className="td-section">
                <h3>Mouse knockout model (IMPC/MGI, non-human)</h3>
                <dl className="td-dl">
                  <div><dt>Viability</dt><dd>{selectedTarget.mouse_ko.developmental_lethal ? 'Developmentally lethal (use inducible Cre)' : 'Viable adult KO'}</dd></div>
                  {selectedTarget.mouse_ko.lifespan_extended && <div><dt>Lifespan</dt><dd>Extended lifespan</dd></div>}
                  {selectedTarget.mouse_ko.premature_aging_or_short_life && <div><dt>Aging</dt><dd>{selectedTarget.mouse_ko.aging_lifespan_phenotypes.slice(0, 3).join(', ')}</dd></div>}
                  <div><dt>Exemplars</dt><dd>{selectedTarget.mouse_ko.top_phenotypes.slice(0, 4).join('; ')}</dd></div>
                </dl>
              </section>
            )}
          </div>
        </aside>
      </div>
    )}
  </div>;
}
