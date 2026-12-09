import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type GeneProfile } from '../lib/api';
import { countLabel } from '../lib/assays';
import { buildTargetDossierMarkdown } from '../lib/dossier';
import { downloadText } from '../lib/download';
import { readShortlist, subscribeShortlist, toggleShortlistGene } from '../lib/shortlist';
import { atlasSelectionPath, entityPath, isPages, sitePath } from '../lib/site';

interface TargetRow extends GeneProfile {
  entrez: string;
}

type SortKey = 'layers' | 'clinical' | 'causal' | 'longevitymap' | 'switchpoints' | 'biogrid' | 'symbol';
const pageSize = 30;
const tsvUrl = isPages ? sitePath('data/target-profiles.tsv') : sitePath('api/v1/export/cross-source/target-profiles.tsv');
const clinTsvUrl = isPages ? sitePath('data/clinical-tractability.tsv') : sitePath('api/v1/export/cross-source/clinical-tractability.tsv');
const senmayoTsvUrl = isPages ? sitePath('data/senmayo-sasp.tsv') : sitePath('api/v1/export/cross-source/senmayo-sasp.tsv');
const diseaseTsvUrl = isPages ? sitePath('data/age-disease-proxies.tsv') : sitePath('api/v1/export/cross-source/age-disease-proxies.tsv');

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
];

export default function TargetWorkbench() {
  const [data, setData] = useState<CrossSourceIndex>();
  const [failed, setFailed] = useState(false);
  const [filters, setFilters] = useState<FilterState>(defaultFilters);
  const [limit, setLimit] = useState(pageSize);
  const [pinnedIds, setPinnedIds] = useState<Set<string>>(() => new Set());

  useEffect(() => {
    setPinnedIds(new Set(readShortlist().map(g => g.id)));
    return subscribeShortlist(items => setPinnedIds(new Set(items.map(g => g.id))));
  }, []);

  useEffect(() => {
    let active = true;
    api.crossSource()
      .then(result => { if (active) setData(result); })
      .catch(() => { if (active) setFailed(true); });
    const params = new URLSearchParams(location.search);
    const patch: Partial<FilterState> = {};
    const qParam = params.get('q')?.trim();
    const disParam = params.get('disease')?.trim();
    const procParam = params.get('process')?.trim();
    const clinParam = params.get('clinical')?.trim();
    const smParam = params.get('senmayo')?.trim();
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

  return <div className="targets-shell">
    <p className="mode-guide">
      <strong>Start fast:</strong> Pick a research preset below or filter by search, clinical stage, age disease or hallmark. Open <em>More evidence filters</em> for genetics, senescence, safety and probe rules.
    </p>
    <div className="target-presets">
      <span>Research presets:</span>
      {presets.map(preset => (
        <button key={preset.label} type="button" onClick={() => update({ ...defaultFilters, ...preset.apply() })}>
          {preset.label}
        </button>
      ))}
      <button type="button" onClick={() => update(defaultFilters)}>Reset filters</button>
    </div>

    <div className="target-filters" role="region" aria-label="Target filter criteria">
      <label>Gene, drug, ClinVar disease or population
        <input type="search" value={filters.q} placeholder="e.g. FOXO3, Werner, NAVITOCLAX" onChange={e => update({ q: e.target.value })} />
      </label>
      <label>Clinical drugs &amp; tractability (Open Targets)
        <select value={filters.clinicalStage} onChange={e => update({ clinicalStage: e.target.value as FilterState['clinicalStage'] })}>
          <option value="">Any ({allTargets.length})</option>
          <option value="approved">Approved drug ({allTargets.filter(r => r.clinical?.max_clinical_stage === 'APPROVAL').length})</option>
          <option value="non_oncology_approved">Non-oncology approved / Ph4 ({allTargets.filter(r => r.clinical?.indication_scope === 'non_oncology_approved').length})</option>
          <option value="non_oncology_clinical">Any non-oncology clinical ({allTargets.filter(r => r.clinical?.indication_scope === 'non_oncology_approved' || r.clinical?.indication_scope === 'non_oncology_clinical').length})</option>
          <option value="oncology_only">Oncology-only clinical caution ({allTargets.filter(r => r.clinical?.indication_scope === 'oncology_only').length})</option>
          <option value="clinical">Clinical-stage drug ({allTargets.filter(r => (r.clinical?.clinical_drug_count ?? 0) > 0).length})</option>
          <option value="sm_tractable">Small-molecule tractable ({allTargets.filter(r => r.clinical?.sm_tractable).length})</option>
          <option value="ab_tractable">Antibody tractable ({allTargets.filter(r => r.clinical?.ab_tractable).length})</option>
        </select>
      </label>
      <label>Age-related disease proxy (Open Targets)
        <select value={filters.disease} onChange={e => update({ disease: e.target.value })}>
          <option value="">Any</option>
          <option value="multi3">Pleiotropic: 3+ age diseases ({allTargets.filter(r => (r.age_disease_count ?? 0) >= 3).length})</option>
          <option value="any">Any of 12 age diseases ({allTargets.filter(r => (r.age_disease_count ?? 0) > 0).length})</option>
          {(data.age_diseases ?? []).map(d => <option key={d.id} value={d.id}>{d.name} ({d.gene_count})</option>)}
        </select>
      </label>
      <label>Reactome aging process
        <select value={filters.process} onChange={e => update({ process: e.target.value })}>
          <option value="">All 14 processes</option>
          {data.processes.map(p => <option key={p.id} value={p.id}>{p.name}</option>)}
        </select>
      </label>
      <label>Sort by
        <select value={filters.sort} onChange={e => update({ sort: e.target.value as SortKey })}>
          <option value="layers">Evidence layers (10-layer coverage)</option>
          <option value="clinical">Clinical drug stage and count</option>
          <option value="causal">SIGNOR causal targets (out-degree)</option>
          <option value="longevitymap">LongevityMap significant studies</option>
          <option value="switchpoints">Opposing-senescence reactions</option>
          <option value="biogrid">BioGRID physical partners</option>
          <option value="symbol">Gene symbol (A to Z)</option>
        </select>
      </label>

      <details className="more-filters">
        <summary>
          More evidence filters (genetics, senescence, SASP, safety and probes)
          {advancedCount > 0 && <span className="adv-badge">{advancedCount} active</span>}
        </summary>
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
        </div>
      </details>
    </div>

    {activeChips.length > 0 && (
      <div className="active-chips" role="region" aria-label="Active filters">
        <span>Active filters:</span>
        {activeChips.map(chip => (
          <button key={chip.key} type="button" className="filter-chip" onClick={chip.clear} aria-label={`Remove filter ${chip.label}`}>
            {chip.label} <span aria-hidden="true">x</span>
          </button>
        ))}
        <button type="button" onClick={() => update(defaultFilters)}>Clear all</button>
      </div>
    )}

    <div className="target-bar">
      <p role="status"><strong>{countLabel(filtered.length, 'human aging target')}</strong> matched across 10 independent source layers.</p>
      <div className="target-actions">
        {filtered.length > 0 && filtered.length <= 60 && (
          <>
            <a href={sitePath('enrich/?genes=' + encodeURIComponent(cohortSymbols.join(',')))}>Enrich cohort ({cohortSymbols.length})</a>
            <a href={atlasSelectionPath(cohortIds, true)}>View cohort on Atlas</a>
          </>
        )}
        <button type="button" disabled={!filtered.length} onClick={exportFiltered}>Download filtered (TSV)</button>
        <a href={tsvUrl} download="target-profiles.tsv">All profiles (TSV)</a>
        <a href={clinTsvUrl} download="clinical-tractability.tsv">Clinical table (TSV)</a>
        <a href={senmayoTsvUrl} download="senmayo-sasp.tsv">SenMayo SASP (TSV)</a>
        <a href={diseaseTsvUrl} download="age-disease-proxies.tsv">Age diseases (TSV)</a>
      </div>
    </div>

    {filtered.length > 0 ? <>
      <div className="table-scroll"><table className="data-table target-table" aria-label="Multi-layer human aging targets">
        <thead><tr>
          <th scope="col">Gene</th>
          <th scope="col">Layers</th>
          <th scope="col">Clinical drugs &amp; safety (Open Targets)</th>
          <th scope="col">Human genetics &amp; ClinVar</th>
          <th scope="col">Senescence &amp; expression</th>
          <th scope="col">Causal &amp; compounds</th>
        </tr></thead>
        <tbody>{filtered.slice(0, limit).map(row => {
          const cl = row.clinical;
          const mods = [cl?.sm_tractable && 'SM', cl?.ab_tractable && 'AB', cl?.protac_tractable && 'PROTAC'].filter(Boolean);
          return <tr key={row.id}>
            <th scope="row">
              <a href={sitePath(`?view=atlas&node=${encodeURIComponent(row.id)}`)}>{row.symbol}</a>
              <small>NCBI {row.entrez}{row.genage_basis ? ` | GenAge: ${row.genage_basis}` : ''}</small>
              <div className="row-actions">
                <button
                  type="button"
                  className={pinnedIds.has(row.id) ? 'pin-btn pinned' : 'pin-btn'}
                  aria-pressed={pinnedIds.has(row.id)}
                  onClick={() => toggleShortlistGene({ id: row.id, symbol: row.symbol })}
                >
                  {pinnedIds.has(row.id) ? 'Pinned' : 'Pin'}
                </button>
                <a href={sitePath(`cascade/?gene=${encodeURIComponent(row.symbol)}&action=inhibit`)}>Cascade</a>
                <a href={entityPath(row.id)}>Records</a>
                <button type="button" onClick={() => {
                  const doc = buildTargetDossierMarkdown(data, row.id);
                  if (doc) downloadText(doc.markdown, 'text/markdown;charset=utf-8', `halo-dossier-${doc.symbol.toLowerCase()}.md`);
                }}>Dossier</button>
              </div>
            </th>
            <td><strong>{row.layer_count ?? 0}/10</strong></td>
            <td>
              {cl && cl.clinical_drug_count > 0 ? <>
                <span className={`stage-tag ${cl.max_clinical_stage === 'APPROVAL' ? 'stage-approved' : 'stage-clinical'}`}>
                  {formatStage(cl.max_clinical_stage) || 'Clinical'} ({cl.clinical_drug_count})
                </span>
                {cl.indication_scope === 'oncology_only' && <small>Oncology-only trials (chronic caution)</small>}
                {cl.indication_scope === 'non_oncology_approved' && <small>Non-oncology approved ({cl.non_oncology_drug_count} drugs)</small>}
                {cl.indication_scope === 'non_oncology_clinical' && <small>Non-oncology clinical ({cl.non_oncology_drug_count} drugs)</small>}
                {cl.top_drugs.length > 0 && <small>{cl.top_drugs.slice(0, 2).map(d => d.name).join(', ')}</small>}
              </> : <small>{mods.length ? `Tractable: ${mods.join(', ')}` : 'No clinical drug'}</small>}
              {cl && <small>
                {cl.is_essential === true ? 'DepMap essential' : cl.is_essential === false ? 'Non-essential' : 'Essentiality n/a'}
                {cl.gnomad_loeuf != null ? `; LOEUF ${cl.gnomad_loeuf.toFixed(2)}` : ''}
                {cl.safety_liability_count > 0 ? `; ${cl.safety_liability_count} safety flag${cl.safety_liability_count === 1 ? '' : 's'}` : '; 0 safety flags'}
              </small>}
              {cl && (cl.hq_probes?.length ?? 0) > 0 && (
                <small>HQ probes: {cl.hq_probes!.slice(0, 2).join(', ')}</small>
              )}
              {row.mouse_ko && (
                <small>
                  Mouse KO (IMPC/MGI): {row.mouse_ko.developmental_lethal ? 'Lethal' : 'Viable'}
                  {row.mouse_ko.lifespan_extended ? ' | Extended life' : row.mouse_ko.premature_aging_or_short_life ? ' | Short life/aging' : ''}
                  {` (${row.mouse_ko.phenotype_count} phen.)`}
                </small>
              )}
              {row.tissue_expression && (
                <small>
                  GTEx: {row.tissue_expression.breadth.replaceAll('_', ' ')}
                  {row.tissue_expression.top_organ ? ` | Top: ${row.tissue_expression.top_organ} (${row.tissue_expression.top_organ_tpm} TPM)` : ''}
                </small>
              )}
            </td>
            <td>
              {row.longevitymap ? <>
                <strong>LM: {row.longevitymap.significant} sig</strong> / {row.longevitymap.studies}
              </> : <small>No LongevityMap</small>}
              {cl && cl.clinvar_count > 0 && (
                <small>ClinVar ({cl.clinvar_count}): {cl.clinvar_diseases.slice(0, 2).join('; ')}</small>
              )}
              {(row.age_diseases?.length ?? 0) > 0 && (
                <small>Age diseases ({row.age_diseases!.length}): {row.age_diseases!.slice(0, 3).map(d => d.name).join(', ')}</small>
              )}
            </td>
            <td>
              {row.cellage_effect
                ? <span>{row.cellage_effect} ({row.cellage_cancer === 'No' ? 'non-cancer' : row.cellage_cancer === 'Yes' ? 'cancer' : 'mixed'})</span>
                : <small>No CellAge study</small>}
              {row.expression_signature && (
                <small className={`sig-tag sig-${row.expression_signature.direction}`}>
                  {row.expression_signature.direction} (p={formatP(row.expression_signature.p_value)})
                </small>
              )}
              {row.senmayo && (
                <small className="da-badge">SenMayo SASP: {row.senmayo.state}</small>
              )}
            </td>
            <td>
              <span>SIGNOR: {row.causal_in ?? 0} in, {row.causal_out ?? 0} out</span>
              <small>{row.switchpoint_count ?? 0} switchpoints; {row.chemical_count ?? 0} SIGNOR chem</small>
              {row.has_drugage && <small className="da-badge">DrugAge lifespan compound</small>}
            </td>
          </tr>;
        })}</tbody>
      </table></div>
      {limit < filtered.length && <p><button type="button" onClick={() => setLimit(limit + pageSize)}>Show more targets ({filtered.length - limit} remaining)</button></p>}
    </> : <p>No targets match all selected criteria.</p>}
  </div>;
}
