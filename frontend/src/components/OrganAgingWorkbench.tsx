import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type GeneProfile, type NiaItpOutcome } from '../lib/api';
import { downloadText } from '../lib/download';
import { buildOrganPairDossierMarkdown, buildRegimenDossierMarkdown } from '../lib/dossier';
import { buildDrugComparisonMarkdown, buildDrugScorecard, buildDrugScorecardMarkdown, compareDrugs } from '../lib/drugScorecard';
import { buildLincsLookup, canonicalCompoundKey, formatClinicalStage, formatCompoundName } from '../lib/enrichment';
import { BALANCE_ORGANS, solveOptimalRegimens, solveOrganDrugBalance, type BalanceOrganKey, type RegimenGoal } from '../lib/organBalance';
import { entityPath, sitePath } from '../lib/site';

type ViewTab = 'organs' | 'balance' | 'sex' | 'cases';
type OrganKey = 'brain' | 'heart' | 'vascular' | 'lung' | 'liver' | 'kidney' | 'muscle' | 'adipose' | 'immune' | 'skin';

const ORGAN_SHORT: Record<BalanceOrganKey, string> = {
  brain: 'Brn',
  heart: 'Hrt',
  vascular: 'Vas',
  lung: 'Lng',
  liver: 'Lvr',
  kidney: 'Kdn',
  muscle: 'Msc',
  adipose: 'Adp',
  immune: 'Imm',
  skin: 'Skn',
};

const ANCHOR_PRESETS = [
  { value: 'dexamethasone', label: 'Dexamethasone (rev 5, agg 3)' },
  { value: 'rapamycin', label: 'Rapamycin / Sirolimus (rev 1, agg 3)' },
  { value: 'metformin', label: 'Metformin (rev 4, agg 2)' },
  { value: 'alpelisib', label: 'Alpelisib (rev 4, agg 1)' },
  { value: 'trametinib', label: 'Trametinib (rev 2, agg 1)' },
  { value: 'dasatinib', label: 'Dasatinib (rev 3, agg 4)' },
];

const COMPARE_DRUG_PRESETS = [
  'Rapamycin',
  'Metformin',
  'Doxycycline',
  'Dexamethasone',
  'Anakinra',
  'Calcitriol',
  'Dasatinib',
  'Navitoclax',
  'Fisetin',
  'Quercetin',
  'Trametinib',
  'Alpelisib',
];

interface OrganMeta {
  key: OrganKey;
  label: string;
  plasmaClockNames: string[];
  gtexPrefixes: string[];
  lineages: string[];
  summary: string;
}

const ORGANS: OrganMeta[] = [
  {
    key: 'brain',
    label: 'Brain',
    plasmaClockNames: ['Brain'],
    gtexPrefixes: ['Brain', 'Nerve'],
    lineages: ['neural'],
    summary: 'Neurodegeneration, synaptic maintenance and blood-brain barrier aging.',
  },
  {
    key: 'heart',
    label: 'Heart',
    plasmaClockNames: ['Heart'],
    gtexPrefixes: ['Heart'],
    lineages: ['cardiac_muscle'],
    summary: 'Cardiomyocyte stress, fibrosis and cardiac hypertrophy pathways.',
  },
  {
    key: 'vascular',
    label: 'Vascular',
    plasmaClockNames: ['Artery'],
    gtexPrefixes: ['Artery'],
    lineages: ['vascular'],
    summary: 'Endothelial senescence, arterial stiffness and atherosclerosis.',
  },
  {
    key: 'lung',
    label: 'Lung',
    plasmaClockNames: ['Lung'],
    gtexPrefixes: ['Lung'],
    lineages: ['pulmonary'],
    summary: 'Alveolar epithelial senescence, pulmonary fibrosis and SASP remodeling.',
  },
  {
    key: 'liver',
    label: 'Liver',
    plasmaClockNames: ['Liver'],
    gtexPrefixes: ['Liver'],
    lineages: ['metabolic_hepatic'],
    summary: 'Metabolic homeostasis, lipid synthesis and hepatocyte regeneration.',
  },
  {
    key: 'kidney',
    label: 'Kidney',
    plasmaClockNames: ['Kidney'],
    gtexPrefixes: ['Kidney'],
    lineages: ['renal'],
    summary: 'Renal tubular senescence, chronic kidney decline and fibrosis.',
  },
  {
    key: 'muscle',
    label: 'Muscle',
    plasmaClockNames: ['Muscle'],
    gtexPrefixes: ['Muscle'],
    lineages: ['cardiac_muscle'],
    summary: 'Sarcopenia, mitochondrial biogenesis and skeletal muscle repair.',
  },
  {
    key: 'adipose',
    label: 'Adipose',
    plasmaClockNames: ['Adipose'],
    gtexPrefixes: ['Adipose'],
    lineages: ['stromal_fibroblast'],
    summary: 'Visceral fat senescence, adipokine signaling and insulin resistance.',
  },
  {
    key: 'immune',
    label: 'Immune',
    plasmaClockNames: ['Immune'],
    gtexPrefixes: ['Whole_Blood', 'Spleen', 'Cells_EBV'],
    lineages: ['immune'],
    summary: 'Inflammaging, immunosenescence and innate cytokine signaling.',
  },
  {
    key: 'skin',
    label: 'Skin',
    plasmaClockNames: ['Skin'],
    gtexPrefixes: ['Skin'],
    lineages: ['stromal_fibroblast', 'stem_progenitor'],
    summary: 'Dermal fibroblast senescence, barrier repair and photoaging.',
  },
];

type TargetEntry = GeneProfile & { entrez: string };

function formatStage(stage?: string | null): string {
  if (!stage) return 'Preclinical';
  if (stage === 'APPROVAL') return 'Approved';
  return stage.replace('PHASE_', 'Phase ').replace('_', '/');
}

function prettyDrugName(raw: string): string {
  const formatted = formatCompoundName(raw);
  return /^[a-z]/.test(formatted) ? formatted[0].toUpperCase() + formatted.slice(1) : formatted;
}

function matchesGtexTissue(tissue: string, prefixes: string[]): boolean {
  const norm = tissue.toLowerCase();
  return prefixes.some(p => norm.startsWith(p.toLowerCase()));
}

export default function OrganAgingWorkbench() {
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [failed, setFailed] = useState(false);
  const [tab, setTab] = useState<ViewTab>('organs');
  const [selectedOrgan, setSelectedOrgan] = useState<OrganKey>('brain');
  const [sexSearch, setSexSearch] = useState('');
  const [sexClinicalOnly, setSexClinicalOnly] = useState(false);
  const [sexPqtlOnly, setSexPqtlOnly] = useState(false);
  const [itpFilter, setItpFilter] = useState<'all' | 'positive' | 'sex_dimorphic' | 'non_significant'>('all');
  const [balanceAnchor, setBalanceAnchor] = useState('');
  const [balanceOrgan, setBalanceOrgan] = useState('');
  const [balanceSearch, setBalanceSearch] = useState('');
  const [balanceClinicalOnly, setBalanceClinicalOnly] = useState(true);
  const [balanceNonOncOnly, setBalanceNonOncOnly] = useState(false);
  const [balanceZeroAgg, setBalanceZeroAgg] = useState(false);
  const [balanceExcludeBoxed, setBalanceExcludeBoxed] = useState(false);
  const [balanceExerciseFilter, setBalanceExerciseFilter] = useState<'all' | 'exercise_mimetic' | 'no_disuse_mimic'>('all');
  const [balanceBbbFilter, setBalanceBbbFilter] = useState<'' | 'BBB+' | 'BBB-'>('');
  const [balanceSenolyticFilter, setBalanceSenolyticFilter] = useState<'' | 'peer_reviewed' | 'any_senolytic' | 'negative'>('');
  const [balanceView, setBalanceView] = useState<'audit' | 'regimens'>('audit');
  const [regimenGoal, setRegimenGoal] = useState<RegimenGoal>('whole_body');
  const [regimenApprovedOnly, setRegimenApprovedOnly] = useState(true);
  const [regimenNonOncOnly, setRegimenNonOncOnly] = useState(false);
  const [regimenExcludeBoxed, setRegimenExcludeBoxed] = useState(true);
  const [selectedDrug, setSelectedDrug] = useState<string | null>(null);
  const [compareDrug, setCompareDrug] = useState<string>('');

  useEffect(() => {
    if (!selectedDrug) return;
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') {
        setSelectedDrug(null);
        setCompareDrug('');
        const url = new URL(location.href);
        url.searchParams.delete('drug');
        url.searchParams.delete('compare');
        history.replaceState(null, '', url);
      }
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [selectedDrug]);

  useEffect(() => {
    let active = true;
    api.crossSource()
      .then(data => { if (active) setCross(data); })
      .catch(() => { if (active) setFailed(true); });
    const params = new URLSearchParams(location.search);
    const v = params.get('view');
    if (v === 'organs' || v === 'balance' || v === 'sex' || v === 'cases') setTab(v);
    const org = params.get('organ') as OrganKey | null;
    if (org && ORGANS.some(o => o.key === org)) setSelectedOrgan(org);
    const anc = params.get('anchor')?.trim();
    if (anc) {
      setBalanceAnchor(anc);
      if (!v) setTab('balance');
    }
    const modeParam = params.get('mode')?.trim();
    if (modeParam === 'regimens') {
      setBalanceView('regimens');
      if (!v) setTab('balance');
    }
    const goalParam = params.get('goal')?.trim();
    if (goalParam === 'whole_body' || goalParam === 'brain_cns' || goalParam === 'senomorphic') {
      setRegimenGoal(goalParam);
      if (!modeParam && v === 'balance') setBalanceView('regimens');
    }
    const drugParam = params.get('drug')?.trim();
    if (drugParam) {
      setSelectedDrug(drugParam);
      if (!v) setTab('balance');
    }
    const cmpParam = params.get('compare')?.trim();
    if (cmpParam) {
      setCompareDrug(cmpParam);
    }
    return () => { active = false; };
  }, []);

  const syncUrl = (
    nextTab: ViewTab,
    nextOrgan: OrganKey,
    nextAnchor = balanceAnchor,
    nextBalanceView: 'audit' | 'regimens' = balanceView,
    nextGoal: RegimenGoal = regimenGoal,
  ) => {
    const url = new URL(location.href);
    if (nextTab === 'organs') url.searchParams.delete('view');
    else url.searchParams.set('view', nextTab);
    if (nextTab === 'organs' && nextOrgan !== 'brain') url.searchParams.set('organ', nextOrgan);
    else url.searchParams.delete('organ');
    if (nextTab === 'balance' && nextBalanceView === 'regimens') {
      url.searchParams.set('mode', 'regimens');
      url.searchParams.set('goal', nextGoal);
      url.searchParams.delete('anchor');
    } else {
      url.searchParams.delete('mode');
      url.searchParams.delete('goal');
      if (nextTab === 'balance' && nextAnchor.trim()) url.searchParams.set('anchor', nextAnchor.trim());
      else url.searchParams.delete('anchor');
    }
    history.replaceState(null, '', url);
  };

  const openDrugScorecard = (compound: string, compareWith = '') => {
    setSelectedDrug(compound);
    setCompareDrug(compareWith);
    const url = new URL(location.href);
    url.searchParams.set('drug', compound);
    if (compareWith) url.searchParams.set('compare', compareWith);
    else url.searchParams.delete('compare');
    history.replaceState(null, '', url);
  };

  const setComparePartner = (partner: string) => {
    setCompareDrug(partner);
    const url = new URL(location.href);
    if (partner) url.searchParams.set('compare', partner);
    else url.searchParams.delete('compare');
    history.replaceState(null, '', url);
  };

  const closeDrugScorecard = () => {
    setSelectedDrug(null);
    setCompareDrug('');
    const url = new URL(location.href);
    url.searchParams.delete('drug');
    url.searchParams.delete('compare');
    history.replaceState(null, '', url);
  };

  const targets = useMemo<TargetEntry[]>(() => {
    if (!cross) return [];
    return Object.entries(cross.gene_profiles).map(([entrez, prof]) => ({ entrez, ...prof }));
  }, [cross]);

  const organStats = useMemo(() => {
    return ORGANS.map(org => {
      const enriched = targets.filter(t => {
        const te = t.tissue_expression;
        if (!te) return false;
        return te.top_organ === org.key || te.enriched_organs.includes(org.key);
      });
      const nonOncClinical = enriched.filter(t =>
        t.clinical?.indication_scope === 'non_oncology_approved' || t.clinical?.indication_scope === 'non_oncology_clinical',
      );
      const plasmaClock = targets.filter(t => {
        const oc = t.plasma_biomarker?.organ_clock;
        return oc ? org.plasmaClockNames.some(n => oc.toLowerCase() === n.toLowerCase()) : false;
      });
      const wangOrganClock = targets.filter(t => {
        const mc = t.multi_ancestry_clock;
        if (!mc || !mc.in_organ_clock) return false;
        return mc.clock_organs.some(c => org.plasmaClockNames.some(n => c.toLowerCase() === n.toLowerCase()));
      });
      const gtexAging = targets.filter(t =>
        (t.aging_transcriptomics?.gtex_top_tissues ?? []).some(gt => matchesGtexTissue(gt.tissue, org.gtexPrefixes)),
      );
      const colocGenes = targets.filter(t =>
        (t.ukb_pqtl?.gtex_coloc_tissues ?? []).some(gt => matchesGtexTissue(gt, org.gtexPrefixes)),
      );
      return {
        ...org,
        enriched,
        nonOncClinical,
        plasmaClock,
        wangOrganClock,
        gtexAging,
        colocGenes,
      };
    });
  }, [targets]);

  const activeOrgan = useMemo(
    () => organStats.find(o => o.key === selectedOrgan) ?? organStats[0],
    [organStats, selectedOrgan],
  );

  const activeOrganTargets = useMemo(() => {
    if (!activeOrgan) return [];
    return [...activeOrgan.enriched].sort((a, b) => {
      const aNonOnc = (a.clinical?.indication_scope === 'non_oncology_approved' || a.clinical?.indication_scope === 'non_oncology_clinical') ? 1 : 0;
      const bNonOnc = (b.clinical?.indication_scope === 'non_oncology_approved' || b.clinical?.indication_scope === 'non_oncology_clinical') ? 1 : 0;
      const aClin = (a.clinical?.clinical_drug_count ?? 0) > 0 ? 1 : 0;
      const bClin = (b.clinical?.clinical_drug_count ?? 0) > 0 ? 1 : 0;
      const aTpm = a.tissue_expression?.organs?.[activeOrgan.key] ?? 0;
      const bTpm = b.tissue_expression?.organs?.[activeOrgan.key] ?? 0;
      return (bNonOnc - aNonOnc)
        || (bClin - aClin)
        || ((b.layer_count ?? 0) - (a.layer_count ?? 0))
        || (bTpm - aTpm)
        || a.symbol.localeCompare(b.symbol);
    });
  }, [activeOrgan]);

  const activeOrganDrugs = useMemo(() => {
    if (!activeOrgan || !cross?.clinical_drugs?.length) return [];
    const organGeneIds = new Set(activeOrgan.enriched.map(g => g.id));
    const profById = new Map(targets.map(t => [t.id, t]));
    const lincsLookup = buildLincsLookup(cross);
    // Exclude the target organ's own primary cell type when computing off-target cross-organ exposure.
    const ownCell: Partial<Record<OrganKey, string>> = {
      brain: 'brain_neurons',
      heart: 'cardiomyocytes',
      liver: 'hepatocytes',
    };
    const criticalCells: readonly [string, string][] = [
      ['platelets', 'Platelets'],
      ['cardiomyocytes', 'Cardiomyocytes'],
      ['brain_neurons', 'Brain neurons'],
      ['hepatocytes', 'Hepatocytes'],
    ];
    const stageRank = (s: string) => (s === 'APPROVAL' || s === 'PHASE_4' ? 4 : s === 'PHASE_3' ? 3 : s.startsWith('PHASE_2') ? 2 : 1);
    const byName = new Map<string, {
      compound: string;
      label: string;
      max_stage: string;
      non_oncology: boolean;
      organTargets: { symbol: string; id: string; polarity: string }[];
      otherTargetCount: number;
      risk: 'low' | 'moderate' | 'high';
      flags: string[];
      lincsOrganScore: number | null;
      lincsReverses: string[];
      lincsAggravates: string[];
    }>();

    for (const drug of cross.clinical_drugs) {
      const hitTargets = drug.targets.filter(t => organGeneIds.has(t.gene_id));
      if (!hitTargets.length) continue;
      const label = formatCompoundName(drug.compound);
      const key = label.toLowerCase();
      if (byName.has(key)) continue;
      const highFlags: string[] = [];
      const modFlags: string[] = [];
      for (const t of drug.targets) {
        const prof = profById.get(t.gene_id);
        if (!prof) continue;
        for (const [cellKey, cellLabel] of criticalCells) {
          if (cellKey === ownCell[activeOrgan.key]) continue;
          const ncpm = Number(prof.single_cell?.cells?.[cellKey] ?? 0);
          if (ncpm >= 50) highFlags.push(`${cellLabel} ${Math.round(ncpm)} nCPM (${prof.symbol})`);
          else if (ncpm >= 15) modFlags.push(`${cellLabel} ${Math.round(ncpm)} nCPM (${prof.symbol})`);
        }
        if ((prof.clinical_trials?.safety_stopped ?? 0) > 0) {
          highFlags.push(`Safety-stopped trial (${prof.symbol})`);
        }
        if (t.polarity === 'inhibits' && prof.clinical?.is_essential === true) {
          modFlags.push(`Essential (${prof.symbol})`);
        }
      }
      const risk: 'low' | 'moderate' | 'high' = highFlags.length > 0 || modFlags.length >= 2
        ? 'high'
        : modFlags.length === 1
          ? 'moderate'
          : 'low';
      const lincsRec = lincsLookup.get(canonicalCompoundKey(drug.compound));
      const lincsOrganScore = lincsRec && activeOrgan.key in lincsRec.organ_scores
        ? lincsRec.organ_scores[activeOrgan.key]
        : null;
      byName.set(key, {
        compound: drug.compound,
        label,
        max_stage: drug.max_stage,
        non_oncology: drug.non_oncology,
        organTargets: hitTargets.map(t => ({ symbol: t.symbol, id: t.gene_id, polarity: t.polarity })),
        otherTargetCount: drug.targets.length - hitTargets.length,
        risk,
        flags: [...new Set([...highFlags, ...modFlags])].slice(0, 2),
        lincsOrganScore,
        lincsReverses: lincsRec?.reverses_organs ?? [],
        lincsAggravates: lincsRec?.aggravates_organs ?? [],
      });
    }
    const riskOrder = { low: 0, moderate: 1, high: 2 };
    return [...byName.values()].sort((a, b) =>
      Number(b.non_oncology) - Number(a.non_oncology)
      || riskOrder[a.risk] - riskOrder[b.risk]
      || stageRank(b.max_stage) - stageRank(a.max_stage)
      || b.organTargets.length - a.organTargets.length
      || a.label.localeCompare(b.label),
    );
  }, [activeOrgan, cross, targets]);

  const activeOrganSig = useMemo(() => {
    if (!activeOrgan || !cross?.organ_aging_signatures) return null;
    return cross.organ_aging_signatures[activeOrgan.key] ?? null;
  }, [activeOrgan, cross]);

  const symbolToId = useMemo(() => {
    const map = new Map<string, string>();
    for (const t of targets) map.set(t.symbol, t.id);
    return map;
  }, [targets]);

  const humanSexRows = useMemo(() => {
    const needle = sexSearch.trim().toLowerCase();
    return targets
      .filter(t => Boolean(t.ukb_pqtl?.sex_dimorphic))
      .filter(t => !sexClinicalOnly || (t.clinical?.clinical_drug_count ?? 0) > 0)
      .filter(t => !sexPqtlOnly || Boolean(t.ukb_pqtl?.has_cis_pqtl))
      .filter(t => !needle || t.symbol.toLowerCase().includes(needle))
      .sort((a, b) => ((b.ukb_pqtl?.age_sex_log10p ?? 0) - (a.ukb_pqtl?.age_sex_log10p ?? 0)) || a.symbol.localeCompare(b.symbol));
  }, [targets, sexSearch, sexClinicalOnly, sexPqtlOnly]);

  const itpRows = useMemo<NiaItpOutcome[]>(() => {
    const all = cross?.nia_itp_outcomes ?? [];
    if (itpFilter === 'all') return all;
    return all.filter(r => r.verdict === itpFilter);
  }, [cross, itpFilter]);

  const balanceResult = useMemo(() => {
    if (!cross) return null;
    return solveOrganDrugBalance(cross, {
      anchor: balanceAnchor,
      organ: balanceOrgan,
      clinicalOnly: balanceClinicalOnly,
      nonOncologyOnly: balanceNonOncOnly,
      zeroAggravation: balanceZeroAgg,
      excludeBoxedOrWithdrawn: balanceExcludeBoxed,
      exerciseFilter: balanceExerciseFilter,
      bbbFilter: balanceBbbFilter,
      senolyticFilter: balanceSenolyticFilter,
      search: balanceSearch,
      limit: 40,
    });
  }, [cross, balanceAnchor, balanceOrgan, balanceClinicalOnly, balanceNonOncOnly, balanceZeroAgg, balanceExcludeBoxed, balanceExerciseFilter, balanceBbbFilter, balanceSenolyticFilter, balanceSearch]);

  const regimenResult = useMemo(() => {
    if (!cross || balanceView !== 'regimens') return null;
    return solveOptimalRegimens(cross, {
      goal: regimenGoal,
      approvedOnly: regimenApprovedOnly,
      nonOncologyOnly: regimenNonOncOnly,
      excludeBoxedOrWithdrawn: regimenExcludeBoxed,
      limit: 15,
    });
  }, [cross, balanceView, regimenGoal, regimenApprovedOnly, regimenNonOncOnly, regimenExcludeBoxed]);

  const drugScorecard = useMemo(() => {
    if (!cross || !selectedDrug) return null;
    return buildDrugScorecard(cross, selectedDrug);
  }, [cross, selectedDrug]);

  const drugComparison = useMemo(() => {
    if (!cross || !selectedDrug || !compareDrug) return null;
    return compareDrugs(cross, selectedDrug, compareDrug);
  }, [cross, selectedDrug, compareDrug]);

  const caseStats = useMemo(() => {
    const discordantCount = targets.filter(t => t.aging_transcriptomics?.plasma_mrna_concordance === 'discordant').length;
    const saspDownCount = targets.filter(t => (t.perturbseq?.senmayo_net_suppression ?? 0) > 0).length;
    const saspUpCount = targets.filter(t => (t.perturbseq?.senmayo_net_suppression ?? 0) < 0).length;
    const cisNonOncCount = targets.filter(
      t => t.ukb_pqtl?.has_cis_pqtl && (t.clinical?.indication_scope === 'non_oncology_approved' || t.clinical?.indication_scope === 'non_oncology_clinical'),
    ).length;
    const itpNonSig = (cross?.nia_itp_outcomes ?? []).filter(r => r.verdict === 'non_significant').length;
    const bcl = targets.find(t => t.symbol === 'BCL2L1');
    const bclPlatelet = bcl?.single_cell?.top_cells?.find(c => c.cell.toLowerCase() === 'platelets')?.ncpm ?? 476.1;
    const mtor = targets.find(t => t.symbol === 'MTOR');
    return {
      discordantCount,
      saspDownCount,
      saspUpCount,
      cisNonOncCount,
      itpNonSig,
      bclPlatelet,
      mtorDe: mtor?.perturbseq?.de_gene_count ?? 3655,
      mtorSigConc: mtor?.perturbseq?.signor_concordant ?? 1,
      mtorSigTest: mtor?.perturbseq?.signor_tested ?? 6,
    };
  }, [targets, cross]);

  if (failed) return <p role="alert">Unable to load organ aging and sex-dimorphism data. <a href={sitePath('organs/')}>Retry</a></p>;
  if (!cross) return <p role="status">Loading organ aging, UKB-PPP sex-dimorphism and case studies...</p>;

  return (
    <div className="organs-shell">
      <div className="org-tabs" role="tablist" aria-label="Organ aging views">
        <button
          type="button"
          role="tab"
          aria-selected={tab === 'organs'}
          onClick={() => { setTab('organs'); syncUrl('organs', selectedOrgan); }}
        >
          10 human organs
        </button>
        <button
          type="button"
          role="tab"
          aria-selected={tab === 'balance'}
          onClick={() => { setTab('balance'); syncUrl('balance', selectedOrgan); }}
        >
          Cross-organ drug balance ({Object.keys(cross.lincs_l1000_drugs ?? {}).length})
        </button>
        <button
          type="button"
          role="tab"
          aria-selected={tab === 'sex'}
          onClick={() => { setTab('sex'); syncUrl('sex', selectedOrgan); }}
        >
          Human vs. mouse sex dimorphism ({targets.filter(t => t.ukb_pqtl?.sex_dimorphic).length} human)
        </button>
        <button
          type="button"
          role="tab"
          aria-selected={tab === 'cases'}
          onClick={() => { setTab('cases'); syncUrl('cases', selectedOrgan); }}
        >
          8 translational case studies
        </button>
      </div>

      {tab === 'organs' && activeOrgan && (
        <section aria-label="Organ aging explorer">
          <div className="organ-grid" role="group" aria-label="Select a human organ">
            {organStats.map(org => (
              <button
                key={org.key}
                type="button"
                className={`organ-card${org.key === activeOrgan.key ? ' is-active' : ''}`}
                aria-pressed={org.key === activeOrgan.key}
                onClick={() => { setSelectedOrgan(org.key); syncUrl('organs', org.key); }}
              >
                <div className="organ-card-top">
                  <strong>{org.label}</strong>
                  <span>{org.enriched.length} genes</span>
                </div>
                <div className="organ-card-meta">
                  <span>{org.nonOncClinical.length} non-onc clinical</span>
                  <span>{org.plasmaClock.length} plasma clock</span>
                  <span>{org.gtexAging.length} GTEx age-var</span>
                </div>
              </button>
            ))}
          </div>

          <div className="organ-detail">
            <div className="organ-detail-head">
              <div>
                <h2>{activeOrgan.label} aging biology</h2>
                <p className="muted">{activeOrgan.summary}</p>
              </div>
              <div className="organ-head-links">
                <a className="organ-link-btn" href={sitePath(`targets/?organ=${encodeURIComponent(activeOrgan.key)}`)}>
                  Filter all {activeOrgan.enriched.length} in Targets
                </a>
                {activeOrganSig && (activeOrganSig.up.length > 0 || activeOrganSig.down.length > 0) ? (
                  <a
                    className="organ-link-quiet"
                    href={sitePath(`enrich/?mode=signature&up=${encodeURIComponent(activeOrganSig.up.join(','))}&down=${encodeURIComponent(activeOrganSig.down.join(','))}&label=${encodeURIComponent(`GTEx v8 ${activeOrgan.label} aging (20-29 vs 30-79)`)}`)}
                  >
                    Find drugs reversing {activeOrgan.label} aging
                  </a>
                ) : (
                  <a
                    className="organ-link-quiet"
                    href={sitePath(`enrich/?genes=${encodeURIComponent(activeOrganTargets.slice(0, 40).map(g => g.symbol).join(','))}`)}
                  >
                    Enrich top {Math.min(40, activeOrganTargets.length)}
                  </a>
                )}
              </div>
            </div>

            <div className="organ-metrics">
              <div className="om-stat">
                <span className="om-val">{activeOrgan.enriched.length}</span>
                <span className="om-lbl">GTEx enriched HALO genes</span>
              </div>
              <div className="om-stat">
                <span className="om-val">{activeOrgan.nonOncClinical.length}</span>
                <span className="om-lbl">Non-oncology clinical targets</span>
              </div>
              <div className="om-stat">
                <span className="om-val">{activeOrgan.plasmaClock.length}</span>
                <span className="om-lbl">Oh 2023 organ plasma clock</span>
              </div>
              <div className="om-stat">
                <span className="om-val">{activeOrgan.gtexAging.length}</span>
                <span className="om-lbl">Yamamoto GTEx V8 age-var genes</span>
              </div>
              <div className="om-stat">
                <span className="om-val">{activeOrgan.colocGenes.length}</span>
                <span className="om-lbl">UKB cis-pQTL / GTEx coloc</span>
              </div>
            </div>

            {activeOrgan.plasmaClock.length > 0 && (
              <div className="organ-strip">
                <strong>Oh 2023 {activeOrgan.label} plasma aging clock biomarkers:</strong>{' '}
                {activeOrgan.plasmaClock.map((g, i) => (
                  <span key={g.id}>
                    {i > 0 && ', '}
                    <a href={entityPath(g.id)}>{g.symbol}</a> ({g.plasma_biomarker?.direction})
                  </span>
                ))}
              </div>
            )}

            {activeOrgan.wangOrganClock.length > 0 && (
              <div className="organ-strip">
                <strong>Wang 2026 multi-ancestry {activeOrgan.label} plasma clocks (UKB / CKB / NHS, N=48,393):</strong>{' '}
                {activeOrgan.wangOrganClock.map((g, i) => (
                  <span key={g.id}>
                    {i > 0 && ', '}
                    <a href={entityPath(g.id, 'risk-check')}>{g.symbol}</a>
                    {g.multi_ancestry_clock?.pc1_ukb != null ? ` (|PC1| ${Math.abs(g.multi_ancestry_clock.pc1_ukb).toFixed(2)})` : ''}
                  </span>
                ))}
              </div>
            )}

            {activeOrgan.key === 'brain' && cross?.sources?.brain_vulnerable_neurons && (
              <div className="organ-strip">
                <strong>SEA-AD 2024 human cortical single-cell vulnerability (Gabitto et al., CC BY 4.0):</strong>{' '}
                {cross.sources.brain_vulnerable_neurons.genes} HALO genes:{' '}
                <a href={sitePath('targets/?brain_seaad=dual_enriched')}>{cross.sources.brain_vulnerable_neurons.dual_enriched} dual Sst+Pvalb enriched</a>,{' '}
                <a href={sitePath('targets/?brain_seaad=dual_depleted')}>{cross.sources.brain_vulnerable_neurons.dual_depleted} dual Sst+Pvalb depleted</a>,{' '}
                <a href={sitePath('targets/?brain_seaad=microglia_plaque')}>{cross.sources.brain_vulnerable_neurons.microglia_plaque} microglia plaque-induced</a>,{' '}
                <a href={sitePath('targets/?brain_seaad=interferon_brain')}>{cross.sources.brain_vulnerable_neurons.interferon_brain} interferon-stimulated</a>.
              </div>
            )}

            {activeOrgan.key === 'heart' && cross?.sources?.heart_single_cell_aging && (
              <div className="organ-strip">
                <strong>Read 2024 human heart single-nucleus RNA + ATAC aging atlas (CC BY 4.0):</strong>{' '}
                {cross.sources.heart_single_cell_aging.genes} HALO genes ({cross.sources.heart_single_cell_aging.primary_snrna} primary snRNA, {cross.sources.heart_single_cell_aging.meta_snrna} 6-study meta-analysis, {cross.sources.heart_single_cell_aging.snatac_motif} snATAC motif TFs; 98.3% missed by GTEx bulk Heart):{' '}
                <a href={sitePath('targets/?organ_sc=heart_cardiomyocyte')}>{cross.sources.heart_single_cell_aging.cardiomyocyte_genes} cardiomyocytes</a>,{' '}
                <a href={sitePath('targets/?organ_sc=heart_fibroblast')}>{cross.sources.heart_single_cell_aging.fibroblast_genes} fibroblasts</a>,{' '}
                <a href={sitePath('targets/?organ_sc=heart_vascular')}>{cross.sources.heart_single_cell_aging.vascular_genes} vascular</a>,{' '}
                <a href={sitePath('targets/?organ_sc=heart_atac')}>{cross.sources.heart_single_cell_aging.snatac_motif} snATAC motifs</a>.
              </div>
            )}

            {activeOrgan.key === 'adipose' && cross?.sources?.adipose_single_cell_aging && (
              <div className="organ-strip">
                <strong>Whytock 2024 human white adipose single-nucleus aging atlas (CC BY 4.0):</strong>{' '}
                {cross.sources.adipose_single_cell_aging.genes} HALO genes ({cross.sources.adipose_single_cell_aging.whr_correlated} WHR-correlated; 97.9% missed by GTEx bulk Adipose):{' '}
                <a href={sitePath('targets/?organ_sc=adipose_preadipocyte')}>{cross.sources.adipose_single_cell_aging.preadipocyte_genes} pre-adipocytes</a>,{' '}
                <a href={sitePath('targets/?organ_sc=adipose_mature')}>{cross.sources.adipose_single_cell_aging.adipocyte_genes} mature adipocytes</a>,{' '}
                <a href={sitePath('targets/?organ_sc=adipose_stem')}>{cross.sources.adipose_single_cell_aging.stem_genes} stem</a>,{' '}
                <a href={sitePath('targets/?organ_sc=adipose_vascular')}>{cross.sources.adipose_single_cell_aging.vascular_genes} vascular</a>.
              </div>
            )}

            {activeOrgan.key === 'skin' && cross?.sources?.skin_single_cell_aging && (
              <div className="organ-strip">
                <strong>Sole-Boldo 2020 human dermal fibroblast single-cell aging atlas (CC BY 4.0):</strong>{' '}
                {cross.sources.skin_single_cell_aging.genes} HALO genes ({cross.sources.skin_single_cell_aging.bonferroni_sig} Bonferroni p_val_adj &lt; 0.05; 94.9% missed by GTEx bulk Skin):{' '}
                <a href={sitePath('targets/?organ_sc=skin_reticular')}>{cross.sources.skin_single_cell_aging.reticular_genes} secretory-reticular</a>,{' '}
                <a href={sitePath('targets/?organ_sc=skin_proinf')}>{cross.sources.skin_single_cell_aging.proinf_genes} pro-inflammatory</a>,{' '}
                <a href={sitePath('targets/?organ_sc=skin_papillary')}>{cross.sources.skin_single_cell_aging.papillary_genes} secretory-papillary</a>,{' '}
                <a href={sitePath('targets/?organ_sc=skin_mesenchymal')}>{cross.sources.skin_single_cell_aging.mesenchymal_genes} mesenchymal</a>.
              </div>
            )}

            {activeOrgan.key === 'vascular' && (cross?.sources?.heart_single_cell_aging || cross?.sources?.adipose_single_cell_aging || cross?.sources?.muscle_single_cell_aging) && (
              <div className="organ-strip">
                <strong>Cross-atlas human single-cell vascular aging compartments (CC BY 4.0):</strong>{' '}
                {cross?.sources?.heart_single_cell_aging && (
                  <><a href={sitePath('targets/?organ_sc=heart_vascular')}>{cross.sources.heart_single_cell_aging.vascular_genes} cardiac endothelium/mural (Read 2024)</a>,{' '}</>
                )}
                {cross?.sources?.adipose_single_cell_aging && (
                  <><a href={sitePath('targets/?organ_sc=adipose_vascular')}>{cross.sources.adipose_single_cell_aging.vascular_genes} adipose vascular (Whytock 2024)</a>,{' '}</>
                )}
                {cross?.sources?.muscle_single_cell_aging && (
                  <a href={sitePath('targets/?muscle_sc=vascular')}>skeletal muscle vascular (Kedlian 2024)</a>
                )}
                .
              </div>
            )}

            {activeOrganSig && (activeOrganSig.up.length > 0 || activeOrganSig.down.length > 0) && (
              <div className="organ-strip">
                <strong>GTEx v8 {activeOrgan.label} chronological aging signature (20-29 vs 30-79):</strong>{' '}
                <span>{activeOrganSig.up.length} up with age</span>
                {activeOrganSig.up.length > 0 && (
                  <span>
                    {' ('}
                    {(activeOrganSig.late_up.length ? activeOrganSig.late_up : activeOrganSig.up).slice(0, 6).map((sym, i) => {
                      const gid = symbolToId.get(sym);
                      return <span key={sym}>{i > 0 && ', '}{gid ? <a href={entityPath(gid)}>{sym}</a> : sym}</span>;
                    })}
                    {activeOrganSig.up.length > 6 ? `, +${activeOrganSig.up.length - 6} more` : ''})
                  </span>
                )}
                {'; '}
                <span>{activeOrganSig.down.length} down with age</span>
                {activeOrganSig.down.length > 0 && (
                  <span>
                    {' ('}
                    {(activeOrganSig.late_down.length ? activeOrganSig.late_down : activeOrganSig.down).slice(0, 6).map((sym, i) => {
                      const gid = symbolToId.get(sym);
                      return <span key={sym}>{i > 0 && ', '}{gid ? <a href={entityPath(gid)}>{sym}</a> : sym}</span>;
                    })}
                    {activeOrganSig.down.length > 6 ? `, +${activeOrganSig.down.length - 6} more` : ''})
                  </span>
                )}
                .
              </div>
            )}

            {activeOrgan.key === 'muscle' && cross?.sources?.muscle_single_cell_aging && (
              <div className="organ-strip">
                <strong>Kedlian 2024 human skeletal muscle single-cell aging atlas:</strong>{' '}
                {cross.sources.muscle_single_cell_aging.genes} HALO genes ({cross.sources.muscle_single_cell_aging.sc_genes} scRNA, {cross.sources.muscle_single_cell_aging.sn_genes} snRNA):{' '}
                <a href={sitePath('targets/?muscle_sc=musc')}>{cross.sources.muscle_single_cell_aging.musc_genes} MuSC stem cells</a>,{' '}
                <a href={sitePath('targets/?muscle_sc=myofibers')}>{cross.sources.muscle_single_cell_aging.myofiber_genes} myofibers</a>,{' '}
                <a href={sitePath('targets/?muscle_sc=nmj')}>{cross.sources.muscle_single_cell_aging.nmj_genes} NMJ/MTJ/Schwann</a>.
              </div>
            )}

            {activeOrganDrugs.length > 0 && (
              <details className="organ-drugs-box" open>
                <summary>
                  Clinical drugs targeting {activeOrgan.label} genes ({activeOrganDrugs.length})
                  <span className="organ-drugs-hint">Ranked by non-oncology status and low off-target organ exposure</span>
                </summary>
                <div className="table-scroll">
                  <table className="data-table organ-table" aria-label={`Clinical drugs targeting ${activeOrgan.label} aging genes`}>
                    <thead>
                      <tr>
                        <th scope="col">Drug</th>
                        <th scope="col">{activeOrgan.label} target(s)</th>
                        <th scope="col">Off-target safety</th>
                        <th scope="col">Signaling</th>
                      </tr>
                    </thead>
                    <tbody>
                      {activeOrganDrugs.slice(0, 8).map(d => (
                        <tr key={d.compound}>
                          <th scope="row">
                            <button
                              type="button"
                              className="drug-link-btn"
                              title={d.label !== d.compound ? `${d.compound} (open scorecard)` : 'Open translational drug scorecard'}
                              onClick={() => openDrugScorecard(d.compound)}
                            >
                              {d.label}
                            </button>
                            <small>
                              {formatClinicalStage(d.max_stage)}
                              {d.non_oncology ? ', non-oncology' : ', oncology-only'}
                            </small>
                          </th>
                          <td>
                            {d.organTargets.map((t, i) => (
                              <span key={`${t.id}-${t.polarity}`}>
                                {i > 0 && ', '}
                                <a href={entityPath(t.id, 'risk-check')}>{t.symbol}</a> ({t.polarity})
                              </span>
                            ))}
                            {d.otherTargetCount > 0 && <small>+{d.otherTargetCount} other atlas {d.otherTargetCount === 1 ? 'target' : 'targets'}</small>}
                          </td>
                          <td>
                            <span className={`org-risk org-risk-${d.risk}`}>
                              {d.risk === 'low' ? 'Low risk' : d.risk === 'moderate' ? 'Caution' : 'High risk'}
                            </span>
                            <small>{d.flags.length ? d.flags.join('; ') : 'No off-target HPA or trial flags'}</small>
                            {(d.lincsOrganScore !== null || d.lincsReverses.length > 0 || d.lincsAggravates.length > 0) && (
                              <small>
                                L1000:{' '}
                                {d.lincsOrganScore !== null
                                  ? `${activeOrgan.label} ${d.lincsOrganScore > 0 ? `+${d.lincsOrganScore}` : d.lincsOrganScore}`
                                  : 'profiled'}
                                {d.lincsAggravates.filter(o => o !== activeOrgan.key).length > 0
                                  ? `; aggravates ${d.lincsAggravates.filter(o => o !== activeOrgan.key).slice(0, 3).join(', ')}`
                                  : ''}
                              </small>
                            )}
                          </td>
                          <td>
                            <a href={sitePath(`cascade/?compound=${encodeURIComponent(d.compound)}&depth=2`)}>Inspect</a>
                            {' / '}
                            <a href={sitePath(`cascade/?tab=combo&a=${encodeURIComponent('compound:' + d.compound)}`)}>Pair</a>
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </details>
            )}

            <div className="table-scroll">
              <table className="data-table organ-table" aria-label={`${activeOrgan.label} enriched aging targets`}>
                <thead>
                  <tr>
                    <th scope="col">Gene</th>
                    <th scope="col">{activeOrgan.label} TPM</th>
                    <th scope="col">Clinical scope</th>
                    <th scope="col">HPA peak cell</th>
                    <th scope="col">Plasma / UKB cis-pQTL</th>
                    <th scope="col">CRISPRi knockdown</th>
                    <th scope="col">Risk check</th>
                  </tr>
                </thead>
                <tbody>
                  {activeOrganTargets.slice(0, 35).map(t => {
                    const tpm = t.tissue_expression?.organs?.[activeOrgan.key];
                    return (
                      <tr key={t.id}>
                        <th scope="row">
                          <a href={entityPath(t.id)}>{t.symbol}</a>
                          <small>{t.cellage_effect ? `${t.cellage_effect} senescence` : (t.genage_basis ? 'GenAge' : 'Atlas')}</small>
                        </th>
                        <td>{tpm != null ? tpm.toFixed(1) : 'n/a'}</td>
                        <td>
                          {t.clinical?.indication_scope
                            ? `${formatStage(t.clinical.max_clinical_stage)} (${t.clinical.indication_scope.replaceAll('_', ' ')})`
                            : formatStage(t.clinical?.max_clinical_stage)}
                        </td>
                        <td>
                          {t.single_cell
                            ? `${t.single_cell.top_cell_type} (${t.single_cell.top_ncpm.toFixed(0)} nCPM)`
                            : 'n/a'}
                        </td>
                        <td>
                          {t.plasma_biomarker ? `${t.plasma_biomarker.direction}` : 'Not in Oh2023'}
                          {t.ukb_pqtl?.has_cis_pqtl ? ` | pQTL ${t.ukb_pqtl.cis_pqtl_rsid ?? 'yes'}` : ''}
                        </td>
                        <td>
                          {t.perturbseq
                            ? `${t.perturbseq.primary_cell_line}: ${t.perturbseq.aging_genes_shifted} shifted (SASP ${t.perturbseq.senmayo_down}/${t.perturbseq.senmayo_up})`
                            : 'Not screened'}
                        </td>
                        <td>
                          <a href={sitePath(`entity/?id=${encodeURIComponent(t.id)}#risk-check`)}>Run risk check</a>
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          </div>
        </section>
      )}

      {tab === 'balance' && balanceResult && (
        <section aria-label="Cross-organ drug trade-off explorer" className="organ-detail">
          <div className="organ-detail-head">
            <div>
              <h2>Empirical cross-organ drug balance (GTEx v8 x NIH LINCS L1000)</h2>
              <p className="muted">
                {balanceResult.summary.cross_organ_tradeoffs} of {balanceResult.summary.total_compounds} profiled compounds reverse aging in at least one human organ while aggravating another. Audit zero-aggravation drugs or pick an anchor drug to solve for organ-balancing partners.
              </p>
            </div>
            {balanceView === 'audit' && balanceAnchor && (
              <button
                type="button"
                className="organ-link-quiet"
                onClick={() => { setBalanceAnchor(''); syncUrl('balance', selectedOrgan, '', 'audit'); }}
              >
                Show all drugs
              </button>
            )}
          </div>

          <div className="balance-mode-row" role="group" aria-label="Cross-organ drug explorer mode">
            <button
              type="button"
              aria-pressed={balanceView === 'audit'}
              onClick={() => { setBalanceView('audit'); syncUrl('balance', selectedOrgan, balanceAnchor, 'audit', regimenGoal); }}
            >
              Single-drug / Partner balance
            </button>
            <button
              type="button"
              aria-pressed={balanceView === 'regimens'}
              onClick={() => { setBalanceView('regimens'); syncUrl('balance', selectedOrgan, balanceAnchor, 'regimens', regimenGoal); }}
            >
              Optimal 2-drug clinical regimens
            </button>
          </div>

          {balanceView === 'regimens' && regimenResult && (
            <>
              <div className="sex-controls">
                <label>
                  Translational goal
                  <select
                    aria-label="Translational regimen goal"
                    value={regimenGoal}
                    onChange={e => {
                      const g = e.target.value as RegimenGoal;
                      setRegimenGoal(g);
                      syncUrl('balance', selectedOrgan, balanceAnchor, 'regimens', g);
                    }}
                  >
                    <option value="whole_body">Whole-body healthy aging (0 aggravated, muscle-sparing)</option>
                    <option value="brain_cns">Brain &amp; CNS protection (requires BBB+ brain reversal)</option>
                    <option value="senomorphic">Senomorphic &amp; muscle-sparing (maximizes SenMayo SASP)</option>
                  </select>
                </label>
                <label className="sex-check">
                  <input type="checkbox" checked={regimenApprovedOnly} onChange={e => setRegimenApprovedOnly(e.target.checked)} />
                  Approved / Phase 4 drugs only
                </label>
                <label className="sex-check">
                  <input type="checkbox" checked={regimenNonOncOnly} onChange={e => setRegimenNonOncOnly(e.target.checked)} />
                  Non-oncology only
                </label>
                <label className="sex-check">
                  <input type="checkbox" checked={regimenExcludeBoxed} onChange={e => setRegimenExcludeBoxed(e.target.checked)} />
                  Exclude boxed / withdrawn
                </label>
              </div>

              <div className="organ-strip">
                <strong>Deterministic 3-pillar clean regimen solver:</strong>{' '}
                Evaluated {regimenResult.eligible_clinical_drugs} eligible clinical drugs, yielding{' '}
                <strong>{regimenResult.total_clean_pairs} clean 2-drug pairs</strong> with zero shared targets, zero HPA single-cell overlap (&gt;= 15 nCPM), zero shared top-12 FDA FAERS signals, and zero shared ClinPGx PK/ADME clearance/transporter genes (diversity-capped at 2 appearances per drug).
              </div>

              {regimenResult.regimens.length > 0 ? (
                <div className="table-scroll">
                  <table className="data-table organ-table" aria-label="Optimal 2-drug clinical aging regimens">
                    <thead>
                      <tr>
                        <th scope="col">Clinical drug pair</th>
                        <th scope="col">Combined 10-organ balance</th>
                        <th scope="col">SASP, BBB &amp; MetaMEx</th>
                        <th scope="col">3-pillar safety</th>
                        <th scope="col">Action</th>
                      </tr>
                    </thead>
                    <tbody>
                      {regimenResult.regimens.map(reg => {
                        const a = reg.drug_a;
                        const b = reg.drug_b;
                        const labelA = formatCompoundName(a.compound);
                        const labelB = formatCompoundName(b.compound);
                        const slug = `${a.compound}-${b.compound}`.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
                        return (
                          <tr key={`${a.compound_key}__${b.compound_key}`}>
                            <th scope="row">
                              <span>
                                <button type="button" className="drug-link-btn" onClick={() => openDrugScorecard(a.compound)}>{labelA}</button>
                                {' + '}
                                <button type="button" className="drug-link-btn" onClick={() => openDrugScorecard(b.compound)}>{labelB}</button>
                              </span>
                              <small>
                                {formatClinicalStage(a.max_stage)}{a.targets.length ? ` (${a.targets.slice(0, 2).join(', ')})` : ''}
                                {' + '}
                                {formatClinicalStage(b.max_stage)}{b.targets.length ? ` (${b.targets.slice(0, 2).join(', ')})` : ''}
                              </small>
                            </th>
                            <td>
                              <div className="org-heatmap">
                                {BALANCE_ORGANS.map(o => {
                                  const v = reg.combined_scores[o];
                                  return (
                                    <span key={o} className={`ohm-cell ${v >= 2 ? 'ohm-pos' : v <= -2 ? 'ohm-neg' : 'ohm-neu'}`} title={`${o}: ${v > 0 ? `+${v}` : v}`}>
                                      {ORGAN_SHORT[o]} {v > 0 ? `+${v}` : v}
                                    </span>
                                  );
                                })}
                              </div>
                              <small>
                                {reg.combined_reverses.length} rev, {reg.combined_aggravates.length} agg (net {reg.combined_net >= 0 ? `+${reg.combined_net}` : reg.combined_net})
                              </small>
                            </td>
                            <td>
                              <strong>SASP net {reg.combined_senmayo_net >= 0 ? `+${reg.combined_senmayo_net}` : reg.combined_senmayo_net}</strong>
                              <small>
                                BBB: {a.bbb ? a.bbb.bbb_class : 'n/a'} / {b.bbb ? b.bbb.bbb_class : 'n/a'}
                                {reg.bbb_brain_covered ? ' [BBB+ brain covered]' : ''}
                              </small>
                              <small>
                                MetaMEx: {(a.exercise_concordance?.flag ?? 'neutral').replaceAll('_', ' ')} / {(b.exercise_concordance?.flag ?? 'neutral').replaceAll('_', ' ')}
                              </small>
                            </td>
                            <td>
                              <span className="org-risk org-risk-low">3-pillar clean</span>
                              <small>0 HPA, 0 FAERS, 0 PK overlap</small>
                            </td>
                            <td>
                              <a href={sitePath(`cascade/?tab=combo&a=${encodeURIComponent('compound:' + a.compound)}&b=${encodeURIComponent('compound:' + b.compound)}`)}>
                                Simulate pair
                              </a>
                              <small>
                                <button
                                  type="button"
                                  className="organ-link-quiet"
                                  style={{ marginTop: '4px', padding: '2px 7px', fontSize: '.76rem' }}
                                  onClick={() => downloadText(
                                    buildRegimenDossierMarkdown(reg, regimenGoal),
                                    'text/markdown;charset=utf-8',
                                    `halo-regimen-${regimenGoal}-${slug}.md`,
                                  )}
                                >
                                  Dossier (.md)
                                </button>
                              </small>
                            </td>
                          </tr>
                        );
                      })}
                    </tbody>
                  </table>
                </div>
              ) : (
                <p className="muted">No 3-pillar clean clinical regimens match the current constraints. Try unchecking Non-oncology only or Approved only.</p>
              )}
            </>
          )}

          {balanceView === 'audit' && (
            <>

          <div className="organ-metrics">
            <div className="om-stat">
              <span className="om-val">{balanceResult.summary.total_compounds}</span>
              <span className="om-lbl">HALO drugs in LINCS L1000</span>
            </div>
            <div className="om-stat">
              <span className="om-val">{balanceResult.summary.cross_organ_tradeoffs}</span>
              <span className="om-lbl">Show cross-organ trade-offs</span>
            </div>
            <div className="om-stat">
              <span className="om-val">{balanceResult.summary.zero_aggravation_broad}</span>
              <span className="om-lbl">Reverse 2+ organs, 0 aggravated</span>
            </div>
            <div className="om-stat">
              <span className="om-val">{balanceResult.summary.zero_aggravation_clinical}</span>
              <span className="om-lbl">Zero-aggravation clinical drugs</span>
            </div>
            <div className="om-stat">
              <span className="om-val">{balanceResult.summary.exercise_mimetics} / {balanceResult.summary.disuse_mimetics}</span>
              <span className="om-lbl">Exercise vs. disuse mimetics (MetaMEx)</span>
            </div>
          </div>

          <div className="sex-controls">
            <label>
              Balance anchor drug
              <select
                aria-label="Balance anchor drug"
                value={ANCHOR_PRESETS.some(p => p.value === balanceAnchor.toLowerCase()) ? balanceAnchor.toLowerCase() : (balanceAnchor ? '__custom__' : '')}
                onChange={e => {
                  const val = e.target.value === '__custom__' ? balanceAnchor : e.target.value;
                  setBalanceAnchor(val);
                  syncUrl('balance', selectedOrgan, val);
                }}
              >
                <option value="">All drugs (single-drug audit)</option>
                {ANCHOR_PRESETS.map(p => (
                  <option key={p.value} value={p.value}>{p.label}</option>
                ))}
                {balanceAnchor && !ANCHOR_PRESETS.some(p => p.value === balanceAnchor.toLowerCase()) && (
                  <option value="__custom__">{formatCompoundName(balanceAnchor)}</option>
                )}
              </select>
            </label>
            <label>
              Reverses organ
              <select value={balanceOrgan} onChange={e => setBalanceOrgan(e.target.value)}>
                <option value="">Any organ</option>
                {ORGANS.map(o => (
                  <option key={o.key} value={o.key}>{o.label}</option>
                ))}
              </select>
            </label>
            <label>
              MetaMEx muscle check
              <select value={balanceExerciseFilter} onChange={e => setBalanceExerciseFilter(e.target.value as 'all' | 'exercise_mimetic' | 'no_disuse_mimic')}>
                <option value="all">All exercise/disuse profiles</option>
                <option value="exercise_mimetic">Exercise mimetics only ({balanceResult.summary.exercise_mimetics})</option>
                <option value="no_disuse_mimic">Exclude disuse mimetics</option>
              </select>
            </label>
            <label>
              Blood-brain barrier (B3DB)
              <select value={balanceBbbFilter} onChange={e => setBalanceBbbFilter(e.target.value as '' | 'BBB+' | 'BBB-')}>
                <option value="">All BBB profiles</option>
                <option value="BBB+">BBB+ CNS-penetrant ({balanceResult.summary.bbb_plus})</option>
                <option value="BBB-">BBB- peripherally restricted ({balanceResult.summary.bbb_minus})</option>
              </select>
            </label>
            <label>
              Senolytic screen (Smer-Barreto 2023)
              <select value={balanceSenolyticFilter} onChange={e => setBalanceSenolyticFilter(e.target.value as '' | 'peer_reviewed' | 'any_senolytic' | 'negative')}>
                <option value="">All drugs</option>
                <option value="peer_reviewed">Peer-reviewed senolytics ({balanceResult.summary.senolytics_peer_reviewed})</option>
                <option value="any_senolytic">All senolytic hits incl. patent ({balanceResult.summary.senolytics_peer_reviewed + balanceResult.summary.senolytics_patent})</option>
                <option value="negative">Screened negative in library</option>
              </select>
            </label>
            <label>
              Search drug or target
              <input
                type="search"
                value={balanceSearch}
                onChange={e => setBalanceSearch(e.target.value)}
                placeholder="e.g. Doxycycline, PARP1"
              />
            </label>
            <label className="sex-check">
              <input type="checkbox" checked={balanceClinicalOnly} onChange={e => setBalanceClinicalOnly(e.target.checked)} />
              Clinical drugs only
            </label>
            <label className="sex-check">
              <input type="checkbox" checked={balanceNonOncOnly} onChange={e => setBalanceNonOncOnly(e.target.checked)} />
              Non-oncology only
            </label>
            <label className="sex-check">
              <input type="checkbox" checked={balanceExcludeBoxed} onChange={e => setBalanceExcludeBoxed(e.target.checked)} />
              Exclude boxed / withdrawn
            </label>
            {!balanceAnchor && (
              <label className="sex-check">
                <input type="checkbox" checked={balanceZeroAgg} onChange={e => setBalanceZeroAgg(e.target.checked)} />
                Zero organ aggravation
              </label>
            )}
          </div>

          {balanceResult.mode === 'partner_balance' && balanceResult.anchor && (
            <>
              <div className="organ-strip">
                <strong>Anchor profile: {formatCompoundName(balanceResult.anchor.compound)}</strong>
                {' '}({balanceResult.anchor.reversed_count} organs reversed, {balanceResult.anchor.aggravated_count} aggravated, SenMayo SASP net {balanceResult.anchor.senmayo_net >= 0 ? `+${balanceResult.anchor.senmayo_net}` : balanceResult.anchor.senmayo_net})
                <div className="org-heatmap">
                  {BALANCE_ORGANS.map(o => {
                    const v = balanceResult.anchor!.organ_scores[o];
                    return (
                      <span key={o} className={`ohm-cell ${v >= 2 ? 'ohm-pos' : v <= -2 ? 'ohm-neg' : 'ohm-neu'}`} title={`${o}: ${v > 0 ? `+${v}` : v}`}>
                        {ORGAN_SHORT[o]} {v > 0 ? `+${v}` : v}
                      </span>
                    );
                  })}
                </div>
              </div>

              <div className="table-scroll">
                <table className="data-table organ-table" aria-label={`Organ-balancing partners for ${formatCompoundName(balanceResult.anchor.compound)}`}>
                  <thead>
                    <tr>
                      <th scope="col">Partner drug</th>
                      <th scope="col">Rescues organs</th>
                      <th scope="col">Combined 10-organ balance</th>
                      <th scope="col">HPA safety overlap</th>
                      <th scope="col">Action</th>
                    </tr>
                  </thead>
                  <tbody>
                    {balanceResult.partners.slice(0, 25).map(hit => {
                      const p = hit.partner;
                      const label = formatCompoundName(p.compound);
                      const canSimPair = (balanceResult.anchor!.is_clinical || balanceResult.anchor!.catalog_sources.includes('signor'))
                        && (p.is_clinical || p.catalog_sources.includes('signor'));
                      return (
                        <tr key={p.compound_key}>
                          <th scope="row">
                            <button type="button" className="drug-link-btn" onClick={() => openDrugScorecard(p.compound)}>{label}</button>
                            <small>
                              {p.is_clinical ? formatClinicalStage(p.max_stage) : (p.catalog_sources.includes('drugage') ? 'DrugAge' : 'SIGNOR')}
                              {p.non_oncology ? ', non-oncology' : (p.is_clinical ? ', oncology/other' : '')}
                              {p.targets.length > 0 ? ` | ${p.targets.slice(0, 3).join(', ')}` : ''}
                            </small>
                          </th>
                          <td>
                            <strong>{hit.rescued_organs.join(', ')}</strong>
                            <small>
                              {hit.combined_aggravates.length === 0
                                ? 'Eliminates all aggravated organs'
                                : `Remaining aggravated: ${hit.combined_aggravates.join(', ')}`}
                            </small>
                          </td>
                          <td>
                            <div className="org-heatmap">
                              {BALANCE_ORGANS.map(o => {
                                const v = hit.combined_scores[o];
                                return (
                                  <span key={o} className={`ohm-cell ${v >= 2 ? 'ohm-pos' : v <= -2 ? 'ohm-neg' : 'ohm-neu'}`} title={`${o}: ${v > 0 ? `+${v}` : v}`}>
                                    {ORGAN_SHORT[o]} {v > 0 ? `+${v}` : v}
                                  </span>
                                );
                              })}
                            </div>
                            <small>{hit.combined_reverses.length} rev, {hit.combined_aggravates.length} agg (net {hit.combined_net >= 0 ? `+${hit.combined_net}` : hit.combined_net})</small>
                          </td>
                          <td>
                            <span className={`org-risk org-risk-${hit.combo_safety_risk}`}>
                              {hit.combo_safety_risk === 'low' ? 'Low risk' : hit.combo_safety_risk === 'moderate' ? 'Caution' : 'High risk'}
                            </span>
                            {p.pv?.withdrawn && <small><strong>Market withdrawn</strong></small>}
                            {p.pv?.black_box_warning && <small>FDA black-box warning</small>}
                            {p.bbb && (
                              <small>
                                <strong>{p.bbb.bbb_class}</strong>
                                {p.bbb.logbb != null ? ` (logBB ${p.bbb.logbb.toFixed(2)})` : ''}
                                {p.bbb.bbb_class === 'BBB-' && hit.rescued_organs.includes('brain') ? ' [peripheral only]' : ''}
                              </small>
                            )}
                            {p.exercise_concordance?.flag === 'exercise_mimetic' && (
                              <small><strong>MetaMEx:</strong> Exercise mimetic (TR {p.exercise_concordance.tr_net >= 0 ? `+${p.exercise_concordance.tr_net}` : p.exercise_concordance.tr_net}, IN {p.exercise_concordance.in_net >= 0 ? `+${p.exercise_concordance.in_net}` : p.exercise_concordance.in_net})</small>
                            )}
                            {p.exercise_concordance?.flag === 'disuse_mimetic' && (
                              <small><strong>MetaMEx caution:</strong> Mimics human inactivity (IN {p.exercise_concordance.in_net})</small>
                            )}
                            {hit.shared_pk_genes.length > 0 && (
                              <small><strong>Shared PK/ADME:</strong> {hit.shared_pk_genes.slice(0, 4).join(', ')}</small>
                            )}
                            {hit.shared_faers_events.length > 0 && (
                              <small><strong>Shared FAERS:</strong> {hit.shared_faers_events.slice(0, 3).join(', ')}</small>
                            )}
                            <small>
                              {hit.overlapping_tissues.length > 0
                                ? `HPA overlap: ${hit.overlapping_tissues.join(', ')}`
                                : (p.safety_flags.length > 0 ? p.safety_flags[0] : 'No HPA tissue overlap')}
                            </small>
                          </td>
                          <td>
                            {canSimPair ? (
                              <a href={sitePath(`cascade/?tab=combo&a=${encodeURIComponent('compound:' + balanceResult.anchor!.compound)}&b=${encodeURIComponent('compound:' + p.compound)}`)}>
                                Simulate pair
                              </a>
                            ) : (
                              <span className="muted">L1000 only</span>
                            )}
                            <small>
                              <button
                                type="button"
                                className="organ-link-quiet"
                                style={{ marginTop: '4px', padding: '2px 7px', fontSize: '.76rem' }}
                                onClick={() => {
                                  const slug = `${balanceResult.anchor!.compound}-${p.compound}`.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
                                  downloadText(
                                    buildOrganPairDossierMarkdown(balanceResult.anchor!, hit),
                                    'text/markdown;charset=utf-8',
                                    `halo-organ-pair-${slug}.md`,
                                  );
                                }}
                              >
                                Dossier (.md)
                              </button>
                            </small>
                          </td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              </div>
              {balanceResult.partners.length === 0 && (
                <p className="muted">No partner compounds match the current filters for {formatCompoundName(balanceResult.anchor.compound)}.</p>
              )}
            </>
          )}

          {balanceResult.mode === 'single_audit' && (
            <>
              <p className="muted" style={{ marginBottom: '10px' }}>
                Showing {balanceResult.rows.length} of {balanceResult.matched} matching compounds (ranked by fewest aggravated organs, then most organs reversed).
              </p>
              <div className="table-scroll">
                <table className="data-table organ-table" aria-label="Cross-organ empirical drug aging balance">
                  <thead>
                    <tr>
                      <th scope="col">Compound</th>
                      <th scope="col">Organ balance</th>
                      <th scope="col">10-organ GTEx v8 scores (L1000)</th>
                      <th scope="col">SASP / safety</th>
                      <th scope="col">Balance</th>
                    </tr>
                  </thead>
                  <tbody>
                    {balanceResult.rows.map(row => {
                      const label = formatCompoundName(row.compound);
                      return (
                        <tr key={row.compound_key}>
                          <th scope="row">
                            <button type="button" className="drug-link-btn" onClick={() => openDrugScorecard(row.compound)}>{label}</button>
                            <small>
                              {row.is_clinical ? formatClinicalStage(row.max_stage) : (row.catalog_sources.includes('drugage') ? 'DrugAge' : 'SIGNOR')}
                              {row.non_oncology ? ', non-oncology' : (row.is_clinical ? ', oncology/other' : '')}
                              {row.targets.length > 0 ? ` | ${row.targets.slice(0, 3).join(', ')}` : ''}
                            </small>
                          </th>
                          <td>
                            <strong>{row.reversed_count} rev / {row.aggravated_count} agg</strong>
                            <small>Net {row.total_organ_net >= 0 ? `+${row.total_organ_net}` : row.total_organ_net}</small>
                          </td>
                          <td>
                            <div className="org-heatmap">
                              {BALANCE_ORGANS.map(o => {
                                const v = row.organ_scores[o];
                                return (
                                  <span key={o} className={`ohm-cell ${v >= 2 ? 'ohm-pos' : v <= -2 ? 'ohm-neg' : 'ohm-neu'}`} title={`${o}: ${v > 0 ? `+${v}` : v}`}>
                                    {ORGAN_SHORT[o]} {v > 0 ? `+${v}` : v}
                                  </span>
                                );
                              })}
                            </div>
                          </td>
                          <td>
                            <span className={`org-risk org-risk-${row.safety_risk}`}>
                              {row.safety_risk === 'low' ? 'Low risk' : row.safety_risk === 'moderate' ? 'Caution' : 'High risk'}
                            </span>
                            <small>
                              SASP net {row.senmayo_net >= 0 ? `+${row.senmayo_net}` : row.senmayo_net}
                              {row.senolytic?.senolytic_class === 'peer_reviewed_senolytic'
                                ? '; Peer-reviewed senolytic'
                                : row.senolytic?.senolytic_class === 'patent_claim_senolytic'
                                  ? '; Patent-claim senolytic'
                                  : ''}
                              {row.bbb
                                ? `; ${row.bbb.bbb_class}${row.bbb.logbb != null ? ` (logBB ${row.bbb.logbb.toFixed(2)})` : ''}${row.bbb.bbb_class === 'BBB-' && row.reverses_organs.includes('brain') ? ' [brain access barrier]' : row.bbb.bbb_class === 'BBB-' && row.aggravates_organs.includes('brain') ? ' [CNS-sparing]' : ''}`
                                : ''}
                              {row.exercise_concordance?.flag === 'exercise_mimetic'
                                ? `; Exercise mimetic (TR ${row.exercise_concordance.tr_net >= 0 ? `+${row.exercise_concordance.tr_net}` : row.exercise_concordance.tr_net})`
                                : row.exercise_concordance?.flag === 'disuse_mimetic'
                                  ? `; Mimics inactivity (IN ${row.exercise_concordance.in_net})`
                                  : ''}
                              {row.pv && row.pv.faers_total_signals > 0
                                ? `; FAERS (${row.pv.faers_total_signals}): ${row.pv.top_faers_events.slice(0, 2).map(e => e.name).join(', ')}`
                                : ''}
                            </small>
                            {row.safety_flags.length > 0 && <small>{row.safety_flags[0]}</small>}
                          </td>
                          <td>
                            <button
                              type="button"
                              className="organ-link-quiet"
                              onClick={() => { setBalanceAnchor(row.compound_key); syncUrl('balance', selectedOrgan, row.compound_key); }}
                            >
                              {row.aggravated_count > 0 ? 'Fix trade-offs' : 'Pair'}
                            </button>
                          </td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              </div>
            </>
          )}
            </>
          )}
        </section>
      )}

      {tab === 'sex' && (
        <section aria-label="Sex-dimorphic aging comparison" className="sex-section">
          <div className="sex-card">
            <h2>Human plasma Age*Sex dimorphism (Sun 2023 UKB-PPP, N=54,219, CC BY 4.0)</h2>
            <p className="muted">
              Strictly human population data. Proteins with significant Age*Sex interaction (p &lt; 1.7e-5) diverge between women and men across adulthood and require sex-stratified biomarker endpoints in Phase 1/2 aging trials.
            </p>
            <div className="sex-controls">
              <label>
                Filter gene
                <input
                  type="search"
                  placeholder="e.g. APOE, FAS, AXL..."
                  value={sexSearch}
                  onChange={e => setSexSearch(e.target.value)}
                />
              </label>
              <label className="sex-check">
                <input type="checkbox" checked={sexClinicalOnly} onChange={e => setSexClinicalOnly(e.target.checked)} />
                Clinical drug target only
              </label>
              <label className="sex-check">
                <input type="checkbox" checked={sexPqtlOnly} onChange={e => setSexPqtlOnly(e.target.checked)} />
                Has cis-pQTL MR instrument
              </label>
              <span className="muted">Showing {Math.min(40, humanSexRows.length)} of {humanSexRows.length} human proteins</span>
            </div>
            <div className="table-scroll">
              <table className="data-table organ-table" aria-label="Human Age*Sex dimorphic plasma proteins">
                <thead>
                  <tr>
                    <th scope="col">Gene</th>
                    <th scope="col">Age*Sex beta</th>
                    <th scope="col">-log10P</th>
                    <th scope="col">Age slope (N=54k)</th>
                    <th scope="col">Primary cis-pQTL</th>
                    <th scope="col">GTEx coloc</th>
                    <th scope="col">Clinical status</th>
                    <th scope="col">Blueprint</th>
                  </tr>
                </thead>
                <tbody>
                  {humanSexRows.slice(0, 40).map(t => {
                    const u = t.ukb_pqtl!;
                    return (
                      <tr key={t.id}>
                        <th scope="row"><a href={entityPath(t.id)}>{t.symbol}</a></th>
                        <td>{u.age_sex_beta != null ? `${u.age_sex_beta >= 0 ? '+' : ''}${u.age_sex_beta.toFixed(4)}` : 'n/a'}</td>
                        <td>{u.age_sex_log10p != null ? u.age_sex_log10p.toFixed(1) : 'n/a'}</td>
                        <td>{u.age_direction ?? 'n.s.'}</td>
                        <td>{u.has_cis_pqtl ? (u.cis_pqtl_rsid ?? 'cis-pQTL') : 'None'}</td>
                        <td>{u.gtex_coloc_count > 0 ? `${u.gtex_coloc_count} tissues` : 'None'}</td>
                        <td>{t.clinical?.clinical_drug_count ? `${formatStage(t.clinical.max_clinical_stage)} (${t.clinical.clinical_drug_count})` : 'Preclinical'}</td>
                        <td><a href={sitePath(`entity/?id=${encodeURIComponent(t.id)}#risk-check`)}>Risk check</a></td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          </div>

          <div className="sex-card sex-card-mouse">
            <h2>Non-human mouse lifespan sex dimorphism (NIA ITP UM-HET3, DrugAge 5)</h2>
            <p className="muted">
              Strictly non-human animal evidence kept separate from human genetics and human trials. Shows multi-site NIA Interventions Testing Program (UM-HET3 mice) male vs. female lifespan outcomes.
            </p>
            <div className="sex-controls">
              <label>
                Verdict filter
                <select value={itpFilter} onChange={e => setItpFilter(e.target.value as typeof itpFilter)}>
                  <option value="all">All 54 NIA ITP compounds ({(cross.nia_itp_outcomes ?? []).length})</option>
                  <option value="positive">Positive ({(cross.nia_itp_outcomes ?? []).filter(r => r.verdict === 'positive').length})</option>
                  <option value="sex_dimorphic">Opposing sex-dimorphic ({(cross.nia_itp_outcomes ?? []).filter(r => r.verdict === 'sex_dimorphic').length})</option>
                  <option value="non_significant">Non-significant ({(cross.nia_itp_outcomes ?? []).filter(r => r.verdict === 'non_significant').length})</option>
                </select>
              </label>
            </div>
            <div className="table-scroll">
              <table className="data-table organ-table" aria-label="NIA ITP non-human mouse lifespan outcomes">
                <thead>
                  <tr>
                    <th scope="col">Compound (mouse ITP)</th>
                    <th scope="col">Verdict</th>
                    <th scope="col">Sig / Cohorts</th>
                    <th scope="col">Male best %</th>
                    <th scope="col">Female best %</th>
                    <th scope="col">PMIDs</th>
                  </tr>
                </thead>
                <tbody>
                  {itpRows.slice(0, 35).map(r => (
                    <tr key={r.compound}>
                      <th scope="row">
                        <button type="button" className="drug-link-btn" onClick={() => openDrugScorecard(r.compound)}>
                          {formatCompoundName(r.compound)}
                        </button>
                      </th>
                      <td>{r.verdict.replaceAll('_', ' ')}</td>
                      <td>{r.sig_increases} / {r.cohorts}</td>
                      <td>{r.male_best_pct != null ? `${r.male_best_pct >= 0 ? '+' : ''}${r.male_best_pct}%` : 'n/a'}</td>
                      <td>{r.female_best_pct != null ? `${r.female_best_pct >= 0 ? '+' : ''}${r.female_best_pct}%` : 'n/a'}</td>
                      <td>{r.pmids.slice(0, 3).join(', ')}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        </section>
      )}

      {tab === 'cases' && (
        <section aria-label="Translational case studies" className="cases-grid">
          <article className="case-card">
            <span className="case-kicker">Case study 1: Single-cell toxicity trap</span>
            <h3>Why Navitoclax (BCL2L1) triggers human thrombocytopenia</h3>
            <p>
              BCL-xL (<code>BCL2L1</code>) is one of the most cited senolytic targets, yet clinical trials with navitoclax hit dose-limiting platelet toxicity. HALO flags this immediately from Human Protein Atlas 26.0 single-cell expression (<code>BCL2L1</code> at {caseStats.bclPlatelet.toFixed(1)} nCPM in human platelets) and catches the stacked platelet overlap when paired with dasatinib (<code>SRC</code> 107.7 nCPM).
            </p>
            <div className="case-actions">
              <a href={sitePath('entity/?id=gene%3Abcl2l1#risk-check')}>Open BCL2L1 risk check</a>
              <a href={sitePath('cascade/?tab=combo&a=stack%3Ainhibit%3ABCL2%2Cinhibit%3ABCL2L1&b=stack%3Ainhibit%3ASRC%2Cinhibit%3AABL1')}>Audit Navitoclax + Dasatinib stack</a>
            </div>
          </article>

          <article className="case-card">
            <span className="case-kicker">Case study 2: Compartment PD paradox</span>
            <h3>Blood mRNA vs. circulating plasma protein divergence ({caseStats.discordantCount} genes)</h3>
            <p>
              Across HALO, {caseStats.discordantCount} human aging genes (including <code>MIF</code> and <code>AKR1B1</code>) age in opposite directions between whole-blood mRNA (Peters 2015, N=14,983) and circulating plasma protein (Oh 2023, N=3,774). Using whole-blood RNA as a clinical pharmacodynamic proxy for these targets flips the aging direction.
            </p>
            <div className="case-actions">
              <a href={sitePath('entity/?id=gene%3Amif#risk-check')}>Open MIF risk check</a>
              <a href={sitePath('targets/?transcriptomics=plasma_discordant')}>View all {caseStats.discordantCount} discordant genes</a>
            </div>
          </article>

          <article className="case-card">
            <span className="case-kicker">Case study 3: Feedback rebound &amp; rescue</span>
            <h3>mTOR negative feedback loops and orthogonal combination rescue</h3>
            <p>
              Inhibiting <code>MTOR</code> reaches broad aging hallmarks but trips 2 negative feedback loops in SIGNOR 4.0 and triggers massive transcriptional remodeling in diploid non-cancer RPE1 CRISPRi ({caseStats.mtorDe.toLocaleString('en-US')} DE genes, only {caseStats.mtorSigConc}/{caseStats.mtorSigTest} 1-hop SIGNOR edges concordant at the mRNA level). Pairing sirolimus with trametinib (MAP2K1/2) or anakinra (IL1R1) tests orthogonal rescue vs. combination safety.
            </p>
            <div className="case-actions">
              <a href={sitePath('cascade/?tab=combo&a=compound%3Asirolimus&b=compound%3Atrametinib')}>Simulate Sirolimus + Trametinib</a>
              <a href={sitePath('cascade/?tab=combo&a=compound%3AANAKINRA&b=compound%3Asirolimus')}>Audit Anakinra + Rapamycin</a>
            </div>
          </article>

          <article className="case-card">
            <span className="case-kicker">Case study 4: Separating hype from human causality</span>
            <h3>Mouse ITP attrition, UKB cis-pQTLs and CRISPRi SASP screening</h3>
            <p>
              Of 54 compounds tested in multi-site NIA ITP mice, {caseStats.itpNonSig} showed no significant lifespan extension. On the human perturbation side, Replogle 2022 CRISPRi shows {caseStats.saspUpCount} aging-gene knockdowns trigger net SenMayo SASP induction, while only {caseStats.saspDownCount} achieve net empirical SASP suppression. Combining UKB-PPP cis-pQTL MR instruments with non-oncology clinical drugs yields {caseStats.cisNonOncCount} high-leverage human targets.
            </p>
            <div className="case-actions">
              <a href={sitePath('targets/?perturbseq=sasp_suppressor')}>View {caseStats.saspDownCount} CRISPRi SASP suppressors</a>
              <a href={sitePath('targets/?pqtl=cis_pqtl&clinical=non_oncology_approved')}>Non-oncology approved with cis-pQTL</a>
            </div>
          </article>

          <article className="case-card">
            <span className="case-kicker">Case study 5: Cross-organ trade-offs &amp; pharmacovigilance</span>
            <h3>Why 84.7% of aging drugs help one organ while aggravating another</h3>
            <p>
              Joining GTEx v8 10-organ chronological aging DEGs with 587 NIH LINCS L1000 human drug signatures reveals that 497 compounds reverse aging in at least one organ while aggravating another (for example, metformin improves adipose, brain, and immune aging while aggravating skeletal muscle and heart; dexamethasone suppresses 11 SenMayo SASP genes while aggravating brain, kidney, and adipose). Pairing cross-organ balancing with Open Targets / FDA FAERS warnings filters out market-withdrawn drugs and shared post-marketing toxicities.
            </p>
            <div className="case-actions">
              <button
                type="button"
                className="organ-link-quiet"
                onClick={() => { setBalanceView('audit'); setBalanceAnchor('dexamethasone'); setTab('balance'); syncUrl('balance', selectedOrgan, 'dexamethasone', 'audit'); }}
              >
                Balance Dexamethasone trade-offs
              </button>
              <button
                type="button"
                className="organ-link-quiet"
                onClick={() => { setBalanceView('audit'); setBalanceAnchor('metformin'); setTab('balance'); syncUrl('balance', selectedOrgan, 'metformin', 'audit'); }}
              >
                Inspect Metformin muscle trade-offs
              </button>
            </div>
          </article>

          <article className="case-card">
            <span className="case-kicker">Case study 6: Human exercise vs. longevity drug disuse risk</span>
            <h3>Why mTOR, PI3K and IGF1R inhibitors mimic human skeletal-muscle inactivity</h3>
            <p>
              Cross-referencing 587 NIH LINCS L1000 drugs against the MetaMEx meta-analysis of 66 human skeletal-muscle clinical trials (Pillon et al., Nature Communications 2020) shows that flagship nutrient-sensing inhibitors including rapamycin (IN -5), everolimus (IN -6), temsirolimus (IN -8), LY-294002 (IN -8), and BMS-754807 (IN -10) shift aging genes in the same direction as human bed-rest inactivity. Conversely, resistance-training mimetics and anti-inactivity compounds such as resveratrol (TR +17, IN +5), fisetin (TR +15, IN +4), SB 203580 (TR +16, IN +8), and gemfibrozil (TR +10, IN +8) oppose disuse transcription and highlight why sarcopenia monitoring and exercise co-interventions matter in human longevity trials.
            </p>
            <div className="case-actions">
              <button
                type="button"
                className="organ-link-quiet"
                onClick={() => { setBalanceView('audit'); setBalanceAnchor(''); setBalanceExerciseFilter('exercise_mimetic'); setTab('balance'); syncUrl('balance', selectedOrgan, '', 'audit'); }}
              >
                Filter {balanceResult?.summary.exercise_mimetics ?? 107} exercise mimetics
              </button>
              <a href={sitePath('cascade/?compound=rapamycin')}>Inspect Rapamycin muscle check</a>
            </div>
          </article>

          <article className="case-card">
            <span className="case-kicker">Case study 7: Blood-brain barrier access trap (B3DB)</span>
            <h3>Why half of apparent brain-reversing drugs cannot enter the human brain</h3>
            <p>
              Crossing HALO&apos;s 587 NIH LINCS L1000 drug profiles against experimental blood-brain barrier permeability from B3DB (Meng et al., Scientific Data 2021, CC0 1.0) shows that 50.0% (13 of 26) of compounds predicted to reverse GTEx v8 brain aging mRNA are <code>BBB-</code> (peripherally restricted, including rosuvastatin, pioglitazone, saxagliptin, and bezafibrate). Conversely, 46.7% (7 of 15) of brain-aggravating drugs are CNS-sparing <code>BBB-</code> (including rapamycin/sirolimus, trametinib, dasatinib, and quercetin), while <code>BBB+</code> dexamethasone (<code>logBB -0.15</code>) combines brain access with brain aging aggravation.
            </p>
            <div className="case-actions">
              <button
                type="button"
                className="organ-link-quiet"
                onClick={() => {
                  setBalanceView('regimens');
                  setRegimenGoal('brain_cns');
                  setTab('balance');
                  syncUrl('balance', selectedOrgan, '', 'regimens', 'brain_cns');
                }}
              >
                Solve BBB+ brain regimens
              </button>
              <button
                type="button"
                className="organ-link-quiet"
                onClick={() => {
                  setBalanceView('audit');
                  setBalanceAnchor('');
                  setBalanceOrgan('brain');
                  setBalanceBbbFilter('BBB+');
                  setTab('balance');
                  syncUrl('balance', selectedOrgan, '', 'audit');
                }}
              >
                Filter BBB+ brain drugs
              </button>
            </div>
          </article>

          <article className="case-card">
            <span className="case-kicker">Case study 8: Age 44/60 waves, immune clocks &amp; centenarians</span>
            <h3>Intervention timing and extreme-longevity resilience in real humans</h3>
            <p>
              Integrating three primary human cohorts clarifies <em>when</em> and <em>which</em> targets matter: Shen et al. (2024 Nature Aging) maps 668 HALO genes across nonlinear Age ~44 (Crest 1, e.g. <code>TLR2</code>) and Age ~60 (Crest 2, e.g. <code>MTOR</code>, <code>BCL2L1</code>) waves; Li et al. (2025 Nature Aging) shows 21 of 55 multi-lineage immune clock genes flip direction across immune cell types (including Tier-1 candidate <code>MIF</code>: B +1.96 vs. MONO -1.03); and SWISS100 (Delhaes et al., Aging Cell 2026) identifies 22 plasma proteins youth-preserved in 100+y centenarians (including <code>IL1A</code>, <code>IL1RN</code>, and <code>DPP4</code>) vs. 39 universal chronological aging markers (<code>GDF15</code>, <code>IL6</code>, <code>PLA2G2A</code>).
            </p>
            <div className="case-actions">
              <a href={sitePath('targets/?centenarian=youth_preserved')}>View 22 centenarian youth-preserved targets</a>
              <a href={sitePath('targets/?sc_immune=divergent')}>View 21 lineage-divergent immune genes</a>
              <a href={sitePath('entity/?id=gene%3Ail1a#risk-check')}>Open IL1A risk check</a>
            </div>
          </article>
        </section>
      )}

      {selectedDrug && (
        <div
          className="gd-backdrop"
          role="presentation"
          onClick={e => { if (e.target === e.currentTarget) closeDrugScorecard(); }}
        >
          <aside
            className="gd-panel"
            role="dialog"
            aria-modal="true"
            aria-label={`Human drug translational scorecard for ${drugScorecard ? formatCompoundName(drugScorecard.compound) : selectedDrug}`}
          >
            <div className="gd-head">
              <div>
                <h2>
                  {drugComparison
                    ? `${prettyDrugName(drugComparison.drug_a.compound)} vs. ${prettyDrugName(drugComparison.drug_b.compound)}`
                    : (drugScorecard ? prettyDrugName(drugScorecard.compound) : prettyDrugName(selectedDrug))}
                </h2>
                <p>
                  {drugComparison ? (
                    'Head-to-head human translational drug comparison'
                  ) : drugScorecard ? (
                    <>
                      {drugScorecard.max_stage ? formatClinicalStage(drugScorecard.max_stage) : 'Preclinical'}
                      {drugScorecard.is_clinical
                        ? (drugScorecard.non_oncology ? ' | Non-oncology' : ` | ${drugScorecard.indication_scope.replaceAll('_', ' ')}`)
                        : ''}
                      {drugScorecard.chembl_id ? ` | ${drugScorecard.chembl_id}` : ''}
                    </>
                  ) : 'Compound lookup'}
                </p>
              </div>
              <button type="button" className="qj-close" onClick={closeDrugScorecard} aria-label="Close drug scorecard">Close</button>
            </div>
            <div className="gd-body">
              {!drugScorecard ? (
                <p className="muted">Compound &quot;{selectedDrug}&quot; was not found in HALO&apos;s clinical, SIGNOR, LINCS L1000, pharmacovigilance, B3DB, senolytic, or NIA ITP registries.</p>
              ) : drugComparison ? (
                <>
                  <div className="sl-actions">
                    <button type="button" onClick={() => setComparePartner('')}>Back to single scorecard</button>
                    <button
                      type="button"
                      className="sl-primary-link"
                      onClick={() => {
                        const sa = drugComparison.drug_a.compound_key.replace(/[^a-z0-9]+/g, '-');
                        const sb = drugComparison.drug_b.compound_key.replace(/[^a-z0-9]+/g, '-');
                        downloadText(
                          buildDrugComparisonMarkdown(drugComparison),
                          'text/markdown;charset=utf-8',
                          `halo-drug-compare-${sa}-vs-${sb}.md`,
                        );
                      }}
                    >
                      Comparison dossier (.md)
                    </button>
                  </div>

                  <div className="ds-summary-bar" aria-label="3-pillar drug interaction verdict">
                    <span className={`org-risk org-risk-${drugComparison.interaction_audit.three_pillar_clean ? 'low' : drugComparison.interaction_audit.interaction_risk}`}>
                      {drugComparison.interaction_audit.three_pillar_clean
                        ? '3-pillar clean pair'
                        : `Interaction: ${drugComparison.interaction_audit.interaction_risk} risk`}
                    </span>
                    <span className="muted">
                      {drugComparison.interaction_audit.flags.length
                        ? drugComparison.interaction_audit.flags.join('; ')
                        : '0 shared targets, 0 HPA overlap, 0 shared FAERS, 0 shared PK/ADME'}
                    </span>
                  </div>

                  <div className="table-scroll">
                    <table className="data-table ds-cmp-table" aria-label="Side-by-side human drug comparison">
                      <thead>
                        <tr>
                          <th scope="col">Dimension</th>
                          <th scope="col">{prettyDrugName(drugComparison.drug_a.compound)}</th>
                          <th scope="col">{prettyDrugName(drugComparison.drug_b.compound)}</th>
                        </tr>
                      </thead>
                      <tbody>
                        <tr>
                          <th scope="row">Stage / Scope</th>
                          <td>{drugComparison.drug_a.max_stage ? formatClinicalStage(drugComparison.drug_a.max_stage) : 'Preclinical'}{drugComparison.drug_a.non_oncology ? ' (non-onc)' : ''}</td>
                          <td>{drugComparison.drug_b.max_stage ? formatClinicalStage(drugComparison.drug_b.max_stage) : 'Preclinical'}{drugComparison.drug_b.non_oncology ? ' (non-onc)' : ''}</td>
                        </tr>
                        <tr>
                          <th scope="row">Safety risk</th>
                          <td><span className={`org-risk org-risk-${drugComparison.drug_a.safety_summary.risk}`}>{drugComparison.drug_a.safety_summary.risk}</span></td>
                          <td><span className={`org-risk org-risk-${drugComparison.drug_b.safety_summary.risk}`}>{drugComparison.drug_b.safety_summary.risk}</span></td>
                        </tr>
                        <tr>
                          <th scope="row">HALO targets</th>
                          <td>{drugComparison.drug_a.targets.slice(0, 4).map(t => t.symbol).join(', ') || 'None'}</td>
                          <td>{drugComparison.drug_b.targets.slice(0, 4).map(t => t.symbol).join(', ') || 'None'}</td>
                        </tr>
                        <tr>
                          <th scope="row">BBB (B3DB)</th>
                          <td>{drugComparison.drug_a.bbb_permeability ? `${drugComparison.drug_a.bbb_permeability.bbb_class}` : 'n/a'}</td>
                          <td>{drugComparison.drug_b.bbb_permeability ? `${drugComparison.drug_b.bbb_permeability.bbb_class}` : 'n/a'}</td>
                        </tr>
                        <tr>
                          <th scope="row">MetaMEx muscle</th>
                          <td>{drugComparison.drug_a.exercise_concordance ? drugComparison.drug_a.exercise_concordance.flag.replaceAll('_', ' ') : 'n/a'}</td>
                          <td>{drugComparison.drug_b.exercise_concordance ? drugComparison.drug_b.exercise_concordance.flag.replaceAll('_', ' ') : 'n/a'}</td>
                        </tr>
                        <tr>
                          <th scope="row">Senolytic screen</th>
                          <td>{drugComparison.drug_a.senolytic_status ? drugComparison.drug_a.senolytic_status.senolytic_class.replaceAll('_', ' ') : 'Not screened'}</td>
                          <td>{drugComparison.drug_b.senolytic_status ? drugComparison.drug_b.senolytic_status.senolytic_class.replaceAll('_', ' ') : 'Not screened'}</td>
                        </tr>
                        <tr>
                          <th scope="row">FDA FAERS / Boxed</th>
                          <td>{drugComparison.drug_a.pharmacovigilance ? `${drugComparison.drug_a.pharmacovigilance.faers_total_signals}${drugComparison.drug_a.pharmacovigilance.black_box_warning ? ' (boxed)' : ''}` : 'n/a'}</td>
                          <td>{drugComparison.drug_b.pharmacovigilance ? `${drugComparison.drug_b.pharmacovigilance.faers_total_signals}${drugComparison.drug_b.pharmacovigilance.black_box_warning ? ' (boxed)' : ''}` : 'n/a'}</td>
                        </tr>
                        <tr>
                          <th scope="row">NIA ITP (mice)</th>
                          <td>{drugComparison.drug_a.non_human_models.nia_itp ? drugComparison.drug_a.non_human_models.nia_itp.verdict.replaceAll('_', ' ') : 'Not tested'}</td>
                          <td>{drugComparison.drug_b.non_human_models.nia_itp ? drugComparison.drug_b.non_human_models.nia_itp.verdict.replaceAll('_', ' ') : 'Not tested'}</td>
                        </tr>
                      </tbody>
                    </table>
                  </div>

                  {drugComparison.combined_lincs_organs && (
                    <section className="td-section">
                      <h3>Combined 10-organ LINCS balance</h3>
                      <p className="muted" style={{ margin: '0 0 8px', fontSize: '.84rem' }}>
                        Combined: reverses {drugComparison.combined_lincs_organs.combined_reverses.length} ({drugComparison.combined_lincs_organs.combined_reverses.join(', ') || 'none'}), aggravates {drugComparison.combined_lincs_organs.combined_aggravates.length} ({drugComparison.combined_lincs_organs.combined_aggravates.join(', ') || 'none'}), net {drugComparison.combined_lincs_organs.combined_net >= 0 ? `+${drugComparison.combined_lincs_organs.combined_net}` : drugComparison.combined_lincs_organs.combined_net}, SASP net {drugComparison.combined_lincs_organs.combined_senmayo_net >= 0 ? `+${drugComparison.combined_lincs_organs.combined_senmayo_net}` : drugComparison.combined_lincs_organs.combined_senmayo_net}.
                      </p>
                      <div className="org-heatmap">
                        {BALANCE_ORGANS.map(o => {
                          const v = drugComparison.combined_lincs_organs!.organ_scores[o];
                          return (
                            <span key={o} className={`ohm-cell ${v >= 2 ? 'ohm-pos' : v <= -2 ? 'ohm-neg' : 'ohm-neu'}`} title={`${o}: ${v > 0 ? `+${v}` : v}`}>
                              {ORGAN_SHORT[o]} {v > 0 ? `+${v}` : v}
                            </span>
                          );
                        })}
                      </div>
                    </section>
                  )}
                </>
              ) : (
                <>
                  <div className="sl-actions">
                    {(drugScorecard.is_clinical || drugScorecard.catalog_sources.includes('signor')) && (
                      <a
                        className="sl-primary-link"
                        href={sitePath(`cascade/?compound=${encodeURIComponent(drugScorecard.compound)}&depth=2`)}
                      >
                        Simulate signaling
                      </a>
                    )}
                    {drugScorecard.lincs_organs && (
                      <button
                        type="button"
                        onClick={() => {
                          setBalanceView('audit');
                          setBalanceAnchor(drugScorecard.compound_key);
                          setTab('balance');
                          closeDrugScorecard();
                          syncUrl('balance', selectedOrgan, drugScorecard.compound_key, 'audit');
                        }}
                      >
                        Balance partners
                      </button>
                    )}
                    <button
                      type="button"
                      onClick={() => {
                        const slug = drugScorecard.compound.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
                        downloadText(
                          buildDrugScorecardMarkdown(drugScorecard),
                          'text/markdown;charset=utf-8',
                          `halo-drug-scorecard-${slug}.md`,
                        );
                      }}
                    >
                      Drug dossier (.md)
                    </button>
                    <select
                      aria-label="Compare drug head-to-head"
                      className="ds-compare-select"
                      value={compareDrug}
                      onChange={e => setComparePartner(e.target.value)}
                    >
                      <option value="">Compare with...</option>
                      {COMPARE_DRUG_PRESETS
                        .filter(name => canonicalCompoundKey(name) !== drugScorecard.compound_key)
                        .map(name => (
                          <option key={name} value={name}>{name}</option>
                        ))}
                    </select>
                  </div>

                  <div className="ds-summary-bar" aria-label="Human drug safety verdict">
                    <span className={`org-risk org-risk-${drugScorecard.safety_summary.risk}`}>
                      {drugScorecard.safety_summary.risk === 'low'
                        ? 'Low risk'
                        : drugScorecard.safety_summary.risk === 'moderate'
                          ? 'Caution'
                          : 'High risk'}
                    </span>
                    <span className="muted">
                      {drugScorecard.catalog_sources.length} HALO layers ({drugScorecard.catalog_sources.join(', ')})
                    </span>
                  </div>

                  {drugScorecard.safety_summary.flags.length > 0 && (
                    <div className="ds-flags" aria-label="Safety and CHIP flags">
                      {drugScorecard.safety_summary.flags.map(flag => (
                        <span key={flag} className="ds-flag-chip">{flag}</span>
                      ))}
                    </div>
                  )}

                  {drugScorecard.lincs_organs && (
                    <section className="td-section">
                      <h3>10-organ aging balance (GTEx v8 x LINCS L1000)</h3>
                      <p className="muted" style={{ margin: '0 0 8px', fontSize: '.84rem' }}>
                        Reverses {drugScorecard.lincs_organs.reverses_organs.length} ({drugScorecard.lincs_organs.reverses_organs.join(', ') || 'none'}), aggravates {drugScorecard.lincs_organs.aggravates_organs.length} ({drugScorecard.lincs_organs.aggravates_organs.join(', ') || 'none'}); SenMayo SASP {drugScorecard.lincs_organs.senmayo_down} down / {drugScorecard.lincs_organs.senmayo_up} up (net {drugScorecard.lincs_organs.senmayo_net >= 0 ? `+${drugScorecard.lincs_organs.senmayo_net}` : drugScorecard.lincs_organs.senmayo_net}).
                      </p>
                      <div className="org-heatmap">
                        {BALANCE_ORGANS.map(o => {
                          const v = drugScorecard.lincs_organs!.organ_scores[o];
                          return (
                            <span key={o} className={`ohm-cell ${v >= 2 ? 'ohm-pos' : v <= -2 ? 'ohm-neg' : 'ohm-neu'}`} title={`${o}: ${v > 0 ? `+${v}` : v}`}>
                              {ORGAN_SHORT[o]} {v > 0 ? `+${v}` : v}
                            </span>
                          );
                        })}
                      </div>
                    </section>
                  )}

                  {drugScorecard.targets.length > 0 && (
                    <section className="td-section">
                      <h3>Direct HALO aging targets ({drugScorecard.targets.length})</h3>
                      <dl className="td-dl">
                        {drugScorecard.targets.slice(0, 8).map(t => (
                          <div key={`${t.gene_id}-${t.polarity}`}>
                            <dt>
                              <a href={entityPath(t.gene_id, 'risk-check')}>{t.symbol}</a> ({t.polarity})
                            </dt>
                            <dd>
                              {[
                                t.is_essential === true ? 'Essential' : t.is_essential === false ? 'Non-essential' : null,
                                t.aging_wave ? `Wave: ${t.aging_wave.replaceAll('_', ' ')}` : null,
                                t.centenarian_class ? `SWISS100: ${t.centenarian_class.replaceAll('_', ' ')}` : null,
                                t.chip_role ? `CHIP: ${t.chip_role.replaceAll('_', ' ')}` : null,
                                ...t.critical_cells.slice(0, 1),
                              ].filter(Boolean).join('; ') || 'No safety flags'}
                            </dd>
                          </div>
                        ))}
                      </dl>
                    </section>
                  )}

                  {(drugScorecard.bbb_permeability || drugScorecard.exercise_concordance || drugScorecard.senolytic_status) && (
                    <section className="td-section">
                      <h3>BBB delivery, muscle exercise &amp; senolytic screen</h3>
                      <dl className="td-dl">
                        {drugScorecard.senolytic_status && (
                          <div>
                            <dt>Senolytic (Smer-Barreto 2023)</dt>
                            <dd>
                              <strong>{drugScorecard.senolytic_status.senolytic_class.replaceAll('_', ' ')}</strong>
                              {drugScorecard.senolytic_status.evidence_source && drugScorecard.senolytic_status.senolytic_class !== 'screened_negative'
                                ? ` (${drugScorecard.senolytic_status.evidence_source})`
                                : ''}
                            </dd>
                          </div>
                        )}
                        {drugScorecard.bbb_permeability && (
                          <div>
                            <dt>Blood-brain barrier (B3DB)</dt>
                            <dd>
                              <strong>{drugScorecard.bbb_permeability.bbb_class}</strong>
                              {drugScorecard.bbb_permeability.logbb != null ? ` (logBB ${drugScorecard.bbb_permeability.logbb.toFixed(2)})` : ''}
                              {`: ${drugScorecard.bbb_permeability.advisory}`}
                            </dd>
                          </div>
                        )}
                        {drugScorecard.exercise_concordance && (
                          <div>
                            <dt>MetaMEx muscle (66 trials)</dt>
                            <dd>
                              {drugScorecard.exercise_concordance.flag.replaceAll('_', ' ')} (TR {drugScorecard.exercise_concordance.tr_net >= 0 ? `+${drugScorecard.exercise_concordance.tr_net}` : drugScorecard.exercise_concordance.tr_net}, IN {drugScorecard.exercise_concordance.in_net >= 0 ? `+${drugScorecard.exercise_concordance.in_net}` : drugScorecard.exercise_concordance.in_net})
                            </dd>
                          </div>
                        )}
                      </dl>
                    </section>
                  )}

                  {drugScorecard.pharmacovigilance && (
                    <section className="td-section">
                      <h3>Pharmacovigilance, FDA FAERS &amp; PK/ADME</h3>
                      <dl className="td-dl">
                        <div>
                          <dt>Regulatory status</dt>
                          <dd>
                            {drugScorecard.pharmacovigilance.withdrawn
                              ? 'Market withdrawn'
                              : drugScorecard.pharmacovigilance.black_box_warning
                                ? 'FDA black-box warning'
                                : 'No withdrawal or boxed warning'}
                          </dd>
                        </div>
                        {drugScorecard.pharmacovigilance.toxicity_classes.length > 0 && (
                          <div>
                            <dt>Toxicity classes</dt>
                            <dd>{drugScorecard.pharmacovigilance.toxicity_classes.join(', ')}</dd>
                          </div>
                        )}
                        <div>
                          <dt>FDA FAERS signals</dt>
                          <dd>
                            {drugScorecard.pharmacovigilance.faers_total_signals > 0
                              ? `${drugScorecard.pharmacovigilance.faers_total_signals} total (${drugScorecard.pharmacovigilance.top_faers_events.slice(0, 3).map(e => e.name).join(', ')})`
                              : 'None recorded'}
                          </dd>
                        </div>
                        <div>
                          <dt>ClinPGx PK/ADME</dt>
                          <dd>
                            {drugScorecard.pharmacovigilance.pk_adme_genes.length > 0
                              ? drugScorecard.pharmacovigilance.pk_adme_genes.join(', ')
                              : (drugScorecard.pharmacovigilance.pgx_variant_count > 0
                                ? `${drugScorecard.pharmacovigilance.pgx_variant_count} pharmacogenomic variants`
                                : 'None recorded')}
                          </dd>
                        </div>
                      </dl>
                    </section>
                  )}

                  {(drugScorecard.non_human_models.nia_itp || drugScorecard.non_human_models.drugage) && (
                    <section className="td-section ds-model-card">
                      <h3>Non-human model lifespan (strictly separated)</h3>
                      <dl className="td-dl">
                        {drugScorecard.non_human_models.nia_itp && (
                          <div>
                            <dt>NIA ITP UM-HET3 mice</dt>
                            <dd>
                              {drugScorecard.non_human_models.nia_itp.verdict.replaceAll('_', ' ')} ({drugScorecard.non_human_models.nia_itp.sig_increases}/{drugScorecard.non_human_models.nia_itp.cohorts} cohorts; M {drugScorecard.non_human_models.nia_itp.male_best_pct != null ? `${drugScorecard.non_human_models.nia_itp.male_best_pct >= 0 ? '+' : ''}${drugScorecard.non_human_models.nia_itp.male_best_pct}%` : 'n/a'}, F {drugScorecard.non_human_models.nia_itp.female_best_pct != null ? `${drugScorecard.non_human_models.nia_itp.female_best_pct >= 0 ? '+' : ''}${drugScorecard.non_human_models.nia_itp.female_best_pct}%` : 'n/a'})
                            </dd>
                          </div>
                        )}
                        {drugScorecard.non_human_models.drugage && (
                          <div>
                            <dt>HAGR DrugAge 5</dt>
                            <dd>
                              {drugScorecard.non_human_models.drugage.significant_increases}/{drugScorecard.non_human_models.drugage.assays} significant increases ({drugScorecard.non_human_models.drugage.species.slice(0, 3).join(', ')})
                            </dd>
                          </div>
                        )}
                      </dl>
                    </section>
                  )}
                </>
              )}
            </div>
          </aside>
        </div>
      )}
    </div>
  );
}
