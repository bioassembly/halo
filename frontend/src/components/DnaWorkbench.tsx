import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type GeneDnaLocus, type PanTissueSomaticEntry } from '../lib/api';
import {
  DNA_CREW_LABELS,
  REGIME_META,
  SOMATIC_TISSUE_LABELS,
  computeDnaPlan,
  geneDnaBlueprintMarkdown,
  type GeneDnaPlanRow,
  type GenomicRegimeKey,
} from '../lib/dnaPlanner';
import { sitePath } from '../lib/site';
import DnaLocusTrack from './DnaLocusTrack';
import RejuvenationBlueprintPanel from './RejuvenationBlueprintPanel';

type MainTab = 'locus' | 'blueprint' | 'somatic';
type SomaticView = 'clones' | 'mtdna' | 'reset' | 'mammal';
type SomaticFilter = 'all' | 'multi' | 'repair' | 'reset';
type NatureFilter = 'all' | 'constrained_long_lived' | 'accelerated_long_lived' | 'dual_longevity_signal' | 'human_overlap';

const SOMATIC_TISSUES: { key: string; short: string; label: string }[] = [
  { key: 'blood', short: 'Blood', label: 'Blood (CHIP / HSCs)' },
  { key: 'oral_epithelium', short: 'Oral', label: 'Oral epithelium' },
  { key: 'esophagus', short: 'Esoph.', label: 'Esophagus' },
  { key: 'stomach', short: 'Stomach', label: 'Stomach lining' },
  { key: 'bladder', short: 'Bladder', label: 'Bladder urothelium' },
  { key: 'male_germline', short: 'Sperm', label: 'Male germline (sperm)' },
];

const MAIN_TABS: { id: MainTab; label: string }[] = [
  { id: 'locus', label: 'Locus & Guides' },
  { id: 'blueprint', label: 'Rejuvenation Blueprint' },
  { id: 'somatic', label: 'Somatic & Evolution' },
];

const PAGE_SIZE = 25;

const VALID_TARGET_ORGANS = new Set(['brain', 'heart', 'muscle', 'adipose', 'skin', 'immune', 'liver']);

function readInitialState(): {
  tab: MainTab;
  somaticView: SomaticView;
  gene: string;
  panelGenes: string[];
  targetOrgan: string;
} {
  const defaultPanel = ['CTSB', 'JUN', 'LGALS3', 'ETS1', 'IGFBP7'];
  if (typeof window === 'undefined') {
    return { tab: 'locus', somaticView: 'clones', gene: 'LMNA', panelGenes: defaultPanel, targetOrgan: '' };
  }
  const params = new URLSearchParams(window.location.search);
  const raw = params.get('tab') || '';
  const gene = (params.get('gene') || 'LMNA').trim().toUpperCase() || 'LMNA';
  const genesRaw = (params.get('genes') || '')
    .split(/[\s,;]+/)
    .map((s) => s.trim().toUpperCase())
    .filter(Boolean)
    .slice(0, 8);
  const panelGenes = genesRaw.length > 0 ? [...new Set(genesRaw)] : defaultPanel;
  const orgRaw = (params.get('organ') || '').trim().toLowerCase();
  const targetOrgan = VALID_TARGET_ORGANS.has(orgRaw) ? orgRaw : '';

  if (raw === 'blueprint' || genesRaw.length > 0 || targetOrgan) {
    return { tab: 'blueprint', somaticView: 'clones', gene, panelGenes, targetOrgan };
  }
  if (raw === 'somatic' || raw === 'damage') {
    return { tab: 'somatic', somaticView: 'clones', gene, panelGenes, targetOrgan };
  }
  if (raw === 'reset') return { tab: 'somatic', somaticView: 'reset', gene, panelGenes, targetOrgan };
  if (raw === 'nature') return { tab: 'somatic', somaticView: 'mammal', gene, panelGenes, targetOrgan };
  return { tab: 'locus', somaticView: 'clones', gene, panelGenes, targetOrgan };
}

function downloadMarkdown(filename: string, content: string) {
  const blob = new Blob([content], { type: 'text/markdown;charset=utf-8' });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}

function fmtP(val: number | null | undefined): string {
  if (val == null) return '-';
  if (val < 0.001) return val.toExponential(1);
  return val.toFixed(3);
}

function fmtSigned(val: number | null | undefined, digits = 2): string {
  if (val == null) return '-';
  return `${val >= 0 ? '+' : ''}${val.toFixed(digits)}`;
}

function entityHref(geneId: string, hash = ''): string {
  return `${sitePath('entity/')}?id=${encodeURIComponent(geneId)}${hash}`;
}

export default function DnaWorkbench() {
  const initial = useMemo(() => readInitialState(), []);
  const [cross, setCross] = useState<CrossSourceIndex | null>(null);
  const [dnaLoci, setDnaLoci] = useState<Record<string, GeneDnaLocus> | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [tab, setTab] = useState<MainTab>(initial.tab);

  // Tab 1 filters (kept intentionally minimal: search + 2 focused dropdowns)
  const [q, setQ] = useState('');
  const [regimeFilter, setRegimeFilter] = useState('');
  const [featureFilter, setFeatureFilter] = useState('');
  const [page, setPage] = useState(0);
  const [selectedSymbol, setSelectedSymbol] = useState<string>(initial.gene);

  // Tab 2 shared multiplexed rejuvenation panel (synced with URL query params)
  const [panelSymbols, setPanelSymbols] = useState<string[]>(initial.panelGenes);
  const [targetOrgan, setTargetOrgan] = useState<string>(initial.targetOrgan);

  // Tab 3 views
  const [somaticView, setSomaticView] = useState<SomaticView>(initial.somaticView);
  const [somaticFilter, setSomaticFilter] = useState<SomaticFilter>('all');
  const [somaticTissueFilter, setSomaticTissueFilter] = useState<string>('');
  const [natureFilter, setNatureFilter] = useState<NatureFilter>('all');

  useEffect(() => {
    Promise.all([api.crossSource(), api.dnaLoci().catch(() => null)])
      .then(([cs, loci]) => {
        setCross(cs);
        setDnaLoci(loci);
      })
      .catch((e) => setError(String(e)));
  }, []);

  const syncBlueprintUrl = (nextTab: MainTab, nextGenes: string[], nextOrgan: string) => {
    if (typeof window === 'undefined') return;
    const url = new URL(window.location.href);
    url.searchParams.set('tab', nextTab);
    if (nextTab === 'blueprint') {
      if (nextGenes.length > 0) url.searchParams.set('genes', nextGenes.join(','));
      else url.searchParams.delete('genes');
      if (nextOrgan) url.searchParams.set('organ', nextOrgan);
      else url.searchParams.delete('organ');
    } else {
      url.searchParams.delete('genes');
      url.searchParams.delete('organ');
    }
    window.history.replaceState({}, '', url.toString());
  };

  const switchTab = (next: MainTab) => {
    setTab(next);
    syncBlueprintUrl(next, panelSymbols, targetOrgan);
  };

  const updatePanelSymbols = (next: string[]) => {
    setPanelSymbols(next);
    if (tab === 'blueprint') syncBlueprintUrl('blueprint', next, targetOrgan);
  };

  const updateTargetOrgan = (next: string) => {
    setTargetOrgan(next);
    if (tab === 'blueprint') syncBlueprintUrl('blueprint', panelSymbols, next);
  };

  const fullPlan = useMemo(() => (cross ? computeDnaPlan(cross, { limit: 1060 }) : null), [cross]);

  const filteredPlan = useMemo(() => {
    if (!cross) return null;
    const orgEnh = featureFilter.startsWith('org3d:') ? featureFilter.slice(6) : '';
    return computeDnaPlan(cross, {
      regime: regimeFilter,
      epigenetic_guides_only: featureFilter === 'epigenetic_guides',
      organ_enhancer: orgEnh,
      damage_cpg_only: featureFilter === 'damage_cpg',
      aav_fit: featureFilter === 'single_aav' ? 'single_aav' : '',
      dna_crew: featureFilter === 'dna_repair' ? 'any_repair' : '',
      progeroid_only: featureFilter === 'progeria',
      base_editable_only: featureFilter === 'base_editable',
      promoter_cpg_only: featureFilter === 'promoter_cpg',
      somatic_tissue: featureFilter === 'somatic_multi' ? 'multi_tissue' : '',
      q,
      limit: 1060,
    });
  }, [cross, regimeFilter, featureFilter, q]);

  const pageRows = useMemo(() => {
    if (!filteredPlan) return [];
    const start = page * PAGE_SIZE;
    return filteredPlan.rows.slice(start, start + PAGE_SIZE);
  }, [filteredPlan, page]);

  const totalPages = filteredPlan ? Math.max(1, Math.ceil(filteredPlan.total / PAGE_SIZE)) : 1;

  const selectedRow: GeneDnaPlanRow | null = useMemo(() => {
    if (!filteredPlan || !fullPlan) return null;
    const hitInFiltered = filteredPlan.rows.find((r) => r.symbol === selectedSymbol);
    if (hitInFiltered) return hitInFiltered;
    if (filteredPlan.rows.length > 0) return filteredPlan.rows[0];
    return fullPlan.rows.find((r) => r.symbol === selectedSymbol) ?? fullPlan.rows[0] ?? null;
  }, [filteredPlan, fullPlan, selectedSymbol]);

  const somaticData = useMemo(() => {
    if (!cross || !fullPlan) return null;
    const bySym = new Map(fullPlan.rows.map((r) => [r.symbol, r]));
    const profiles = Object.values(cross.gene_profiles);

    const clones = profiles
      .filter((p) => (p.pan_tissue_somatic?.length ?? 0) > 0 || Boolean(p.somatic_tissue) || (p.chip?.somatic_carriers ?? 0) > 0)
      .map((p) => {
        const entries = p.pan_tissue_somatic ?? [];
        const byTissue: Record<string, PanTissueSomaticEntry> = {};
        for (const e of entries) byTissue[e.tissue] = e;
        const posCount = entries.filter((e) => e.positively_selected).length;
        const plan = bySym.get(p.symbol)!;
        return {
          profile: p,
          plan,
          entries,
          byTissue,
          tissueCount: entries.length,
          posCount,
          isRepairOrChromatin: Boolean(plan.is_dna_repair || plan.is_chromatin || plan.is_telomere_crew),
          hasReset: Boolean(p.transient_reprogramming || p.human_interventions?.mptr_state),
        };
      })
      .sort((a, b) => (
        (b.tissueCount - a.tissueCount)
        || (b.posCount - a.posCount)
        || (b.entries.reduce((s, x) => s + x.mut_count, 0) - a.entries.reduce((s, x) => s + x.mut_count, 0))
        || a.profile.symbol.localeCompare(b.profile.symbol)
      ));

    const mtdna = profiles
      .filter((p) => Boolean(p.mtdna_genetics))
      .map((p) => ({ profile: p, plan: bySym.get(p.symbol)!, mt: p.mtdna_genetics! }))
      .sort((a, b) => {
        const pa = Math.min(a.mt.exwas_p ?? 1, a.mt.gwas_p ?? 1);
        const pb = Math.min(b.mt.exwas_p ?? 1, b.mt.gwas_p ?? 1);
        return (pa - pb) || a.profile.symbol.localeCompare(b.profile.symbol);
      });

    const consensusReset = profiles
      .filter((p) => Boolean(p.transient_reprogramming) && Boolean(p.human_interventions?.mptr_state))
      .map((p) => ({
        profile: p,
        plan: bySym.get(p.symbol)!,
        tr: p.transient_reprogramming!,
        mptr: p.human_interventions!.mptr_state!,
      }))
      .sort((a, b) => (a.plan.safety_flag_count - b.plan.safety_flag_count) || (b.plan.sc_organ_count - a.plan.sc_organ_count) || a.profile.symbol.localeCompare(b.profile.symbol));

    const species = [...(cross.mammal_somatic_rates ?? [])].sort((a, b) => a.sbs_per_genome_per_year - b.sbs_per_genome_per_year);
    const maxRate = Math.max(...species.map((s) => s.sbs_per_genome_per_year), 1);
    const evoRows = profiles
      .filter((p) => Boolean(p.mammal_evolution))
      .map((p) => ({
        profile: p,
        plan: bySym.get(p.symbol)!,
        evo: p.mammal_evolution!,
        hasHumanAnchor: Boolean((p.longevitymap?.significant ?? 0) > 0 || p.centenarian_proteome?.centenarian_class === 'youth_preserved' || p.dna_arch?.is_dna_repair),
      }))
      .sort((a, b) => ((a.evo.min_p ?? 1) - (b.evo.min_p ?? 1)) || a.profile.symbol.localeCompare(b.profile.symbol));

    return { clones, mtdna, consensusReset, species, maxRate, evoRows };
  }, [cross, fullPlan]);

  if (error) return <p role="alert">Could not load DNA data: {error}</p>;
  if (!cross || !fullPlan || !filteredPlan || !somaticData) {
    return <p>Loading Genome &amp; Editing data...</p>;
  }

  const s = fullPlan.summary;
  const rc = s.regime_counts;
  const hasActiveFilters = Boolean(q.trim() || regimeFilter || featureFilter);

  const visibleSomatic = somaticData.clones.filter((item) => {
    if (somaticFilter === 'multi' && item.tissueCount < 2) return false;
    if (somaticFilter === 'repair' && !item.isRepairOrChromatin) return false;
    if (somaticFilter === 'reset' && !item.hasReset) return false;
    if (somaticTissueFilter && !item.byTissue[somaticTissueFilter]) return false;
    return true;
  });

  const visibleNature = somaticData.evoRows.filter((item) => {
    if (natureFilter === 'all') return true;
    if (natureFilter === 'human_overlap') return item.hasHumanAnchor;
    return item.evo.evolution_class === natureFilter;
  });

  const togglePanelGene = (sym: string) => {
    if (panelSymbols.includes(sym)) {
      setPanelSymbols(panelSymbols.filter((x) => x !== sym));
    } else if (panelSymbols.length < 8) {
      setPanelSymbols([...panelSymbols, sym]);
    }
  };

  return (
    <div>
      <div className="dna-tabs" role="tablist" aria-label="Genome and editing workbench sections">
        {MAIN_TABS.map((item) => (
          <button
            key={item.id}
            type="button"
            role="tab"
            aria-selected={tab === item.id}
            onClick={() => switchTab(item.id)}
          >
            {item.label}
          </button>
        ))}
      </div>

      {tab === 'locus' && (
        <section aria-label="Locus maps and verified CRISPR guides">
          <p className="dna-note">
            {rc.safe_editable} of {s.total_genes.toLocaleString('en-US')} aging genes sit in the Safe Editable Subspace (relaxed coding constraint, zero somatic clone drivers, rich ENCODE V3 regulatory elements), with sequence-verified base, prime, and epigenetic guides. Click any gene to inspect its GRCh38 locus and copy ready-to-order BsmBI oligos.
          </p>

          <div className="dna-filters">
            <input
              type="search"
              value={q}
              onChange={(e) => { setQ(e.target.value); setPage(0); }}
              placeholder="Search gene, chromosome, or syndrome (e.g. LMNA, CTSB, FOXO3)..."
              aria-label="Search genome genes"
            />
            <select
              aria-label="Filter by Constraint-Plasticity regime"
              value={regimeFilter}
              onChange={(e) => { setRegimeFilter(e.target.value); setPage(0); }}
            >
              <option value="">All 4 regimes ({s.total_genes})</option>
              {(['safe_editable', 'locked_clonal', 'essential_hub', 'peripheral'] as GenomicRegimeKey[]).map((key) => (
                <option key={key} value={key}>
                  {REGIME_META[key].short} ({rc[key] ?? 0})
                </option>
              ))}
            </select>
            <select
              aria-label="Filter by genomic editing feature"
              value={featureFilter}
              onChange={(e) => { setFeatureFilter(e.target.value); setPage(0); }}
            >
              <option value="">All features</option>
              <option value="org3d:any">Clean 1-organ 3D enhancers ({s.organ_enhancer_genes})</option>
              <option value="org3d:brain">Brain-only 3D enhancer</option>
              <option value="org3d:heart">Heart-only 3D enhancer</option>
              <option value="org3d:muscle">Muscle-only 3D enhancer</option>
              <option value="org3d:adipose">Adipose-only 3D enhancer</option>
              <option value="org3d:skin">Skin-only 3D enhancer</option>
              <option value="org3d:immune">Immune-only 3D enhancer</option>
              <option value="org3d:liver">Liver-only 3D enhancer</option>
              <option value="epigenetic_guides">Has epigenetic guides ({s.epigenetic_guide_genes})</option>
              <option value="damage_cpg">Ying 2024 DamAge causal CpGs ({s.damage_cpg_genes})</option>
              <option value="single_aav">Fits single AAV &lt;=3.3 kb ({s.aav_counts.single_aav ?? 0})</option>
              <option value="base_editable">Base-editable ClinVar variants ({s.base_editable_clinvar_genes})</option>
              <option value="promoter_cpg">Promoter aging CpGs ({s.promoter_cpg_genes})</option>
              <option value="dna_repair">DNA repair crews ({s.dna_repair_genes})</option>
              <option value="progeria">Progeroid syndromes ({s.progeroid_genes})</option>
              <option value="somatic_multi">Multi-tissue somatic drivers ({s.multi_tissue_somatic_genes})</option>
            </select>
            {hasActiveFilters && (
              <button
                type="button"
                className="dna-btn"
                onClick={() => { setQ(''); setRegimeFilter(''); setFeatureFilter(''); setPage(0); }}
              >
                Reset
              </button>
            )}
          </div>

          <div className="dna-split">
            <div>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Genomic regime</th>
                      <th>Guides &amp; cCREs</th>
                      <th>Coding size</th>
                      <th>Key evidence</th>
                    </tr>
                  </thead>
                  <tbody>
                    {pageRows.length === 0 ? (
                      <tr>
                        <td colSpan={5}>No genes match these filters.</td>
                      </tr>
                    ) : pageRows.map((row) => {
                      const rm = REGIME_META[row.genomic_regime];
                      return (
                        <tr
                          key={row.entrez}
                          className={`is-row-clickable${selectedRow?.symbol === row.symbol ? ' is-selected' : ''}`}
                          onClick={() => setSelectedSymbol(row.symbol)}
                        >
                          <td>
                            <strong>{row.symbol}</strong>
                            <span className="dna-sub-meta">
                              {row.chromosome ? `chr${row.chromosome}` : 'GRCh38'}
                              {row.sc_organ_count > 0 ? `, ${row.sc_organ_count}/6 organs` : ''}
                            </span>
                          </td>
                          <td>
                            <span className={`dna-tone dna-tone-${rm.tone}`}>{rm.short}</span>
                            {row.loeuf != null && (
                              <span className="dna-sub-meta">LOEUF {row.loeuf.toFixed(2)}</span>
                            )}
                          </td>
                          <td>
                            <div>{row.epigenetic_guide_count > 0 ? `${row.epigenetic_guide_count} epi guide${row.epigenetic_guide_count === 1 ? '' : 's'}` : '-'}</div>
                            <span className="dna-sub-meta">
                              {row.uncapped_ccre_count} cCREs
                              {row.clean_organ_enhancers.length > 0 ? ` | 3D: ${row.clean_organ_enhancers.slice(0, 2).join(', ')}${row.clean_organ_enhancers.length > 2 ? '+' : ''}` : ''}
                            </span>
                          </td>
                          <td>
                            <div>{row.cds_bp != null ? `${row.cds_bp.toLocaleString('en-US')} bp` : 'ncRNA'}</div>
                            <span className="dna-sub-meta">{row.aav_fit_label}</span>
                          </td>
                          <td>{row.evidence_summary}</td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              </div>

              <div className="dna-pager">
                <span>
                  {filteredPlan.total === 0 ? 0 : page * PAGE_SIZE + 1}-{Math.min((page + 1) * PAGE_SIZE, filteredPlan.total)} of {filteredPlan.total.toLocaleString('en-US')}
                </span>
                <div style={{ display: 'flex', gap: 6 }}>
                  <button type="button" className="dna-btn" disabled={page === 0} onClick={() => setPage((p) => Math.max(0, p - 1))}>
                    Previous
                  </button>
                  <button type="button" className="dna-btn" disabled={page + 1 >= totalPages} onClick={() => setPage((p) => Math.min(totalPages - 1, p + 1))}>
                    Next
                  </button>
                </div>
              </div>
            </div>

            {selectedRow && (() => {
              const selLocus = dnaLoci?.[selectedRow.symbol] ?? null;
              const canonicalLocusText = selLocus && selLocus.tx_start && selLocus.tx_end
                ? `chr${selLocus.chromosome}:${selLocus.tx_start.toLocaleString('en-US')}-${selLocus.tx_end.toLocaleString('en-US')} (${selLocus.strand})`
                : (selectedRow.locus || 'GRCh38');
              const rm = REGIME_META[selectedRow.genomic_regime];
              const epiGuides = selLocus?.epigenetic_guides ?? [];
              const inPanel = panelSymbols.includes(selectedRow.symbol);

              return (
                <aside className="dna-detail" aria-label="Selected gene DNA profile">
                  <div className="dna-detail-head">
                    <div>
                      <h2>{selectedRow.symbol}</h2>
                      <p className="dna-locus">
                        {canonicalLocusText} | {selLocus?.transcript_id || selectedRow.canonical_transcript || selectedRow.biotype}
                      </p>
                    </div>
                    <button
                      type="button"
                      className={`dna-btn dna-btn-sm${inPanel ? '' : ' dna-btn-primary'}`}
                      onClick={() => togglePanelGene(selectedRow.symbol)}
                    >
                      {inPanel ? 'In Blueprint' : '+ Add to Blueprint'}
                    </button>
                  </div>

                  <DnaLocusTrack
                    symbol={selectedRow.symbol}
                    ensemblTranscript={selectedRow.canonical_transcript}
                    locus={selLocus}
                    cdsBp={selectedRow.cds_bp}
                    aavFitLabel={selectedRow.aav_fit_label}
                  />

                  <dl className="dna-kv">
                    <div>
                      <dt>Constraint-Plasticity Regime</dt>
                      <dd>
                        <span className={`dna-tone dna-tone-${rm.tone}`}>{rm.label}</span>
                        {selectedRow.loeuf != null ? ` (LOEUF ${selectedRow.loeuf.toFixed(2)}, ${selectedRow.uncapped_ccre_count} ENCODE cCREs)` : ` (${selectedRow.uncapped_ccre_count} ENCODE cCREs)`}
                      </dd>
                    </div>
                    <div>
                      <dt>Coding DNA &amp; delivery capacity</dt>
                      <dd>
                        {selectedRow.cds_bp != null
                          ? `${selectedRow.cds_bp.toLocaleString('en-US')} bp (${selectedRow.protein_aa ?? '?'} aa) | ${selectedRow.aav_fit_label}`
                          : selectedRow.aav_fit_label}
                      </dd>
                    </div>
                    {selectedRow.sc_organs.length > 0 && (
                      <div>
                        <dt>Aging human organs ({selectedRow.sc_organ_count}/6 single-cell)</dt>
                        <dd>{selectedRow.sc_organs.join(', ')}</dd>
                      </div>
                    )}
                    {selectedRow.dna_crews.length > 0 && (
                      <div>
                        <dt>DNA maintenance pathway</dt>
                        <dd>{selectedRow.dna_crews.map((c) => DNA_CREW_LABELS[c] ?? c).join(', ')}</dd>
                      </div>
                    )}
                  </dl>

                  {epiGuides.length > 0 && (
                    <details className="dna-epi-fold" open>
                      <summary>Epigenetic &amp; enhancer guides ({epiGuides.length})</summary>
                      <div className="dna-epi-list">
                        {epiGuides.map((eg) => (
                          <div key={`${eg.target_id}-${eg.spacer}`} className="dna-epi-item">
                            <div>
                              <strong>{eg.target_id}</strong> ({eg.element_class}, {eg.modality})
                            </div>
                            <div className="dna-site-mono">
                              5&apos;-{eg.spacer}-3&apos; [{eg.pam}] (score {eg.score.toFixed(0)}, {eg.dist_bp} bp)
                            </div>
                            <div className="dna-site-mono">
                              Fwd: {eg.oligo_fwd} | Rev: {eg.oligo_rev}
                            </div>
                          </div>
                        ))}
                      </div>
                    </details>
                  )}

                  <strong style={{ fontSize: '.82rem', color: 'var(--subtle)' }}>Safety context</strong>
                  <ul className="dna-list">
                    {selectedRow.safety_context.length > 0 ? (
                      selectedRow.safety_context.map((g) => <li key={g}>{g}</li>)
                    ) : (
                      <li>No essential-gene, cancer-driver, somatic-clone, or progeroid flags recorded.</li>
                    )}
                  </ul>

                  <div className="dna-actions-row">
                    <a className="dna-btn" href={entityHref(selectedRow.id, '#risk-check')}>
                      Gene dossier
                    </a>
                    <button
                      type="button"
                      className="dna-btn"
                      onClick={() => switchTab('blueprint')}
                    >
                      Open Blueprint ({panelSymbols.length})
                    </button>
                    <button
                      type="button"
                      className="dna-btn"
                      onClick={() => downloadMarkdown(`halo-dna-${selectedRow.symbol.toLowerCase()}.md`, geneDnaBlueprintMarkdown(selectedRow))}
                    >
                      Export (.md)
                    </button>
                  </div>
                </aside>
              );
            })()}
          </div>
        </section>
      )}

      {tab === 'blueprint' && (
        <RejuvenationBlueprintPanel
          cross={cross}
          dnaLoci={dnaLoci}
          panelSymbols={panelSymbols}
          targetOrgan={targetOrgan}
          onChangePanel={updatePanelSymbols}
          onChangeTargetOrgan={updateTargetOrgan}
          onInspectGene={(sym) => {
            setSelectedSymbol(sym);
            switchTab('locus');
          }}
        />
      )}

      {tab === 'somatic' && (
        <section aria-label="Somatic mosaicism, mtDNA control, cell reset, and comparative evolution">
          <div className="dna-subtabs" role="group" aria-label="Somatic and evolutionary genomics views">
            <button type="button" aria-pressed={somaticView === 'clones'} onClick={() => setSomaticView('clones')}>
              6-tissue somatic clones ({somaticData.clones.length})
            </button>
            <button type="button" aria-pressed={somaticView === 'mtdna'} onClick={() => setSomaticView('mtdna')}>
              Nuclear mtDNA control ({somaticData.mtdna.length})
            </button>
            <button type="button" aria-pressed={somaticView === 'reset'} onClick={() => setSomaticView('reset')}>
              Human cell reset ({somaticData.consensusReset.length})
            </button>
            <button type="button" aria-pressed={somaticView === 'mammal'} onClick={() => setSomaticView('mammal')}>
              Mammal scaling &amp; evolution ({somaticData.species.length} / {somaticData.evoRows.length})
            </button>
          </div>

          {somaticView === 'clones' && (
            <>
              <p className="dna-note">
                Normal aging human somatic clonal expansion across 6 CC BY 4.0 cohorts: Blood CHIP/HSCs (Kar 2022 + Lawson 2025), Oral epithelium (Lawson 2025), Esophagus (Abby 2023), Stomach lining (Coorens 2025), Bladder urothelium (Calvet 2025), and Male germline/sperm (Neville 2025). Solid dot indicates positive selection (dN/dS q &lt; 0.05) or recurrent clonal driver.
              </p>

              <div className="dna-filters">
                <select
                  aria-label="Filter somatic clone subset"
                  value={somaticFilter}
                  onChange={(e) => setSomaticFilter(e.target.value as SomaticFilter)}
                >
                  <option value="all">All somatic clone genes ({somaticData.clones.length})</option>
                  <option value="multi">Multi-tissue drivers 2+ ({somaticData.clones.filter((x) => x.tissueCount >= 2).length})</option>
                  <option value="repair">DNA repair / chromatin ({somaticData.clones.filter((x) => x.isRepairOrChromatin).length})</option>
                  <option value="reset">Reprogramming overlap ({somaticData.clones.filter((x) => x.hasReset).length})</option>
                </select>
                <select
                  aria-label="Filter by normal human tissue"
                  value={somaticTissueFilter}
                  onChange={(e) => setSomaticTissueFilter(e.target.value)}
                >
                  <option value="">All 6 normal tissues</option>
                  {SOMATIC_TISSUES.map((t) => (
                    <option key={t.key} value={t.key}>
                      {SOMATIC_TISSUE_LABELS[t.key] ?? t.label}
                    </option>
                  ))}
                </select>
                <span className="dna-sub-meta">{visibleSomatic.length} genes</span>
              </div>

              <div className="dna-table-wrap">
                <table className="dna-table dna-som-table" aria-label="Pan-tissue normal human somatic clonal selection matrix">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Tissues</th>
                      {SOMATIC_TISSUES.map((t) => (
                        <th key={t.key} title={t.label}>{t.short}</th>
                      ))}
                      <th>Aging / safety context</th>
                    </tr>
                  </thead>
                  <tbody>
                    {visibleSomatic.map((item) => {
                      const ctxBits = [
                        item.profile.clinical?.is_cancer_driver ? 'Cancer driver' : '',
                        item.plan.is_dna_repair ? 'DNA repair' : '',
                        item.plan.is_chromatin ? 'Chromatin' : '',
                        item.plan.consensus_cell_reset ? 'Consensus cell reset' : (item.hasReset ? 'Cell reset' : ''),
                        item.plan.progeroid_syndromes.length > 0 ? 'Progeroid' : '',
                      ].filter(Boolean);
                      return (
                        <tr key={item.profile.id}>
                          <td>
                            <a href={entityHref(item.profile.id, '#risk-check')}><strong>{item.profile.symbol}</strong></a>
                            <button
                              type="button"
                              className="dna-inline-link"
                              onClick={() => { setSelectedSymbol(item.profile.symbol); switchTab('locus'); }}
                            >
                              Locus map
                            </button>
                          </td>
                          <td>
                            <strong>{item.tissueCount}/6</strong>
                            {item.posCount > 0 && <span className="dna-sub-meta">{item.posCount} pos. sel.</span>}
                          </td>
                          {SOMATIC_TISSUES.map((t) => {
                            const hit = item.byTissue[t.key];
                            if (!hit) return <td key={t.key} className="dna-som-empty">-</td>;
                            const val = hit.donor_or_carrier_count && t.key === 'blood'
                              ? hit.donor_or_carrier_count.toLocaleString('en-US')
                              : hit.mut_count.toLocaleString('en-US');
                            const tip = `${hit.tissue_label} (${hit.study}): ${hit.notes}`
                              + (hit.dnds_omega != null ? ` | max dN/dS ${hit.dnds_omega}` : '')
                              + (hit.q_value != null ? ` | q=${fmtP(hit.q_value)}` : '');
                            return (
                              <td key={t.key}>
                                <span className={`dna-som-cell ${hit.positively_selected ? 'is-pos' : 'is-obs'}`} title={tip}>
                                  <span className="dna-som-dot" aria-hidden="true" />
                                  {val}
                                </span>
                              </td>
                            );
                          })}
                          <td>{ctxBits.join('; ') || '-'}</td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              </div>
            </>
          )}

          {somaticView === 'mtdna' && (
            <>
              <p className="dna-note">
                UK Biobank nuclear genes controlling human mitochondrial DNA copy number and heteroplasmy (Chong 2022 eLife N=395k; Gupta 2023 Nature N=295k).
              </p>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>mtDNA effect</th>
                      <th>Rare-variant ExWAS (Chong 2022)</th>
                      <th>GWAS / heteroplasmy</th>
                    </tr>
                  </thead>
                  <tbody>
                    {somaticData.mtdna.map((item) => (
                      <tr key={item.profile.id}>
                        <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                        <td>
                          <span className={`dna-tone ${item.mt.mtdna_effect === 'lof_increases_mtdna_cn' ? 'dna-tone-good' : item.mt.mtdna_effect === 'lof_decreases_mtdna_cn' ? 'dna-tone-warn' : 'dna-tone-info'}`}>
                            {item.mt.mtdna_effect === 'lof_increases_mtdna_cn'
                              ? 'LoF raises mtDNA copy number'
                              : item.mt.mtdna_effect === 'lof_decreases_mtdna_cn'
                                ? 'LoF lowers mtDNA copy number'
                                : 'GWAS / heteroplasmy locus'}
                          </span>
                        </td>
                        <td>
                          {item.mt.in_chong_exwas
                            ? `beta ${fmtSigned(item.mt.exwas_beta, 3)}, p=${fmtP(item.mt.exwas_p)} (${item.mt.exwas_carriers ?? '?'} carriers)`
                            : '-'}
                        </td>
                        <td>
                          {[
                            item.mt.in_chong_gwas ? `GWAS p=${fmtP(item.mt.gwas_p)}` : '',
                            item.mt.in_gupta_heteroplasmy ? `Gupta (${item.mt.gupta_traits.join(', ')})` : '',
                          ].filter(Boolean).join('; ') || '-'}
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </>
          )}

          {somaticView === 'reset' && (
            <>
              <p className="dna-note">
                {somaticData.consensusReset.length} genes reproduced across both transient human reprogramming cohorts: Sarkar 2020 (non-integrative OSKMLN mRNA in aged human fibroblasts and endothelial cells) and Gill 2022 (OSKM maturation-phase transient reprogramming).
              </p>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Genomic regime</th>
                      <th>Sarkar 2020 (aged cells)</th>
                      <th>Gill 2022 (MPTR)</th>
                      <th>Coding size</th>
                    </tr>
                  </thead>
                  <tbody>
                    {somaticData.consensusReset.map((item) => {
                      const rm = REGIME_META[item.plan.genomic_regime];
                      return (
                        <tr key={item.profile.id}>
                          <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                          <td><span className={`dna-tone dna-tone-${rm.tone}`}>{rm.short}</span></td>
                          <td>{item.tr.cell_types.join(', ')} ({item.tr.reprog_direction})</td>
                          <td>{item.mptr === 'temp_down' ? 'Transient down' : item.mptr === 'temp_up' ? 'Transient up' : 'Persistent'}</td>
                          <td>{item.plan.aav_fit_label}</td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              </div>
            </>
          )}

          {somaticView === 'mammal' && (
            <>
              <p className="dna-note">
                <strong>Non-human comparative genomics</strong> (separated from human clinical records): somatic DNA mutation rates across 15 mammals (Cagan 2022 Nature, scaling law R_SBS proportional to L^-0.862) and evolutionary selection across 61 mammals (Kowalczyk 2020 eLife).
              </p>

              <h2 className="dna-section-head">Annual somatic DNA mutation rate across 15 mammals (Cagan 2022)</h2>
              <div className="dna-bars" role="list" aria-label="Mammal somatic DNA mutation rates per year">
                {somaticData.species.map((row) => {
                  const pct = Math.max(4, Math.round((row.sbs_per_genome_per_year / somaticData.maxRate) * 100));
                  const cls = row.species === 'Human' ? 'is-human' : row.species === 'Mouse' ? 'is-mouse' : '';
                  return (
                    <div key={row.species} className="dna-bar-row" role="listitem">
                      <div>
                        <strong>{row.species}</strong>
                        {row.max_longevity_yr != null && (
                          <span className="dna-sub-meta">Max {row.max_longevity_yr} yrs</span>
                        )}
                      </div>
                      <div className="dna-bar-track" aria-hidden="true">
                        <div className={`dna-bar-fill ${cls}`} style={{ width: `${pct}%` }} />
                      </div>
                      <div style={{ textAlign: 'right' }}>
                        <strong>{row.sbs_per_genome_per_year.toFixed(1)}</strong> muts/yr
                        {row.end_of_lifespan_burden != null && (
                          <span className="dna-sub-meta">~{row.end_of_lifespan_burden.toLocaleString('en-US')} total</span>
                        )}
                      </div>
                    </div>
                  );
                })}
              </div>

              <div className="dna-filters" style={{ marginTop: 20 }}>
                <h2 className="dna-section-head" style={{ margin: 0, marginRight: 'auto' }}>
                  61-mammal longevity DNA evolution (Kowalczyk 2020)
                </h2>
                <select
                  aria-label="Filter mammal longevity evolution genes"
                  value={natureFilter}
                  onChange={(e) => setNatureFilter(e.target.value as NatureFilter)}
                >
                  <option value="all">All ({somaticData.evoRows.length})</option>
                  <option value="constrained_long_lived">Constrained ({somaticData.evoRows.filter((r) => r.evo.evolution_class === 'constrained_long_lived').length})</option>
                  <option value="accelerated_long_lived">Accelerated ({somaticData.evoRows.filter((r) => r.evo.evolution_class === 'accelerated_long_lived').length})</option>
                  <option value="dual_longevity_signal">Both 3L &amp; ELL ({somaticData.evoRows.filter((r) => r.evo.evolution_class === 'dual_longevity_signal').length})</option>
                  <option value="human_overlap">With human anchor ({somaticData.evoRows.filter((r) => r.hasHumanAnchor).length})</option>
                </select>
              </div>

              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>61-mammal class</th>
                      <th>3L (long-lived large)</th>
                      <th>ELL (long-lived for size)</th>
                      <th>Human overlap</th>
                    </tr>
                  </thead>
                  <tbody>
                    {visibleNature.map((item) => (
                      <tr key={item.profile.id}>
                        <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                        <td>
                          <span className={`dna-tone ${item.evo.evolution_class === 'constrained_long_lived' ? 'dna-tone-good' : item.evo.evolution_class === 'accelerated_long_lived' ? 'dna-tone-accent' : 'dna-tone-info'}`}>
                            {item.evo.evolution_class === 'constrained_long_lived'
                              ? 'Constrained'
                              : item.evo.evolution_class === 'accelerated_long_lived'
                                ? 'Accelerated'
                                : 'Dual 3L + ELL'}
                          </span>
                        </td>
                        <td>{item.evo.rho_3l != null ? `rho ${fmtSigned(item.evo.rho_3l, 2)} (p=${fmtP(item.evo.p_3l)})` : '-'}</td>
                        <td>{item.evo.rho_ell != null ? `rho ${fmtSigned(item.evo.rho_ell, 2)} (p=${fmtP(item.evo.p_ell)})` : '-'}</td>
                        <td>
                          {[
                            item.plan.is_dna_repair ? 'DNA repair' : '',
                            item.plan.longevitymap_sig > 0 ? `LongevityMap (${item.plan.longevitymap_sig})` : '',
                            item.profile.centenarian_proteome?.centenarian_class === 'youth_preserved' ? 'SWISS100 youth-preserved' : '',
                          ].filter(Boolean).join('; ') || '-'}
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </>
          )}
        </section>
      )}
    </div>
  );
}
