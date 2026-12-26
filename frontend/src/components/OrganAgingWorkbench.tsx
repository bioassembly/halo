import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type GeneProfile } from '../lib/api';
import { AAV_FIT_LABELS, REGIME_META, type GenomicRegimeKey } from '../lib/dnaPlanner';
import { entityPath, sitePath } from '../lib/site';

type ViewTab = 'single_cell' | 'waves';
type OrganScope = 'pan_organ' | 'brain' | 'muscle' | 'heart' | 'adipose' | 'skin' | 'immune';

interface ScOrganMeta {
  key: Exclude<OrganScope, 'pan_organ'>;
  label: string;
  study: string;
  gtexKey: string;
  summary: string;
}

const SC_ORGANS: ScOrganMeta[] = [
  {
    key: 'brain',
    label: 'Brain',
    study: 'SEA-AD 2024 (Gabitto et al., Nat. Neurosci.)',
    gtexKey: 'brain',
    summary: 'Vulnerable Sst and Pvalb cortical interneurons, microglia plaque states, and AD pathology modules.',
  },
  {
    key: 'muscle',
    label: 'Muscle',
    study: 'Kedlian et al., Nat. Aging 2024',
    gtexKey: 'muscle',
    summary: 'Human skeletal muscle stem cells (MuSCs), myofiber shifts, and neuromuscular junction aging across 17 donors.',
  },
  {
    key: 'heart',
    label: 'Heart',
    study: 'Read et al., Commun. Biol. 2024',
    gtexKey: 'heart',
    summary: 'Human cardiac single-nucleus RNA and snATAC chromatin-motif aging across cardiomyocytes, fibroblasts, and endothelium.',
  },
  {
    key: 'adipose',
    label: 'Adipose',
    study: 'Whytock et al., Aging Cell 2024',
    gtexKey: 'adipose',
    summary: 'Subcutaneous white adipose pre-adipocytes, mature adipocytes, adipose stem cells, and vascular stroma.',
  },
  {
    key: 'skin',
    label: 'Skin',
    study: 'Sole-Boldo et al., Commun. Biol. 2020',
    gtexKey: 'skin',
    summary: 'Human dermal fibroblast subpopulations (secretory-reticular, pro-inflammatory, papillary, mesenchymal).',
  },
  {
    key: 'immune',
    label: 'Immune',
    study: 'Li et al., Nat. Aging 2025',
    gtexKey: 'immune',
    summary: 'Single-cell human circulating immune aging clocks across five primary lymphoid and myeloid lineages.',
  },
];

type TargetEntry = GeneProfile & { entrez: string };

function scDetailForOrgan(g: TargetEntry, org: Exclude<OrganScope, 'pan_organ'>): string {
  if (org === 'brain' && g.brain_seaad) {
    const b = g.brain_seaad;
    const bits = [b.neuron_vulnerability.replaceAll('_', ' ')];
    if (b.is_microglia_plaque) bits.push('microglia plaque');
    if (b.is_interferon_brain) bits.push('interferon');
    if (b.is_ad_gwas) bits.push('AD GWAS');
    return bits.join(', ');
  }
  if (org === 'muscle' && g.muscle_sc) {
    const m = g.muscle_sc;
    const bits = [`${m.consensus_direction} (${m.n_total_hits} cell hits)`];
    if (m.musc_direction) bits.push(`MuSC ${m.musc_direction}`);
    if (m.nmj_changed) bits.push('NMJ');
    return bits.join(', ');
  }
  if (org === 'heart' && g.heart_sc) {
    const h = g.heart_sc;
    const bits = [`${h.consensus_direction} (${h.n_celltypes_rna} RNA)`];
    if (h.cardiomyocyte_dir) bits.push(`CM ${h.cardiomyocyte_dir}`);
    if (h.in_snatac_motif) bits.push('snATAC motif');
    return bits.join(', ');
  }
  if (org === 'adipose' && g.adipose_sc) {
    const a = g.adipose_sc;
    const bits = [`${a.consensus_direction} (${a.n_celltypes} clusters)`];
    if (a.preadipocyte_dir) bits.push(`pre-adipo ${a.preadipocyte_dir}`);
    if (a.whr_correlated) bits.push('WHR linked');
    return bits.join(', ');
  }
  if (org === 'skin' && g.skin_sc) {
    const sk = g.skin_sc;
    const bits = [`${sk.consensus_direction} (${sk.n_subpops} subpops)`];
    if (sk.proinf_dir) bits.push(`pro-inf ${sk.proinf_dir}`);
    if (sk.reticular_dir) bits.push(`reticular ${sk.reticular_dir}`);
    return bits.join(', ');
  }
  if (org === 'immune' && g.sc_immune_clock) {
    const ic = g.sc_immune_clock;
    return `${ic.direction.replaceAll('_', ' ')} (${ic.lineage_count} lineages, top ${ic.dominant_lineage})`;
  }
  return '-';
}

function inBulkGtexOrgan(g: TargetEntry, gtexKey: string): boolean {
  const ta = g.tissue_aging;
  if (!ta) return false;
  return ta.up_organs.includes(gtexKey) || ta.down_organs.includes(gtexKey) || ta.mixed_organs.includes(gtexKey);
}

function fmtSigned(val: number | null | undefined, digits = 2): string {
  if (val == null) return '-';
  return `${val >= 0 ? '+' : ''}${val.toFixed(digits)}`;
}

export default function OrganAgingWorkbench() {
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [failed, setFailed] = useState(false);
  const [tab, setTab] = useState<ViewTab>('single_cell');
  const [scope, setScope] = useState<OrganScope>('pan_organ');
  const [regimeFilter, setRegimeFilter] = useState('');
  const [searchQ, setSearchQ] = useState('');

  // Tab 2 filters
  const [waveFilter, setWaveFilter] = useState<'all' | 'crest_44_only' | 'crest_60_only' | 'both_44_and_60' | 'rapid_rise_60' | 'youth_preserved'>('all');
  const [sexSearch, setSexSearch] = useState('');
  const [sexPqtlOnly, setSexPqtlOnly] = useState(false);

  useEffect(() => {
    let active = true;
    api.crossSource()
      .then((data) => { if (active) setCross(data); })
      .catch(() => { if (active) setFailed(true); });

    const params = new URLSearchParams(location.search);
    const v = params.get('view');
    if (v === 'waves' || v === 'sex') setTab('waves');
    const org = params.get('organ') as OrganScope | null;
    if (org && (org === 'pan_organ' || SC_ORGANS.some((o) => o.key === org))) setScope(org);
    return () => { active = false; };
  }, []);

  const syncUrl = (nextTab: ViewTab, nextScope: OrganScope) => {
    const url = new URL(location.href);
    if (nextTab === 'single_cell') url.searchParams.delete('view');
    else url.searchParams.set('view', nextTab);
    if (nextTab === 'single_cell' && nextScope !== 'pan_organ') url.searchParams.set('organ', nextScope);
    else url.searchParams.delete('organ');
    history.replaceState(null, '', url);
  };

  const targets = useMemo<TargetEntry[]>(() => {
    if (!cross) return [];
    return Object.entries(cross.gene_profiles).map(([entrez, prof]) => ({ entrez, ...prof }));
  }, [cross]);

  const organStats = useMemo(() => {
    return SC_ORGANS.map((meta) => {
      const genes = targets.filter((t) => (t.sc_organs ?? []).includes(meta.key));
      const bulkDetected = genes.filter((t) => inBulkGtexOrgan(t, meta.gtexKey));
      const missedPct = genes.length > 0 ? ((genes.length - bulkDetected.length) / genes.length) * 100 : 0;
      const safeCount = genes.filter((t) => t.genomic_regime?.regime === 'safe_editable').length;
      return {
        ...meta,
        genes,
        bulkCount: bulkDetected.length,
        missedPct,
        safeCount,
      };
    });
  }, [targets]);

  const panOrganGenes = useMemo(
    () => targets.filter((t) => (t.sc_organ_count ?? 0) >= 4),
    [targets],
  );

  const visibleScRows = useMemo(() => {
    const base =
      scope === 'pan_organ'
        ? panOrganGenes
        : (organStats.find((o) => o.key === scope)?.genes ?? []);
    const needle = searchQ.trim().toLowerCase();
    return base
      .filter((g) => {
        if (regimeFilter && (g.genomic_regime?.regime ?? 'peripheral') !== regimeFilter) return false;
        if (needle && !g.symbol.toLowerCase().includes(needle)) return false;
        return true;
      })
      .sort((a, b) => (
        ((b.sc_organ_count ?? 0) - (a.sc_organ_count ?? 0))
        || ((b.epigenetic_guide_count ?? 0) - (a.epigenetic_guide_count ?? 0))
        || ((b.genomic_regime?.ccre_uncapped ?? 0) - (a.genomic_regime?.ccre_uncapped ?? 0))
        || a.symbol.localeCompare(b.symbol)
      ));
  }, [scope, panOrganGenes, organStats, regimeFilter, searchQ]);

  const waveRows = useMemo(() => {
    return targets
      .filter((t) => {
        if (waveFilter === 'youth_preserved') return t.centenarian_proteome?.centenarian_class === 'youth_preserved';
        const aw = t.aging_wave;
        if (!aw) return false;
        if (waveFilter === 'all') return aw.crest_44 || aw.crest_60;
        if (waveFilter === 'rapid_rise_60') return aw.trajectory_pattern === 'rapid_rise_60';
        return aw.wave_class === waveFilter;
      })
      .sort((a, b) => (
        (Number(b.centenarian_proteome?.centenarian_class === 'youth_preserved') - Number(a.centenarian_proteome?.centenarian_class === 'youth_preserved'))
        || ((b.sc_organ_count ?? 0) - (a.sc_organ_count ?? 0))
        || a.symbol.localeCompare(b.symbol)
      ));
  }, [targets, waveFilter]);

  const discordantRows = useMemo(() => {
    return targets
      .filter((t) => t.aging_transcriptomics?.plasma_mrna_concordance === 'discordant')
      .sort((a, b) => ((b.sc_organ_count ?? 0) - (a.sc_organ_count ?? 0)) || a.symbol.localeCompare(b.symbol));
  }, [targets]);

  const sexDimorphicRows = useMemo(() => {
    const needle = sexSearch.trim().toLowerCase();
    return targets
      .filter((t) => {
        const u = t.ukb_pqtl;
        if (!u || !u.sex_dimorphic) return false;
        if (sexPqtlOnly && !u.has_cis_pqtl) return false;
        if (needle && !t.symbol.toLowerCase().includes(needle)) return false;
        return true;
      })
      .sort((a, b) => ((b.ukb_pqtl?.age_sex_log10p ?? 0) - (a.ukb_pqtl?.age_sex_log10p ?? 0)) || a.symbol.localeCompare(b.symbol));
  }, [targets, sexSearch, sexPqtlOnly]);

  const itpSexRows = useMemo(() => {
    return (cross?.nia_itp_outcomes ?? []).filter((r) => r.verdict === 'sex_dimorphic');
  }, [cross]);

  if (failed) return <p role="alert">Could not load human organ genomics data.</p>;
  if (!cross) return <p>Loading human single-cell organ atlases...</p>;

  const activeOrganMeta = scope === 'pan_organ' ? null : (organStats.find((o) => o.key === scope) ?? null);
  const coreFivePlus = panOrganGenes.filter((g) => (g.sc_organ_count ?? 0) >= 5).length;

  return (
    <div>
      <div className="org-tabs" role="tablist" aria-label="Organ genomics views">
        <button
          type="button"
          role="tab"
          aria-selected={tab === 'single_cell'}
          onClick={() => { setTab('single_cell'); syncUrl('single_cell', scope); }}
        >
          6-Organ Single-Cell Atlas
        </button>
        <button
          type="button"
          role="tab"
          aria-selected={tab === 'waves'}
          onClick={() => { setTab('waves'); syncUrl('waves', scope); }}
        >
          Waves, Compartments &amp; Sex
        </button>
      </div>

      {tab === 'single_cell' && (
        <section aria-label="Human 6-organ single-cell aging atlas">
          <div className="sc-blindness-bar" aria-label="Bulk GTEx v8 blindness across six single-cell human aging organs">
            {organStats.map((o) => (
              <button
                key={o.key}
                type="button"
                className={`sc-organ-tile${scope === o.key ? ' is-active' : ''}`}
                onClick={() => { setScope(o.key); syncUrl('single_cell', o.key); }}
              >
                <div className="sc-tile-top">
                  <strong>{o.label}</strong>
                  <span>{o.genes.length} genes</span>
                </div>
                <div className="sc-tile-miss">
                  {o.missedPct.toFixed(1)}% missed by bulk GTEx
                </div>
              </button>
            ))}
          </div>

          <div className="org-filter-bar">
            <div className="balance-mode-row" role="group" aria-label="Organ scope" style={{ marginBottom: 0 }}>
              <button
                type="button"
                aria-pressed={scope === 'pan_organ'}
                onClick={() => { setScope('pan_organ'); syncUrl('single_cell', 'pan_organ'); }}
              >
                Pan-Organ Drivers 4+ ({panOrganGenes.length})
              </button>
              {activeOrganMeta && (
                <button
                  type="button"
                  aria-pressed={true}
                  onClick={() => {}}
                >
                  {activeOrganMeta.label} ({activeOrganMeta.genes.length})
                </button>
              )}
            </div>

            <input
              type="search"
              value={searchQ}
              onChange={(e) => setSearchQ(e.target.value)}
              placeholder="Filter gene symbol..."
              aria-label="Filter organ aging genes"
              style={{ width: 190 }}
            />

            <select
              aria-label="Filter by Constraint-Plasticity regime"
              value={regimeFilter}
              onChange={(e) => setRegimeFilter(e.target.value)}
            >
              <option value="">All genomic regimes</option>
              {(['safe_editable', 'locked_clonal', 'essential_hub', 'peripheral'] as GenomicRegimeKey[]).map((k) => (
                <option key={k} value={k}>{REGIME_META[k].short}</option>
              ))}
            </select>

            <span className="muted" style={{ fontSize: '.83rem', marginLeft: 'auto' }}>
              Showing {Math.min(60, visibleScRows.length)} of {visibleScRows.length}
            </span>
          </div>

          <div className="org-context-strip">
            {activeOrganMeta ? (
              <>
                <h2>{activeOrganMeta.label} single-cell aging ({activeOrganMeta.genes.length} genes)</h2>
                <p>
                  <strong>{activeOrganMeta.study}:</strong> {activeOrganMeta.summary}{' '}
                  Bulk GTEx v8 detects only {activeOrganMeta.bulkCount} of {activeOrganMeta.genes.length} ({activeOrganMeta.missedPct.toFixed(1)}% invisible to bulk homogenates); {activeOrganMeta.safeCount} sit in the Safe Editable Subspace.
                </p>
              </>
            ) : (
              <>
                <h2>Pan-organ single-cell aging drivers ({panOrganGenes.length} genes in 4+ organs)</h2>
                <p>
                  {coreFivePlus} core genes recur across 5 or all 6 human single-cell organ cohorts (Brain, Muscle, Heart, Adipose, Skin, Immune). Click any organ tile above to inspect tissue-specific single-cell compartments and bulk GTEx blindness.
                </p>
              </>
            )}
          </div>

          <div className="table-scroll">
            <table className="data-table organ-table" aria-label="Human single-cell aging genes">
              <thead>
                <tr>
                  <th scope="col">Gene</th>
                  <th scope="col">Genomic regime</th>
                  <th scope="col">Single-cell organs</th>
                  <th scope="col">{activeOrganMeta ? `${activeOrganMeta.label} single-cell signal` : 'Bulk GTEx detection'}</th>
                  <th scope="col">ENCODE cCREs &amp; guides</th>
                  <th scope="col">Genome</th>
                </tr>
              </thead>
              <tbody>
                {visibleScRows.slice(0, 60).map((g) => {
                  const regKey = (g.genomic_regime?.regime && g.genomic_regime.regime in REGIME_META
                    ? g.genomic_regime.regime
                    : 'peripheral') as GenomicRegimeKey;
                  const rm = REGIME_META[regKey];
                  const inBulk = activeOrganMeta
                    ? inBulkGtexOrgan(g, activeOrganMeta.gtexKey)
                    : (g.tissue_aging?.organ_count ?? 0) > 0;
                  return (
                    <tr key={g.id}>
                      <th scope="row">
                        <a href={entityPath(g.id)}>{g.symbol}</a>
                        <small>{g.clinical?.gnomad_loeuf != null ? `LOEUF ${g.clinical.gnomad_loeuf.toFixed(2)}` : 'GRCh38'}</small>
                      </th>
                      <td>
                        <span style={{ color: rm.color, fontWeight: 600 }}>{rm.short}</span>
                        <small>{g.dna_arch?.aav_fit ? (AAV_FIT_LABELS[g.dna_arch.aav_fit] ?? g.dna_arch.aav_fit) : ''}</small>
                      </td>
                      <td>
                        <strong>{g.sc_organ_count ?? 0}/6</strong>
                        <small>{(g.sc_organs ?? []).join(', ')}</small>
                      </td>
                      <td>
                        {activeOrganMeta ? (
                          <>
                            <div>{scDetailForOrgan(g, activeOrganMeta.key)}</div>
                            <small>{inBulk ? 'Also seen in bulk GTEx' : 'Missed by bulk GTEx v8'}</small>
                          </>
                        ) : (
                          <>
                            <div>{inBulk ? `${g.tissue_aging?.organ_count ?? 0} bulk GTEx organ(s)` : 'Missed by bulk GTEx v8'}</div>
                            <small>{g.plasma_biomarker ? `Plasma: ${g.plasma_biomarker.direction}` : 'Not in plasma clock'}</small>
                          </>
                        )}
                      </td>
                      <td>
                        <div>{g.genomic_regime?.ccre_uncapped ?? 0} cCREs</div>
                        <small>{(g.epigenetic_guide_count ?? 0) > 0 ? `${g.epigenetic_guide_count} epi guide(s)` : 'Coding/locus map'}</small>
                      </td>
                      <td>
                        <a href={sitePath(`dna/?gene=${encodeURIComponent(g.symbol)}`)}>Locus map</a>
                      </td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
        </section>
      )}

      {tab === 'waves' && (
        <section className="sex-section" aria-label="Nonlinear aging waves, compartment sign inversions, and sex dimorphism">
          <div className="sex-card">
            <div className="org-filter-bar" style={{ marginTop: 0 }}>
              <div>
                <h2>Nonlinear human aging waves (Age ~44 &amp; ~60) &amp; Centenarian protection</h2>
                <p className="muted" style={{ margin: 0, fontSize: '.86rem' }}>
                  Shen et al. (Nat. Aging 2024) multi-omic inflection crests paired with SWISS100 centenarian youth-preserved proteins (Delhaes 2026).
                </p>
              </div>
              <select
                aria-label="Filter nonlinear aging waves"
                value={waveFilter}
                onChange={(e) => setWaveFilter(e.target.value as typeof waveFilter)}
                style={{ marginLeft: 'auto' }}
              >
                <option value="all">All Age ~44 / ~60 crest genes</option>
                <option value="crest_44_only">Age ~44 crest only</option>
                <option value="crest_60_only">Age ~60 crest only</option>
                <option value="both_44_and_60">Both Age ~44 &amp; ~60 crests</option>
                <option value="rapid_rise_60">Rapid rise after Age 60</option>
                <option value="youth_preserved">SWISS100 centenarian youth-preserved (22)</option>
              </select>
            </div>

            <div className="table-scroll">
              <table className="data-table organ-table" aria-label="Nonlinear aging wave and centenarian genes">
                <thead>
                  <tr>
                    <th scope="col">Gene</th>
                    <th scope="col">Genomic regime</th>
                    <th scope="col">Wave crest (Shen 2024)</th>
                    <th scope="col">Centenarian proteome (SWISS100)</th>
                    <th scope="col">Single-cell organs</th>
                  </tr>
                </thead>
                <tbody>
                  {waveRows.slice(0, 35).map((g) => {
                    const regKey = (g.genomic_regime?.regime && g.genomic_regime.regime in REGIME_META
                      ? g.genomic_regime.regime
                      : 'peripheral') as GenomicRegimeKey;
                    const rm = REGIME_META[regKey];
                    return (
                      <tr key={g.id}>
                        <th scope="row">
                          <a href={entityPath(g.id)}>{g.symbol}</a>
                          <small><a href={sitePath(`dna/?gene=${encodeURIComponent(g.symbol)}`)}>Locus map</a></small>
                        </th>
                        <td><span style={{ color: rm.color, fontWeight: 600 }}>{rm.short}</span></td>
                        <td>
                          {g.aging_wave ? g.aging_wave.wave_class.replaceAll('_', ' ') : '-'}
                          {g.aging_wave?.trajectory_pattern && <small>{g.aging_wave.trajectory_pattern.replaceAll('_', ' ')}</small>}
                        </td>
                        <td>
                          {g.centenarian_proteome ? g.centenarian_proteome.centenarian_class.replaceAll('_', ' ') : '-'}
                        </td>
                        <td>{(g.sc_organ_count ?? 0) > 0 ? `${g.sc_organ_count}/6 (${(g.sc_organs ?? []).join(', ')})` : '-'}</td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          </div>

          <div className="sex-card">
            <h2>Blood-mRNA vs. Plasma-Protein Sign Inversions ({discordantRows.length} genes)</h2>
            <p className="muted" style={{ marginTop: 0, fontSize: '.86rem' }}>
              Genes whose whole-blood mRNA trajectory with age (Peters 2015, N=14,983) moves in the opposite direction to circulating plasma protein concentration (Oh 2023 / UKB ProtAge), highlighting post-transcriptional clearance and secretion divergence.
            </p>
            <div className="table-scroll">
              <table className="data-table organ-table" aria-label="Blood mRNA versus plasma protein sign inversions">
                <thead>
                  <tr>
                    <th scope="col">Gene</th>
                    <th scope="col">Whole-blood mRNA (Peters 2015)</th>
                    <th scope="col">Plasma protein (Oh 2023 / UKB)</th>
                    <th scope="col">Genomic regime</th>
                    <th scope="col">Genome</th>
                  </tr>
                </thead>
                <tbody>
                  {discordantRows.map((g) => {
                    const regKey = (g.genomic_regime?.regime && g.genomic_regime.regime in REGIME_META
                      ? g.genomic_regime.regime
                      : 'peripheral') as GenomicRegimeKey;
                    const rm = REGIME_META[regKey];
                    return (
                      <tr key={g.id}>
                        <th scope="row"><a href={entityPath(g.id)}>{g.symbol}</a></th>
                        <td>
                          {g.aging_transcriptomics?.blood_direction === 'replicated_down' ? 'Decreases with age' : 'Increases with age'}
                          {g.aging_transcriptomics?.blood_meta_z != null && <small>Z = {fmtSigned(g.aging_transcriptomics.blood_meta_z, 1)}</small>}
                        </td>
                        <td>
                          {g.plasma_biomarker?.direction ?? '-'}
                          {g.plasma_biomarker?.organ_clock && <small>{g.plasma_biomarker.organ_clock} organ clock</small>}
                        </td>
                        <td><span style={{ color: rm.color, fontWeight: 600 }}>{rm.short}</span></td>
                        <td><a href={sitePath(`dna/?gene=${encodeURIComponent(g.symbol)}`)}>Locus map</a></td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          </div>

          <div className="sex-card sex-card-mouse">
            <h2>Human plasma Age*Sex dimorphism (Sun 2023 UKB-PPP, N=54,219)</h2>
            <p className="muted" style={{ marginTop: 0, fontSize: '.86rem' }}>
              Human proteins with significant age-by-sex interaction trajectories and cis-pQTL genetic instruments.
            </p>
            <div className="sex-controls">
              <label>
                Search gene
                <input
                  type="search"
                  value={sexSearch}
                  onChange={(e) => setSexSearch(e.target.value)}
                  placeholder="e.g. GDF15, APOE..."
                />
              </label>
              <label className="sex-check">
                <input type="checkbox" checked={sexPqtlOnly} onChange={(e) => setSexPqtlOnly(e.target.checked)} />
                With UKB cis-pQTL instrument only
              </label>
              <span className="muted" style={{ marginLeft: 'auto' }}>{sexDimorphicRows.length} proteins</span>
            </div>

            <div className="table-scroll">
              <table className="data-table organ-table" aria-label="Human plasma Age*Sex dimorphic proteins">
                <thead>
                  <tr>
                    <th scope="col">Gene</th>
                    <th scope="col">Age direction</th>
                    <th scope="col">Age*Sex beta (-log10 p)</th>
                    <th scope="col">UKB cis-pQTL</th>
                    <th scope="col">Genomic regime</th>
                  </tr>
                </thead>
                <tbody>
                  {sexDimorphicRows.slice(0, 35).map((g) => {
                    const u = g.ukb_pqtl!;
                    const regKey = (g.genomic_regime?.regime && g.genomic_regime.regime in REGIME_META
                      ? g.genomic_regime.regime
                      : 'peripheral') as GenomicRegimeKey;
                    const rm = REGIME_META[regKey];
                    return (
                      <tr key={g.id}>
                        <th scope="row"><a href={entityPath(g.id)}>{g.symbol}</a></th>
                        <td>{u.age_direction ?? '-'}</td>
                        <td>{fmtSigned(u.age_sex_beta, 3)} ({u.age_sex_log10p != null ? u.age_sex_log10p.toFixed(1) : '-'})</td>
                        <td>{u.has_cis_pqtl ? (u.cis_pqtl_rsid || 'Yes') : '-'}</td>
                        <td><span style={{ color: rm.color, fontWeight: 600 }}>{rm.short}</span></td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>

            {itpSexRows.length > 0 && (
              <details className="organ-study" style={{ marginTop: 14 }}>
                <summary>
                  <strong>Non-human reference: NIA ITP mouse lifespan sex dimorphism</strong>
                  <span>{itpSexRows.length} interventions (separated from human evidence)</span>
                </summary>
                <div className="organ-study-body">
                  {itpSexRows.map((r) => `${r.compound} (M: ${r.male_best_pct != null ? fmtSigned(r.male_best_pct, 0) + '%' : 'ns'}, F: ${r.female_best_pct != null ? fmtSigned(r.female_best_pct, 0) + '%' : 'ns'})`).join('; ')}
                </div>
              </details>
            )}
          </div>
        </section>
      )}
    </div>
  );
}
