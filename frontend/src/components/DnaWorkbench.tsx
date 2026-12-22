import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type GeneDnaLocus, type PanTissueSomaticEntry } from '../lib/api';
import {
  AAV_FIT_LABELS,
  DNA_CREW_LABELS,
  PROFILE_META,
  SOMATIC_TISSUE_LABELS,
  computeDnaPlan,
  geneDnaBlueprintMarkdown,
  type DnaProfileKey,
  type GeneDnaPlanRow,
} from '../lib/dnaPlanner';
import { sitePath } from '../lib/site';
import DnaLocusTrack from './DnaLocusTrack';

type MainTab = 'planner' | 'damage' | 'reset' | 'nature';
type DamageView = 'repair' | 'progeria' | 'somatic' | 'mtdna';
type ResetView = 'consensus' | 'sarkar' | 'bookmarks';
type NatureFilter = 'all' | 'constrained_long_lived' | 'accelerated_long_lived' | 'dual_longevity_signal' | 'human_overlap';
type SomaticFilter = 'all' | 'multi' | 'repair' | 'reset';

const SOMATIC_TISSUES: { key: string; short: string; label: string }[] = [
  { key: 'blood', short: 'Blood', label: 'Blood (CHIP / HSCs)' },
  { key: 'oral_epithelium', short: 'Oral', label: 'Oral epithelium' },
  { key: 'esophagus', short: 'Esoph.', label: 'Esophagus' },
  { key: 'stomach', short: 'Stomach', label: 'Stomach lining' },
  { key: 'bladder', short: 'Bladder', label: 'Bladder urothelium' },
  { key: 'male_germline', short: 'Sperm', label: 'Male germline (sperm)' },
];

const MAIN_TABS: { id: MainTab; label: string }[] = [
  { id: 'planner', label: 'Genes & AAV size' },
  { id: 'damage', label: 'Damage, repair & mtDNA' },
  { id: 'reset', label: 'Cell reset & clocks' },
  { id: 'nature', label: 'Mammals & evolution' },
];

const PAGE_SIZE = 25;

function readInitialTab(): MainTab {
  if (typeof window === 'undefined') return 'planner';
  const raw = new URLSearchParams(window.location.search).get('tab');
  if (raw === 'planner' || raw === 'damage' || raw === 'reset' || raw === 'nature') return raw;
  return 'planner';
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
  const [cross, setCross] = useState<CrossSourceIndex | null>(null);
  const [dnaLoci, setDnaLoci] = useState<Record<string, GeneDnaLocus> | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [tab, setTab] = useState<MainTab>(readInitialTab);

  // Tab 1 filters
  const [q, setQ] = useState('');
  const [profileFilter, setProfileFilter] = useState('');
  const [aavFilter, setAavFilter] = useState('');
  const [crewFilter, setCrewFilter] = useState('');
  const [locusFeatureFilter, setLocusFeatureFilter] = useState('');
  const [page, setPage] = useState(0);
  const [selectedSymbol, setSelectedSymbol] = useState<string>('LMNA');

  // Sub-views
  const [damageView, setDamageView] = useState<DamageView>('repair');
  const [somaticFilter, setSomaticFilter] = useState<SomaticFilter>('all');
  const [somaticTissueFilter, setSomaticTissueFilter] = useState<string>('');
  const [resetView, setResetView] = useState<ResetView>('consensus');
  const [sarkarFilter, setSarkarFilter] = useState<'all' | 'both' | 'fibroblast' | 'endothelial' | 'rejuv'>('all');
  const [natureFilter, setNatureFilter] = useState<NatureFilter>('all');

  useEffect(() => {
    Promise.all([api.crossSource(), api.dnaLoci().catch(() => null)])
      .then(([cs, loci]) => {
        setCross(cs);
        setDnaLoci(loci);
      })
      .catch((e) => setError(String(e)));
  }, []);

  const switchTab = (next: MainTab) => {
    setTab(next);
    if (typeof window !== 'undefined') {
      const url = new URL(window.location.href);
      url.searchParams.set('tab', next);
      window.history.replaceState({}, '', url.toString());
    }
  };

  const fullPlan = useMemo(() => (cross ? computeDnaPlan(cross, { limit: 1060 }) : null), [cross]);

  const filteredPlan = useMemo(() => {
    if (!cross) return null;
    return computeDnaPlan(cross, {
      profile: profileFilter,
      aav_fit: aavFilter,
      dna_crew: crewFilter,
      base_editable_only: locusFeatureFilter === 'base_editable',
      promoter_cpg_only: locusFeatureFilter === 'promoter_cpg',
      somatic_tissue: locusFeatureFilter === 'somatic_multi'
        ? 'multi_tissue'
        : locusFeatureFilter === 'somatic_any'
          ? 'any'
          : '',
      q,
      limit: 1060,
    });
  }, [cross, profileFilter, aavFilter, crewFilter, locusFeatureFilter, q]);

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

  const damageTables = useMemo(() => {
    if (!cross || !fullPlan) return null;
    const bySym = new Map(fullPlan.rows.map((r) => [r.symbol, r]));
    const profiles = Object.values(cross.gene_profiles);

    const repair = fullPlan.rows
      .filter((r) => r.is_dna_repair)
      .sort((a, b) => (b.sc_organ_count - a.sc_organ_count) || (b.dna_crews.length - a.dna_crews.length) || a.symbol.localeCompare(b.symbol));

    const progeria = fullPlan.rows
      .filter((r) => r.progeroid_syndromes.length > 0)
      .sort((a, b) => (b.dna_signal_count - a.dna_signal_count) || a.symbol.localeCompare(b.symbol));

    const somatic = profiles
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
        || ((b.entries.reduce((s, x) => s + x.mut_count, 0)) - (a.entries.reduce((s, x) => s + x.mut_count, 0)))
        || a.profile.symbol.localeCompare(b.profile.symbol)
      ));

    const mtdna = profiles
      .filter((p) => Boolean(p.mtdna_genetics))
      .map((p) => ({
        profile: p,
        plan: bySym.get(p.symbol)!,
        mt: p.mtdna_genetics!,
      }))
      .sort((a, b) => {
        const pa = Math.min(a.mt.exwas_p ?? 1, a.mt.gwas_p ?? 1);
        const pb = Math.min(b.mt.exwas_p ?? 1, b.mt.gwas_p ?? 1);
        return (pa - pb) || a.profile.symbol.localeCompare(b.profile.symbol);
      });

    return { repair, progeria, somatic, mtdna };
  }, [cross, fullPlan]);

  const resetTables = useMemo(() => {
    if (!cross || !fullPlan) return null;
    const bySym = new Map(fullPlan.rows.map((r) => [r.symbol, r]));
    const profiles = Object.values(cross.gene_profiles);

    const consensus = profiles
      .filter((p) => Boolean(p.transient_reprogramming) && Boolean(p.human_interventions?.mptr_state))
      .map((p) => ({ profile: p, plan: bySym.get(p.symbol)!, tr: p.transient_reprogramming!, mptr: p.human_interventions!.mptr_state! }))
      .sort((a, b) => (a.plan.safety_flag_count - b.plan.safety_flag_count) || (b.plan.sc_organ_count - a.plan.sc_organ_count) || a.profile.symbol.localeCompare(b.profile.symbol));

    const sarkar = profiles
      .filter((p) => Boolean(p.transient_reprogramming))
      .map((p) => ({ profile: p, plan: bySym.get(p.symbol)!, tr: p.transient_reprogramming!, mptr: p.human_interventions?.mptr_state ?? null }))
      .sort((a, b) => (b.tr.cell_types.length - a.tr.cell_types.length) || (Number(Boolean(b.mptr)) - Number(Boolean(a.mptr))) || a.profile.symbol.localeCompare(b.profile.symbol));

    const bookmarks = profiles
      .filter((p) => Boolean(p.dna_arch?.is_chromatin) || (p.epigenetic_methylation?.mortality_cpgs ?? 0) > 0 || (p.epigenetic_methylation?.horvath_cpgs.length ?? 0) > 0)
      .map((p) => ({ profile: p, plan: bySym.get(p.symbol)!, ep: p.epigenetic_methylation ?? null }))
      .sort((a, b) => (
        ((b.ep?.mortality_cpgs ?? 0) - (a.ep?.mortality_cpgs ?? 0))
        || ((b.ep?.horvath_cpgs.length ?? 0) - (a.ep?.horvath_cpgs.length ?? 0))
        || (Number(b.plan.is_chromatin) - Number(a.plan.is_chromatin))
        || a.profile.symbol.localeCompare(b.profile.symbol)
      ));

    return { consensus, sarkar, bookmarks };
  }, [cross, fullPlan]);

  const natureData = useMemo(() => {
    if (!cross || !fullPlan) return null;
    const bySym = new Map(fullPlan.rows.map((r) => [r.symbol, r]));
    const species = [...(cross.mammal_somatic_rates ?? [])].sort((a, b) => a.sbs_per_genome_per_year - b.sbs_per_genome_per_year);
    const maxRate = Math.max(...species.map((s) => s.sbs_per_genome_per_year), 1);
    const evoRows = Object.values(cross.gene_profiles)
      .filter((p) => Boolean(p.mammal_evolution))
      .map((p) => ({
        profile: p,
        plan: bySym.get(p.symbol)!,
        evo: p.mammal_evolution!,
        hasHumanAnchor: Boolean((p.longevitymap?.significant ?? 0) > 0 || p.centenarian_proteome?.centenarian_class === 'youth_preserved' || p.dna_arch?.is_dna_repair),
      }))
      .sort((a, b) => ((a.evo.min_p ?? 1) - (b.evo.min_p ?? 1)) || a.profile.symbol.localeCompare(b.profile.symbol));
    return { species, maxRate, evoRows };
  }, [cross, fullPlan]);

  if (error) return <p role="alert">Could not load DNA data: {error}</p>;
  if (!cross || !fullPlan || !filteredPlan || !damageTables || !resetTables || !natureData) {
    return <p>Loading DNA &amp; genome data...</p>;
  }

  const s = fullPlan.summary;
  const pc = s.profile_counts;
  const hasActiveFilters = Boolean(q.trim() || profileFilter || aavFilter || crewFilter || locusFeatureFilter);

  const visibleSomatic = damageTables.somatic.filter((item) => {
    if (somaticFilter === 'multi' && item.tissueCount < 2) return false;
    if (somaticFilter === 'repair' && !item.isRepairOrChromatin) return false;
    if (somaticFilter === 'reset' && !item.hasReset) return false;
    if (somaticTissueFilter && !item.byTissue[somaticTissueFilter]) return false;
    return true;
  });

  const visibleSarkar = resetTables.sarkar.filter((item) => {
    if (sarkarFilter === 'both') return item.tr.cell_types.length >= 2;
    if (sarkarFilter === 'fibroblast') return item.tr.cell_types.includes('fibroblast');
    if (sarkarFilter === 'endothelial') return item.tr.cell_types.includes('endothelial');
    if (sarkarFilter === 'rejuv') return item.tr.fibroblast_rejuv_overlap || item.tr.endothelial_rejuv_overlap;
    return true;
  });

  const visibleNature = natureData.evoRows.filter((item) => {
    if (natureFilter === 'all') return true;
    if (natureFilter === 'human_overlap') return item.hasHumanAnchor;
    return item.evo.evolution_class === natureFilter;
  });

  const exportVisible = () => {
    const lines = [
      '# HALO DNA & Genome Report',
      '',
      `Matched **${filteredPlan.total}** of **${s.total_genes}** HALO genes.`,
      '',
      '| Gene | GRCh38 Locus | Coding DNA | AAV Capacity | Evidence Profile | Key Evidence | Safety Context |',
      '| --- | --- | --- | --- | --- | --- | --- |',
      ...filteredPlan.rows.slice(0, 100).map((r) => (
        `| **${r.symbol}** | ${r.locus || '-'} | ${r.cds_bp != null ? `${r.cds_bp.toLocaleString('en-US')} bp` : 'ncRNA'} | ${r.aav_fit_label} | ${r.profile_label} | ${r.evidence_summary} | ${r.safety_context.slice(0, 2).join('; ') || '-'} |`
      )),
      '',
      '> Research use only. Compiled directly from HALO pinned open-license datasets.',
    ];
    downloadMarkdown('halo-dna-report.md', lines.join('\n') + '\n');
  };

  return (
    <div>
      <div className="dna-tabs" role="tablist" aria-label="DNA workbench sections">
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

      {tab === 'planner' && (
        <section aria-label="Genes and AAV size">
          <p className="dna-note">
            {s.aav_counts.single_aav ?? 0} of {s.total_genes.toLocaleString('en-US')} genes fit in a single AAV (&lt;=3.3 kb coding DNA). Click any row to inspect coordinates, evidence, and safety context.
          </p>

          <div className="dna-filters">
            <input
              type="search"
              value={q}
              onChange={(e) => { setQ(e.target.value); setPage(0); }}
              placeholder="Search gene, chromosome, or syndrome (e.g. LMNA, APOE, OGG1)..."
              aria-label="Search DNA genes"
            />
            <select
              aria-label="Filter by evidence profile"
              value={profileFilter}
              onChange={(e) => { setProfileFilter(e.target.value); setPage(0); }}
            >
              <option value="">All profiles ({s.total_genes})</option>
              {(Object.keys(PROFILE_META) as DnaProfileKey[]).map((key) => (
                <option key={key} value={key}>
                  {PROFILE_META[key].label} ({pc[key] ?? 0})
                </option>
              ))}
            </select>
            <select
              aria-label="Filter by AAV coding-size fit"
              value={aavFilter}
              onChange={(e) => { setAavFilter(e.target.value); setPage(0); }}
            >
              <option value="">All coding sizes</option>
              {(['single_aav', 'tight_single_aav', 'dual_aav_or_mrna', 'crispr_only', 'ncrna_compact'] as const).map((k) => (
                <option key={k} value={k}>
                  {AAV_FIT_LABELS[k]} ({s.aav_counts[k] ?? 0})
                </option>
              ))}
            </select>
            <select
              aria-label="Filter by DNA maintenance crew"
              value={crewFilter}
              onChange={(e) => { setCrewFilter(e.target.value); setPage(0); }}
            >
              <option value="">All DNA roles</option>
              <option value="any_repair">Any DNA repair crew ({s.dna_repair_genes})</option>
              {Object.entries(DNA_CREW_LABELS).map(([k, lbl]) => (
                <option key={k} value={k}>{lbl}</option>
              ))}
            </select>
            <select
              aria-label="Filter by DNA locus feature"
              value={locusFeatureFilter}
              onChange={(e) => { setLocusFeatureFilter(e.target.value); setPage(0); }}
            >
              <option value="">All locus features</option>
              <option value="base_editable">Base-editable ClinVar variants ({s.base_editable_clinvar_genes})</option>
              <option value="promoter_cpg">Promoter aging CpGs ({s.promoter_cpg_genes})</option>
              <option value="somatic_any">Pan-tissue somatic clones ({s.pan_tissue_somatic_genes})</option>
              <option value="somatic_multi">Multi-tissue somatic 2+ ({s.multi_tissue_somatic_genes})</option>
            </select>
            {hasActiveFilters && (
              <button
                type="button"
                className="dna-btn"
                onClick={() => { setQ(''); setProfileFilter(''); setAavFilter(''); setCrewFilter(''); setLocusFeatureFilter(''); setPage(0); }}
              >
                Reset
              </button>
            )}
            <button type="button" className="dna-btn" onClick={exportVisible}>
              Export (.md)
            </button>
          </div>

          <div className="dna-split">
            <div>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Coding size</th>
                      <th>Evidence profile</th>
                      <th>Key evidence</th>
                      <th>Safety context</th>
                    </tr>
                  </thead>
                  <tbody>
                    {pageRows.length === 0 ? (
                      <tr>
                        <td colSpan={5}>No genes match these filters.</td>
                      </tr>
                    ) : pageRows.map((row) => (
                      <tr
                        key={row.entrez}
                        className={`is-row-clickable${selectedRow?.symbol === row.symbol ? ' is-selected' : ''}`}
                        onClick={() => setSelectedSymbol(row.symbol)}
                      >
                        <td>
                          <strong>{row.symbol}</strong>
                          <span className="dna-sub-meta">{row.chromosome ? `chr${row.chromosome}` : 'GRCh38'}</span>
                        </td>
                        <td>
                          <div>{row.cds_bp != null ? `${row.cds_bp.toLocaleString('en-US')} bp` : 'ncRNA'}</div>
                          <span className="dna-sub-meta">{row.aav_fit_label}</span>
                        </td>
                        <td>
                          <span className={`dna-tone dna-tone-${row.profile_tone}`}>{row.profile_label}</span>
                        </td>
                        <td>{row.evidence_summary}</td>
                        <td>
                          {row.safety_context.length > 0 ? (
                            <span>
                              {row.safety_context[0]}
                              {row.safety_flag_count > 1 && <span className="dna-sub-meta">+{row.safety_flag_count - 1} more</span>}
                            </span>
                          ) : (
                            <span className="dna-sub-meta">None flagged</span>
                          )}
                        </td>
                      </tr>
                    ))}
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
              return (
              <aside className="dna-detail" aria-label="Selected gene DNA profile">
                <h2>{selectedRow.symbol}</h2>
                <p className="dna-locus">
                  {canonicalLocusText} | {selLocus?.transcript_id || selectedRow.canonical_transcript || selectedRow.biotype}
                </p>

                <DnaLocusTrack
                  symbol={selectedRow.symbol}
                  ensemblTranscript={selectedRow.canonical_transcript}
                  locus={selLocus}
                  cdsBp={selectedRow.cds_bp}
                  aavFitLabel={selectedRow.aav_fit_label}
                />

                <dl className="dna-kv">
                  <div>
                    <dt>Evidence profile</dt>
                    <dd className={`dna-tone dna-tone-${selectedRow.profile_tone}`}>{selectedRow.profile_label}</dd>
                  </div>
                  <div>
                    <dt>Coding DNA &amp; vector capacity</dt>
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
                </dl>

                <strong style={{ fontSize: '.82rem', color: 'var(--subtle)' }}>Evidence signals</strong>
                <ul className="dna-list">
                  {selectedRow.dna_evidence_tags.length > 0 ? (
                    selectedRow.dna_evidence_tags.map((t) => <li key={t}>{t}</li>)
                  ) : (
                    <li>GRCh38 coordinates and coding size mapped.</li>
                  )}
                </ul>

                <strong style={{ fontSize: '.82rem', color: 'var(--subtle)' }}>Safety context</strong>
                <ul className="dna-list">
                  {selectedRow.safety_context.length > 0 ? (
                    selectedRow.safety_context.map((g) => <li key={g}>{g}</li>)
                  ) : (
                    <li>No essential-gene, cancer-driver, CHIP, or progeroid flags recorded.</li>
                  )}
                </ul>

                <div className="dna-actions-row">
                  <a className="dna-btn dna-btn-primary" href={entityHref(selectedRow.id, '#risk-check')}>
                    Open risk check
                  </a>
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

      {tab === 'damage' && (
        <section aria-label="DNA damage, repair crews, and mtDNA">
          <div className="dna-subtabs" role="group" aria-label="DNA damage sub-views">
            <button type="button" aria-pressed={damageView === 'repair'} onClick={() => setDamageView('repair')}>
              DNA repair crews ({damageTables.repair.length})
            </button>
            <button type="button" aria-pressed={damageView === 'progeria'} onClick={() => setDamageView('progeria')}>
              Premature-aging syndromes ({damageTables.progeria.length})
            </button>
            <button type="button" aria-pressed={damageView === 'somatic'} onClick={() => setDamageView('somatic')}>
              Normal-tissue mutations ({damageTables.somatic.length})
            </button>
            <button type="button" aria-pressed={damageView === 'mtdna'} onClick={() => setDamageView('mtdna')}>
              Mitochondrial DNA / mtDNA ({damageTables.mtdna.length})
            </button>
          </div>

          {damageView === 'repair' && (
            <div className="dna-table-wrap">
              <table className="dna-table">
                <thead>
                  <tr>
                    <th>Gene</th>
                    <th>Repair pathway (Reactome 98)</th>
                    <th>Aging organs (6 single-cell)</th>
                    <th>Coding size</th>
                  </tr>
                </thead>
                <tbody>
                  {damageTables.repair.map((r) => (
                    <tr key={r.entrez}>
                      <td><a href={entityHref(r.id)}><strong>{r.symbol}</strong></a></td>
                      <td>{r.dna_crews.map((c) => DNA_CREW_LABELS[c] ?? c).join(', ')}</td>
                      <td>{r.sc_organ_count > 0 ? `${r.sc_organ_count}/6: ${r.sc_organs.join(', ')}` : '-'}</td>
                      <td>{r.aav_fit_label}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}

          {damageView === 'progeria' && (
            <div className="dna-table-wrap">
              <table className="dna-table">
                <thead>
                  <tr>
                    <th>Gene</th>
                    <th>Premature-aging / DNA-instability syndrome (ClinVar)</th>
                    <th>Coding size</th>
                    <th>Evidence profile</th>
                  </tr>
                </thead>
                <tbody>
                  {damageTables.progeria.map((r) => (
                    <tr key={r.entrez}>
                      <td><a href={entityHref(r.id)}><strong>{r.symbol}</strong></a></td>
                      <td>{r.progeroid_syndromes.join('; ')}</td>
                      <td>{r.cds_bp != null ? `${r.cds_bp.toLocaleString('en-US')} bp (${r.aav_fit_label})` : r.aav_fit_label}</td>
                      <td><span className={`dna-tone dna-tone-${r.profile_tone}`}>{r.profile_label}</span></td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}

          {damageView === 'somatic' && (
            <>
              <p className="dna-note">
                Pan-tissue normal aging human somatic clonal expansion across 6 CC BY 4.0 cohorts: Blood CHIP/HSCs (Kar 2022 + Lawson 2025), Oral epithelium (Lawson 2025), Esophagus (Abby 2023), Stomach lining (Coorens 2025), Bladder urothelium (Calvet 2025), and Male germline/sperm (Neville 2025). Solid dot = positive selection (dN/dS q &lt; 0.05) or recurrent clonal driver; hollow dot = observed somatic mutations.
              </p>

              <div className="dna-filters">
                <div className="dna-subtabs" style={{ margin: 0 }} role="group" aria-label="Filter pan-tissue somatic clone genes">
                  <button type="button" aria-pressed={somaticFilter === 'all'} onClick={() => setSomaticFilter('all')}>
                    All ({damageTables.somatic.length})
                  </button>
                  <button type="button" aria-pressed={somaticFilter === 'multi'} onClick={() => setSomaticFilter('multi')}>
                    Multi-tissue 2+ ({damageTables.somatic.filter((x) => x.tissueCount >= 2).length})
                  </button>
                  <button type="button" aria-pressed={somaticFilter === 'repair'} onClick={() => setSomaticFilter('repair')}>
                    DNA repair / chromatin ({damageTables.somatic.filter((x) => x.isRepairOrChromatin).length})
                  </button>
                  <button type="button" aria-pressed={somaticFilter === 'reset'} onClick={() => setSomaticFilter('reset')}>
                    Cell reset overlap ({damageTables.somatic.filter((x) => x.hasReset).length})
                  </button>
                </div>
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
                              onClick={() => { setSelectedSymbol(item.profile.symbol); switchTab('planner'); }}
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
                            if (!hit) {
                              return <td key={t.key} className="dna-som-empty">-</td>;
                            }
                            const val = hit.donor_or_carrier_count && t.key === 'blood'
                              ? hit.donor_or_carrier_count.toLocaleString('en-US')
                              : hit.mut_count.toLocaleString('en-US');
                            const tip = `${hit.tissue_label} (${hit.study}): ${hit.notes}`
                              + (hit.dnds_omega != null ? ` | max dN/dS ${hit.dnds_omega}` : '')
                              + (hit.q_value != null ? ` | q=${fmtP(hit.q_value)}` : '');
                            return (
                              <td key={t.key}>
                                <span
                                  className={`dna-som-cell ${hit.positively_selected ? 'is-pos' : 'is-obs'}`}
                                  title={tip}
                                >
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

          {damageView === 'mtdna' && (
            <>
              <p className="dna-note">
                UK Biobank nuclear genes linked to human mitochondrial DNA copy number and heteroplasmy (Chong 2022 eLife N=395k; Gupta 2023 Nature N=295k).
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
                    {damageTables.mtdna.map((item) => (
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
        </section>
      )}

      {tab === 'reset' && (
        <section aria-label="Cell reset and epigenetic clocks">
          <div className="dna-subtabs" role="group" aria-label="Cell reset sub-views">
            <button type="button" aria-pressed={resetView === 'consensus'} onClick={() => setResetView('consensus')}>
              Two-study consensus ({resetTables.consensus.length})
            </button>
            <button type="button" aria-pressed={resetView === 'sarkar'} onClick={() => setResetView('sarkar')}>
              Sarkar 2020 mRNA reset ({resetTables.sarkar.length})
            </button>
            <button type="button" aria-pressed={resetView === 'bookmarks'} onClick={() => setResetView('bookmarks')}>
              DNA methylation &amp; chromatin ({resetTables.bookmarks.length})
            </button>
          </div>

          {resetView === 'consensus' && (
            <>
              <p className="dna-note">
                {resetTables.consensus.length} genes reproduced in both Sarkar 2020 (non-integrative OSKMLN mRNA in aged human fibroblasts/endothelial cells) and Gill 2022 (OSKM transient reprogramming).
              </p>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Sarkar 2020 (aged cells)</th>
                      <th>Gill 2022 (MPTR)</th>
                      <th>Coding size</th>
                      <th>Safety context</th>
                    </tr>
                  </thead>
                  <tbody>
                    {resetTables.consensus.map((item) => (
                      <tr key={item.profile.id}>
                        <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                        <td>{item.tr.cell_types.join(', ')} ({item.tr.reprog_direction})</td>
                        <td>{item.mptr === 'temp_down' ? 'Transient down' : item.mptr === 'temp_up' ? 'Transient up' : 'Persistent'}</td>
                        <td>{item.plan.aav_fit_label}</td>
                        <td>{item.plan.safety_context.slice(0, 2).join('; ') || 'None'}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </>
          )}

          {resetView === 'sarkar' && (
            <>
              <div className="dna-filters">
                <select
                  aria-label="Filter Sarkar 2020 human cell types"
                  value={sarkarFilter}
                  onChange={(e) => setSarkarFilter(e.target.value as typeof sarkarFilter)}
                >
                  <option value="all">All Sarkar 2020 genes ({resetTables.sarkar.length})</option>
                  <option value="both">Both fibroblasts &amp; endothelial cells (3)</option>
                  <option value="fibroblast">Aged fibroblasts (59)</option>
                  <option value="endothelial">Aged endothelial cells (72)</option>
                  <option value="rejuv">Rejuvenation overlap (19)</option>
                </select>
                <span className="dna-sub-meta">{visibleSarkar.length} genes</span>
              </div>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Cell type(s)</th>
                      <th>Direction</th>
                      <th>Fibroblast ratio (p)</th>
                      <th>Endothelial ratio (p)</th>
                      <th>Gill 2022</th>
                    </tr>
                  </thead>
                  <tbody>
                    {visibleSarkar.map((item) => (
                      <tr key={item.profile.id}>
                        <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                        <td>{item.tr.cell_types.join(', ')}</td>
                        <td>{item.tr.reprog_direction}</td>
                        <td>{item.tr.fibroblast_ratio != null ? `${fmtSigned(item.tr.fibroblast_ratio, 2)} (p=${fmtP(item.tr.fibroblast_p)})` : '-'}</td>
                        <td>{item.tr.endothelial_ratio != null ? `${fmtSigned(item.tr.endothelial_ratio, 2)} (p=${fmtP(item.tr.endothelial_p)})` : '-'}</td>
                        <td>{item.mptr ? item.mptr.replaceAll('_', ' ') : '-'}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </>
          )}

          {resetView === 'bookmarks' && (
            <div className="dna-table-wrap">
              <table className="dna-table">
                <thead>
                  <tr>
                    <th>Gene</th>
                    <th>Chromatin (Reactome 98)</th>
                    <th>Mortality CpGs (Bernabeu 2023)</th>
                    <th>Clocks (Horvath / CAGE)</th>
                  </tr>
                </thead>
                <tbody>
                  {resetTables.bookmarks.slice(0, 120).map((item) => (
                    <tr key={item.profile.id}>
                      <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                      <td>{item.plan.is_chromatin ? 'Yes' : '-'}</td>
                      <td>{item.ep?.mortality_cpgs ? `${item.ep.mortality_cpgs} CpG(s)` : '-'}</td>
                      <td>
                        {[
                          item.ep?.horvath_cpgs.length ? `Horvath (${item.ep.horvath_cpgs.length})` : '',
                          item.ep?.cage_clock_count ? `CAGE (${item.ep.cage_clock_count})` : '',
                        ].filter(Boolean).join(', ') || '-'}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
        </section>
      )}

      {tab === 'nature' && (
        <section aria-label="Comparative mammal longevity">
          <p className="dna-note">
            <strong>Non-human comparative genomics</strong> (separated from human clinical evidence): somatic DNA mutation rates across 15 mammals (Cagan 2022 Nature) and evolutionary rates across 61 mammals (Kowalczyk 2020 eLife).
          </p>

          <h2 className="dna-section-head">Annual somatic DNA mutation rate across 15 mammals (Cagan 2022)</h2>
          <div className="dna-bars" role="list" aria-label="Mammal somatic DNA mutation rates per year">
            {natureData.species.map((row) => {
              const pct = Math.max(4, Math.round((row.sbs_per_genome_per_year / natureData.maxRate) * 100));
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

          <h2 className="dna-section-head">61-mammal longevity DNA evolution (Kowalczyk 2020)</h2>
          <div className="dna-subtabs" role="group" aria-label="Filter mammal longevity evolution genes">
            <button type="button" aria-pressed={natureFilter === 'all'} onClick={() => setNatureFilter('all')}>
              All ({natureData.evoRows.length})
            </button>
            <button type="button" aria-pressed={natureFilter === 'constrained_long_lived'} onClick={() => setNatureFilter('constrained_long_lived')}>
              Constrained ({natureData.evoRows.filter((r) => r.evo.evolution_class === 'constrained_long_lived').length})
            </button>
            <button type="button" aria-pressed={natureFilter === 'accelerated_long_lived'} onClick={() => setNatureFilter('accelerated_long_lived')}>
              Accelerated ({natureData.evoRows.filter((r) => r.evo.evolution_class === 'accelerated_long_lived').length})
            </button>
            <button type="button" aria-pressed={natureFilter === 'dual_longevity_signal'} onClick={() => setNatureFilter('dual_longevity_signal')}>
              Both 3L &amp; ELL ({natureData.evoRows.filter((r) => r.evo.evolution_class === 'dual_longevity_signal').length})
            </button>
            <button type="button" aria-pressed={natureFilter === 'human_overlap'} onClick={() => setNatureFilter('human_overlap')}>
              With human anchor ({natureData.evoRows.filter((r) => r.hasHumanAnchor).length})
            </button>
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
        </section>
      )}
    </div>
  );
}
