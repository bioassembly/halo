import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex } from '../lib/api';
import {
  AAV_FIT_LABELS,
  ACTION_META,
  DNA_CREW_LABELS,
  computeDnaPlan,
  geneDnaBlueprintMarkdown,
  type DnaActionKey,
  type GeneDnaPlanRow,
} from '../lib/dnaPlanner';
import { sitePath } from '../lib/site';

type MainTab = 'planner' | 'damage' | 'reset' | 'nature';
type DamageView = 'repair' | 'progeria' | 'somatic' | 'mtdna';
type ResetView = 'consensus' | 'sarkar' | 'bookmarks';
type NatureFilter = 'all' | 'constrained_long_lived' | 'accelerated_long_lived' | 'dual_longevity_signal' | 'human_overlap';

const MAIN_TABS: { id: MainTab; label: string }[] = [
  { id: 'planner', label: 'Gene Editing & Delivery' },
  { id: 'damage', label: 'DNA Damage, Repair & Battery DNA' },
  { id: 'reset', label: 'Cell Reset & DNA Bookmarks' },
  { id: 'nature', label: "Nature's Longevity Code" },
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
  const [error, setError] = useState<string | null>(null);
  const [tab, setTab] = useState<MainTab>(readInitialTab);

  // Tab 1: Planner filters
  const [q, setQ] = useState('');
  const [actionFilter, setActionFilter] = useState('');
  const [aavFilter, setAavFilter] = useState('');
  const [crewFilter, setCrewFilter] = useState('');
  const [page, setPage] = useState(0);
  const [selectedSymbol, setSelectedSymbol] = useState<string>('LMNA');

  // Tab 2: Damage sub-view
  const [damageView, setDamageView] = useState<DamageView>('repair');

  // Tab 3: Reset sub-view
  const [resetView, setResetView] = useState<ResetView>('consensus');
  const [sarkarFilter, setSarkarFilter] = useState<'all' | 'both' | 'fibroblast' | 'endothelial' | 'rejuv'>('all');

  // Tab 4: Nature comparative filter
  const [natureFilter, setNatureFilter] = useState<NatureFilter>('all');

  useEffect(() => {
    api.crossSource().then(setCross).catch((e) => setError(String(e)));
  }, []);

  const switchTab = (next: MainTab) => {
    setTab(next);
    if (typeof window !== 'undefined') {
      const url = new URL(window.location.href);
      url.searchParams.set('tab', next);
      window.history.replaceState({}, '', url.toString());
    }
  };

  const fullPlan = useMemo(() => {
    if (!cross) return null;
    return computeDnaPlan(cross, { limit: 1060 });
  }, [cross]);

  const filteredPlan = useMemo(() => {
    if (!cross) return null;
    return computeDnaPlan(cross, {
      action: actionFilter,
      aav_fit: aavFilter,
      dna_crew: crewFilter,
      q,
      limit: 1060,
    });
  }, [cross, actionFilter, aavFilter, crewFilter, q]);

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
      .filter((p) => Boolean(p.somatic_tissue) || (p.chip?.somatic_carriers ?? 0) > 0)
      .map((p) => ({
        profile: p,
        plan: bySym.get(p.symbol)!,
        stomachMuts: p.somatic_tissue?.somatic_mut_count ?? 0,
        stomachDonors: p.somatic_tissue?.donor_count ?? 0,
        chipCarriers: p.chip?.somatic_carriers ?? 0,
        chipVaf: p.chip?.median_vaf ?? null,
      }))
      .sort((a, b) => (
        (Number(b.stomachMuts > 0 && b.chipCarriers > 0) - Number(a.stomachMuts > 0 && a.chipCarriers > 0))
        || (b.stomachDonors - a.stomachDonors)
        || (b.chipCarriers - a.chipCarriers)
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
      .sort((a, b) => (a.plan.safety_guard_count - b.plan.safety_guard_count) || (b.plan.sc_organ_count - a.plan.sc_organ_count) || a.profile.symbol.localeCompare(b.profile.symbol));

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

  if (error) return <p role="alert">Could not load HALO DNA data: {error}</p>;
  if (!cross || !fullPlan || !filteredPlan || !damageTables || !resetTables || !natureData) {
    return <p>Loading HALO DNA &amp; Genome Workbench...</p>;
  }

  const s = fullPlan.summary;
  const ac = s.action_counts;
  const hasActiveFilters = Boolean(q.trim() || actionFilter || aavFilter || crewFilter);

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

  const exportVisiblePlan = () => {
    const lines = [
      '# HALO Plain-English DNA Editing & Delivery Plan',
      '',
      `Matched **${filteredPlan.total}** of **${s.total_genes}** HALO human aging genes.`,
      '',
      '| Gene | GRCh38 Locus | Coding DNA | Recommended Approach | Suggested Genetic Tool | Safety Guards |',
      '| --- | --- | --- | --- | --- | --- |',
      ...filteredPlan.rows.slice(0, 100).map((r) => (
        `| **${r.symbol}** | ${r.locus || '-'} | ${r.cds_bp != null ? `${r.cds_bp.toLocaleString('en-US')} bp` : 'ncRNA'} | ${r.action_label} | ${r.delivery_tool} | ${r.safety_guards.slice(0, 2).join('; ') || 'None flagged'} |`
      )),
      '',
      '> Research use only. Computed deterministically from HALO pinned open-license DNA datasets.',
    ];
    downloadMarkdown('halo-dna-plan.md', lines.join('\n') + '\n');
  };

  return (
    <div>
      <div className="dna-kpi-grid" aria-label="HALO DNA atlas highlights">
        <div className="dna-kpi">
          <strong>{(s.aav_counts.single_aav ?? 0).toLocaleString('en-US')} / {s.total_genes.toLocaleString('en-US')}</strong>
          <span>Fit in one AAV delivery vector</span>
          <small>Coding DNA &lt;= 3.3 kb on GRCh38 ({ac.boost_aav_or_crispra} boost, {ac.base_or_prime_edit} letter-edit)</small>
        </div>
        <div className="dna-kpi">
          <strong>{s.dna_repair_genes} repair + {s.progeroid_genes} progeria</strong>
          <span>DNA repair crews &amp; premature aging</span>
          <small>Plus {s.mtdna_genes} cell battery (mtDNA) &amp; {s.somatic_tissue_genes} stomach somatic genes</small>
        </div>
        <div className="dna-kpi">
          <strong>{s.consensus_reset_genes} consensus genes</strong>
          <span>Human cell reset (reprogramming)</span>
          <small>Confirmed in both Sarkar 2020 mRNA &amp; Gill 2022 OSKM human cells</small>
        </div>
        <div className="dna-kpi">
          <strong>47 vs. 796 muts/yr</strong>
          <span>Human vs. mouse DNA aging speed</span>
          <small>{s.mammal_somatic_species} mammals (Cagan 2022) &amp; {s.mammal_evolution_genes} genes across 61 mammals</small>
        </div>
      </div>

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
        <section aria-label="Gene Editing and Delivery Planner">
          <p className="dna-lead">
            Pick any of HALO&apos;s 1,060 human aging genes to see its exact chromosome address, whether its coding DNA fits inside standard gene-therapy carriers (AAV, LNP-mRNA, or CRISPR), and whether human genetics say to boost it, turn it down, rewrite a single letter, or leave it guarded.
          </p>

          <div className="dna-filters">
            <input
              type="search"
              value={q}
              onChange={(e) => { setQ(e.target.value); setPage(0); }}
              placeholder="Search gene, chromosome, or syndrome (e.g. LMNA, APOE, OGG1, progeria)..."
              aria-label="Search DNA gene planner"
            />
            <select
              aria-label="Filter by DNA editing approach"
              value={actionFilter}
              onChange={(e) => { setActionFilter(e.target.value); setPage(0); }}
            >
              <option value="">All approaches ({s.total_genes})</option>
              {(Object.keys(ACTION_META) as DnaActionKey[]).map((key) => (
                <option key={key} value={key}>
                  {ACTION_META[key].label} ({ac[key] ?? 0})
                </option>
              ))}
            </select>
            <select
              aria-label="Filter by AAV coding-size fit"
              value={aavFilter}
              onChange={(e) => { setAavFilter(e.target.value); setPage(0); }}
            >
              <option value="">All delivery sizes</option>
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
            {hasActiveFilters && (
              <button
                type="button"
                className="dna-btn"
                onClick={() => { setQ(''); setActionFilter(''); setAavFilter(''); setCrewFilter(''); setPage(0); }}
              >
                Reset
              </button>
            )}
            <button type="button" className="dna-btn" onClick={exportVisiblePlan}>
              Download plan (.md)
            </button>
          </div>

          <div className="dna-split">
            <div>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Approach</th>
                      <th>Delivery fit</th>
                      <th>Plain-English rationale</th>
                      <th>Guards</th>
                    </tr>
                  </thead>
                  <tbody>
                    {pageRows.length === 0 ? (
                      <tr>
                        <td colSpan={5}>No genes match these filters. Try clearing one filter above.</td>
                      </tr>
                    ) : pageRows.map((row) => (
                      <tr
                        key={row.entrez}
                        className={`is-row-clickable${selectedRow?.symbol === row.symbol ? ' is-selected' : ''}`}
                        onClick={() => setSelectedSymbol(row.symbol)}
                      >
                        <td>
                          <strong>{row.symbol}</strong>
                          <div style={{ fontSize: '.76rem', color: 'var(--subtle)' }}>
                            {row.chromosome ? `chr${row.chromosome}` : 'GRCh38'}
                          </div>
                        </td>
                        <td>
                          <span className={`dna-pill dna-tone-${row.action_tone}`}>{row.action_label}</span>
                        </td>
                        <td>
                          <div>{row.cds_bp != null ? `${row.cds_bp.toLocaleString('en-US')} bp` : 'ncRNA'}</div>
                          <div style={{ fontSize: '.76rem', color: 'var(--subtle)' }}>{row.aav_fit_label}</div>
                        </td>
                        <td>
                          <div>{row.plain_english_why}</div>
                          {row.dna_evidence_tags.length > 0 && (
                            <div style={{ marginTop: 4 }}>
                              {row.dna_evidence_tags.slice(0, 3).map((t) => (
                                <span key={t} className="dna-tag">{t}</span>
                              ))}
                            </div>
                          )}
                        </td>
                        <td>
                          {row.safety_guard_count > 0 ? (
                            <span className="dna-pill dna-tone-warn">{row.safety_guard_count} flag{row.safety_guard_count > 1 ? 's' : ''}</span>
                          ) : (
                            <span className="dna-pill dna-tone-good">Clean</span>
                          )}
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>

              <div className="dna-pager">
                <span>
                  Showing {filteredPlan.total === 0 ? 0 : page * PAGE_SIZE + 1} to {Math.min((page + 1) * PAGE_SIZE, filteredPlan.total)} of {filteredPlan.total.toLocaleString('en-US')} genes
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

            {selectedRow && (
              <aside className="dna-detail-card" aria-label="Selected gene DNA blueprint">
                <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', gap: 8 }}>
                  <h2>{selectedRow.symbol}</h2>
                  <span className={`dna-pill dna-tone-${selectedRow.action_tone}`}>{selectedRow.action_label}</span>
                </div>
                <p className="dna-detail-meta">
                  {selectedRow.locus || 'GRCh38 locus'} | {selectedRow.canonical_transcript || selectedRow.biotype}
                </p>

                <div className="dna-callout">
                  <strong>Suggested genetic tool</strong>
                  <div>{selectedRow.delivery_tool}</div>
                  <div style={{ marginTop: 6, color: 'var(--subtle)', fontSize: '.84rem' }}>
                    {selectedRow.plain_english_why}
                  </div>
                </div>

                <div style={{ fontSize: '.84rem', marginBottom: 10 }}>
                  <strong>Coding DNA size:</strong>{' '}
                  {selectedRow.cds_bp != null
                    ? `${selectedRow.cds_bp.toLocaleString('en-US')} bp (${selectedRow.protein_aa ?? '?'} amino acids) | ${selectedRow.aav_fit_label}`
                    : selectedRow.aav_fit_label}
                </div>

                <strong style={{ fontSize: '.86rem' }}>DNA evidence signals ({selectedRow.dna_evidence_tags.length})</strong>
                <ul className="dna-list">
                  {selectedRow.dna_evidence_tags.length > 0 ? (
                    selectedRow.dna_evidence_tags.map((t) => <li key={t}>{t}</li>)
                  ) : (
                    <li>GRCh38 chromosome location and coding size mapped.</li>
                  )}
                </ul>

                <strong style={{ fontSize: '.86rem' }}>Safety guardrails ({selectedRow.safety_guard_count})</strong>
                <ul className="dna-list">
                  {selectedRow.safety_guards.length > 0 ? (
                    selectedRow.safety_guards.map((g) => <li key={g}>{g}</li>)
                  ) : (
                    <li>No essential-gene, cancer-driver, CHIP, or progeroid guardrails flagged.</li>
                  )}
                </ul>

                {selectedRow.sc_organs.length > 0 && (
                  <div style={{ fontSize: '.84rem', marginBottom: 10 }}>
                    <strong>Aging human organs affected ({selectedRow.sc_organ_count}/6):</strong>{' '}
                    {selectedRow.sc_organs.join(', ')}
                  </div>
                )}

                <div className="dna-actions-row">
                  <a className="dna-btn dna-btn-primary" href={entityHref(selectedRow.id, '#risk-check')}>
                    Open full gene risk check
                  </a>
                  <button
                    type="button"
                    className="dna-btn"
                    onClick={() => downloadMarkdown(`halo-dna-${selectedRow.symbol.toLowerCase()}.md`, geneDnaBlueprintMarkdown(selectedRow))}
                  >
                    Download blueprint (.md)
                  </button>
                </div>
              </aside>
            )}
          </div>
        </section>
      )}

      {tab === 'damage' && (
        <section aria-label="DNA Damage, Repair Crews, and Cell Battery DNA">
          <p className="dna-lead">
            Cells slowly accumulate DNA typos, broken strands, and worn-out cell battery DNA (mitochondrial DNA). Switch views below to inspect HALO&apos;s DNA repair crews, human premature-aging conditions, somatic mutations in normal aging tissues, and human nuclear genes that control mitochondrial DNA.
          </p>

          <div className="dna-subtabs" role="group" aria-label="DNA damage sub-views">
            <button type="button" aria-pressed={damageView === 'repair'} onClick={() => setDamageView('repair')}>
              DNA repair crews ({damageTables.repair.length})
            </button>
            <button type="button" aria-pressed={damageView === 'progeria'} onClick={() => setDamageView('progeria')}>
              Premature-aging syndromes ({damageTables.progeria.length})
            </button>
            <button type="button" aria-pressed={damageView === 'somatic'} onClick={() => setDamageView('somatic')}>
              Normal-tissue aging mutations ({damageTables.somatic.length})
            </button>
            <button type="button" aria-pressed={damageView === 'mtdna'} onClick={() => setDamageView('mtdna')}>
              Cell battery DNA / mtDNA ({damageTables.mtdna.length})
            </button>
          </div>

          {damageView === 'repair' && (
            <div className="dna-table-wrap">
              <table className="dna-table">
                <thead>
                  <tr>
                    <th>Gene</th>
                    <th>Repair crew (Reactome 98)</th>
                    <th>Aging human organs (6 single-cell atlases)</th>
                    <th>Delivery fit</th>
                    <th>Approach</th>
                  </tr>
                </thead>
                <tbody>
                  {damageTables.repair.map((r) => (
                    <tr key={r.entrez}>
                      <td><a href={entityHref(r.id)}><strong>{r.symbol}</strong></a></td>
                      <td>
                        {r.dna_crews.map((c) => (
                          <span key={c} className="dna-tag">{DNA_CREW_LABELS[c] ?? c}</span>
                        ))}
                      </td>
                      <td>{r.sc_organ_count > 0 ? `${r.sc_organ_count}/6: ${r.sc_organs.join(', ')}` : 'Not shifted in 6 SC organs'}</td>
                      <td>{r.aav_fit_label}</td>
                      <td><span className={`dna-pill dna-tone-${r.action_tone}`}>{r.action_label}</span></td>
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
                    <th>Human premature-aging / DNA-instability syndrome (ClinVar)</th>
                    <th>Coding DNA &amp; AAV fit</th>
                    <th>Recommended DNA approach</th>
                  </tr>
                </thead>
                <tbody>
                  {damageTables.progeria.map((r) => (
                    <tr key={r.entrez}>
                      <td><a href={entityHref(r.id)}><strong>{r.symbol}</strong></a></td>
                      <td>{r.progeroid_syndromes.join('; ')}</td>
                      <td>{r.cds_bp != null ? `${r.cds_bp.toLocaleString('en-US')} bp` : 'ncRNA'} | {r.aav_fit_label}</td>
                      <td><span className={`dna-pill dna-tone-${r.action_tone}`}>{r.action_label}</span></td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}

          {damageView === 'somatic' && (
            <>
              <div className="dna-notice">
                <strong>Why normal-tissue mutations matter:</strong> Even in healthy people without cancer, certain genes pick up somatic mutations that let mutant cell clones expand with age in blood (Kar 2022 UKB N=200k CHIP) and stomach lining (Coorens 2025 Nature). HALO flags these genes as safety guardrails before any gene editing.
              </div>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Normal stomach lining (Coorens 2025)</th>
                      <th>Aging human blood CHIP (Kar 2022)</th>
                      <th>Cancer driver?</th>
                      <th>DNA planner status</th>
                    </tr>
                  </thead>
                  <tbody>
                    {damageTables.somatic.map((item) => (
                      <tr key={item.profile.id}>
                        <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                        <td>
                          {item.stomachMuts > 0
                            ? `${item.stomachMuts} mutations across ${item.stomachDonors} donor${item.stomachDonors > 1 ? 's' : ''}`
                            : '-'}
                        </td>
                        <td>
                          {item.chipCarriers > 0
                            ? `${item.chipCarriers.toLocaleString('en-US')} UKB carriers${item.chipVaf != null ? ` (median VAF ${item.chipVaf.toFixed(2)})` : ''}`
                            : '-'}
                        </td>
                        <td>{item.profile.clinical?.is_cancer_driver ? 'Yes' : 'No'}</td>
                        <td><span className={`dna-pill dna-tone-${item.plan.action_tone}`}>{item.plan.action_label}</span></td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </>
          )}

          {damageView === 'mtdna' && (
            <div className="dna-table-wrap">
              <table className="dna-table">
                <thead>
                  <tr>
                    <th>Gene</th>
                    <th>Effect on cell battery DNA (mtDNA)</th>
                    <th>UKB rare-variant burden (Chong 2022)</th>
                    <th>GWAS / Heteroplasmy (Chong 2022 &amp; Gupta 2023)</th>
                    <th>Approach</th>
                  </tr>
                </thead>
                <tbody>
                  {damageTables.mtdna.map((item) => (
                    <tr key={item.profile.id}>
                      <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                      <td>
                        <span className={`dna-pill ${item.mt.mtdna_effect === 'lof_increases_mtdna_cn' ? 'dna-tone-good' : item.mt.mtdna_effect === 'lof_decreases_mtdna_cn' ? 'dna-tone-danger' : 'dna-tone-info'}`}>
                          {item.mt.mtdna_effect === 'lof_increases_mtdna_cn'
                            ? 'Losing gene raises mtDNA copy number'
                            : item.mt.mtdna_effect === 'lof_decreases_mtdna_cn'
                              ? 'Losing gene lowers mtDNA copy number'
                              : 'Common GWAS / heteroplasmy regulator'}
                        </span>
                      </td>
                      <td>
                        {item.mt.in_chong_exwas
                          ? `beta ${fmtSigned(item.mt.exwas_beta, 3)}, p=${fmtP(item.mt.exwas_p)} (${item.mt.exwas_carriers ?? '?'} carriers)`
                          : '-'}
                      </td>
                      <td>
                        {item.mt.in_chong_gwas ? `GWAS p=${fmtP(item.mt.gwas_p)}` : ''}
                        {item.mt.in_chong_gwas && item.mt.in_gupta_heteroplasmy ? '; ' : ''}
                        {item.mt.in_gupta_heteroplasmy ? `Gupta heteroplasmy (${item.mt.gupta_traits.join(', ')})` : ''}
                        {!item.mt.in_chong_gwas && !item.mt.in_gupta_heteroplasmy ? '-' : ''}
                      </td>
                      <td><span className={`dna-pill dna-tone-${item.plan.action_tone}`}>{item.plan.action_label}</span></td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
        </section>
      )}

      {tab === 'reset' && (
        <section aria-label="Cell Reset and DNA Bookmarks">
          <p className="dna-lead">
            Aging is not only DNA spelling errors; it is also drifted chemical bookmarks (epigenetics) that make old cells forget how to act young. Inspect the 27 consensus genes shifted across two independent human transient reprogramming studies, plus DNA methylation aging clocks and chromatin remodelers.
          </p>

          <div className="dna-subtabs" role="group" aria-label="Cell reset sub-views">
            <button type="button" aria-pressed={resetView === 'consensus'} onClick={() => setResetView('consensus')}>
              Consensus cell reset ({resetTables.consensus.length})
            </button>
            <button type="button" aria-pressed={resetView === 'sarkar'} onClick={() => setResetView('sarkar')}>
              Sarkar 2020 mRNA reset ({resetTables.sarkar.length})
            </button>
            <button type="button" aria-pressed={resetView === 'bookmarks'} onClick={() => setResetView('bookmarks')}>
              DNA methylation clocks &amp; chromatin ({resetTables.bookmarks.length})
            </button>
          </div>

          {resetView === 'consensus' && (
            <>
              <div className="dna-notice">
                <strong>Two-study human cell reset consensus:</strong> These {resetTables.consensus.length} genes are reproducibly shifted in both Sarkar et al. (2020 Nature Communications, non-integrative OSKMLN mRNA in aged human fibroblasts/endothelial cells) and Gill et al. (2022 eLife, transient human OSKM reprogramming). Safety guards flag any cancer or somatic risk before turning a gene into a partial-reset target.
              </div>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Sarkar 2020 (aged human cells)</th>
                      <th>Gill 2022 (MPTR phase)</th>
                      <th>Delivery fit</th>
                      <th>Safety guards</th>
                    </tr>
                  </thead>
                  <tbody>
                    {resetTables.consensus.map((item) => (
                      <tr key={item.profile.id}>
                        <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                        <td>{item.tr.cell_types.join(', ')} ({item.tr.reprog_direction})</td>
                        <td><span className="dna-tag">{item.mptr.replaceAll('_', ' ')}</span></td>
                        <td>{item.plan.aav_fit_label}</td>
                        <td>
                          {item.plan.safety_guards.length > 0
                            ? item.plan.safety_guards.slice(0, 2).join('; ')
                            : <span className="dna-pill dna-tone-good">No major guardrails</span>}
                        </td>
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
                  <option value="both">Shared in both fibroblasts &amp; endothelial cells (3)</option>
                  <option value="fibroblast">Aged human fibroblasts (59)</option>
                  <option value="endothelial">Aged human endothelial cells (72)</option>
                  <option value="rejuv">Overlaps youthful aging-reversal signature (19)</option>
                </select>
                <span style={{ fontSize: '.84rem', color: 'var(--subtle)' }}>Showing {visibleSarkar.length} genes</span>
              </div>
              <div className="dna-table-wrap">
                <table className="dna-table">
                  <thead>
                    <tr>
                      <th>Gene</th>
                      <th>Aged human cell type(s)</th>
                      <th>Direction</th>
                      <th>Fibroblast ratio (p)</th>
                      <th>Endothelial ratio (p)</th>
                      <th>Gill 2022 overlap</th>
                    </tr>
                  </thead>
                  <tbody>
                    {visibleSarkar.map((item) => (
                      <tr key={item.profile.id}>
                        <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                        <td>{item.tr.cell_types.join(', ')}</td>
                        <td><span className="dna-tag">{item.tr.reprog_direction}</span></td>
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
                    <th>DNA packaging (chromatin)</th>
                    <th>Mortality DNAm bookmarks (Bernabeu 2023)</th>
                    <th>Epigenetic clocks (Horvath / CAGE)</th>
                    <th>Approach</th>
                  </tr>
                </thead>
                <tbody>
                  {resetTables.bookmarks.slice(0, 120).map((item) => (
                    <tr key={item.profile.id}>
                      <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                      <td>{item.plan.is_chromatin ? 'Yes (Reactome 98)' : '-'}</td>
                      <td>{item.ep?.mortality_cpgs ? `${item.ep.mortality_cpgs} mortality CpG(s)` : '-'}</td>
                      <td>
                        {[
                          item.ep?.horvath_cpgs.length ? `Horvath (${item.ep.horvath_cpgs.length})` : '',
                          item.ep?.cage_clock_count ? `CAGE (${item.ep.cage_clock_count})` : '',
                        ].filter(Boolean).join(', ') || '-'}
                      </td>
                      <td><span className={`dna-pill dna-tone-${item.plan.action_tone}`}>{item.plan.action_label}</span></td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
        </section>
      )}

      {tab === 'nature' && (
        <section aria-label="Nature Longevity Code: Humans vs Long-Lived Mammals">
          <div className="dna-notice">
            <strong>Non-human comparative genomics (clearly separated from human clinical evidence):</strong> Comparing human DNA against 15 to 61 mammal species shows why some mammals age 10x to 20x slower than mice, and which DNA genes evolution guards most tightly in long-lived species.
          </div>

          <h2 className="dna-section-head">How fast does DNA accumulate mutations across 15 mammals? (Cagan 2022 Nature)</h2>
          <p className="dna-lead">
            Somatic DNA mutations per genome per year in normal intestinal crypt cells. Across species differing 30-fold in lifespan, mammals tend to reach old age near ~2,000 to ~4,000 total mutations per cell, meaning human DNA maintenance runs ~17x slower than mice.
          </p>

          <div className="dna-bars" role="list" aria-label="Mammal somatic DNA mutation rates per year">
            {natureData.species.map((row) => {
              const pct = Math.max(4, Math.round((row.sbs_per_genome_per_year / natureData.maxRate) * 100));
              const cls = row.species === 'Human' ? 'is-human' : row.species === 'Mouse' ? 'is-mouse' : '';
              return (
                <div key={row.species} className="dna-bar-row" role="listitem">
                  <div>
                    <strong>{row.species}</strong>
                    {row.max_longevity_yr != null && (
                      <div style={{ fontSize: '.74rem', color: 'var(--subtle)' }}>Max {row.max_longevity_yr} yrs</div>
                    )}
                  </div>
                  <div className="dna-bar-track" aria-hidden="true">
                    <div className={`dna-bar-fill ${cls}`} style={{ width: `${pct}%` }} />
                  </div>
                  <div style={{ fontSize: '.8rem', textAlign: 'right' }}>
                    <strong>{row.sbs_per_genome_per_year.toFixed(1)}</strong> muts/yr
                    {row.end_of_lifespan_burden != null && (
                      <div style={{ fontSize: '.73rem', color: 'var(--subtle)' }}>
                        ~{row.end_of_lifespan_burden.toLocaleString('en-US')} total
                      </div>
                    )}
                  </div>
                </div>
              );
            })}
          </div>

          <h2 className="dna-section-head">DNA genes protected or adapted across 61 long-lived mammals (Kowalczyk 2020 eLife)</h2>
          <div className="dna-subtabs" role="group" aria-label="Filter mammal longevity evolution genes">
            <button type="button" aria-pressed={natureFilter === 'all'} onClick={() => setNatureFilter('all')}>
              All ({natureData.evoRows.length})
            </button>
            <button type="button" aria-pressed={natureFilter === 'constrained_long_lived'} onClick={() => setNatureFilter('constrained_long_lived')}>
              Tightly protected ({natureData.evoRows.filter((r) => r.evo.evolution_class === 'constrained_long_lived').length})
            </button>
            <button type="button" aria-pressed={natureFilter === 'accelerated_long_lived'} onClick={() => setNatureFilter('accelerated_long_lived')}>
              Rapidly adapted ({natureData.evoRows.filter((r) => r.evo.evolution_class === 'accelerated_long_lived').length})
            </button>
            <button type="button" aria-pressed={natureFilter === 'dual_longevity_signal'} onClick={() => setNatureFilter('dual_longevity_signal')}>
              Both 3L &amp; ELL ({natureData.evoRows.filter((r) => r.evo.evolution_class === 'dual_longevity_signal').length})
            </button>
            <button type="button" aria-pressed={natureFilter === 'human_overlap'} onClick={() => setNatureFilter('human_overlap')}>
              Also human longevity / DNA repair ({natureData.evoRows.filter((r) => r.hasHumanAnchor).length})
            </button>
          </div>

          <div className="dna-table-wrap">
            <table className="dna-table">
              <thead>
                <tr>
                  <th>Gene</th>
                  <th>61-mammal evolution pattern (non-human)</th>
                  <th>Long-lived large (3L)</th>
                  <th>Long-lived for size (ELL)</th>
                  <th>Human longevity / DNA check</th>
                </tr>
              </thead>
              <tbody>
                {visibleNature.map((item) => (
                  <tr key={item.profile.id}>
                    <td><a href={entityHref(item.profile.id)}><strong>{item.profile.symbol}</strong></a></td>
                    <td>
                      <span className={`dna-pill ${item.evo.evolution_class === 'constrained_long_lived' ? 'dna-tone-good' : item.evo.evolution_class === 'accelerated_long_lived' ? 'dna-tone-accent' : 'dna-tone-info'}`}>
                        {item.evo.evolution_class === 'constrained_long_lived'
                          ? 'Tightly protected DNA'
                          : item.evo.evolution_class === 'accelerated_long_lived'
                            ? 'Rapidly adapted DNA'
                            : 'Dual longevity signal'}
                      </span>
                    </td>
                    <td>{item.evo.rho_3l != null ? `rho ${fmtSigned(item.evo.rho_3l, 2)} (p=${fmtP(item.evo.p_3l)})` : '-'}</td>
                    <td>{item.evo.rho_ell != null ? `rho ${fmtSigned(item.evo.rho_ell, 2)} (p=${fmtP(item.evo.p_ell)})` : '-'}</td>
                    <td>
                      {[
                        item.plan.is_dna_repair ? 'Human DNA repair crew' : '',
                        item.plan.longevitymap_sig > 0 ? `LongevityMap (${item.plan.longevitymap_sig} sig)` : '',
                        item.profile.centenarian_proteome?.centenarian_class === 'youth_preserved' ? 'SWISS100 100+y youth-preserved' : '',
                      ].filter(Boolean).join('; ') || 'Comparative lead only'}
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
