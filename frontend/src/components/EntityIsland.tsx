import { entityPath, genePairPath, sitePath } from '../lib/site';
import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type EntityDetail } from '../lib/api';
import { buildTargetDossierMarkdown } from '../lib/dossier';
import { downloadText } from '../lib/download';
import { readShortlist, subscribeShortlist, toggleShortlistGene } from '../lib/shortlist';
import { computeTargetStressTest, type StressVerdict } from '../lib/stressTest';
import pathways from '../data/pathways.json';
import EvidenceList from './EvidenceList';
import PathwayMemberships from './PathwayMemberships';
import GeneReactionLink from './GeneReactionLink';
import InteractionRecords from './InteractionRecords';

type ProfileTab = 'overview' | 'network' | 'clinical' | 'expression' | 'stress';

const stressVerdictLabels: Record<StressVerdict, string> = {
  ready: 'Ready',
  caution: 'Caution',
  high_risk: 'High risk',
};

function formatStage(stage: string | null | undefined) {
  if (!stage) return '';
  if (stage === 'APPROVAL') return 'Approved drug';
  return stage
    .replaceAll('_', ' ')
    .replace(/^EARLY PHASE\s*(\d)/i, 'Early Phase $1')
    .replace(/^PHASE\s*(\d)/i, 'Phase $1');
}

function initialTabFromHash(): ProfileTab {
  if (typeof location === 'undefined') return 'overview';
  if (location.hash === '#risk-check' || location.hash === '#stress-test') return 'stress';
  if (location.hash === '#physical-interactions' || location.hash.startsWith('#record-biogrid-')) {
    return 'network';
  }
  return 'overview';
}

export default function EntityIsland() {
  const [detail, setDetail] = useState<EntityDetail | null>(null);
  const [cross, setCross] = useState<CrossSourceIndex | null>(null);
  const [error, setError] = useState('');
  const [tab, setTab] = useState<ProfileTab>(initialTabFromHash);
  const [stressAction, setStressAction] = useState<'inhibit' | 'activate'>('inhibit');
  const [partner, setPartner] = useState('');
  const [agingFilter, setAgingFilter] = useState('');
  const [pinnedIds, setPinnedIds] = useState<Set<string>>(() => new Set());

  useEffect(() => {
    setPinnedIds(new Set(readShortlist().map(g => g.id)));
    return subscribeShortlist(items => setPinnedIds(new Set(items.map(g => g.id))));
  }, []);

  useEffect(() => {
    const onHash = () => {
      if (location.hash === '#risk-check' || location.hash === '#stress-test') setTab('stress');
      else if (location.hash === '#physical-interactions' || location.hash.startsWith('#record-biogrid-')) setTab('network');
    };
    window.addEventListener('hashchange', onHash);
    return () => window.removeEventListener('hashchange', onHash);
  }, []);

  useEffect(() => {
    const id = new URLSearchParams(location.search).get('id');
    if (!id) { setError('Select a gene in the explorer.'); return; }
    let active = true;
    api.entity(id)
      .then(result => {
        if (!active) return;
        setDetail(result);
        if (location.hash.startsWith('#record-')) {
          const rid = location.hash.slice('#record-'.length);
          const rel = result.relations.find(r => r.id === rid);
          if (rel?.extraction_method === 'biogrid_release') setTab('network');
        }
      })
      .catch(e => { if (active) setError(e instanceof Error ? e.message : 'Unable to load gene records.'); });
    if (id.startsWith('gene:')) {
      api.crossSource()
        .then(cs => { if (active) setCross(cs); })
        .catch(() => {});
    }
    return () => { active = false; };
  }, []);

  useEffect(() => {
    if (detail && location.hash.startsWith('#record-')) {
      document.getElementById(location.hash.slice(1))?.focus();
    }
  }, [detail, tab]);

  const entity = detail?.entity;
  const profile = useMemo(() => {
    if (!entity || entity.type !== 'Gene' || !cross) return undefined;
    const entrez = entity.ids?.entrez;
    if (entrez && cross.gene_profiles[entrez]) return cross.gene_profiles[entrez];
    return Object.values(cross.gene_profiles).find(p => p.id === entity.id);
  }, [entity, cross]);

  const causal = useMemo(() => {
    if (!entity || entity.type !== 'Gene' || !cross?.causal_interactions) {
      return { outgoing: [], incoming: [] };
    }
    return {
      outgoing: cross.causal_interactions.filter(c => c.from_id === entity.id),
      incoming: cross.causal_interactions.filter(c => c.to_id === entity.id),
    };
  }, [entity, cross]);

  const chemicals = useMemo(() => {
    if (!entity || entity.type !== 'Gene' || !cross?.chemical_modulators) return [];
    return cross.chemical_modulators.filter(c => c.gene_id === entity.id);
  }, [entity, cross]);

  const stressResult = useMemo(() => {
    if (!entity || entity.type !== 'Gene' || !cross) return null;
    const res = computeTargetStressTest(cross, entity.id, stressAction);
    return 'error' in res ? null : res;
  }, [entity, cross, stressAction]);

  if (error) return <p role="alert">{error} <a href={sitePath('explorer/')}>Browse genes</a></p>;
  if (!detail || !entity) return <p role="status">Loading gene records...</p>;

  const { relations } = detail;
  const isGene = entity.type === 'Gene';
  const pathwayLinks = pathways.pathways.flatMap(pathway => {
    const molecule = pathway.nodes.find(node => node.gene === entity.id);
    return molecule ? [{ label: pathway.title, url: sitePath(`?pathway=${pathway.id}&molecule=${molecule.id}`) }] : [];
  });
  const aging = relations.filter(r => r.extraction_method !== 'biogrid_release');
  const effects = [...new Set(aging.flatMap(r => r.evidence.flatMap(e => e.reported_effect ?? [])))].sort();
  const agingShown = aging.filter(r => !agingFilter || (agingFilter === 'genage_release'
    ? r.extraction_method === agingFilter : r.evidence.some(e => e.reported_effect === agingFilter)));
  const interactions = relations.filter(r => r.extraction_method === 'biogrid_release').map(r => ({
    relation: r, other: r.from === entity.id ? r.to : r.from,
  })).sort((a, b) => detail.labels[a.other].localeCompare(detail.labels[b.other]));
  const shownInteractions = interactions.filter(item =>
    detail.labels[item.other].toLowerCase().includes(partner.trim().toLowerCase()),
  );

  const cl = profile?.clinical ?? null;
  const mko = profile?.mouse_ko ?? null;
  const tex = profile?.tissue_expression ?? null;
  const pb = profile?.plasma_biomarker ?? null;
  const ct = profile?.clinical_trials ?? null;
  const cg = profile?.causal_genetics ?? null;
  const dm = profile?.drug_moa ?? null;
  const sc = profile?.single_cell ?? null;
  const st = profile?.structure ?? null;
  const gd = profile?.gendr ?? null;
  const tx = profile?.aging_transcriptomics ?? null;
  const ep = profile?.epigenetic_methylation ?? null;
  const ukb = profile?.ukb_pqtl ?? null;
  const ps = profile?.perturbseq ?? null;
  const causalTotal = causal.outgoing.length + causal.incoming.length;
  const hasClinicalTab = Boolean(cl || st || ct || (profile?.age_diseases?.length ?? 0) > 0 || profile?.longevitymap);
  const hasExpressionTab = Boolean(tex || sc || mko || gd || pb || tx || ep || ukb || ps || cl?.subcellular_locations?.length || cl?.mouse_ortholog_pct != null);

  const modalities = cl
    ? [cl.sm_tractable && 'Small molecule', cl.ab_tractable && 'Antibody', cl.protac_tractable && 'PROTAC'].filter(Boolean)
    : [];

  const sortedOrgans = tex
    ? Object.entries(tex.organs).sort((a, b) => b[1] - a[1])
    : [];
  const maxOrganTpm = tex ? Math.max(1, tex.top_organ_tpm) : 1;

  const downloadDossier = () => {
    const run = (cs: CrossSourceIndex) => {
      const doc = buildTargetDossierMarkdown(cs, entity.id);
      if (doc) downloadText(doc.markdown, 'text/markdown;charset=utf-8', `halo-dossier-${doc.symbol.toLowerCase()}.md`);
    };
    if (cross) run(cross);
    else api.crossSource().then(run).catch(() => {});
  };

  return <>
    <header className="entity-header">
      <div className="entity-title-row">
        <div>
          <h1>{entity.label}</h1>
          {entity.name && <p className="entity-subtitle">{entity.name}</p>}
        </div>
        {isGene && (
          <div className="entity-head-btns">
            <button
              type="button"
              className={pinnedIds.has(entity.id) ? 'pin-btn pinned' : 'pin-btn'}
              aria-pressed={pinnedIds.has(entity.id)}
              onClick={() => toggleShortlistGene({ id: entity.id, symbol: entity.label })}
            >
              {pinnedIds.has(entity.id) ? 'Pinned' : 'Pin to shortlist'}
            </button>
            <button type="button" onClick={downloadDossier}>Download target dossier (MD)</button>
          </div>
        )}
      </div>
      {isGene && profile && (
        <div className="entity-badges" aria-label="Gene translational summary">
          <span className="e-badge">{profile.layer_count ?? 0}/10 human layers</span>
          {cl && cl.clinical_drug_count > 0 ? (
            <span className={`e-badge ${cl.indication_scope === 'oncology_only' ? 'caution' : cl.max_clinical_stage === 'APPROVAL' ? 'approved' : 'clinical'}`}>
              {cl.indication_scope === 'non_oncology_approved'
                ? 'Non-oncology approved'
                : cl.indication_scope === 'oncology_only'
                  ? 'Oncology-only clinical'
                  : formatStage(cl.max_clinical_stage) || 'Clinical'} ({cl.clinical_drug_count})
            </span>
          ) : (
            <span className="e-badge">Preclinical</span>
          )}
          {profile.cellage_effect && (
            <span className="e-badge">
              {profile.cellage_effect} senescence{profile.cellage_cancer === 'No' ? ' (non-cancer)' : profile.cellage_cancer === 'Yes' ? ' (cancer)' : ''}
            </span>
          )}
          {profile.senmayo && <span className="e-badge">SenMayo SASP: {profile.senmayo.state}</span>}
          {pb && pb.direction !== 'invariant' && (
            <span className="e-badge">
              Plasma: {pb.direction === 'increases' ? 'rises with age' : pb.direction === 'decreases' ? 'falls with age' : 'UKB ProtAge'}
              {pb.organ_clock ? ` (${pb.organ_clock})` : ''}
            </span>
          )}
          {tex?.top_organ && <span className="e-badge">{tex.breadth.charAt(0).toUpperCase() + tex.breadth.slice(1).replaceAll('_', ' ')} ({tex.expressed_organs}/10 organs)</span>}
          {mko && <span className="e-badge model">Mouse KO: {mko.developmental_lethal ? 'lethal' : 'viable'}</span>}
        </div>
      )}

      <div className="entity-nav-strip">
        <a href={sitePath('?node=' + encodeURIComponent(entity.id))}>Atlas</a>
        {isGene && <a href={sitePath(`dna/?gene=${encodeURIComponent(entity.label)}`)}>GRCh38 locus &amp; guides</a>}
        {isGene && <a href={sitePath(`cascade/?gene=${encodeURIComponent(entity.label)}&action=inhibit`)}>Networks</a>}
        {isGene && <a href={genePairPath(entity.label)}>Compare</a>}
        {isGene && <a href={sitePath(`targets/?q=${encodeURIComponent(entity.label)}`)}>Targets</a>}
        <GeneReactionLink entrez={entity.ids?.entrez} />
        {pathwayLinks.map(link => <a key={link.url} href={link.url}>View in {link.label}</a>)}
        <details>
          <summary>Identifiers &amp; aliases</summary>
          <dl className="entity-id-dl">
            {Object.entries({ HALO: entity.id, ...entity.ids }).map(([k, v]) => (
              <div key={k}><dt>{k}</dt><dd>{v}</dd></div>
            ))}
            {!!entity.aliases?.length && (
              <div><dt>Aliases</dt><dd>{entity.aliases.join(', ')}</dd></div>
            )}
          </dl>
        </details>
        {isGene && <PathwayMemberships entrez={entity.ids?.entrez} />}
      </div>
    </header>

    {isGene && (
      <div className="sub-tabs" role="tablist" aria-label="Gene profile sections">
        <button type="button" role="tab" aria-selected={tab === 'overview'} onClick={() => setTab('overview')}>
          Overview &amp; aging ({aging.length})
        </button>
        <button type="button" role="tab" aria-selected={tab === 'network'} onClick={() => setTab('network')}>
          Network &amp; signaling ({causalTotal + interactions.length})
        </button>
        {hasClinicalTab && (
          <button type="button" role="tab" aria-selected={tab === 'clinical'} onClick={() => setTab('clinical')}>
            Clinical &amp; safety{cl?.clinical_drug_count ? ` (${cl.clinical_drug_count})` : ''}
          </button>
        )}
        {hasExpressionTab && (
          <button type="button" role="tab" aria-selected={tab === 'expression'} onClick={() => setTab('expression')}>
            Expression &amp; mouse model
          </button>
        )}
        <button type="button" role="tab" aria-selected={tab === 'stress'} onClick={() => setTab('stress')}>
          Risk check
        </button>
      </div>
    )}

    {(!isGene || tab === 'overview') && (
      <>
        {isGene && profile && (
          <div className="overview-grid" aria-label="Translational profile summary">
            <section className="ov-card">
              <h2>Aging &amp; senescence</h2>
              <dl className="ov-dl">
                <div><dt>GenAge basis</dt><dd>{profile.genage_basis ? profile.genage_basis.split(',').map(s => s.trim()).join(', ') : 'Not listed'}</dd></div>
                <div>
                  <dt>CellAge perturbation</dt>
                  <dd>
                    {profile.cellage_effect
                      ? `${profile.cellage_effect}${profile.cellage_cancer === 'No' ? ' (non-cancer)' : profile.cellage_cancer === 'Yes' ? ' (cancer)' : ''}`
                      : 'No record'}
                  </dd>
                </div>
                <div><dt>Senescence expression</dt><dd>{profile.expression_signature ? profile.expression_signature.direction : 'Not significant'}</dd></div>
                <div><dt>SenMayo SASP</dt><dd>{profile.senmayo ? `${profile.senmayo.state} (${profile.senmayo.classification})` : 'Not in panel'}</dd></div>
                <div>
                  <dt>LongevityMap</dt>
                  <dd>{profile.longevitymap ? `${profile.longevitymap.significant} significant of ${profile.longevitymap.studies} studies` : 'No human study'}</dd>
                </div>
                {cg && (
                  <div>
                    <dt>Causal aging genetics</dt>
                    <dd>
                      {cg.tier === 'causal_mr'
                        ? `SMR-HEIDI MR (${cg.age_shift_role ? cg.age_shift_role.replaceAll('_', ' ') : cg.smr_direction?.replaceAll('_', ' ')})`
                        : cg.epigenetic_clocks.length > 0
                          ? `Clock GWAS/mQTL (${cg.epigenetic_clocks.slice(0, 2).join(', ')})`
                          : cg.proteomic_g2g_score != null
                            ? `UKB proteomic-age G2G (rank ${cg.proteomic_g2g_rank})`
                            : `Exploratory UKB ExWAS (p=${cg.exwas_p?.toExponential(1)})`}
                    </dd>
                  </div>
                )}
              </dl>
            </section>

            <section className="ov-card">
              <h2>Clinical &amp; tractability</h2>
              <dl className="ov-dl">
                <div>
                  <dt>Clinical drugs</dt>
                  <dd>{cl && cl.clinical_drug_count > 0 ? `${formatStage(cl.max_clinical_stage) || 'Clinical'} (${cl.clinical_drug_count})` : 'None'}</dd>
                </div>
                {cl?.indication_scope && (
                  <div>
                    <dt>Trial scope</dt>
                    <dd>{cl.indication_scope === 'non_oncology_approved' ? 'Non-oncology approved' : cl.indication_scope === 'non_oncology_clinical' ? 'Non-oncology clinical' : cl.indication_scope === 'oncology_only' ? 'Oncology-only' : cl.indication_scope.replaceAll('_', ' ')}</dd>
                  </div>
                )}
                <div><dt>Modalities</dt><dd>{modalities.length ? modalities.join(', ') : 'None flagged'}</dd></div>
                <div><dt>Wet-lab HQ probes</dt><dd>{cl?.hq_probes?.length ? cl.hq_probes.slice(0, 3).map(p => p.replace(/\(/g, ' (')).join(', ') : 'None'}</dd></div>
                <div><dt>SIGNOR chemicals</dt><dd>{chemicals.length}{profile.has_drugage ? ' (includes DrugAge)' : ''}</dd></div>
              </dl>
            </section>

            <section className="ov-card">
              <h2>Safety, genomics &amp; editing</h2>
              <dl className="ov-dl">
                {profile.genomic_regime && (
                  <div>
                    <dt>Genomic regime</dt>
                    <dd>
                      <a href={sitePath(`dna/?gene=${encodeURIComponent(entity.label)}`)}>
                        {profile.genomic_regime.regime.replaceAll('_', ' ')}
                      </a>{' '}
                      ({profile.genomic_regime.ccre_uncapped} ENCODE cCREs, {profile.epigenetic_guide_count ?? 0} epi guides)
                    </dd>
                  </div>
                )}
                {(profile.enhancer_3d_count ?? 0) > 0 && (
                  <div>
                    <dt>3D organ enhancers (rE2G)</dt>
                    <dd>
                      {profile.enhancer_3d_count} mapped
                      {(profile.clean_organ_enhancers?.length ?? 0) > 0
                        ? ` | 1-organ clean: ${profile.clean_organ_enhancers!.join(', ')}`
                        : ' (multi-organ / shared)'}
                    </dd>
                  </div>
                )}
                {(profile.tf_motif_count ?? 0) > 0 && (
                  <div>
                    <dt>Aging TF motifs (JASPAR)</dt>
                    <dd>
                      {profile.tf_motif_count} hits
                      {profile.top_tf_motifs?.length ? ` (${profile.top_tf_motifs.slice(0, 4).join(', ')})` : ''}
                    </dd>
                  </div>
                )}
                {profile.causal_cpg_summary && (
                  <div>
                    <dt>Causal CpGs (Ying 2024)</dt>
                    <dd>
                      {profile.causal_cpg_summary.damage_count > 0 ? `${profile.causal_cpg_summary.damage_count} DamAge` : ''}
                      {profile.causal_cpg_summary.damage_count > 0 && profile.causal_cpg_summary.adapt_count > 0 ? ', ' : ''}
                      {profile.causal_cpg_summary.adapt_count > 0 ? `${profile.causal_cpg_summary.adapt_count} AdaptAge` : ''}
                      {profile.causal_cpg_summary.damage_count === 0 && profile.causal_cpg_summary.adapt_count === 0
                        ? `${profile.causal_cpg_summary.causage_count} CausAge`
                        : ''}
                    </dd>
                  </div>
                )}
                {profile.crispri_enhancer_summary && profile.crispri_enhancer_summary.positive > 0 && (
                  <div>
                    <dt>Wet-lab CRISPRi enhancers</dt>
                    <dd>
                      {profile.crispri_enhancer_summary.positive} validated (of {profile.crispri_enhancer_summary.tested} tested
                      {profile.crispri_enhancer_summary.best_effect_pct != null
                        ? `, best ${profile.crispri_enhancer_summary.best_effect_pct}%`
                        : ''}
                      {profile.crispri_enhancer_summary.cells.length > 0
                        ? ` in ${profile.crispri_enhancer_summary.cells.slice(0, 2).join(', ')}`
                        : ''})
                    </dd>
                  </div>
                )}
                {profile.aging_splicing_summary && (
                  <div>
                    <dt>Aging splicing (GTEx v8)</dt>
                    <dd>
                      {profile.aging_splicing_summary.events} event{profile.aging_splicing_summary.events === 1 ? '' : 's'} ({profile.aging_splicing_summary.types.join(', ')}; up to {profile.aging_splicing_summary.max_tissues} tissue{profile.aging_splicing_summary.max_tissues === 1 ? '' : 's'})
                    </dd>
                  </div>
                )}
                {profile.dna_arch && (
                  <div>
                    <dt>Coding DNA / AAV fit</dt>
                    <dd>
                      {profile.dna_arch.cds_bp != null ? `${profile.dna_arch.cds_bp.toLocaleString('en-US')} bp (${profile.dna_arch.aav_fit.replaceAll('_', ' ')})` : profile.dna_arch.aav_fit.replaceAll('_', ' ')}
                    </dd>
                  </div>
                )}
                <div>
                  <dt>DepMap essentiality</dt>
                  <dd>{cl?.is_essential === true ? 'Essential in human cells' : cl?.is_essential === false ? 'Non-essential' : 'Not assessed'}</dd>
                </div>
                <div><dt>gnomAD LOEUF</dt><dd>{cl?.gnomad_loeuf != null ? cl.gnomad_loeuf.toFixed(2) : 'n/a'}</dd></div>
                <div>
                  <dt>6-tissue somatic clones</dt>
                  <dd>
                    {(profile.pan_tissue_somatic?.length ?? 0) > 0
                      ? `${profile.pan_tissue_somatic!.length}/6 normal tissues (${profile.pan_tissue_somatic!.map(x => x.tissue_label.split(' (')[0]).join(', ')})`
                      : '0 normal-tissue clone flags'}
                  </dd>
                </div>
                <div><dt>Safety liabilities</dt><dd>{cl ? cl.safety_liability_count : 0}{cl?.is_cancer_driver ? ' (cancer driver)' : ''}</dd></div>
                <div><dt>Age-related diseases</dt><dd>{profile.age_diseases?.length ? `${profile.age_diseases.length} of 12 indications` : 'None'}</dd></div>
                <div><dt>ClinVar conditions</dt><dd>{cl?.clinvar_count ?? 0}</dd></div>
              </dl>
            </section>

            <section className="ov-card">
              <h2>Human organs &amp; mouse KO</h2>
              <dl className="ov-dl">
                <div>
                  <dt>GTEx breadth</dt>
                  <dd>{tex ? `${tex.breadth.charAt(0).toUpperCase() + tex.breadth.slice(1).replaceAll('_', ' ')} (${tex.expressed_organs}/10 organs)` : 'n/a'}</dd>
                </div>
                {sc && (
                  <div>
                    <dt>Single-cell (HPA)</dt>
                    <dd>
                      Tau {sc.tau.toFixed(2)} ({sc.top_cell_type ? `${sc.top_cell_type}` : sc.breadth.replaceAll('_', ' ')})
                    </dd>
                  </div>
                )}
                {pb && (
                  <div>
                    <dt>Blood plasma aging</dt>
                    <dd>
                      {pb.direction.replaceAll('_', ' ')}
                      {pb.organ_clock ? ` (${pb.organ_clock} clock)` : ''}
                      {pb.protage20 ? ', ProtAge20' : pb.protage ? ', ProtAge' : ''}
                    </dd>
                  </div>
                )}
                <div>
                  <dt>Mouse KO (non-human)</dt>
                  <dd>
                    {mko
                      ? `${mko.developmental_lethal ? 'Developmentally lethal' : 'Viable adult KO'}${mko.lifespan_extended ? ', extended lifespan' : mko.premature_aging_or_short_life ? ', premature aging' : ''}`
                      : 'No IMPC/MGI record'}
                  </dd>
                </div>
              </dl>
              {sortedOrgans.length > 0 && (
                <div className="organ-bars" aria-label="Top human GTEx aging organs">
                  {sortedOrgans.slice(0, 3).map(([organ, tpm]) => (
                    <div key={organ} className="organ-bar-row">
                      <span className="organ-name">{organ}</span>
                      <span className="organ-track"><span className="organ-fill" style={{ width: `${Math.min(100, Math.round((tpm / maxOrganTpm) * 100))}%` }} /></span>
                      <span className="organ-val">{tpm.toFixed(1)}</span>
                    </div>
                  ))}
                </div>
              )}
            </section>
          </div>
        )}

        {isGene && cg && (
          <section className="section-block" aria-label="Human causal aging genetics">
            <h2>Human causal aging genetics (CC BY 4.0)</h2>
            <p className="section-note">
              Strictly human genetic evidence separating causal aging drivers from adaptive shifts across Timmers 2020 (Nature Communications SMR-HEIDI), McCartney 2021 (Genome Biology epigenetic clocks) and Morseburg 2025 (npj Aging UK Biobank).
            </p>
            <div className="ov-card">
              <dl className="ov-dl">
                <div>
                  <dt>Evidence tier</dt>
                  <dd>
                    {cg.tier === 'causal_mr'
                      ? 'FDR-significant Mendelian randomization (SMR-HEIDI)'
                      : cg.tier === 'gwas_coloc'
                        ? 'Genome-wide significant aging clock GWAS / colocalization'
                        : 'Exploratory nominal UKB rare-variant ExWAS (not exome-wide Bonferroni significant)'}
                  </dd>
                </div>
                {cg.smr_direction && cg.smr_z != null && (
                  <div>
                    <dt>Multivariate longevity SMR (Timmers 2020)</dt>
                    <dd>
                      {cg.smr_mode} Z={cg.smr_z >= 0 ? '+' : ''}{cg.smr_z.toFixed(2)}
                      {cg.smr_fdr != null ? `, FDR=${cg.smr_fdr.toFixed(4)}` : ''}
                      {cg.heidi_p != null ? `, HEIDI P=${cg.heidi_p.toFixed(3)}` : ''}
                      {` (${cg.smr_direction === 'protective_higher_expr' ? 'higher expression protective' : 'higher expression damaging'})`}
                    </dd>
                  </div>
                )}
                {cg.age_shift_role && (
                  <div>
                    <dt>Age-related expression shift</dt>
                    <dd>
                      {cg.age_expr_dir?.replaceAll('_', ' ')} ({cg.age_shift_role === 'damaging_shift' ? 'damaging age shift: moves against survival' : 'adaptive / compensatory shift: moves toward survival'})
                    </dd>
                  </div>
                )}
                {cg.epigenetic_clocks.length > 0 && (
                  <div>
                    <dt>Epigenetic clock genetics (McCartney 2021)</dt>
                    <dd>
                      {cg.epigenetic_clocks.join(', ')}
                      {cg.epigenetic_best_p != null ? ` (MAGMA P=${cg.epigenetic_best_p.toExponential(1)})` : ''}
                      {cg.epigenetic_mqtl_pph4 != null ? ` (mQTL colocalization PP.H4=${cg.epigenetic_mqtl_pph4.toFixed(2)})` : ''}
                    </dd>
                  </div>
                )}
                {cg.proteomic_g2g_score != null && (
                  <div>
                    <dt>UKB proteomic-age G2G (Morseburg 2025)</dt>
                    <dd>
                      Rank {cg.proteomic_g2g_rank}, score {cg.proteomic_g2g_score.toFixed(2)}
                      {cg.proteomic_g2g_signal ? ` at ${cg.proteomic_g2g_signal}` : ''}
                      {cg.proteomic_g2g_qtl.length ? ` (${cg.proteomic_g2g_qtl.join(', ')})` : ''}
                    </dd>
                  </div>
                )}
                {cg.exwas_p != null && cg.exwas_beta != null && (
                  <div>
                    <dt>UKB rare-variant ExWAS (exploratory)</dt>
                    <dd>
                      {cg.exwas_mask}: beta={cg.exwas_beta >= 0 ? '+' : ''}{cg.exwas_beta.toFixed(2)} proteomic-age yr (nominal P={cg.exwas_p.toExponential(1)})
                    </dd>
                  </div>
                )}
              </dl>
            </div>
          </section>
        )}

        {ukb && (
          <section className="section-block">
            <h2>UK Biobank Pharma Proteomics (N=54,219, Sun 2023)</h2>
            <div className="ov-card">
              <dl className="ov-dl">
                {ukb.age_beta != null && ukb.age_log10p != null && (
                  <div>
                    <dt>Plasma chronological age slope</dt>
                    <dd>
                      beta={ukb.age_beta >= 0 ? '+' : ''}{ukb.age_beta.toFixed(4)} (-log10P={ukb.age_log10p.toFixed(1)})
                      {ukb.age_direction ? `, ${ukb.age_direction} with age` : ', non-significant at p < 1.7e-5'}
                    </dd>
                  </div>
                )}
                <div>
                  <dt>Primary cis-pQTL MR instrument</dt>
                  <dd>
                    {ukb.has_cis_pqtl
                      ? `${ukb.cis_pqtl_rsid ?? 'cis-pQTL variant'}${
                          ukb.cis_pqtl_beta != null ? ` (beta=${ukb.cis_pqtl_beta >= 0 ? '+' : ''}${ukb.cis_pqtl_beta.toFixed(4)}` : ' ('
                        }${ukb.cis_pqtl_log10p != null ? `, -log10P=${ukb.cis_pqtl_log10p.toFixed(1)}` : ''}${
                          ukb.cis_h2 != null ? `, cis h2=${ukb.cis_h2.toFixed(3)}` : ''
                        })`
                      : 'No genome-wide primary cis-pQTL (p < 1.7e-11)'}
                  </dd>
                </div>
                {ukb.gtex_coloc_count > 0 && ukb.gtex_coloc_max_pph4 != null && (
                  <div>
                    <dt>GTEx tissue eQTL colocalization</dt>
                    <dd>
                      {ukb.gtex_coloc_count} tissue(s), max PP.H4={ukb.gtex_coloc_max_pph4.toFixed(3)} ({ukb.gtex_coloc_concordant ?? 'colocalized'})
                      {ukb.gtex_coloc_tissues.length > 0 ? `: ${ukb.gtex_coloc_tissues.slice(0, 4).map(t => t.replaceAll('_', ' ')).join(', ')}` : ''}
                    </dd>
                  </div>
                )}
                <div>
                  <dt>Human Age*Sex dimorphic aging</dt>
                  <dd>
                    {ukb.sex_dimorphic && ukb.age_sex_beta != null && ukb.age_sex_log10p != null
                      ? `Significant (beta=${ukb.age_sex_beta >= 0 ? '+' : ''}${ukb.age_sex_beta.toFixed(4)}, -log10P=${ukb.age_sex_log10p.toFixed(1)})`
                      : 'Not significant at p < 1.7e-5'}
                  </dd>
                </div>
              </dl>
            </div>
          </section>
        )}

        {ps && (
          <section className="section-block">
            <h2>Empirical human CRISPRi Perturb-seq knockdown (Replogle 2022)</h2>
            <div className="ov-card">
              <dl className="ov-dl">
                <div>
                  <dt>Human cell lines</dt>
                  <dd>
                    {ps.cell_lines.join(', ')} (primary {ps.primary_cell_line}
                    {ps.has_rpe1_non_cancer ? ', diploid non-cancer' : ', cancer line'}, {ps.cells_filtered} cells
                    {ps.on_target_fold_expr != null ? `, on-target fold=${ps.on_target_fold_expr.toFixed(2)}` : ''})
                  </dd>
                </div>
                <div>
                  <dt>Transcriptome-wide shift</dt>
                  <dd>
                    {ps.de_gene_count.toLocaleString('en-US')} DE genes ({ps.aging_genes_shifted} HALO aging genes shifted |Z| &gt;= 0.5
                    {ps.energy_test_p != null ? `, energy test P=${ps.energy_test_p.toExponential(1)}` : ''})
                  </dd>
                </div>
                <div>
                  <dt>Empirical SenMayo SASP shift</dt>
                  <dd>{ps.senmayo_down} downregulated vs {ps.senmayo_up} upregulated upon knockdown</dd>
                </div>
                <div>
                  <dt>CellAge senescence shift</dt>
                  <dd>
                    Induces-senescence: {ps.cellage_induces_down} down / {ps.cellage_induces_up} up; Inhibits-senescence: {ps.cellage_inhibits_down} down / {ps.cellage_inhibits_up} up
                  </dd>
                </div>
                {ps.signor_tested > 0 && (
                  <div>
                    <dt>SIGNOR 1-hop directional concordance</dt>
                    <dd>
                      {ps.signor_concordant} / {ps.signor_tested} concordant ({Math.round((100 * ps.signor_concordant) / ps.signor_tested)}%, {ps.signor_discordant} discordant)
                    </dd>
                  </div>
                )}
                {ps.top_down_aging.length > 0 && (
                  <div>
                    <dt>Top downregulated aging genes</dt>
                    <dd>{ps.top_down_aging.map(h => `${h.symbol} (${h.z.toFixed(2)})`).join(', ')}</dd>
                  </div>
                )}
                {ps.top_up_aging.length > 0 && (
                  <div>
                    <dt>Top upregulated aging genes</dt>
                    <dd>{ps.top_up_aging.map(h => `${h.symbol} (+${h.z.toFixed(2)})`).join(', ')}</dd>
                  </div>
                )}
              </dl>
            </div>
          </section>
        )}

        <section className="section-block">
          <h2>Aging records ({aging.length})</h2>
          {!!effects.length && (
            <label className="evidence-filter">Filter aging records{' '}
              <select value={agingFilter} onChange={event => setAgingFilter(event.target.value)}>
                <option value="">All aging records</option>
                {aging.some(r => r.extraction_method === 'genage_release') && <option value="genage_release">GenAge catalogue</option>}
                {effects.map(effect => <option key={effect} value={effect}>{effect === 'Unclear' ? 'Unclear effect' : `${effect} senescence`}</option>)}
              </select>
            </label>
          )}
          {!aging.length && <p className="muted">No published aging records for this entity.</p>}
          {agingShown.map(r => (
            <article key={r.id} id={'record-' + r.id} tabIndex={-1} className="card aging-card">
              <p>
                <a href={entityPath(r.from)}>{detail.labels[r.from]}</a> {r.type.toLowerCase().replaceAll('_', ' ')}{' '}
                <a href={entityPath(r.to)}>{detail.labels[r.to]}</a>
              </p>
              <p className="muted">
                {r.curator_status === 'source_curated' ? 'Curated by the source database' : 'Approved in HALO'}
                {r.confidence != null && ', curator score ' + r.confidence}
              </p>
              <EvidenceList evidence={r.evidence} />
              <small>Record <code>{r.id}</code></small>
            </article>
          ))}
        </section>
      </>
    )}

    {isGene && tab === 'network' && (
      <>
        {causalTotal > 0 && (
          <section className="section-block">
            <h2>SIGNOR 4.0 directed causal signaling ({causalTotal})</h2>
            <p className="section-note">
              Curated signed causal signaling edges involving {entity.label}.{' '}
              {causal.outgoing.length > 0 && (
                <>
                  <a href={sitePath(`cascade/?gene=${encodeURIComponent(entity.label)}&action=inhibit`)}>Simulate inhibiting {entity.label}</a>
                  {' or '}
                  <a href={sitePath(`cascade/?gene=${encodeURIComponent(entity.label)}&action=activate`)}>activating {entity.label}</a>.
                </>
              )}
            </p>
            <div className="causal-columns">
              <div className="causal-box">
                <h3>{entity.label} regulates ({causal.outgoing.length})</h3>
                {causal.outgoing.length > 0 ? (
                  <ul className="causal-list">
                    {causal.outgoing.slice(0, 30).map(edge => (
                      <li key={`out-${edge.to_id}`}>
                        <span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span>
                        <a href={entityPath(edge.to_id)}><strong>{edge.to}</strong></a>
                        {(edge.mechanisms.length > 0 || edge.residues.length > 0) && (
                          <small>{[edge.mechanisms[0], edge.residues.slice(0, 2).join(', ')].filter(Boolean).join(' at ')}</small>
                        )}
                      </li>
                    ))}
                  </ul>
                ) : <p className="muted">No curated outgoing SIGNOR targets in HALO.</p>}
              </div>
              <div className="causal-box">
                <h3>Regulators of {entity.label} ({causal.incoming.length})</h3>
                {causal.incoming.length > 0 ? (
                  <ul className="causal-list">
                    {causal.incoming.slice(0, 30).map(edge => (
                      <li key={`in-${edge.from_id}`}>
                        <a href={entityPath(edge.from_id)}><strong>{edge.from}</strong></a>
                        <span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span>
                        <span>{entity.label}</span>
                        {(edge.mechanisms.length > 0 || edge.residues.length > 0) && (
                          <small>{[edge.mechanisms[0], edge.residues.slice(0, 2).join(', ')].filter(Boolean).join(' at ')}</small>
                        )}
                      </li>
                    ))}
                  </ul>
                ) : <p className="muted">No curated upstream SIGNOR regulators in HALO.</p>}
              </div>
            </div>
          </section>
        )}

        {chemicals.length > 0 && (
          <section className="section-block">
            <h2>Chemical modulators ({chemicals.length})</h2>
            <p className="section-note">
              Compounds modulating {entity.label} in SIGNOR 4.0. Any linked HAGR DrugAge lifespan results reflect non-human model organisms.
            </p>
            <div className="table-scroll">
              <table className="data-table" aria-label={`Chemical modulators of ${entity.label}`}>
                <thead>
                  <tr>
                    <th scope="col">Compound</th>
                    <th scope="col">Action</th>
                    <th scope="col">Mechanism / reference</th>
                    <th scope="col">DrugAge (non-human)</th>
                  </tr>
                </thead>
                <tbody>
                  {chemicals.map(chem => (
                    <tr key={`${chem.compound}-${chem.gene_id}`}>
                      <th scope="row">
                        <a href={sitePath(`cascade/?compound=${encodeURIComponent(chem.compound)}`)}>{chem.compound}</a>
                      </th>
                      <td><span className={`pol-tag pol-${chem.polarity}`}>{chem.polarity}</span></td>
                      <td>
                        {chem.mechanisms.join(', ') || 'Direct modulation'}
                        {chem.pmids[0] && (
                          <> (<a href={`https://pubmed.ncbi.nlm.nih.gov/${chem.pmids[0]}/`} target="_blank" rel="noreferrer">PMID {chem.pmids[0]}</a>)</>
                        )}
                      </td>
                      <td>
                        {chem.drugage
                          ? (
                            <>
                              {chem.drugage.significant_increases}/{chem.drugage.assays} lifespan-extending assays ({chem.drugage.species.slice(0, 3).join(', ')})
                              {chem.drugage.itp_verdict ? `; NIA ITP: ${chem.drugage.itp_verdict.replaceAll('_', ' ')}` : ''}
                            </>
                          )
                          : <span className="muted">Not in DrugAge</span>}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </section>
        )}

        <section id="physical-interactions" className="section-block">
          <h2>Physical interactions ({interactions.length})</h2>
          <p className="section-note">
            BioGRID records physical associations between gene products. The experimental method determines whether an observation shows binding, co-complex membership or another form of association.
          </p>
          {!!interactions.length ? (
            <>
              <label className="evidence-filter">Filter by partner gene{' '}
                <input type="search" value={partner} onChange={event => setPartner(event.target.value)} />
              </label>
              {!shownInteractions.length && <p className="muted">No matching partners.</p>}
              {shownInteractions.map(({ relation, other }) => (
                <InteractionRecords
                  key={relation.id}
                  relation={relation}
                  labels={detail.labels}
                  partnerId={other}
                  initialOpen={location.hash === '#record-' + relation.id}
                />
              ))}
            </>
          ) : <p className="muted">No BioGRID partners in this release.</p>}
        </section>
      </>
    )}

    {isGene && tab === 'clinical' && hasClinicalTab && (
      <>
        {cl && (
          <section className="section-block">
            <h2>Clinical drugs &amp; tractability (Open Targets 26.09)</h2>
            <p className="section-note">
              Target record{' '}
              <a href={`https://platform.opentargets.org/target/${cl.ensembl_id}`} target="_blank" rel="noreferrer">{cl.ensembl_id}</a>
              {' '}joining ChEMBL clinical trial precedence, non-oncology trial scope, chemical probes and safety flags.
            </p>
            <div className="overview-grid">
              <div className="ov-card">
                <h2>Drugs &amp; trial scope</h2>
                <dl className="ov-dl">
                  <div><dt>Max clinical stage</dt><dd>{cl.max_clinical_stage ? `${formatStage(cl.max_clinical_stage)} (${cl.clinical_drug_count} drugs)` : 'No clinical drug'}</dd></div>
                  {cl.indication_scope && (
                    <div>
                      <dt>Indication scope</dt>
                      <dd>{cl.indication_scope.replaceAll('_', ' ')} ({cl.non_oncology_drug_count ?? 0} non-onc, {cl.oncology_only_drug_count ?? 0} onc-only)</dd>
                    </div>
                  )}
                  {dm && (
                    <div>
                      <dt>Drug MoA polarity</dt>
                      <dd>
                        {dm.direction.replaceAll('_', ' ')} ({dm.inhibitor_count} inh, {dm.agonist_count} act)
                        {dm.plasma_alignment ? `; plasma: ${dm.plasma_alignment.replaceAll('_', ' ')}` : ''}
                        {dm.smr_alignment ? `; SMR: ${dm.smr_alignment.replaceAll('_', ' ')}` : ''}
                      </dd>
                    </div>
                  )}
                  <div><dt>Modalities</dt><dd>{modalities.length ? modalities.join(', ') : 'None flagged'}</dd></div>
                  {!!cl.hq_probes?.length && <div><dt>HQ chemical probes</dt><dd>{cl.hq_probes.join(', ')}</dd></div>}
                </dl>
                {cl.top_drugs.length > 0 && (
                  <div className="chip-list" aria-label="Top clinical drugs">
                    {cl.top_drugs.map(d => (
                      <a
                        key={d.id}
                        className="soft-chip"
                        href={sitePath(`organs/?view=balance&drug=${encodeURIComponent(d.name)}`)}
                        title="Open human translational drug scorecard"
                      >
                        {d.name} ({formatStage(d.stage)})
                      </a>
                    ))}
                  </div>
                )}
              </div>

              <div className="ov-card">
                <h2>Human safety &amp; constraint</h2>
                <dl className="ov-dl">
                  <div><dt>DepMap essentiality</dt><dd>{cl.is_essential === true ? 'Essential in human cells' : cl.is_essential === false ? 'Non-essential' : 'Not assessed'}</dd></div>
                  <div><dt>gnomAD LOEUF</dt><dd>{cl.gnomad_loeuf != null ? cl.gnomad_loeuf.toFixed(3) : 'n/a'}</dd></div>
                  <div><dt>Cancer driver flag</dt><dd>{cl.is_cancer_driver ? 'Flagged human cancer driver' : 'Not flagged'}</dd></div>
                  <div><dt>Safety liabilities</dt><dd>{cl.safety_liability_count}</dd></div>
                </dl>
                {cl.safety_events.length > 0 && (
                  <div className="chip-list" aria-label="Safety events">
                    {cl.safety_events.map(ev => <span key={ev} className="soft-chip">{ev}</span>)}
                  </div>
                )}
              </div>
            </div>

            {cl.clinvar_diseases.length > 0 && (
              <div className="ov-card">
                <h2>ClinVar human Mendelian conditions ({cl.clinvar_count})</h2>
                <div className="chip-list">
                  {cl.clinvar_diseases.map(cond => <span key={cond} className="soft-chip">{cond}</span>)}
                </div>
              </div>
            )}
          </section>
        )}

        {st && (
          <section className="section-block" aria-label="3D structural druggability">
            <h2>3D structural druggability (UniProtKB + AlphaFold DB v6, CC BY 4.0)</h2>
            <p className="section-note">
              Reviewed human Swiss-Prot accession{' '}
              <a href={`https://www.uniprot.org/uniprotkb/${st.uniprot_id}`} target="_blank" rel="noreferrer">{st.uniprot_id}</a>
              {' '}and 3D predicted structure{' '}
              <a href={`https://alphafold.ebi.ac.uk/entry/${st.uniprot_id}`} target="_blank" rel="noreferrer">{st.alphafold_id ?? `AF-${st.uniprot_id}-F1`}</a>.
            </p>
            <div className="ov-card">
              <dl className="ov-dl">
                <div><dt>Structural order class</dt><dd>{st.structural_class.replaceAll('_', ' ')}</dd></div>
                <div><dt>Protein family</dt><dd>{st.protein_class.replaceAll('_', ' ')} ({st.protein_length} aa)</dd></div>
                {st.mean_plddt != null && (
                  <div><dt>AlphaFold v{st.alphafold_version ?? 6} mean pLDDT</dt><dd>{st.mean_plddt.toFixed(1)} / 100</dd></div>
                )}
                {st.disordered_pct != null && (
                  <div><dt>Intrinsically disordered (pLDDT &lt; 50)</dt><dd>{(st.disordered_pct * 100).toFixed(1)}%</dd></div>
                )}
                <div><dt>Experimental PDB structures</dt><dd>{st.pdb_count}</dd></div>
              </dl>
            </div>
          </section>
        )}

        {ct && (
          <section className="section-block" aria-label="ClinicalTrials.gov aging trial outcomes">
            <h2>Aging and age-disease clinical trials (ClinicalTrials.gov)</h2>
            <p className="section-note">
              {ct.total_trials} verified interventional {ct.total_trials === 1 ? 'trial' : 'trials'} across {ct.matched_drugs.join(', ')}:{' '}
              {ct.aging_specific_trials} direct aging/frailty/older-adult, {ct.active_trials} active/recruiting, {ct.completed_trials} completed, {ct.stopped_trials} terminated/withdrawn
              {ct.safety_stopped > 0 ? ` (${ct.safety_stopped} safety/toxicity)` : ''}
              {ct.efficacy_stopped > 0 ? ` (${ct.efficacy_stopped} lack of efficacy)` : ''}.
            </p>
            {ct.why_stopped_samples.length > 0 && (
              <div className="ov-card" style={{ marginBottom: 14 }}>
                <h2>Reported stop reasons (whyStopped)</h2>
                <ul className="causal-list">
                  {ct.why_stopped_samples.map(w => (
                    <li key={`${w.nct}-${w.drug}`}>
                      <span className={`pol-tag ${w.category === 'safety_toxicity' || w.category === 'lack_of_efficacy' ? 'pol-inhibits' : 'pol-mixed'}`}>
                        {w.category.replaceAll('_', ' ')}
                      </span>
                      <a href={`https://clinicaltrials.gov/study/${w.nct}`} target="_blank" rel="noreferrer"><strong>{w.nct}</strong></a>
                      <span>({w.drug}): {w.reason}</span>
                    </li>
                  ))}
                </ul>
              </div>
            )}
            {ct.sample_ncts.length > 0 && (
              <div className="table-scroll">
                <table className="data-table" aria-label={`ClinicalTrials.gov studies for ${entity.label}`}>
                  <thead>
                    <tr>
                      <th scope="col">NCT ID</th>
                      <th scope="col">Drug</th>
                      <th scope="col">Scope</th>
                      <th scope="col">Phase</th>
                      <th scope="col">Status</th>
                      <th scope="col">Trial title</th>
                    </tr>
                  </thead>
                  <tbody>
                    {ct.sample_ncts.map(s => (
                      <tr key={`${s.nct}-${s.drug}`}>
                        <th scope="row">
                          <a href={`https://clinicaltrials.gov/study/${s.nct}`} target="_blank" rel="noreferrer">{s.nct}</a>
                        </th>
                        <td>{s.drug}</td>
                        <td>{s.scope === 'AGING' ? 'Direct aging' : 'Age disease'}</td>
                        <td>{formatStage(s.phase) || s.phase}</td>
                        <td>{s.status.replaceAll('_', ' ').toLowerCase()}</td>
                        <td>{s.title}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            )}
          </section>
        )}

        {(profile?.age_diseases?.length ?? 0) > 0 && (
          <section className="section-block">
            <h2>Age-related disease proxies ({profile!.age_diseases!.length} of 12)</h2>
            <p className="section-note">Open Targets 26.09 human genetic and clinical trial association scores for 12 canonical late-life indications.</p>
            <div className="table-scroll">
              <table className="data-table" aria-label={`Age-related disease associations for ${entity.label}`}>
                <thead>
                  <tr>
                    <th scope="col">Disease</th>
                    <th scope="col">Human genetics score</th>
                    <th scope="col">Clinical trial score</th>
                  </tr>
                </thead>
                <tbody>
                  {profile!.age_diseases!.map(d => (
                    <tr key={d.id}>
                      <th scope="row"><a href={sitePath(`targets/?disease=${encodeURIComponent(d.id)}`)}>{d.name}</a></th>
                      <td>{d.g != null ? d.g.toFixed(3) : <span className="muted">None</span>}</td>
                      <td>{d.c != null ? d.c.toFixed(3) : <span className="muted">None</span>}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </section>
        )}
      </>
    )}

    {isGene && tab === 'expression' && hasExpressionTab && (
      <>
        {tex && (
          <section className="section-block">
            <h2>Human organ expression across 10 aging tissues (GTEx)</h2>
            <p className="section-note">
              Breadth: <strong>{tex.breadth.replaceAll('_', ' ')}</strong> ({tex.expressed_organs} of 10 aging organs &gt;= 1 TPM)
              {tex.top_organ ? `, highest in ${tex.top_organ} (${tex.top_organ_tpm.toFixed(1)} median TPM).` : '.'}
              {cl?.subcellular_locations?.length ? ` Subcellular localization: ${cl.subcellular_locations.join(', ')}.` : ''}
            </p>
            <div className="ov-card">
              <div className="organ-bars" aria-label="Human GTEx median TPM across 10 aging organs">
                {sortedOrgans.map(([organ, tpm]) => (
                  <div key={organ} className="organ-bar-row">
                    <span className="organ-name">{organ}</span>
                    <span className="organ-track">
                      <span className="organ-fill" style={{ width: `${Math.min(100, Math.round((tpm / maxOrganTpm) * 100))}%` }} />
                    </span>
                    <span className="organ-val">{tpm.toFixed(1)}</span>
                  </div>
                ))}
              </div>
            </div>
          </section>
        )}

        {sc && (
          <section className="section-block" aria-label="Human single-cell expression across 155 cell types">
            <h2>Human single-cell cell-type expression (HPA 26.0, CC BY 4.0)</h2>
            <p className="section-note">
              Specificity: <strong>{sc.breadth.replaceAll('_', ' ')}</strong> (Tau {sc.tau.toFixed(3)}, detected &gt;= 5 nCPM in {sc.detected_cell_types} of {sc.total_cell_types} primary human cell types; dominant lineage: {sc.dominant_lineage.replaceAll('_', ' ')}).
            </p>
            <div className="overview-grid">
              <div className="ov-card">
                <h2>Top 5 expressing primary human cell types (nCPM)</h2>
                <div className="organ-bars">
                  {sc.top_cells.map(item => (
                    <div key={item.cell} className="cell-bar-row">
                      <span className="cell-name" title={item.cell}>{item.cell}</span>
                      <span className="organ-track">
                        <span className="organ-fill" style={{ width: `${Math.min(100, Math.round((item.ncpm / Math.max(1, sc.top_ncpm)) * 100))}%` }} />
                      </span>
                      <span className="organ-val">{item.ncpm.toFixed(1)}</span>
                    </div>
                  ))}
                </div>
              </div>
              <div className="ov-card">
                <h2>10 canonical aging cell types (nCPM)</h2>
                <div className="organ-bars">
                  {Object.entries(sc.cells)
                    .sort((a, b) => b[1] - a[1])
                    .map(([cell, val]) => {
                      const peak = Math.max(1, ...Object.values(sc.cells));
                      return (
                        <div key={cell} className="cell-bar-row">
                          <span className="cell-name">{cell.replaceAll('_', ' ')}</span>
                          <span className="organ-track">
                            <span className="organ-fill" style={{ width: `${Math.min(100, Math.round((val / peak) * 100))}%` }} />
                          </span>
                          <span className="organ-val">{val.toFixed(1)}</span>
                        </div>
                      );
                    })}
                </div>
              </div>
            </div>
          </section>
        )}

        {pb && (
          <section className="section-block">
            <h2>Circulating human plasma aging biomarker</h2>
            <p className="section-note">
              Quantified in adult human blood plasma (Oh et al. 2023 Nature, N=3,774 healthy humans, CC BY 4.0{pb.protage ? '; cross-validated in Argentieri et al. 2024 UK Biobank ProtAge, N=45,441, CC BY 4.0' : ''}).
            </p>
            <div className="ov-card">
              <dl className="ov-dl">
                <div><dt>Age trajectory in blood</dt><dd>{pb.direction.replaceAll('_', ' ')}</dd></div>
                {pb.age_beta != null && pb.age_qval != null && (
                  <div><dt>Healthy human aging slope</dt><dd>beta {pb.age_beta >= 0 ? '+' : ''}{pb.age_beta.toFixed(5)}, q={pb.age_qval.toExponential(2)}</dd></div>
                )}
                {pb.organ_clock && (
                  <div><dt>Organ plasma clock</dt><dd>{pb.organ_clock}{pb.organ_clock_coef != null ? ` (weight ${pb.organ_clock_coef >= 0 ? '+' : ''}${pb.organ_clock_coef.toFixed(3)})` : ''}</dd></div>
                )}
                {pb.protage && (
                  <div><dt>UK Biobank ProtAge</dt><dd>{pb.protage20 ? 'ProtAge20 core mortality clock protein' : 'ProtAge 204-protein mortality clock'}</dd></div>
                )}
              </dl>
            </div>
          </section>
        )}

        {tx && (
          <section className="section-block" aria-label="Human chronological aging transcriptomics">
            <h2>Human chronological aging transcriptomics (Peters 2015 + Yamamoto 2022, CC BY 4.0)</h2>
            <p className="section-note">
              Human mRNA aging evidence combining whole-blood meta-analysis (N=14,983) plus brain and immune-subset replication (Peters et al. 2015, Nature Communications) with GTEx V8 27-tissue age variance explained and heteroscedasticity (Yamamoto et al. 2022, Nature Communications).
            </p>
            {tx.plasma_mrna_concordance === 'discordant' && pb && (
              <p className="model-banner">
                Compartment divergence: blood mRNA ({tx.blood_direction?.replaceAll('_', ' ')}, Z={tx.blood_meta_z != null ? `${tx.blood_meta_z >= 0 ? '+' : ''}${tx.blood_meta_z.toFixed(2)}` : 'n/a'}) and circulating plasma protein ({pb.direction.replaceAll('_', ' ')}) move in opposite directions with human age. Do not use whole-blood mRNA as a proxy for plasma protein pharmacodynamics for {entity.label}.
              </p>
            )}
            <div className="overview-grid">
              <div className="ov-card">
                <h2>Whole blood, brain &amp; immune subsets (Peters 2015)</h2>
                <dl className="ov-dl">
                  <div>
                    <dt>Whole-blood mRNA (N=14,983)</dt>
                    <dd>
                      {tx.blood_direction && tx.blood_meta_z != null
                        ? `${tx.blood_direction.replaceAll('_', ' ')} (meta-Z ${tx.blood_meta_z >= 0 ? '+' : ''}${tx.blood_meta_z.toFixed(2)}${tx.blood_meta_p != null ? `, p=${tx.blood_meta_p.toExponential(1)}` : ''})`
                        : 'Not Bonferroni-replicated in whole blood'}
                    </dd>
                  </div>
                  {tx.brain_regions.length > 0 && (
                    <div><dt>Human brain aging</dt><dd>{tx.brain_regions.join(', ')}</dd></div>
                  )}
                  {tx.immune_subsets.length > 0 && (
                    <div><dt>Immune subset replication</dt><dd>{tx.immune_subsets.join(', ')}</dd></div>
                  )}
                  {tx.plasma_mrna_concordance && (
                    <div>
                      <dt>mRNA vs plasma concordance</dt>
                      <dd>{tx.plasma_mrna_concordance.replaceAll('_', ' ')}</dd>
                    </div>
                  )}
                  {tx.age_heteroscedasticity && (
                    <div><dt>Age heteroscedasticity</dt><dd>Variance shifts with age in {tx.het_tissues.join(', ')}</dd></div>
                  )}
                </dl>
              </div>
              {tx.gtex_top_tissues.length > 0 && (
                <div className="ov-card">
                  <h2>GTEx V8 tissue age variance R2 ({tx.gtex_age_tissue_count} {tx.gtex_age_tissue_count === 1 ? 'tissue' : 'tissues'})</h2>
                  <div className="organ-bars">
                    {tx.gtex_top_tissues.map(item => (
                      <div key={item.tissue} className="cell-bar-row">
                        <span className="cell-name" title={item.tissue}>{item.tissue}</span>
                        <span className="organ-track">
                          <span className="organ-fill" style={{ width: `${Math.min(100, Math.round((item.age_r2 / Math.max(0.05, tx.gtex_max_age_r2 ?? 0.5)) * 100))}%` }} />
                        </span>
                        <span className="organ-val">{item.age_r2.toFixed(3)}</span>
                      </div>
                    ))}
                  </div>
                </div>
              )}
            </div>
          </section>
        )}

        {ep && (
          <section className="section-block" aria-label="Human DNA methylation aging and epigenetic clocks">
            <h2>Human DNA methylation aging &amp; mortality CpGs (Bernabeu 2023 + Horvath 2013, CC BY)</h2>
            <p className="section-note">
              Epigenome-wide significant (p &lt; 3.6e-8) chronological age, non-linear CpG^2 drift, relatedness-adjusted all-cause mortality probes (Generation Scotland N=18,413, CC BY 4.0) and Horvath 2013 353-CpG pan-tissue clock coefficients (CC BY 2.0).
            </p>
            <div className="ov-card">
              <dl className="ov-dl">
                <div><dt>Epigenetic evidence tier</dt><dd>{ep.tier.replaceAll('_', ' ')}</dd></div>
                {ep.mortality_cpgs > 0 && (
                  <div>
                    <dt>All-cause mortality EWAS (coxme)</dt>
                    <dd>{ep.mortality_cpgs} significant {ep.mortality_cpgs === 1 ? 'CpG' : 'CpGs'} (top {ep.top_mortality_cpg})</dd>
                  </div>
                )}
                {ep.horvath_cpgs.length > 0 && (
                  <div>
                    <dt>Horvath 2013 pan-tissue clock</dt>
                    <dd>{ep.horvath_cpgs.map(h => `${h.cpg} (coef ${h.coef >= 0 ? '+' : ''}${h.coef.toFixed(4)})`).join(', ')}</dd>
                  </div>
                )}
                {ep.cage_clock_count > 0 && (
                  <div>
                    <dt>Bernabeu cAge clock</dt>
                    <dd>{ep.cage_clock_count} weighted {ep.cage_clock_count === 1 ? 'CpG' : 'CpGs'} ({ep.cage_clock_cpgs.join(', ')})</dd>
                  </div>
                )}
                {ep.linear_age_cpgs > 0 && (
                  <div>
                    <dt>Linear age EWAS (N=18,413)</dt>
                    <dd>{ep.linear_age_cpgs} {ep.linear_age_cpgs === 1 ? 'CpG' : 'CpGs'} ({ep.linear_direction}, top {ep.top_linear_cpg})</dd>
                  </div>
                )}
                {ep.nonlinear_age_cpgs > 0 && (
                  <div>
                    <dt>Non-linear CpG^2 age EWAS</dt>
                    <dd>{ep.nonlinear_age_cpgs} {ep.nonlinear_age_cpgs === 1 ? 'CpG' : 'CpGs'} (top {ep.top_nonlinear_cpg})</dd>
                  </div>
                )}
              </dl>
            </div>
          </section>
        )}

        {mko && (
          <section className="section-block">
            <h2>Mammalian mouse knockout model (IMPC / MGI)</h2>
            <p className="model-banner">
              Non-human model-organism evidence (Mus musculus). Keep mouse knockout viability and lifespan effects separate from human clinical genetics.
            </p>
            <div className="ov-card">
              <dl className="ov-dl">
                <div><dt>Viability</dt><dd>{mko.developmental_lethal ? 'Developmentally lethal (preweaning/embryonic)' : 'Viable adult knockout'}</dd></div>
                <div>
                  <dt>Aging &amp; lifespan phenotype</dt>
                  <dd>
                    {mko.lifespan_extended
                      ? 'Extended lifespan recorded'
                      : mko.premature_aging_or_short_life
                        ? 'Premature aging or shortened lifespan recorded'
                        : mko.has_mortality_aging
                          ? 'Mortality/aging phenotype recorded'
                          : 'No lifespan phenotype recorded'}
                  </dd>
                </div>
                <div><dt>Recorded phenotypes</dt><dd>{mko.phenotype_count} terms across {mko.model_count} mouse models</dd></div>
                {cl?.mouse_ortholog_pct != null && <div><dt>Mouse ortholog sequence identity</dt><dd>{cl.mouse_ortholog_pct}%</dd></div>}
                {mko.organ_systems.length > 0 && <div><dt>Affected organ systems</dt><dd>{mko.organ_systems.join(', ')}</dd></div>}
              </dl>
              {mko.top_phenotypes.length > 0 && (
                <div className="chip-list" aria-label="Mouse knockout phenotypes">
                  {mko.top_phenotypes.map(ph => <span key={ph} className="soft-chip">{ph}</span>)}
                </div>
              )}
            </div>
          </section>
        )}

        {gd && (
          <section className="section-block" aria-label="Dietary restriction orthologs">
            <h2>Dietary restriction orthologs (HAGR GenDR Build 4)</h2>
            <p className="model-banner">
              Non-human evolutionary dietary restriction genetic manipulation orthologs (CC BY 3.0). Kept separate from human clinical genetics.
            </p>
            <div className="ov-card">
              <dl className="ov-dl">
                <div><dt>Model organisms ({gd.species_count})</dt><dd>{gd.species.join(', ')}</dd></div>
                <div><dt>Manipulation orthologs ({gd.record_count})</dt><dd>{gd.model_genes.join(', ')}</dd></div>
              </dl>
            </div>
          </section>
        )}
      </>
    )}

    {isGene && tab === 'stress' && (
      <div id="risk-check" className="stress-panel">
        {!cross ? (
          <p role="status">Loading target risk check...</p>
        ) : !stressResult ? (
          <p role="alert">Risk check profile unavailable for this gene.</p>
        ) : (
          <>
            <div className="stress-header">
              <div className="stress-toggle" role="group" aria-label="Perturbation direction">
                <button
                  type="button"
                  aria-pressed={stressAction === 'inhibit'}
                  onClick={() => setStressAction('inhibit')}
                >
                  Inhibit {stressResult.gene}
                </button>
                <button
                  type="button"
                  aria-pressed={stressAction === 'activate'}
                  onClick={() => setStressAction('activate')}
                >
                  Activate {stressResult.gene}
                </button>
              </div>
              <div className="stress-verdict-row">
                <span className={`st-verdict st-verdict-${stressResult.verdict}`}>
                  {stressVerdictLabels[stressResult.verdict]}
                </span>
                <span className="stress-counts">
                  {stressResult.counts.pass} pass, {stressResult.counts.caution} caution, {stressResult.counts.fail} fail, {stressResult.counts.unknown} unmeasured
                </span>
              </div>
              <p className="stress-summary-text">{stressResult.summary}</p>
            </div>

            <section className="section-block" aria-labelledby="stress-checks-heading">
              <h2 id="stress-checks-heading">10-point target risk check</h2>
              <p className="section-note">
                Checks 10 ways inhibiting or activating this gene could fail in humans across genetics, existing drugs, clinical trial stops, single-cell toxicity, 3D protein order, blood biomarkers and signaling feedback.
              </p>
              <div className="table-scroll">
                <table className="data-table stress-table" aria-label="10-point target risk check">
                  <thead>
                    <tr>
                      <th scope="col">Check</th>
                      <th scope="col">Status</th>
                      <th scope="col">Finding</th>
                    </tr>
                  </thead>
                  <tbody>
                    {stressResult.checks.map(chk => (
                      <tr key={chk.id}>
                        <th scope="row">{chk.label}</th>
                        <td>
                          <span className={`st-pill st-pill-${chk.status}`}>
                            {chk.status === 'unknown' ? 'Unmeasured' : chk.status}
                          </span>
                        </td>
                        <td>
                          <strong>{chk.headline}</strong>
                          <small className="stress-detail">{chk.detail}</small>
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </section>

            <section className="section-block" aria-labelledby="blueprint-heading">
              <div className="blueprint-head">
                <h2 id="blueprint-heading">Wet-Lab &amp; Phase 1/2 Trial Blueprint</h2>
                <a
                  className="blueprint-sim-link"
                  href={sitePath(`cascade/?gene=${encodeURIComponent(stressResult.gene)}&action=${stressAction}`)}
                >
                  Simulate in Signaling
                </a>
              </div>
              {(() => {
                const bp = stressResult.blueprint;
                const notes: { key: string; label: string; linkToDna?: boolean; text: string; caution?: boolean }[] = [];
                if (bp.compartment_warning) notes.push({ key: 'comp', label: 'Compartment PD warning', text: bp.compartment_warning, caution: true });
                if (bp.empirical_crispri?.sasp_induction_caution) {
                  notes.push({
                    key: 'crispri',
                    label: `Empirical CRISPRi SASP caution (${bp.empirical_crispri.primary_cell_line})`,
                    text: `Knocking down ${stressResult.gene} in Replogle 2022 Perturb-seq empirically upregulated ${bp.empirical_crispri.senmayo_up} SenMayo SASP genes vs ${bp.empirical_crispri.senmayo_down} downregulated. Verify senomorphic vs stress-inducing dosing in vitro.`,
                    caution: true,
                  });
                }
                if (bp.chip_note) notes.push({ key: 'chip', label: 'Clonal hematopoiesis (CHIP, Kar 2022 N=200,453)', text: bp.chip_note, caution: true });
                if (bp.sex_dimorphic_note) notes.push({ key: 'sex', label: 'Human sex-dimorphism stratification', text: bp.sex_dimorphic_note });
                if (bp.cross_organ_discordance_note) notes.push({ key: 'org', label: 'Cross-organ aging discordance (GTEx v8)', text: bp.cross_organ_discordance_note });
                if (bp.human_intervention_note) notes.push({ key: 'int', label: 'Human interventional benchmarks (MetaMEx 2020 & Gill 2022)', text: bp.human_intervention_note });
                if (bp.senepy_note) notes.push({ key: 'senepy', label: 'In-vivo human single-cell senescence (SenePy 2025)', text: bp.senepy_note });
                if (bp.sc_immune_clock_note) notes.push({ key: 'imm', label: 'Single-cell human immune aging clock (Li 2025 Nature Aging)', text: bp.sc_immune_clock_note });
                if (bp.aging_wave_note) notes.push({ key: 'wave', label: 'Nonlinear aging wave timing (Shen 2024 Nature Aging)', text: bp.aging_wave_note });
                if (bp.centenarian_note) notes.push({ key: 'cent', label: 'Human centenarian plasma proteome (SWISS100 / Delhaes 2026)', text: bp.centenarian_note });
                if (bp.multi_ancestry_clock_note) notes.push({ key: 'wang', label: 'Multi-ancestry organ plasma clock (Wang 2026 N=48,393)', text: bp.multi_ancestry_clock_note });
                if (bp.telomere_note) notes.push({ key: 'telo', label: 'Telomere length genetics & cancer/CAD pleiotropy (Codd 2021 N=472,174)', text: bp.telomere_note });
                if (bp.muscle_sc_note) notes.push({ key: 'musc', label: 'Human skeletal muscle single-cell aging (Kedlian 2024)', text: bp.muscle_sc_note });
                if (bp.sasp_secretome_note) notes.push({ key: 'sasp', label: 'Secreted SASP proteome (Basisty 2020 CC0)', text: bp.sasp_secretome_note });
                if (bp.brain_seaad_note) notes.push({ key: 'seaad', label: 'Aged-brain vulnerable neurons (SEA-AD 2024)', text: bp.brain_seaad_note });
                if (bp.organ_sc_note) notes.push({ key: 'orgsc', label: 'Single-cell organ aging (Read / Whytock / Sole-Boldo)', text: bp.organ_sc_note });
                if (bp.dna_genome_note) notes.push({ key: 'dna', label: 'DNA & gene therapy profile', linkToDna: true, text: bp.dna_genome_note });
                if (notes.length === 0) return null;
                return (
                  <div className="blueprint-notes" role="note" aria-label="Human aging and genome context">
                    <p className="blueprint-notes-heading">Human &amp; genome context ({notes.length})</p>
                    <ul className="blueprint-notes-list">
                      {notes.map(n => (
                        <li key={n.key} className={n.caution ? 'is-caution' : undefined}>
                          <strong>
                            {n.label}
                            {n.linkToDna && <> (<a href={sitePath('dna/')}>DNA Workbench</a>)</>}
                            :
                          </strong>{' '}
                          {n.text}
                        </li>
                      ))}
                    </ul>
                  </div>
                );
              })()}
              <div className="overview-grid">
                <div className="ov-card">
                  <h3>Drugs, probes &amp; assay cell types</h3>
                  <dl className="ov-dl">
                    <div>
                      <dt>Repurposable non-oncology drugs</dt>
                      <dd>
                        {stressResult.blueprint.recommended_repurposing_drugs.length > 0
                          ? stressResult.blueprint.recommended_repurposing_drugs.map((d, idx) => (
                            <span key={d.compound}>
                              {idx > 0 && ', '}
                              <a href={sitePath(`cascade/?compound=${encodeURIComponent(d.compound)}`)}>{d.compound}</a>{' ('}<a href={sitePath(`organs/?view=balance&drug=${encodeURIComponent(d.compound)}`)}>Scorecard</a>{', '}{formatStage(d.max_stage)}{')'}
                            </span>
                          ))
                          : 'None matching direction in ChEMBL'}
                      </dd>
                    </div>
                    <div>
                      <dt>Selective wet-lab probes</dt>
                      <dd>
                        {stressResult.blueprint.wet_lab_chemical_probes.length > 0
                          ? stressResult.blueprint.wet_lab_chemical_probes.join(', ')
                          : 'None listed in Chemical Probes Portal'}
                      </dd>
                    </div>
                    <div>
                      <dt>Primary assay cell types (HPA 26.0)</dt>
                      <dd>
                        {stressResult.blueprint.primary_assay_cell_types.length > 0
                          ? stressResult.blueprint.primary_assay_cell_types.map(c => `${c.cell} (${c.ncpm.toFixed(1)} nCPM)`).join(', ')
                          : 'Not mapped'}
                      </dd>
                    </div>
                    <div>
                      <dt>Toxicity cells to monitor (&gt;= 15 nCPM)</dt>
                      <dd>
                        {stressResult.blueprint.toxicity_monitor_cells.length > 0
                          ? stressResult.blueprint.toxicity_monitor_cells.map(c => `${c.label} (${c.ncpm.toFixed(1)} nCPM)`).join(', ')
                          : 'None >= 15 nCPM across critical cell types'}
                      </dd>
                    </div>
                  </dl>
                </div>

                <div className="ov-card">
                  <h3>Human PD readouts &amp; preclinical strategy</h3>
                  <dl className="ov-dl">
                    <div>
                      <dt>Direct human plasma protein</dt>
                      <dd>
                        {stressResult.blueprint.human_pd_biomarkers.direct_plasma
                          ? `${stressResult.blueprint.human_pd_biomarkers.direct_plasma.direction.replaceAll('_', ' ')}${
                              stressResult.blueprint.human_pd_biomarkers.direct_plasma.organ_clock
                                ? ` (${stressResult.blueprint.human_pd_biomarkers.direct_plasma.organ_clock} clock)`
                                : ''
                            }${stressResult.blueprint.human_pd_biomarkers.direct_plasma.protage ? ', UKB ProtAge' : ''}`
                          : 'Not in plasma panel'}
                      </dd>
                    </div>
                    <div>
                      <dt>Direct DNAm mortality &amp; clocks</dt>
                      <dd>
                        {stressResult.blueprint.human_pd_biomarkers.direct_dnam_mortality_cpgs} mortality CpG(s), {stressResult.blueprint.human_pd_biomarkers.direct_dnam_clocks.horvath_cpgs} Horvath, {stressResult.blueprint.human_pd_biomarkers.direct_dnam_clocks.cage_clock_count} cAge
                      </dd>
                    </div>
                    <div>
                      <dt>Downstream counter-aging plasma PD</dt>
                      <dd>
                        {stressResult.blueprint.human_pd_biomarkers.downstream_counter_aging_plasma.length > 0
                          ? stressResult.blueprint.human_pd_biomarkers.downstream_counter_aging_plasma
                              .map(p => `${p.symbol} (${p.predicted_state === 'decreased' ? 'down' : 'up'})`)
                              .join(', ')
                          : 'None reached in 2-hop cascade'}
                      </dd>
                    </div>
                    <div>
                      <dt>SIGNOR negative rebound loops</dt>
                      <dd>{stressResult.blueprint.rebound_loop_count}</dd>
                    </div>
                    {stressResult.blueprint.ukb_cis_pqtl_instrument && (
                      <div>
                        <dt>UKB-PPP cis-pQTL MR instrument</dt>
                        <dd>{stressResult.blueprint.ukb_cis_pqtl_instrument}</dd>
                      </div>
                    )}
                    {stressResult.blueprint.empirical_crispri && (
                      <div>
                        <dt>Empirical CRISPRi knockdown ({stressResult.blueprint.empirical_crispri.primary_cell_line})</dt>
                        <dd>
                          {stressResult.blueprint.empirical_crispri.de_gene_count} DE genes, {stressResult.blueprint.empirical_crispri.aging_genes_shifted} aging genes shifted, SASP {stressResult.blueprint.empirical_crispri.senmayo_down} down / {stressResult.blueprint.empirical_crispri.senmayo_up} up
                          {stressResult.blueprint.empirical_crispri.signor_tested > 0
                            ? `, SIGNOR ${stressResult.blueprint.empirical_crispri.signor_concordant}/${stressResult.blueprint.empirical_crispri.signor_tested} concordant`
                            : ''}
                        </dd>
                      </div>
                    )}
                    <div>
                      <dt>Mouse model strategy (non-human)</dt>
                      <dd>{stressResult.blueprint.preclinical_mouse_strategy}</dd>
                    </div>
                  </dl>
                </div>
              </div>
            </section>
          </>
        )}
      </div>
    )}
  </>;
}
