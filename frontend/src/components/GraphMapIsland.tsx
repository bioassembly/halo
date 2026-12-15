import { useEffect, useMemo, useRef, useState } from 'react';
import { api, type CrossSourceIndex, type Evidence, type GeneProfile } from '../lib/api';
import { assayMethods, assaysByPaper, countLabel } from '../lib/assays';
import { buildTargetDossierMarkdown } from '../lib/dossier';
import { downloadText } from '../lib/download';
import { readShortlist, subscribeShortlist, toggleShortlistGene } from '../lib/shortlist';
import {
  atlasFigure,
  enrichConnections,
  indexGraph,
  interactionDetailText,
  layerConnections,
  matchesConnection,
  matchesInteractionFilter,
  relationLabel,
} from '../lib/graphLayout';
import type { ConnectionDetail, GraphIndex, InteractionFilter, Layer, MapLink, View } from '../lib/graphLayout';
import { entityPath, genePairPath, sitePath } from '../lib/site';
import pathways from '../data/pathways.json';
import { pathwayById } from '../lib/atlasPathways';
import GeneNetwork from './GeneNetwork';
import GeneConnectionsFigure from './GeneConnectionsFigure';
import PathwayMemberships from './PathwayMemberships';
import GeneReactionLink from './GeneReactionLink';
import CellAgeObservations from './CellAgeObservations';
import PathwayFigure from './PathwayFigure';

const validInteractions = new Set<InteractionFilter>([
  '', 'inhibits-edge', 'activates-edge', 'shared-reaction', 'biochemical', 'direct', 'complex', 'opposing', 'induces', 'inhibits', 'genage-only',
]);

function partnerEffectBadge(profile?: GeneProfile) {
  if (!profile) return '';
  if (profile.cellage_effect === 'Induces') return 'induces senescence';
  if (profile.cellage_effect === 'Inhibits') return 'inhibits senescence';
  if (profile.cellage_effect) return 'unclear senescence effect';
  if (profile.genage_basis) return 'GenAge only';
  return '';
}

export default function GraphMapIsland() {
  const model = useRef<GraphIndex>();
  const [data, setData] = useState<GraphIndex>();
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [error, setError] = useState('');
  const [query, setQuery] = useState('');
  const [showMatches, setShowMatches] = useState(false);
  const [view, setView] = useState<View>({ layer: 'overview' });
  const currentView = useRef<View>({ layer: 'overview' });
  const queryInput = useRef<HTMLInputElement>(null);
  const heading = useRef<HTMLHeadingElement>(null);
  const returnTarget = useRef<HTMLElement | SVGElement | null>(null);
  const nextFocus = useRef<'gene' | 'network'>();
  const [networkOpened, setNetworkOpened] = useState(false);
  const [pinnedIds, setPinnedIds] = useState<Set<string>>(() => new Set());
  const [demoNote, setDemoNote] = useState(false);

  useEffect(() => {
    setPinnedIds(new Set(readShortlist().map(g => g.id)));
    return subscribeShortlist(items => setPinnedIds(new Set(items.map(g => g.id))));
  }, []);

  const focus = (requested: View, mode: 'push' | 'replace' | 'restore' = 'push') => {
    const index = model.current;
    if (!index) return;
    const id = requested.id && index.entities.has(requested.id) ? requested.id : undefined;
    const filter = id ? requested.filter || undefined : undefined;
    const interaction = id && requested.interaction && validInteractions.has(requested.interaction)
      ? requested.interaction : undefined;
    const selected = id && requested.edge
      ? layerConnections(index.connected.get(id) ?? [], requested.layer).find(({ link }) => link.id === requested.edge)
      : undefined;
    const edge = selected && matchesConnection(selected, filter ?? '') ? selected.link.id : undefined;
    const reactome = requested.reactome && (requested.reactome === 'unassigned' || pathwayById.has(requested.reactome))
      ? requested.reactome : undefined;
    const next = { layer: requested.layer, id, edge, filter, interaction, reactome };
    if (!id) setNetworkOpened(true);
    if (mode === 'restore' && currentView.current.id !== id && returnTarget.current) {
      nextFocus.current = id ? 'gene' : 'network';
    }
    currentView.current = next;
    setView(next);
    if (mode === 'restore') return;
    const url = new URL(location.href);
    url.searchParams.set('view', 'atlas');
    for (const [key, value] of Object.entries({
      node: id,
      edge,
      filter,
      interaction,
      reactome,
      layer: next.layer === 'overview' ? undefined : next.layer,
    })) {
      if (value) url.searchParams.set(key, value);
      else url.searchParams.delete(key);
    }
    if (url.href !== location.href) {
      if (mode === 'replace') history.replaceState(null, '', url);
      else history.pushState(null, '', url);
    }
  };

  useEffect(() => {
    if (nextFocus.current === 'gene') heading.current?.focus();
    if (nextFocus.current === 'network') {
      const origin = returnTarget.current;
      (origin?.isConnected && !origin.closest('[hidden]') ? origin : queryInput.current)
        ?.focus({ preventScroll: origin instanceof SVGElement });
    }
    nextFocus.current = undefined;
  }, [view]);

  useEffect(() => {
    if (!view.id || cross) return;
    let active = true;
    api.crossSource().then(result => { if (active) setCross(result); }).catch(() => {});
    return () => { active = false; };
  }, [view.id, cross]);

  useEffect(() => {
    let ended = false;
    api.map().then(snapshot => {
      if (ended) return;
      const index = indexGraph(snapshot);
      model.current = index;
      restore();
      window.addEventListener('popstate', restore);
      setData(index);
    }).catch(() => { if (!ended) setError('Unable to load the graph.'); });
    function restore() {
      const params = new URLSearchParams(location.search);
      const saved = params.get('layer');
      const layer = saved === 'aging' || saved === 'interactions' ? saved : 'overview';
      const savedInteraction = (params.get('interaction') ?? '') as InteractionFilter;
      focus({
        layer,
        id: params.get('node') ?? undefined,
        edge: params.get('edge') ?? undefined,
        filter: params.get('filter') ?? undefined,
        interaction: validInteractions.has(savedInteraction) ? savedInteraction : undefined,
        reactome: params.get('reactome') ?? undefined,
      }, 'restore');
      const node = currentView.current.id;
      setQuery(node ? model.current?.entities.get(node)?.label ?? '' : '');
      setShowMatches(false);
    }
    return () => {
      ended = true;
      window.removeEventListener('popstate', restore);
    };
  }, []);

  const q = query.trim().toLowerCase();
  const matches = useMemo(() => q && data ? [...data.entities.values()].flatMap(entity => {
    const label = entity.label.toLowerCase();
    const terms = [entity.id, entity.name ?? '', ...(entity.aliases ?? []), ...Object.values(entity.ids ?? {})]
      .map(term => term.toLowerCase());
    const rank = label === q ? 0 : terms.includes(q) ? 1
      : label.startsWith(q) ? 2 : terms.some(term => term.includes(q)) || label.includes(q) ? 3 : -1;
    return rank < 0 ? [] : [{ entity, rank }];
  }).sort((a, b) => a.rank - b.rank || a.entity.label.localeCompare(b.entity.label)).slice(0, 6) : [], [q, data]);

  const { layer, id: selected, edge: selectedEdge, interaction = '' } = view;
  const active = selected ? data?.entities.get(selected) : undefined;
  const anchorProfile = active?.ids?.entrez ? cross?.gene_profiles[active.ids.entrez] : undefined;
  const connections = useMemo(
    () => layerConnections(selected ? data?.connected.get(selected) ?? [] : [], layer),
    [selected, data, layer],
  );
  const enriched = useMemo(
    () => active ? enrichConnections(active, connections, cross) : [],
    [active, connections, cross],
  );
  const filter = view.filter ?? '';
  const shownDetails = useMemo(
    () => enriched.filter(detail =>
      matchesInteractionFilter(detail, interaction)
      && (!filter || matchesConnection(detail.connection, filter, detail)),
    ),
    [enriched, interaction, filter],
  );
  const inspectedDetail = shownDetails.find(d => d.connection.link.id === selectedEdge);
  const inspected = inspectedDetail?.connection;
  const figureCount = `${countLabel(shownDetails.length, 'connection')} shown`;
  const choose = (id: string, origin?: HTMLAnchorElement | SVGAElement, keyboard = false) => {
    if (!view.id) returnTarget.current = origin ?? queryInput.current;
    if (keyboard) nextFocus.current = 'gene';
    focus({ layer, id, reactome: view.reactome });
    setQuery(data?.entities.get(id)?.label ?? '');
    setShowMatches(false);
  };
  const singleFigure = active && inspected && atlasFigure(active, [inspected], inspected, inspectedDetail);
  const pathwayLinks = active ? pathways.pathways.flatMap(pathway => {
    const node = pathway.nodes.find(node => node.gene === active.id);
    return node ? [{ id: pathway.id, title: pathway.title, node: node.id }] : [];
  }) : [];

  const filterActive = Boolean(filter.trim() || interaction);
  const inhibitsEdgeCount = enriched.filter(d => d.edgeVisual === 'inhibits' || d.edgeVisual === 'mixed').length;
  const activatesEdgeCount = enriched.filter(d => d.edgeVisual === 'activates' || d.edgeVisual === 'mixed').length;
  const sharedReactionCount = enriched.filter(d => d.sharedReactions.length > 0).length;
  const biochemCount = enriched.filter(d => d.connection.link.kind === 'interaction' && d.assayKind === 'biochemical').length;
  const opposingCount = enriched.filter(d => d.connection.link.kind === 'interaction' && d.opposing).length;
  const geneCausal = useMemo(() => {
    if (!active || !cross?.causal_interactions) return { outgoing: [], incoming: [] };
    return {
      outgoing: cross.causal_interactions.filter(c => c.from_id === active.id),
      incoming: cross.causal_interactions.filter(c => c.to_id === active.id),
    };
  }, [active, cross]);
  const geneChemicals = useMemo(
    () => (active && cross?.chemical_modulators ? cross.chemical_modulators.filter(c => c.gene_id === active.id) : []),
    [active, cross],
  );

  return <section className="graph-panel" aria-label="Gene atlas">
    <div className="graph-toolbar">
      <div className="map-find">
        <form onSubmit={event => {
          event.preventDefault();
          if (matches[0]) choose(matches[0].entity.id);
        }}>
          <label htmlFor="map-query" className="map-sr-only">Find a gene or graph node</label>
          <input id="map-query" type="search" placeholder="Gene, name or ID"
            ref={queryInput} autoComplete="off" disabled={!data} value={query}
            onChange={event => { setQuery(event.target.value); setShowMatches(true); }}
            onFocus={() => setShowMatches(true)}
            onKeyDown={event => { if (event.key === 'Escape') setShowMatches(false); }} />
          <button disabled={!matches.length}>Find</button>
        </form>
        {showMatches && q && <div className="map-matches" aria-label="Matching graph nodes">
          {matches.length ? <ul>{matches.map(({ entity }) => <li key={entity.id}>
            <button type="button" onClick={() => choose(entity.id)}>
              <strong>{entity.label}</strong>{entity.name && <span>{entity.name}</span>}
            </button>
          </li>)}</ul> : <p>No matching nodes.</p>}
        </div>}
      </div>
      <button
        type="button"
        className="demo-btn"
        disabled={!data}
        title="Inspect MTOR in the 360-degree radial connection viewer"
        onClick={() => {
          choose('gene:mtor');
          setDemoNote(true);
        }}
      >
        Try demo data
      </button>
      <div className="map-counts" role="status">{data && <>
        <span><strong>{data.genes.toLocaleString('en-US')}</strong> genes</span>
        <span><strong>{data.records.toLocaleString('en-US')}</strong> source records</span>
      </>}</div>
      {active && <label className="map-layer">Show <select value={layer} onChange={event =>
        focus({ ...view, filter: undefined, interaction: undefined, layer: event.target.value as Layer })}>
        <option value="overview">All relationship types</option>
        <option value="interactions">Physical associations</option>
        <option value="aging">Aging records</option>
      </select></label>}
    </div>
    {demoNote && (
      <div className="demo-banner" role="status">
        <span>
          Demo loaded: MTOR hub kinase in the 360-degree radial viewer. Sources: SIGNOR 4.0 (Lo Surdo et al., 2023,{' '}
          <a href="https://doi.org/10.1093/nar/gkac883" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkac883</a>), BioGRID 4.4.244 (Oughtred et al., 2021,{' '}
          <a href="https://doi.org/10.1002/pro.3978" target="_blank" rel="noopener noreferrer">doi:10.1002/pro.3978</a>), and CellAge 3 (Avelar et al., 2020,{' '}
          <a href="https://doi.org/10.1186/s13059-020-01990-9" target="_blank" rel="noopener noreferrer">doi:10.1186/s13059-020-01990-9</a>).
        </span>
        <button type="button" onClick={() => setDemoNote(false)}>Dismiss</button>
      </div>
    )}

    <div className={`graph-workspace${active ? ' has-selection' : ''}`}>
      <div className="graph-stage">
        {networkOpened && data && <GeneNetwork graph={data} filter={view.reactome} hidden={!!active} onGene={choose}
          onPathway={reactome => { focus({ layer: 'overview', reactome }); setQuery(''); setShowMatches(false); }} />}
        {active && <>
          <div className="stage-caption">
            <button type="button" onClick={() => {
              nextFocus.current = 'network';
              focus({ layer: 'overview', reactome: view.reactome }); setQuery('');
            }}>Back to gene network</button>
            {!!connections.length && <>
              <label className="connection-filter">Filter connections
                <input type="search" placeholder="Gene or method" value={filter}
                  onChange={event => focus({ ...view, filter: event.target.value }, 'replace')} />
              </label>
              {layer !== 'aging' && <label className="connection-filter">Interaction type
                <select value={interaction} onChange={event => focus({ ...view, edge: undefined, interaction: event.target.value as InteractionFilter }, 'replace')}>
                  <option value="">All types</option>
                  {inhibitsEdgeCount > 0 && <option value="inhibits-edge">Inhibits / down-regulates ({inhibitsEdgeCount})</option>}
                  {activatesEdgeCount > 0 && <option value="activates-edge">Activates / up-regulates ({activatesEdgeCount})</option>}
                  {sharedReactionCount > 0 && <option value="shared-reaction">Shared Reactome reaction ({sharedReactionCount})</option>}
                  {biochemCount > 0 && <option value="biochemical">Biochemical activity ({biochemCount})</option>}
                  <option value="direct">Direct binding / structural</option>
                  <option value="complex">Affinity / co-complex</option>
                  {opposingCount > 0 && <option value="opposing">Opposite senescence effect ({opposingCount})</option>}
                  <option value="induces">Partner induces senescence</option>
                  <option value="inhibits">Partner inhibits senescence</option>
                  <option value="genage-only">Partner in GenAge only</option>
                </select>
              </label>}
            </>}
          </div>
          {filterActive && !shownDetails.length ? <p className="filter-empty" role="status">
            No connections match the active filters for {active.label}.{' '}
            <button type="button" onClick={() => focus({ ...view, filter: undefined, interaction: undefined }, 'replace')}>Clear filter</button>
          </p> : <>
            {!inspected && <p className="figure-count" role="status">{figureCount}</p>}
            {inspected && singleFigure ? (
              <PathwayFigure title={`${active.label} connections`} source="HALO gene atlas"
                nodes={singleFigure.nodes} edges={singleFigure.edges} active={selectedEdge ?? active.id} wide
                onNode={id => { const partner = singleFigure.partners.get(id); if (partner) choose(partner); }}
                onEdge={edge => focus({ ...view, edge })} />
            ) : (
              <GeneConnectionsFigure
                anchor={active}
                anchorProfile={anchorProfile}
                details={shownDetails}
                active={selectedEdge}
                onNode={partnerId => choose(partnerId)}
                onEdge={edge => focus({ ...view, edge })}
              />
            )}
          </>}
          <a className="map-jump" href="#map-selection">{active.label} details ↓</a>
        </>}
        {!data && (error ? <p role="alert">{error} <a href={sitePath('explorer/')}>Browse genes</a></p>
          : <p role="status">Loading genes…</p>)}
      </div>
      {active && <section className="map-inspector" id="map-selection" aria-labelledby="map-selection-title">
        <div className="inspector-hero">
          <div className="inspector-header">
            <div className="inspector-title-wrap">
              <h2 id="map-selection-title" ref={heading} tabIndex={-1}>{active.label}</h2>
              {active.name && <p className="inspector-fullname">{active.name}</p>}
            </div>
            <button type="button" className="inspector-close-btn" aria-label="Clear selection" onClick={() => {
              focus({ layer: 'overview', reactome: view.reactome }); setQuery(''); queryInput.current?.focus(); setShowMatches(false);
            }}>×</button>
          </div>
          {anchorProfile && (() => {
            const eff = anchorProfile.cellage_effect;
            const tone = eff === 'Induces' ? 'induces' : eff === 'Inhibits' ? 'inhibits' : eff ? 'unclear' : 'none';
            const senLabel = eff === 'Induces' ? 'Induces senescence'
              : eff === 'Inhibits' ? 'Inhibits senescence'
              : eff ? 'Unclear senescence effect'
              : 'No CellAge senescence record';
            const cellCtx = eff && anchorProfile.cellage_cancer === 'Yes' ? 'Cancer cells'
              : eff && anchorProfile.cellage_cancer === 'No' ? 'Non-cancer cells'
              : '';
            const facts: { label: string; value: string }[] = [];
            if (anchorProfile.genage_basis) {
              const pretty = anchorProfile.genage_basis
                .split(/,\s*/)
                .map(s => s ? s[0].toUpperCase() + s.slice(1) : s)
                .join(', ');
              facts.push({ label: 'GenAge', value: pretty });
            }
            if (anchorProfile.expression_signature) {
              const dir = anchorProfile.expression_signature.direction;
              facts.push({ label: 'Senescence mRNA', value: dir ? dir[0].toUpperCase() + dir.slice(1) : dir });
            }
            if (anchorProfile.senmayo) {
              facts.push({ label: 'SenMayo SASP', value: `${anchorProfile.senmayo.state} (${anchorProfile.senmayo.classification})` });
            }
            if (anchorProfile.longevitymap) {
              facts.push({ label: 'LongevityMap', value: `${anchorProfile.longevitymap.significant}/${anchorProfile.longevitymap.studies} significant human studies` });
            }
            return (
              <div className="inspector-summary-block">
                <div className="inspector-badges">
                  <span className={`sen-pill sen-pill-${tone}`}>
                    <i aria-hidden="true" />
                    {senLabel}
                  </span>
                  {cellCtx && <span className="ctx-pill">{cellCtx}</span>}
                </div>
                {facts.length > 0 && (
                  <dl className="inspector-facts">
                    {facts.map(fact => (
                      <div key={fact.label} className="inspector-fact-row">
                        <dt>{fact.label}</dt>
                        <dd>{fact.value}</dd>
                      </div>
                    ))}
                  </dl>
                )}
              </div>
            );
          })()}
          <div className="inspector-primary-actions">
            <a className="inspector-evidence" href={entityPath(active.id)}>Open records for {active.label}</a>
            {active.type === 'Gene' && (
              <div className="inspector-secondary-actions">
                <button
                  type="button"
                  className={pinnedIds.has(active.id) ? 'dossier-btn pin-btn pinned' : 'dossier-btn pin-btn'}
                  aria-pressed={pinnedIds.has(active.id)}
                  onClick={() => toggleShortlistGene({ id: active.id, symbol: active.label })}
                >
                  {pinnedIds.has(active.id) ? 'Pinned in shortlist' : 'Pin to shortlist'}
                </button>
                {cross && (
                  <button
                    type="button"
                    className="dossier-btn"
                    onClick={() => {
                      const doc = buildTargetDossierMarkdown(cross, active.id);
                      if (doc) downloadText(doc.markdown, 'text/markdown;charset=utf-8', `halo-dossier-${doc.symbol.toLowerCase()}.md`);
                    }}
                  >
                    Download target dossier (MD)
                  </button>
                )}
              </div>
            )}
          </div>
        </div>
        {(active.type === 'Gene' || pathwayLinks.length > 0) && (
          <div className="inspector-pathways-card">
            {!!pathwayLinks.length && <ul className="atlas-pathway-links">{pathwayLinks.map(path => <li key={path.id}>
              <a href={sitePath(`?pathway=${path.id}&molecule=${path.node}`)}>{path.title}</a>
            </li>)}</ul>}
            {active.type === 'Gene' && (
              <div className="inspector-reaction-row">
                <GeneReactionLink entrez={active.ids?.entrez} />
              </div>
            )}
            {active.type === 'Gene' && <PathwayMemberships entrez={active.ids?.entrez} />}
          </div>
        )}
        {active.type === 'Gene' && (geneCausal.outgoing.length > 0 || geneCausal.incoming.length > 0) && (
          <details className="inspector-causal">
            <summary>SIGNOR causal signaling ({geneCausal.outgoing.length + geneCausal.incoming.length} directed pairs)</summary>
            {geneCausal.outgoing.length > 0 && <p>
              <a href={sitePath(`cascade/?gene=${encodeURIComponent(active.label)}&action=inhibit`)}>Simulate inhibiting {active.label}</a>
              {' | '}
              <a href={sitePath(`cascade/?gene=${encodeURIComponent(active.label)}&action=activate`)}>activating {active.label}</a>
            </p>}
            {geneCausal.outgoing.length > 0 && <>
              <p className="causal-subhead">{active.label} regulates ({geneCausal.outgoing.length}):</p>
              <ul>{geneCausal.outgoing.slice(0, 12).map(edge => <li key={`out-${edge.to_id}`}>
                <span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span>{' '}
                <button type="button" className="inline-gene-btn" onClick={() => choose(edge.to_id)}>{edge.to}</button>
                {(edge.mechanisms.length > 0 || edge.residues.length > 0) && (
                  <small>{[edge.mechanisms[0], edge.residues.slice(0, 2).join(', ')].filter(Boolean).join(' at ')}</small>
                )}
              </li>)}</ul>
            </>}
            {geneCausal.incoming.length > 0 && <>
              <p className="causal-subhead">Regulators of {active.label} ({geneCausal.incoming.length}):</p>
              <ul>{geneCausal.incoming.slice(0, 12).map(edge => <li key={`in-${edge.from_id}`}>
                <button type="button" className="inline-gene-btn" onClick={() => choose(edge.from_id)}>{edge.from}</button>{' '}
                <span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span> {active.label}
                {(edge.mechanisms.length > 0 || edge.residues.length > 0) && (
                  <small>{[edge.mechanisms[0], edge.residues.slice(0, 2).join(', ')].filter(Boolean).join(' at ')}</small>
                )}
              </li>)}</ul>
            </>}
          </details>
        )}
        {active.type === 'Gene' && geneChemicals.length > 0 && (
          <details className="inspector-causal">
            <summary>Chemical modulators ({geneChemicals.length} in SIGNOR{geneChemicals.some(c => c.drugage) ? ', with DrugAge' : ''})</summary>
            <ul>{geneChemicals.slice(0, 10).map(chem => <li key={`${chem.compound}-${chem.gene_id}`}>
              <strong>{chem.compound}</strong>{' '}
              <span className={`pol-tag pol-${chem.polarity}`}>{chem.polarity}</span> {active.label}
              {chem.pmids[0] && <> (<a href={`https://pubmed.ncbi.nlm.nih.gov/${chem.pmids[0]}/`} target="_blank" rel="noreferrer">PMID {chem.pmids[0]}</a>)</>}
              {chem.drugage && (
                <small>DrugAge ({chem.drugage.name}): {chem.drugage.significant_increases} of {chem.drugage.assays} model-organism assays increased lifespan ({chem.drugage.species.slice(0, 3).join(', ')}).</small>
              )}
            </li>)}</ul>
          </details>
        )}
        {active.type === 'Gene' && anchorProfile?.clinical && (
          <details className="inspector-causal">
            <summary>
              Clinical tractability &amp; ClinVar ({anchorProfile.clinical.clinical_drug_count} clinical {anchorProfile.clinical.clinical_drug_count === 1 ? 'drug' : 'drugs'}, {anchorProfile.clinical.clinvar_count} ClinVar)
            </summary>
            <p className="causal-subhead">
              Open Targets 26.09 (<a href={`https://platform.opentargets.org/target/${anchorProfile.clinical.ensembl_id}`} target="_blank" rel="noreferrer">{anchorProfile.clinical.ensembl_id}</a>):
            </p>
            <ul>
              <li>
                <strong>Clinical stage:</strong>{' '}
                {anchorProfile.clinical.max_clinical_stage
                  ? `${anchorProfile.clinical.max_clinical_stage.replaceAll('_', ' ')} (${anchorProfile.clinical.clinical_drug_count} drugs)`
                  : 'No clinical drug'}
                {anchorProfile.clinical.indication_scope && (
                  <small>
                    Trial scope: {anchorProfile.clinical.indication_scope.replaceAll('_', ' ')}
                    {` (${anchorProfile.clinical.non_oncology_drug_count ?? 0} non-oncology, ${anchorProfile.clinical.oncology_only_drug_count ?? 0} oncology-only)`}
                  </small>
                )}
                {anchorProfile.clinical.top_drugs.length > 0 && (
                  <small>Top drugs: {anchorProfile.clinical.top_drugs.map(d => `${d.name} (${d.stage.replaceAll('_', ' ')})`).join(', ')}</small>
                )}
              </li>
              <li>
                <strong>Modalities &amp; safety:</strong>{' '}
                {[anchorProfile.clinical.sm_tractable && 'Small molecule', anchorProfile.clinical.ab_tractable && 'Antibody', anchorProfile.clinical.protac_tractable && 'PROTAC'].filter(Boolean).join(', ') || 'None flagged'}
                <small>
                  DepMap: {anchorProfile.clinical.is_essential === true ? 'essential in human cells' : anchorProfile.clinical.is_essential === false ? 'non-essential in human cells' : 'not assessed'}.
                  {anchorProfile.clinical.gnomad_loeuf != null ? ` gnomAD LOEUF: ${anchorProfile.clinical.gnomad_loeuf.toFixed(2)}.` : ''}
                  {anchorProfile.clinical.is_cancer_driver ? ' Flagged human cancer driver.' : ''}
                  {' '}Safety liabilities: {anchorProfile.clinical.safety_liability_count}
                  {anchorProfile.clinical.safety_events.length > 0 ? ` (${anchorProfile.clinical.safety_events.slice(0, 3).join(', ')})` : ''}.
                </small>
              </li>
              {((anchorProfile.clinical.hq_probes?.length ?? 0) > 0 || anchorProfile.clinical.is_secreted || anchorProfile.clinical.is_membrane || anchorProfile.clinical.mouse_ortholog_pct != null) && <li>
                <strong>Wet-lab probes &amp; localization:</strong>{' '}
                {anchorProfile.clinical.hq_probes?.length ? `HQ probes: ${anchorProfile.clinical.hq_probes.slice(0, 3).join(', ')}` : 'No HQ chemical probe'}
                <small>
                  {[
                    anchorProfile.clinical.is_secreted && 'Secreted',
                    anchorProfile.clinical.is_membrane && 'Membrane',
                    anchorProfile.clinical.subcellular_locations?.slice(0, 2).join(', '),
                    anchorProfile.clinical.mouse_ortholog_pct != null && `Mouse identity: ${anchorProfile.clinical.mouse_ortholog_pct}%`,
                  ].filter(Boolean).join('; ')}
                </small>
              </li>}
              {anchorProfile.clinical.clinvar_diseases.length > 0 && <li>
                <strong>ClinVar human conditions ({anchorProfile.clinical.clinvar_count}):</strong>{' '}
                {anchorProfile.clinical.clinvar_diseases.join('; ')}
              </li>}
              {(anchorProfile.age_diseases?.length ?? 0) > 0 && <li>
                <strong>Age-related disease proxies ({anchorProfile.age_diseases!.length}):</strong>{' '}
                {anchorProfile.age_diseases!.map(d => `${d.name} (${[d.g !== null && 'genetics', d.c !== null && 'clinical'].filter(Boolean).join('+')})`).join('; ')}
              </li>}
              {anchorProfile.mouse_ko && <li>
                <strong>Mouse KO model (IMPC/MGI, non-human):</strong>{' '}
                {anchorProfile.mouse_ko.developmental_lethal ? 'Developmentally lethal' : 'Viable adult KO'}
                {anchorProfile.mouse_ko.lifespan_extended ? ' | Extended lifespan' : anchorProfile.mouse_ko.premature_aging_or_short_life ? ' | Premature aging/short life' : ''}
                {' '}({anchorProfile.mouse_ko.phenotype_count} phenotypes)
                {anchorProfile.mouse_ko.top_phenotypes.length > 0 && <small>{anchorProfile.mouse_ko.top_phenotypes.slice(0, 3).join('; ')}</small>}
              </li>}
              {anchorProfile.tissue_expression && <li>
                <strong>Human organ expression (GTEx):</strong>{' '}
                {anchorProfile.tissue_expression.breadth.replaceAll('_', ' ')} ({anchorProfile.tissue_expression.expressed_organs}/10 organs)
                {anchorProfile.tissue_expression.top_organ ? `; top: ${anchorProfile.tissue_expression.top_organ} (${anchorProfile.tissue_expression.top_organ_tpm} TPM)` : ''}
                <div className="organ-bars" aria-label="Human GTEx median TPM across 10 aging organs">
                  {Object.entries(anchorProfile.tissue_expression.organs)
                    .sort((a, b) => b[1] - a[1])
                    .slice(0, 5)
                    .map(([org, tpm]) => {
                      const maxTpm = Math.max(1, anchorProfile.tissue_expression!.top_organ_tpm);
                      const pct = Math.min(100, Math.round((tpm / maxTpm) * 100));
                      return <div key={org} className="organ-bar-row">
                        <span className="organ-name">{org}</span>
                        <span className="organ-track"><span className="organ-fill" style={{ width: `${pct}%` }} /></span>
                        <span className="organ-val">{tpm.toFixed(1)}</span>
                      </div>;
                    })}
                </div>
              </li>}
            </ul>
          </details>
        )}
        {inspected && inspectedDetail && <PairPreview key={inspected.link.id} id={active.id} from={active.label}
          to={inspected.entity.label} record={inspected.link} detail={inspectedDetail} anchorProfile={anchorProfile}
          clear={() => focus({ ...view, edge: undefined })}
          explore={() => choose(inspected.entity.id)} />}
        <section className="map-partners" aria-labelledby="map-partners-title">
          <h3 id="map-partners-title">{active.label} connections <span>({filterActive ? `${shownDetails.length} of ${connections.length}` : connections.length})</span></h3>
          {!connections.length ? <p>No published connections for this view.</p>
            : shownDetails.length > 0 && <div className="map-partner-table">
            <table aria-label={`${active.label} connections`}>
              <thead><tr><th scope="col">Connection</th><th scope="col">Records</th></tr></thead>
              <tbody>{shownDetails.map(detail => {
                const { entity, link } = detail.connection;
                const extra = interactionDetailText(detail);
                const badge = partnerEffectBadge(detail.partnerProfile);
                return <tr key={link.id}>
                  <td><button type="button" aria-pressed={selectedEdge === link.id}
                    onClick={() => focus({ ...view, edge: link.id })}
                    aria-label={`Preview ${active.label} and ${entity.label}`}>{entity.label}</button>
                    <span><i className={`line-key ${detail.edgeVisual}`} />{relationLabel(link)}</span>
                    {(extra || badge) && <span className="partner-detail">
                      {[extra, badge].filter(Boolean).join('; ')}
                    </span>}
                  </td>
                  <td><a href={entityPath(link.kind === 'interaction' ? active.id : link.from, link.kind === 'cellage' ? undefined : link.id)}
                    aria-label={`Open records for ${active.label} and ${entity.label}`}>
                    {link.kind === 'interaction' ? `${link.publications} ${link.publications === 1 ? 'paper' : 'papers'}`
                      : `${link.records} ${link.records === 1 ? 'record' : 'records'}`}
                  </a></td>
                </tr>;
              })}</tbody>
            </table>
          </div>}
        </section>
      </section>}
    </div>

  </section>;
}

function PairPreview({ id, from, to, record, detail, anchorProfile, clear, explore }: {
  id: string;
  from: string;
  to: string;
  record: MapLink;
  detail: ConnectionDetail;
  anchorProfile?: GeneProfile;
  clear: () => void;
  explore: () => void;
}) {
  const [papers, setPapers] = useState<[string, Evidence[]][] | null>(null);
  const [methodCounts, setMethodCounts] = useState<[string, number][]>([]);
  const [error, setError] = useState(false);
  useEffect(() => {
    if (record.kind !== 'interaction') return;
    let active = true;
    api.entity(id).then(data => {
      const match = data.relations.find(relation => relation.id === record.id);
      if (!match) throw new Error('Records for this pair are unavailable.');
      if (!active) return;
      setPapers([...assaysByPaper(match.evidence)].slice(0, 3));
      const counts = new Map<string, number>();
      for (const row of match.evidence) {
        if (row.experimental_method) counts.set(row.experimental_method, (counts.get(row.experimental_method) ?? 0) + 1);
      }
      setMethodCounts([...counts.entries()].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0])));
    }).catch(() => { if (active) setError(true); });
    return () => { active = false; };
  }, [id, record]);

  if (record.kind !== 'interaction') {
    return <section className="pair-preview" aria-label="Selected relationship">
      <div className="inspector-header"><h3>{from} and {to}</h3>
        <button type="button" aria-label="Clear pair preview" onClick={clear}>×</button></div>
      {record.kind === 'cellage' ? <CellAgeObservations record={record} />
        : <p>{relationLabel(record)} ({record.records} {record.records === 1 ? 'record' : 'records'})</p>}
      {record.kind === 'genage' && <p>GenAge lists the gene in its human aging catalogue{record.basis ? ` (${record.basis})` : ''}.</p>}
      <a href={entityPath(record.from, record.kind === 'cellage' ? undefined : record.id)}>Open source records</a>
    </section>;
  }

  const partnerEff = partnerEffectBadge(detail.partnerProfile);
  const oppNote = detail.opposing && anchorProfile?.cellage_effect
    ? `Opposite to ${from} (${anchorProfile.cellage_effect.toLowerCase()} senescence).`
    : '';

  return <section className="pair-preview" aria-label="Selected interaction">
    <div className="inspector-header"><h3>{from} and {to}</h3>
      <button type="button" aria-label="Clear pair preview" onClick={clear}>×</button></div>
    <p>BioGRID physical association ({record.publications} {record.publications === 1 ? 'paper' : 'papers'}, {countLabel(record.records, 'assay')})</p>
    {partnerEff && <p className="pair-context">{to}: {partnerEff}. {oppNote}</p>}
    {methodCounts.length > 0 && <p className="pair-methods">Assay methods:{' '}
      {methodCounts.slice(0, 4).map(([method, count], i) => <span className="inline-method" key={method}>
        {i > 0 && ', '}
        <a href={sitePath(`entity/?id=${encodeURIComponent(id)}&method=${encodeURIComponent(method)}#record-${encodeURIComponent(record.id)}`)}>
          {method} ({count})
        </a>
      </span>)}
    </p>}
    <p>BioGRID physical assays are undirected and can detect direct binding, enzymatic activity or association within a complex.</p>
    {detail.causalLinks.length > 0 && <div className="pair-reactions">
      <strong>Directed causal signaling (SIGNOR 4.0)</strong>
      <ul>{detail.causalLinks.map(edge => <li key={`${edge.from_id}-${edge.to_id}`}>
        <span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span>{' '}
        <strong>{edge.from}</strong> to <strong>{edge.to}</strong>
        <span>
          {[
            edge.effects.join(', '),
            edge.mechanisms.length ? `mechanism: ${edge.mechanisms.join(', ')}` : '',
            edge.residues.length ? `sites: ${edge.residues.slice(0, 4).join(', ')}` : '',
            edge.direct ? 'direct' : 'indirect',
          ].filter(Boolean).join('; ')}
          {edge.pmids.length > 0 && <> ({edge.pmids.slice(0, 2).map((pmid, idx) => <span className="inline-method" key={pmid}>
            {idx > 0 && ', '}<a href={`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`} target="_blank" rel="noreferrer">PMID {pmid}</a>
          </span>)})</>}
        </span>
      </li>)}</ul>
    </div>}
    {detail.sharedReactions.length > 0 && <div className="pair-reactions">
      <strong>Shared Reactome reactions ({detail.sharedReactions.length})</strong>
      <ul>{detail.sharedReactions.slice(0, 3).map(rxn => {
        const roles: string[] = [];
        if (rxn.catalysts?.length) roles.push(`Catalyst: ${rxn.catalysts.slice(0, 2).join(', ')}`);
        if (rxn.stimulators?.length) roles.push(`Stimulator: ${rxn.stimulators.slice(0, 2).join(', ')}`);
        if (rxn.inhibitors?.length) roles.push(`Inhibitor: ${rxn.inhibitors.slice(0, 2).join(', ')}`);
        return <li key={rxn.id}>
          <a href={sitePath(`pathway/${rxn.diagram}/#${rxn.glyph}`)}>{rxn.name}</a>
          {roles.length > 0 && <span>{roles.join('; ')}</span>}
        </li>;
      })}</ul>
    </div>}
    {error ? <p role="status">Unable to load the paper preview.</p> : !papers ? <p role="status">Loading papers…</p>
      : <ul>{papers.map(([pmid, assays]) => <li key={pmid}>
        <a href={`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`} target="_blank" rel="noreferrer">{assays[0].publication_author || `PMID ${pmid}`}</a>
        <span><a href={entityPath(id, record.id, pmid)} aria-label={`View ${countLabel(assays.length, 'assay')} for PMID ${pmid}`}>
          {countLabel(assays.length, 'assay')}</a>{assayMethods(assays).map(method => ' · ' + method).join('')}</span>
      </li>)}</ul>}
    <div className="pair-actions"><a href={entityPath(id, record.id)}>View all {record.records} records</a>
      {from !== to && <a href={genePairPath(from, to)}>Compare {from} and {to}</a>}
      <button type="button" onClick={explore}>Explore {to}</button></div>
  </section>;
}
