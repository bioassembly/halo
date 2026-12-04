import { useEffect, useMemo, useRef, useState } from 'react';
import { api, type Evidence } from '../lib/api';
import { assayMethods, assaysByPaper, countLabel } from '../lib/assays';
import { atlasFigure, diagramLimit, indexGraph, layerConnections, matchesConnection, relationLabel } from '../lib/graphLayout';
import type { GraphIndex, Layer, MapLink, View } from '../lib/graphLayout';
import { entityPath, sitePath } from '../lib/site';
import pathways from '../data/pathways.json';
import { pathwayById } from '../lib/atlasPathways';
import GeneNetwork from './GeneNetwork';
import PathwayMemberships from './PathwayMemberships';
import GeneReactionLink from './GeneReactionLink';
import CellAgeObservations from './CellAgeObservations';
import PathwayFigure from './PathwayFigure';

export default function GraphMapIsland() {
  const model = useRef<GraphIndex>();
  const [data, setData] = useState<GraphIndex>();
  const [error, setError] = useState('');
  const [query, setQuery] = useState('');
  const [showMatches, setShowMatches] = useState(false);
  const [view, setView] = useState<View>({ layer: 'overview' });
  const [partnerLimit, setPartnerLimit] = useState(10);
  const currentView = useRef<View>({ layer: 'overview' });
  const queryInput = useRef<HTMLInputElement>(null);
  const heading = useRef<HTMLHeadingElement>(null);
  const returnTarget = useRef<HTMLElement | SVGElement | null>(null);
  const nextFocus = useRef<'gene' | 'network'>();
  const [networkOpened, setNetworkOpened] = useState(false);

  const focus = (requested: View, mode: 'push' | 'replace' | 'restore' = 'push') => {
    const index = model.current;
    if (!index) return;
    const id = requested.id && index.entities.has(requested.id) ? requested.id : undefined;
    const filter = id ? requested.filter || undefined : undefined;
    const selected = id && requested.edge
      ? layerConnections(index.connected.get(id) ?? [], requested.layer).find(({ link }) => link.id === requested.edge)
      : undefined;
    const edge = selected && matchesConnection(selected, filter ?? '') ? selected.link.id : undefined;
    const reactome = requested.reactome && (requested.reactome === 'unassigned' || pathwayById.has(requested.reactome))
      ? requested.reactome : undefined;
    const next = { layer: requested.layer, id, edge, filter, reactome };
    if (!id) setNetworkOpened(true);
    if (mode === 'restore' && currentView.current.id !== id && returnTarget.current) {
      nextFocus.current = id ? 'gene' : 'network';
    }
    currentView.current = next;
    setView(next);
    if (mode === 'restore') return;
    const url = new URL(location.href);
    url.searchParams.set('view', 'atlas');
    for (const [key, value] of Object.entries({ node: id, edge, filter, reactome, layer: next.layer === 'overview' ? undefined : next.layer })) {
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
      (origin?.isConnected && !origin.closest('[hidden]') ? origin : queryInput.current)?.focus();
    }
    nextFocus.current = undefined;
  }, [view]);

  useEffect(() => { setPartnerLimit(10); }, [view.id, view.layer, view.filter]);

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
      focus({ layer, id: params.get('node') ?? undefined, edge: params.get('edge') ?? undefined,
        filter: params.get('filter') ?? undefined, reactome: params.get('reactome') ?? undefined }, 'restore');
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
  const { layer, id: selected, edge: selectedEdge } = view;
  const active = selected ? data?.entities.get(selected) : undefined;
  const connections = layerConnections(selected ? data?.connected.get(selected) ?? [] : [], layer);
  const inspected = connections.find(({ link }) => link.id === selectedEdge);
  const filter = view.filter ?? '';
  const shown = filter ? connections.filter(connection => matchesConnection(connection, filter)) : connections;
  const figureCount = shown.length === 1 ? '1 connection shown'
    : `${Math.min(diagramLimit, shown.length)} of ${shown.length} connections shown`;
  const choose = (id: string, origin?: HTMLAnchorElement | SVGAElement, keyboard = false) => {
    if (!view.id) returnTarget.current = origin ?? queryInput.current;
    if (keyboard) nextFocus.current = 'gene';
    focus({ layer, id, reactome: view.reactome });
    setQuery(data?.entities.get(id)?.label ?? '');
    setShowMatches(false);
  };
  const figure = active && atlasFigure(active, shown, inspected);
  const pathwayLinks = active ? pathways.pathways.flatMap(pathway => {
    const node = pathway.nodes.find(node => node.gene === active.id);
    return node ? [{ id: pathway.id, title: pathway.title, node: node.id }] : [];
  }) : [];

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
      <div className="map-counts" role="status">{data && <>
        <span><strong>{data.genes.toLocaleString('en-US')}</strong> genes</span>
        <span><strong>{data.records.toLocaleString('en-US')}</strong> source records</span>
      </>}</div>
      {active && <label className="map-layer">Show <select value={layer} onChange={event =>
        focus({ ...view, filter: undefined, layer: event.target.value as Layer })}>
        <option value="overview">All relationship types</option>
        <option value="interactions">Physical associations</option>
        <option value="aging">Aging records</option>
      </select></label>}
    </div>

    <div className={`graph-workspace${active ? ' has-selection' : ''}`}>
      <div className="graph-stage">
        {networkOpened && data && <div hidden={!!active}>
          <GeneNetwork graph={data} filter={view.reactome} onGene={choose}
            onPathway={reactome => { focus({ layer: 'overview', reactome }); setQuery(''); setShowMatches(false); }} />
        </div>}
        {active && figure && <>
          <div className="stage-caption">
            <button type="button" onClick={() => {
              nextFocus.current = 'network';
              focus({ layer: 'overview', reactome: view.reactome }); setQuery('');
            }}>Back to gene network</button>
            {!!connections.length && <label className="connection-filter">Filter connections
              <input type="search" placeholder="Gene or relationship" value={filter}
                onChange={event => focus({ ...view, filter: event.target.value }, 'replace')} />
            </label>}
          </div>
          {filter && !shown.length ? <p className="filter-empty" role="status">
            No connections match “{filter}” for {active.label}.{' '}
            <button type="button" onClick={() => focus({ ...view, filter: undefined }, 'replace')}>Clear filter</button>
          </p> : <>
            {!inspected && <p className="figure-count" role="status">{figureCount}</p>}
            <PathwayFigure title={`${active.label} connections`} source="HALO gene atlas"
              nodes={figure.nodes} edges={figure.edges} active={selectedEdge ?? active.id} wide
              onNode={id => { const partner = figure.partners.get(id); if (partner) choose(partner); }}
              onEdge={edge => focus({ ...view, edge })} />
          </>}
          <a className="map-jump" href="#map-selection">{active.label} details ↓</a>
        </>}
        {!data && (error ? <p role="alert">{error} <a href={sitePath('explorer/')}>Browse genes</a></p>
          : <p role="status">Loading genes…</p>)}
      </div>
      {active && <section className="map-inspector" id="map-selection" aria-labelledby="map-selection-title">
        <div className="inspector-header">
          <div>
            <h2 id="map-selection-title" ref={heading} tabIndex={-1}>{active.label}</h2>
            {active.name && <p>{active.name}</p>}
          </div>
          <button type="button" aria-label="Clear selection" onClick={() => {
            focus({ layer: 'overview', reactome: view.reactome }); setQuery(''); queryInput.current?.focus(); setShowMatches(false);
          }}>×</button>
        </div>
        <a className="inspector-evidence" href={entityPath(active.id)}>Open records for {active.label}</a>
        {!!pathwayLinks.length && <ul className="atlas-pathway-links">{pathwayLinks.map(path => <li key={path.id}>
          <a href={sitePath(`?pathway=${path.id}&molecule=${path.node}`)}>{path.title}</a>
        </li>)}</ul>}
        {active.type === 'Gene' && <><GeneReactionLink entrez={active.ids?.entrez} /><PathwayMemberships entrez={active.ids?.entrez} /></>}
        {inspected && <PairPreview key={inspected.link.id} id={active.id} from={active.label}
          to={inspected.entity.label} record={inspected.link} clear={() => focus({ ...view, edge: undefined })}
          explore={() => choose(inspected.entity.id)} />}
        <section className="map-partners" aria-labelledby="map-partners-title">
          <h3 id="map-partners-title">{active.label} connections <span>({filter.trim() ? `${shown.length} of ${connections.length}` : connections.length})</span></h3>
          {!connections.length ? <p>No published connections for this view.</p>
            : shown.length > 0 && <table aria-label={`${active.label} connections`}>
              <thead><tr><th scope="col">Connection</th><th scope="col">Records</th></tr></thead>
              <tbody>{shown.slice(0, partnerLimit).map(({ entity, link }) => <tr key={link.id}>
                <td><button type="button" aria-pressed={selectedEdge === link.id}
                  onClick={() => focus({ ...view, edge: link.id })}
                  aria-label={`Preview ${active.label} and ${entity.label}`}>{entity.label}</button>
                  <span><i className={`line-key ${link.kind}`} />{relationLabel(link)}</span></td>
                <td><a href={entityPath(link.kind === 'interaction' ? active.id : link.from, link.kind === 'cellage' ? undefined : link.id)}
                  aria-label={`Open records for ${active.label} and ${entity.label}`}>
                  {link.kind === 'interaction' ? `${link.publications} ${link.publications === 1 ? 'paper' : 'papers'}`
                    : `${link.records} ${link.records === 1 ? 'record' : 'records'}`}
                </a></td>
              </tr>)}</tbody>
            </table>}
          {shown.length > partnerLimit && <button type="button" onClick={() => setPartnerLimit(partnerLimit + 10)}>Show more connections</button>}
        </section>
      </section>}
    </div>

  </section>;
}

function PairPreview({ id, from, to, record, clear, explore }: {
  id: string; from: string; to: string; record: MapLink; clear: () => void; explore: () => void;
}) {
  const [papers, setPapers] = useState<[string, Evidence[]][] | null>(null);
  const [error, setError] = useState(false);
  useEffect(() => {
    if (record.kind !== 'interaction') return;
    let active = true;
    api.entity(id).then(data => {
      const match = data.relations.find(relation => relation.id === record.id);
      if (!match) throw new Error('Records for this pair are unavailable.');
      if (active) setPapers([...assaysByPaper(match.evidence)].slice(0, 3));
    }).catch(() => { if (active) setError(true); });
    return () => { active = false; };
  }, [id, record]);
  if (record.kind !== 'interaction') {
    return <section className="pair-preview" aria-label="Selected relationship">
      <div className="inspector-header"><h3>{from} and {to}</h3>
        <button type="button" aria-label="Clear pair preview" onClick={clear}>×</button></div>
      {record.kind === 'cellage' ? <CellAgeObservations record={record} />
        : <p>{relationLabel(record)} ({record.records} {record.records === 1 ? 'record' : 'records'})</p>}
      {record.kind === 'genage' && <p>GenAge lists the gene in its human aging catalogue.</p>}
      <a href={entityPath(record.from, record.kind === 'cellage' ? undefined : record.id)}>Open source records</a>
    </section>;
  }
  return <section className="pair-preview" aria-label="Selected interaction">
    <div className="inspector-header"><h3>{from} and {to}</h3>
      <button type="button" aria-label="Clear pair preview" onClick={clear}>×</button></div>
    <p>BioGRID physical association ({record.publications} {record.publications === 1 ? 'paper' : 'papers'})</p>
    <p>These assays can detect direct binding or association within a complex.</p>
    {error ? <p role="status">Unable to load the paper preview.</p> : !papers ? <p role="status">Loading papers…</p>
      : <ul>{papers.map(([pmid, assays]) => <li key={pmid}>
        <a href={`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`} target="_blank" rel="noreferrer">{assays[0].publication_author || `PMID ${pmid}`}</a>
        <span><a href={entityPath(id, record.id, pmid)} aria-label={`View ${countLabel(assays.length, 'assay')} for PMID ${pmid}`}>
          {countLabel(assays.length, 'assay')}</a>{assayMethods(assays).map(method => ' · ' + method).join('')}</span>
      </li>)}</ul>}
    <div className="pair-actions"><a href={entityPath(id, record.id)}>View all {record.records} records</a>
      <button type="button" onClick={explore}>Explore {to}</button></div>
  </section>;
}
