import { useEffect, useRef, useState } from 'react';
import { api, type Evidence } from '../lib/api';
import { atlasFigure, diagramLimit, indexGraph, layerConnections, relationLabel } from '../lib/graphLayout';
import type { GraphIndex, Layer, MapLink, View } from '../lib/graphLayout';
import { entityPath, sitePath } from '../lib/site';
import pathways from '../data/pathways.json';
import AtlasOverview from './AtlasOverview';
import PathwayFigure from './PathwayFigure';

export default function GraphMapIsland() {
  const model = useRef<GraphIndex>();
  const [data, setData] = useState<GraphIndex>();
  const [error, setError] = useState('');
  const [query, setQuery] = useState('');
  const [showMatches, setShowMatches] = useState(false);
  const [view, setView] = useState<View>({ layer: 'overview' });
  const [partnerQuery, setPartnerQuery] = useState('');
  const [partnerLimit, setPartnerLimit] = useState(10);
  const currentView = useRef<View>({ layer: 'overview' });
  const queryInput = useRef<HTMLInputElement>(null);

  const focus = (requested: View, save = true) => {
    const index = model.current;
    if (!index) return;
    const id = requested.id && index.entities.has(requested.id) ? requested.id : undefined;
    const link = requested.edge && index.byId.get(requested.edge);
    const edge = id && link && (link.from === id || link.to === id)
      && (requested.layer === 'overview' || (link.kind === 'interaction') === (requested.layer === 'interactions'))
      ? link.id : undefined;
    const next = { layer: requested.layer, id, edge };
    currentView.current = next;
    setView(next);
    if (!save) return;
    const url = new URL(location.href);
    url.searchParams.set('view', 'atlas');
    for (const [key, value] of Object.entries({ node: id, edge, layer: next.layer === 'overview' ? undefined : next.layer })) {
      if (value) url.searchParams.set(key, value);
      else url.searchParams.delete(key);
    }
    if (url.href !== location.href) history.pushState(null, '', url);
  };

  useEffect(() => { setPartnerQuery(''); setPartnerLimit(10); }, [view.id, view.layer]);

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
      focus({ layer, id: params.get('node') ?? undefined, edge: params.get('edge') ?? undefined }, false);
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
  const matches = q && data ? [...data.entities.values()].flatMap(entity => {
    const label = entity.label.toLowerCase();
    const terms = [entity.id, entity.name ?? '', ...(entity.aliases ?? []), ...Object.values(entity.ids ?? {})]
      .map(term => term.toLowerCase());
    const rank = label === q ? 0 : terms.includes(q) ? 1
      : label.startsWith(q) ? 2 : terms.some(term => term.includes(q)) || label.includes(q) ? 3 : -1;
    return rank < 0 ? [] : [{ entity, rank }];
  }).sort((a, b) => a.rank - b.rank || a.entity.label.localeCompare(b.entity.label)).slice(0, 6) : [];
  const { layer, id: selected, edge: selectedEdge } = view;
  const active = selected ? data?.entities.get(selected) : undefined;
  const connections = layerConnections(selected ? data?.connected.get(selected) ?? [] : [], layer);
  const inspected = connections.find(({ link }) => link.id === selectedEdge);
  const filter = partnerQuery.trim().toLowerCase();
  const shown = connections.filter(({ entity, link }) =>
    [entity.label, entity.name, ...(entity.aliases ?? []), relationLabel(link)].some(term => term?.toLowerCase().includes(filter)));
  const genes = data ? [...data.entities.values()].filter(e => e.type === 'Gene').length : 0;
  const choose = (id: string) => {
    focus({ layer, id });
    setQuery(data?.entities.get(id)?.label ?? '');
    setShowMatches(false);
  };
  const figure = active && atlasFigure(active, connections, inspected);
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
        <span><strong>{genes.toLocaleString('en-US')}</strong> genes</span>
        <span><strong>{data.records.toLocaleString('en-US')}</strong> source records</span>
      </>}</div>
      {active && <label className="map-layer">Show <select value={layer} onChange={event =>
        focus({ ...view, layer: event.target.value as Layer })}>
        <option value="overview">All relationship types</option>
        <option value="interactions">Physical associations</option>
        <option value="aging">Aging records</option>
      </select></label>}
    </div>

    <div className={`graph-workspace${active ? ' has-selection' : ''}`}>
      <div className="graph-stage">
        {active && figure ? <>
          <div className="stage-caption">
            <button type="button" onClick={() => { focus({ layer }); setQuery(''); }}>Pathway overview</button>
            <p>{inspected ? relationLabel(inspected.link)
              : `${Math.min(diagramLimit, connections.length)} of ${connections.length} connections shown`}</p>
          </div>
          <PathwayFigure title={`${active.label} connections`} source="HALO gene atlas"
            nodes={figure.nodes} edges={figure.edges} active={selectedEdge ?? active.id} wide
            onNode={id => { const partner = figure.partners.get(id); if (partner) choose(partner); }}
            onEdge={edge => focus({ layer, id: active.id, edge })} />
          <a className="map-jump" href="#map-selection">{active.label} details ↓</a>
        </> : <>
          <AtlasOverview />
          <p className="stage-note">Select a node or reaction to open its pathway and sources.</p>
          {!data && (error ? <p role="alert">{error} <a href={sitePath('explorer/')}>Browse genes</a></p>
            : <p role="status">Loading genes…</p>)}
        </>}
      </div>
      {active && <section className="map-inspector" id="map-selection" aria-labelledby="map-selection-title">
        <div className="inspector-header">
          <div>
            <h2 id="map-selection-title">{active.label}</h2>
            {active.name && <p>{active.name}</p>}
          </div>
          <button type="button" aria-label="Clear selection" onClick={() => {
            focus({ layer }); setQuery(''); queryInput.current?.focus(); setShowMatches(false);
          }}>×</button>
        </div>
        <a className="inspector-evidence" href={entityPath(active.id)}>Open records for {active.label}</a>
        {!!pathwayLinks.length && <ul className="atlas-pathway-links">{pathwayLinks.map(path => <li key={path.id}>
          <a href={sitePath(`?pathway=${path.id}&molecule=${path.node}`)}>{path.title}</a>
        </li>)}</ul>}
        {inspected && <PairPreview key={inspected.link.id} id={active.id} from={active.label}
          to={inspected.entity.label} record={inspected.link} clear={() => focus({ layer, id: active.id })}
          explore={() => choose(inspected.entity.id)} />}
        <section className="map-partners" aria-labelledby="map-partners-title">
          <h3 id="map-partners-title">{active.label} connections <span>({connections.length})</span></h3>
          {!!connections.length && <label className="map-sr-only" htmlFor="map-partner-query">Filter connections</label>}
          {!!connections.length && <input id="map-partner-query" type="search" placeholder="Search gene or relationship" value={partnerQuery} onChange={event => {
            setPartnerQuery(event.target.value);
            setPartnerLimit(10);
          }} />}
          {!connections.length ? <p>No published connections for this view.</p>
            : !shown.length ? <p>No matching connections.</p>
            : <table aria-label={`${active.label} connections`}>
              <thead><tr><th scope="col">Connection</th><th scope="col">Records</th></tr></thead>
              <tbody>{shown.slice(0, partnerLimit).map(({ entity, link }) => <tr key={link.id}>
                <td><button type="button" aria-pressed={selectedEdge === link.id}
                  onClick={() => focus({ layer, id: active.id, edge: link.id })}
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
  const [papers, setPapers] = useState<Evidence[] | null>(null);
  const [error, setError] = useState(false);
  useEffect(() => {
    if (record.kind !== 'interaction') return;
    let active = true;
    api.entity(id).then(data => {
      const match = data.relations.find(relation => relation.id === record.id);
      if (!match) throw new Error('Records for this pair are unavailable.');
      const unique = new Map<string, Evidence>();
      for (const item of match.evidence) if (item.pmid && !unique.has(item.pmid)) unique.set(item.pmid, item);
      if (active) setPapers([...unique.values()].slice(0, 3));
    }).catch(() => { if (active) setError(true); });
    return () => { active = false; };
  }, [id, record]);
  if (record.kind !== 'interaction') {
    return <section className="pair-preview" aria-label="Selected relationship">
      <div className="inspector-header"><h3>{from} and {to}</h3>
        <button type="button" aria-label="Clear pair preview" onClick={clear}>×</button></div>
      <p>{relationLabel(record)} ({record.records} {record.records === 1 ? 'record' : 'records'})</p>
      {record.kind === 'genage' && <p>GenAge lists the gene in its human aging catalogue.</p>}
      {record.kind === 'cellage' && <p>CellAge records effects observed in senescence studies. Open the gene’s records for the reported outcome and cell context.</p>}
      <a href={entityPath(record.from, record.kind === 'cellage' ? undefined : record.id)}>Open source records</a>
    </section>;
  }
  return <section className="pair-preview" aria-label="Selected interaction">
    <div className="inspector-header"><h3>{from} and {to}</h3>
      <button type="button" aria-label="Clear pair preview" onClick={clear}>×</button></div>
    <p>BioGRID physical association ({record.publications} {record.publications === 1 ? 'paper' : 'papers'})</p>
    <p>Assays can report direct binding or association within a complex. The paper count shows how many studies are listed.</p>
    {error ? <p role="status">Unable to load the paper preview.</p> : !papers ? <p role="status">Loading papers…</p>
      : <ul>{papers.map(paper => <li key={paper.pmid}>
        <a href={`https://pubmed.ncbi.nlm.nih.gov/${paper.pmid}/`} target="_blank" rel="noreferrer">{paper.publication_author || `PMID ${paper.pmid}`}</a>
        <span>{paper.experimental_method}</span>
      </li>)}</ul>}
    <div className="pair-actions"><a href={entityPath(id, record.id)}>View all {record.records} records</a>
      <button type="button" onClick={explore}>Explore {to}</button></div>
  </section>;
}
