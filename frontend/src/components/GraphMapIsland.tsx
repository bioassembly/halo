import { useEffect, useRef, useState } from 'react';
import type { Core, StylesheetStyle } from 'cytoscape';
import { api, type Evidence } from '../lib/api';
import { diagramLimit, indexGraph, layerConnections, relationLabel, viewElements } from '../lib/graphLayout';
import type { GraphIndex, Layer, MapLink, View } from '../lib/graphLayout';
import { entityPath, sitePath } from '../lib/site';

const mapStyle: StylesheetStyle[] = [
  { selector: 'node', style: { width: 6, height: 6, 'background-color': '#677d90' } },
  { selector: 'node[category = "cellage"]', style: { 'background-color': '#2c7391' } },
  { selector: 'node[category = "genage"]', style: { 'background-color': '#ad661c' } },
  { selector: 'node[category = "both"]', style: { 'background-color': '#247461' } },
  { selector: 'node[type = "Hallmark"], node[type = "EvidenceSource"]', style: { shape: 'round-rectangle' } },
  { selector: '.coverage-caption', style: {
    width: 1, height: 1, 'background-opacity': 0, label: 'data(label)', 'text-wrap': 'wrap',
    'font-weight': 'bold', 'font-size': 14, color: '#24394f', events: 'no'
  } },
  { selector: '.coverage-caption.portrait', style: { 'font-size': 16 } },
  { selector: '.coverage-node.hover', style: {
    label: 'data(label)', 'font-size': 13, 'font-weight': 'bold', color: '#183651', 'text-valign': 'top',
    'text-margin-y': -5, 'text-outline-width': 4, 'text-outline-color': '#fbfcfd', 'z-index': 3
  } },
  { selector: 'edge', style: { width: 1.5, 'curve-style': 'bezier', 'line-color': '#72569c' } },
  { selector: 'edge[kind = "cellage"]', style: { 'line-color': '#2c7391', 'line-style': 'dotted', width: 2 } },
  { selector: 'edge[kind = "genage"]', style: { 'line-color': '#ad661c', 'line-style': 'dashed' } },
  { selector: 'edge[kind = "other"]', style: { 'line-color': '#677d90' } },
  { selector: 'node.neighbor, node.focus-node', style: {
    width: 15, height: 15, label: 'data(label)', color: '#1c3247', 'font-size': 14,
    'text-max-width': '100px', 'text-wrap': 'wrap', 'text-outline-width': 3, 'text-outline-color': '#fff',
    'text-valign': 'bottom', 'text-margin-y': 5, 'border-width': 1, 'border-color': '#fff'
  } },
  { selector: 'node.focus-node', style: {
    width: 20, height: 20, 'font-size': 17, 'font-weight': 'bold', 'text-valign': 'top',
    'text-margin-y': -6, 'border-color': '#172e44', 'border-width': 2, 'z-index': 2
  } }
];

function fitGraph(cy: Core, focused: boolean) {
  cy.fit(undefined, focused ? 37 : 28);
  if (focused && cy.zoom() > 1.45) {
    cy.zoom({ level: 1.45, renderedPosition: { x: cy.width() / 2, y: cy.height() / 2 } });
  }
}

function drawGraph(cy: Core, index: GraphIndex, view: View) {
  const elements = viewElements(index, view, cy.width() < 620);
  cy.batch(() => {
    cy.remove(cy.elements());
    cy.add(elements);
  });
  fitGraph(cy, Boolean(view.id));
}

export default function GraphMapIsland() {
  const canvas = useRef<HTMLDivElement>(null);
  const graph = useRef<Core>();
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
    const cy = graph.current;
    const index = model.current;
    if (!cy || !index) return;
    const id = requested.id && index.entities.has(requested.id) ? requested.id : undefined;
    const link = requested.edge && index.byId.get(requested.edge);
    const edge = id && link && (link.from === id || link.to === id)
      && (requested.layer === 'overview' || (link.kind === 'interaction') === (requested.layer === 'interactions'))
      ? link.id : undefined;
    const next = { layer: requested.layer, id, edge };
    currentView.current = next;
    setView(next);
    drawGraph(cy, index, next);
    if (!save) return;
    const url = new URL(location.href);
    for (const [key, value] of Object.entries({ node: id, edge, layer: next.layer === 'overview' ? undefined : next.layer })) {
      if (value) url.searchParams.set(key, value);
      else url.searchParams.delete(key);
    }
    if (url.href !== location.href) history.pushState(null, '', url);
  };

  useEffect(() => { setPartnerQuery(''); setPartnerLimit(10); }, [view.id, view.layer]);

  useEffect(() => {
    let ended = false;
    let size: ResizeObserver | undefined;
    Promise.all([api.map(), import('cytoscape')]).then(([snapshot, { default: cytoscape }]) => {
      if (ended || !canvas.current) return;
      const index = indexGraph(snapshot);
      model.current = index;
      const cy = cytoscape({
        container: canvas.current, style: mapStyle, layout: { name: 'preset', fit: false },
        minZoom: 0.04, maxZoom: 5, autoungrabify: true, boxSelectionEnabled: false,
        autounselectify: true, pixelRatio: 1, hideEdgesOnViewport: true
      });
      graph.current = cy;
      cy.on('mouseover', 'node.coverage-node', event => event.target.addClass('hover'));
      cy.on('mouseout', 'node.coverage-node', event => event.target.removeClass('hover'));
      cy.on('tap', 'node', event => {
        const { layer } = currentView.current;
        if (index.entities.has(event.target.id())) focus({ layer, id: event.target.id() });
      });
      cy.on('tap', 'edge', event => {
        const edge = event.target;
        const { layer, id } = currentView.current;
        focus({ layer, id, edge: edge.data('record') });
      });
      restore();
      window.addEventListener('popstate', restore);
      let vertical = cy.width() < 620;
      size = new ResizeObserver(() => {
        cy.resize();
        const next = cy.width() < 620;
        if (next !== vertical && !currentView.current.id) drawGraph(cy, index, currentView.current);
        else fitGraph(cy, Boolean(currentView.current.id));
        vertical = next;
      });
      size.observe(canvas.current);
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
      size?.disconnect();
      graph.current?.destroy();
      graph.current = undefined;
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
  const zoom = (factor: number) => {
    const cy = graph.current;
    if (!cy) return;
    cy.zoom({ level: cy.zoom() * factor, renderedPosition: { x: cy.width() / 2, y: cy.height() / 2 } });
  };

  return <section className="graph-panel" aria-label="Full graph map">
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
          <button disabled={!matches.length}>Find on map</button>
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
        <span><strong>{data.records.toLocaleString('en-US')}</strong> evidence records</span>
      </>}</div>
      <label className="map-layer">Show <select value={layer} disabled={!data} onChange={event =>
        focus({ ...view, layer: event.target.value as Layer })}>
        <option value="overview">All evidence types</option>
        <option value="interactions">Physical associations</option>
        <option value="aging">Aging evidence</option>
      </select></label>
    </div>

    <div className={`graph-workspace${active ? ' has-selection' : ''}`}>
      <div className="graph-stage">
        <div className="graph-canvas" ref={canvas} role="img" aria-label={data
          ? active ? `${active.label} connection diagram` : `Coverage map with ${layer === 'interactions' ? data.interacting.size : data.entities.size} entities`
          : 'Aging graph map'} />
        {data && <p className="stage-caption">{inspected ? relationLabel(inspected.link) : active
          ? `${Math.min(diagramLimit, connections.length)} of ${connections.length} connections shown`
          : 'Select an entity to see its connections.'}</p>}
        {!data && <div className="map-placeholder">
          {error ? <p role="alert">{error} <a href={sitePath('explorer/')}>Browse genes</a></p>
            : <p role="status">Loading graph…</p>}
        </div>}
        {active && <a className="map-jump" href="#map-selection">{active.label} details ↓</a>}
        {data && <div className="map-controls" aria-label="Map controls">
          <button type="button" aria-label="Zoom in" onClick={() => zoom(1.35)}>+</button>
          <button type="button" aria-label="Zoom out" onClick={() => zoom(1 / 1.35)}>−</button>
          <button type="button" onClick={() => { focus({ layer }); setQuery(''); }}>Fit map</button>
        </div>}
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
        <a className="inspector-evidence" href={entityPath(active.id)}>Read evidence for {active.label}</a>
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
              <thead><tr><th scope="col">Connection</th><th scope="col">Evidence</th></tr></thead>
              <tbody>{shown.slice(0, partnerLimit).map(({ entity, link }) => <tr key={link.id}>
                <td><button type="button" aria-pressed={selectedEdge === link.id}
                  onClick={() => focus({ layer, id: active.id, edge: link.id })}
                  aria-label={`Preview ${active.label} and ${entity.label}`}>{entity.label}</button>
                  <span><i className={`line-key ${link.kind}`} />{relationLabel(link)}</span></td>
                <td><a href={entityPath(link.kind === 'interaction' ? active.id : link.from, link.kind === 'cellage' ? undefined : link.id)}
                  aria-label={`Read evidence for ${active.label} and ${entity.label}`}>
                  {link.kind === 'interaction' ? `${link.publications} ${link.publications === 1 ? 'paper' : 'papers'}`
                    : `${link.records} ${link.records === 1 ? 'record' : 'records'}`}
                </a></td>
              </tr>)}</tbody>
            </table>}
          {shown.length > partnerLimit && <button type="button" onClick={() => setPartnerLimit(partnerLimit + 10)}>Show more connections</button>}
        </section>
      </section>}
    </div>

    <div className="map-footer">
      {active ? <ul className="map-legend" aria-label="Relationship legend">
        <li><i className="line-key interaction" />BioGRID physical association</li>
        <li><i className="line-key cellage" />CellAge observation</li>
        <li><i className="line-key genage" />GenAge listing</li>
        <li className="node-key">Gene colors <i className="dot cellage" />CellAge only <i className="dot both" />Both <i className="dot genage" />GenAge only</li>
      </ul> : <span className="map-hint">Each mark represents one entity, grouped by source membership.</span>}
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
      if (!match) throw new Error('Pair evidence is unavailable.');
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
      {record.kind === 'cellage' && <p>CellAge records effects observed in senescence studies. Read the gene’s evidence for the reported outcome and cell context.</p>}
      <a href={entityPath(record.from, record.kind === 'cellage' ? undefined : record.id)}>Read the source evidence</a>
    </section>;
  }
  return <section className="pair-preview" aria-label="Selected interaction">
    <div className="inspector-header"><h3>{from} and {to}</h3>
      <button type="button" aria-label="Clear pair preview" onClick={clear}>×</button></div>
    <p>BioGRID physical association ({record.publications} {record.publications === 1 ? 'paper' : 'papers'})</p>
    <p>Assays can report direct binding, association within a complex, or other physical evidence. Paper counts describe the size of the evidence set.</p>
    {error ? <p role="status">Unable to load the paper preview.</p> : !papers ? <p role="status">Loading papers…</p>
      : <ul>{papers.map(paper => <li key={paper.pmid}>
        <a href={`https://pubmed.ncbi.nlm.nih.gov/${paper.pmid}/`} target="_blank" rel="noreferrer">{paper.publication_author || `PMID ${paper.pmid}`}</a>
        <span>{paper.experimental_method}</span>
      </li>)}</ul>}
    <div className="pair-actions"><a href={entityPath(id, record.id)}>View all {record.records} records</a>
      <button type="button" onClick={explore}>Explore {to}</button></div>
  </section>;
}
