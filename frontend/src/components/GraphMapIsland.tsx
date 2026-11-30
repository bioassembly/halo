import { useEffect, useMemo, useRef, useState } from 'react';
import type { Core, StylesheetStyle } from 'cytoscape';
import { api, type Evidence, type MapRelation, type MapSnapshot } from '../lib/api';
import { mapElements, placeNeighbors, placeOverview } from '../lib/graphLayout';
import { entityPath, sitePath } from '../lib/site';

const mapStyle: StylesheetStyle[] = [
  { selector: 'node', style: { width: 6, height: 6, 'background-color': '#a3b4bd' } },
  { selector: 'node[kind = "cellage"]', style: { 'background-color': '#64aef5' } },
  { selector: 'node[kind = "genage"]', style: { 'background-color': '#f6ba67' } },
  { selector: 'node[kind = "both"]', style: { 'background-color': '#50dfb3', width: 8, height: 8 } },
  { selector: 'node[kind = "other"][type = "Hallmark"]', style: { shape: 'round-rectangle', width: 11, height: 11 } },
  { selector: 'node[kind $= "-hub"]', style: {
    width: 24, height: 24, label: 'data(label)', color: '#e9f4fc',
    'font-size': 26, 'font-weight': 'bold', 'text-valign': 'bottom', 'text-margin-y': 10,
    'text-background-color': '#0b1723', 'text-background-opacity': 0.92, 'text-background-padding': '5px',
    'border-color': '#b6dfff', 'border-width': 2
  } },
  { selector: 'node[kind = "cellage-hub"]', style: { 'background-color': '#64aef5' } },
  { selector: 'node[kind = "genage-hub"]', style: { 'background-color': '#f6ba67', 'border-color': '#ffd79d' } },
  { selector: 'edge', style: { width: 1, 'curve-style': 'straight', 'line-color': '#a3b4bd', opacity: 0.22 } },
  { selector: 'edge[kind = "cellage"]', style: { 'line-color': '#64aef5' } },
  { selector: 'edge[kind = "genage"]', style: { 'line-color': '#f6ba67' } },
  { selector: 'edge[kind = "interaction"]', style: { 'line-color': '#d7a5ff', opacity: 0.27 } },
  { selector: '.dim', style: { opacity: 0.11 } },
  { selector: 'edge.dim[kind = "interaction"]', style: { opacity: 0.035 } },
  { selector: 'edge.trace', style: { opacity: 0.95, width: 2 } },
  { selector: '.filtered', style: { display: 'none' } },
  { selector: 'node.neighbor', style: {
    width: 12, height: 12, label: 'data(label)', color: '#e9f4fc', 'font-size': 13,
    'min-zoomed-font-size': 9, 'text-max-width': '104px', 'text-wrap': 'wrap',
    'text-outline-width': 3, 'text-outline-color': '#0a1620', 'text-valign': 'bottom', 'text-margin-y': 5
  } },
  { selector: 'node.focus-node', style: {
    opacity: 1, width: 15, height: 15, label: 'data(label)', color: '#ffffff',
    'font-size': 21, 'font-weight': 'bold', 'border-color': '#fff', 'border-width': 2,
    'text-valign': 'top', 'text-margin-y': -10,
    'text-background-color': '#0b1723', 'text-background-opacity': 1, 'text-background-padding': '5px',
    'z-index': 2
  } }
];

type Layer = 'overview' | 'interactions' | 'aging';

function showGraph(cy: Core, layer: Layer, id?: string, edgeId?: string) {
  const interactions = cy.edges('[kind = "interaction"]');
  const node = id ? cy.getElementById(id) : cy.collection();
  const edge = edgeId ? cy.getElementById('link:' + edgeId) : cy.collection();
  cy.batch(() => {
    cy.elements().removeClass('dim focus-node trace filtered neighbor');
    if (layer === 'interactions') {
      cy.edges().difference(interactions).addClass('filtered');
      cy.nodes().difference(interactions.connectedNodes().union(node)).addClass('filtered');
    }
    if (layer === 'overview') interactions.difference(node.connectedEdges()).addClass('filtered');
    if (layer === 'aging') interactions.addClass('filtered');
    if (node.data('type') !== 'Gene') placeOverview(cy.nodes(), cy.width() < 620);
    if (node.length) {
      const nearby = edge.length ? edge : node.connectedEdges().not('.filtered');
      const neighbors = nearby.connectedNodes().union(node);
      const outside = cy.elements().difference(nearby.union(neighbors));
      if (node.data('type') === 'Gene') {
        outside.addClass('filtered');
        placeNeighbors(neighbors.nodes(), node.id());
        neighbors.addClass('neighbor');
      } else outside.addClass('dim');
      (edge.length ? neighbors : node).addClass('focus-node');
      nearby.addClass('trace');
    }
  });
  const visible = cy.elements().not('.filtered, .dim');
  if (visible.length) {
    cy.fit(visible, node.length ? 58 : 32);
    if (node.data('type') === 'Gene' && cy.zoom() > 1.35) {
      cy.zoom({ level: 1.35, renderedPosition: { x: cy.width() / 2, y: cy.height() / 2 } });
    }
  }
}

export default function GraphMapIsland() {
  const canvas = useRef<HTMLDivElement>(null);
  const graph = useRef<Core>();
  const [data, setData] = useState<MapSnapshot | null>(null);
  const [error, setError] = useState('');
  const [query, setQuery] = useState('');
  const [showMatches, setShowMatches] = useState(false);
  const [selected, setSelected] = useState<string>();
  const [selectedEdge, setSelectedEdge] = useState<string>();
  const [layer, setLayer] = useState<Layer>('overview');
  const [partnerQuery, setPartnerQuery] = useState('');
  const [partnerLimit, setPartnerLimit] = useState(10);
  const currentView = useRef<{ layer: Layer; id?: string; edge?: string }>({ layer: 'overview' });
  const queryInput = useRef<HTMLInputElement>(null);

  const focus = (id?: string, edge?: string, save = true) => {
    const cy = graph.current;
    if (!cy) return;
    if (id && !cy.getElementById(id).isNode()) id = undefined;
    if (edge) {
      const link = cy.getElementById('link:' + edge);
      if (currentView.current.layer === 'aging' || !link.isEdge() || link.data('kind') !== 'interaction'
        || (link.source().id() !== id && link.target().id() !== id)) edge = undefined;
    }
    currentView.current = { ...currentView.current, id, edge };
    showGraph(cy, currentView.current.layer, id, edge);
    setSelected(id);
    setSelectedEdge(edge);
    if (!save) return;
    const url = new URL(location.href);
    if (id) url.searchParams.set('node', id);
    else url.searchParams.delete('node');
    if (edge) url.searchParams.set('edge', edge);
    else url.searchParams.delete('edge');
    const layer = currentView.current.layer;
    if (layer === 'overview') url.searchParams.delete('layer');
    else url.searchParams.set('layer', layer);
    if (url.href !== location.href) history.pushState(null, '', url);
  };

  useEffect(() => { setPartnerQuery(''); setPartnerLimit(10); }, [selected]);

  useEffect(() => {
    let ended = false;
    let size: ResizeObserver | undefined;
    Promise.all([api.map(), import('cytoscape')]).then(([snapshot, { default: cytoscape }]) => {
      if (ended || !canvas.current) return;
      const mount = canvas.current;
      const cy = cytoscape({
        container: mount,
        elements: mapElements(snapshot),
        style: mapStyle,
        layout: { name: 'preset', padding: 32 },
        minZoom: 0.04, maxZoom: 5, autoungrabify: true, boxSelectionEnabled: false,
        autounselectify: true, pixelRatio: 1, hideEdgesOnViewport: true
      });
      graph.current = cy;
      cy.on('tap', 'node', event => focus(event.target.id()));
      cy.on('tap', 'edge', event => {
        const edge = event.target;
        if (edge.data('kind') !== 'interaction') return;
        const id = currentView.current.id === edge.target().id() ? edge.target().id() : edge.source().id();
        focus(id, edge.data('record'));
      });
      restore();
      window.addEventListener('popstate', restore);
      size = new ResizeObserver(() => {
        cy.resize();
        const { layer, id, edge } = currentView.current;
        showGraph(cy, layer, id, edge);
      });
      size.observe(mount);
      setData(snapshot);
    }).catch(() => { if (!ended) setError('Unable to load the graph.'); });
    function restore() {
      const params = new URLSearchParams(location.search);
      const saved = params.get('layer');
      const layer = saved === 'aging' || saved === 'interactions' ? saved : 'overview';
      currentView.current.layer = layer;
      setLayer(layer);
      focus(params.get('node') ?? undefined, params.get('edge') ?? undefined, false);
      const node = currentView.current.id;
      setQuery(node ? graph.current?.getElementById(node).data('label') ?? '' : '');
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

  const { labels, adjacency, recordCount } = useMemo(() => {
    const labels = new Map(data?.entities.map(entity => [entity.id, entity]));
    const adjacency = new Map<string, MapRelation[]>();
    let recordCount = 0;
    for (const relation of data?.relations ?? []) {
      recordCount += relation.records;
      for (const endpoint of new Set([relation.from, relation.to])) {
        if (!adjacency.has(endpoint)) adjacency.set(endpoint, []);
        adjacency.get(endpoint)!.push(relation);
      }
    }
    return { labels, adjacency, recordCount };
  }, [data]);

  const q = query.trim().toLowerCase();
  const matches = q && data ? data.entities.flatMap(entity => {
    const label = entity.label.toLowerCase();
    const terms = [entity.id, entity.name ?? '', ...(entity.aliases ?? []), ...Object.values(entity.ids ?? {})]
      .map(term => term.toLowerCase());
    const rank = label === q ? 0 : terms.includes(q) ? 1
      : label.startsWith(q) ? 2 : terms.some(term => term.includes(q)) || label.includes(q) ? 3 : -1;
    return rank < 0 ? [] : [{ entity, rank }];
  }).sort((a, b) => a.rank - b.rank || a.entity.label.localeCompare(b.entity.label)).slice(0, 6) : [];
  const active = selected ? labels.get(selected) : undefined;
  const records = selected ? adjacency.get(selected) ?? [] : [];
  const partners = records.filter(record => record.extraction_method === 'biogrid_release').map(record => {
    const entity = labels.get(record.from === selected ? record.to : record.from)!;
    return { entity, record };
  }).sort((a, b) => b.record.publications - a.record.publications || a.entity.label.localeCompare(b.entity.label));
  const visiblePartners = partners.filter(({ entity }) =>
    [entity.label, entity.name, ...(entity.aliases ?? [])].some(term => term?.toLowerCase().includes(partnerQuery.trim().toLowerCase())));
  const inspected = partners.find(({ record }) => record.id === selectedEdge);
  const genes = data?.entities.filter(e => e.type === 'Gene').length ?? 0;
  const choose = (id: string) => {
    focus(id);
    setQuery(labels.get(id)?.label ?? '');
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
        <span><strong>{recordCount.toLocaleString('en-US')}</strong> evidence records</span>
      </>}</div>
      <label className="map-layer">Show <select value={layer} disabled={!data} onChange={event => {
        const next = event.target.value as Layer;
        currentView.current.layer = next;
        setLayer(next);
        focus(selected);
      }}>
        <option value="overview">Overview</option>
        <option value="interactions">Physical interactions</option>
        <option value="aging">GenAge and CellAge</option>
      </select></label>
    </div>

    <div className={`graph-workspace${active ? ' has-selection' : ''}`}>
      <div className="graph-stage">
        <div className="graph-canvas" ref={canvas} role="img" aria-label={data
          ? `Graph with ${data.entities.length} nodes and ${recordCount} evidence records`
          : 'Aging graph map'} />
        {!data && <div className="map-placeholder">
          {error ? <p role="alert">{error} <a href={sitePath('explorer/')}>Browse genes</a></p>
            : <p role="status">Loading graph…</p>}
        </div>}
        {active && <a className="map-jump" href="#map-selection">{active.label} details ↓</a>}
        {data && <div className="map-controls" aria-label="Map controls">
          <button type="button" aria-label="Zoom in" onClick={() => zoom(1.35)}>+</button>
          <button type="button" aria-label="Zoom out" onClick={() => zoom(1 / 1.35)}>−</button>
          <button type="button" onClick={() => focus()}>Fit map</button>
        </div>}
      </div>
      {active && <section className="map-inspector" id="map-selection" aria-labelledby="map-selection-title">
        <div className="inspector-header">
          <div>
            <h2 id="map-selection-title">{active.label}</h2>
            {active.name && <p>{active.name}</p>}
          </div>
          <button type="button" aria-label="Clear selection" onClick={() => { focus(); queryInput.current?.focus(); setShowMatches(false); }}>×</button>
        </div>
        <a className="inspector-evidence" href={entityPath(active.id)}>Read evidence for {active.label}</a>
        {inspected && <PairPreview key={inspected.record.id} id={active.id} from={active.label}
          to={inspected.entity.label} record={inspected.record} clear={() => focus(active.id)}
          explore={() => choose(inspected.entity.id)} />}
        {active.type === 'Gene' && <section className="map-partners" aria-labelledby="map-partners-title">
          <h3 id="map-partners-title">{active.label} interaction partners <span>({partners.length})</span></h3>
          {!!partners.length && <label className="map-sr-only" htmlFor="map-partner-query">Filter partners</label>}
          {!!partners.length && <input id="map-partner-query" type="search" placeholder="Filter partners" value={partnerQuery} onChange={event => {
            setPartnerQuery(event.target.value);
            setPartnerLimit(10);
          }} />}
          {!partners.length ? <p>No BioGRID partners in this release.</p>
            : !visiblePartners.length ? <p>No matching partners.</p>
            : <ul>{visiblePartners.slice(0, partnerLimit).map(({ entity, record }) => <li key={record.id}>
              <button type="button" aria-pressed={selectedEdge === record.id} onClick={() => {
                if (layer === 'aging') { currentView.current.layer = 'overview'; setLayer('overview'); }
                focus(active.id, record.id);
              }} aria-label={`Preview ${active.label} and ${entity.label}`}>{entity.label}</button>
              <a href={entityPath(active.id, record.id)} aria-label={`Read ${active.label} and ${entity.label} interaction evidence`}>
                {record.publications} {record.publications === 1 ? 'paper' : 'papers'} ↗
              </a>
            </li>)}</ul>}
          {visiblePartners.length > partnerLimit && <button type="button" onClick={() => setPartnerLimit(partnerLimit + 10)}>Show more partners</button>}
        </section>}
      </section>}
    </div>

    <div className="map-footer">
      <ul className="map-legend" aria-label="Map legend">
        <li><i className="cellage" />CellAge</li>
        <li><i className="genage" />GenAge</li>
        <li><i className="both" />GenAge and CellAge</li>
        <li><i className="interaction" />BioGRID interaction</li>
        <li><i className="hallmark" />Other hallmarks</li>
      </ul>
      <span className="map-hint">Drag to pan. Select a node to inspect its evidence.</span>
    </div>
  </section>;
}

function PairPreview({ id, from, to, record, clear, explore }: {
  id: string; from: string; to: string; record: MapRelation; clear: () => void; explore: () => void;
}) {
  const [papers, setPapers] = useState<Evidence[] | null>(null);
  const [error, setError] = useState(false);
  useEffect(() => {
    let active = true;
    api.entity(id).then(data => {
      const match = data.relations.find(relation => relation.id === record.id);
      if (!match) throw new Error('Pair evidence is unavailable.');
      const unique = new Map<string, Evidence>();
      for (const item of match.evidence) if (item.pmid && !unique.has(item.pmid)) unique.set(item.pmid, item);
      if (active) setPapers([...unique.values()].slice(0, 3));
    }).catch(() => { if (active) setError(true); });
    return () => { active = false; };
  }, [id, record.id]);
  return <section className="pair-preview" aria-label="Selected interaction">
    <div className="inspector-header"><h3>{from} and {to}</h3>
      <button type="button" aria-label="Clear pair preview" onClick={clear}>×</button></div>
    <p>BioGRID physical interaction ({record.publications} {record.publications === 1 ? 'paper' : 'papers'})</p>
    {error ? <p role="status">Unable to load the paper preview.</p> : !papers ? <p role="status">Loading papers…</p>
      : <ul>{papers.map(paper => <li key={paper.pmid}>
        <a href={`https://pubmed.ncbi.nlm.nih.gov/${paper.pmid}/`} target="_blank" rel="noreferrer">{paper.publication_author || `PMID ${paper.pmid}`}</a>
        <span>{paper.experimental_method}</span>
      </li>)}</ul>}
    <div className="pair-actions"><a href={entityPath(id, record.id)}>View all {record.records} records</a>
      <button type="button" onClick={explore}>Explore {to}</button></div>
  </section>;
}
