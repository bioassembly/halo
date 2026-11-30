import { useEffect, useRef, useState } from 'react';
import type { Core, StylesheetStyle } from 'cytoscape';
import { api, type GraphSnapshot } from '../lib/api';
import { mapElements } from '../lib/graphLayout';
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
  { selector: '.dim', style: { opacity: 0.11 } },
  { selector: 'edge.trace', style: { opacity: 0.95, width: 2 } },
  { selector: 'node.focus-node', style: {
    opacity: 1, width: 15, height: 15, label: 'data(label)', color: '#ffffff',
    'font-size': 21, 'font-weight': 'bold', 'border-color': '#fff', 'border-width': 2,
    'text-valign': 'top', 'text-margin-y': -10,
    'text-background-color': '#0b1723', 'text-background-opacity': 1, 'text-background-padding': '5px',
    'z-index': 2
  } }
];

export default function GraphMapIsland() {
  const canvas = useRef<HTMLDivElement>(null);
  const graph = useRef<Core>();
  const [data, setData] = useState<GraphSnapshot | null>(null);
  const [error, setError] = useState('');
  const [query, setQuery] = useState('');
  const [showMatches, setShowMatches] = useState(false);
  const [selected, setSelected] = useState<string>();

  const focus = (id?: string, move = false) => {
    const cy = graph.current;
    if (!cy) return;
    cy.batch(() => {
      cy.elements().removeClass('dim focus-node trace');
      if (!id) return;
      const node = cy.getElementById(id);
      const neighborhood = node.closedNeighborhood();
      cy.elements().difference(neighborhood).addClass('dim');
      node.addClass('focus-node').connectedEdges().addClass('trace');
      if (move) cy.fit(neighborhood, 58);
    });
    setSelected(id);
  };

  useEffect(() => {
    let ended = false;
    let size: ResizeObserver | undefined;
    Promise.all([api.graph(), import('cytoscape')]).then(([snapshot, { default: cytoscape }]) => {
      if (ended || !canvas.current) return;
      const mount = canvas.current;
      let vertical = mount.clientWidth < 620;
      const cy = cytoscape({
        container: mount,
        elements: mapElements(snapshot, vertical),
        style: mapStyle,
        layout: { name: 'preset', padding: 32 },
        minZoom: 0.04, maxZoom: 5, autoungrabify: true, boxSelectionEnabled: false,
        autounselectify: true, pixelRatio: 1
      });
      graph.current = cy;
      cy.on('tap', 'node', event => focus(event.target.id()));
      cy.on('tap', event => { if (event.target === cy) focus(); });
      size = new ResizeObserver(() => {
        cy.resize();
        const next = mount.clientWidth < 620;
        if (next !== vertical) {
          cy.nodes().positions(node => {
            const { x, y } = node.position();
            return next ? { x: -y, y: x } : { x: y, y: -x };
          });
          vertical = next;
        }
        const active = cy.nodes('.focus-node');
        if (active.length) cy.fit(active.closedNeighborhood(), 58);
        else cy.fit(undefined, 32);
      });
      size.observe(mount);
      setData(snapshot);
    }).catch(() => { if (!ended) setError('Unable to load the graph.'); });
    return () => {
      ended = true;
      size?.disconnect();
      graph.current?.destroy();
      graph.current = undefined;
    };
  }, []);

  const q = query.trim().toLowerCase();
  const matches = q && data ? data.entities.flatMap(entity => {
    const label = entity.label.toLowerCase();
    const terms = [entity.id, entity.name ?? '', ...(entity.aliases ?? []), ...Object.values(entity.ids ?? {})]
      .map(term => term.toLowerCase());
    const rank = label === q ? 0 : terms.includes(q) ? 1
      : label.startsWith(q) ? 2 : terms.some(term => term.includes(q)) || label.includes(q) ? 3 : -1;
    return rank < 0 ? [] : [{ entity, rank }];
  }).sort((a, b) => a.rank - b.rank || a.entity.label.localeCompare(b.entity.label)).slice(0, 6) : [];
  const active = data?.entities.find(entity => entity.id === selected);
  const records = active && data ? data.relations.filter(edge => edge.from === selected || edge.to === selected).length : 0;
  const genes = data?.entities.filter(e => e.type === 'Gene').length ?? 0;
  const choose = (id: string) => {
    focus(id, true);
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
          <input id="map-query" type="search" placeholder="Gene symbol, name or ID"
            autoComplete="off" disabled={!data} value={query}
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
        <span><strong>{data.relations.length.toLocaleString('en-US')}</strong> evidence records</span>
      </>}</div>
    </div>

    <div className="graph-stage">
      <div className="graph-canvas" ref={canvas} role="img" aria-label={data
        ? `Graph with ${data.entities.length} nodes and ${data.relations.length} evidence records`
        : 'Aging graph map'} />
      {!data && <div className="map-placeholder">
        {error ? <p role="alert">{error} <a href={sitePath('explorer/')}>Browse genes</a></p>
          : <p role="status">Loading graph…</p>}
      </div>}
      {active && <div className="map-inspector">
        <div>
          <strong>{active.label}</strong>
          <a href={entityPath(active.id)}>Read evidence for {active.label} ({records} {records === 1 ? 'record' : 'records'})</a>
        </div>
        <button type="button" aria-label="Clear selection" onClick={() => focus()}>×</button>
      </div>}
      {data && <div className="map-controls" aria-label="Map controls">
        <button type="button" aria-label="Zoom in" onClick={() => zoom(1.35)}>+</button>
        <button type="button" aria-label="Zoom out" onClick={() => zoom(1 / 1.35)}>−</button>
        <button type="button" onClick={() => { focus(); graph.current?.fit(undefined, 32); }}>Fit map</button>
      </div>}
    </div>

    <div className="map-footer">
      <ul className="map-legend" aria-label="Map legend">
        <li><i className="cellage" />CellAge</li>
        <li><i className="genage" />GenAge</li>
        <li><i className="both" />Both sources</li>
        <li><i className="hallmark" />Other hallmarks</li>
      </ul>
      <span className="map-hint">Drag to pan. Select a node to inspect its evidence.</span>
    </div>
  </section>;
}
