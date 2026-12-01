import { useEffect, useRef, useState } from 'react';
import type { Core, StylesheetStyle } from 'cytoscape';
import dataset from '../data/pathways.json';
import { entityPath, sitePath } from '../lib/site';
import PathwaySpatial, { type Pathway, type Selection } from './PathwaySpatial';

type Diagram = 'spatial' | 'flat';
const reactome = (id: string) => `https://reactome.org/content/detail/${id}`;

const style: StylesheetStyle[] = [
  { selector: 'node', style: {
    shape: 'round-rectangle', width: 126, height: 48, label: 'data(label)', 'font-size': 16,
    color: '#1c344a', 'font-weight': 'bold', 'text-valign': 'center', 'text-halign': 'center',
    'text-wrap': 'wrap', 'text-max-width': '108px', 'background-color': '#edf4fa',
    'border-color': '#7a9ab2', 'border-width': 1.5
  } },
  { selector: 'node[kind = "complex"]', style: {
    shape: 'round-rectangle', 'background-color': '#e6f1ec', 'border-color': '#477e6e', 'border-width': 2.5
  } },
  { selector: 'node[kind = "event"], node[kind = "transcript"]', style: {
    'background-color': '#f6f0e3', 'border-color': '#977345'
  } },
  { selector: 'node[kind = "event"]', style: { height: 64 } },
  { selector: 'edge', style: {
    width: 1.8, 'line-color': '#315f85', 'target-arrow-color': '#315f85', 'target-arrow-shape': 'triangle',
    'curve-style': 'bezier', label: 'data(diagramLabel)', 'font-size': 13, color: '#203a53',
    'text-wrap': 'wrap', 'text-max-width': '92px', 'text-background-opacity': 1,
    'text-background-color': '#fbfcfd', 'text-background-padding': '3px', 'text-margin-y': -9
  } },
  { selector: 'edge[kind = "component"]', style: {
    'line-style': 'dashed', 'line-color': '#627889', 'target-arrow-color': '#627889', 'target-arrow-fill': 'hollow'
  } },
  { selector: 'node.current', style: { 'border-color': '#25486e', 'border-width': 3.5 } },
  { selector: 'edge.current', style: { width: 3.2, 'line-color': '#123d69', 'target-arrow-color': '#123d69', 'font-weight': 'bold' } }
];

function mark(cy: Core, selection: Selection) {
  cy.batch(() => {
    cy.elements().removeClass('current');
    const id = selection.step ?? selection.molecule;
    if (!id) return;
    const active = cy.getElementById(id);
    active.addClass('current');
    if (active.isEdge()) active.connectedNodes().addClass('current');
  });
}

export default function PathwayIsland() {
  const [pathway, setPathway] = useState<Pathway>(dataset.pathways[0]);
  const [selection, setSelection] = useState<Selection>({});
  const [diagram, setDiagram] = useState<Diagram>('spatial');
  const [ready, setReady] = useState(false);
  const [error, setError] = useState(false);
  const mount = useRef<HTMLDivElement>(null);
  const graph = useRef<Core>();
  const current = useRef<Selection>({});

  const choose = (next: Pathway, picked: Selection) => {
    current.current = picked;
    setPathway(next);
    setSelection(picked);
    const url = new URL(location.href);
    url.searchParams.delete('view');
    for (const [key, value] of Object.entries({ pathway: next.id, step: picked.step, molecule: picked.molecule })) {
      if (value) url.searchParams.set(key, value);
      else url.searchParams.delete(key);
    }
    if (url.href !== location.href) history.pushState(null, '', url);
  };

  const chooseDiagram = (next: Diagram) => {
    setDiagram(next);
    const url = new URL(location.href);
    if (next === 'flat') url.searchParams.set('diagram', next);
    else url.searchParams.delete('diagram');
    if (url.href !== location.href) history.pushState(null, '', url);
  };

  useEffect(() => {
    const restore = () => {
      const params = new URLSearchParams(location.search);
      const next = dataset.pathways.find(item => item.id === params.get('pathway')) ?? dataset.pathways[0];
      const step = next.edges.find(item => item.id === params.get('step'));
      const molecule = next.nodes.find(item => item.id === params.get('molecule'));
      const selection = step ? { step: step.id } : molecule ? { molecule: molecule.id } : {};
      current.current = selection;
      setPathway(next);
      setSelection(selection);
      setDiagram(params.get('diagram') === 'flat' ? 'flat' : 'spatial');
    };
    restore();
    setReady(true);
    window.addEventListener('popstate', restore);
    return () => window.removeEventListener('popstate', restore);
  }, []);

  useEffect(() => {
    if (!ready || diagram !== 'flat') return;
    let ended = false;
    let resize: ResizeObserver | undefined;
    setError(false);
    void import('cytoscape').then(({ default: cytoscape }) => {
      if (ended || !mount.current) return;
      const cy = cytoscape({
        container: mount.current, style, autoungrabify: true, autounselectify: true,
        boxSelectionEnabled: false, userZoomingEnabled: false, userPanningEnabled: false,
        layout: { name: 'preset', fit: false }, pixelRatio: 1,
        elements: [
          ...pathway.nodes.map(node => ({ group: 'nodes' as const, data: node })),
          ...pathway.edges.map(edge => ({ group: 'edges' as const, data: {
            ...edge, diagramLabel: edge.label, source: edge.from, target: edge.to
          } }))
        ]
      });
      graph.current = cy;
      cy.on('tap', 'node', event => choose(pathway, { molecule: event.target.id() }));
      cy.on('tap', 'edge', event => choose(pathway, { step: event.target.id() }));
      const position = () => {
        cy.resize();
        const vertical = cy.width() < 620;
        cy.batch(() => {
          cy.nodes().positions(node => {
            const column: number = node.data('column');
            const row: number = node.data('row');
            return vertical ? { x: row * 164, y: column * 156 } : { x: column * 240, y: row * 138 };
          });
          cy.edges().forEach(edge => {
            const label = edge.data('label');
            const shortLabel = { 'component of': 'subunit', phosphorylates: 'phos.' };
            edge.data('diagramLabel', vertical ? shortLabel[label as keyof typeof shortLabel] ?? label : label);
          });
        });
        cy.fit(undefined, 26);
        if (cy.zoom() > 1.2) cy.zoom({ level: 1.2, renderedPosition: { x: cy.width() / 2, y: cy.height() / 2 } });
      };
      position();
      mark(cy, current.current);
      resize = new ResizeObserver(position);
      resize.observe(mount.current);
    }).catch(() => { if (!ended) setError(true); });
    return () => {
      ended = true;
      resize?.disconnect();
      graph.current?.destroy();
      graph.current = undefined;
    };
  }, [pathway, ready, diagram]);

  useEffect(() => { if (graph.current) mark(graph.current, selection); }, [selection]);

  const nodes = new Map(pathway.nodes.map(node => [node.id, node]));
  const step = pathway.edges.find(edge => edge.id === selection.step);
  const molecule = selection.molecule ? nodes.get(selection.molecule) : undefined;
  const stepTitle = (edge: Pathway['edges'][number]) => `${nodes.get(edge.from)?.label} ${edge.label} ${nodes.get(edge.to)?.label}`;
  const relatedGenes = step ? [nodes.get(step.from), nodes.get(step.to)] : [molecule];
  return <section className="pathway-panel" aria-label="Pathway knowledge graph">
    <div className="pathway-toolbar">
      <div><h2>{pathway.title}</h2><p>{pathway.summary}</p></div>
      <div className="pathway-picker">
        <label htmlFor="pathway-picker">Pathway</label>
        <select id="pathway-picker" disabled={!ready} value={pathway.id} onChange={event => {
          const next = dataset.pathways.find(item => item.id === event.target.value);
          if (next) choose(next, {});
        }}>
          {dataset.pathways.map(item => <option key={item.id} value={item.id}>{item.title}</option>)}
        </select>
      </div>
      <div className="pathway-picker">
        <label htmlFor="diagram-view">View</label>
        <select id="diagram-view" disabled={!ready} value={diagram} onChange={event => chooseDiagram(event.target.value === 'flat' ? 'flat' : 'spatial')}>
          <option value="spatial">3D</option>
          <option value="flat">2D</option>
        </select>
      </div>
    </div>
    <div className="pathway-workspace">
      <div className="pathway-figure">
        {diagram === 'spatial'
          ? <PathwaySpatial key={pathway.id} pathway={pathway} selection={selection} choose={picked => choose(pathway, picked)} />
          : <div className="pathway-canvas" ref={mount} role="img" aria-label={`${pathway.title} pathway diagram`} />}
        {diagram === 'flat' && error && <p role="status">The diagram could not load. Choose a relationship to read its source.</p>}
        <a className="pathway-jump" href="#pathway-sources">Read sources ↓</a>
        <ul className="pathway-legend" aria-label="Pathway legend">
          <li><i className="reaction-line" />Regulatory step</li>
          {pathway.edges.some(edge => edge.kind === 'component') && <li><i className="component-line" />Component of a complex</li>}
          {pathway.nodes.some(node => node.kind === 'complex') && <li><i className="complex-key" />Protein complex</li>}
        </ul>
      </div>
      <section className="pathway-inspector" id="pathway-sources" aria-labelledby="pathway-sources-title">
        <h3 id="pathway-sources-title">Sources and studies</h3>
        <label htmlFor="pathway-step">Relationship</label>
        <select id="pathway-step" disabled={!ready} value={step?.id ?? ''} onChange={event => choose(pathway, { step: event.target.value || undefined })}>
          <option value="">Choose a relationship</option>
          {pathway.edges.map(edge => <option key={edge.id} value={edge.id}>{stepTitle(edge)}</option>)}
        </select>
        {step ? <div className="pathway-record" aria-live="polite">
          <h4>{stepTitle(step)}</h4><p>{step.summary}</p>
          <ul>
            <li><a href={reactome(step.reactome)}>Reactome {step.reactome}</a></li>
            {step.pmids.map(pmid => <li key={pmid}><a href={`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`}>PubMed {pmid}</a></li>)}
          </ul>
        </div> : <div className="pathway-record">
          {molecule ? <><h4>{molecule.label}</h4><ul>{pathway.edges.filter(edge => edge.from === molecule.id || edge.to === molecule.id)
            .map(edge => <li key={edge.id}><button type="button" onClick={() => choose(pathway, { step: edge.id })}>{stepTitle(edge)}</button></li>)}</ul></>
            : <p>Select a line in the diagram or choose a relationship to read its source.</p>}
        </div>}
        <ul className="pathway-genes">{dataset.pathways.flatMap(other => {
          const shared = other.id !== pathway.id && other.nodes.find(node => relatedGenes.some(related => related?.id === node.id));
          return shared ? [<li key={other.id}><a href={`?pathway=${other.id}&molecule=${shared.id}`}>{shared.label} in {other.title}</a></li>] : [];
        })}</ul>
        <ul className="pathway-genes">{relatedGenes.flatMap(node => node?.gene ? [<li key={node.id}>
          <a href={entityPath(node.gene)}>Gene page for {node.gene.slice(5).toUpperCase()}</a>
        </li>] : [])}</ul>
        <p className="pathway-source">Human pathway excerpt from <a href={reactome(pathway.reactome)}>Reactome release {dataset.source.release}</a>.</p>
        <a href={sitePath('data/pathways.json')} download="halo-pathways.json">Download pathway data</a>
      </section>
    </div>
  </section>;
}
