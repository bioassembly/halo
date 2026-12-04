import './geneNetwork.css';
import { memo, useEffect, useMemo, useRef, useState, type MouseEvent } from 'react';
import diagrams from '../data/pathways.json';
import { assignedGenes, pathwayById, pathwayFamilies, pathways, reactionUrl, release } from '../lib/atlasPathways';
import { downloadText } from '../lib/download';
import type { GraphIndex } from '../lib/graphLayout';
import { networkFigure, segment, type NetworkNode } from '../lib/networkFigure';
import { sitePath } from '../lib/site';

const number = (n: number) => n.toLocaleString('en-US');
const count = (n: number, word: string) => number(n) + ' ' + word + (n === 1 ? '' : 's');

function geneUrl(id: string, filter: string) {
  return sitePath('?' + new URLSearchParams({ view: 'atlas', ...(filter ? { reactome: filter } : {}), node: id }));
}

type OpenGene = (id: string, origin: HTMLAnchorElement | SVGAElement, keyboard: boolean) => void;

function openGene(event: MouseEvent<SVGAElement | HTMLAnchorElement>, id: string, onGene: OpenGene) {
  if (event.button !== 0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
  event.preventDefault();
  const link = event.currentTarget;
  const origin = link.hasAttribute('data-label-for')
    ? link.closest('svg')?.querySelector<SVGAElement>('[data-gene="' + CSS.escape(id) + '"]') ?? link : link;
  onGene(id, origin, event.detail === 0);
}

export default function GeneNetwork({ graph, filter = '', onPathway, onGene }: {
  graph: GraphIndex; filter?: string; onPathway: (id: string) => void; onGene: OpenGene;
}) {
  const viewport = useRef<HTMLDivElement>(null);
  const drawing = useRef<SVGSVGElement>(null);
  const [width, setWidth] = useState(900);
  const [zoom, setZoom] = useState(1);
  const [hovered, setHovered] = useState('');
  const [listOpen, setListOpen] = useState(false);
  const selected = pathwayById.get(filter);
  const { genes, pairs } = useMemo(() => {
    const genes = [...graph.entities.values()].filter(gene => {
      if (gene.type !== 'Gene') return false;
      const entrez = gene.ids?.entrez ?? '';
      if (selected) return Object.hasOwn(selected.genes, entrez);
      return filter !== 'unassigned' || !assignedGenes.has(entrez);
    }).sort((a, b) => a.label.localeCompare(b.label));
    const ids = new Set(genes.map(gene => gene.id));
    return { genes, pairs: graph.pairs.filter(pair => ids.has(pair.from) && ids.has(pair.to)) };
  }, [graph, filter, selected]);

  useEffect(() => {
    const el = viewport.current!;
    const resize = () => { if (el.clientWidth) setWidth(Math.max(240, el.clientWidth)); };
    resize();
    const observer = new ResizeObserver(resize);
    observer.observe(el);
    return () => observer.disconnect();
  }, []);
  useEffect(() => {
    setHovered(''); setZoom(1);
    viewport.current?.scrollTo(0, 0);
  }, [filter]);
  const figure = useMemo(() => networkFigure(genes, pairs, width), [genes, pairs, width]);
  const neighbors = figure.adjacent.get(hovered);
  const focused = graph.entities.get(hovered);
  const matchingDiagram = diagrams.pathways.find(item => item.reactome === filter);
  const title = selected?.name ?? (filter === 'unassigned' ? 'Genes outside the selected pathways' : 'Human aging gene network');
  const source = 'BioGRID 4.4.244 · GenAge 21 · CellAge 3' + (selected ? ' · Reactome ' + release + ' (' + selected.id + ')' : '');
  const exportFigure = () => {
    const svg = drawing.current!.cloneNode(true) as SVGSVGElement;
    const exportWidth = Math.max(600, width, 16 + title.length * 9);
    svg.setAttribute('width', String(exportWidth));
    svg.removeAttribute('aria-labelledby');
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', title);
    svg.setAttribute('height', String(figure.height + 78));
    svg.setAttribute('viewBox', [0, -38, exportWidth, figure.height + 78].join(' '));
    svg.removeAttribute('style');
    svg.querySelectorAll('[data-focus]').forEach(el => el.remove());
    svg.querySelectorAll('a').forEach(a => {
      if (!a.hasAttribute('data-gene')) { a.replaceWith(...a.childNodes); return; }
      const group = document.createElementNS(svg.namespaceURI, 'g');
      for (const name of ['data-gene', 'data-degree']) group.setAttribute(name, a.getAttribute(name)!);
      group.append(...a.childNodes);
      a.replaceWith(group);
    });
    svg.querySelectorAll('[tabindex]').forEach(el => el.removeAttribute('tabindex'));
    const line = (text: string, y: number, size: number) => {
      const label = document.createElementNS('http://www.w3.org/2000/svg', 'text');
      label.setAttribute('x', '12'); label.setAttribute('y', String(y));
      label.setAttribute('font-size', String(size)); label.textContent = text; svg.append(label);
    };
    line(title, -18, 16);
    line(count(genes.length, 'gene') + ' · ' + count(pairs.length, 'physical association'), figure.height + 13, 12);
    line(source, figure.height + 31, 10);
    downloadText(new XMLSerializer().serializeToString(svg), 'image/svg+xml;charset=utf-8',
      'halo-' + (selected?.id ?? (filter || 'gene-network')) + '.svg');
  };
  return <div className="gene-network">
    <div className="network-tools">
      <div><label htmlFor="network-pathway">Reactome pathway</label>
        <select id="network-pathway" value={filter} onChange={e => onPathway(e.target.value)}>
          <option value="">All atlas genes</option>
          <option value="unassigned">Genes outside the selected pathways</option>
          {pathwayFamilies.map(({ root, descendants }) => <optgroup label={root.name} key={root.id}>
            {[root, ...descendants].map(item => <option key={item.id} value={item.id}>{item.name} ({Object.keys(item.genes).length})</option>)}
          </optgroup>)}
        </select>
      </div>
      <p>{pathways.length} pathways across {pathwayFamilies.length} selected processes include {number(assignedGenes.size)} of {number(graph.genes)} atlas genes.</p>
    </div>
    <div className="network-heading">
      <div><h2 id="network-title">{title}</h2>
        <p aria-live="polite">{count(genes.length, 'gene')} · {count(pairs.length, 'physical association')}</p>
      </div>
      <div className="network-zoom" aria-label="Network magnification">
        <button type="button" aria-label="Zoom out" disabled={zoom === 1} onClick={() => setZoom(zoom / 2)}>−</button>
        <span aria-live="polite">{zoom}×</span>
        <button type="button" aria-label="Zoom in" disabled={zoom === 4} onClick={() => setZoom(zoom * 2)}>+</button>
      </div>
    </div>
    {selected && <p className="network-sources"><a href={'https://reactome.org/content/detail/' + selected.id}>{selected.id} at Reactome</a>
      <a href={reactionUrl(selected.id)}>Pathway diagram and reactions</a>
      {matchingDiagram && <a href={sitePath('?pathway=' + matchingDiagram.id)}>HALO reaction excerpt</a>}</p>}
    <div className="network-viewport" ref={viewport} style={{maxHeight: figure.height + 2}} aria-label="Gene network figure">
      <svg ref={drawing} className="gene-network-svg" role="group" aria-labelledby="network-title" aria-describedby="network-description"
        xmlns="http://www.w3.org/2000/svg" width={width * zoom} height={figure.height * zoom}
        viewBox={'0 0 ' + width + ' ' + figure.height} fontFamily="Arial, Helvetica, sans-serif" fill="#223645"
        onPointerOver={e => {
          const mark = (e.target as Element).closest('[data-gene], [data-label-for]');
          setHovered(mark?.getAttribute('data-gene') ?? mark?.getAttribute('data-label-for') ?? '');
        }}
        onFocus={e => {
          const anchor = (e.target as Element).closest('a[data-gene]');
          if (!anchor) return;
          e.currentTarget.querySelector('[data-gene][tabindex="0"]')?.setAttribute('tabindex', '-1');
          anchor.setAttribute('tabindex', '0');
          setHovered(anchor.getAttribute('data-gene')!);
        }}
        onPointerLeave={() => setHovered('')} onBlur={e => { if (!e.currentTarget.contains(e.relatedTarget as Node)) setHovered(''); }}
        onKeyDown={e => {
          const i = genes.findIndex(gene => gene.id === (e.target as Element).closest('[data-gene]')?.getAttribute('data-gene'));
          if (i < 0) return;
          const next = ({ ArrowRight: i + 1, ArrowDown: i + 1, ArrowLeft: i - 1, ArrowUp: i - 1, Home: 0, End: genes.length - 1 } as Record<string, number>)[e.key];
          if (next === undefined) return;
          e.preventDefault();
          drawing.current?.querySelector<SVGAElement>('[data-gene="' + CSS.escape(genes[(next + genes.length) % genes.length].id) + '"]')?.focus();
        }}>
        <title>{title}</title>
        <desc id="network-description">Each circle is one gene. Each line is a physical association reported by BioGRID. Arrow keys move between genes alphabetically. Enter opens a gene.</desc>
        <rect width="100%" height="100%" fill="white" />
        <path data-pairs={pairs.length} d={figure.edges} fill="none" stroke={figure.small ? '#806a94' : '#8d829e'}
          strokeWidth={figure.small ? 1.7 : .65} opacity={figure.small ? .84 : (figure.within ? .12 : .52)} />
        {figure.within && <path d={figure.within} fill="none" stroke="#82718e" strokeWidth=".68" opacity=".49" />}
        {!!figure.isolated && <g>
          <line x1="12" x2={width - 12} y1={figure.split + 2} y2={figure.split + 2} stroke="#d6dfe3" />
          <text x="16" y={figure.split + 24} fontSize="12" fill="#455965">{count(figure.isolated, 'gene')} without a BioGRID pair in this view</text>
        </g>}
        {neighbors && <path data-focus="" fill="none" stroke="#744f90" strokeWidth="1.6" pointerEvents="none"
          d={[...neighbors].map(id => segment(figure.points.get(hovered)!, figure.points.get(id)!)).join('')} />}
        <GeneMarks key={filter} nodes={figure.nodes} small={figure.small} filter={filter} onGene={onGene} />
        {neighbors && <g data-focus="" pointerEvents="none" fill="none" stroke="#784e88">
          {[...neighbors].map(id => { const p = figure.points.get(id)!; return <circle key={id} cx={p.x} cy={p.y} r="4.8" />; })}
          <circle cx={figure.points.get(hovered)!.x} cy={figure.points.get(hovered)!.y} r="6.2" strokeWidth="2" />
        </g>}
      </svg>
    </div>
    <div className="network-footer">
      <span className="network-legend"><i /> Gene <i className="association" /> BioGRID physical association</span>
      <span className="network-context">{focused && neighbors ? focused.label + ' · ' + count(neighbors.size, 'partner') + ' in view' : 'Select a gene to inspect its records.'}</span>
      <button type="button" onClick={exportFigure}>Download figure (SVG)</button>
    </div>
    <details className="network-directory" onToggle={e => setListOpen(e.currentTarget.open)}>
      <summary>Gene index ({number(genes.length)})</summary>
      {listOpen && <ul>{genes.map(gene => <li key={gene.id}><a href={geneUrl(gene.id, filter)} onClick={e => openGene(e, gene.id, onGene)}>{gene.label}</a></li>)}</ul>}
    </details>
  </div>;
}


// Keep the thousand gene marks stable while the pointer moves between neighborhoods.
const GeneMarks = memo(function GeneMarks({ nodes, small, filter, onGene }: {
  nodes: NetworkNode[]; small: boolean; filter: string; onGene: OpenGene;
}) {
  return <g>{nodes.map(({ gene, x, y, degree }, i) => <a key={gene.id} data-gene={gene.id} data-degree={degree}
    href={geneUrl(gene.id, filter)} aria-label={gene.label} tabIndex={i === 0 ? 0 : -1}
    onClick={e => openGene(e, gene.id, onGene)}>
    <title>{gene.label} · {count(degree, 'partner')} in this view</title>
    <circle cx={x} cy={y} r={small ? 9 : 4.5} fill="transparent" />
    <circle cx={x} cy={y} r={small ? 4.5 : degree ? Math.min(4.7, 1.8 + Math.sqrt(degree) * .20) : 2.7}
      fill={degree ? '#22635f' : 'white'} stroke={degree ? '#154845' : '#607784'} strokeWidth={degree ? .6 : 1.2} />

  </a>)}
    {nodes.filter(node => node.label).map(({ gene, x, y, labelSide }) => <a key={gene.id} href={geneUrl(gene.id, filter)}
      data-label-for={gene.id} tabIndex={-1} aria-hidden="true" onClick={e => openGene(e, gene.id, onGene)}>
      <text x={x + (labelSide === 'start' ? 9 : labelSide === 'end' ? -9 : 0)}
        y={y + (labelSide !== 'middle' ? 4 : small ? 18 : -7)} textAnchor={labelSide} fontWeight="600" fontSize={small ? 12 : 10.5}
        paintOrder="stroke" stroke="white" strokeWidth="3.5" strokeLinejoin="round">{gene.label}</text>
    </a>)}
  </g>;
});
