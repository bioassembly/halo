import { useEffect, useId, useRef, useState, type ReactNode } from 'react';

export interface FigureNode {
  id: string;
  label: string;
  kind: string;
  column: number;
  row: number;
  href?: string;
}

export interface FigureEdge {
  id: string;
  from: string;
  to: string;
  kind: string;
  label: string;
  href?: string;
  reactome?: string;
}

const nodeStyles: Record<string, [string, string]> = {
  complex: ['#e6f1ed', '#396b5c'],
  event: ['#f8f0e2', '#805d36'],
  transcript: ['#f8f0e2', '#805d36'],
  focus: ['#e7eff7', '#1e4d71'],
  record: ['#f3f1ec', '#776344']
};
const edgeStyles: Record<string, [string, string?]> = {
  regulation: ['#244d70'],
  component: ['#58697b', '6 4'],
  interaction: ['#654985'],
  cellage: ['#23617a', '2 4'],
  genage: ['#85562b', '6 4'],
  other: ['#58697b']
};
const edgeNames: Record<string, string> = {
  regulation: 'Regulatory step',
  component: 'Component of a complex',
  interaction: 'BioGRID physical association',
  cellage: 'CellAge senescence observation',
  genage: 'GenAge catalogue listing',
  other: 'Other recorded relationship'
};

function action(label: string, onClick: (() => void) | undefined, href: string | undefined, child: ReactNode, current: boolean) {
  if (href) return <a href={href} aria-label={label} className="figure-action">{child}</a>;
  if (!onClick) return child;
  return <g role="button" tabIndex={0} aria-label={label} aria-current={current || undefined} className="figure-action" onClick={onClick}
    onKeyDown={event => {
      if (event.key === 'Enter' || event.key === ' ') {
        event.preventDefault();
        onClick();
      }
    }}>{child}</g>;
}

export default function PathwayFigure({ title, source, nodes, edges, active, onNode, onEdge, flow = false, wide = false, titleOnPage = true }: {
  title: string;
  source: string;
  nodes: FigureNode[];
  edges: FigureEdge[];
  active?: string;
  onNode?: (id: string) => void;
  onEdge?: (id: string) => void;
  flow?: boolean;
  wide?: boolean;
  titleOnPage?: boolean;
}) {
  const svg = useRef<SVGSVGElement>(null);
  const root = useRef<HTMLElement>(null);
  const [plotWidth, setPlotWidth] = useState(0);
  const id = useId();
  useEffect(() => {
    const element = root.current;
    if (!element) return;
    const observer = new ResizeObserver(([entry]) => setPlotWidth(entry.contentRect.width));
    observer.observe(element);
    return () => observer.disconnect();
  }, []);

  const narrow = plotWidth > 0 && plotWidth < 650;
  const transpose = flow && narrow;
  const nodeWidth = narrow ? 98 : 138;
  const nodeHeight = narrow ? 40 : 44;
  const columnGap = narrow ? transpose ? 112 : 165 : 248;
  const rowGap = narrow ? transpose ? 104 : 72 : 92;
  const firstColumn = Math.min(...nodes.map(node => transpose ? node.row : node.column));
  const firstRow = Math.min(...nodes.map(node => transpose ? node.column : node.row));
  const points = new Map(nodes.map(node => [node.id, {
    ...node,
    x: ((transpose ? node.row : node.column) - firstColumn) * columnGap + nodeWidth / 2 + 22,
    y: ((transpose ? node.column : node.row) - firstRow) * rowGap + nodeHeight / 2 + 22
  }]));
  const width = Math.max(280, ...[...points.values()].map(point => point.x + nodeWidth / 2 + 22));
  const scrollable = wide && narrow && width > plotWidth;
  const height = Math.max(100, ...[...points.values()].map(point => point.y + nodeHeight / 2 + 22));
  const selected = edges.find(edge => edge.id === active);
  const legend = [...new Set(edges.map(edge => edge.kind))];
  const abbreviate = transpose && edges.some(edge => edge.label === 'phosphorylates');
  const figureHeight = height + 56 + (legend.length + Number(abbreviate)) * 18;
  const fontSize = narrow ? 11 : 14;
  const save = () => {
    if (!svg.current) return;
    const figure = svg.current.cloneNode(true) as SVGSVGElement;
    for (const link of figure.querySelectorAll('a')) link.replaceWith(...link.childNodes);
    for (const control of figure.querySelectorAll('[tabindex]')) control.removeAttribute('tabindex');
    const blob = new Blob([new XMLSerializer().serializeToString(figure)], { type: 'image/svg+xml;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const link = document.createElement('a');
    link.href = url;
    link.download = 'halo-' + title.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/-$/, '') + '.svg';
    link.click();
    window.setTimeout(() => URL.revokeObjectURL(url), 1000);
  };

  return <figure ref={root} className="research-figure">
    {scrollable && <figcaption className="figure-scroll">Scroll across to see the full figure.</figcaption>}
    <div className={`research-figure-plot${scrollable ? ' research-figure-wide' : ''}`}>
      <svg ref={svg} className="research-figure-svg" width={width} height={figureHeight}
        viewBox={`0 0 ${width} ${figureHeight}`}
        aria-labelledby={`${id}-title ${id}-source`} role="group" fontFamily="Arial, sans-serif" fill="#18334b">
        <title id={`${id}-title`}>{title}</title>
        <desc id={`${id}-source`}>{[source, ...legend.map(kind => edgeNames[kind])].join('. ')}</desc>
        <rect width="100%" height="100%" fill="#fff" />
        <text className={titleOnPage ? undefined : 'figure-title-export'} x={22} y={24} fontSize={fontSize} fontWeight={700}>{title}</text>
        <g transform="translate(0 30)">
          {edges.map(edge => {
            const a = points.get(edge.from)!;
            const b = points.get(edge.to)!;
            const [color, dash] = edgeStyles[edge.kind] ?? edgeStyles.other;
            const arrow = edge.kind === 'regulation';
            const label = transpose && edge.label === 'component of' ? 'subunit of'
              : abbreviate && edge.label === 'phosphorylates' ? 'phosph.' : edge.label;
            const current = edge.id === active;
            const dx = b.x - a.x;
            const dy = b.y - a.y;
            const cx = (a.x + b.x) / 2;
            const cy = (a.y + b.y) / 2;
            const labelY = dx === 0 ? cy + 4 : cy - (nodes.length === 2 && dy === 0 ? nodeHeight / 2 + 7 : 6);
            const trim = Math.min((nodeWidth / 2 + 2) / Math.abs(dx), (nodeHeight / 2 + 2) / Math.abs(dy));
            const x = b.x - dx * trim;
            const y = b.y - dy * trim;
            const angle = Math.atan2(dy, dx) * 180 / Math.PI;
            const path = dx || dy ? `M ${a.x + dx * trim} ${a.y + dy * trim} L ${x} ${y}`
              : `M ${a.x - 19} ${a.y - nodeHeight / 2} C ${a.x - 40} ${a.y - 55} ${a.x + 40} ${a.y - 55} ${a.x + 19} ${a.y - nodeHeight / 2}`;
            const line = <g>
              <path d={path} fill="none" stroke="transparent" strokeWidth={18} />
              <path className="figure-mark" d={path} fill="none" stroke={color} strokeWidth={current ? 3.2 : 1.7}
                strokeLinecap="round" strokeDasharray={dash} />
              {arrow && <path d="M 0 0 L -9 -4.5 L -9 4.5 Z" fill={color} transform={`translate(${x} ${y}) rotate(${angle})`} />}
              {label && <text x={cx + (dx === 0 ? 8 : 0)} y={labelY}
                textAnchor={dx === 0 ? 'start' : 'middle'} fontSize={narrow ? 10 : 12}
                stroke="#fff" strokeWidth={3} paintOrder="stroke" fill={color}>{label}</text>}
            </g>;
            return <g key={edge.id} data-relationship={edge.id} data-reactome={edge.reactome}>{action(
              arrow || edge.kind === 'component' ? `${a.label} ${edge.label} ${b.label}` : `${edgeNames[edge.kind]} between ${a.label} and ${b.label}`,
              onEdge && (() => onEdge(edge.id)), edge.href, line, current
            )}</g>;
          })}
          {[...points.values()].map(node => {
            const [fill, stroke] = nodeStyles[node.kind] ?? ['#edf3f8', '#536d84'];
            const current = node.id === active || selected?.from === node.id || selected?.to === node.id;
            const words = node.label.split(' ');
            const split = words.length > 1 && node.label.length > (narrow ? 14 : 18);
            const lines = split ? [words.slice(0, -1).join(' '), words.at(-1)!] : [node.label];
            const clip = `${id}-${node.id.replace(/[^\w-]/g, '-')}`;
            const shape = <g>
              <rect className="figure-mark" x={node.x - nodeWidth / 2} y={node.y - nodeHeight / 2}
                width={nodeWidth} height={nodeHeight} rx={node.kind === 'event' ? 16 : node.kind === 'record' ? 1 : 6}
                fill={fill} stroke={current ? '#173f63' : stroke} strokeWidth={current ? 3 : 1.4} />
              {node.kind === 'complex' && <rect x={node.x - nodeWidth / 2 + 3} y={node.y - nodeHeight / 2 + 3}
                width={nodeWidth - 6} height={nodeHeight - 6} rx={4} fill="none" stroke={stroke} />}
              <clipPath id={clip}><rect x={node.x - nodeWidth / 2 + 4} y={node.y - nodeHeight / 2}
                width={nodeWidth - 8} height={nodeHeight} /></clipPath>
              <text clipPath={`url(#${clip})`} x={node.x} y={node.y + (split ? -3 : 4)} fontSize={fontSize}
                textAnchor="middle" fontWeight={600}>
                {lines.map((line, i) => <tspan key={i} x={node.x} dy={i ? fontSize + 2 : 0}
                  textLength={line.length * fontSize * .56 > nodeWidth - 10 ? nodeWidth - 10 : undefined}
                  lengthAdjust="spacingAndGlyphs">{line}</tspan>)}
              </text>
            </g>;
            return <g key={node.id} data-molecule={node.id}>{action(
              node.label, onNode && node.kind !== 'focus' ? () => onNode(node.id) : undefined, node.href, shape, node.id === active
            )}</g>;
          })}
        </g>
        <text x={22} y={height + 43} fontSize={narrow ? 10 : 12} fill="#4a5f72">{source}</text>
        {legend.map((kind, i) => {
          const [color, dash] = edgeStyles[kind] ?? edgeStyles.other;
          const y = height + 57 + i * 18;
          return <g key={kind}>
            <line x1={22} x2={47} y1={y} y2={y} stroke={color} strokeWidth={1.7} strokeDasharray={dash} />
            {kind === 'regulation' && <path d={`M 47 ${y} l -8 -4 v 8 Z`} fill={color} />}
            <text x={55} y={y + 4} fontSize={narrow ? 10 : 12}>{edgeNames[kind]}</text>
          </g>;
        })}
        {abbreviate && <text x={22} y={height + 61 + legend.length * 18} fontSize={10}>Phosph. = phosphorylates</text>}
      </svg>
    </div>
    <button type="button" className="figure-download" onClick={save}>Download figure (SVG)</button>
  </figure>;
}
