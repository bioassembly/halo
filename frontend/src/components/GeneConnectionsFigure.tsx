import './geneConnections.css';
import { useId, useMemo, useRef, useState } from 'react';
import type { Entity, GeneProfile } from '../lib/api';
import { countLabel } from '../lib/assays';
import { downloadText } from '../lib/download';
import { assayKindLabels, interactionDetailText, relationLabel, type ConnectionDetail } from '../lib/graphLayout';

type EdgeVisual = 'reactome' | 'biochemical' | 'direct' | 'complex' | 'cellage' | 'genage' | 'other';
type NodeGroup = 'induces' | 'inhibits' | 'unclear' | 'genage-only' | 'record' | 'gene';

const edgePalette: Record<EdgeVisual, { color: string; dash?: string; label: string }> = {
  reactome: { color: '#1f5482', label: 'BioGRID physical association + shared Reactome reaction' },
  biochemical: { color: '#6b3b8c', label: 'BioGRID biochemical activity' },
  direct: { color: '#7b5fa3', label: 'BioGRID direct binding / structural' },
  complex: { color: '#9c8cb8', label: 'BioGRID affinity / co-complex' },
  cellage: { color: '#1f6f78', dash: '2 4', label: 'CellAge senescence observation' },
  genage: { color: '#9a5f18', dash: '6 4', label: 'GenAge catalogue listing' },
  other: { color: '#58697b', label: 'Other recorded relationship' },
};

const nodePalette: Record<NodeGroup, { fill: string; stroke: string; dot: string; label: string }> = {
  induces: { fill: '#fdf3f1', stroke: '#c44d34', dot: '#c44d34', label: 'Induces senescence' },
  inhibits: { fill: '#eef7f8', stroke: '#1d6f7a', dot: '#1d6f7a', label: 'Inhibits senescence' },
  unclear: { fill: '#f6f1f8', stroke: '#7b568a', dot: '#7b568a', label: 'Unclear effect' },
  'genage-only': { fill: '#fdf7eb', stroke: '#c08218', dot: '#c08218', label: 'GenAge only' },
  record: { fill: '#faf8f3', stroke: '#776344', dot: '#776344', label: 'Aging record' },
  gene: { fill: '#f5f9fb', stroke: '#5e798a', dot: '#658e9f', label: 'Partner gene' },
};

const sectorRank: Record<NodeGroup, number> = {
  record: 0,
  induces: 1,
  inhibits: 2,
  'genage-only': 3,
  unclear: 4,
  gene: 5,
};

function edgeVisual(detail: ConnectionDetail): EdgeVisual {
  const { link } = detail.connection;
  if (link.kind === 'cellage') return 'cellage';
  if (link.kind === 'genage') return 'genage';
  if (link.kind !== 'interaction') return 'other';
  if (detail.sharedReactions.length > 0) return 'reactome';
  return detail.assayKind ?? 'complex';
}

function nodeGroup(detail: ConnectionDetail): NodeGroup {
  const { entity } = detail.connection;
  if (entity.type !== 'Gene') return 'record';
  const profile = detail.partnerProfile;
  if (!profile) return 'gene';
  if (profile.cellage_effect === 'Induces') return 'induces';
  if (profile.cellage_effect === 'Inhibits') return 'inhibits';
  if (profile.cellage_effect) return 'unclear';
  if (profile.genage_basis) return 'genage-only';
  return 'gene';
}

function formatReactionRoles(detail: ConnectionDetail) {
  const roles = new Set<string>();
  for (const rxn of detail.sharedReactions) {
    if (rxn.catalysts?.length) roles.add('catalysis');
    if (rxn.stimulators?.length) roles.add('stimulation');
    if (rxn.inhibitors?.length) roles.add('inhibition');
  }
  return [...roles];
}

function hoverSummary(anchor: Entity, anchorProfile: GeneProfile | undefined, detail: ConnectionDetail) {
  const { entity, link } = detail.connection;
  if (link.kind === 'cellage') {
    const eff = link.effect === 'Induces' ? 'induces senescence' : link.effect === 'Inhibits' ? 'inhibits senescence' : 'has a recorded senescence study';
    return `${entity.label}: CellAge reports ${anchor.label} ${eff} (${countLabel(link.records, 'record')}).`;
  }
  if (link.kind === 'genage') {
    return `${entity.label}: listed in GenAge Human${link.basis ? ` (${link.basis})` : ''}.`;
  }
  const effectNote = detail.partnerProfile?.cellage_effect === 'Induces'
    ? 'induces senescence'
    : detail.partnerProfile?.cellage_effect === 'Inhibits'
      ? 'inhibits senescence'
      : detail.partnerProfile?.genage_basis ? 'GenAge only' : '';
  const oppNote = detail.opposing && anchorProfile?.cellage_effect ? `, opposite to ${anchor.label}` : '';
  const methodText = detail.methods.length
    ? detail.methods.join(', ')
    : detail.assayKind ? assayKindLabels[detail.assayKind] : 'Physical association';
  const rxnText = detail.sharedReactions.length
    ? (() => {
      const roles = formatReactionRoles(detail);
      const first = detail.sharedReactions[0].name;
      const rolePart = roles.length ? ` (${roles.join(', ')})` : '';
      return ` Shared Reactome: ${countLabel(detail.sharedReactions.length, 'reaction')}, e.g. ${first}${rolePart}.`;
    })()
    : '';
  return `${entity.label}${effectNote ? ` (${effectNote}${oppNote})` : ''}: ${methodText}, ${countLabel(link.publications, 'paper')}, ${countLabel(link.records, 'assay')}.${rxnText}`;
}

interface PositionedNode {
  detail: ConnectionDetail;
  id: string;
  x: number;
  y: number;
  angle: number;
  group: NodeGroup;
  edgeKind: EdgeVisual;
  strokeWidth: number;
}

export default function GeneConnectionsFigure({
  anchor,
  anchorProfile,
  details,
  active,
  onNode,
  onEdge,
}: {
  anchor: Entity;
  anchorProfile?: GeneProfile;
  details: ConnectionDetail[];
  active?: string;
  onNode: (id: string) => void;
  onEdge: (id: string) => void;
}) {
  const id = useId();
  const svgRef = useRef<SVGSVGElement>(null);
  const [hoveredId, setHoveredId] = useState('');
  const [zoom, setZoom] = useState(1);

  const count = details.length;
  const radialHub = count > 36;

  const layout = useMemo(() => {
    const items = [...details].sort((a, b) => {
      const ga = nodeGroup(a), gb = nodeGroup(b);
      if (radialHub) {
        const ra = ga === 'record' ? 0 : a.sharedReactions.length > 0 ? 1 : sectorRank[ga] + 1;
        const rb = gb === 'record' ? 0 : b.sharedReactions.length > 0 ? 1 : sectorRank[gb] + 1;
        return ra - rb || b.connection.link.publications - a.connection.link.publications || a.connection.entity.label.localeCompare(b.connection.entity.label);
      }
      // For pill rings, put aging records and shared-reaction/top-support partners in the inner ring.
      const prioA = ga === 'record' ? 0 : a.sharedReactions.length > 0 ? 1 : 2;
      const prioB = gb === 'record' ? 0 : b.sharedReactions.length > 0 ? 1 : 2;
      return prioA - prioB || b.connection.link.publications - a.connection.link.publications || a.connection.entity.label.localeCompare(b.connection.entity.label);
    });

    const placed: PositionedNode[] = [];
    if (!radialHub) {
      const pillW = count > 14 ? 92 : 108;
      const pillH = count > 14 ? 30 : 34;
      const ring1Count = count <= 11 ? count : Math.min(11, Math.max(8, Math.floor(count * 0.36)));
      const ring1 = items.slice(0, ring1Count);
      const ring2 = items.slice(ring1Count);
      // Order each ring by biological group around the circle so colors cluster cleanly.
      const groupSort = (x: ConnectionDetail, y: ConnectionDetail) =>
        sectorRank[nodeGroup(x)] - sectorRank[nodeGroup(y)] || x.connection.entity.label.localeCompare(y.connection.entity.label);
      ring1.sort(groupSort);
      ring2.sort(groupSort);

      const rx1 = ring1.length <= 6 ? 175 : 196;
      const ry1 = ring1.length <= 6 ? 128 : 148;
      const rx2 = ring2.length ? Math.max(335, Math.ceil((ring2.length * (pillW + 10)) / (2 * Math.PI))) : 0;
      const ry2 = ring2.length ? Math.max(255, Math.round(rx2 * 0.74)) : 0;
      const maxRx = ring2.length ? rx2 : rx1;
      const maxRy = ring2.length ? ry2 : ry1;
      const cx = Math.max(310, maxRx + pillW / 2 + 24);
      const cy = maxRy + pillH / 2 + 44;

      const placeRing = (ring: ConnectionDetail[], rx: number, ry: number, phase: number) => {
        ring.forEach((detail, idx) => {
          const angle = -Math.PI / 2 + phase + (2 * Math.PI * idx) / Math.max(1, ring.length);
          const pubs = detail.connection.link.publications;
          placed.push({
            detail,
            id: `partner-${detail.connection.link.id}`,
            x: cx + Math.cos(angle) * rx,
            y: cy + Math.sin(angle) * ry,
            angle,
            group: nodeGroup(detail),
            edgeKind: edgeVisual(detail),
            strokeWidth: detail.connection.link.kind === 'interaction'
              ? Math.min(3.1, 1.15 + Math.log10(Math.max(1, pubs) + 1) * 1.05)
              : 1.9,
          });
        });
      };

      placeRing(ring1, rx1, ry1, 0);
      if (ring2.length) placeRing(ring2, rx2, ry2, Math.PI / ring2.length);

      return {
        mode: 'pills' as const,
        pillW,
        pillH,
        cx,
        cy,
        radius: maxRx,
        width: Math.ceil(cx * 2),
        plotHeight: Math.ceil(cy + maxRy + pillH / 2 + 24),
        nodes: placed,
      };
    }

    // Circos-style 360-degree radial hub for high-degree genes (37..231 connections).
    const radius = Math.max(195, Math.ceil((count * 12.8) / (2 * Math.PI)));
    const labelBand = 96;
    const cx = radius + labelBand + 20;
    const cy = radius + labelBand + 38;
    items.forEach((detail, idx) => {
      const angle = -Math.PI / 2 + (2 * Math.PI * idx) / count;
      const pubs = detail.connection.link.publications;
      placed.push({
        detail,
        id: `partner-${detail.connection.link.id}`,
        x: cx + Math.cos(angle) * radius,
        y: cy + Math.sin(angle) * radius,
        angle,
        group: nodeGroup(detail),
        edgeKind: edgeVisual(detail),
        strokeWidth: detail.connection.link.kind === 'interaction'
          ? Math.min(2.8, 0.9 + Math.log10(Math.max(1, pubs) + 1) * 0.9)
          : 1.8,
      });
    });

    return {
      mode: 'circos' as const,
      pillW: 0,
      pillH: 0,
      cx,
      cy,
      radius,
      width: Math.ceil(cx * 2),
      plotHeight: Math.ceil(cy + radius + labelBand + 20),
      nodes: placed,
    };
  }, [details, count, radialHub]);

  const activeEdgeKinds = useMemo(() => {
    const order: EdgeVisual[] = ['reactome', 'biochemical', 'direct', 'complex', 'cellage', 'genage', 'other'];
    const present = new Set(layout.nodes.map(n => n.edgeKind));
    return order.filter(k => present.has(k));
  }, [layout.nodes]);

  const activeNodeGroups = useMemo(() => {
    const order: NodeGroup[] = ['induces', 'inhibits', 'unclear', 'genage-only', 'record'];
    const present = new Set(layout.nodes.map(n => n.group));
    return order.filter(k => present.has(k));
  }, [layout.nodes]);

  const hasBioGrid = layout.nodes.some(n => n.detail.connection.link.kind === 'interaction');
  const legendRows = activeEdgeKinds.length + (activeNodeGroups.length ? 3 : 0) + (hasBioGrid ? 1 : 0);
  const figureHeight = layout.plotHeight + 34 + legendRows * 18;
  const hovered = layout.nodes.find(n => n.detail.connection.link.id === hoveredId)?.detail;

  const anchorSub = anchorProfile?.cellage_effect === 'Induces'
    ? 'induces senescence'
    : anchorProfile?.cellage_effect === 'Inhibits'
      ? 'inhibits senescence'
      : anchorProfile?.genage_basis ? 'GenAge gene' : '';

  const title = `${anchor.label} connections`;
  const source = 'HALO gene atlas (BioGRID 4.4.244, GenAge 21, CellAge 3, Reactome 98)';

  const save = () => {
    if (!svgRef.current) return;
    const clone = svgRef.current.cloneNode(true) as SVGSVGElement;
    clone.removeAttribute('style');
    clone.setAttribute('width', String(layout.width));
    clone.setAttribute('height', String(figureHeight));
    for (const control of clone.querySelectorAll('[tabindex]')) control.removeAttribute('tabindex');
    const filename = 'halo-' + anchor.label.toLowerCase().replace(/[^a-z0-9]+/g, '-') + '-connections.svg';
    downloadText(new XMLSerializer().serializeToString(clone), 'image/svg+xml;charset=utf-8', filename);
  };

  const scaledWidth = zoom > 1 ? Math.round(layout.width * zoom) : undefined;
  const scaledHeight = zoom > 1 ? Math.round(figureHeight * zoom) : undefined;

  return <figure className="research-figure radial-figure">
    <div className="radial-toolbar">
      <p className="radial-readout" aria-live="polite">
        {hovered
          ? hoverSummary(anchor, anchorProfile, hovered)
          : 'Select a line to inspect assays and Reactome reactions, or select a gene to open its neighborhood.'}
      </p>
      {radialHub && <div className="radial-zoom" role="group" aria-label="Connection diagram zoom">
        <button type="button" aria-label="Zoom in connections" disabled={zoom >= 2.5} onClick={() => setZoom(z => Math.min(2.5, +(z + 0.5).toFixed(1)))}>+</button>
        <button type="button" aria-label="Zoom out connections" disabled={zoom <= 1} onClick={() => setZoom(z => Math.max(1, +(z - 0.5).toFixed(1)))}>−</button>
        <span>{Math.round(zoom * 100)}%</span>
        {zoom > 1 && <button type="button" onClick={() => setZoom(1)}>Reset</button>}
      </div>}
    </div>
    <div className={`research-figure-plot radial-plot${zoom > 1 ? ' research-figure-wide' : ''}`}>
      <svg
        ref={svgRef}
        className="research-figure-svg"
        width={scaledWidth ?? layout.width}
        height={scaledHeight ?? figureHeight}
        viewBox={`0 0 ${layout.width} ${figureHeight}`}
        style={zoom === 1 ? { width: 'auto', maxWidth: `min(100%, ${layout.width}px)`, maxHeight: 'min(72vh, 46rem)', height: 'auto', margin: '0 auto' } : undefined}
        aria-labelledby={`${id}-title ${id}-source`}
        role="group"
        fontFamily="Arial, Helvetica, sans-serif"
        fill="#18334b"
        onPointerLeave={() => setHoveredId('')}
      >
        <title id={`${id}-title`}>{title}</title>
        <desc id={`${id}-source`}>{source}. BioGRID physical associations are undirected.</desc>
        <rect width="100%" height="100%" fill="#fff" />
        <text x={20} y={24} fontSize={14} fontWeight={700}>{title}</text>
        <text x={layout.width - 20} y={24} fontSize={11} fill="#52656d" textAnchor="end">
          {countLabel(count, 'connection')} (360° layout)
        </text>

        {layout.mode === 'circos' && <circle cx={layout.cx} cy={layout.cy} r={layout.radius} fill="none" stroke="#edf2f4" strokeWidth={1} />}

        {/* Edges (undirected spokes from center to each connection) */}
        <g>
          {layout.nodes.map(node => {
            const { link, entity } = node.detail.connection;
            const style = edgePalette[node.edgeKind];
            const current = link.id === active || link.id === hoveredId;
            const dimmed = hoveredId && hoveredId !== link.id;
            const path = `M ${layout.cx} ${layout.cy} L ${node.x.toFixed(1)} ${node.y.toFixed(1)}`;
            const detailText = interactionDetailText(node.detail);
            const ariaLabel = `${relationLabel(link)} between ${anchor.label} and ${entity.label}${detailText ? ' (' + detailText + ')' : ''}`;
            return <g key={link.id} data-relationship={link.id} data-interaction-kind={node.edgeKind}
              role="button" tabIndex={0} aria-label={ariaLabel} aria-current={link.id === active || undefined}
              className="figure-action"
              onClick={() => onEdge(link.id)}
              onPointerEnter={() => setHoveredId(link.id)}
              onFocus={() => setHoveredId(link.id)}
              onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onEdge(link.id); } }}>
              <title>{hoverSummary(anchor, anchorProfile, node.detail)}</title>
              <path d={path} fill="none" stroke="transparent" strokeWidth={layout.mode === 'circos' ? 8 : 14} />
              <path className="figure-mark" d={path} fill="none" stroke={style.color}
                strokeWidth={current ? Math.max(2.6, node.strokeWidth + 0.8) : node.strokeWidth}
                strokeDasharray={style.dash}
                opacity={dimmed ? 0.22 : (layout.mode === 'circos' && !current ? 0.58 : 0.88)}
                strokeLinecap="round" />
            </g>;
          })}
        </g>

        {/* Partner nodes */}
        <g>
          {layout.nodes.map(node => {
            const { entity, link } = node.detail.connection;
            const palette = nodePalette[node.group];
            const isHighlighted = link.id === active || link.id === hoveredId;
            const clickable = entity.id !== anchor.id;

            if (layout.mode === 'pills') {
              const sub = link.kind === 'cellage'
                ? (link.effect === 'Induces' ? 'induces' : link.effect === 'Inhibits' ? 'inhibits' : 'senescence')
                : link.kind === 'genage'
                  ? 'catalogue'
                  : node.detail.sharedReactions.length
                    ? `${node.detail.sharedReactions.length} rxn, ${link.publications}p`
                    : `${link.publications} ${link.publications === 1 ? 'paper' : 'papers'}`;
              const shortName = link.kind === 'cellage' ? 'CellAge' : link.kind === 'genage' ? 'GenAge' : entity.label;
              const label = shortName.length > 13 ? shortName.slice(0, 12) + '…' : shortName;
              const pill = <g>
                <title>{hoverSummary(anchor, anchorProfile, node.detail)}</title>
                <rect className="figure-mark"
                  x={node.x - layout.pillW / 2} y={node.y - layout.pillH / 2}
                  width={layout.pillW} height={layout.pillH}
                  rx={node.group === 'record' ? 2 : 6}
                  fill={palette.fill}
                  stroke={isHighlighted ? '#18334b' : palette.stroke}
                  strokeWidth={isHighlighted ? 2.4 : 1.4} />
                <text x={node.x} y={node.y - 2} textAnchor="middle" fontSize={count > 14 ? 11 : 12} fontWeight={600} fill="#18334b">{label}</text>
                <text x={node.x} y={node.y + 10} textAnchor="middle" fontSize={9.5} fill="#4d626d">{sub}</text>
              </g>;
              return <g key={node.id} data-molecule={node.id} data-senescence-group={node.group}
                role={clickable ? 'button' : undefined} tabIndex={clickable ? 0 : undefined}
                aria-label={entity.label} className={clickable ? 'figure-action' : undefined}
                onClick={clickable ? () => onNode(entity.id) : undefined}
                onPointerEnter={() => setHoveredId(link.id)}
                onFocus={() => setHoveredId(link.id)}
                onKeyDown={clickable ? e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onNode(entity.id); } } : undefined}>
                {pill}
              </g>;
            }

            // Circos mode: crisp colored dot + right-side-up radial outward label.
            const deg = (node.angle * 180) / Math.PI;
            const leftSide = Math.cos(node.angle) < -0.001;
            const rotate = leftSide ? deg + 180 : deg;
            const labelDist = 9;
            const label = entity.label.length > 15 ? entity.label.slice(0, 14) + '…' : entity.label;
            const dotR = isHighlighted ? 5.2 : node.detail.sharedReactions.length ? 4.4 : 3.6;
            return <g key={node.id} data-molecule={node.id} data-senescence-group={node.group}
              role={clickable ? 'button' : undefined} tabIndex={clickable ? 0 : undefined}
              aria-label={entity.label} className={clickable ? 'figure-action' : undefined}
              onClick={clickable ? () => onNode(entity.id) : undefined}
              onPointerEnter={() => setHoveredId(link.id)}
              onFocus={() => setHoveredId(link.id)}
              onKeyDown={clickable ? e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onNode(entity.id); } } : undefined}>
              <title>{hoverSummary(anchor, anchorProfile, node.detail)}</title>
              <circle className="figure-mark" cx={node.x} cy={node.y} r={dotR}
                fill={palette.dot} stroke={isHighlighted ? '#18334b' : '#fff'} strokeWidth={isHighlighted ? 2 : 0.9} />
              <text
                transform={`translate(${node.x.toFixed(1)} ${node.y.toFixed(1)}) rotate(${rotate.toFixed(1)})`}
                x={leftSide ? -labelDist : labelDist}
                y={3.2}
                textAnchor={leftSide ? 'end' : 'start'}
                fontSize={count > 140 ? 9.5 : 10.5}
                fontWeight={isHighlighted || node.detail.sharedReactions.length ? 700 : 500}
                fill={isHighlighted ? '#18334b' : '#2a3e48'}>
                {label}
              </text>
            </g>;
          })}
        </g>

        {/* Focal center gene node */}
        <g data-molecule={anchor.id}>
          <rect x={layout.cx - 60} y={layout.cy - 22} width={120} height={44} rx={8}
            fill="#eaf4f6" stroke="#2b5f73" strokeWidth={2.4} />
          <text x={layout.cx} y={anchorSub ? layout.cy - 2 : layout.cy + 5}
            textAnchor="middle" fontSize={14} fontWeight={700} fill="#18334b">{anchor.label}</text>
          {anchorSub && <text x={layout.cx} y={layout.cy + 13}
            textAnchor="middle" fontSize={10} fill="#365360">{anchorSub}</text>}
        </g>

        {/* Source & Legend */}
        <g transform={`translate(20 ${layout.plotHeight + 14})`}>
          <text x={0} y={0} fontSize={11} fill="#4a5f72">{source}</text>
          {hasBioGrid && <text x={0} y={17} fontSize={11} fontWeight={600} fill="#2b3d45">BioGRID physical association</text>}
          {activeEdgeKinds.map((kind, i) => {
            const st = edgePalette[kind];
            const y = (hasBioGrid ? 33 : 17) + i * 18;
            return <g key={kind}>
              <line x1={0} x2={24} y1={y - 3} y2={y - 3} stroke={st.color} strokeWidth={2} strokeDasharray={st.dash} />
              <text x={32} y={y} fontSize={11} fill="#2b3d45">{st.label}</text>
            </g>;
          })}
          {activeNodeGroups.length > 0 && (() => {
            const baseY = (hasBioGrid ? 33 : 17) + activeEdgeKinds.length * 18 + 6;
            let cursorX = 0;
            let row = 0;
            return <g>
              <text x={0} y={baseY} fontSize={11} fontWeight={600} fill="#2b3d45">Partner senescence color:</text>
              {activeNodeGroups.map(group => {
                const p = nodePalette[group];
                const itemW = 24 + p.label.length * 6.3;
                if (cursorX > 0 && cursorX + itemW > layout.width - 40) {
                  cursorX = 0;
                  row += 1;
                }
                const x = cursorX;
                cursorX += itemW;
                return <g key={group} transform={`translate(${x} ${baseY + 17 + row * 17})`}>
                  <circle cx={4} cy={-3.5} r={4.2} fill={p.dot} />
                  <text x={13} y={0} fontSize={11} fill="#2b3d45">{p.label}</text>
                </g>;
              })}
            </g>;
          })()}
        </g>
      </svg>
    </div>
    <button type="button" className="figure-download" onClick={save}>Download figure (SVG)</button>
  </figure>;
}
