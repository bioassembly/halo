import './geneConnections.css';
import {
  useCallback,
  useEffect,
  useId,
  useMemo,
  useRef,
  useState,
  type MouseEvent as ReactMouseEvent,
  type PointerEvent as ReactPointerEvent,
} from 'react';
import type { Entity, GeneProfile } from '../lib/api';
import { countLabel } from '../lib/assays';
import { downloadText } from '../lib/download';
import {
  assayKindLabels,
  causalDirectionSummary,
  interactionDetailText,
  relationLabel,
  type ConnectionDetail,
  type EdgeVisual,
} from '../lib/graphLayout';
import { entityPath } from '../lib/site';

type NodeGroup = 'induces' | 'inhibits' | 'unclear' | 'genage-only' | 'record' | 'gene';

interface EdgeStyle {
  color: string;
  dash?: string;
  badge?: '−' | '+' | '±' | '○';
  badgeFill?: string;
  badgeText?: string;
  label: string;
  shortLabel: string;
  widthBoost?: number;
  baseOpacity?: number;
}

const edgePalette: Record<EdgeVisual, EdgeStyle> = {
  inhibits: {
    color: '#c81e1e',
    dash: '8 3 2 3',
    badge: '−',
    badgeFill: '#c81e1e',
    badgeText: '#ffffff',
    label: 'Inhibits / down-regulates (SIGNOR / Reactome)',
    shortLabel: 'Inhibits',
    widthBoost: 0.75,
    baseOpacity: 0.94,
  },
  activates: {
    color: '#15803d',
    badge: '+',
    badgeFill: '#15803d',
    badgeText: '#ffffff',
    label: 'Activates / up-regulates (SIGNOR / Reactome)',
    shortLabel: 'Activates',
    widthBoost: 0.65,
    baseOpacity: 0.92,
  },
  mixed: {
    color: '#a21caf',
    dash: '7 3 3 3',
    badge: '±',
    badgeFill: '#a21caf',
    badgeText: '#ffffff',
    label: 'Activates and inhibits (context-dependent)',
    shortLabel: 'Activates & inhibits',
    widthBoost: 0.65,
    baseOpacity: 0.92,
  },
  catalysis: {
    color: '#1d4ed8',
    badge: '○',
    badgeFill: '#ffffff',
    badgeText: '#1d4ed8',
    label: 'Shared Reactome reaction / catalysis',
    shortLabel: 'Shared reaction',
    widthBoost: 0.35,
    baseOpacity: 0.88,
  },
  biochemical: {
    color: '#d97706',
    dash: '5 3',
    label: 'BioGRID biochemical activity (enzymatic)',
    shortLabel: 'Biochemical activity',
    widthBoost: 0.15,
    baseOpacity: 0.82,
  },
  direct: {
    color: '#6d28d9',
    dash: '10 4',
    label: 'BioGRID direct binding / structural',
    shortLabel: 'Direct binding',
    widthBoost: 0.1,
    baseOpacity: 0.78,
  },
  complex: {
    color: '#7b8b99',
    dash: '2 3',
    label: 'BioGRID affinity / co-complex',
    shortLabel: 'Co-complex affinity',
    baseOpacity: 0.58,
  },
  cellage: {
    color: '#0f766e',
    dash: '2 4',
    label: 'CellAge senescence study',
    shortLabel: 'CellAge senescence',
    baseOpacity: 0.88,
  },
  genage: {
    color: '#a16207',
    dash: '7 4',
    label: 'GenAge human catalogue',
    shortLabel: 'GenAge catalogue',
    baseOpacity: 0.88,
  },
  other: {
    color: '#58697b',
    label: 'Other recorded relationship',
    shortLabel: 'Other',
    baseOpacity: 0.75,
  },
};

const edgeOrder: EdgeVisual[] = [
  'inhibits', 'activates', 'mixed', 'catalysis', 'biochemical', 'direct', 'complex', 'cellage', 'genage', 'other',
];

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

function profileNodeGroup(profile?: GeneProfile): NodeGroup {
  if (!profile) return 'gene';
  if (profile.cellage_effect === 'Induces') return 'induces';
  if (profile.cellage_effect === 'Inhibits') return 'inhibits';
  if (profile.cellage_effect) return 'unclear';
  if (profile.genage_basis) return 'genage-only';
  return 'gene';
}

function nodeGroup(detail: ConnectionDetail): NodeGroup {
  const { entity } = detail.connection;
  if (entity.type !== 'Gene') return 'record';
  return profileNodeGroup(detail.partnerProfile);
}

function formatReactionRoles(detail: ConnectionDetail) {
  const roles = new Set<string>();
  for (const rxn of detail.sharedReactions) {
    if (rxn.inhibitors?.length) roles.add('inhibition');
    if (rxn.stimulators?.length) roles.add('stimulation');
    if (rxn.catalysts?.length) roles.add('catalysis');
  }
  return [...roles];
}

function pillSubtext(anchorId: string, detail: ConnectionDetail): { text: string; color: string } {
  const { link } = detail.connection;
  const st = edgePalette[detail.edgeVisual];
  if (link.kind === 'cellage') {
    const label = link.effect === 'Induces' ? 'induces' : link.effect === 'Inhibits' ? 'inhibits' : 'senescence';
    return { text: label, color: st.color };
  }
  if (link.kind === 'genage') return { text: 'catalogue', color: st.color };
  if (detail.causalLinks.length > 0) {
    const outgoing = detail.causalLinks.find(c => c.from_id === anchorId);
    const incoming = detail.causalLinks.find(c => c.to_id === anchorId);
    if (detail.edgeVisual === 'mixed') return { text: 'act & inh', color: st.color };
    const verb = detail.edgeVisual === 'inhibits' ? 'inhibits' : detail.edgeVisual === 'activates' ? 'activates' : 'regulates';
    if (outgoing && incoming) return { text: `${verb} <->`, color: st.color };
    if (outgoing) return { text: `${verb} ->`, color: st.color };
    return { text: `<- ${verb}`, color: st.color };
  }
  if (detail.sharedReactions.length > 0) {
    if (detail.edgeVisual === 'inhibits') return { text: 'rxn: inhibit', color: st.color };
    if (detail.edgeVisual === 'activates') return { text: 'rxn: stim', color: st.color };
    if (detail.edgeVisual === 'mixed') return { text: 'rxn: inh/stim', color: st.color };
    return { text: `${detail.sharedReactions.length} rxn, ${link.publications}p`, color: st.color };
  }
  if (detail.edgeVisual === 'biochemical') return { text: `biochem, ${link.publications}p`, color: '#9a5204' };
  if (detail.edgeVisual === 'direct') return { text: `direct, ${link.publications}p`, color: '#5b21b6' };
  return { text: `complex, ${link.publications}p`, color: '#4d626d' };
}

function edgeHeadline(anchor: Entity, detail: ConnectionDetail): string {
  const { entity, link } = detail.connection;
  if (link.kind === 'cellage') {
    const eff = link.effect === 'Induces' ? 'induces senescence' : link.effect === 'Inhibits' ? 'inhibits senescence' : 'has senescence evidence';
    return `${anchor.label} ${eff} (CellAge)`;
  }
  if (link.kind === 'genage') {
    return `${anchor.label} listed in GenAge Human`;
  }
  if (detail.causalLinks.length > 0) {
    return causalDirectionSummary(anchor.id, detail.causalLinks);
  }
  if (detail.sharedReactions.length > 0) {
    const roles = formatReactionRoles(detail);
    return `${countLabel(detail.sharedReactions.length, 'shared Reactome reaction')}${roles.length ? ` (${roles.join(', ')})` : ''}`;
  }
  return `${edgePalette[detail.edgeVisual].shortLabel} (BioGRID)`;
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
  const causalText = detail.causalLinks.length
    ? ` SIGNOR: ${causalDirectionSummary(anchor.id, detail.causalLinks)}.`
    : '';
  const methodText = detail.methods.length
    ? detail.methods.join(', ')
    : detail.assayKind ? assayKindLabels[detail.assayKind] : 'Physical association';
  const rxnText = detail.sharedReactions.length
    ? (() => {
      const roles = formatReactionRoles(detail);
      const first = detail.sharedReactions[0].name;
      const rolePart = roles.length ? ` (${roles.join(', ')})` : '';
      return ` Reactome: ${countLabel(detail.sharedReactions.length, 'shared reaction')}, e.g. ${first}${rolePart}.`;
    })()
    : '';
  return `${entity.label}${effectNote ? ` (${effectNote}${oppNote})` : ''}:${causalText} BioGRID: ${methodText}, ${countLabel(link.publications, 'paper')}, ${countLabel(link.records, 'assay')}.${rxnText}`;
}

function LegendSwatch({ kind }: { kind: EdgeVisual }) {
  const st = edgePalette[kind];
  return <svg className="legend-line-svg" width="32" height="14" viewBox="0 0 32 14" aria-hidden="true">
    <line x1="2" x2="30" y1="7" y2="7" stroke={st.color} strokeWidth={st.badge ? 2.4 : 2} strokeDasharray={st.dash} strokeLinecap="round" />
    {st.badge && <g>
      <circle cx="16" cy="7" r="5.2" fill={st.badgeFill} stroke={st.color} strokeWidth={1.4} />
      {st.badge !== '○' && <text x="16" y="10" textAnchor="middle" fontSize="9.2" fontWeight="700" fill={st.badgeText}>{st.badge}</text>}
    </g>}
  </svg>;
}

interface PositionedNode {
  detail: ConnectionDetail;
  id: string;
  x: number;
  y: number;
  angle: number;
  ring: 1 | 2;
  group: NodeGroup;
  edgeKind: EdgeVisual;
  strokeWidth: number;
}

interface RoutedEdge {
  path: string;
  bx: number;
  by: number;
}

function routeEdge(
  cx: number,
  cy: number,
  x: number,
  y: number,
  ring: 1 | 2,
  mode: 'pills' | 'circos',
  obstacles: { x: number; y: number }[],
  pillW: number,
  pillH: number,
  manuallyMoved: boolean,
): RoutedEdge {
  const vx = x - cx;
  const vy = y - cy;
  const len = Math.hypot(vx, vy);
  if (len < 1 || mode === 'circos') {
    const t = mode === 'circos' ? 0.88 : 0.56;
    return {
      path: `M ${cx.toFixed(1)} ${cy.toFixed(1)} L ${x.toFixed(1)} ${y.toFixed(1)}`,
      bx: cx + vx * t,
      by: cy + vy * t,
    };
  }
  if (ring === 1 && !manuallyMoved) {
    const t = 0.55;
    return {
      path: `M ${cx.toFixed(1)} ${cy.toFixed(1)} L ${x.toFixed(1)} ${y.toFixed(1)}`,
      bx: cx + vx * t,
      by: cy + vy * t,
    };
  }

  // Unit perpendicular normal
  const nx = -vy / len;
  const ny = vx / len;

  // Detect any Ring-1 obstacle near the straight spoke from (cx, cy) to (x, y)
  let worstDist = Infinity;
  let worstSigned = 0;
  const clearance = Math.max(pillW * 0.58, pillH * 0.95);
  for (const obs of obstacles) {
    const ox = obs.x - cx;
    const oy = obs.y - cy;
    const proj = (ox * vx + oy * vy) / (len * len);
    if (proj < 0.14 || proj > 0.86) continue;
    const perp = ox * nx + oy * ny;
    if (Math.abs(perp) < clearance && Math.abs(perp) < worstDist) {
      worstDist = Math.abs(perp);
      worstSigned = perp;
    }
  }

  let bend = 0;
  let sign = 1;
  if (worstDist < clearance) {
    sign = worstSigned >= 0 ? -1 : 1;
    bend = Math.max(58, Math.min(92, (clearance - worstDist) * 1.45 + 48));
  } else if (ring === 2) {
    bend = 16;
    sign = 1;
  }

  if (bend === 0) {
    const t = 0.58;
    return {
      path: `M ${cx.toFixed(1)} ${cy.toFixed(1)} L ${x.toFixed(1)} ${y.toFixed(1)}`,
      bx: cx + vx * t,
      by: cy + vy * t,
    };
  }

  const qx = (cx + x) / 2 + nx * bend * sign;
  const qy = (cy + y) / 2 + ny * bend * sign;
  const t = ring === 2 ? 0.68 : 0.56;
  const mt = 1 - t;
  const bx = mt * mt * cx + 2 * mt * t * qx + t * t * x;
  const by = mt * mt * cy + 2 * mt * t * qy + t * t * y;

  return {
    path: `M ${cx.toFixed(1)} ${cy.toFixed(1)} Q ${qx.toFixed(1)} ${qy.toFixed(1)} ${x.toFixed(1)} ${y.toFixed(1)}`,
    bx,
    by,
  };
}

function escapeXml(value: string) {
  return value
    .replaceAll('&', '&amp;')
    .replaceAll('<', '&lt;')
    .replaceAll('>', '&gt;')
    .replaceAll('"', '&quot;');
}

const MIN_ZOOM = 0.4;
const MAX_ZOOM = 4;
const DRAG_THRESHOLD = 6;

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
  const uid = useId().replace(/[^a-zA-Z0-9_-]/g, '');
  const svgRef = useRef<SVGSVGElement>(null);
  const canvasRef = useRef<HTMLDivElement>(null);

  const dragModeRef = useRef<
    | { kind: 'pan'; pointerId: number; startClientX: number; startClientY: number; startSvgX: number; startSvgY: number; startPanX: number; startPanY: number }
    | { kind: 'node'; pointerId: number; nodeId: string; startClientX: number; startClientY: number; startSvgX: number; startSvgY: number; startDx: number; startDy: number }
    | null
  >(null);
  const draggedRef = useRef(false);

  const [hoveredId, setHoveredId] = useState('');
  const [selectedFsId, setSelectedFsId] = useState('');
  const [legendFocus, setLegendFocus] = useState<EdgeVisual | ''>('');
  const [zoom, setZoom] = useState(1);
  const [pan, setPan] = useState({ x: 0, y: 0 });
  const [rotationDeg, setRotationDeg] = useState(0);
  const [isFullscreen, setIsFullscreen] = useState(false);
  const [findQuery, setFindQuery] = useState('');
  const [nodeOffsets, setNodeOffsets] = useState<Record<string, { dx: number; dy: number }>>({});
  const [trail, setTrail] = useState<{ id: string; label: string }[]>([{ id: anchor.id, label: anchor.label }]);

  const panRef = useRef(pan);
  panRef.current = pan;
  const zoomRef = useRef(zoom);
  zoomRef.current = zoom;

  // Reset per-gene view controls when switching anchor gene (keep fullscreen active for seamless browsing).
  useEffect(() => {
    setHoveredId('');
    setSelectedFsId('');
    setRotationDeg(0);
    setFindQuery('');
    setZoom(1);
    setPan({ x: 0, y: 0 });
    setNodeOffsets({});
    setTrail(prev => {
      const idx = prev.findIndex(item => item.id === anchor.id);
      if (idx >= 0) return prev.slice(0, idx + 1);
      return [...prev.slice(-6), { id: anchor.id, label: anchor.label }];
    });
  }, [anchor.id, anchor.label]);

  // Lock background scroll and add keyboard shortcuts in fullscreen mode.
  useEffect(() => {
    if (!isFullscreen) return;
    const prevOverflow = document.body.style.overflow;
    document.body.style.overflow = 'hidden';
    const onKey = (e: KeyboardEvent) => {
      const target = e.target as HTMLElement | null;
      const typing = target && (target.tagName === 'INPUT' || target.tagName === 'TEXTAREA' || target.isContentEditable);
      if (e.key === 'Escape') {
        e.preventDefault();
        setIsFullscreen(false);
        return;
      }
      if (typing || e.ctrlKey || e.metaKey || e.altKey) return;
      if (e.key === '+' || e.key === '=') {
        e.preventDefault();
        setZoom(z => Math.min(MAX_ZOOM, Math.round((z + (z < 1 ? 0.25 : 0.5)) * 100) / 100));
      } else if (e.key === '-') {
        e.preventDefault();
        setZoom(z => Math.max(MIN_ZOOM, Math.round((z - (z <= 1 ? 0.25 : 0.5)) * 100) / 100));
      } else if (e.key === '[') {
        e.preventDefault();
        setRotationDeg(r => (r - 30) % 360);
      } else if (e.key === ']') {
        e.preventDefault();
        setRotationDeg(r => (r + 30) % 360);
      } else if (e.key === '0') {
        e.preventDefault();
        setZoom(1);
        setPan({ x: 0, y: 0 });
        setRotationDeg(0);
        setFindQuery('');
        setSelectedFsId('');
        setNodeOffsets({});
      }
    };
    window.addEventListener('keydown', onKey);
    return () => {
      document.body.style.overflow = prevOverflow;
      window.removeEventListener('keydown', onKey);
    };
  }, [isFullscreen]);

  const count = details.length;
  const radialHub = count > 36;
  const rotRad = (rotationDeg * Math.PI) / 180;

  const layout = useMemo(() => {
    const visualPriority = (d: ConnectionDetail) => {
      if (nodeGroup(d) === 'record') return 0;
      if (d.edgeVisual === 'inhibits' || d.edgeVisual === 'activates' || d.edgeVisual === 'mixed') return 1;
      if (d.sharedReactions.length > 0) return 2;
      return 3;
    };
    const items = [...details].sort((a, b) => {
      const pa = visualPriority(a), pb = visualPriority(b);
      if (radialHub) {
        const ra = pa <= 2 ? pa : sectorRank[nodeGroup(a)] + 3;
        const rb = pb <= 2 ? pb : sectorRank[nodeGroup(b)] + 3;
        return ra - rb || b.connection.link.publications - a.connection.link.publications || a.connection.entity.label.localeCompare(b.connection.entity.label);
      }
      return pa - pb || b.connection.link.publications - a.connection.link.publications || a.connection.entity.label.localeCompare(b.connection.entity.label);
    });

    const placed: PositionedNode[] = [];
    if (!radialHub) {
      const pillW = count > 14 ? 104 : 116;
      const pillH = count > 14 ? 34 : 38;
      const ring1Count = count <= 10 ? count : Math.min(12, Math.max(8, Math.floor(count * 0.38)));
      const ring1 = items.slice(0, ring1Count);
      const ring2 = items.slice(ring1Count);
      const ringSort = (x: ConnectionDetail, y: ConnectionDetail) =>
        edgeOrder.indexOf(x.edgeVisual) - edgeOrder.indexOf(y.edgeVisual)
        || sectorRank[nodeGroup(x)] - sectorRank[nodeGroup(y)]
        || x.connection.entity.label.localeCompare(y.connection.entity.label);
      ring1.sort(ringSort);
      ring2.sort(ringSort);

      const rx1 = ring1.length <= 6 ? 190 : 216;
      const ry1 = ring1.length <= 6 ? 138 : 162;
      const rx2 = ring2.length ? Math.max(368, Math.ceil((ring2.length * (pillW + 14)) / (2 * Math.PI))) : 0;
      const ry2 = ring2.length ? Math.max(276, Math.round(rx2 * 0.72)) : 0;
      const maxRx = ring2.length ? rx2 : rx1;
      const maxRy = ring2.length ? ry2 : ry1;
      const cx = Math.max(340, maxRx + pillW / 2 + 34);
      const cy = maxRy + pillH / 2 + 34;

      const placeRing = (ring: ConnectionDetail[], rx: number, ry: number, phase: number, ringNum: 1 | 2) => {
        ring.forEach((detail, idx) => {
          const angle = -Math.PI / 2 + phase + rotRad + (2 * Math.PI * idx) / Math.max(1, ring.length);
          const pubs = detail.connection.link.publications;
          const boost = edgePalette[detail.edgeVisual].widthBoost ?? 0;
          placed.push({
            detail,
            id: `partner-${detail.connection.link.id}`,
            x: cx + Math.cos(angle) * rx,
            y: cy + Math.sin(angle) * ry,
            angle,
            ring: ringNum,
            group: nodeGroup(detail),
            edgeKind: detail.edgeVisual,
            strokeWidth: detail.connection.link.kind === 'interaction'
              ? Math.min(3.4, 1.25 + boost + Math.log10(Math.max(1, pubs) + 1) * 0.85)
              : 2.0,
          });
        });
      };

      placeRing(ring1, rx1, ry1, 0, 1);
      if (ring2.length) placeRing(ring2, rx2, ry2, Math.PI / ring2.length, 2);

      return {
        mode: 'pills' as const,
        pillW,
        pillH,
        rx1,
        ry1,
        rx2,
        ry2,
        cx,
        cy,
        radius: maxRx,
        width: Math.ceil(cx * 2),
        height: Math.ceil(cy * 2 + 46),
        nodes: placed,
      };
    }

    const radius = Math.max(204, Math.ceil((count * 12.6) / (2 * Math.PI)));
    const labelBand = 104;
    const cx = radius + labelBand + 24;
    const cy = radius + labelBand + 24;
    items.forEach((detail, idx) => {
      const angle = -Math.PI / 2 + rotRad + (2 * Math.PI * idx) / count;
      const pubs = detail.connection.link.publications;
      const boost = edgePalette[detail.edgeVisual].widthBoost ?? 0;
      placed.push({
        detail,
        id: `partner-${detail.connection.link.id}`,
        x: cx + Math.cos(angle) * radius,
        y: cy + Math.sin(angle) * radius,
        angle,
        ring: 1,
        group: nodeGroup(detail),
        edgeKind: detail.edgeVisual,
        strokeWidth: detail.connection.link.kind === 'interaction'
          ? Math.min(3.1, 0.95 + boost + Math.log10(Math.max(1, pubs) + 1) * 0.72)
          : 1.9,
      });
    });

    return {
      mode: 'circos' as const,
      pillW: 0,
      pillH: 0,
      rx1: radius,
      ry1: radius,
      rx2: 0,
      ry2: 0,
      cx,
      cy,
      radius,
      width: Math.ceil(cx * 2),
      height: Math.ceil(cy * 2 + 46),
      nodes: placed,
    };
  }, [details, count, radialHub, rotRad]);

  const liveNodes = useMemo(() => {
    return layout.nodes.map(node => {
      const off = nodeOffsets[node.id];
      if (!off || (off.dx === 0 && off.dy === 0)) {
        return { ...node, moved: false };
      }
      const x = node.x + off.dx;
      const y = node.y + off.dy;
      return {
        ...node,
        x,
        y,
        angle: Math.atan2(y - layout.cy, x - layout.cx),
        moved: true,
      };
    });
  }, [layout.nodes, layout.cx, layout.cy, nodeOffsets]);

  const ring1Positions = useMemo(
    () => liveNodes.filter(n => n.ring === 1).map(n => ({ x: n.x, y: n.y })),
    [liveNodes],
  );

  const routedById = useMemo(() => {
    const map = new Map<string, RoutedEdge>();
    for (const node of liveNodes) {
      map.set(
        node.id,
        routeEdge(
          layout.cx,
          layout.cy,
          node.x,
          node.y,
          node.ring,
          layout.mode,
          node.ring === 2 ? ring1Positions : [],
          layout.pillW,
          layout.pillH,
          node.moved,
        ),
      );
    }
    return map;
  }, [liveNodes, layout.cx, layout.cy, layout.mode, layout.pillW, layout.pillH, ring1Positions]);

  const clientToSvg = useCallback((clientX: number, clientY: number) => {
    const svg = svgRef.current;
    if (!svg) return { x: layout.cx, y: layout.cy };
    const ctm = svg.getScreenCTM();
    if (!ctm) return { x: layout.cx, y: layout.cy };
    const pt = new DOMPoint(clientX, clientY).matrixTransform(ctm.inverse());
    return { x: pt.x, y: pt.y };
  }, [layout.cx, layout.cy]);

  const zoomAtSvgPoint = useCallback((nextZoomRaw: number, sx: number, sy: number) => {
    const prevZoom = zoomRef.current;
    const nextZoom = Math.max(MIN_ZOOM, Math.min(MAX_ZOOM, Math.round(nextZoomRaw * 100) / 100));
    if (nextZoom === prevZoom) return;
    const prevPan = panRef.current;
    const nextPanX = (sx - layout.cx) - ((sx - layout.cx - prevPan.x) / prevZoom) * nextZoom;
    const nextPanY = (sy - layout.cy) - ((sy - layout.cy - prevPan.y) / prevZoom) * nextZoom;
    setZoom(nextZoom);
    setPan({ x: nextPanX, y: nextPanY });
  }, [layout.cx, layout.cy]);

  // Smooth direct cursor-anchored wheel zoom on the canvas
  useEffect(() => {
    const el = canvasRef.current;
    if (!el) return;
    const onWheel = (e: WheelEvent) => {
      e.preventDefault();
      const factor = e.deltaY < 0 ? 1.16 : 1 / 1.16;
      const pt = clientToSvg(e.clientX, e.clientY);
      zoomAtSvgPoint(zoomRef.current * factor, pt.x, pt.y);
    };
    el.addEventListener('wheel', onWheel, { passive: false });
    return () => el.removeEventListener('wheel', onWheel);
  }, [clientToSvg, zoomAtSvgPoint]);

  const stepZoomIn = useCallback(() => {
    const cur = zoomRef.current;
    const step = cur < 1 ? 0.25 : 0.5;
    zoomAtSvgPoint(cur + step, layout.cx, layout.cy);
  }, [zoomAtSvgPoint, layout.cx, layout.cy]);

  const stepZoomOut = useCallback(() => {
    const cur = zoomRef.current;
    const step = cur <= 1 ? 0.25 : 0.5;
    zoomAtSvgPoint(cur - step, layout.cx, layout.cy);
  }, [zoomAtSvgPoint, layout.cx, layout.cy]);

  const resetCanvas = useCallback(() => {
    setZoom(1);
    setPan({ x: 0, y: 0 });
    setRotationDeg(0);
    setFindQuery('');
    setSelectedFsId('');
    setNodeOffsets({});
  }, []);

  const focusPartnerNode = useCallback((node: typeof liveNodes[number]) => {
    const targetZoom = Math.max(zoomRef.current, radialHub ? 2.2 : 1.5);
    setHoveredId('');
    setZoom(targetZoom);
    setPan({
      x: -(node.x - layout.cx) * targetZoom,
      y: -(node.y - layout.cy) * targetZoom,
    });
    if (isFullscreen) {
      setSelectedFsId(node.detail.connection.link.id);
    }
  }, [radialHub, isFullscreen, layout.cx, layout.cy]);

  const edgeCounts = useMemo(() => {
    const counts = new Map<EdgeVisual, number>();
    for (const n of layout.nodes) counts.set(n.edgeKind, (counts.get(n.edgeKind) ?? 0) + 1);
    return counts;
  }, [layout.nodes]);

  const activeEdgeKinds = useMemo(
    () => edgeOrder.filter(k => (edgeCounts.get(k) ?? 0) > 0),
    [edgeCounts],
  );

  const anchorGroup: NodeGroup = useMemo(() => {
    if (anchor.type !== 'Gene') return 'record';
    if (anchorProfile) return profileNodeGroup(anchorProfile);
    const cellageLink = details.find(d => d.connection.link.kind === 'cellage')?.connection.link;
    if (cellageLink?.effect === 'Induces') return 'induces';
    if (cellageLink?.effect === 'Inhibits') return 'inhibits';
    if (cellageLink) return 'unclear';
    if (details.some(d => d.connection.link.kind === 'genage')) return 'genage-only';
    return 'gene';
  }, [anchor.type, anchorProfile, details]);
  const anchorPalette = nodePalette[anchorGroup];

  const activeNodeGroups = useMemo(() => {
    const order: NodeGroup[] = ['induces', 'inhibits', 'unclear', 'genage-only', 'record'];
    const present = new Set(layout.nodes.map(n => n.group));
    if (anchor.type === 'Gene') present.add(anchorGroup);
    return order.filter(k => present.has(k));
  }, [layout.nodes, anchor.type, anchorGroup]);

  const activeLegendFilter = legendFocus && activeEdgeKinds.includes(legendFocus) ? legendFocus : '';
  const findNeedle = findQuery.trim().toLowerCase();
  const findMatches = useMemo(
    () => (findNeedle ? liveNodes.filter(n => n.detail.connection.entity.label.toLowerCase().includes(findNeedle)) : []),
    [findNeedle, liveNodes],
  );

  const hoveredNode = liveNodes.find(n => n.detail.connection.link.id === hoveredId);
  const fsSelectedNode = isFullscreen && selectedFsId
    ? liveNodes.find(n => n.detail.connection.link.id === selectedFsId)
    : undefined;

  const anchorSub = anchorProfile?.cellage_effect === 'Induces'
    ? 'induces senescence'
    : anchorProfile?.cellage_effect === 'Inhibits'
      ? 'inhibits senescence'
      : anchorProfile?.genage_basis ? 'GenAge gene' : '';

  const title = `${anchor.label} connections`;
  const source = 'HALO gene atlas (SIGNOR 4.0, BioGRID 4.4.244, GenAge 21, CellAge 3, Reactome 98)';
  const hasManualOffsets = Object.keys(nodeOffsets).length > 0;
  const isModified = zoom !== 1 || Math.abs(pan.x) > 1 || Math.abs(pan.y) > 1 || rotationDeg !== 0 || Boolean(findNeedle) || hasManualOffsets;

  // Build self-contained publication-grade SVG with title and full legend on download.
  const save = () => {
    if (!svgRef.current) return;
    const clone = svgRef.current.cloneNode(true) as SVGSVGElement;
    clone.removeAttribute('style');
    const cam = clone.querySelector('.radial-camera');
    if (cam) cam.setAttribute('transform', 'translate(0 30)');

    const hasBioGrid = layout.nodes.some(n => n.detail.connection.link.kind === 'interaction');
    const legendCols = layout.width >= 680 ? 2 : 1;
    const edgeLegendRows = Math.ceil(activeEdgeKinds.length / legendCols);
    const legendHeight = 52 + edgeLegendRows * 20 + (activeNodeGroups.length ? 26 : 0);
    const exportHeight = layout.height + 30 + legendHeight;

    clone.setAttribute('width', String(layout.width));
    clone.setAttribute('height', String(exportHeight));
    clone.setAttribute('viewBox', `0 0 ${layout.width} ${exportHeight}`);
    for (const control of clone.querySelectorAll('[tabindex]')) control.removeAttribute('tabindex');

    const ns = 'http://www.w3.org/2000/svg';
    const bg = document.createElementNS(ns, 'rect');
    bg.setAttribute('width', String(layout.width));
    bg.setAttribute('height', String(exportHeight));
    bg.setAttribute('fill', '#ffffff');
    clone.insertBefore(bg, clone.firstChild);

    const headerG = document.createElementNS(ns, 'g');
    const titleEl = document.createElementNS(ns, 'text');
    titleEl.setAttribute('x', '20');
    titleEl.setAttribute('y', '24');
    titleEl.setAttribute('font-size', '14');
    titleEl.setAttribute('font-weight', '700');
    titleEl.setAttribute('fill', '#18334b');
    titleEl.textContent = title;
    const countEl = document.createElementNS(ns, 'text');
    countEl.setAttribute('x', String(layout.width - 20));
    countEl.setAttribute('y', '24');
    countEl.setAttribute('text-anchor', 'end');
    countEl.setAttribute('font-size', '11');
    countEl.setAttribute('fill', '#52656d');
    countEl.textContent = `${countLabel(count, 'connection')} (360° layout${rotationDeg ? `, ${rotationDeg}°` : ''})`;
    headerG.append(titleEl, countEl);
    clone.appendChild(headerG);

    const legendY = layout.height + 36;
    const colW = Math.floor((layout.width - 40) / legendCols);
    const parts: string[] = [
      `<text x="0" y="0" font-size="10.5" fill="#4a5f72">${escapeXml(source)}</text>`,
    ];
    if (hasBioGrid) {
      parts.push(`<text x="0" y="16" font-size="10.5" font-weight="700" fill="#2b3d45">BioGRID physical association</text>`);
    }
    activeEdgeKinds.forEach((kind, i) => {
      const st = edgePalette[kind];
      const col = i % legendCols;
      const row = Math.floor(i / legendCols);
      const x = col * colW;
      const y = 33 + row * 20;
      const dashAttr = st.dash ? ` stroke-dasharray="${st.dash}"` : '';
      const badgeMarkup = st.badge
        ? `<circle cx="15" cy="-3.5" r="5.4" fill="${st.badgeFill}" stroke="${st.color}" stroke-width="1.4" />${st.badge !== '○' ? `<text x="15" y="-0.3" text-anchor="middle" font-size="9.2" font-weight="700" fill="${st.badgeText}">${escapeXml(st.badge)}</text>` : ''}`
        : '';
      parts.push(
        `<g transform="translate(${x} ${y})"><line x1="0" x2="30" y1="-3.5" y2="-3.5" stroke="${st.color}" stroke-width="${st.badge ? 2.5 : 2}"${dashAttr} stroke-linecap="round" />${badgeMarkup}<text x="38" y="0" font-size="10.5" fill="#2b3d45">${escapeXml(st.label)} (${edgeCounts.get(kind)})</text></g>`,
      );
    });
    if (activeNodeGroups.length > 0) {
      const baseY = 33 + edgeLegendRows * 20 + 6;
      let cursorX = 82;
      const groupItems = activeNodeGroups.map(group => {
        const p = nodePalette[group];
        const x = cursorX;
        cursorX += 24 + p.label.length * 6;
        return `<g transform="translate(${x} 0)"><circle cx="4" cy="-3.5" r="4" fill="${p.dot}" /><text x="12" y="0" font-size="10.5" fill="#2b3d45">${escapeXml(p.label)}</text></g>`;
      }).join('');
      parts.push(`<g transform="translate(0 ${baseY})"><text x="0" y="0" font-size="10.5" font-weight="700" fill="#2b3d45">Gene color:</text>${groupItems}</g>`);
    }
    const wrapper = new DOMParser().parseFromString(
      `<svg xmlns="${ns}"><g transform="translate(20 ${legendY})">${parts.join('')}</g></svg>`,
      'image/svg+xml',
    );
    if (wrapper.documentElement.firstChild) {
      clone.appendChild(clone.ownerDocument.importNode(wrapper.documentElement.firstChild, true));
    }

    const filename = 'halo-' + anchor.label.toLowerCase().replace(/[^a-z0-9]+/g, '-') + '-connections.svg';
    downloadText(new XMLSerializer().serializeToString(clone), 'image/svg+xml;charset=utf-8', filename);
  };

  // Pointer handlers for canvas background panning
  const startCanvasPan = (event: ReactPointerEvent<HTMLDivElement>) => {
    if (!event.isPrimary || event.button !== 0) return;
    const target = event.target as HTMLElement | null;
    if (target?.closest('.radial-dock, .radial-meta-pill, .radial-fs-inspector, .radial-hover-card')) return;
    if (dragModeRef.current) return;
    const pt = clientToSvg(event.clientX, event.clientY);
    dragModeRef.current = {
      kind: 'pan',
      pointerId: event.pointerId,
      startClientX: event.clientX,
      startClientY: event.clientY,
      startSvgX: pt.x,
      startSvgY: pt.y,
      startPanX: panRef.current.x,
      startPanY: panRef.current.y,
    };
    draggedRef.current = false;
  };

  const startNodeDrag = (event: ReactPointerEvent<SVGGElement>, nodeId: string) => {
    if (!event.isPrimary || event.button !== 0) return;
    event.stopPropagation();
    const pt = clientToSvg(event.clientX, event.clientY);
    const curOff = nodeOffsets[nodeId] ?? { dx: 0, dy: 0 };
    dragModeRef.current = {
      kind: 'node',
      pointerId: event.pointerId,
      nodeId,
      startClientX: event.clientX,
      startClientY: event.clientY,
      startSvgX: pt.x,
      startSvgY: pt.y,
      startDx: curOff.dx,
      startDy: curOff.dy,
    };
    draggedRef.current = false;
  };

  const movePointer = (event: ReactPointerEvent<HTMLDivElement>) => {
    const mode = dragModeRef.current;
    const canvas = canvasRef.current;
    if (!mode || !canvas || mode.pointerId !== event.pointerId) return;

    const screenDist = Math.hypot(event.clientX - mode.startClientX, event.clientY - mode.startClientY);
    if (!draggedRef.current) {
      if (screenDist < DRAG_THRESHOLD) return;
      draggedRef.current = true;
      canvas.setAttribute(mode.kind === 'pan' ? 'data-panning' : 'data-dragging-node', '');
      try {
        canvas.setPointerCapture(event.pointerId);
      } catch {
        // Ignore if pointer capture is unavailable
      }
      setHoveredId('');
    }

    const pt = clientToSvg(event.clientX, event.clientY);
    if (mode.kind === 'pan') {
      setPan({
        x: mode.startPanX + (pt.x - mode.startSvgX),
        y: mode.startPanY + (pt.y - mode.startSvgY),
      });
    } else {
      const z = zoomRef.current || 1;
      const dx = mode.startDx + (pt.x - mode.startSvgX) / z;
      const dy = mode.startDy + (pt.y - mode.startSvgY) / z;
      setNodeOffsets(prev => ({ ...prev, [mode.nodeId]: { dx, dy } }));
    }
  };

  const endPointer = (event: ReactPointerEvent<HTMLDivElement>) => {
    if (dragModeRef.current?.pointerId !== event.pointerId) return;
    dragModeRef.current = null;
    canvasRef.current?.removeAttribute('data-panning');
    canvasRef.current?.removeAttribute('data-dragging-node');
  };

  const handleCanvasDoubleClick = (event: ReactMouseEvent<HTMLDivElement>) => {
    const target = event.target as HTMLElement | null;
    if (target?.closest('.figure-action, .radial-dock, .radial-meta-pill, .radial-fs-inspector')) return;
    if (zoomRef.current >= 2) {
      setZoom(1);
      setPan({ x: 0, y: 0 });
    } else {
      const pt = clientToSvg(event.clientX, event.clientY);
      zoomAtSvgPoint(zoomRef.current * 1.45, pt.x, pt.y);
    }
  };

  const handleEdgeSelect = (linkId: string) => {
    if (isFullscreen) {
      setSelectedFsId(prev => prev === linkId ? '' : linkId);
    } else {
      onEdge(linkId);
    }
  };

  const handleNodeClick = (node: typeof liveNodes[number]) => {
    const { entity, link } = node.detail.connection;
    if (entity.id === anchor.id) return;
    if (isFullscreen) {
      setSelectedFsId(prev => prev === link.id ? '' : link.id);
    } else {
      onNode(entity.id);
    }
  };

  const handleNodeDoubleClick = (event: ReactMouseEvent, node: typeof liveNodes[number]) => {
    event.stopPropagation();
    const { entity } = node.detail.connection;
    if (entity.id !== anchor.id) {
      onNode(entity.id);
    }
  };

  const bgShiftX = Math.round(pan.x * 0.45);
  const bgShiftY = Math.round(pan.y * 0.45);
  const showHoverCard = Boolean(hoveredNode) && (!isFullscreen || hoveredNode?.detail.connection.link.id !== selectedFsId);

  return <figure
    className={`research-figure radial-figure${isFullscreen ? ' is-fullscreen' : ''}`}
    role={isFullscreen ? 'dialog' : undefined}
    aria-modal={isFullscreen || undefined}
    aria-label={isFullscreen ? `${anchor.label} interactive 360-degree connection map` : undefined}
    data-fullscreen={isFullscreen ? 'true' : undefined}
  >
    {isFullscreen && (
      <div className="radial-fs-topbar">
        <div className="radial-fs-trail" aria-label="Visited gene path">
          {trail.map((item, idx) => {
            const isCurrent = item.id === anchor.id;
            return <span key={item.id} style={{ display: 'inline-flex', alignItems: 'center', gap: 6 }}>
              {idx > 0 && <span className="radial-trail-sep" aria-hidden="true">/</span>}
              <button
                type="button"
                className={`radial-trail-crumb${isCurrent ? ' current' : ''}`}
                disabled={isCurrent}
                onClick={() => onNode(item.id)}
              >
                {item.label}
              </button>
            </span>;
          })}
          <span className="radial-fs-count">
            {countLabel(count, 'connection')}
            {rotationDeg ? ` (360° layout, ${rotationDeg}°)` : ''}
          </span>
        </div>
        <div className="radial-fs-actions">
          <div className="radial-find-wrap">
            <input
              type="search"
              className="radial-find-input"
              aria-label="Spotlight partner gene"
              placeholder="Spotlight partner..."
              value={findQuery}
              onChange={e => { setHoveredId(''); setFindQuery(e.target.value); }}
              onKeyDown={e => {
                if (e.key === 'Enter' && findMatches.length > 0) {
                  e.preventDefault();
                  focusPartnerNode(findMatches[0]);
                }
              }}
            />
            {findNeedle && (
              <span className="radial-find-count">
                {findMatches.length} {findMatches.length === 1 ? 'match' : 'matches'}
              </span>
            )}
          </div>
          <button
            type="button"
            className="radial-fs-exit-btn"
            aria-pressed="true"
            onClick={() => setIsFullscreen(false)}
          >
            Exit fullscreen
          </button>
        </div>
      </div>
    )}

    <div className="radial-filter-strip" aria-label="Interaction line and node legend">
      <div className="radial-legend-row" role="group" aria-label="Filter diagram highlight by interaction line type">
        {activeEdgeKinds.map(kind => {
          const st = edgePalette[kind];
          const pressed = activeLegendFilter === kind;
          return <button
            key={kind}
            type="button"
            className={`legend-chip${pressed ? ' active' : ''}`}
            aria-pressed={pressed}
            onClick={() => setLegendFocus(prev => prev === kind ? '' : kind)}
            title={st.label}
          >
            <LegendSwatch kind={kind} />
            <span>{st.shortLabel} ({edgeCounts.get(kind)})</span>
          </button>;
        })}
        {activeLegendFilter && (
          <button type="button" className="legend-reset" onClick={() => setLegendFocus('')}>Show all</button>
        )}
      </div>
      {activeNodeGroups.length > 0 && (
        <div className="radial-node-legend" aria-label="Gene senescence color key">
          {activeNodeGroups.map(group => {
            const p = nodePalette[group];
            return <span className="node-swatch" key={group}>
              <i style={{ background: p.dot }} aria-hidden="true" />
              {p.label}
            </span>;
          })}
        </div>
      )}
    </div>

    <div className="radial-stage-wrap">
    <div
      ref={canvasRef}
      className="radial-canvas"
      style={{ backgroundPosition: `${bgShiftX}px ${bgShiftY}px` }}
      onPointerDown={startCanvasPan}
      onPointerMove={movePointer}
      onPointerUp={endPointer}
      onPointerCancel={endPointer}
      onLostPointerCapture={endPointer}
      onDoubleClick={handleCanvasDoubleClick}
      onClickCapture={e => {
        if (draggedRef.current && e.detail !== 0) {
          draggedRef.current = false;
          e.preventDefault();
          e.stopPropagation();
        }
      }}
    >
      <svg
        ref={svgRef}
        className="research-figure-svg radial-svg"
        viewBox={`0 0 ${layout.width} ${layout.height}`}
        preserveAspectRatio="xMidYMid meet"
        aria-labelledby={`${uid}-title ${uid}-source`}
        role="group"
        fontFamily="system-ui, -apple-system, 'Segoe UI', Arial, sans-serif"
        fill="#18334b"
        onPointerLeave={() => setHoveredId('')}
      >
        <title id={`${uid}-title`}>{title}</title>
        <desc id={`${uid}-source`}>{source}</desc>
        <defs>
          <filter id={`${uid}-card-shadow`} x="-14%" y="-16%" width="128%" height="140%">
            <feDropShadow dx="0" dy="2" stdDeviation="3" floodColor="#132c3e" floodOpacity="0.09" />
          </filter>
          <filter id={`${uid}-hero-shadow`} x="-20%" y="-24%" width="140%" height="156%">
            <feDropShadow dx="0" dy="4" stdDeviation="6" floodColor="#132c3e" floodOpacity="0.14" />
          </filter>
        </defs>

        <g
          className="radial-camera"
          data-pan-x={Math.round(pan.x)}
          data-pan-y={Math.round(pan.y)}
          data-zoom={zoom}
          transform={`translate(${(layout.cx + pan.x).toFixed(2)} ${(layout.cy + pan.y).toFixed(2)}) scale(${zoom}) translate(${-layout.cx} ${-layout.cy})`}
        >
          {/* Subtle concentric orbit guides */}
          {layout.mode === 'pills' ? (
            <g pointerEvents="none">
              <ellipse cx={layout.cx} cy={layout.cy} rx={layout.rx1} ry={layout.ry1}
                fill="none" stroke="#e4edf2" strokeWidth={1} strokeDasharray="3 5" />
              {layout.rx2 > 0 && (
                <ellipse cx={layout.cx} cy={layout.cy} rx={layout.rx2} ry={layout.ry2}
                  fill="none" stroke="#e8f0f4" strokeWidth={1} strokeDasharray="3 5" />
              )}
            </g>
          ) : (
            <circle cx={layout.cx} cy={layout.cy} r={layout.radius}
              fill="none" stroke="#e1ebf0" strokeWidth={1.2} pointerEvents="none" />
          )}

          {/* Mechanism-encoded radial / curved edges */}
          <g>
            {liveNodes
              .slice()
              .sort((a, b) => edgeOrder.indexOf(b.edgeKind) - edgeOrder.indexOf(a.edgeKind))
              .map(node => {
                const { entity, link } = node.detail.connection;
                const style = edgePalette[node.edgeKind];
                const current = link.id === active || link.id === hoveredId || (isFullscreen && link.id === selectedFsId);
                const matchesLegend = !activeLegendFilter || node.edgeKind === activeLegendFilter;
                const matchesSearch = !findNeedle || entity.label.toLowerCase().includes(findNeedle);
                const focusId = hoveredId || (isFullscreen && !findNeedle ? selectedFsId : '');
                const dimmed = !matchesLegend || !matchesSearch || (Boolean(focusId) && focusId !== link.id);
                const routed = routedById.get(node.id)!;
                const detailText = interactionDetailText(node.detail);
                const ariaLabel = `${relationLabel(link)} between ${anchor.label} and ${entity.label}${detailText ? ' (' + detailText + ')' : ''}`;
                const baseOpacity = layout.mode === 'circos'
                  ? Math.max(0.28, (style.baseOpacity ?? 0.78) - 0.18)
                  : (style.baseOpacity ?? 0.88);
                const showBadge = Boolean(style.badge) && (
                  layout.mode === 'pills'
                  || node.edgeKind === 'inhibits'
                  || node.edgeKind === 'activates'
                  || node.edgeKind === 'mixed'
                  || current
                );
                const badgeR = layout.mode === 'circos' ? (current ? 6.5 : 4.6) : (current ? 8.8 : 7.4);

                return <g
                  key={link.id}
                  data-relationship={link.id}
                  data-interaction-kind={node.edgeKind}
                  role="button"
                  tabIndex={0}
                  aria-label={ariaLabel}
                  aria-current={link.id === active || undefined}
                  className="figure-action radial-edge-group"
                  onClick={() => handleEdgeSelect(link.id)}
                  onPointerEnter={() => setHoveredId(link.id)}
                  onFocus={() => setHoveredId(link.id)}
                  onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); handleEdgeSelect(link.id); } }}
                >
                  <title>{hoverSummary(anchor, anchorProfile, node.detail)}</title>
                  <path d={routed.path} fill="none" stroke="transparent" strokeWidth={layout.mode === 'circos' ? 9 : 16} />
                  {current && (
                    <path d={routed.path} fill="none" stroke={style.color}
                      strokeWidth={Math.max(6.5, node.strokeWidth + 4.2)} opacity={0.18} strokeLinecap="round" pointerEvents="none" />
                  )}
                  <path className="figure-mark" d={routed.path} fill="none" stroke={style.color}
                    strokeWidth={current ? Math.max(3, node.strokeWidth + 1) : node.strokeWidth}
                    strokeDasharray={style.dash}
                    opacity={dimmed ? 0.11 : (current ? 1 : baseOpacity)}
                    strokeLinecap="round" />
                  {showBadge && !dimmed && <g pointerEvents="none">
                    <circle cx={routed.bx.toFixed(1)} cy={routed.by.toFixed(1)} r={badgeR}
                      fill={style.badgeFill} stroke={style.color} strokeWidth={1.6} />
                    {style.badge !== '○' && <text
                      x={routed.bx.toFixed(1)}
                      y={(routed.by + (layout.mode === 'circos' ? 3.1 : 3.7)).toFixed(1)}
                      textAnchor="middle"
                      fontSize={layout.mode === 'circos' ? 8.8 : 11.2}
                      fontWeight={700}
                      fill={style.badgeText}>
                      {style.badge}
                    </text>}
                  </g>}
                </g>;
              })}
          </g>

          {/* Draggable interactive partner nodes */}
          <g>
            {liveNodes.map(node => {
              const { entity, link } = node.detail.connection;
              const palette = nodePalette[node.group];
              const isHighlighted = link.id === active || link.id === hoveredId || (isFullscreen && link.id === selectedFsId)
                || (Boolean(findNeedle) && entity.label.toLowerCase().includes(findNeedle));
              const matchesLegend = !activeLegendFilter || node.edgeKind === activeLegendFilter;
              const matchesSearch = !findNeedle || entity.label.toLowerCase().includes(findNeedle);
              const focusId = hoveredId || (isFullscreen && !findNeedle ? selectedFsId : '');
              const dimmed = !matchesLegend || !matchesSearch || (Boolean(focusId) && focusId !== link.id);
              const clickable = entity.id !== anchor.id;

              if (layout.mode === 'pills') {
                const sub = pillSubtext(anchor.id, node.detail);
                const shortName = link.kind === 'cellage' ? 'CellAge' : link.kind === 'genage' ? 'GenAge' : entity.label;
                const label = shortName.length > 13 ? shortName.slice(0, 12) + '…' : shortName;
                const rx = node.group === 'record' ? 4 : 9;
                const x0 = node.x - layout.pillW / 2;
                const y0 = node.y - layout.pillH / 2;

                return <g
                  key={node.id}
                  data-molecule={node.id}
                  data-senescence-group={node.group}
                  data-moved={node.moved ? 'true' : undefined}
                  role={clickable ? 'button' : undefined}
                  tabIndex={clickable ? 0 : undefined}
                  aria-label={entity.label}
                  className={`radial-node-group${clickable ? ' figure-action' : ''}`}
                  opacity={dimmed ? 0.18 : 1}
                  onPointerDown={e => startNodeDrag(e, node.id)}
                  onClick={() => handleNodeClick(node)}
                  onDoubleClick={e => handleNodeDoubleClick(e, node)}
                  onPointerEnter={() => setHoveredId(link.id)}
                  onFocus={() => setHoveredId(link.id)}
                  onKeyDown={clickable ? e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); handleNodeClick(node); } } : undefined}
                >
                  <title>{hoverSummary(anchor, anchorProfile, node.detail)}</title>
                  {isHighlighted && (
                    <rect
                      x={x0 - 3}
                      y={y0 - 3}
                      width={layout.pillW + 6}
                      height={layout.pillH + 6}
                      rx={rx + 2}
                      fill="none"
                      stroke={palette.stroke}
                      strokeWidth={2}
                      opacity={0.35}
                      pointerEvents="none"
                    />
                  )}
                  <rect
                    className="figure-mark"
                    x={x0}
                    y={y0}
                    width={layout.pillW}
                    height={layout.pillH}
                    rx={rx}
                    fill={isHighlighted ? '#ffffff' : palette.fill}
                    stroke={isHighlighted ? '#132c3e' : palette.stroke}
                    strokeWidth={isHighlighted ? 2.2 : 1.45}
                    filter={isHighlighted ? `url(#${uid}-hero-shadow)` : `url(#${uid}-card-shadow)`}
                  />
                  <circle cx={x0 + 10} cy={node.y} r={3.2} fill={palette.dot} pointerEvents="none" />
                  <text
                    x={node.x + 4}
                    y={node.y - 2.5}
                    textAnchor="middle"
                    fontSize={count > 14 ? 11.4 : 12.2}
                    fontWeight={700}
                    fill="#132c3e"
                  >
                    {label}
                  </text>
                  <text
                    x={node.x + 4}
                    y={node.y + 10.8}
                    textAnchor="middle"
                    fontSize={9.4}
                    fontWeight={node.detail.causalLinks.length ? 700 : 500}
                    fill={sub.color}
                  >
                    {sub.text}
                  </text>
                </g>;
              }

              const deg = (node.angle * 180) / Math.PI;
              const leftSide = Math.cos(node.angle) < -0.001;
              const rotate = leftSide ? deg + 180 : deg;
              const labelDist = 9.5;
              const label = entity.label.length > 15 ? entity.label.slice(0, 14) + '…' : entity.label;
              const dotR = isHighlighted ? 5.8 : (node.edgeKind === 'inhibits' || node.edgeKind === 'activates' ? 4.5 : 3.6);

              return <g
                key={node.id}
                data-molecule={node.id}
                data-senescence-group={node.group}
                data-moved={node.moved ? 'true' : undefined}
                role={clickable ? 'button' : undefined}
                tabIndex={clickable ? 0 : undefined}
                aria-label={entity.label}
                className={`radial-node-group${clickable ? ' figure-action' : ''}`}
                opacity={dimmed ? 0.16 : 1}
                onPointerDown={e => startNodeDrag(e, node.id)}
                onClick={() => handleNodeClick(node)}
                onDoubleClick={e => handleNodeDoubleClick(e, node)}
                onPointerEnter={() => setHoveredId(link.id)}
                onFocus={() => setHoveredId(link.id)}
                onKeyDown={clickable ? e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); handleNodeClick(node); } } : undefined}
              >
                <title>{hoverSummary(anchor, anchorProfile, node.detail)}</title>
                {isHighlighted && (
                  <circle cx={node.x} cy={node.y} r={dotR + 5} fill={palette.dot} opacity={0.22} pointerEvents="none" />
                )}
                <circle
                  className="figure-mark"
                  cx={node.x}
                  cy={node.y}
                  r={dotR}
                  fill={palette.dot}
                  stroke={isHighlighted ? '#132c3e' : '#ffffff'}
                  strokeWidth={isHighlighted ? 2.1 : 1}
                />
                <text
                  transform={`translate(${node.x.toFixed(1)} ${node.y.toFixed(1)}) rotate(${rotate.toFixed(1)})`}
                  x={leftSide ? -labelDist : labelDist}
                  y={3.3}
                  textAnchor={leftSide ? 'end' : 'start'}
                  fontSize={isHighlighted ? 12 : (count > 140 ? 9.6 : 10.6)}
                  fontWeight={isHighlighted || node.edgeKind === 'inhibits' || node.edgeKind === 'activates' ? 700 : 500}
                  fill={isHighlighted ? '#132c3e' : (node.edgeKind === 'inhibits' ? '#991b1b' : node.edgeKind === 'activates' ? '#166534' : '#2a3e48')}
                >
                  {label}
                </text>
              </g>;
            })}
          </g>

          {/* Focal hero center gene node */}
          <rect
            x={layout.cx - 72}
            y={layout.cy - 29}
            width={144}
            height={58}
            rx={14}
            fill={anchorPalette.stroke}
            opacity={0.1}
            pointerEvents="none"
          />
          <g data-molecule={anchor.id} data-senescence-group={anchorGroup}>
            <rect
              x={layout.cx - 67}
              y={layout.cy - 24}
              width={134}
              height={48}
              rx={11}
              fill={anchorPalette.fill}
              stroke={anchorPalette.stroke}
              strokeWidth={2.5}
              filter={`url(#${uid}-hero-shadow)`}
            />
            <text
              x={layout.cx}
              y={anchorSub ? layout.cy - 2.5 : layout.cy + 5.5}
              textAnchor="middle"
              fontSize={15}
              fontWeight={700}
              fill="#132c3e"
            >
              {anchor.label}
            </text>
            {anchorSub && (
              <text
                x={layout.cx}
                y={layout.cy + 13.5}
                textAnchor="middle"
                fontSize={10.2}
                fill={anchorPalette.stroke}
                fontWeight={600}
              >
                {anchorSub}
              </text>
            )}
          </g>
        </g>
      </svg>

      {/* Floating hover tooltip card */}
      {showHoverCard && hoveredNode && (() => {
        const d = hoveredNode.detail;
        const { entity, link } = d.connection;
        const st = edgePalette[hoveredNode.edgeKind];
        const gp = nodePalette[hoveredNode.group];
        const methodText = d.methods.length ? d.methods.slice(0, 2).join(', ') : (d.assayKind ? assayKindLabels[d.assayKind] : '');
        return (
          <div className="radial-hover-card" role="status" aria-live="polite">
            <div className="radial-hover-head">
              <strong>{entity.label}</strong>
              <span
                className="radial-hover-pill"
                style={{ background: gp.fill, borderColor: gp.stroke, color: gp.stroke }}
              >
                {gp.label}
              </span>
            </div>
            <p className="radial-hover-edge" style={{ color: st.color }}>
              <span className="radial-hover-dot" style={{ background: st.color }} aria-hidden="true" />
              <span>{edgeHeadline(anchor, d)}</span>
            </p>
            {link.kind === 'interaction' ? (
              <p className="radial-hover-meta">
                {methodText ? `${methodText}; ` : ''}
                {countLabel(link.publications, 'paper')}, {countLabel(link.records, 'assay')}
                {d.sharedReactions.length > 0 ? `; ${countLabel(d.sharedReactions.length, 'Reactome reaction')}` : ''}.
              </p>
            ) : (
              <p className="radial-hover-meta">
                {link.kind === 'cellage'
                  ? `CellAge (${countLabel(link.records, 'record')})`
                  : `GenAge Human${link.basis ? ` (${link.basis})` : ''}`}
              </p>
            )}
            <p className="radial-hover-tip">
              {isFullscreen
                ? 'Click to inspect, double-click to recenter, or drag node to move.'
                : 'Click gene to recenter, click line for papers, or drag node to move.'}
            </p>
          </div>
        );
      })()}

      {/* Bottom-left subtle metadata & SVG export pill */}
      <div className="radial-meta-pill">
        <span className="radial-meta-text">{countLabel(count, 'connection')}</span>
        {rotationDeg !== 0 && (
          <span className="radial-angle-badge">360° layout, {rotationDeg}°</span>
        )}
        <button type="button" className="figure-download" onClick={save}>Download figure (SVG)</button>
      </div>

      {/* Bottom-right floating interactive control dock */}
      <div className="radial-dock" role="group" aria-label="Connection diagram zoom">
        <button type="button" aria-label="Zoom out connections" title="Zoom out (-)" disabled={zoom <= MIN_ZOOM} onClick={stepZoomOut}>−</button>
        <span className="radial-zoom-pct" title="Current zoom">{Math.round(zoom * 100)}%</span>
        <button type="button" aria-label="Zoom in connections" title="Zoom in (+)" disabled={zoom >= MAX_ZOOM} onClick={stepZoomIn}>+</button>
        <span className="radial-dock-sep" aria-hidden="true" />
        <button type="button" aria-label="Rotate diagram counter-clockwise" title="Rotate -30 degrees ([)" onClick={() => setRotationDeg(r => (r - 30) % 360)}>↺</button>
        <button type="button" aria-label="Rotate diagram clockwise" title="Rotate +30 degrees (])" onClick={() => setRotationDeg(r => (r + 30) % 360)}>↻</button>
        {isModified && (
          <button type="button" className="radial-reset-btn" title="Reset zoom, pan, rotation, and moved nodes (0)" onClick={resetCanvas}>
            Reset
          </button>
        )}
        {!isFullscreen && (
          <>
            <span className="radial-dock-sep" aria-hidden="true" />
            <button
              type="button"
              className="radial-fs-btn"
              aria-pressed={false}
              onClick={() => { setHoveredId(''); setIsFullscreen(true); }}
            >
              Fullscreen
            </button>
          </>
        )}
      </div>
    </div>

      {/* Fullscreen docked side inspector panel (sits cleanly beside the canvas) */}
      {fsSelectedNode && (() => {
        const d = fsSelectedNode.detail;
        const { entity, link } = d.connection;
        const gp = nodePalette[fsSelectedNode.group];
        const st = edgePalette[fsSelectedNode.edgeKind];
        return (
          <aside className="radial-fs-inspector" role="region" aria-label="Selected connection summary">
            <div className="radial-fs-inspector-head">
              <div>
                <h3>{anchor.label} &amp; {entity.label}</h3>
                <span
                  className="radial-hover-pill"
                  style={{ marginTop: 4, background: gp.fill, borderColor: gp.stroke, color: gp.stroke }}
                >
                  {gp.label}
                </span>
              </div>
              <button
                type="button"
                className="radial-fs-inspector-close"
                aria-label="Close connection summary"
                onClick={() => setSelectedFsId('')}
              >
                ×
              </button>
            </div>

            <div className="radial-fs-inspector-section">
              <h4>Relationship</h4>
              <p style={{ color: st.color, fontWeight: 600 }}>{edgeHeadline(anchor, d)}</p>
              {d.opposing && anchorProfile?.cellage_effect && (
                <p style={{ marginTop: 4, color: '#9a3412', fontSize: '.8rem' }}>
                  Opposite senescence polarity to {anchor.label} ({anchorProfile.cellage_effect.toLowerCase()} senescence).
                </p>
              )}
            </div>

            {d.causalLinks.length > 0 && (
              <div className="radial-fs-inspector-section">
                <h4>SIGNOR 4.0 causal signaling ({d.causalLinks.length})</h4>
                <ul>
                  {d.causalLinks.map(c => (
                    <li key={`${c.from_id}-${c.to_id}`}>
                      <strong>{c.from}</strong> {c.polarity} <strong>{c.to}</strong>
                      {c.mechanisms.length > 0 ? ` (${c.mechanisms[0]})` : ''}
                      {c.residues.length > 0 ? ` at ${c.residues.slice(0, 3).join(', ')}` : ''}
                    </li>
                  ))}
                </ul>
              </div>
            )}

            {link.kind === 'interaction' && (
              <div className="radial-fs-inspector-section">
                <h4>BioGRID physical evidence</h4>
                <p>
                  {countLabel(link.publications, 'paper')}, {countLabel(link.records, 'assay')}
                  {d.methods.length > 0 ? ` (${d.methods.slice(0, 3).join(', ')})` : ''}.
                </p>
              </div>
            )}

            {d.sharedReactions.length > 0 && (
              <div className="radial-fs-inspector-section">
                <h4>Shared Reactome reactions ({d.sharedReactions.length})</h4>
                <ul>
                  {d.sharedReactions.slice(0, 4).map(r => (
                    <li key={r.id}>{r.name}</li>
                  ))}
                </ul>
              </div>
            )}

            <div className="radial-fs-inspector-actions">
              {entity.id !== anchor.id && (
                <button
                  type="button"
                  className="radial-fs-primary-btn"
                  onClick={() => onNode(entity.id)}
                >
                  Center on {entity.label}
                </button>
              )}
              <button
                type="button"
                className="radial-fs-secondary-btn"
                onClick={() => { setIsFullscreen(false); onEdge(link.id); }}
              >
                Inspect evidence
              </button>
              {entity.type === 'Gene' && (
                <a className="radial-fs-profile-link" href={entityPath(entity.id)}>
                  Gene page
                </a>
              )}
            </div>
          </aside>
        );
      })()}
    </div>
  </figure>;
}
