import './geneConnections.css';
import { useCallback, useEffect, useId, useMemo, useRef, useState, type PointerEvent } from 'react';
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
  return <svg className="legend-line-svg" width="38" height="16" viewBox="0 0 38 16" aria-hidden="true">
    <line x1="2" x2="36" y1="8" y2="8" stroke={st.color} strokeWidth={st.badge ? 2.6 : 2.1} strokeDasharray={st.dash} strokeLinecap="round" />
    {st.badge && <g>
      <circle cx="19" cy="8" r="6" fill={st.badgeFill} stroke={st.color} strokeWidth={1.5} />
      {st.badge !== '○' && <text x="19" y="11.2" textAnchor="middle" fontSize="10" fontWeight="700" fill={st.badgeText}>{st.badge}</text>}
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

const MIN_ZOOM = 0.5;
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
  const id = useId();
  const svgRef = useRef<SVGSVGElement>(null);
  const plotRef = useRef<HTMLDivElement>(null);
  const dragRef = useRef<{ id: number; x: number; y: number; left: number; top: number }>();
  const draggedRef = useRef(false);

  const [hoveredId, setHoveredId] = useState('');
  const [selectedFsId, setSelectedFsId] = useState('');
  const [legendFocus, setLegendFocus] = useState<EdgeVisual | ''>('');
  const [zoom, setZoom] = useState(1);
  const [rotationDeg, setRotationDeg] = useState(0);
  const [isFullscreen, setIsFullscreen] = useState(false);
  const [findQuery, setFindQuery] = useState('');

  // Reset per-gene view controls when switching anchor gene (keep fullscreen active for seamless 360 browsing).
  useEffect(() => {
    setHoveredId('');
    setSelectedFsId('');
    setRotationDeg(0);
    setFindQuery('');
    setZoom(1);
    plotRef.current?.scrollTo(0, 0);
  }, [anchor.id]);

  // Lock background scroll and add keyboard shortcuts while in fullscreen mode.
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
        setRotationDeg(0);
        setFindQuery('');
        setSelectedFsId('');
      }
    };
    window.addEventListener('keydown', onKey);
    return () => {
      document.body.style.overflow = prevOverflow;
      window.removeEventListener('keydown', onKey);
    };
  }, [isFullscreen]);

  const applyZoom = useCallback((nextZoom: number) => {
    const clamped = Math.max(MIN_ZOOM, Math.min(MAX_ZOOM, Math.round(nextZoom * 100) / 100));
    const el = plotRef.current;
    if (el) {
      const prev = zoom;
      const wasFitted = prev <= 1;
      const cx = el.scrollLeft + el.clientWidth / 2;
      const cy = el.scrollTop + el.clientHeight / 2;
      const ratio = clamped / prev;
      setZoom(clamped);
      requestAnimationFrame(() => {
        if (wasFitted && clamped > 1) {
          el.scrollTo({
            left: Math.max(0, (el.scrollWidth - el.clientWidth) / 2),
            top: Math.max(0, (el.scrollHeight - el.clientHeight) / 2),
          });
        } else {
          el.scrollTo({
            left: Math.max(0, cx * ratio - el.clientWidth / 2),
            top: Math.max(0, cy * ratio - el.clientHeight / 2),
          });
        }
      });
    } else {
      setZoom(clamped);
    }
  }, [zoom]);

  const stepZoomIn = useCallback(() => {
    const step = zoom < 1 ? 0.25 : 0.5;
    applyZoom(zoom + step);
  }, [zoom, applyZoom]);

  const stepZoomOut = useCallback(() => {
    const step = zoom <= 1 ? 0.25 : 0.5;
    applyZoom(zoom - step);
  }, [zoom, applyZoom]);

  const resetCanvas = useCallback(() => {
    setZoom(1);
    setRotationDeg(0);
    setFindQuery('');
    setSelectedFsId('');
    requestAnimationFrame(() => plotRef.current?.scrollTo(0, 0));
  }, []);

  // Wheel zoom: direct scroll zooms in fullscreen; Ctrl/Cmd+wheel (or trackpad pinch) zooms inline.
  useEffect(() => {
    const el = plotRef.current;
    if (!el) return;
    const onWheel = (e: WheelEvent) => {
      if (!isFullscreen && !e.ctrlKey && !e.metaKey) return;
      e.preventDefault();
      const delta = e.deltaY < 0 ? 0.2 : -0.2;
      setZoom(prev => {
        const next = Math.max(MIN_ZOOM, Math.min(MAX_ZOOM, Math.round((prev + delta) * 100) / 100));
        if (next === prev) return prev;
        const rect = el.getBoundingClientRect();
        const px = e.clientX - rect.left;
        const py = e.clientY - rect.top;
        const ratio = next / prev;
        requestAnimationFrame(() => {
          el.scrollTo({
            left: Math.max(0, (el.scrollLeft + px) * ratio - px),
            top: Math.max(0, (el.scrollTop + py) * ratio - py),
          });
        });
        return next;
      });
    };
    el.addEventListener('wheel', onWheel, { passive: false });
    return () => el.removeEventListener('wheel', onWheel);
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
      const pillW = count > 14 ? 98 : 112;
      const pillH = count > 14 ? 32 : 36;
      const ring1Count = count <= 11 ? count : Math.min(12, Math.max(8, Math.floor(count * 0.38)));
      const ring1 = items.slice(0, ring1Count);
      const ring2 = items.slice(ring1Count);
      const ringSort = (x: ConnectionDetail, y: ConnectionDetail) =>
        edgeOrder.indexOf(x.edgeVisual) - edgeOrder.indexOf(y.edgeVisual)
        || sectorRank[nodeGroup(x)] - sectorRank[nodeGroup(y)]
        || x.connection.entity.label.localeCompare(y.connection.entity.label);
      ring1.sort(ringSort);
      ring2.sort(ringSort);

      const rx1 = ring1.length <= 6 ? 185 : 208;
      const ry1 = ring1.length <= 6 ? 132 : 154;
      const rx2 = ring2.length ? Math.max(352, Math.ceil((ring2.length * (pillW + 10)) / (2 * Math.PI))) : 0;
      const ry2 = ring2.length ? Math.max(264, Math.round(rx2 * 0.72)) : 0;
      const maxRx = ring2.length ? rx2 : rx1;
      const maxRy = ring2.length ? ry2 : ry1;
      const cx = Math.max(320, maxRx + pillW / 2 + 24);
      const cy = maxRy + pillH / 2 + 40;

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
              ? Math.min(3.5, 1.2 + boost + Math.log10(Math.max(1, pubs) + 1) * 0.9)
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
        cx,
        cy,
        radius: maxRx,
        width: Math.ceil(cx * 2),
        plotHeight: Math.ceil(cy + maxRy + pillH / 2 + 20),
        nodes: placed,
      };
    }

    const radius = Math.max(198, Math.ceil((count * 12.6) / (2 * Math.PI)));
    const labelBand = 96;
    const cx = radius + labelBand + 20;
    const cy = radius + labelBand + 34;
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
          ? Math.min(3.2, 0.95 + boost + Math.log10(Math.max(1, pubs) + 1) * 0.75)
          : 1.9,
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
      plotHeight: Math.ceil(cy + radius + labelBand + 16),
      nodes: placed,
    };
  }, [details, count, radialHub, rotRad]);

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
    () => (findNeedle ? layout.nodes.filter(n => n.detail.connection.entity.label.toLowerCase().includes(findNeedle)) : []),
    [findNeedle, layout.nodes],
  );
  const focusPartnerNode = useCallback((node: PositionedNode) => {
    const el = plotRef.current;
    if (el && zoom > 1) {
      el.scrollTo({
        left: Math.max(0, node.x * zoom - el.clientWidth / 2),
        top: Math.max(0, node.y * zoom - el.clientHeight / 2),
        behavior: 'smooth',
      });
    }
    if (isFullscreen) {
      setSelectedFsId(node.detail.connection.link.id);
    }
  }, [zoom, isFullscreen]);
  const hasBioGrid = layout.nodes.some(n => n.detail.connection.link.kind === 'interaction');
  const legendCols = layout.width >= 680 ? 2 : 1;
  const edgeLegendRows = Math.ceil(activeEdgeKinds.length / legendCols);
  const figureHeight = layout.plotHeight + 48 + edgeLegendRows * 20 + (activeNodeGroups.length ? 26 : 0);
  const hovered = layout.nodes.find(n => n.detail.connection.link.id === hoveredId)?.detail;
  const fsSelected = isFullscreen && selectedFsId
    ? layout.nodes.find(n => n.detail.connection.link.id === selectedFsId)?.detail
    : undefined;

  const anchorSub = anchorProfile?.cellage_effect === 'Induces'
    ? 'induces senescence'
    : anchorProfile?.cellage_effect === 'Inhibits'
      ? 'inhibits senescence'
      : anchorProfile?.genage_basis ? 'GenAge gene' : '';

  const title = `${anchor.label} connections`;
  const source = 'HALO gene atlas (SIGNOR 4.0, BioGRID 4.4.244, GenAge 21, CellAge 3, Reactome 98)';
  const isModified = zoom !== 1 || rotationDeg !== 0 || Boolean(findNeedle);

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

  const startDrag = (event: PointerEvent<HTMLDivElement>) => {
    if (!event.isPrimary || event.button !== 0) return;
    const el = plotRef.current;
    if (!el) return;
    dragRef.current = { id: event.pointerId, x: event.clientX, y: event.clientY, left: el.scrollLeft, top: el.scrollTop };
    draggedRef.current = false;
  };

  const moveDrag = (event: PointerEvent<HTMLDivElement>) => {
    const start = dragRef.current;
    const el = plotRef.current;
    if (!start || !el || start.id !== event.pointerId) return;
    const dx = event.clientX - start.x;
    const dy = event.clientY - start.y;
    if (!draggedRef.current) {
      if (Math.hypot(dx, dy) < DRAG_THRESHOLD) return;
      draggedRef.current = true;
      el.setAttribute('data-panning', '');
      try {
        el.setPointerCapture(event.pointerId);
      } catch {
        // Ignore if pointer capture is unavailable
      }
      setHoveredId('');
    }
    el.scrollTo(start.left - dx, start.top - dy);
  };

  const endDrag = (event: PointerEvent<HTMLDivElement>) => {
    if (dragRef.current?.id !== event.pointerId) return;
    dragRef.current = undefined;
    plotRef.current?.removeAttribute('data-panning');
  };

  const handleEdgeSelect = (linkId: string) => {
    if (isFullscreen) {
      setSelectedFsId(prev => prev === linkId ? '' : linkId);
    } else {
      onEdge(linkId);
    }
  };

  const scaledWidth = zoom !== 1 ? Math.round(layout.width * zoom) : undefined;
  const scaledHeight = zoom !== 1 ? Math.round(figureHeight * zoom) : undefined;

  return <figure
    className={`research-figure radial-figure${isFullscreen ? ' is-fullscreen' : ''}`}
    role={isFullscreen ? 'dialog' : undefined}
    aria-modal={isFullscreen || undefined}
    aria-label={isFullscreen ? `${anchor.label} interactive 360-degree connection map` : undefined}
    data-fullscreen={isFullscreen ? 'true' : undefined}
  >
    <div className="radial-toolbar">
      <p className="radial-readout" aria-live="polite">
        {hovered
          ? hoverSummary(anchor, anchorProfile, hovered)
          : findNeedle
            ? `${countLabel(findMatches.length, 'partner')} matching "${findQuery.trim()}"${findMatches.length ? ' (press Enter to jump to match)' : ''}.`
            : 'Click a legend line to filter, drag to pan, rotate 360°, or click a gene or line to inspect.'}
      </p>
      <div className="radial-controls-bar">
        {(isFullscreen || count > 18) && (
          <input
            type="search"
            className="radial-find-input"
            aria-label="Spotlight partner gene"
            placeholder="Spotlight partner..."
            value={findQuery}
            onChange={e => setFindQuery(e.target.value)}
            onKeyDown={e => {
              if (e.key === 'Enter' && findMatches.length > 0) {
                e.preventDefault();
                focusPartnerNode(findMatches[0]);
              }
            }}
          />
        )}
        <div className="radial-zoom" role="group" aria-label="Connection diagram zoom">
          <button type="button" aria-label="Zoom in connections" title="Zoom in" disabled={zoom >= MAX_ZOOM} onClick={stepZoomIn}>+</button>
          <button type="button" aria-label="Zoom out connections" title="Zoom out" disabled={zoom <= MIN_ZOOM} onClick={stepZoomOut}>−</button>
          <span className="radial-zoom-pct">{Math.round(zoom * 100)}%</span>
          <button type="button" aria-label="Rotate diagram counter-clockwise" title="Rotate -30 degrees" onClick={() => setRotationDeg(r => (r - 30) % 360)}>↺</button>
          <button type="button" aria-label="Rotate diagram clockwise" title="Rotate +30 degrees" onClick={() => setRotationDeg(r => (r + 30) % 360)}>↻</button>
          {isModified && <button type="button" onClick={resetCanvas}>Reset</button>}
          <button
            type="button"
            className="radial-fs-btn"
            aria-pressed={isFullscreen}
            onClick={() => setIsFullscreen(prev => !prev)}
          >
            {isFullscreen ? 'Exit fullscreen' : 'Fullscreen'}
          </button>
        </div>
      </div>
    </div>

    <div className="radial-legend" aria-label="Interaction line and node legend">
      <div className="radial-legend-row" role="group" aria-label="Filter diagram highlight by interaction line type">
        <span className="legend-heading">Lines:</span>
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
      {activeNodeGroups.length > 0 && <div className="radial-legend-row radial-node-legend">
        <span className="legend-heading">Genes:</span>
        {activeNodeGroups.map(group => {
          const p = nodePalette[group];
          return <span className="node-swatch" key={group}>
            <i style={{ background: p.dot }} aria-hidden="true" />
            {p.label}
          </span>;
        })}
      </div>}
    </div>

    <div
      ref={plotRef}
      className={`research-figure-plot radial-plot${zoom > 1 ? ' research-figure-wide' : ''}`}
      onPointerDown={startDrag}
      onPointerMove={moveDrag}
      onPointerUp={endDrag}
      onPointerCancel={endDrag}
      onLostPointerCapture={endDrag}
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
        className="research-figure-svg"
        width={scaledWidth ?? layout.width}
        height={scaledHeight ?? figureHeight}
        viewBox={`0 0 ${layout.width} ${figureHeight}`}
        style={zoom <= 1 ? {
          width: 'auto',
          maxWidth: zoom === 1 ? `min(100%, ${layout.width}px)` : `min(${Math.round(zoom * 100)}%, ${Math.round(layout.width * zoom)}px)`,
          maxHeight: isFullscreen
            ? (zoom === 1 ? 'calc(100vh - 180px)' : `calc((100vh - 180px) * ${zoom})`)
            : (zoom === 1 ? 'min(65vh, 41rem)' : `calc(min(65vh, 41rem) * ${zoom})`),
          height: 'auto',
          margin: '0 auto',
        } : undefined}
        aria-labelledby={`${id}-title ${id}-source`}
        role="group"
        fontFamily="Arial, Helvetica, sans-serif"
        fill="#18334b"
        onPointerLeave={() => setHoveredId('')}
      >
        <title id={`${id}-title`}>{title}</title>
        <desc id={`${id}-source`}>{source}</desc>
        <rect width="100%" height="100%" fill="#fff" />

        <text x={20} y={24} fontSize={13.5} fontWeight={700} fill="#18334b">{title}</text>
        <text x={layout.width - 20} y={24} textAnchor="end" fontSize={11} fill="#52656d">
          {countLabel(count, 'connection')} (360° layout{rotationDeg ? `, ${rotationDeg}°` : ''})
        </text>

        {/* Subtle circular guides */}
        {layout.mode === 'circos' && (
          <circle cx={layout.cx} cy={layout.cy} r={layout.radius} fill="none" stroke="#e4edf1" strokeWidth={1} />
        )}

        {/* Mechanism-encoded radial edges */}
        <g>
          {layout.nodes
            .slice()
            .sort((a, b) => edgeOrder.indexOf(b.edgeKind) - edgeOrder.indexOf(a.edgeKind))
            .map(node => {
              const { entity, link } = node.detail.connection;
              const style = edgePalette[node.edgeKind];
              const current = link.id === active || link.id === hoveredId || (isFullscreen && link.id === selectedFsId);
              const matchesLegend = !activeLegendFilter || node.edgeKind === activeLegendFilter;
              const matchesSearch = !findNeedle || entity.label.toLowerCase().includes(findNeedle);
              const dimmed = (hoveredId && hoveredId !== link.id) || !matchesLegend || !matchesSearch;
              const path = `M ${layout.cx} ${layout.cy} L ${node.x.toFixed(1)} ${node.y.toFixed(1)}`;
              const detailText = interactionDetailText(node.detail);
              const ariaLabel = `${relationLabel(link)} between ${anchor.label} and ${entity.label}${detailText ? ' (' + detailText + ')' : ''}`;
              const baseOpacity = layout.mode === 'circos'
                ? Math.max(0.32, (style.baseOpacity ?? 0.78) - 0.16)
                : (style.baseOpacity ?? 0.86);
              const badgeT = layout.mode === 'circos' ? 0.89 : (node.ring === 2 ? 0.76 : 0.56);
              const bx = layout.cx + (node.x - layout.cx) * badgeT;
              const by = layout.cy + (node.y - layout.cy) * badgeT;
              const showBadge = Boolean(style.badge) && (
                layout.mode === 'pills'
                || node.edgeKind === 'inhibits'
                || node.edgeKind === 'activates'
                || node.edgeKind === 'mixed'
                || current
              );
              const badgeR = layout.mode === 'circos' ? (current ? 6 : 4.6) : (current ? 8.2 : 7);

              return <g key={link.id} data-relationship={link.id} data-interaction-kind={node.edgeKind}
                role="button" tabIndex={0} aria-label={ariaLabel} aria-current={link.id === active || undefined}
                className="figure-action"
                onClick={() => handleEdgeSelect(link.id)}
                onPointerEnter={() => setHoveredId(link.id)}
                onFocus={() => setHoveredId(link.id)}
                onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); handleEdgeSelect(link.id); } }}>
                <title>{hoverSummary(anchor, anchorProfile, node.detail)}</title>
                <path d={path} fill="none" stroke="transparent" strokeWidth={layout.mode === 'circos' ? 8 : 14} />
                <path className="figure-mark" d={path} fill="none" stroke={style.color}
                  strokeWidth={current ? Math.max(2.9, node.strokeWidth + 0.9) : node.strokeWidth}
                  strokeDasharray={style.dash}
                  opacity={dimmed ? 0.12 : (current ? 1 : baseOpacity)}
                  strokeLinecap="round" />
                {showBadge && !dimmed && <g pointerEvents="none">
                  <circle cx={bx.toFixed(1)} cy={by.toFixed(1)} r={badgeR}
                    fill={style.badgeFill} stroke={style.color} strokeWidth={1.6} />
                  {style.badge !== '○' && <text
                    x={bx.toFixed(1)}
                    y={(by + (layout.mode === 'circos' ? 3 : 3.6)).toFixed(1)}
                    textAnchor="middle"
                    fontSize={layout.mode === 'circos' ? 8.5 : 11}
                    fontWeight={700}
                    fill={style.badgeText}>
                    {style.badge}
                  </text>}
                </g>}
              </g>;
            })}
        </g>

        {/* Partner nodes */}
        <g>
          {layout.nodes.map(node => {
            const { entity, link } = node.detail.connection;
            const palette = nodePalette[node.group];
            const isHighlighted = link.id === active || link.id === hoveredId || (isFullscreen && link.id === selectedFsId)
              || (Boolean(findNeedle) && entity.label.toLowerCase().includes(findNeedle));
            const matchesLegend = !activeLegendFilter || node.edgeKind === activeLegendFilter;
            const matchesSearch = !findNeedle || entity.label.toLowerCase().includes(findNeedle);
            const dimmed = (hoveredId && hoveredId !== link.id) || !matchesLegend || !matchesSearch;
            const clickable = entity.id !== anchor.id;

            if (layout.mode === 'pills') {
              const sub = pillSubtext(anchor.id, node.detail);
              const shortName = link.kind === 'cellage' ? 'CellAge' : link.kind === 'genage' ? 'GenAge' : entity.label;
              const label = shortName.length > 13 ? shortName.slice(0, 12) + '…' : shortName;
              const pill = <g opacity={dimmed ? 0.2 : 1}>
                <title>{hoverSummary(anchor, anchorProfile, node.detail)}</title>
                <rect className="figure-mark"
                  x={node.x - layout.pillW / 2} y={node.y - layout.pillH / 2}
                  width={layout.pillW} height={layout.pillH}
                  rx={node.group === 'record' ? 2 : 6}
                  fill={palette.fill}
                  stroke={isHighlighted ? '#18334b' : palette.stroke}
                  strokeWidth={isHighlighted ? 2.5 : 1.5} />
                <text x={node.x} y={node.y - 2.5} textAnchor="middle" fontSize={count > 14 ? 11 : 12} fontWeight={700} fill="#18334b">{label}</text>
                <text x={node.x} y={node.y + 10.5} textAnchor="middle" fontSize={9.4} fontWeight={node.detail.causalLinks.length ? 700 : 500} fill={sub.color}>{sub.text}</text>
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

            const deg = (node.angle * 180) / Math.PI;
            const leftSide = Math.cos(node.angle) < -0.001;
            const rotate = leftSide ? deg + 180 : deg;
            const labelDist = 9;
            const label = entity.label.length > 15 ? entity.label.slice(0, 14) + '…' : entity.label;
            const dotR = isHighlighted ? 5.2 : (node.edgeKind === 'inhibits' || node.edgeKind === 'activates' ? 4.4 : 3.5);
            return <g key={node.id} data-molecule={node.id} data-senescence-group={node.group}
              role={clickable ? 'button' : undefined} tabIndex={clickable ? 0 : undefined}
              aria-label={entity.label} className={clickable ? 'figure-action' : undefined}
              opacity={dimmed ? 0.18 : 1}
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
                fontWeight={isHighlighted || node.edgeKind === 'inhibits' || node.edgeKind === 'activates' ? 700 : 500}
                fill={isHighlighted ? '#18334b' : (node.edgeKind === 'inhibits' ? '#991b1b' : node.edgeKind === 'activates' ? '#166534' : '#2a3e48')}>
                {label}
              </text>
            </g>;
          })}
        </g>

        {/* Focal center gene node */}
        <g data-molecule={anchor.id} data-senescence-group={anchorGroup}>
          <rect x={layout.cx - 64} y={layout.cy - 23} width={128} height={46} rx={8}
            fill={anchorPalette.fill} stroke={anchorPalette.stroke} strokeWidth={2.6} />
          <text x={layout.cx} y={anchorSub ? layout.cy - 2 : layout.cy + 5}
            textAnchor="middle" fontSize={14} fontWeight={700} fill="#18334b">{anchor.label}</text>
          {anchorSub && <text x={layout.cx} y={layout.cy + 13}
            textAnchor="middle" fontSize={10} fill={anchorPalette.stroke} fontWeight={600}>{anchorSub}</text>}
        </g>

        {/* Compact self-contained SVG legend for downloaded figures */}
        <g transform={`translate(20 ${layout.plotHeight + 12})`}>
          <text x={0} y={0} fontSize={10.5} fill="#4a5f72">{source}</text>
          {hasBioGrid && <text x={0} y={16} fontSize={10.5} fontWeight={700} fill="#2b3d45">BioGRID physical association</text>}
          {activeEdgeKinds.map((kind, i) => {
            const st = edgePalette[kind];
            const col = i % legendCols;
            const row = Math.floor(i / legendCols);
            const colW = Math.floor((layout.width - 40) / legendCols);
            const x = col * colW;
            const y = 33 + row * 20;
            return <g key={kind} transform={`translate(${x} ${y})`}>
              <line x1={0} x2={30} y1={-3.5} y2={-3.5} stroke={st.color} strokeWidth={st.badge ? 2.5 : 2} strokeDasharray={st.dash} strokeLinecap="round" />
              {st.badge && <g>
                <circle cx={15} cy={-3.5} r={5.4} fill={st.badgeFill} stroke={st.color} strokeWidth={1.4} />
                {st.badge !== '○' && <text x={15} y={-0.3} textAnchor="middle" fontSize={9.2} fontWeight={700} fill={st.badgeText}>{st.badge}</text>}
              </g>}
              <text x={38} y={0} fontSize={10.5} fill="#2b3d45">{st.label} ({edgeCounts.get(kind)})</text>
            </g>;
          })}
          {activeNodeGroups.length > 0 && (() => {
            const baseY = 33 + edgeLegendRows * 20 + 6;
            let cursorX = 82;
            return <g transform={`translate(0 ${baseY})`}>
              <text x={0} y={0} fontSize={10.5} fontWeight={700} fill="#2b3d45">Gene color:</text>
              {activeNodeGroups.map(group => {
                const p = nodePalette[group];
                const x = cursorX;
                cursorX += 24 + p.label.length * 6;
                return <g key={group} transform={`translate(${x} 0)`}>
                  <circle cx={4} cy={-3.5} r={4} fill={p.dot} />
                  <text x={12} y={0} fontSize={10.5} fill="#2b3d45">{p.label}</text>
                </g>;
              })}
            </g>;
          })()}
        </g>
      </svg>
    </div>

    {fsSelected && (
      <div className="radial-fs-selection" role="region" aria-label="Selected connection summary">
        <p>{hoverSummary(anchor, anchorProfile, fsSelected)}</p>
        {fsSelected.connection.entity.id !== anchor.id && (
          <button type="button" onClick={() => onNode(fsSelected.connection.entity.id)}>
            Center on {fsSelected.connection.entity.label}
          </button>
        )}
        <button type="button" onClick={() => { setIsFullscreen(false); onEdge(fsSelected.connection.link.id); }}>
          Inspect evidence
        </button>
        <button type="button" onClick={() => setSelectedFsId('')}>Dismiss</button>
      </div>
    )}

    <div className="radial-footer-bar">
      <p className="radial-hint">
        {isFullscreen
          ? 'Scroll to zoom, drag to pan, click any gene to recenter, press Esc to exit fullscreen.'
          : 'Ctrl+scroll to zoom, drag to pan, or open Fullscreen.'}
      </p>
      <button type="button" className="figure-download" onClick={save}>Download figure (SVG)</button>
    </div>
  </figure>;
}
