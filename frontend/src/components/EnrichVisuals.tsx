import { useMemo, useRef, useState } from 'react';
import type { CausalInteraction } from '../lib/api';
import { downloadText } from '../lib/download';
import {
  formatCompoundName,
  type BidirectionalCompoundHit,
  type BidirectionalInterventionAlignment,
  type EnrichmentRow,
  type InternalPhysicalPair,
  type RepurposingCompoundHit,
} from '../lib/enrichment';
import { entityPath, sitePath } from '../lib/site';

function formatPShort(value: number) {
  if (value >= 0.01) return value.toFixed(3);
  if (value >= 0.0001) return value.toFixed(4);
  return value.toExponential(1);
}

function truncateLabel(text: string, max = 38) {
  if (text.length <= max) return text;
  return text.slice(0, max - 3).trimEnd() + '...';
}

export interface DotPlotItem {
  id: string;
  name: string;
  category: string;
  overlap: number;
  background: number;
  fold_enrichment: number;
  fdr: number;
  genes: string[];
  tone?: 'default' | 'up' | 'down';
}

export function EnrichmentDotPlot({
  title,
  subtitle,
  items,
  isBidirectional = false,
}: {
  title: string;
  subtitle: string;
  items: DotPlotItem[];
  isBidirectional?: boolean;
}) {
  const svgRef = useRef<SVGSVGElement>(null);
  const [activeId, setActiveId] = useState<string | null>(null);

  const visible = useMemo(() => items.slice(0, 12), [items]);
  const active = useMemo(
    () => visible.find(it => it.id === activeId) ?? visible[0] ?? null,
    [visible, activeId],
  );

  if (!visible.length) return null;

  const scores = visible.map(it => Math.min(12, Math.max(0.05, -Math.log10(Math.max(it.fdr, 1e-12)))));
  const maxX = Math.max(2.2, Math.ceil(Math.max(...scores) * 1.12 * 2) / 2);
  const maxOverlap = Math.max(1, ...visible.map(it => it.overlap));

  const W = 860;
  const left = 310;
  const right = 148;
  const plotW = W - left - right;
  const top = 28;
  const rowH = 30;
  const bottom = 36;
  const H = top + visible.length * rowH + bottom;
  const xOf = (val: number) => left + (Math.min(val, maxX) / maxX) * plotW;
  const fdrLineX = xOf(-Math.log10(0.05));

  const ticks: number[] = [];
  const step = maxX <= 3 ? 0.5 : maxX <= 6 ? 1 : 2;
  for (let t = 0; t <= maxX + 1e-6; t += step) ticks.push(Number(t.toFixed(1)));

  const colorOf = (it: DotPlotItem) => {
    if (it.fdr >= 0.05) return '#94a6b0';
    if (it.tone === 'up') return '#b84435';
    if (it.tone === 'down') return '#1c5b71';
    return '#1c5b71';
  };

  const exportSvg = () => {
    const svg = svgRef.current;
    if (!svg) return;
    const xml = '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(svg);
    downloadText(xml, 'image/svg+xml;charset=utf-8', 'halo-enrichment-chart.svg');
  };

  return (
    <figure className="enrich-viz-card">
      <div className="enrich-viz-head">
        <div>
          <h3>{title}</h3>
          <p>{subtitle}</p>
        </div>
        <button type="button" className="viz-export-btn" onClick={exportSvg}>Download chart (SVG)</button>
      </div>

      <div className="viz-legend" aria-label="Chart legend">
        {isBidirectional ? (
          <>
            <span><i className="viz-dot" style={{ background: '#b84435' }} /> Up-regulated (FDR &lt; 0.05)</span>
            <span><i className="viz-dot" style={{ background: '#1c5b71' }} /> Down-regulated (FDR &lt; 0.05)</span>
          </>
        ) : (
          <span><i className="viz-dot" style={{ background: '#1c5b71' }} /> Significant (FDR &lt; 0.05)</span>
        )}
        <span><i className="viz-dot" style={{ background: '#94a6b0' }} /> Not significant (FDR &gt;= 0.05)</span>
        <span>Dot size: matched gene count</span>
      </div>

      <div className="viz-svg-scroll">
        <svg
          ref={svgRef}
          className="enrich-svg"
          viewBox={`0 0 ${W} ${H}`}
          role="img"
          aria-label={title}
        >
          <rect x="0" y="0" width={W} height={H} fill="#ffffff" />

          {ticks.map(t => {
            const x = xOf(t);
            return (
              <g key={`tk-${t}`}>
                <line x1={x} y1={top - 4} x2={x} y2={H - bottom} stroke="#eef3f5" strokeWidth="1" />
                <text x={x} y={H - bottom + 15} textAnchor="middle" fontSize="11" fill="#556873">
                  {t}
                </text>
              </g>
            );
          })}

          <line
            x1={fdrLineX}
            y1={top - 8}
            x2={fdrLineX}
            y2={H - bottom}
            stroke="#c45746"
            strokeWidth="1.2"
            strokeDasharray="4 3"
          />
          <text x={fdrLineX + 4} y={top - 10} fontSize="10.5" fontWeight="600" fill="#991b1b">
            FDR = 0.05
          </text>

          <line x1={left} y1={H - bottom} x2={W - right} y2={H - bottom} stroke="#c5d3d9" strokeWidth="1" />
          <text x={left + plotW / 2} y={H - 5} textAnchor="middle" fontSize="11" fontWeight="600" fill="#556873">
            Statistical significance (-log10 FDR, higher = stronger)
          </text>

          {visible.map((it, idx) => {
            const y = top + idx * rowH + rowH / 2;
            const x = xOf(scores[idx]);
            const r = 4.5 + Math.sqrt(it.overlap / maxOverlap) * 5.5;
            const color = colorOf(it);
            const isSel = active?.id === it.id;
            return (
              <g
                key={it.id}
                className="viz-row-hit"
                tabIndex={0}
                role="button"
                aria-label={`${it.name}: ${it.overlap} of ${it.background} genes, ${it.fold_enrichment.toFixed(1)}x fold, FDR ${formatPShort(it.fdr)}`}
                onMouseEnter={() => setActiveId(it.id)}
                onFocus={() => setActiveId(it.id)}
                onClick={() => setActiveId(it.id)}
              >
                <rect
                  x="2"
                  y={y - rowH / 2 + 1}
                  width={W - 4}
                  height={rowH - 2}
                  rx="4"
                  fill={isSel ? '#f2f7f9' : 'transparent'}
                />
                <text
                  x={left - 12}
                  y={y + 4}
                  textAnchor="end"
                  fontSize="11.5"
                  fontWeight={it.fdr < 0.05 ? '600' : '400'}
                  fill={it.fdr < 0.05 ? '#17232b' : '#556873'}
                >
                  {truncateLabel(it.name, 34)}
                </text>
                <line x1={left} y1={y} x2={x} y2={y} stroke={color} strokeWidth="2" opacity={it.fdr < 0.05 ? 0.75 : 0.4} />
                <circle cx={x} cy={y} r={r} fill={color} stroke="#ffffff" strokeWidth="1.2" />
                <text
                  x={W - right + 10}
                  y={y + 4}
                  fontSize="11"
                  fill="#556873"
                >
                  {it.overlap}/{it.background} ({it.fold_enrichment.toFixed(1)}x) | {formatPShort(it.fdr)}
                </text>
              </g>
            );
          })}
        </svg>
      </div>

      {active && (
        <figcaption className="viz-inspector">
          <strong>{active.name}</strong> ({active.category}): {active.overlap} of {active.background} atlas genes
          {' '}({active.fold_enrichment.toFixed(1)}x fold, FDR {formatPShort(active.fdr)}). Matched:{' '}
          {active.genes.slice(0, 12).map((sym, i) => (
            <span key={sym}>
              {i > 0 && ', '}
              <a href={entityPath('gene:' + sym.toLowerCase())}>{sym}</a>
            </span>
          ))}
          {active.genes.length > 12 && ` (+${active.genes.length - 12} more)`}
        </figcaption>
      )}
    </figure>
  );
}

export function DrugImpactChart({
  mode,
  listDrugs,
  degDrugs,
}: {
  mode: 'single' | 'signature';
  listDrugs?: RepurposingCompoundHit[];
  degDrugs?: BidirectionalCompoundHit[];
}) {
  const rows = useMemo(() => {
    if (mode === 'signature' && degDrugs) {
      return degDrugs.slice(0, 8).map(d => ({
        key: `${d.db}-${d.compound}`,
        label: formatCompoundName(d.compound),
        pos: d.total_reversed,
        neg: d.total_aggravated,
        net: d.net_reversal,
        risk: d.safety_risk,
        compound: d.compound,
      }));
    }
    if (mode === 'single' && listDrugs) {
      return listDrugs.slice(0, 8).map(d => ({
        key: `${d.db}-${d.compound}`,
        label: formatCompoundName(d.compound),
        pos: d.decreased_genes.length,
        neg: d.increased_genes.length,
        net: d.decreased_genes.length - d.increased_genes.length,
        risk: d.safety_risk,
        compound: d.compound,
      }));
    }
    return [];
  }, [mode, listDrugs, degDrugs]);

  if (!rows.length) return null;

  const maxSide = Math.max(4, ...rows.flatMap(r => [r.pos, r.neg]));
  const W = 820;
  const labelW = 195;
  const rightW = 110;
  const plotW = W - labelW - rightW;
  const midX = labelW + plotW * 0.42;
  const leftSpan = plotW * 0.4;
  const rightSpan = plotW * 0.56;
  const top = 26;
  const rowH = 28;
  const bottom = 28;
  const H = top + rows.length * rowH + bottom;

  const riskColor = (risk: 'low' | 'moderate' | 'high') =>
    risk === 'low' ? '#166534' : risk === 'moderate' ? '#b45309' : '#b91c1c';

  const posColor = mode === 'signature' ? '#2e7d52' : '#1c5b71';
  const negColor = mode === 'signature' ? '#c45746' : '#c08218';

  return (
    <figure className="enrich-viz-card">
      <div className="enrich-viz-head">
        <div>
          <h3>{mode === 'signature' ? 'Top drugs by signature reversal balance' : 'Top drugs by predicted gene direction'}</h3>
          <p>
            {mode === 'signature'
              ? 'Right bars (green) show genes shifted opposite to your DEG signature (reversed). Left bars (red) show genes pushed in the same direction.'
              : 'Right bars (teal) show matched genes predicted to decrease; left bars (amber) show matched genes predicted to increase.'}
          </p>
        </div>
      </div>

      <div className="viz-legend" aria-label="Drug chart legend">
        <span><i className="viz-dot" style={{ background: posColor }} /> {mode === 'signature' ? 'Reversed genes' : 'Predicted decreased'}</span>
        <span><i className="viz-dot" style={{ background: negColor }} /> {mode === 'signature' ? 'Same direction' : 'Predicted increased'}</span>
        <span>Safety dot: <i className="viz-dot" style={{ background: '#166534' }} /> Low, <i className="viz-dot" style={{ background: '#b45309' }} /> Caution, <i className="viz-dot" style={{ background: '#b91c1c' }} /> High risk</span>
      </div>

      <div className="viz-svg-scroll">
        <svg
          className="enrich-svg"
          viewBox={`0 0 ${W} ${H}`}
          role="img"
          aria-label={mode === 'signature' ? 'Top reversing candidate drugs chart' : 'Top candidate drugs direction chart'}
        >
          <rect x="0" y="0" width={W} height={H} fill="#ffffff" />
          <line x1={midX} y1={top - 6} x2={midX} y2={H - bottom} stroke="#9fb3bd" strokeWidth="1" />
          <text x={midX - 8} y={top - 12} textAnchor="end" fontSize="10.5" fontWeight="600" fill="#556873">
            {mode === 'signature' ? 'Same direction' : 'Increased'}
          </text>
          <text x={midX + 8} y={top - 12} textAnchor="start" fontSize="10.5" fontWeight="600" fill="#556873">
            {mode === 'signature' ? 'Reversed (desired)' : 'Decreased'}
          </text>

          {rows.map((r, idx) => {
            const y = top + idx * rowH + rowH / 2;
            const posW = (r.pos / maxSide) * rightSpan;
            const negW = (r.neg / maxSide) * leftSpan;
            return (
              <g key={r.key}>
                <circle cx={14} cy={y} r={4} fill={riskColor(r.risk)}>
                  <title>{r.risk} risk</title>
                </circle>
                <a href={sitePath(`cascade/?compound=${encodeURIComponent(r.compound)}&depth=2`)}>
                  <text x={26} y={y + 4} fontSize="12" fontWeight="600" fill="#1c5b71">
                    {truncateLabel(r.label, 22)}
                  </text>
                </a>
                {negW > 0 && (
                  <rect x={midX - negW} y={y - 6} width={Math.max(2, negW)} height="12" rx="2" fill={negColor} opacity="0.82" />
                )}
                {posW > 0 && (
                  <rect x={midX} y={y - 6} width={Math.max(2, posW)} height="12" rx="2" fill={posColor} opacity="0.88" />
                )}
                {r.neg > 0 && (
                  <text x={midX - negW - 5} y={y + 4} textAnchor="end" fontSize="10.5" fill="#556873">
                    {r.neg}
                  </text>
                )}
                {r.pos > 0 && (
                  <text x={midX + posW + 5} y={y + 4} textAnchor="start" fontSize="10.5" fill="#17232b" fontWeight="600">
                    {r.pos}
                  </text>
                )}
                <text x={W - 10} y={y + 4} textAnchor="end" fontSize="11" fontWeight="600" fill="#17232b">
                  {mode === 'signature' ? `Net ${r.net >= 0 ? `+${r.net}` : r.net}` : `${r.pos} down / ${r.neg} up`}
                </text>
              </g>
            );
          })}
        </svg>
      </div>
    </figure>
  );
}

export function InterventionAlignmentChart({
  items,
}: {
  items: BidirectionalInterventionAlignment[];
}) {
  const active = items.filter(iv => iv.concordant + iv.opposite > 0);
  if (!active.length) return null;

  const maxAbs = Math.max(5, ...active.map(iv => Math.max(iv.concordant, iv.opposite, Math.abs(iv.net))));

  return (
    <figure className="enrich-viz-card">
      <div className="enrich-viz-head">
        <div>
          <h3>Alignment with human clinical interventions</h3>
          <p>
            Compares your Up/Down gene directions against real human skeletal-muscle exercise trials (MetaMEx 2020) and human fibroblast OSKM partial reprogramming (Gill 2022). Positive means same direction; negative means opposite.
          </p>
        </div>
      </div>
      <div className="iv-bars">
        {active.map(iv => {
          const shortName = iv.label.split(' (')[0];
          const pct = Math.min(100, Math.round((Math.abs(iv.net) / maxAbs) * 100));
          const isPos = iv.net >= 0;
          return (
            <div className="iv-row" key={iv.id}>
              <div className="iv-name">
                <strong>{shortName}</strong>
                <span>{iv.concordant} same, {iv.opposite} opposite</span>
              </div>
              <div className="iv-track" aria-hidden="true">
                <div className="iv-half iv-half-left">
                  {!isPos && <div className="iv-fill iv-fill-neg" style={{ width: `${pct}%` }} />}
                </div>
                <div className="iv-zero" />
                <div className="iv-half iv-half-right">
                  {isPos && <div className="iv-fill iv-fill-pos" style={{ width: `${pct}%` }} />}
                </div>
              </div>
              <div className={`iv-score ${isPos ? 'is-pos' : 'is-neg'}`}>
                {iv.net > 0 ? `+${iv.net}` : iv.net}
                <small>{iv.net > 0 ? 'similar' : iv.net < 0 ? 'opposite' : 'neutral'}</small>
              </div>
            </div>
          );
        })}
      </div>
    </figure>
  );
}

export function SubnetworkDiagram({
  causalEdges,
  physicalPairs,
  matchedIdsBySymbol,
}: {
  causalEdges: CausalInteraction[];
  physicalPairs: InternalPhysicalPair[];
  matchedIdsBySymbol: Map<string, string>;
}) {
  const svgRef = useRef<SVGSVGElement>(null);
  const [selectedSym, setSelectedSym] = useState<string | null>(null);

  const graph = useMemo(() => {
    const degree = new Map<string, number>();
    const bump = (sym: string, w: number) => degree.set(sym, (degree.get(sym) ?? 0) + w);
    for (const e of causalEdges) {
      bump(e.from, 2);
      bump(e.to, 2);
    }
    for (const p of physicalPairs) {
      bump(p.genes[0], 1);
      bump(p.genes[1], 1);
    }
    const ordered = [...degree.entries()]
      .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]))
      .slice(0, 22)
      .map(([sym]) => sym);
    const keep = new Set(ordered);
    const keptCausal = causalEdges.filter(e => keep.has(e.from) && keep.has(e.to));
    const keptPhysical = physicalPairs.filter(p => keep.has(p.genes[0]) && keep.has(p.genes[1]));

    const W = 820;
    const H = ordered.length <= 8 ? 300 : 390;
    const cx = W / 2;
    const cy = H / 2;
    const rx = Math.min(310, Math.max(150, ordered.length * 18));
    const ry = H / 2 - 48;

    const pos = new Map<string, { x: number; y: number }>();
    ordered.forEach((sym, i) => {
      const angle = -Math.PI / 2 + (2 * Math.PI * i) / Math.max(1, ordered.length);
      pos.set(sym, {
        x: cx + rx * Math.cos(angle),
        y: cy + ry * Math.sin(angle),
      });
    });

    return { nodes: ordered, pos, keptCausal, keptPhysical, W, H, totalNodes: degree.size };
  }, [causalEdges, physicalPairs]);

  if (!graph.nodes.length) return null;

  const activeSym = selectedSym && graph.pos.has(selectedSym) ? selectedSym : null;
  const activeOutgoing = activeSym ? graph.keptCausal.filter(e => e.from === activeSym) : [];
  const activeIncoming = activeSym ? graph.keptCausal.filter(e => e.to === activeSym) : [];
  const activePhysical = activeSym
    ? graph.keptPhysical.filter(p => p.genes[0] === activeSym || p.genes[1] === activeSym)
    : [];

  const exportSvg = () => {
    const svg = svgRef.current;
    if (!svg) return;
    const xml = '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(svg);
    downloadText(xml, 'image/svg+xml;charset=utf-8', 'halo-enriched-subnetwork.svg');
  };

  return (
    <figure className="enrich-viz-card">
      <div className="enrich-viz-head">
        <div>
          <h3>Internal gene interaction diagram</h3>
          <p>
            Showing {graph.nodes.length}{graph.totalNodes > graph.nodes.length ? ` of ${graph.totalNodes}` : ''} connected genes from your list ({graph.keptCausal.length} SIGNOR directed edges, {graph.keptPhysical.length} BioGRID physical pairs). Click any node to highlight its connections.
          </p>
        </div>
        <button type="button" className="viz-export-btn" onClick={exportSvg}>Download diagram (SVG)</button>
      </div>

      <div className="viz-legend" aria-label="Network legend">
        <span><i className="viz-line" style={{ borderColor: '#166534' }} /> Activates (SIGNOR)</span>
        <span><i className="viz-line viz-line-dashed" style={{ borderColor: '#b91c1c' }} /> Inhibits (SIGNOR)</span>
        <span><i className="viz-line viz-line-dashed" style={{ borderColor: '#8ea3ae' }} /> Physical binding (BioGRID)</span>
      </div>

      <div className="viz-svg-scroll">
        <svg
          ref={svgRef}
          className="enrich-svg"
          viewBox={`0 0 ${graph.W} ${graph.H}`}
          role="img"
          aria-label="Internal subnetwork diagram of matched aging genes"
        >
          <defs>
            <marker id="enr-arrow-act" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
              <path d="M 0 1.5 L 9 5 L 0 8.5 z" fill="#166534" />
            </marker>
            <marker id="enr-arrow-inh" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
              <path d="M 0 1.5 L 9 5 L 0 8.5 z" fill="#b91c1c" />
            </marker>
            <marker id="enr-arrow-mix" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
              <path d="M 0 1.5 L 9 5 L 0 8.5 z" fill="#7c3aed" />
            </marker>
          </defs>
          <rect x="0" y="0" width={graph.W} height={graph.H} fill="#ffffff" />

          {graph.keptPhysical.map(p => {
            const a = graph.pos.get(p.genes[0]);
            const b = graph.pos.get(p.genes[1]);
            if (!a || !b) return null;
            const related = !activeSym || p.genes[0] === activeSym || p.genes[1] === activeSym;
            return (
              <line
                key={p.relation_id}
                x1={a.x}
                y1={a.y}
                x2={b.x}
                y2={b.y}
                stroke="#9eb2bd"
                strokeWidth={related && activeSym ? 2 : 1.35}
                strokeDasharray="3 3"
                opacity={related ? 0.9 : 0.18}
              />
            );
          })}

          {graph.keptCausal.map(edge => {
            const a = graph.pos.get(edge.from);
            const b = graph.pos.get(edge.to);
            if (!a || !b) return null;
            const related = !activeSym || edge.from === activeSym || edge.to === activeSym;
            const dx = b.x - a.x;
            const dy = b.y - a.y;
            const dist = Math.hypot(dx, dy) || 1;
            const ux = dx / dist;
            const uy = dy / dist;
            const padStart = 24;
            const padEnd = 28;
            const sx = a.x + ux * padStart;
            const sy = a.y + uy * padStart;
            const ex = b.x - ux * padEnd;
            const ey = b.y - uy * padEnd;
            const curve = dist < 120 ? 12 : 24;
            const mx = (sx + ex) / 2 - uy * curve;
            const my = (sy + ey) / 2 + ux * curve;
            const stroke = edge.polarity === 'activates' ? '#166534' : edge.polarity === 'inhibits' ? '#b91c1c' : '#7c3aed';
            const marker = edge.polarity === 'activates' ? 'url(#enr-arrow-act)' : edge.polarity === 'inhibits' ? 'url(#enr-arrow-inh)' : 'url(#enr-arrow-mix)';
            return (
              <path
                key={`${edge.from_id}-${edge.to_id}`}
                d={`M ${sx.toFixed(1)} ${sy.toFixed(1)} Q ${mx.toFixed(1)} ${my.toFixed(1)} ${ex.toFixed(1)} ${ey.toFixed(1)}`}
                fill="none"
                stroke={stroke}
                strokeWidth={related ? 2 : 1.3}
                strokeDasharray={edge.polarity === 'inhibits' ? '5 3' : undefined}
                markerEnd={marker}
                opacity={related ? 0.92 : 0.16}
              >
                <title>{edge.from} {edge.polarity} {edge.to}</title>
              </path>
            );
          })}

          {graph.nodes.map(sym => {
            const p = graph.pos.get(sym)!;
            const isSel = activeSym === sym;
            const neighbor = !activeSym
              || isSel
              || graph.keptCausal.some(e => (e.from === activeSym && e.to === sym) || (e.to === activeSym && e.from === sym))
              || graph.keptPhysical.some(pr => (pr.genes[0] === activeSym && pr.genes[1] === sym) || (pr.genes[1] === activeSym && pr.genes[0] === sym));
            const pillW = Math.max(54, sym.length * 8 + 18);
            return (
              <g
                key={sym}
                className="viz-node-hit"
                tabIndex={0}
                role="button"
                aria-label={`Highlight connections for ${sym}`}
                onClick={() => setSelectedSym(cur => (cur === sym ? null : sym))}
                onKeyDown={e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); setSelectedSym(cur => (cur === sym ? null : sym)); } }}
                opacity={neighbor ? 1 : 0.28}
              >
                <rect
                  x={p.x - pillW / 2}
                  y={p.y - 13}
                  width={pillW}
                  height={26}
                  rx="13"
                  fill={isSel ? '#1c5b71' : '#ffffff'}
                  stroke={isSel ? '#1c5b71' : '#7b99a8'}
                  strokeWidth={isSel ? 2 : 1.4}
                />
                <text
                  x={p.x}
                  y={p.y + 4}
                  textAnchor="middle"
                  fontSize="11.5"
                  fontWeight="600"
                  fill={isSel ? '#ffffff' : '#17232b'}
                >
                  {sym}
                </text>
              </g>
            );
          })}
        </svg>
      </div>

      {activeSym && (
        <figcaption className="viz-inspector">
          <strong>{activeSym}</strong>:{' '}
          {activeOutgoing.length > 0 && `regulates ${activeOutgoing.map(e => `${e.to} (${e.polarity})`).join(', ')}. `}
          {activeIncoming.length > 0 && `Regulated by ${activeIncoming.map(e => `${e.from} (${e.polarity})`).join(', ')}. `}
          {activePhysical.length > 0 && `${activePhysical.length} BioGRID physical ${activePhysical.length === 1 ? 'partner' : 'partners'}. `}
          <a href={entityPath(matchedIdsBySymbol.get(activeSym) ?? ('gene:' + activeSym.toLowerCase()))}>
            Open {activeSym} profile
          </a>
        </figcaption>
      )}
    </figure>
  );
}
