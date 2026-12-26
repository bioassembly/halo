import { useMemo, useState } from 'react';
import type { CrossSourceIndex, GeneDnaLocus } from '../lib/api';
import { REGIME_META, type GenomicRegimeKey } from '../lib/dnaPlanner';
import { downloadText } from '../lib/download';
import {
  auditGenomicPanel,
  panelBlueprintMarkdown,
  panelMultiplexArrayFasta,
  panelOligosToTsv,
  solveOptimalRejuvenationPanel,
} from '../lib/panelBlueprint';
import { ucscBlatHg38Url } from '../lib/liveGuideDesigner';
import { entityPath } from '../lib/site';

interface Props {
  cross: CrossSourceIndex;
  dnaLoci: Record<string, GeneDnaLocus> | null;
  panelSymbols: string[];
  targetOrgan: string;
  onChangePanel: (next: string[]) => void;
  onChangeTargetOrgan: (next: string) => void;
  onInspectGene: (symbol: string) => void;
}

const PRESET_PANELS: { id: string; label: string; genes: string[]; organ?: string }[] = [
  {
    id: 'safe_pan_organ',
    label: 'Top 5 safe editable pan-organ drivers',
    genes: ['CTSB', 'JUN', 'LGALS3', 'ETS1', 'IGFBP7'],
  },
  {
    id: 'heart_selective_3d',
    label: 'Heart-selective 3D enhancer panel (CTSB, VEGFA, AKR1B1, APP)',
    genes: ['CTSB', 'VEGFA', 'AKR1B1', 'APP'],
    organ: 'heart',
  },
  {
    id: 'epigenetic_reset',
    label: 'Epigenetic clock & promoter reset panel',
    genes: ['CDKN1A', 'FOXO3', 'LMNA', 'VEGFA', 'CAV1'],
  },
  {
    id: 'somatic_stress_test',
    label: 'Contrast: unsafe clonal driver check (TP53 + PPM1D)',
    genes: ['TP53', 'PPM1D', 'CTSB', 'JUN'],
  },
];

const TARGET_ORGANS: { id: string; label: string }[] = [
  { id: '', label: 'Promoters & CpGs (systemic)' },
  { id: 'brain', label: 'Brain-selective 3D enhancers' },
  { id: 'heart', label: 'Heart-selective 3D enhancers' },
  { id: 'muscle', label: 'Muscle-selective 3D enhancers' },
  { id: 'adipose', label: 'Adipose-selective 3D enhancers' },
  { id: 'skin', label: 'Skin-selective 3D enhancers' },
  { id: 'immune', label: 'Immune-selective 3D enhancers' },
  { id: 'liver', label: 'Liver-selective 3D enhancers' },
];

const SIX_ORGANS = ['brain', 'muscle', 'heart', 'adipose', 'skin', 'immune'];

interface ScatterPoint {
  symbol: string;
  loeuf: number;
  ccres: number;
  regime: GenomicRegimeKey;
  scCount: number;
  priority: number;
}

export default function RejuvenationBlueprintPanel({
  cross,
  dnaLoci,
  panelSymbols,
  targetOrgan,
  onChangePanel,
  onChangeTargetOrgan,
  onInspectGene,
}: Props) {
  const [addInput, setAddInput] = useState('');
  const [hovered, setHovered] = useState<ScatterPoint | null>(null);
  const [regimeFocus, setRegimeFocus] = useState<GenomicRegimeKey | 'all'>('all');
  const [copiedLink, setCopiedLink] = useState(false);

  const allSymbols = useMemo(
    () => Object.values(cross.gene_profiles).map((p) => p.symbol).sort(),
    [cross],
  );

  const scatterData = useMemo(() => {
    const pts: ScatterPoint[] = [];
    for (const p of Object.values(cross.gene_profiles)) {
      const gr = p.genomic_regime;
      const loeuf = p.clinical?.gnomad_loeuf;
      if (!gr || loeuf == null) continue;
      const regime = (gr.regime in REGIME_META ? gr.regime : 'peripheral') as GenomicRegimeKey;
      pts.push({
        symbol: p.symbol,
        loeuf: Math.min(2.0, Math.max(0, loeuf)),
        ccres: gr.ccre_uncapped,
        regime,
        scCount: p.sc_organ_count ?? 0,
        priority: gr.score ?? 0,
      });
    }
    return pts;
  }, [cross]);

  const regimeCounts = useMemo(() => {
    const counts: Record<GenomicRegimeKey, number> = {
      safe_editable: 0,
      locked_clonal: 0,
      essential_hub: 0,
      peripheral: 0,
    };
    for (const p of Object.values(cross.gene_profiles)) {
      const r = (p.genomic_regime?.regime ?? 'peripheral') as GenomicRegimeKey;
      counts[r] = (counts[r] ?? 0) + 1;
    }
    return counts;
  }, [cross]);

  const audit = useMemo(
    () => auditGenomicPanel(panelSymbols, cross, dnaLoci, targetOrgan),
    [panelSymbols, cross, dnaLoci, targetOrgan],
  );

  const multiplexArray = useMemo(() => panelMultiplexArrayFasta(audit), [audit]);

  const toggleSymbol = (sym: string) => {
    const up = sym.trim().toUpperCase();
    if (!up) return;
    if (panelSymbols.includes(up)) {
      onChangePanel(panelSymbols.filter((s) => s !== up));
      return;
    }
    if (panelSymbols.length >= 8) return;
    if (!allSymbols.includes(up)) return;
    onChangePanel([...panelSymbols, up]);
  };

  const handleAddSubmit = (e: React.FormEvent) => {
    e.preventDefault();
    const match = allSymbols.find((s) => s.toUpperCase() === addInput.trim().toUpperCase());
    if (match && !panelSymbols.includes(match) && panelSymbols.length < 8) {
      onChangePanel([...panelSymbols, match]);
      setAddInput('');
    }
  };

  const handleAutoSolve = () => {
    const solved = solveOptimalRejuvenationPanel(cross, dnaLoci, targetOrgan, 5);
    if (solved.length > 0) onChangePanel(solved);
  };

  const handleCopyShareLink = () => {
    if (typeof window === 'undefined' || !navigator.clipboard) return;
    const url = new URL(window.location.href);
    url.searchParams.set('tab', 'blueprint');
    if (panelSymbols.length > 0) url.searchParams.set('genes', panelSymbols.join(','));
    else url.searchParams.delete('genes');
    if (targetOrgan) url.searchParams.set('organ', targetOrgan);
    else url.searchParams.delete('organ');
    navigator.clipboard.writeText(url.toString()).then(() => {
      setCopiedLink(true);
      setTimeout(() => setCopiedLink(false), 1800);
    }).catch(() => {});
  };

  // Scatter layout
  const W = 760;
  const H = 310;
  const padL = 54;
  const padR = 24;
  const padT = 18;
  const padB = 42;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const maxCcre = Math.max(250, ...scatterData.map((d) => d.ccres));
  const toX = (loeuf: number) => padL + (Math.min(2.0, loeuf) / 2.0) * plotW;
  const toY = (ccres: number) => padT + plotH - (Math.log10(ccres + 1) / Math.log10(maxCcre + 1)) * plotH;
  const loeufCutoffX = toX(0.35);
  const selectedSet = new Set(panelSymbols);

  const gradeMeta =
    audit.safetyGrade === 'clean'
      ? { label: 'Clear safety profile', tone: 'dna-tone-good' }
      : audit.safetyGrade === 'caution'
        ? { label: 'Caution flags present', tone: 'dna-tone-accent' }
        : { label: 'High clonal or essential risk', tone: 'dna-tone-warn' };

  return (
    <div className="bp-stack">
      <section className="bp-section" aria-label="Constraint-Plasticity Duality map">
        <div className="bp-head">
          <div>
            <h2>Constraint-Plasticity Map (1,060 Aging Genes)</h2>
            <p className="dna-note" style={{ marginBottom: 0 }}>
              Human aging genes divide into four genomic regimes by coding constraint (gnomAD LOEUF) and ENCODE V3 cis-regulatory density. Click any dot to add or remove it from your editing panel below.
            </p>
          </div>
          <select
            aria-label="Highlight genomic regime"
            value={regimeFocus}
            onChange={(e) => setRegimeFocus(e.target.value as GenomicRegimeKey | 'all')}
            className="bp-select"
          >
            <option value="all">All 4 regimes (1,060)</option>
            <option value="safe_editable">Safe editable subspace ({regimeCounts.safe_editable})</option>
            <option value="locked_clonal">Locked clonal drivers ({regimeCounts.locked_clonal})</option>
            <option value="essential_hub">Essential hubs ({regimeCounts.essential_hub})</option>
            <option value="peripheral">Peripheral loci ({regimeCounts.peripheral})</option>
          </select>
        </div>

        <div className="bp-scatter-card">
          <div className="bp-legend" aria-label="Genomic regime legend">
            {(['safe_editable', 'locked_clonal', 'essential_hub', 'peripheral'] as GenomicRegimeKey[]).map((key) => (
              <span key={key}>
                <i style={{ background: REGIME_META[key].color }} aria-hidden="true" />
                {REGIME_META[key].short} ({regimeCounts[key]})
              </span>
            ))}
            <span className="bp-hover-readout">
              {hovered
                ? `${hovered.symbol}: ${REGIME_META[hovered.regime].short}, LOEUF ${hovered.loeuf.toFixed(2)}, ${hovered.ccres} cCREs, ${hovered.scCount}/6 aging organs`
                : 'Hover any gene dot to inspect, click to add to panel'}
            </span>
          </div>

          <svg
            viewBox={`0 0 ${W} ${H}`}
            width="100%"
            role="img"
            aria-label="Scatter plot of gnomAD LOEUF coding constraint versus uncapped ENCODE V3 cis-regulatory elements across 1,060 human aging genes"
            className="bp-scatter-svg"
          >
            <rect x="0" y="0" width={W} height={H} fill="#ffffff" />

            {/* Subtle shaded Safe Editable quadrant guide */}
            <rect
              x={loeufCutoffX}
              y={padT}
              width={W - padR - loeufCutoffX}
              height={plotH}
              fill="#15803d"
              fillOpacity="0.035"
            />

            {/* Y gridlines (log scale: 1, 5, 20, 50, 150) */}
            {[1, 5, 20, 50, 150].map((val) => {
              const y = toY(val);
              return (
                <g key={val}>
                  <line x1={padL} y1={y} x2={W - padR} y2={y} stroke="#eef2f5" strokeWidth="1" />
                  <text x={padL - 8} y={y + 3} textAnchor="end" fontSize="9.5" fill="#64748b" fontFamily="ui-monospace, monospace">
                    {val}
                  </text>
                </g>
              );
            })}

            {/* X gridlines */}
            {[0, 0.35, 0.7, 1.0, 1.5, 2.0].map((val) => {
              const x = toX(val);
              const isCut = val === 0.35;
              return (
                <g key={val}>
                  <line
                    x1={x}
                    y1={padT}
                    x2={x}
                    y2={H - padB}
                    stroke={isCut ? '#94a3b8' : '#f1f5f9'}
                    strokeDasharray={isCut ? '4 3' : undefined}
                    strokeWidth={isCut ? '1.2' : '1'}
                  />
                  <text
                    x={x}
                    y={H - padB + 14}
                    textAnchor="middle"
                    fontSize="9.5"
                    fontWeight={isCut ? '700' : '400'}
                    fill={isCut ? '#334155' : '#64748b'}
                    fontFamily="ui-monospace, monospace"
                  >
                    {val.toFixed(val === 0.35 ? 2 : 1)}
                  </text>
                </g>
              );
            })}

            {/* Axes */}
            <line x1={padL} y1={padT} x2={padL} y2={H - padB} stroke="#cbd5e1" strokeWidth="1" />
            <line x1={padL} y1={H - padB} x2={W - padR} y2={H - padB} stroke="#cbd5e1" strokeWidth="1" />

            {/* Axis labels */}
            <text x={padL + plotW / 2} y={H - 8} textAnchor="middle" fontSize="10.5" fill="#475569" fontFamily="system-ui, sans-serif">
              Coding evolutionary constraint (gnomAD LOEUF; lower = more constrained, cutoff 0.35)
            </text>
            <text
              x={15}
              y={padT + plotH / 2}
              textAnchor="middle"
              fontSize="10.5"
              fill="#475569"
              fontFamily="system-ui, sans-serif"
              transform={`rotate(-90 15 ${padT + plotH / 2})`}
            >
              ENCODE V3 cCREs (log)
            </text>

            {/* Points */}
            {scatterData.map((pt) => {
              const cx = toX(pt.loeuf);
              const cy = toY(pt.ccres);
              const isSel = selectedSet.has(pt.symbol);
              const dimmed = regimeFocus !== 'all' && pt.regime !== regimeFocus && !isSel;
              const col = REGIME_META[pt.regime].color;
              return (
                <g
                  key={pt.symbol}
                  style={{ cursor: 'pointer' }}
                  onMouseEnter={() => setHovered(pt)}
                  onMouseLeave={() => setHovered((h) => (h?.symbol === pt.symbol ? null : h))}
                  onClick={() => toggleSymbol(pt.symbol)}
                >
                  <circle
                    cx={cx}
                    cy={cy}
                    r={isSel ? 5.2 : pt.scCount >= 4 ? 3.5 : 2.7}
                    fill={col}
                    fillOpacity={dimmed ? 0.14 : isSel ? 1 : 0.72}
                    stroke={isSel ? '#0f172a' : 'none'}
                    strokeWidth={isSel ? 1.6 : 0}
                  />
                  {isSel && (
                    <text
                      x={cx + 7}
                      y={cy + 3}
                      fontSize="9.5"
                      fontWeight="700"
                      fill="#0f172a"
                      stroke="#ffffff"
                      strokeWidth="3.2"
                      paintOrder="stroke"
                      fontFamily="system-ui, sans-serif"
                    >
                      {pt.symbol}
                    </text>
                  )}
                  <title>{`${pt.symbol} | ${REGIME_META[pt.regime].short} | LOEUF ${pt.loeuf.toFixed(2)} | ${pt.ccres} ENCODE cCREs | ${pt.scCount}/6 aging organs`}</title>
                </g>
              );
            })}
          </svg>
        </div>
      </section>

      <section className="bp-section" aria-label="Multiplexed rejuvenation panel builder">
        <div className="bp-head">
          <div>
            <h2>Multiplexed Panel &amp; Safety Blueprint</h2>
            <p className="dna-note" style={{ marginBottom: 0 }}>
              Select 1 to 8 genes to audit AAV cargo capacity, 6-tissue somatic clonal collisions, empirical CRISPRi SASP rebound, closed signaling loops, and export ready-to-order IDT BsmBI sgRNA oligos.
            </p>
          </div>
          <div style={{ display: 'flex', flexWrap: 'wrap', gap: 8 }}>
            <select
              aria-label="Target delivery mode"
              value={targetOrgan}
              onChange={(e) => onChangeTargetOrgan(e.target.value)}
              className="bp-select"
            >
              {TARGET_ORGANS.map((o) => (
                <option key={o.id || 'systemic'} value={o.id}>
                  {o.label}
                </option>
              ))}
            </select>
            <button
              type="button"
              className="dna-btn dna-btn-primary"
              onClick={handleAutoSolve}
              title="Run greedy set-cover optimization across HALO's Safe Editable Subspace for the active delivery mode"
            >
              Auto-solve optimal panel
            </button>
            <select
              aria-label="Load preset panel"
              value=""
              onChange={(e) => {
                const p = PRESET_PANELS.find((x) => x.id === e.target.value);
                if (p) {
                  onChangePanel(p.genes);
                  onChangeTargetOrgan(p.organ ?? '');
                }
              }}
              className="bp-select"
            >
              <option value="">Load example panel...</option>
              {PRESET_PANELS.map((p) => (
                <option key={p.id} value={p.id}>
                  {p.label}
                </option>
              ))}
            </select>
          </div>
        </div>

        <div className="bp-builder-bar">
          <form onSubmit={handleAddSubmit} className="bp-add-form">
            <input
              type="text"
              list="halo-gene-symbols-bp"
              value={addInput}
              onChange={(e) => setAddInput(e.target.value)}
              placeholder="Add gene symbol (e.g. CTSB, FOXO3)..."
              aria-label="Add gene to panel"
              disabled={panelSymbols.length >= 8}
            />
            <datalist id="halo-gene-symbols-bp">
              {allSymbols.map((s) => (
                <option key={s} value={s} />
              ))}
            </datalist>
            <button type="submit" className="dna-btn" disabled={panelSymbols.length >= 8 || !addInput.trim()}>
              Add
            </button>
          </form>

          <div className="bp-chips" aria-label="Selected panel genes">
            {panelSymbols.map((sym) => (
              <span key={sym} className="bp-chip">
                <button
                  type="button"
                  className="bp-chip-link"
                  onClick={() => onInspectGene(sym)}
                  title={`Open ${sym} locus map`}
                >
                  {sym}
                </button>
                <button
                  type="button"
                  className="bp-chip-x"
                  aria-label={`Remove ${sym}`}
                  onClick={() => onChangePanel(panelSymbols.filter((s) => s !== sym))}
                >
                  ×
                </button>
              </span>
            ))}
            {panelSymbols.length === 0 && (
              <span className="dna-sub-meta">No genes selected. Click any dot above or type a symbol to begin.</span>
            )}
          </div>
        </div>

        {audit.genes.length > 0 && (
          <>
            <div className="bp-audit-grid">
              <div className="bp-audit-card">
                <div className="bp-audit-head">
                  <strong>Panel Safety Audit</strong>
                  <span className={`dna-tone ${gradeMeta.tone}`}>{gradeMeta.label}</span>
                </div>
                <ul className="bp-audit-list">
                  <li>
                    <strong>Delivery &amp; capsid architect:</strong> {audit.deliveryArchitect.vectorLabel} ({audit.deliveryArchitect.capsidRecommendation}; {audit.deliveryArchitect.citation}). Multiplex sgRNA array uses <strong>{audit.deliveryArchitect.cassetteItrBp.toLocaleString('en-US')} / 4,700 bp</strong> ITR-to-ITR ({audit.deliveryArchitect.aavRemainingBp.toLocaleString('en-US')} bp headroom).
                  </li>
                  <li>
                    <strong>6-tissue somatic clone collision:</strong>{' '}
                    {audit.somaticCollisionGenes.length === 0 ? (
                      <span className="dna-tone-good">Clear (0 normal-tissue clonal drivers)</span>
                    ) : (
                      <span className="dna-tone-warn">{audit.somaticCollisionGenes.join(', ')}</span>
                    )}
                  </li>
                  <li>
                    <strong>Essential / cancer driver check:</strong>{' '}
                    {audit.essentialGenes.length === 0 && audit.cancerDriverGenes.length === 0 ? (
                      <span className="dna-tone-good">Clear (0 essential or IntOGen drivers)</span>
                    ) : (
                      <span className="dna-tone-warn">
                        {[...new Set([...audit.essentialGenes, ...audit.cancerDriverGenes])].join(', ')}
                      </span>
                    )}
                  </li>
                  <li>
                    <strong>CRISPRi SASP rebound (Replogle 2022):</strong>{' '}
                    {audit.saspInducerGenes.length === 0 ? (
                      <span className="dna-tone-good">
                        Clear{audit.saspSuppressorGenes.length > 0 ? ` (suppresses SASP: ${audit.saspSuppressorGenes.join(', ')})` : ''}
                      </span>
                    ) : (
                      <span className="dna-tone-warn">Rebound risk: {audit.saspInducerGenes.join(', ')}</span>
                    )}
                  </li>
                  <li>
                    <strong>Closed causal loops &amp; platelet safety:</strong>{' '}
                    {audit.closedLoopGenes.length === 0 && audit.plateletRiskGenes.length === 0 ? (
                      <span className="dna-tone-good">Clear (0 closed loops, 0 platelet peaks &gt;=100 nCPM)</span>
                    ) : (
                      <span>
                        {audit.closedLoopGenes.length > 0 ? `Loops: ${audit.closedLoopGenes.join(', ')}` : '0 loops'}
                        {' | '}
                        {audit.plateletRiskGenes.length > 0
                          ? `Platelet peak: ${audit.plateletRiskGenes.map((x) => `${x.symbol} (${x.ncpm} nCPM)`).join(', ')}`
                          : '0 platelet flags'}
                      </span>
                    )}
                  </li>
                  {audit.sharedRegulatorTfs.length > 0 && (
                    <li>
                      <strong>Shared aging TF regulators (JASPAR 2024):</strong>{' '}
                      {audit.sharedRegulatorTfs.map((r, idx) => (
                        <span key={r.tf}>
                          {idx > 0 ? ', ' : ''}
                          {r.haloSym ? (
                            <a href={entityPath(`gene:${r.haloSym.toLowerCase()}`)} title={`Binds ${r.genes.join(', ')}`}>
                              {r.tf}
                            </a>
                          ) : (
                            <span title={`Binds ${r.genes.join(', ')}`}>{r.tf}</span>
                          )}
                          {` (${r.genes.length}/${audit.genes.length})`}
                        </span>
                      ))}
                    </li>
                  )}
                  <li>
                    <strong>3D organ-specific enhancers (ENCODE4 rE2G):</strong>{' '}
                    {audit.organSpecificEnhancers.length > 0 ? (
                      <span className="dna-tone-good">
                        {audit.organSpecificEnhancers
                          .map((x) => `${x.symbol} (${x.organs.join(', ')})`)
                          .join('; ')}
                      </span>
                    ) : (
                      <span>No single-organ bystander-free 3D enhancers mapped for selected loci</span>
                    )}
                    {audit.essentialBystanderGenes.length > 0 && (
                      <span className="dna-tone-warn">
                        {` | Shared-enhancer essential bystanders nearby: ${audit.essentialBystanderGenes.slice(0, 4).join(', ')}`}
                      </span>
                    )}
                  </li>
                  {audit.crispriValidatedEnhancers.length > 0 && (
                    <li>
                      <strong>Wet-lab CRISPRi enhancer validation (ENCODE4):</strong>{' '}
                      <span className="dna-tone-good">
                        {audit.crispriValidatedEnhancers
                          .map((x) => `${x.symbol} (${x.positive} hit${x.positive === 1 ? '' : 's'}${x.bestEffectPct != null ? `, ${x.bestEffectPct}% in ${x.cells[0] ?? 'human cells'}` : ''})`)
                          .join('; ')}
                      </span>
                    </li>
                  )}
                </ul>
              </div>

              <div className="bp-audit-card">
                <div className="bp-audit-head">
                  <strong>6-Organ Single-Cell Coverage</strong>
                  <span>{audit.coveredOrgans.length} / 6 organs</span>
                </div>
                <div className="bp-organ-list">
                  {SIX_ORGANS.map((org) => {
                    const hitting = audit.genes.filter((g) => (g.sc_organs ?? []).includes(org)).map((g) => g.symbol);
                    return (
                      <div key={org} className={`bp-organ-row${hitting.length > 0 ? ' is-hit' : ''}`}>
                        <span className="bp-organ-name">{org}</span>
                        <span className="bp-organ-genes">{hitting.length > 0 ? hitting.join(', ') : 'Not covered'}</span>
                      </div>
                    );
                  })}
                </div>
                <div className="dna-actions-row">
                  <button
                    type="button"
                    className="dna-btn dna-btn-primary"
                    disabled={audit.epiGuides.length === 0}
                    onClick={() => downloadText('halo-panel-bsmbi-oligos.tsv', panelOligosToTsv(audit), 'text/tab-separated-values;charset=utf-8')}
                  >
                    Download IDT Oligos (.tsv)
                  </button>
                  <button
                    type="button"
                    className="dna-btn"
                    disabled={multiplexArray.guideCount === 0}
                    title={`Polycistronic human Gly-tRNA-sgRNA synthesis cassette (${multiplexArray.cassetteBp} bp for ${multiplexArray.guideCount} guides)`}
                    onClick={() => downloadText('halo-multiplex-trna-sgrna-array.fasta', multiplexArray.fasta, 'text/plain;charset=utf-8')}
                  >
                    tRNA-sgRNA Array ({multiplexArray.cassetteBp} bp .fasta)
                  </button>
                  <button
                    type="button"
                    className="dna-btn"
                    onClick={() => downloadText('halo-rejuvenation-blueprint.md', panelBlueprintMarkdown(audit), 'text/markdown;charset=utf-8')}
                  >
                    Blueprint + Protocol (.md)
                  </button>
                  <button
                    type="button"
                    className="dna-btn"
                    onClick={handleCopyShareLink}
                    title="Copy bookmarkable URL encoding this panel and target organ"
                  >
                    {copiedLink ? 'Link copied' : 'Copy share link'}
                  </button>
                </div>
              </div>
            </div>

            {audit.epiGuides.length > 0 ? (
              <div style={{ marginTop: 14 }}>
                <h3 className="dna-section-head">
                  {audit.targetOrgan
                    ? `Sequence-Verified ${audit.targetOrgan[0].toUpperCase()}${audit.targetOrgan.slice(1)}-Selective 3D Enhancer Guides (${audit.epiGuides.length})`
                    : `Sequence-Verified Epigenetic & Enhancer Guides (${audit.epiGuides.length})`}
                </h3>
                {audit.targetOrgan && audit.missingOrganEnhancerGenes.length > 0 && (
                  <p className="dna-note" style={{ marginBottom: 8 }}>
                    No single-organ {audit.targetOrgan} 3D enhancer mapped for: {audit.missingOrganEnhancerGenes.join(', ')} (switch to Promoters &amp; CpGs for systemic targeting).
                  </p>
                )}
                <div className="dna-table-wrap">
                  <table className="dna-table">
                    <thead>
                      <tr>
                        <th>Gene</th>
                        <th>Target element</th>
                        <th>Modality</th>
                        <th>Spacer (20 nt) &amp; PAM</th>
                        <th>Score</th>
                        <th>BsmBI Forward Oligo (5&apos;-&gt;3&apos;)</th>
                      </tr>
                    </thead>
                    <tbody>
                      {audit.epiGuides.slice(0, 30).map(({ symbol, guide }, idx) => (
                        <tr key={`${symbol}-${guide.target_id}-${idx}`}>
                          <td>
                            <a href={entityPath(`gene:${symbol.toLowerCase()}`)}><strong>{symbol}</strong></a>
                          </td>
                          <td>
                            {guide.target_id}
                            <span className="dna-sub-meta">{guide.element_class} ({guide.dist_bp} bp)</span>
                          </td>
                          <td>{guide.modality}</td>
                          <td className="dna-site-mono">
                            {guide.spacer} <strong style={{ color: '#0369a1' }}>{guide.pam}</strong>
                            <div>
                              <a
                                href={ucscBlatHg38Url(guide.spacer, guide.pam)}
                                target="_blank"
                                rel="noreferrer"
                                style={{ fontSize: '.74rem', fontFamily: 'system-ui, sans-serif' }}
                              >
                                Check hg38
                              </a>
                            </div>
                          </td>
                          <td>{guide.score.toFixed(0)}</td>
                          <td className="dna-site-mono">{guide.oligo_fwd}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </div>
            ) : audit.targetOrgan ? (
              <p className="dna-note" style={{ marginTop: 12 }}>
                None of the selected genes have a clean single-organ {audit.targetOrgan} 3D enhancer. Pick another target organ, load the Heart-selective 3D enhancer example, or switch back to Promoters &amp; CpGs.
              </p>
            ) : null}
          </>
        )}
      </section>
    </div>
  );
}
