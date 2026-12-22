import { useEffect, useMemo, useRef, useState } from 'react';
import type { DnaLocusSite, GeneDnaLocus } from '../lib/api';

interface Props {
  symbol: string;
  locus: GeneDnaLocus | null;
  cdsBp: number | null;
  aavFitLabel: string;
}

const EDIT_META: Record<
  DnaLocusSite['edit_class'],
  { short: string; full: string; color: string; shape: 'circle' | 'square' | 'diamond' | 'pin' }
> = {
  abe_compatible: {
    short: 'ABE transition',
    full: 'ABE-compatible transition (reverts via A>G / T>C)',
    color: '#15803d',
    shape: 'circle',
  },
  cbe_compatible: {
    short: 'CBE transition',
    full: 'CBE-compatible transition (reverts via C>T / G>A)',
    color: '#0f766e',
    shape: 'circle',
  },
  prime_edit_short: {
    short: 'Prime / short indel',
    full: 'Transversion or short indel (prime editing / HDR)',
    color: '#475569',
    shape: 'circle',
  },
  structural_large: {
    short: 'Structural / large',
    full: 'Large deletion, duplication, or structural change (>50 bp)',
    color: '#9a3412',
    shape: 'square',
  },
  human_longevity_allele: {
    short: 'LongevityMap allele',
    full: 'Significant human longevity variant (HAGR LongevityMap)',
    color: '#b45309',
    shape: 'diamond',
  },
  epigenetic_cpg_hyper: {
    short: 'Hypermethylated CpG',
    full: 'Hypermethylated with age / mortality (dCas9-TET1 demethylation research locus)',
    color: '#4338ca',
    shape: 'pin',
  },
  epigenetic_cpg_hypo: {
    short: 'Hypomethylated CpG',
    full: 'Hypomethylated with age / mortality (dCas9-DNMT3A / CRISPRoff research locus)',
    color: '#7e22ce',
    shape: 'pin',
  },
};

const REGION_LABELS: Record<DnaLocusSite['region'], string> = {
  promoter_2kb: 'Promoter (+-2 kb of TSS)',
  cds_exon: 'Coding exon (CDS)',
  exon_or_utr: 'Exon / UTR',
  intron: 'Intron',
  distal: 'Flanking / distal',
};

function fmtSpan(bp: number): string {
  if (bp >= 1_000_000) return `${(bp / 1_000_000).toFixed(2)} Mb`;
  if (bp >= 1_000) return `${(bp / 1_000).toFixed(1)} kb`;
  return `${bp} bp`;
}

function refHref(site: DnaLocusSite): string | null {
  if (site.ref_link.startsWith('http')) return site.ref_link;
  if (site.ref_link.startsWith('10.')) return `https://doi.org/${site.ref_link}`;
  if (site.ref_link.startsWith('PMID:')) {
    const first = site.ref_link.slice(5).split(';')[0].trim();
    if (first) return `https://pubmed.ncbi.nlm.nih.gov/${first}/`;
  }
  if (site.rsid) return `https://www.ncbi.nlm.nih.gov/snp/${site.rsid}`;
  return null;
}

function downloadSvg(svgEl: SVGSVGElement | null, filename: string) {
  if (!svgEl) return;
  const clone = svgEl.cloneNode(true) as SVGSVGElement;
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  const blob = new Blob([clone.outerHTML], { type: 'image/svg+xml;charset=utf-8' });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}

interface PlacedSite {
  site: DnaLocusSite;
  rawX: number;
  plotX: number;
  y: number;
  row: 'top' | 'bottom';
}

export default function DnaLocusTrack({ symbol, locus, cdsBp, aavFitLabel }: Props) {
  const svgRef = useRef<SVGSVGElement | null>(null);
  const [filterKind, setFilterKind] = useState<'all' | 'clinvar' | 'longevity' | 'cpg'>('all');
  const [selectedKey, setSelectedKey] = useState<string>('');

  const visibleSites = useMemo(() => {
    if (!locus) return [];
    if (filterKind === 'all') return locus.sites;
    if (filterKind === 'clinvar') return locus.sites.filter((s) => s.type === 'clinvar_pathogenic');
    if (filterKind === 'longevity') return locus.sites.filter((s) => s.type === 'longevity_variant');
    return locus.sites.filter((s) => s.type === 'aging_cpg');
  }, [locus, filterKind]);

  useEffect(() => {
    const first = visibleSites[0];
    setSelectedKey(first ? `${first.id}:${first.pos}` : '');
  }, [symbol, filterKind, visibleSites]);

  const layout = useMemo(() => {
    if (!locus || !locus.tx_start || !locus.tx_end) return null;
    const W = 640;
    const padL = 22;
    const padR = 22;
    const trackW = W - padL - padR;

    // Span covers transcript plus any sites within 25 kb of transcript boundaries
    let minBp = locus.tx_start;
    let maxBp = locus.tx_end;
    const marginGuard = Math.max(25_000, Math.round((locus.tx_end - locus.tx_start) * 0.25));
    for (const s of visibleSites) {
      if (s.pos >= locus.tx_start - marginGuard && s.pos <= locus.tx_end + marginGuard) {
        if (s.pos < minBp) minBp = s.pos;
        if (s.pos > maxBp) maxBp = s.pos;
      }
    }
    const padBp = Math.max(500, Math.round((maxBp - minBp) * 0.04));
    const viewMin = Math.max(1, minBp - padBp);
    const viewMax = maxBp + padBp;
    const span = Math.max(1, viewMax - viewMin);

    const toX = (bp: number) => {
      const clamped = Math.max(viewMin, Math.min(viewMax, bp));
      return padL + ((clamped - viewMin) / span) * trackW;
    };

    const topItems: PlacedSite[] = [];
    const botItems: PlacedSite[] = [];
    for (const s of visibleSites) {
      const rx = toX(s.pos);
      if (s.type === 'aging_cpg') {
        botItems.push({ site: s, rawX: rx, plotX: rx, y: 146, row: 'bottom' });
      } else {
        const y = s.type === 'longevity_variant' ? 34 : 52;
        topItems.push({ site: s, rawX: rx, plotX: rx, y, row: 'top' });
      }
    }

    // Light horizontal nudging and vertical staggering so markers never stack unreadably
    const spread = (items: PlacedSite[], baseY: number, stepY: number) => {
      items.sort((a, b) => a.rawX - b.rawX);
      for (let i = 0; i < items.length; i++) {
        let tier = 0;
        for (let j = Math.max(0, i - 4); j < i; j++) {
          if (Math.abs(items[i].rawX - items[j].rawX) < 11) {
            tier = (tier + 1) % 3;
          }
        }
        items[i].y = baseY + tier * stepY;
      }
    };
    spread(topItems, 58, -14);
    spread(botItems, 134, 14);

    return {
      W,
      padL,
      padR,
      viewMin,
      viewMax,
      span: locus.tx_end - locus.tx_start,
      toX,
      placed: [...topItems, ...botItems],
    };
  }, [locus, visibleSites]);

  if (!locus || !layout) {
    return (
      <div className="dna-locus-card">
        <p className="dna-sub-meta">Exon coordinates not mapped for {symbol}.</p>
      </div>
    );
  }

  const clinCount = locus.sites.filter((s) => s.type === 'clinvar_pathogenic').length;
  const lmCount = locus.sites.filter((s) => s.type === 'longevity_variant').length;
  const cpgCount = locus.sites.filter((s) => s.type === 'aging_cpg').length;
  const promoterCpgs = locus.sites.filter((s) => s.type === 'aging_cpg' && s.region === 'promoter_2kb').length;
  const activeSite = layout.placed.find((p) => `${p.site.id}:${p.site.pos}` === selectedKey)?.site ?? layout.placed[0]?.site ?? null;
  const activeHref = activeSite ? refHref(activeSite) : null;
  const aavPct = cdsBp != null ? Math.min(100, Math.round((cdsBp / 3300) * 100)) : null;

  return (
    <div className="dna-locus-card" aria-label={`GRCh38 locus track for ${symbol}`}>
      <div className="dna-locus-head">
        <div>
          <strong>GRCh38 Gene-Locus Map</strong>
          <span className="dna-sub-meta">
            chr{locus.chromosome}:{locus.tx_start.toLocaleString('en-US')}-{locus.tx_end.toLocaleString('en-US')} ({locus.strand}) | {locus.transcript_id} | {locus.exon_count} exon{locus.exon_count === 1 ? '' : 's'} ({fmtSpan(layout.span)})
          </span>
        </div>
        <button
          type="button"
          className="dna-btn dna-btn-sm"
          onClick={() => downloadSvg(svgRef.current, `halo-locus-${symbol.toLowerCase()}.svg`)}
        >
          SVG
        </button>
      </div>

      <div className="dna-locus-counts">
        <span>
          <strong>ClinVar pathogenic:</strong>{' '}
          {locus.clinvar_path_total > 0
            ? `${locus.clinvar_path_total.toLocaleString('en-US')} total (${locus.clinvar_abe} ABE, ${locus.clinvar_cbe} CBE, ${locus.clinvar_prime} prime/indel${locus.clinvar_structural > 0 ? `, ${locus.clinvar_structural} structural` : ''})`
            : '0 GRCh38 >=1-star'}
        </span>
        <span>
          <strong>LongevityMap:</strong> {lmCount} | <strong>Aging CpGs:</strong> {cpgCount}
          {promoterCpgs > 0 ? ` (${promoterCpgs} promoter)` : ''}
        </span>
      </div>

      {locus.sites.length > 0 && (
        <div className="dna-locus-filters" role="group" aria-label="Filter plotted genomic markers">
          <button type="button" aria-pressed={filterKind === 'all'} onClick={() => setFilterKind('all')}>
            All ({locus.sites.length})
          </button>
          <button type="button" aria-pressed={filterKind === 'clinvar'} onClick={() => setFilterKind('clinvar')}>
            ClinVar ({clinCount})
          </button>
          <button type="button" aria-pressed={filterKind === 'longevity'} onClick={() => setFilterKind('longevity')}>
            Longevity ({lmCount})
          </button>
          <button type="button" aria-pressed={filterKind === 'cpg'} onClick={() => setFilterKind('cpg')}>
            Aging CpGs ({cpgCount})
          </button>
        </div>
      )}

      <svg
        ref={svgRef}
        viewBox="0 0 640 202"
        width="100%"
        role="img"
        aria-label={`${symbol} GRCh38 exons, ClinVar variants, LongevityMap alleles, and aging CpGs`}
        className="dna-locus-svg"
      >
        <rect x="0" y="0" width="640" height="202" fill="#ffffff" />

        {/* Track section labels */}
        <text x="22" y="16" fontSize="10" fill="#64748b" fontFamily="system-ui, sans-serif">
          ClinVar pathogenic &amp; LongevityMap variants ({locus.strand === '+' ? "5' -> 3'" : "3' <- 5'"})
        </text>
        <text x="618" y="16" textAnchor="end" fontSize="10" fill="#64748b" fontFamily="ui-monospace, monospace">
          chr{locus.chromosome}
        </text>

        {/* TSS guide line */}
        {(() => {
          const tssX = layout.toX(locus.tss_bp);
          const lblAnchor = tssX > 560 ? 'end' : tssX < 80 ? 'start' : 'middle';
          return (
            <g>
              <line x1={tssX} y1="24" x2={tssX} y2="168" stroke="#94a3b8" strokeDasharray="3 3" strokeWidth="1" />
              <text x={tssX} y="82" textAnchor={lblAnchor} fontSize="9.5" fontWeight="600" fill="#475569" fontFamily="system-ui, sans-serif">
                TSS
              </text>
            </g>
          );
        })()}

        {/* Gene backbone line (introns) */}
        <line
          x1={layout.toX(locus.tx_start)}
          y1="96"
          x2={layout.toX(locus.tx_end)}
          y2="96"
          stroke="#94a3b8"
          strokeWidth="2"
        />

        {/* Exon rectangles (darker teal for coding exons, lighter for UTR) */}
        {locus.exons.map(([es, ee], idx) => {
          const x1 = layout.toX(es);
          const x2 = layout.toX(ee);
          const w = Math.max(2.5, x2 - x1);
          const isCds = locus.cds_start != null && locus.cds_end != null && ee >= locus.cds_start && es <= locus.cds_end;
          return (
            <rect
              key={`${es}-${ee}-${idx}`}
              x={x1}
              y={isCds ? 88 : 91}
              width={w}
              height={isCds ? 16 : 10}
              rx="1.5"
              fill={isCds ? '#1c5b71' : '#94b4be'}
            >
              <title>{`Exon ${idx + 1}: chr${locus.chromosome}:${es.toLocaleString('en-US')}-${ee.toLocaleString('en-US')}`}</title>
            </rect>
          );
        })}

        {/* Lower track label */}
        <text x="22" y="121" fontSize="10" fill="#64748b" fontFamily="system-ui, sans-serif">
          Aging &amp; mortality CpG methylation sites (Horvath 2013 &amp; Bernabeu 2023)
        </text>

        {/* Plotted markers */}
        {layout.placed.map((item, idx) => {
          const meta = EDIT_META[item.site.edit_class];
          const itemKey = `${item.site.id}:${item.site.pos}`;
          const isSel = activeSite != null && itemKey === `${activeSite.id}:${activeSite.pos}`;
          const stemY1 = item.row === 'top' ? 88 : 104;
          return (
            <g
              key={`${itemKey}-${idx}`}
              style={{ cursor: 'pointer' }}
              onClick={() => setSelectedKey(itemKey)}
              role="button"
              tabIndex={0}
              aria-label={`${item.site.id} ${item.site.label}`}
              onKeyDown={(e) => {
                if (e.key === 'Enter' || e.key === ' ') {
                  e.preventDefault();
                  setSelectedKey(itemKey);
                }
              }}
            >
              <line
                x1={item.rawX}
                y1={stemY1}
                x2={item.plotX}
                y2={item.y}
                stroke={isSel ? '#0f172a' : meta.color}
                strokeOpacity={isSel ? 0.95 : 0.45}
                strokeWidth={isSel ? 1.6 : 1}
              />
              {isSel && (
                <circle cx={item.plotX} cy={item.y} r="8.5" fill="none" stroke="#0f172a" strokeWidth="1.5" />
              )}
              {meta.shape === 'diamond' ? (
                <polygon
                  points={`${item.plotX},${item.y - 5.5} ${item.plotX + 5.5},${item.y} ${item.plotX},${item.y + 5.5} ${item.plotX - 5.5},${item.y}`}
                  fill={meta.color}
                  stroke="#ffffff"
                  strokeWidth="1"
                />
              ) : meta.shape === 'square' ? (
                <rect
                  x={item.plotX - 4.5}
                  y={item.y - 4.5}
                  width="9"
                  height="9"
                  fill={meta.color}
                  stroke="#ffffff"
                  strokeWidth="1"
                />
              ) : meta.shape === 'pin' ? (
                <circle
                  cx={item.plotX}
                  cy={item.y}
                  r="4.5"
                  fill={item.site.region === 'promoter_2kb' ? meta.color : '#ffffff'}
                  stroke={meta.color}
                  strokeWidth="2"
                />
              ) : (
                <circle
                  cx={item.plotX}
                  cy={item.y}
                  r="4.5"
                  fill={meta.color}
                  stroke="#ffffff"
                  strokeWidth="1"
                />
              )}
              <title>{`${item.site.id} | ${item.site.label} | ${meta.short} | chr${locus.chromosome}:${item.site.pos.toLocaleString('en-US')}`}</title>
            </g>
          );
        })}

        {layout.placed.length === 0 && (
          <text x="320" y="64" textAnchor="middle" fontSize="11" fill="#64748b" fontFamily="system-ui, sans-serif">
            No plotted markers in this filter (canonical GRCh38 exons shown).
          </text>
        )}

        {/* Compact legend */}
        <g transform="translate(22, 187)" fontSize="9.2" fill="#475569" fontFamily="system-ui, sans-serif">
          <circle cx="4" cy="-3" r="3.5" fill="#15803d" />
          <text x="11" y="0">ABE</text>
          <circle cx="44" cy="-3" r="3.5" fill="#0f766e" />
          <text x="51" y="0">CBE</text>
          <circle cx="86" cy="-3" r="3.5" fill="#475569" />
          <text x="93" y="0">Prime/indel</text>
          <polygon points="160,-7 164,-3 160,1 156,-3" fill="#b45309" />
          <text x="169" y="0">LongevityMap</text>
          <circle cx="246" cy="-3" r="3.5" fill="#4338ca" />
          <text x="253" y="0">Hyper CpG</text>
          <circle cx="316" cy="-3" r="3.5" fill="#7e22ce" />
          <text x="323" y="0">Hypo CpG</text>
          <rect x="382" y="-7" width="11" height="7" rx="1" fill="#1c5b71" />
          <text x="398" y="0">CDS exon</text>
          <text x="458" y="0" fill="#64748b">(filled CpG = promoter)</text>
        </g>
      </svg>

      {activeSite && (
        <div className="dna-site-detail">
          <div className="dna-site-detail-head">
            <strong>{activeSite.id}</strong>
            {activeSite.rsid && activeSite.rsid !== activeSite.id && (
              <span className="dna-site-mono">{activeSite.rsid}</span>
            )}
            <span className="dna-site-mono">
              chr{locus.chromosome}:{activeSite.pos.toLocaleString('en-US')}
              {activeSite.ref && activeSite.alt ? ` ${activeSite.ref}>${activeSite.alt}` : ''}
            </span>
          </div>
          <ul className="dna-site-facts">
            <li>
              <strong>Annotation:</strong> {activeSite.label} ({REGION_LABELS[activeSite.region]})
            </li>
            <li>
              <strong>Molecular class:</strong> {EDIT_META[activeSite.edit_class].full}
            </li>
            <li>
              <strong>Evidence:</strong> {activeSite.detail} ({activeSite.source}
              {activeSite.tier ? `, ${activeSite.tier.replaceAll('_', ' ')}` : ''})
              {activeHref && (
                <>
                  {' '}
                  <a href={activeHref} target="_blank" rel="noreferrer">
                    Source record
                  </a>
                </>
              )}
            </li>
          </ul>
        </div>
      )}

      {aavPct != null && (
        <div className="dna-aav-meter" aria-label="Single AAV coding capacity">
          <div className="dna-aav-meter-head">
            <span>AAV 3.3 kb coding capacity</span>
            <span>{cdsBp!.toLocaleString('en-US')} / 3,300 bp ({aavFitLabel})</span>
          </div>
          <div className="dna-aav-track" aria-hidden="true">
            <div
              className={`dna-aav-fill${cdsBp! <= 3300 ? ' is-fit' : cdsBp! <= 4000 ? ' is-tight' : ' is-over'}`}
              style={{ width: `${aavPct}%` }}
            />
          </div>
        </div>
      )}
    </div>
  );
}
