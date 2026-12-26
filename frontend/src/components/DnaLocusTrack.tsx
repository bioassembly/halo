import { useEffect, useMemo, useRef, useState } from 'react';
import type {
  Dna3dEnhancerLink,
  DnaLocusSite,
  DnaRegulatoryCcre,
  DnaTfMotifHit,
  EpigeneticGuideDesign,
  GeneDnaLocus,
} from '../lib/api';
import { ucscBlatHg38Url } from '../lib/liveGuideDesigner';
import { entityPath, sitePath } from '../lib/site';

interface Props {
  symbol: string;
  ensemblTranscript?: string;
  locus: GeneDnaLocus | null;
  cdsBp: number | null;
  aavFitLabel: string;
}

const CCRE_META: Record<string, { short: string; full: string; color: string }> = {
  PLS: { short: 'PLS', full: 'Promoter-like element (PLS)', color: '#dc2626' },
  pELS: { short: 'pELS', full: 'Proximal enhancer-like (pELS)', color: '#ea580c' },
  dELS: { short: 'dELS', full: 'Distal enhancer-like (dELS)', color: '#d97706' },
  'CTCF-only': { short: 'CTCF', full: 'CTCF-only insulator', color: '#0284c7' },
  'DNase-H3K4me3': { short: 'DNase-K4me3', full: 'DNase-H3K4me3 element', color: '#64748b' },
};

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
  distal: 'Flanking locus',
};

function fmtSpan(bp: number): string {
  if (bp >= 1_000_000) return `${(bp / 1_000_000).toFixed(2)} Mb`;
  if (bp >= 1_000) return `${(bp / 1_000).toFixed(1)} kb`;
  return `${Math.round(bp)} bp`;
}

function fmtCoordTick(bp: number, span: number): string {
  if (span >= 40_000) return `${(bp / 1_000_000).toFixed(3)} Mb`;
  if (span >= 5_000) return `${(bp / 1_000).toFixed(1)} kb`;
  return Math.round(bp).toLocaleString('en-US');
}

function niceTicks(start: number, end: number, approxCount: number): number[] {
  const span = Math.max(1, end - start);
  const rawStep = span / Math.max(2, approxCount);
  const pow = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const norm = rawStep / pow;
  const step = (norm <= 1.5 ? 1 : norm <= 3.5 ? 2 : norm <= 7.5 ? 5 : 10) * pow;
  const first = Math.ceil(start / step) * step;
  const out: number[] = [];
  for (let v = first; v <= end; v += step) {
    out.push(v);
    if (out.length > 12) break;
  }
  return out;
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
  x: number;
  y: number;
  row: 'top' | 'bottom';
}

interface SelectedExon {
  exonNumber: number;
  start: number;
  end: number;
  lengthBp: number;
  kind: string;
}

export default function DnaLocusTrack({ symbol, ensemblTranscript, locus, cdsBp, aavFitLabel }: Props) {
  const inlineSvgRef = useRef<SVGSVGElement | null>(null);
  const modalSvgRef = useRef<SVGSVGElement | null>(null);

  const [filterKind, setFilterKind] = useState<'all' | 'clinvar' | 'longevity' | 'cpg'>('all');
  const [includeFlanking, setIncludeFlanking] = useState(false);
  const [showCcres, setShowCcres] = useState(true);
  const [showLoops, setShowLoops] = useState(true);
  const [expanded, setExpanded] = useState(false);
  const [selectedKey, setSelectedKey] = useState<string>('');
  const [selectedExon, setSelectedExon] = useState<SelectedExon | null>(null);
  const [selectedCcre, setSelectedCcre] = useState<DnaRegulatoryCcre | null>(null);
  const [selectedEnh3d, setSelectedEnh3d] = useState<Dna3dEnhancerLink | null>(null);
  const [copiedGuide, setCopiedGuide] = useState(false);

  // Compute canonical default bounds (transcript + small promoter/flank padding, never distorted by distant SNPs)
  const baseBounds = useMemo(() => {
    if (!locus || !locus.tx_start || !locus.tx_end) return null;
    const txSpan = Math.max(500, locus.tx_end - locus.tx_start);
    const pad = Math.max(1800, Math.round(txSpan * 0.06));
    const coreMin = Math.max(1, locus.tx_start - pad);
    const coreMax = locus.tx_end + pad;

    let extMin = coreMin;
    let extMax = coreMax;
    for (const s of locus.sites) {
      if (s.pos < extMin) extMin = Math.max(1, s.pos - Math.round(txSpan * 0.05) - 1000);
      if (s.pos > extMax) extMax = s.pos + Math.round(txSpan * 0.05) + 1000;
    }
    return { coreMin, coreMax, extMin, extMax, txSpan };
  }, [locus]);

  const [viewRange, setViewRange] = useState<[number, number] | null>(null);
  const dragRef = useRef<{ startX: number; origRange: [number, number]; pxWidth: number } | null>(null);
  const [dragging, setDragging] = useState(false);

  const filteredSites = useMemo(() => {
    if (!locus) return [];
    if (filterKind === 'all') return locus.sites;
    if (filterKind === 'clinvar') return locus.sites.filter((s) => s.type === 'clinvar_pathogenic');
    if (filterKind === 'longevity') return locus.sites.filter((s) => s.type === 'longevity_variant');
    return locus.sites.filter((s) => s.type === 'aging_cpg');
  }, [locus, filterKind]);

  const flankingCount = useMemo(() => {
    if (!baseBounds) return 0;
    return filteredSites.filter((s) => s.pos < baseBounds.coreMin || s.pos > baseBounds.coreMax).length;
  }, [filteredSites, baseBounds]);

  // Reset camera & selection whenever gene or flanking toggle changes
  useEffect(() => {
    if (!baseBounds) {
      setViewRange(null);
      return;
    }
    setViewRange(includeFlanking ? [baseBounds.extMin, baseBounds.extMax] : [baseBounds.coreMin, baseBounds.coreMax]);
  }, [symbol, includeFlanking, baseBounds]);

  useEffect(() => {
    setIncludeFlanking(false);
    setSelectedExon(null);
    setSelectedCcre(null);
    setSelectedEnh3d(null);
  }, [symbol]);

  useEffect(() => {
    setCopiedGuide(false);
  }, [selectedKey, symbol]);

  useEffect(() => {
    if (!baseBounds) return;
    const candidates = includeFlanking
      ? filteredSites
      : filteredSites.filter((s) => s.pos >= baseBounds.coreMin && s.pos <= baseBounds.coreMax);
    const first = candidates[0] ?? filteredSites[0];
    setSelectedKey(first ? `${first.id}:${first.pos}` : '');
  }, [symbol, filterKind, includeFlanking, filteredSites, baseBounds]);

  // Escape closes fullscreen modal and locks body scroll while open
  useEffect(() => {
    if (!expanded) return;
    const prevOverflow = document.body.style.overflow;
    document.body.style.overflow = 'hidden';
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') setExpanded(false);
    };
    window.addEventListener('keydown', onKey);
    return () => {
      document.body.style.overflow = prevOverflow;
      window.removeEventListener('keydown', onKey);
    };
  }, [expanded]);

  if (!locus || !baseBounds) {
    return (
      <div className="dna-locus-card">
        <p className="dna-sub-meta">Exon coordinates not mapped for {symbol}.</p>
      </div>
    );
  }

  const fullMin = includeFlanking ? baseBounds.extMin : baseBounds.coreMin;
  const fullMax = includeFlanking ? baseBounds.extMax : baseBounds.coreMax;
  const fullSpan = Math.max(1, fullMax - fullMin);
  const [viewMin, viewMax] = viewRange ?? [fullMin, fullMax];
  const viewSpan = Math.max(200, viewMax - viewMin);
  const zoomFactor = fullSpan / viewSpan;

  const clampRange = (a: number, b: number): [number, number] => {
    const minSpan = Math.min(fullSpan, 300);
    const w = Math.max(minSpan, Math.min(fullSpan, b - a));
    let s = a;
    let e = a + w;
    if (s < fullMin) {
      s = fullMin;
      e = fullMin + w;
    }
    if (e > fullMax) {
      e = fullMax;
      s = fullMax - w;
    }
    return [Math.round(s), Math.round(e)];
  };

  const zoomAt = (factor: number, centerFrac = 0.5) => {
    const center = viewMin + viewSpan * centerFrac;
    const nextSpan = Math.max(Math.min(fullSpan, 300), Math.min(fullSpan, viewSpan / factor));
    const nextMin = center - nextSpan * centerFrac;
    setViewRange(clampRange(nextMin, nextMin + nextSpan));
  };

  const resetZoom = () => setViewRange([fullMin, fullMax]);

  const zoomToSite = (site: DnaLocusSite) => {
    setSelectedExon(null);
    setSelectedCcre(null);
    setSelectedKey(`${site.id}:${site.pos}`);
    if ((site.pos < baseBounds.coreMin || site.pos > baseBounds.coreMax) && !includeFlanking) {
      setIncludeFlanking(true);
    }
    const half = Math.max(800, Math.round(baseBounds.txSpan * 0.06));
    const minBound = Math.min(fullMin, baseBounds.extMin);
    const maxBound = Math.max(fullMax, baseBounds.extMax);
    const s = Math.max(minBound, site.pos - half);
    const e = Math.min(maxBound, site.pos + half);
    setViewRange([s, Math.max(s + 400, e)]);
  };

  const clinCount = locus.sites.filter((s) => s.type === 'clinvar_pathogenic').length;
  const lmCount = locus.sites.filter((s) => s.type === 'longevity_variant').length;
  const cpgCount = locus.sites.filter((s) => s.type === 'aging_cpg').length;
  const promoterCpgs = locus.sites.filter((s) => s.type === 'aging_cpg' && s.region === 'promoter_2kb').length;
  const allCcres = locus.ccres ?? [];
  const allEpiGuides = locus.epigenetic_guides ?? [];
  const allTfMotifs = locus.tf_motifs ?? [];
  const allEnhancers3d = locus.enhancer_links_3d ?? [];
  const allCausalCpgs = locus.causal_cpgs ?? [];
  const allCrispri = locus.crispri_enhancers ?? [];
  const posCrispri = useMemo(() => allCrispri.filter((h) => h.reg || h.sig), [allCrispri]);
  const allSplicing = locus.aging_splicing ?? [];
  const damageCpgCount = useMemo(() => allCausalCpgs.filter((c) => c.dam != null).length, [allCausalCpgs]);
  const adaptCpgCount = useMemo(() => allCausalCpgs.filter((c) => c.adapt != null).length, [allCausalCpgs]);
  const cleanOrganEnhCount = useMemo(
    () => allEnhancers3d.filter((e) => e.spec === 'organ_specific_clean').length,
    [allEnhancers3d],
  );
  const epiByTarget = useMemo(() => {
    const map = new Map<string, EpigeneticGuideDesign>();
    for (const eg of allEpiGuides) map.set(eg.target_id, eg);
    return map;
  }, [allEpiGuides]);
  const tfByTarget = useMemo(() => {
    const map = new Map<string, DnaTfMotifHit[]>();
    for (const hit of allTfMotifs) {
      const list = map.get(hit.target_id);
      if (list) list.push(hit);
      else map.set(hit.target_id, [hit]);
    }
    return map;
  }, [allTfMotifs]);

  const activeSite = filteredSites.find((s) => `${s.id}:${s.pos}` === selectedKey) ?? null;
  const activeHref = activeSite ? refHref(activeSite) : null;
  const activeOverlappingCcre = activeSite
    ? allCcres.find((c) => activeSite.pos >= c.start && activeSite.pos <= c.end) ?? null
    : null;
  const aavPct = cdsBp != null ? Math.min(100, Math.round((cdsBp / 3300) * 100)) : null;

  const copyGuideSeq = (text: string) => {
    if (!navigator.clipboard) return;
    navigator.clipboard.writeText(text).then(() => {
      setCopiedGuide(true);
      setTimeout(() => setCopiedGuide(false), 1800);
    }).catch(() => {});
  };

  // Render helper for both inline compact view and fullscreen high-res view
  const renderTrackSvg = (isModal: boolean) => {
    const W = isModal ? 1120 : 640;
    const hasCcreBand = showCcres && allCcres.length > 0;
    const H = isModal ? (hasCcreBand ? 316 : 284) : (hasCcreBand ? 274 : 246);
    const padL = 24;
    const padR = 24;
    const trackW = W - padL - padR;
    const rulerY = 40;
    const backboneY = isModal ? 148 : 128;
    const topBaseY = backboneY - 34;
    const topStepY = isModal ? -18 : -15;
    const botBaseY = backboneY + 38;
    const botStepY = isModal ? 18 : 15;
    const ccreY = H - (isModal ? 42 : 38);
    const legendY = H - 12;

    const toX = (bp: number) => padL + ((bp - viewMin) / viewSpan) * trackW;

    // ZERO clamping: only render markers genuinely inside [viewMin, viewMax]
    const topItems: PlacedSite[] = [];
    const botItems: PlacedSite[] = [];
    for (const s of filteredSites) {
      if (s.pos < viewMin || s.pos > viewMax) continue;
      const x = toX(s.pos);
      if (s.type === 'aging_cpg') {
        botItems.push({ site: s, x, y: botBaseY, row: 'bottom' });
      } else {
        topItems.push({ site: s, x, y: topBaseY, row: 'top' });
      }
    }

    const spread = (items: PlacedSite[], baseY: number, stepY: number, maxTiers: number) => {
      items.sort((a, b) => a.x - b.x);
      const minGap = isModal ? 13 : 11;
      for (let i = 0; i < items.length; i++) {
        const used = new Set<number>();
        for (let j = i - 1; j >= 0 && items[i].x - items[j].x < minGap; j--) {
          const prevTier = Math.round((items[j].y - baseY) / stepY);
          used.add(prevTier);
        }
        let tier = 0;
        while (used.has(tier) && tier < maxTiers - 1) tier += 1;
        items[i].y = baseY + tier * stepY;
      }
    };
    spread(topItems, topBaseY, topStepY, 4);
    spread(botItems, botBaseY, botStepY, 3);
    const placed = [...topItems, ...botItems];

    const ticks = niceTicks(viewMin, viewMax, isModal ? 7 : 4);
    const txX1 = Math.max(padL, toX(locus.tx_start));
    const txX2 = Math.min(W - padR, toX(locus.tx_end));
    const hasTxInView = locus.tx_end >= viewMin && locus.tx_start <= viewMax;

    // Promoter +-2 kb shaded band around TSS
    const promX1 = Math.max(padL, toX(locus.tss_bp - 2000));
    const promX2 = Math.min(W - padR, toX(locus.tss_bp + 2000));
    const tssInView = locus.tss_bp >= viewMin && locus.tss_bp <= viewMax;
    const tssX = toX(locus.tss_bp);

    // Intron chevrons along backbone showing true 5' -> 3' strand orientation
    const chevrons: number[] = [];
    if (hasTxInView && txX2 - txX1 >= 36) {
      const step = isModal ? 42 : 34;
      for (let cx = txX1 + step * 0.6; cx < txX2 - 14; cx += step) {
        // Avoid drawing chevron directly inside an exon
        const insideExon = locus.exons.some(([es, ee]) => {
          const ex1 = toX(es);
          const ex2 = toX(ee);
          return cx >= ex1 - 4 && cx <= ex2 + 4;
        });
        if (!insideExon) chevrons.push(cx);
      }
    }

    const onWheel = (e: React.WheelEvent<SVGSVGElement>) => {
      if (!isModal && zoomFactor <= 1.01 && e.deltaY > 0) return;
      e.preventDefault();
      const rect = e.currentTarget.getBoundingClientRect();
      const frac = Math.max(0.05, Math.min(0.95, (e.clientX - rect.left) / Math.max(1, rect.width)));
      zoomAt(e.deltaY < 0 ? 1.5 : 1 / 1.5, frac);
    };

    const onPointerDown = (e: React.PointerEvent<SVGSVGElement>) => {
      if (e.button !== 0 || zoomFactor <= 1.001) return;
      // Don't start drag when clicking a marker or exon
      if ((e.target as Element).closest('[data-interactive="true"]')) return;
      e.currentTarget.setPointerCapture(e.pointerId);
      const rect = e.currentTarget.getBoundingClientRect();
      dragRef.current = { startX: e.clientX, origRange: [viewMin, viewMax], pxWidth: Math.max(1, rect.width) };
      setDragging(true);
    };

    const onPointerMove = (e: React.PointerEvent<SVGSVGElement>) => {
      if (!dragRef.current) return;
      const dx = e.clientX - dragRef.current.startX;
      const [oa, ob] = dragRef.current.origRange;
      const bpPerPx = (ob - oa) / dragRef.current.pxWidth;
      const shift = -dx * bpPerPx;
      setViewRange(clampRange(oa + shift, ob + shift));
    };

    const endDrag = () => {
      dragRef.current = null;
      setDragging(false);
    };

    return (
      <svg
        ref={isModal ? modalSvgRef : inlineSvgRef}
        viewBox={`0 0 ${W} ${H}`}
        width="100%"
        role="img"
        aria-label={`${symbol} GRCh38 exons, ClinVar variants, LongevityMap alleles, and aging CpGs`}
        className={`dna-locus-svg${zoomFactor > 1.01 ? ' is-pannable' : ''}${dragging ? ' is-dragging' : ''}`}
        onWheel={onWheel}
        onPointerDown={onPointerDown}
        onPointerMove={onPointerMove}
        onPointerUp={endDrag}
        onPointerCancel={endDrag}
      >
        <defs>
          <clipPath id={isModal ? 'dna-clip-modal' : 'dna-clip-inline'}>
            <rect x={padL} y={rulerY} width={trackW} height={H - rulerY - 26} />
          </clipPath>
        </defs>

        <rect x="0" y="0" width={W} height={H} fill="#ffffff" />

        {/* Coordinate ruler along top */}
        <line x1={padL} y1={rulerY} x2={W - padR} y2={rulerY} stroke="#cbd5e1" strokeWidth="1" />
        <text x={padL} y="13" fontSize="10" fontWeight="600" fill="#334155" fontFamily="ui-monospace, monospace">
          chr{locus.chromosome} ({locus.strand === '+' ? "5' -> 3'" : "3' <- 5'"})
        </text>
        <text x={W - padR} y="13" textAnchor="end" fontSize="10" fill="#64748b" fontFamily="system-ui, sans-serif">
          Window: {fmtSpan(viewSpan)}{zoomFactor > 1.05 ? ` (${zoomFactor.toFixed(1)}x)` : ''}
        </text>

        {ticks.map((bp) => {
          const tx = toX(bp);
          if (tx < padL + 28 || tx > W - padR - 28) return null;
          return (
            <g key={bp}>
              <line x1={tx} y1={rulerY} x2={tx} y2={H - 28} stroke="#f1f5f9" strokeWidth="1" />
              <line x1={tx} y1={rulerY - 3} x2={tx} y2={rulerY + 3} stroke="#94a3b8" strokeWidth="1" />
              <text
                x={tx}
                y={rulerY - 6}
                textAnchor="middle"
                fontSize="9"
                fill="#64748b"
                fontFamily="ui-monospace, monospace"
              >
                {fmtCoordTick(bp, viewSpan)}
              </text>
            </g>
          );
        })}

        <g clipPath={`url(#${isModal ? 'dna-clip-modal' : 'dna-clip-inline'})`}>
          {/* Proximal promoter +-2 kb highlight band */}
          {promX2 > promX1 && (
            <rect
              x={promX1}
              y={rulerY + 2}
              width={Math.max(3, promX2 - promX1)}
              height={H - rulerY - 32}
              fill="#4338ca"
              fillOpacity="0.055"
            />
          )}

          {/* Subtle lane captions */}
          <text x={padL + 2} y={rulerY + 14} fontSize="9.5" fill="#64748b" fontFamily="system-ui, sans-serif">
            ClinVar pathogenic &amp; LongevityMap variants
          </text>
          <text x={padL + 2} y={backboneY + 25} fontSize="9.5" fill="#64748b" fontFamily="system-ui, sans-serif">
            Aging &amp; mortality CpG sites
          </text>

          {/* TSS promoter arrow */}
          {tssInView && (
            <g>
              <line x1={tssX} y1={rulerY + 18} x2={tssX} y2={H - 32} stroke="#6366f1" strokeOpacity="0.45" strokeDasharray="3 3" strokeWidth="1" />
              <path
                d={
                  locus.strand === '+'
                    ? `M ${tssX} ${backboneY - 12} L ${tssX} ${backboneY - 22} L ${tssX + 10} ${backboneY - 22}`
                    : `M ${tssX} ${backboneY - 12} L ${tssX} ${backboneY - 22} L ${tssX - 10} ${backboneY - 22}`
                }
                fill="none"
                stroke="#4338ca"
                strokeWidth="1.5"
              />
              <polygon
                points={
                  locus.strand === '+'
                    ? `${tssX + 13},${backboneY - 22} ${tssX + 8},${backboneY - 25} ${tssX + 8},${backboneY - 19}`
                    : `${tssX - 13},${backboneY - 22} ${tssX - 8},${backboneY - 25} ${tssX - 8},${backboneY - 19}`
                }
                fill="#4338ca"
              />
              <text
                x={locus.strand === '+' ? tssX + 16 : tssX - 16}
                y={backboneY - 19}
                textAnchor={locus.strand === '+' ? 'start' : 'end'}
                fontSize="9"
                fontWeight="600"
                fill="#4338ca"
                fontFamily="system-ui, sans-serif"
              >
                TSS
              </text>
            </g>
          )}

          {/* 3D ENCODE-rE2G chromatin loop arcs connecting distal enhancers to TSS */}
          {showLoops && allEnhancers3d.length > 0 && tssInView && (
            <g aria-label="ENCODE4 rE2G 3D enhancer-to-TSS chromatin loops">
              {allEnhancers3d.map((enh) => {
                const mid = Math.round((enh.start + enh.end) / 2);
                if (mid < viewMin || mid > viewMax) return null;
                const ex = toX(mid);
                const dx = Math.abs(ex - tssX);
                if (dx < 6) return null;
                const isSelLoop = selectedEnh3d?.id === enh.id;
                const peakY = Math.max(rulerY + 18, backboneY - 26 - Math.min(58, dx * 0.24));
                const ctrlX = (ex + tssX) / 2;
                const loopColor =
                  enh.spec === 'organ_specific_clean'
                    ? '#15803d'
                    : enh.byst_ess.length > 0
                      ? '#b45309'
                      : '#64748b';
                const pathD = `M ${ex} ${backboneY - 4} Q ${ctrlX} ${peakY} ${tssX} ${backboneY - 4}`;
                return (
                  <g
                    key={enh.id}
                    data-interactive="true"
                    style={{ cursor: 'pointer' }}
                    onClick={() => {
                      setSelectedExon(null);
                      setSelectedCcre(null);
                      setSelectedEnh3d(enh);
                    }}
                  >
                    <path d={pathD} fill="none" stroke="transparent" strokeWidth="9" />
                    <path
                      d={pathD}
                      fill="none"
                      stroke={loopColor}
                      strokeWidth={isSelLoop ? 2.4 : enh.spec === 'organ_specific_clean' ? 1.55 : 1.1}
                      strokeOpacity={isSelLoop ? 0.96 : enh.spec === 'organ_specific_clean' ? 0.62 : 0.34}
                      strokeDasharray={enh.byst_ess.length > 0 ? '4 2.5' : undefined}
                    />
                    <circle
                      cx={ex}
                      cy={backboneY - 4}
                      r={isSelLoop ? 3.5 : 2.3}
                      fill={loopColor}
                      fillOpacity={isSelLoop ? 1 : 0.78}
                    />
                    <title>{`3D Enhancer ${enh.id} (${enh.organs.join(', ')}) -> ${symbol} TSS | rE2G=${enh.score.toFixed(2)} | ${enh.byst_n === 0 ? '0 bystanders' : `${enh.byst_n} bystander genes`}`}</title>
                  </g>
                );
              })}
            </g>
          )}

          {/* Intron backbone & directional strand chevrons */}
          {hasTxInView && (
            <g>
              <line x1={txX1} y1={backboneY} x2={txX2} y2={backboneY} stroke="#64748b" strokeWidth="1.8" />
              {chevrons.map((cx, i) => (
                <path
                  key={i}
                  d={
                    locus.strand === '+'
                      ? `M ${cx - 3} ${backboneY - 3.5} L ${cx + 2} ${backboneY} L ${cx - 3} ${backboneY + 3.5}`
                      : `M ${cx + 3} ${backboneY - 3.5} L ${cx - 2} ${backboneY} L ${cx + 3} ${backboneY + 3.5}`
                  }
                  fill="none"
                  stroke="#94a3b8"
                  strokeWidth="1.2"
                />
              ))}
            </g>
          )}

          {/* Split UTR / CDS Exons (accurate UCSC/Ensembl geometry) */}
          {locus.exons.map(([es, ee], idx) => {
            if (ee < viewMin || es > viewMax) return null;
            const exonNumber = locus.strand === '-' ? locus.exons.length - idx : idx + 1;
            const cs = locus.cds_start;
            const ce = locus.cds_end;
            const parts: { a: number; b: number; isCds: boolean }[] = [];
            if (cs != null && ce != null) {
              if (es < cs) parts.push({ a: es, b: Math.min(ee, cs - 1), isCds: false });
              const cA = Math.max(es, cs);
              const cB = Math.min(ee, ce);
              if (cB >= cA) parts.push({ a: cA, b: cB, isCds: true });
              if (ee > ce) parts.push({ a: Math.max(es, ce + 1), b: ee, isCds: false });
            } else {
              parts.push({ a: es, b: ee, isCds: false });
            }

            const exX1 = toX(es);
            const exX2 = toX(ee);
            const totalW = Math.max(3, exX2 - exX1);
            const isSelExon = selectedExon?.exonNumber === exonNumber;
            const kindLabel = parts.every((p) => p.isCds)
              ? 'Coding exon (CDS)'
              : parts.some((p) => p.isCds)
                ? 'Partial UTR + CDS exon'
                : 'UTR / non-coding exon';

            return (
              <g
                key={`${es}-${ee}-${idx}`}
                data-interactive="true"
                style={{ cursor: 'pointer' }}
                onClick={() => {
                  setSelectedCcre(null);
                  setSelectedEnh3d(null);
                  setSelectedExon({
                    exonNumber,
                    start: es,
                    end: ee,
                    lengthBp: ee - es + 1,
                    kind: kindLabel,
                  });
                }}
              >
                {parts.map((p, pi) => {
                  const px1 = toX(p.a);
                  const px2 = toX(p.b);
                  const pw = Math.max(2.5, px2 - px1);
                  const ph = p.isCds ? 18 : 10;
                  return (
                    <rect
                      key={pi}
                      x={px1}
                      y={backboneY - ph / 2}
                      width={pw}
                      height={ph}
                      rx="1.5"
                      fill={p.isCds ? '#1c5b71' : '#85a6b3'}
                      stroke={isSelExon ? '#0f172a' : 'none'}
                      strokeWidth={isSelExon ? 1.5 : 0}
                    />
                  );
                })}
                {totalW >= (isModal ? 16 : 20) && (
                  <text
                    x={(exX1 + exX2) / 2}
                    y={backboneY + 3.5}
                    textAnchor="middle"
                    fontSize="8.5"
                    fontWeight="600"
                    fill="#ffffff"
                    pointerEvents="none"
                    fontFamily="system-ui, sans-serif"
                  >
                    {exonNumber}
                  </text>
                )}
                <title>{`Exon ${exonNumber}/${locus.exons.length} (${kindLabel}): chr${locus.chromosome}:${es.toLocaleString('en-US')}-${ee.toLocaleString('en-US')} (${(ee - es + 1).toLocaleString('en-US')} bp)`}</title>
              </g>
            );
          })}

          {/* Plotted markers at 100% exact GRCh38 positions */}
          {placed.map((item, idx) => {
            const meta = EDIT_META[item.site.edit_class];
            const itemKey = `${item.site.id}:${item.site.pos}`;
            const isSel = !selectedExon && !selectedCcre && activeSite != null && itemKey === `${activeSite.id}:${activeSite.pos}`;
            const stemY1 = item.row === 'top' ? backboneY - 9 : backboneY + 9;
            const r = isModal ? 5.2 : 4.5;
            return (
              <g
                key={`${itemKey}-${idx}`}
                data-interactive="true"
                style={{ cursor: 'pointer' }}
                onClick={() => {
                  setSelectedExon(null);
                  setSelectedCcre(null);
                  setSelectedEnh3d(null);
                  setSelectedKey(itemKey);
                }}
                role="button"
                tabIndex={0}
                aria-label={`${item.site.id} ${item.site.label}`}
                onKeyDown={(e) => {
                  if (e.key === 'Enter' || e.key === ' ') {
                    e.preventDefault();
                    setSelectedExon(null);
                    setSelectedCcre(null);
                    setSelectedEnh3d(null);
                    setSelectedKey(itemKey);
                  }
                }}
              >
                <line
                  x1={item.x}
                  y1={stemY1}
                  x2={item.x}
                  y2={item.y}
                  stroke={isSel ? '#0f172a' : meta.color}
                  strokeOpacity={isSel ? 0.95 : 0.45}
                  strokeWidth={isSel ? 1.7 : 1}
                />
                {isSel && (
                  <circle cx={item.x} cy={item.y} r={r + 4} fill="none" stroke="#0f172a" strokeWidth="1.6" />
                )}
                {meta.shape === 'diamond' ? (
                  <polygon
                    points={`${item.x},${item.y - (r + 1)} ${item.x + (r + 1)},${item.y} ${item.x},${item.y + (r + 1)} ${item.x - (r + 1)},${item.y}`}
                    fill={meta.color}
                    stroke="#ffffff"
                    strokeWidth="1"
                  />
                ) : meta.shape === 'square' ? (
                  <rect
                    x={item.x - r}
                    y={item.y - r}
                    width={r * 2}
                    height={r * 2}
                    fill={meta.color}
                    stroke="#ffffff"
                    strokeWidth="1"
                  />
                ) : meta.shape === 'pin' ? (
                  <circle
                    cx={item.x}
                    cy={item.y}
                    r={r}
                    fill={item.site.region === 'promoter_2kb' ? meta.color : '#ffffff'}
                    stroke={meta.color}
                    strokeWidth="2"
                  />
                ) : (
                  <circle cx={item.x} cy={item.y} r={r} fill={meta.color} stroke="#ffffff" strokeWidth="1" />
                )}
                <title>{`${item.site.id} | ${item.site.label} | ${meta.short} | chr${locus.chromosome}:${item.site.pos.toLocaleString('en-US')}`}</title>
              </g>
            );
          })}

          {hasCcreBand && (
            <g aria-label="ENCODE GRCh38 regulatory elements">
              <line x1={padL} y1={ccreY - 12} x2={W - padR} y2={ccreY - 12} stroke="#f1f5f9" strokeWidth="1" />
              <text
                x={padL + 2}
                y={ccreY - 3}
                fontSize={isModal ? '9.5' : '8.5'}
                fill="#64748b"
                fontFamily="system-ui, sans-serif"
              >
                ENCODE regulatory DNA (cCREs)
              </text>
              {allCcres
                .filter((c) => c.end >= viewMin && c.start <= viewMax)
                .map((c) => {
                  const cx1 = Math.max(padL, toX(c.start));
                  const cx2 = Math.min(W - padR, toX(c.end));
                  const cw = Math.max(3, cx2 - cx1);
                  const cm = CCRE_META[c.cls] ?? { short: c.cls, full: c.cls, color: '#64748b' };
                  const isSelCcre = selectedCcre?.acc === c.acc;
                  return (
                    <g
                      key={c.acc}
                      data-interactive="true"
                      style={{ cursor: 'pointer' }}
                      onClick={() => {
                        setSelectedExon(null);
                        setSelectedEnh3d(null);
                        setSelectedCcre(c);
                      }}
                    >
                      <rect
                        x={cx1}
                        y={ccreY + 1}
                        width={cw}
                        height={7}
                        rx="1.5"
                        fill={cm.color}
                        fillOpacity={isSelCcre ? 1 : 0.85}
                        stroke={isSelCcre ? '#0f172a' : 'none'}
                        strokeWidth={isSelCcre ? 1.5 : 0}
                      />
                      <title>{`${c.acc} (${cm.full}${c.ctcf ? ', CTCF-bound' : ''}): chr${locus.chromosome}:${c.start.toLocaleString('en-US')}-${c.end.toLocaleString('en-US')}`}</title>
                    </g>
                  );
                })}
            </g>
          )}

          {placed.length === 0 && (
            <text
              x={W / 2}
              y={backboneY - 34}
              textAnchor="middle"
              fontSize="11"
              fill="#64748b"
              fontFamily="system-ui, sans-serif"
            >
              {flankingCount > 0 && !includeFlanking
                ? `No markers inside canonical transcript (${flankingCount} in flanking +-50 kb).`
                : 'No plotted markers in this view (canonical GRCh38 exons shown).'}
            </text>
          )}
        </g>

        {/* Bottom legend, neatly proportioned for both compact and fullscreen viewBox */}
        <line x1={padL} y1={legendY - 14} x2={W - padR} y2={legendY - 14} stroke="#f1f5f9" strokeWidth="1" />
        <g transform={`translate(${padL}, ${legendY})`} fontSize={isModal ? '10' : '8.5'} fill="#475569" fontFamily="system-ui, sans-serif">
          <circle cx="4" cy="-3" r="3.2" fill="#15803d" />
          <text x="10" y="0">ABE</text>
          <circle cx={isModal ? 56 : 38} cy="-3" r="3.2" fill="#0f766e" />
          <text x={isModal ? 62 : 44} y="0">CBE</text>
          <circle cx={isModal ? 108 : 74} cy="-3" r="3.2" fill="#475569" />
          <text x={isModal ? 114 : 80} y="0">Prime</text>
          <polygon
            points={isModal ? '170,-6.5 174,-3 170,0.5 166,-3' : '122,-6.5 126,-3 122,0.5 118,-3'}
            fill="#b45309"
          />
          <text x={isModal ? 178 : 130} y="0">Longevity</text>
          <circle cx={isModal ? 256 : 186} cy="-3" r="3.2" fill="#4338ca" />
          <text x={isModal ? 262 : 192} y="0">CpG</text>
          <rect x={isModal ? 308 : 226} y="-7" width="10" height="7" rx="1" fill="#1c5b71" />
          <text x={isModal ? 322 : 240} y="0">CDS</text>
          <rect x={isModal ? 364 : 270} y="-5.5" width="10" height="4" rx="1" fill="#85a6b3" />
          <text x={isModal ? 378 : 284} y="0">UTR</text>
          <rect x={isModal ? 424 : 316} y="-6.5" width="10" height="6" rx="1.5" fill="#dc2626" />
          <text x={isModal ? 438 : 330} y="0">PLS</text>
          <rect x={isModal ? 482 : 358} y="-6.5" width="10" height="6" rx="1.5" fill="#ea580c" />
          <text x={isModal ? 496 : 372} y="0">pELS</text>
          <rect x={isModal ? 548 : 406} y="-6.5" width="10" height="6" rx="1.5" fill="#d97706" />
          <text x={isModal ? 562 : 420} y="0">dELS</text>
          <rect x={isModal ? 614 : 454} y="-6.5" width="10" height="6" rx="1.5" fill="#0284c7" />
          <text x={isModal ? 628 : 468} y="0">CTCF</text>
        </g>
      </svg>
    );
  };

  const renderMotifItem = (hits: DnaTfMotifHit[] | undefined, label = 'Bound aging TFs (JASPAR 2024)') => {
    if (!hits || hits.length === 0) return null;
    return (
      <li>
        <strong>{label}:</strong>{' '}
        {hits.map((m, idx) => {
          const flags: string[] = [];
          if (m.ov_cpg) flags.push('spans CpG');
          if (m.ov_guide) flags.push('overlaps guide');
          const tag = flags.length > 0 ? ` (${flags.join(', ')})` : '';
          return (
            <span key={`${m.matrix_id}-${m.rel_bp}-${idx}`}>
              {idx > 0 ? ', ' : ''}
              {m.halo_sym ? (
                <a
                  href={entityPath(`gene:${m.halo_sym.toLowerCase()}`)}
                  title={`${m.matrix_id} | score ${(m.score * 100).toFixed(0)}% | ${m.seq} (${m.strand})`}
                >
                  {m.tf}
                </a>
              ) : (
                <span title={`${m.matrix_id} | score ${(m.score * 100).toFixed(0)}% | ${m.seq} (${m.strand})`}>
                  {m.tf}
                </span>
              )}
              {tag}
            </span>
          );
        })}
      </li>
    );
  };

  const renderEpiGuideCard = (eg: EpigeneticGuideDesign) => (
    <div className="dna-guide-box" aria-label={`Epigenetic guide design for ${eg.target_id}`}>
      <div className="dna-guide-head">
        <span className="dna-guide-mode is-be">{eg.modality}</span>
        <span className="dna-guide-meta">
          {eg.pam_class.replace('_', ' ')} ({eg.strand})
        </span>
        <span className="dna-guide-meta">Score {eg.score.toFixed(0)}</span>
        <button
          type="button"
          className="dna-btn dna-btn-sm dna-guide-copy"
          onClick={() =>
            copyGuideSeq(
              `${symbol}\t${eg.target_id}\t${eg.modality}\t${eg.spacer}\t${eg.pam}\t${eg.oligo_fwd}\t${eg.oligo_rev}`,
            )
          }
        >
          {copiedGuide ? 'Copied oligos' : 'Copy BsmBI oligos'}
        </button>
      </div>
      <div className="dna-guide-seq-row">
        <span className="dna-guide-seq-lbl">5&apos;-</span>
        <code className="dna-guide-spacer">{eg.spacer}</code>
        <span className="dna-guide-seq-lbl">-3&apos;</span>
        <code className="dna-guide-pam">{eg.pam}</code>
      </div>
      <div className="dna-guide-metrics">
        <span>Distance to target: <strong>{eg.dist_bp} bp</strong></span>
        <span>GC {eg.gc.toFixed(0)}%</span>
        <span>IDT Fwd: <code>{eg.oligo_fwd}</code></span>
        <span>Rev: <code>{eg.oligo_rev}</code></span>
        <a href={ucscBlatHg38Url(eg.spacer, eg.pam)} target="_blank" rel="noreferrer">Check hg38</a>
      </div>
    </div>
  );

  const renderDetailBox = () => {
    if (selectedEnh3d) {
      const distKb = Math.abs(selectedEnh3d.dist_tss) >= 1000
        ? `${(selectedEnh3d.dist_tss / 1000).toFixed(1)} kb`
        : `${selectedEnh3d.dist_tss} bp`;
      const isClean1Org = selectedEnh3d.spec === 'organ_specific_clean';
      const matchedCcre = selectedEnh3d.ccre
        .map((acc) => allCcres.find((c) => c.acc === acc))
        .find((x): x is DnaRegulatoryCcre => Boolean(x)) ?? null;
      const matchedEpi = selectedEnh3d.ccre
        .map((acc) => epiByTarget.get(acc))
        .find((x): x is EpigeneticGuideDesign => Boolean(x)) ?? null;
      const orgGuide = selectedEnh3d.guide ?? null;
      const matchedCrispri = allCrispri.filter(
        (h) =>
          h.re2g.includes(selectedEnh3d.id) ||
          (h.start - 250 <= selectedEnh3d.end && selectedEnh3d.start <= h.end + 250),
      );
      const posCrispriHit = matchedCrispri.find((h) => h.reg || h.sig) ?? matchedCrispri[0] ?? null;
      return (
        <div className="dna-site-detail">
          <div className="dna-site-detail-head">
            <strong style={{ color: isClean1Org ? '#15803d' : selectedEnh3d.byst_ess.length > 0 ? '#b45309' : '#334155' }}>
              3D Enhancer {selectedEnh3d.id}
            </strong>
            <span className="dna-site-mono">
              {selectedEnh3d.dist_tss >= 0 ? `+${distKb}` : distKb} from TSS
            </span>
            {allEnhancers3d.length > 1 && (
              <select
                aria-label="Select mapped 3D enhancer"
                value={selectedEnh3d.id}
                onChange={(e) => {
                  const next = allEnhancers3d.find((x) => x.id === e.target.value);
                  if (next) setSelectedEnh3d(next);
                }}
                style={{ marginLeft: 'auto', fontSize: '.78rem', padding: '2px 6px' }}
              >
                {allEnhancers3d.map((e) => (
                  <option key={e.id} value={e.id}>
                    {e.organs.join('/')} ({e.dist_tss >= 0 ? '+' : ''}{(e.dist_tss / 1000).toFixed(1)} kb{e.spec === 'organ_specific_clean' ? ', clean' : ''})
                  </option>
                ))}
              </select>
            )}
          </div>
          <ul className="dna-site-facts">
            <li>
              <strong>Active human organs ({selectedEnh3d.organs.length}/7):</strong>{' '}
              {selectedEnh3d.organs.join(', ')}
              {isClean1Org ? ' (clean single-organ tissue-selective enhancer)' : ''}
            </li>
            <li>
              <strong>ENCODE4 rE2G 3D loop:</strong> Score {selectedEnh3d.score.toFixed(2)} | ABC {selectedEnh3d.abc.toFixed(3)} | 3D Hi-C contact {selectedEnh3d.contact.toFixed(4)} ({selectedEnh3d.cls})
            </li>
            <li>
              <strong>3D bystander gene audit:</strong>{' '}
              {selectedEnh3d.byst_n === 0 ? (
                <span style={{ color: '#15803d', fontWeight: 600 }}>Clear (0 other human genes looped by this enhancer)</span>
              ) : (
                <span>
                  Also loops to {selectedEnh3d.byst_n} gene{selectedEnh3d.byst_n === 1 ? '' : 's'}: {selectedEnh3d.byst.join(', ')}
                  {selectedEnh3d.byst_ess.length > 0 && (
                    <strong style={{ color: '#b45309' }}> (essential/cancer bystander: {selectedEnh3d.byst_ess.join(', ')})</strong>
                  )}
                </span>
              )}
            </li>
            {orgGuide && orgGuide.tfs.length > 0 && (
              <li>
                <strong>Bound aging TFs (JASPAR 2024):</strong> {orgGuide.tfs.join(', ')}
              </li>
            )}
            {posCrispriHit && (
              <li>
                <strong>Wet-lab CRISPRi benchmark (ENCODE4):</strong>{' '}
                <span style={{ color: posCrispriHit.reg || posCrispriHit.sig ? '#15803d' : '#475569', fontWeight: posCrispriHit.reg || posCrispriHit.sig ? 600 : 400 }}>
                  {posCrispriHit.reg || posCrispriHit.sig ? 'Validated hit' : 'Tested (non-significant)'}:{' '}
                  {posCrispriHit.eff != null ? `${posCrispriHit.eff > 0 ? '+' : ''}${posCrispriHit.eff}% expression` : 'measured'} in {posCrispriHit.cell} ({posCrispriHit.ref}{posCrispriHit.padj ? `, p_adj=${posCrispriHit.padj}` : ''})
                </span>
              </li>
            )}
            {matchedCcre && (
              <li>
                <strong>Overlapping ENCODE cCRE:</strong>{' '}
                <button
                  type="button"
                  className="dna-inline-btn"
                  onClick={() => {
                    setSelectedEnh3d(null);
                    setSelectedCcre(matchedCcre);
                  }}
                >
                  {matchedCcre.acc} ({CCRE_META[matchedCcre.cls]?.full ?? matchedCcre.cls})
                </button>
              </li>
            )}
          </ul>
          {orgGuide ? (
            <div className="dna-guide-box" aria-label={`Organ-selective 3D enhancer guide for ${selectedEnh3d.id}`}>
              <div className="dna-guide-head">
                <span className="dna-guide-mode is-be">
                  {`${orgGuide.organ[0].toUpperCase()}${orgGuide.organ.slice(1)}-selective CRISPRi/a/off`}
                </span>
                <span className="dna-guide-meta">
                  {orgGuide.pam_class.replace('_', ' ')} ({orgGuide.strand})
                </span>
                <span className="dna-guide-meta">Score {orgGuide.score.toFixed(0)}</span>
                <button
                  type="button"
                  className="dna-btn dna-btn-sm dna-guide-copy"
                  onClick={() =>
                    copyGuideSeq(
                      `${symbol}\t${selectedEnh3d.id}\t${orgGuide.organ}_3d_enhancer\t${orgGuide.spacer}\t${orgGuide.pam}\t${orgGuide.oligo_fwd}\t${orgGuide.oligo_rev}`,
                    )
                  }
                >
                  {copiedGuide ? 'Copied oligos' : 'Copy BsmBI oligos'}
                </button>
              </div>
              <div className="dna-guide-seq-row">
                <span className="dna-guide-seq-lbl">5&apos;-</span>
                <code className="dna-guide-spacer">{orgGuide.spacer}</code>
                <span className="dna-guide-seq-lbl">-3&apos;</span>
                <code className="dna-guide-pam">{orgGuide.pam}</code>
              </div>
              <div className="dna-guide-metrics">
                <span className={orgGuide.seed_clean ? 'dna-byst-clean' : 'dna-byst-warn'}>
                  {orgGuide.seed_clean ? 'Clean 12-nt seed' : 'Check 12-nt seed'}
                </span>
                <span>GC {orgGuide.gc.toFixed(0)}%</span>
                <span>IDT Fwd: <code>{orgGuide.oligo_fwd}</code></span>
                <span>Rev: <code>{orgGuide.oligo_rev}</code></span>
                <a href={ucscBlatHg38Url(orgGuide.spacer, orgGuide.pam)} target="_blank" rel="noreferrer">Check hg38</a>
              </div>
            </div>
          ) : (
            matchedEpi && renderEpiGuideCard(matchedEpi)
          )}
        </div>
      );
    }
    if (selectedCcre) {
      const cm = CCRE_META[selectedCcre.cls] ?? { short: selectedCcre.cls, full: selectedCcre.cls, color: '#64748b' };
      const distKb = Math.abs(selectedCcre.rel_tss) >= 1000
        ? `${(selectedCcre.rel_tss / 1000).toFixed(1)} kb`
        : `${selectedCcre.rel_tss} bp`;
      const ccreGuide = epiByTarget.get(selectedCcre.acc) ?? null;
      const ccre3d = allEnhancers3d.find(
        (e) => e.ccre.includes(selectedCcre.acc) || (selectedCcre.start <= e.end && selectedCcre.end >= e.start),
      ) ?? null;
      return (
        <div className="dna-site-detail">
          <div className="dna-site-detail-head">
            <strong style={{ color: cm.color }}>{selectedCcre.acc}</strong>
            <span className="dna-site-mono">
              chr{locus.chromosome}:{selectedCcre.start.toLocaleString('en-US')}-{selectedCcre.end.toLocaleString('en-US')}
            </span>
            <span className="dna-site-mono">{(selectedCcre.end - selectedCcre.start + 1).toLocaleString('en-US')} bp</span>
          </div>
          <ul className="dna-site-facts">
            <li>
              <strong>Regulatory class:</strong> {cm.full}
              {selectedCcre.ctcf ? ' (CTCF-bound)' : ''} | {selectedCcre.rel_tss >= 0 ? `+${distKb}` : distKb} from TSS
            </li>
            <li>
              <strong>Source:</strong> ENCODE SCREEN V3 (Moore et al., Nature 2020, CC BY 4.0){' '}
              <a
                href={`https://screen.encodeproject.org/search/?q=${encodeURIComponent(selectedCcre.acc)}&assembly=GRCh38`}
                target="_blank"
                rel="noreferrer"
              >
                ENCODE record
              </a>
            </li>
            {selectedCcre.ov.length > 0 && (
              <li><strong>Overlapping HALO markers:</strong> {selectedCcre.ov.join(', ')}</li>
            )}
            {ccre3d && (
              <li>
                <strong>3D organ wiring (ENCODE-rE2G):</strong>{' '}
                <button
                  type="button"
                  className="dna-inline-btn"
                  onClick={() => {
                    setSelectedCcre(null);
                    setSelectedEnh3d(ccre3d);
                  }}
                >
                  {ccre3d.organs.join(', ')} ({ccre3d.byst_n === 0 ? '0 bystanders' : `${ccre3d.byst_n} bystanders`}, rE2G {ccre3d.score.toFixed(2)})
                </button>
              </li>
            )}
            {renderMotifItem(tfByTarget.get(selectedCcre.acc))}
          </ul>
          {ccreGuide && renderEpiGuideCard(ccreGuide)}
        </div>
      );
    }
    if (selectedExon) {
      return (
        <div className="dna-site-detail">
          <div className="dna-site-detail-head">
            <strong>Exon {selectedExon.exonNumber} of {locus.exon_count}</strong>
            <span className="dna-site-mono">
              chr{locus.chromosome}:{selectedExon.start.toLocaleString('en-US')}-{selectedExon.end.toLocaleString('en-US')}
            </span>
            <span className="dna-site-mono">{selectedExon.lengthBp.toLocaleString('en-US')} bp</span>
          </div>
          <ul className="dna-site-facts">
            <li><strong>Feature:</strong> {selectedExon.kind} ({locus.transcript_id})</li>
            <li><strong>Strand:</strong> {locus.strand === '+' ? "Forward (+) 5' -> 3'" : "Reverse (-) 3' <- 5'"}</li>
          </ul>
        </div>
      );
    }
    if (!activeSite) return null;
    const g = activeSite.guide;
    const epiSiteGuide = activeSite.type === 'aging_cpg' ? epiByTarget.get(activeSite.id) ?? null : null;
    const isBe = g && (g.mode.startsWith('ABE_') || g.mode.startsWith('CBE_'));
    const isPe = g && g.mode === 'PE_NGG';
    return (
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
          {activeOverlappingCcre && (
            <li>
              <strong>Regulatory overlap:</strong>{' '}
              <button
                type="button"
                className="dna-inline-btn"
                onClick={() => setSelectedCcre(activeOverlappingCcre)}
              >
                {activeOverlappingCcre.acc} ({(CCRE_META[activeOverlappingCcre.cls]?.full ?? activeOverlappingCcre.cls)})
              </button>
            </li>
          )}
          {renderMotifItem(
            activeSite.type === 'aging_cpg'
              ? tfByTarget.get(activeSite.id)
              : activeOverlappingCcre
                ? tfByTarget.get(activeOverlappingCcre.acc)
                : undefined,
          )}
        </ul>

        {g && (
          <div className="dna-guide-box" aria-label="GRCh38 base or prime editor guide design">
            <div className="dna-guide-head">
              <span className={`dna-guide-mode ${isBe ? 'is-be' : isPe ? 'is-pe' : 'is-none'}`}>
                {g.mode === 'no_canonical_pam' ? 'No canonical PAM' : `${g.mode.split('_')[0]} | ${g.cas}`}
              </span>
              {g.strand && <span className="dna-guide-meta">Strand {g.strand}</span>}
              <span className="dna-guide-meta">
                {g.goal === 'revert_pathogenic' ? 'Revert pathogenic allele' : 'Install longevity allele'}
              </span>
              {g.spacer && (
                <button
                  type="button"
                  className="dna-btn dna-btn-sm dna-guide-copy"
                  onClick={() => copyGuideSeq(`${g.spacer} [${g.pam}]`)}
                >
                  {copiedGuide ? 'Copied' : 'Copy guide'}
                </button>
              )}
            </div>

            {g.spacer ? (
              <>
                <div className="dna-guide-seq-row">
                  <span className="dna-guide-seq-lbl">5&apos;-</span>
                  <code className="dna-guide-spacer" aria-label={`20-nt protospacer ${g.spacer}`}>
                    {g.spacer.split('').map((ch, idx) => {
                      const pos1 = idx + 1;
                      const isTarget = isBe && g.win_pos === pos1;
                      const isBystander = isBe && g.bystander_pos.includes(pos1);
                      return (
                        <span
                          key={pos1}
                          className={isTarget ? 'nt-target' : isBystander ? 'nt-byst' : undefined}
                          title={isTarget ? `Target edit at nt ${pos1}` : isBystander ? `Bystander editable base at nt ${pos1}` : `nt ${pos1}`}
                        >
                          {ch}
                        </span>
                      );
                    })}
                  </code>
                  <span className="dna-guide-seq-lbl">-3&apos;</span>
                  <code className="dna-guide-pam" title="Protospacer adjacent motif (PAM)">{g.pam}</code>
                </div>
                <div className="dna-guide-metrics">
                  {isBe && g.win_pos != null && (
                    <span>Target: <strong>nt {g.win_pos}</strong> (window 4-8)</span>
                  )}
                  {isBe && g.bystanders != null && (
                    <span className={g.bystanders === 0 ? 'dna-byst-clean' : 'dna-byst-warn'}>
                      {g.bystanders === 0
                        ? '0 bystanders (clean window)'
                        : `${g.bystanders} ${g.bystanders === 1 ? 'bystander' : 'bystanders'} (nt ${g.bystander_pos.join(', ')})`}
                    </span>
                  )}
                  {isPe && g.pe_nick != null && (
                    <span>Nick-to-edit: <strong>{g.pe_nick} bp</strong></span>
                  )}
                  {g.gc != null && <span>GC {g.gc.toFixed(0)}%</span>}
                  {g.n_guides > 1 && <span>{g.n_guides} candidate guides</span>}
                  {g.poly_t && <span className="dna-byst-warn">Contains TTTT (Pol III stop)</span>}
                  {g.ctx && g.ctx.length >= 26 && (
                    <a
                      href={sitePath(
                        `enrich/?tool=guide&seq=${encodeURIComponent(g.ctx)}&target=${Math.ceil(g.ctx.length / 2)}&mode=${g.mode.startsWith('ABE_') ? 'base_abe' : g.mode.startsWith('CBE_') ? 'base_cbe' : 'prime'}`,
                      )}
                    >
                      Customize in Live Guide
                    </a>
                  )}
                  <a href={ucscBlatHg38Url(g.spacer, g.pam)} target="_blank" rel="noreferrer">
                    Check hg38
                  </a>
                </div>
              </>
            ) : (
              <p className="dna-guide-empty">
                No SpCas9 NGG or SpCas9-NG PAM places this variant in the core editing window; consider near-PAMless SpRY or HDR.
              </p>
            )}
          </div>
        )}
        {epiSiteGuide && renderEpiGuideCard(epiSiteGuide)}
      </div>
    );
  };

  const renderControls = (isModal: boolean) => (
    <div className="dna-locus-toolbar">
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
        {allCcres.length > 0 && (
          <button
            type="button"
            aria-pressed={showCcres}
            onClick={() => setShowCcres((v) => !v)}
            title="Toggle ENCODE SCREEN V3 GRCh38 promoters, enhancers, and CTCF insulators"
          >
            cCREs ({allCcres.length})
          </button>
        )}
        {allEnhancers3d.length > 0 && (
          <button
            type="button"
            aria-pressed={showLoops}
            onClick={() => {
              if (!showLoops) setShowLoops(true);
              setSelectedExon(null);
              setSelectedCcre(null);
              setSelectedEnh3d((prev) => (prev ? null : allEnhancers3d[0]));
            }}
            title="Inspect ENCODE4 rE2G 3D organ-specific enhancer-to-TSS loops and bystander gene collisions"
          >
            3D loops ({allEnhancers3d.length})
          </button>
        )}
        {flankingCount > 0 && (
          <button
            type="button"
            aria-pressed={includeFlanking}
            onClick={() => setIncludeFlanking((v) => !v)}
            title="Zoom out coordinate axis to show flanking variants within +-50 kb at their exact GRCh38 positions"
          >
            {includeFlanking ? 'Canonical only' : `+${flankingCount} flanking`}
          </button>
        )}
      </div>

      <div className="dna-locus-zoom" role="group" aria-label="Gene map zoom and view controls">
        <button type="button" className="dna-btn dna-btn-sm" onClick={() => zoomAt(2)} title="Zoom in 2x" aria-label="Zoom in">
          +
        </button>
        <button type="button" className="dna-btn dna-btn-sm" onClick={() => zoomAt(0.5)} disabled={zoomFactor <= 1.01} title="Zoom out 2x" aria-label="Zoom out">
          -
        </button>
        {zoomFactor > 1.05 && (
          <button type="button" className="dna-btn dna-btn-sm" onClick={resetZoom}>
            Reset
          </button>
        )}
        <button
          type="button"
          className="dna-btn dna-btn-sm"
          onClick={() => downloadSvg(isModal ? modalSvgRef.current : inlineSvgRef.current, `halo-locus-${symbol.toLowerCase()}.svg`)}
        >
          SVG
        </button>
        {!isModal ? (
          <button type="button" className="dna-btn dna-btn-sm" onClick={() => setExpanded(true)}>
            Expand
          </button>
        ) : (
          <button type="button" className="dna-btn dna-btn-sm dna-btn-primary" onClick={() => setExpanded(false)}>
            Close
          </button>
        )}
      </div>
    </div>
  );

  return (
    <>
      <div className="dna-locus-card" aria-label={`GRCh38 locus track for ${symbol}`}>
        <div className="dna-locus-head">
          <div>
            <strong>GRCh38 Gene-Locus Map</strong>
            <span className="dna-sub-meta">
              {locus.transcript_id}
              {ensemblTranscript ? ` / ${ensemblTranscript}` : ''} | {locus.exon_count} exon{locus.exon_count === 1 ? '' : 's'} ({fmtSpan(baseBounds.txSpan)})
            </span>
          </div>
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
            {allCcres.length > 0 ? <> | <strong>ENCODE cCREs:</strong> {allCcres.length}</> : null}
            {allEpiGuides.length > 0 ? <> | <strong>Epigenetic guides:</strong> {allEpiGuides.length}</> : null}
            {allTfMotifs.length > 0 ? <> | <strong>JASPAR TF motifs:</strong> {allTfMotifs.length}</> : null}
            {allEnhancers3d.length > 0 ? (
              <>
                {' | '}
                <strong>3D enhancers:</strong> {allEnhancers3d.length}
                {cleanOrganEnhCount > 0 ? ` (${cleanOrganEnhCount} single-organ clean)` : ''}
              </>
            ) : null}
            {allCausalCpgs.length > 0 ? (
              <>
                {' | '}
                <strong>Ying 2024 causal CpGs:</strong>{' '}
                {damageCpgCount > 0 ? `${damageCpgCount} DamAge` : ''}
                {damageCpgCount > 0 && adaptCpgCount > 0 ? ', ' : ''}
                {adaptCpgCount > 0 ? `${adaptCpgCount} AdaptAge` : ''}
                {damageCpgCount === 0 && adaptCpgCount === 0 ? `${allCausalCpgs.length} CausAge` : ''}
              </>
            ) : null}
            {posCrispri.length > 0 ? (
              <>
                {' | '}
                <strong>Wet-lab CRISPRi enhancers:</strong> {posCrispri.length} validated
              </>
            ) : null}
            {allSplicing.length > 0 ? (
              <>
                {' | '}
                <strong>Aging splicing:</strong> {allSplicing.length} event{allSplicing.length === 1 ? '' : 's'}
              </>
            ) : null}
          </span>
        </div>

        {renderControls(false)}
        {renderTrackSvg(false)}
        {renderDetailBox()}

        {allCausalCpgs.length > 0 && (
          <details style={{ marginTop: 10, borderTop: '1px solid #e2e8f0', paddingTop: 8 }}>
            <summary style={{ cursor: 'pointer', fontSize: '.82rem', fontWeight: 600, color: '#334155' }}>
              Ying 2024 EWMR causal CpGs ({allCausalCpgs.length}: {damageCpgCount} DamAge, {adaptCpgCount} AdaptAge)
            </summary>
            <ul className="dna-site-facts" style={{ marginTop: 6 }}>
              {allCausalCpgs.map((c) => (
                <li key={c.probe}>
                  <strong>{c.probe}</strong>{' '}
                  <span style={{ color: c.dam != null ? '#b91c1c' : c.adapt != null ? '#15803d' : '#475569', fontWeight: 600 }}>
                    {c.dam != null ? `DamAge (${c.dam >= 0 ? '+' : ''}${c.dam})` : c.adapt != null ? `AdaptAge (${c.adapt >= 0 ? '+' : ''}${c.adapt})` : `CausAge (${c.caus ?? 0})`}
                  </span>
                  {' | '}
                  {c.dir}
                  {c.spacer && (
                    <>
                      {' | '}
                      <code>{c.spacer}</code> <code style={{ color: '#0369a1' }}>{c.pam}</code>{' '}
                      <button
                        type="button"
                        className="dna-inline-btn"
                        onClick={() => copyGuideSeq(`${symbol}\t${c.probe}\tDamAge\t${c.spacer}\t${c.pam}\t${c.oligo_fwd}\t${c.oligo_rev}`)}
                      >
                        {copiedGuide ? 'Copied' : 'Copy BsmBI oligos'}
                      </button>
                      {' | '}
                      <a href={ucscBlatHg38Url(c.spacer, c.pam)} target="_blank" rel="noreferrer">Check hg38</a>
                    </>
                  )}
                </li>
              ))}
            </ul>
          </details>
        )}

        {posCrispri.length > 0 && (
          <details style={{ marginTop: 10, borderTop: '1px solid #e2e8f0', paddingTop: 8 }}>
            <summary style={{ cursor: 'pointer', fontSize: '.82rem', fontWeight: 600, color: '#166534' }}>
              ENCODE4 wet-lab CRISPRi validated enhancers ({posCrispri.length} positive of {allCrispri.length} shown)
            </summary>
            <ul className="dna-site-facts" style={{ marginTop: 6 }}>
              {posCrispri.map((h, i) => (
                <li key={`${h.start}-${h.end}-${h.cell}-${i}`}>
                  <strong>chr{locus.chromosome}:{h.start.toLocaleString('en-US')}-{h.end.toLocaleString('en-US')}</strong>{' '}
                  <span style={{ color: '#15803d', fontWeight: 600 }}>
                    {h.eff != null ? `${h.eff > 0 ? '+' : ''}${h.eff}% expression` : 'significant'}
                  </span>
                  {' | '}{h.cell} ({h.ref}{h.padj ? `, p_adj=${h.padj}` : ''})
                  {h.re2g.length > 0 ? ` | Matches 3D loop ${h.re2g[0]}` : ''}
                </li>
              ))}
            </ul>
          </details>
        )}

        {allSplicing.length > 0 && (
          <details style={{ marginTop: 10, borderTop: '1px solid #e2e8f0', paddingTop: 8 }}>
            <summary style={{ cursor: 'pointer', fontSize: '.82rem', fontWeight: 600, color: '#334155' }}>
              GTEx v8 human age-altered alternative splicing ({allSplicing.length} event{allSplicing.length === 1 ? '' : 's'}, Garcia-Perez 2023)
            </summary>
            <ul className="dna-site-facts" style={{ marginTop: 6 }}>
              {allSplicing.slice(0, 8).map((sp) => (
                <li key={sp.ev}>
                  <strong>{sp.label} ({sp.type})</strong>{' '}
                  <span className="dna-site-mono">chr{locus.chromosome}:{sp.start.toLocaleString('en-US')}-{sp.end.toLocaleString('en-US')}</span>
                  {' | '}
                  {sp.n_ds} age-altered tissue{sp.n_ds === 1 ? '' : 's'} (of {sp.n_as} alternatively spliced):{' '}
                  {sp.dir === 'spliced_in_with_age'
                    ? 'spliced in with age'
                    : sp.dir === 'spliced_out_with_age'
                      ? 'spliced out with age'
                      : `${sp.n_in} spliced in, ${sp.n_out} spliced out`}
                </li>
              ))}
            </ul>
          </details>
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

      {expanded && (
        <div
          className="dna-modal-backdrop"
          role="dialog"
          aria-modal="true"
          aria-label={`${symbol} fullscreen GRCh38 gene-locus map`}
          onClick={(e) => {
            if (e.target === e.currentTarget) setExpanded(false);
          }}
        >
          <div className="dna-modal-panel">
            <div className="dna-modal-head">
              <div>
                <h2>{symbol} GRCh38 Gene-Locus Explorer</h2>
                <p className="dna-locus" style={{ margin: 0 }}>
                  chr{locus.chromosome}:{locus.tx_start.toLocaleString('en-US')}-{locus.tx_end.toLocaleString('en-US')} ({locus.strand}) | {locus.transcript_id}
                  {ensemblTranscript ? ` / ${ensemblTranscript}` : ''} | {locus.exon_count} exons ({fmtSpan(baseBounds.txSpan)}) | Scroll to zoom, drag to pan, click any exon or marker
                </p>
              </div>
            </div>

            {renderControls(true)}
            {renderTrackSvg(true)}
            {renderDetailBox()}

            {filteredSites.length > 0 && (
              <div className="dna-modal-table-wrap">
                <table className="dna-table" aria-label={`${symbol} plotted genomic markers`}>
                  <thead>
                    <tr>
                      <th>Marker</th>
                      <th>GRCh38 position</th>
                      <th>Allele / label</th>
                      <th>Region</th>
                      <th>Molecular class</th>
                      <th>GRCh38 Guide / PAM</th>
                      <th>Detail</th>
                      <th>View</th>
                    </tr>
                  </thead>
                  <tbody>
                    {filteredSites.map((s, idx) => {
                      const k = `${s.id}:${s.pos}`;
                      const isSel = !selectedExon && !selectedCcre && activeSite != null && k === `${activeSite.id}:${activeSite.pos}`;
                      const meta = EDIT_META[s.edit_class];
                      const sg = s.guide;
                      const guideCell = sg && sg.spacer
                        ? (sg.mode.startsWith('ABE_') || sg.mode.startsWith('CBE_')
                            ? `${sg.mode.split('_')[0]} (${sg.pam}, ${sg.bystanders ?? 0} byst.)`
                            : `PE (${sg.pam}, ${sg.pe_nick} bp)`)
                        : '-';
                      return (
                        <tr
                          key={`${k}-${idx}`}
                          className={`is-row-clickable${isSel ? ' is-selected' : ''}`}
                          onClick={() => {
                            setSelectedExon(null);
                            setSelectedCcre(null);
                            setSelectedKey(k);
                          }}
                        >
                          <td>
                            <strong>{s.id}</strong>
                            {s.rsid && s.rsid !== s.id && <span className="dna-sub-meta">{s.rsid}</span>}
                          </td>
                          <td className="dna-site-mono">chr{locus.chromosome}:{s.pos.toLocaleString('en-US')}</td>
                          <td>
                            {s.label}
                            {s.ref && s.alt && <span className="dna-sub-meta">{s.ref}&gt;{s.alt}</span>}
                          </td>
                          <td>{REGION_LABELS[s.region]}</td>
                          <td>
                            <span style={{ color: meta.color, fontWeight: 600 }}>{meta.short}</span>
                          </td>
                          <td className="dna-site-mono">{guideCell}</td>
                          <td>{s.detail}</td>
                          <td>
                            <button
                              type="button"
                              className="dna-btn dna-btn-sm"
                              onClick={(e) => {
                                e.stopPropagation();
                                zoomToSite(s);
                              }}
                            >
                              Zoom
                            </button>
                          </td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              </div>
            )}
          </div>
        </div>
      )}
    </>
  );
}
