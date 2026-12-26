/**
 * Browser-local Human Aging VCF & Variant Analyzer (GRCh38).
 * Runs 100% client-side with zero server upload of genomic data.
 */
import { YING_CAUSAL_CLOCKS, type YingClockProbeTuple } from '../data/yingCausalClocks';
import type { CrossSourceIndex, DnaGuideDesign, DnaLocusSite, DnaRegulatoryCcre, EpigeneticGuideDesign, GeneDnaLocus, GeneProfile } from './api';

export interface ParsedVariant {
  lineNo: number;
  chrom: string;
  pos: number | null;
  ref: string;
  alt: string;
  rsid: string;
  cpgId: string;
  beta: number | null;
  rawId: string;
}

export interface CausalClockHitInfo {
  causalClass: 'damage' | 'adapt' | 'causage' | 'mixed';
  damageCoef: number | null;
  adaptCoef: number | null;
  causageCoef: number | null;
  guidance: string;
}

export interface CausalClockSummary {
  damageMatched: number;
  damageTotal: number;
  adaptMatched: number;
  adaptTotal: number;
  causageMatched: number;
  causageTotal: number;
  hasBetaValues: boolean;
  damageFullYears: number | null;
  adaptFullYears: number | null;
  causageFullYears: number | null;
  damagePartialSum: number | null;
  adaptPartialSum: number | null;
}

export interface AnalyzedVariantHit {
  input: ParsedVariant;
  symbol: string;
  geneId: string;
  regime: string;
  regimeLabel: string;
  matchKind: 'exact_clinvar' | 'exact_longevity' | 'exact_cpg' | 'causal_clock_cpg' | 'encode_ccre' | 'coding_exon' | 'gene_locus';
  regionLabel: string;
  matchedSite: DnaLocusSite | null;
  matchedCcre: DnaRegulatoryCcre | null;
  guide: DnaGuideDesign | null;
  epiGuide: EpigeneticGuideDesign | null;
  causalClock?: CausalClockHitInfo | null;
  loeuf: number | null;
  scOrgans: string[];
  somaticTissues: string[];
  saspRisk: string;
  summary: string;
}

export interface VcfAnalysisReport {
  totalParsed: number;
  matchedCount: number;
  unmatchedCount: number;
  uniqueGenes: number;
  clinvarMatches: number;
  longevityMatches: number;
  cpgMatches: number;
  damageCpgHits: number;
  adaptCpgHits: number;
  ccreOverlaps: number;
  somaticDriverHits: number;
  safeEditableHits: number;
  guideReadyHits: number;
  clockSummary: CausalClockSummary | null;
  hits: AnalyzedVariantHit[];
  unmatchedSample: string[];
}

export const DEMO_VCF_CITATION = {
  title: 'GRCh38 Aging, Progeroid, Longevity & Somatic Benchmark Panel (8 variants)',
  citation:
    'Constructed from public GRCh38 coordinates in NCBI ClinVar (Landrum et al., Nucleic Acids Res. 2020), HAGR LongevityMap (Budovsky et al., Trends Genet. 2013), ENCODE SCREEN V3 (Moore et al., Nature 2020), and UK Biobank CHIP / Normal Somatic Clones (Kar et al., Nat. Genet. 2022; Lawson et al., Nature 2025).',
  vcf: `##fileformat=VCFv4.2
##reference=GRCh38
##INFO=<ID=NOTE,Number=1,Type=String,Description="Public benchmark source">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t156138708\tClinVar:14500\tC\tT\t.\tPASS\tNOTE=LMNA_c.1824C>T_HGPS_progeria
chr19\t44908684\trs429358\tT\tC\t.\tPASS\tNOTE=APOE_e4_longevity_and_AD_pELS
chr19\t44908822\trs7412\tC\tT\t.\tPASS\tNOTE=APOE_e2_protective_pELS
chr6\t36685820\trs1059234\tC\tT\t.\tPASS\tNOTE=CDKN1A_longevity_dELS_enhancer
chr6\t108587315\trs2802292\tG\tT\t.\tPASS\tNOTE=FOXO3_longevity_dELS_enhancer
chr17\t7674230\tClinVar:12374\tC\tT\t.\tPASS\tNOTE=TP53_c.733G>A_somatic_and_germline
chr8\t31083892\tClinVar:430479\tA\tG\t.\tPASS\tNOTE=WRN_Werner_syndrome_splice
chr11\t74006029\trs11235972\tG\tA\t.\tPASS\tNOTE=UCP3_longevity_dELS_clean_CBE`,
};

export const DEMO_CPG_CITATION = {
  title: 'Human Aging, Mortality & EWMR Causal (DamAge vs. AdaptAge) CpG Benchmark (10 probes)',
  citation:
    'GRCh38-mapped human CpGs from Generation Scotland N=18,413 (Bernabeu et al., Genome Med. 2023), pan-tissue clock (Horvath, Genome Biol. 2013), and EWMR causal DamAge/AdaptAge clocks (Ying et al., Nature Aging 2024, doi:10.1038/s43587-023-00557-0; biolearn BSD-3-Clause), paired with HALO GRCh38 dCas9-TET1 and CRISPRoff guides.',
  text: `probe_id\tbeta\tnote
cg07491249\t0.72\tFOXO3_mortality_ewas_cpg
cg06836772\t0.64\tPRKAA2_promoter_clock_cpg
cg17718488\t0.28\tLMNA_promoter_aging_cpg
cg08848814\t0.69\tIGF1R_aging_cpg
cg03164379\t0.74\tSTAT3_aging_cpg
cg13989999\t0.58\tBCL2L1_promoter_aging_cpg
cg01146808\t0.19\tATG5_Ying_DamAge_causal_hypo
cg00645579\t0.81\tIRF7_Ying_DamAge_causal_hyper
cg02131130\t0.55\tATG7_Ying_AdaptAge_protective
cg03686455\t0.68\tMAD1L1_Ying_AdaptAge_protective`,
};

function normChrom(raw: string): string {
  const c = raw.trim().replace(/^chr/i, '').toUpperCase();
  return c === 'M' ? 'MT' : c;
}

export function parseVariantInput(rawText: string): ParsedVariant[] {
  const out: ParsedVariant[] = [];
  const lines = rawText.split(/\r?\n/);
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i].trim();
    if (!line || line.startsWith('#')) continue;

    // 0. Illumina CpG probe ID (standalone or probe_id + optional methylation beta value 0..1)
    const cpgMatch = line.match(/^((?:cg\d{8}|ch\.[\w.]+))(?:[\t,\s]+(.*))?$/i);
    if (cpgMatch) {
      const cpgId = cpgMatch[1].toLowerCase();
      let beta: number | null = null;
      if (cpgMatch[2]) {
        const firstTok = cpgMatch[2].trim().split(/[\t,\s]+/)[0];
        if (firstTok && /^-?\d+(?:\.\d+)?$/.test(firstTok)) {
          const v = Number(firstTok);
          if (Number.isFinite(v) && v >= 0 && v <= 1) beta = v;
        }
      }
      out.push({ lineNo: i + 1, chrom: '', pos: null, ref: '', alt: '', rsid: '', cpgId, beta, rawId: cpgMatch[1] });
      continue;
    }

    // 1. Standalone rsID (e.g. rs429358)
    if (/^rs\d+$/i.test(line)) {
      out.push({ lineNo: i + 1, chrom: '', pos: null, ref: '', alt: '', rsid: line.toLowerCase(), cpgId: '', beta: null, rawId: line });
      continue;
    }

    // 2. Colon coordinate format: chr1:156138708 C>T or 1:156138708:C:T
    const colonMatch = line.match(/^(?:chr)?([0-9XYMT]+):(\d+)(?:[\s:]+([ACGTN]+)(?:>|\/|:|\s+)([ACGTN,]+))?/i);
    if (colonMatch) {
      const chrom = normChrom(colonMatch[1]);
      const pos = Number(colonMatch[2]);
      const ref = (colonMatch[3] ?? '').toUpperCase();
      const alts = (colonMatch[4] ?? '').toUpperCase().split(',').filter(Boolean);
      if (alts.length === 0) {
        out.push({ lineNo: i + 1, chrom, pos, ref, alt: '', rsid: '', cpgId: '', beta: null, rawId: `${chrom}:${pos}` });
      } else {
        for (const alt of alts) {
          out.push({ lineNo: i + 1, chrom, pos, ref, alt, rsid: '', cpgId: '', beta: null, rawId: `${chrom}:${pos}:${ref}>${alt}` });
        }
      }
      continue;
    }

    // 3. Standard VCF or TSV/CSV columns: CHROM POS [ID] REF ALT
    const cols = line.includes('\t') ? line.split('\t') : line.split(/[\s,]+/);
    if (cols.length >= 2 && /^(?:chr)?(?:[1-9]|1\d|2[0-2]|X|Y|M|MT)$/i.test(cols[0]) && /^\d+$/.test(cols[1])) {
      const chrom = normChrom(cols[0]);
      const pos = Number(cols[1]);
      let idCol = '';
      let ref = '';
      let altRaw = '';
      if (cols.length >= 5) {
        idCol = cols[2] === '.' ? '' : cols[2];
        ref = cols[3].toUpperCase();
        altRaw = cols[4].toUpperCase();
      } else if (cols.length >= 4) {
        ref = cols[2].toUpperCase();
        altRaw = cols[3].toUpperCase();
      }
      const rsid = /^rs\d+$/i.test(idCol) ? idCol.toLowerCase() : '';
      const cpgId = /^cg\d{8}$/i.test(idCol) ? idCol.toLowerCase() : '';
      const alts = altRaw && altRaw !== '.' ? altRaw.split(',').filter(Boolean) : [''];
      for (const alt of alts) {
        out.push({
          lineNo: i + 1,
          chrom,
          pos,
          ref: ref === '.' ? '' : ref,
          alt,
          rsid,
          cpgId,
          beta: null,
          rawId: idCol || (ref && alt ? `${chrom}:${pos}:${ref}>${alt}` : `${chrom}:${pos}`),
        });
      }
    }
  }
  return out;
}

const REGIME_LABELS: Record<string, string> = {
  locked_clonal: 'Locked clonal / oncogenic',
  essential_hub: 'Essential / constrained hub',
  safe_editable: 'Safe editable subspace',
  peripheral: 'Peripheral locus',
};

let cachedYingMap: Map<string, YingClockProbeTuple> | null = null;
function getYingClockMap(): Map<string, YingClockProbeTuple> {
  if (!cachedYingMap) {
    cachedYingMap = new Map();
    for (const tup of YING_CAUSAL_CLOCKS.probes) {
      cachedYingMap.set(tup[0].toLowerCase(), tup);
    }
  }
  return cachedYingMap;
}

function bsmbiFromSpacer(spacer: string): { fwd: string; rev: string } {
  const s = spacer.toUpperCase();
  const comp: Record<string, string> = { A: 'T', C: 'G', G: 'C', T: 'A' };
  const rc = s.split('').reverse().map((c) => comp[c] ?? 'N').join('');
  return {
    fwd: s.startsWith('G') ? `CACC${s}` : `CACCG${s}`,
    rev: s.startsWith('G') ? `AAAC${rc}` : `AAAC${rc}C`,
  };
}

export function analyzeVariantsLocal(
  rawText: string,
  cross: CrossSourceIndex,
  loci: Record<string, GeneDnaLocus>,
): VcfAnalysisReport {
  const parsed = parseVariantInput(rawText);
  const yingMap = getYingClockMap();
  const profBySym = new Map<string, GeneProfile>();
  for (const p of Object.values(cross.gene_profiles)) {
    profBySym.set(p.symbol, p);
  }

  let damMatched = 0;
  let adaptMatched = 0;
  let causMatched = 0;
  let damBetaCount = 0;
  let adaptBetaCount = 0;
  let causBetaCount = 0;
  let damBetaSum = 0;
  let adaptBetaSum = 0;
  let causBetaSum = 0;
  const seenClockProbes = new Set<string>();

  // Build fast lookup indices
  const rsidIndex = new Map<string, { sym: string; site: DnaLocusSite }>();
  const cpgIndex = new Map<string, { sym: string; site: DnaLocusSite; epi: EpigeneticGuideDesign | null }>();
  const posIndex = new Map<string, { sym: string; site: DnaLocusSite }[]>();
  const chromGenes = new Map<string, { sym: string; start: number; end: number; loc: GeneDnaLocus }[]>();

  for (const [sym, loc] of Object.entries(loci)) {
    const c = normChrom(loc.chromosome);
    const list = chromGenes.get(c) ?? [];
    list.push({ sym, start: Math.max(1, loc.tx_start - 10_000), end: loc.tx_end + 10_000, loc });
    chromGenes.set(c, list);

    const epiByTarget = new Map<string, EpigeneticGuideDesign>();
    for (const eg of loc.epigenetic_guides ?? []) {
      epiByTarget.set(eg.target_id.toLowerCase(), eg);
    }

    for (const s of loc.sites) {
      if (s.rsid) rsidIndex.set(s.rsid.toLowerCase(), { sym, site: s });
      if (s.type === 'aging_cpg') {
        cpgIndex.set(s.id.toLowerCase(), { sym, site: s, epi: epiByTarget.get(s.id.toLowerCase()) ?? null });
      }
      const pk = `${c}:${s.pos}`;
      const plist = posIndex.get(pk) ?? [];
      plist.push({ sym, site: s });
      posIndex.set(pk, plist);
    }
  }

  const hits: AnalyzedVariantHit[] = [];
  const unmatchedSample: string[] = [];

  for (const v of parsed) {
    let matchedSym = '';
    let matchedSite: DnaLocusSite | null = null;
    let matchedCcre: DnaRegulatoryCcre | null = null;
    let matchedEpi: EpigeneticGuideDesign | null = null;
    let matchKind: AnalyzedVariantHit['matchKind'] = 'gene_locus';
    let regionLabel = 'Gene locus (+-10 kb)';

    // Step 0: exact Illumina CpG probe match (Bernabeu/Horvath + Ying 2024 DamAge/AdaptAge/CausAge)
    let causalClock: CausalClockHitInfo | null = null;
    const yingHit = v.cpgId ? yingMap.get(v.cpgId) ?? null : null;
    if (yingHit) {
      const [probeId, damC, adaptC, causC, yGene, yHaloSym, yChr, yPos, ySp, yPam] = yingHit;
      if (!seenClockProbes.has(probeId)) {
        seenClockProbes.add(probeId);
        if (damC != null) {
          damMatched += 1;
          if (v.beta != null) { damBetaCount += 1; damBetaSum += damC * v.beta; }
        }
        if (adaptC != null) {
          adaptMatched += 1;
          if (v.beta != null) { adaptBetaCount += 1; adaptBetaSum += adaptC * v.beta; }
        }
        if (causC != null) {
          causMatched += 1;
          if (v.beta != null) { causBetaCount += 1; causBetaSum += causC * v.beta; }
        }
      }
      const cClass: CausalClockHitInfo['causalClass'] =
        damC != null && adaptC != null ? 'mixed'
          : damC != null ? 'damage'
            : adaptC != null ? 'adapt'
              : 'causage';
      const guidance =
        cClass === 'damage'
          ? (damC! > 0
              ? `DamAge (+${damC!.toFixed(2)}): causal hypermethylation damage; dCas9-TET1 demethylation reduces DamAge`
              : `DamAge (${damC!.toFixed(2)}): causal hypomethylation damage; CRISPRoff / dCas9-DNMT3A re-methylation reduces DamAge`)
          : cClass === 'adapt'
            ? `AdaptAge (${adaptC! >= 0 ? '+' : ''}${adaptC!.toFixed(2)}): protective adaptive methylation; caution before reversing`
            : `CausAge (${causC! >= 0 ? '+' : ''}${causC!.toFixed(2)}): EWMR causal epigenetic clock site`;
      causalClock = { causalClass: cClass, damageCoef: damC, adaptCoef: adaptC, causageCoef: causC, guidance };

      if (yHaloSym && !matchedSym) {
        matchedSym = yHaloSym;
        matchKind = 'causal_clock_cpg';
        regionLabel = `GRCh38 chr${yChr}:${yPos.toLocaleString('en-US')} (Ying 2024)`;
        if (ySp && yPam) {
          const ol = bsmbiFromSpacer(ySp);
          matchedEpi = {
            target_id: probeId,
            target_kind: 'causal_damage_cpg',
            element_class: 'Ying 2024 DamAge CpG',
            center_bp: yPos,
            modality: damC != null && damC > 0 ? 'dCas9-TET1 demethylate' : 'CRISPRoff / dCas9-DNMT3A',
            goal: 'reverse_damage_cpg',
            pam_class: yPam.slice(1) === 'GG' ? 'SpCas9_NGG' : 'SpCas9_NG',
            strand: '+',
            spacer: ySp,
            pam: yPam,
            cut_pos_bp: yPos,
            dist_bp: 0,
            gc: 50,
            poly_t: ySp.includes('TTTT'),
            score: 85,
            n_guides: 1,
            oligo_fwd: ol.fwd,
            oligo_rev: ol.rev,
            annotation: guidance,
          };
        }
      } else if (!matchedSym && !cpgIndex.has(v.cpgId)) {
        // Non-HALO genome-wide Ying 2024 causal clock CpG: still report cleanly!
        hits.push({
          input: { ...v, chrom: yChr, pos: yPos },
          symbol: yGene || probeId,
          geneId: '',
          regime: 'peripheral',
          regimeLabel: 'Genome-wide clock locus',
          matchKind: 'causal_clock_cpg',
          regionLabel: `GRCh38 chr${yChr}:${yPos.toLocaleString('en-US')} (Ying 2024)`,
          matchedSite: null,
          matchedCcre: null,
          guide: null,
          epiGuide: null,
          causalClock,
          loeuf: null,
          scOrgans: [],
          somaticTissues: [],
          saspRisk: 'Not tested',
          summary: guidance,
        });
        continue;
      }
    }

    if (v.cpgId && cpgIndex.has(v.cpgId)) {
      const hit = cpgIndex.get(v.cpgId)!;
      matchedSym = hit.sym;
      matchedSite = hit.site;
      matchedEpi = hit.epi ?? matchedEpi;
    }

    // Step 1: exact rsID match
    if (!matchedSite && v.rsid && rsidIndex.has(v.rsid)) {
      const hit = rsidIndex.get(v.rsid)!;
      matchedSym = hit.sym;
      matchedSite = hit.site;
    }

    // Step 2: exact GRCh38 coordinate match
    if (!matchedSite && v.chrom && v.pos != null) {
      const plist = posIndex.get(`${v.chrom}:${v.pos}`);
      if (plist && plist.length > 0) {
        const exactAllele = plist.find(
          (x) => (!v.ref || x.site.ref.toUpperCase() === v.ref) && (!v.alt || x.site.alt.toUpperCase() === v.alt),
        );
        const pick = exactAllele ?? plist[0];
        matchedSym = pick.sym;
        matchedSite = pick.site;
      }
    }

    // Step 3: overlapping HALO gene locus / ENCODE cCRE / coding exon
    if (!matchedSym && v.chrom && v.pos != null) {
      const candidates = chromGenes.get(v.chrom) ?? [];
      for (const cand of candidates) {
        if (v.pos >= cand.start && v.pos <= cand.end) {
          matchedSym = cand.sym;
          break;
        }
      }
    }

    if (!matchedSym) {
      if (unmatchedSample.length < 25) unmatchedSample.push(v.rawId || `line ${v.lineNo}`);
      continue;
    }

    const loc = loci[matchedSym];
    const prof = profBySym.get(matchedSym);
    const pos = v.pos ?? matchedSite?.pos ?? null;

    if (loc?.ccres && pos != null) {
      matchedCcre = loc.ccres.find((c) => pos >= c.start && pos <= c.end) ?? null;
    }
    if (!matchedEpi && matchedCcre && loc?.epigenetic_guides) {
      matchedEpi = loc.epigenetic_guides.find((eg) => eg.target_id === matchedCcre!.acc) ?? null;
    }
    if (!matchedEpi && matchedSite?.type === 'aging_cpg' && loc?.epigenetic_guides) {
      matchedEpi = loc.epigenetic_guides.find((eg) => eg.target_id.toLowerCase() === matchedSite!.id.toLowerCase()) ?? null;
    }

    if (matchedSite) {
      if (matchedSite.type === 'clinvar_pathogenic') matchKind = 'exact_clinvar';
      else if (matchedSite.type === 'longevity_variant') matchKind = 'exact_longevity';
      else matchKind = 'exact_cpg';
      regionLabel = matchedSite.region.replaceAll('_', ' ');
    } else if (matchedCcre) {
      matchKind = 'encode_ccre';
      regionLabel = `${matchedCcre.cls} (${matchedCcre.acc})`;
    } else if (loc && pos != null) {
      const inExon = loc.exons.some(([es, ee]) => pos >= es && pos <= ee);
      const inCds = loc.cds_start != null && loc.cds_end != null && pos >= loc.cds_start && pos <= loc.cds_end;
      if (inExon && inCds) {
        matchKind = 'coding_exon';
        regionLabel = 'Coding exon (CDS)';
      } else if (inExon) {
        matchKind = 'coding_exon';
        regionLabel = 'Exon / UTR';
      } else if (Math.abs(pos - loc.tss_bp) <= 2000) {
        regionLabel = 'Promoter (+-2 kb of TSS)';
      } else if (pos >= loc.tx_start && pos <= loc.tx_end) {
        regionLabel = 'Intron';
      }
    }

    const regimeKey = prof?.genomic_regime?.regime ?? 'peripheral';
    const loeuf = prof?.clinical?.gnomad_loeuf ?? null;
    const scOrgans = prof?.sc_organs ?? [];
    const somaticTissues = (prof?.pan_tissue_somatic ?? []).map((x) => x.tissue_label);
    const saspNet = prof?.perturbseq?.senmayo_net_suppression;
    const saspRisk =
      saspNet == null ? 'Not tested' : saspNet > 0 ? 'Suppresses SASP' : saspNet < 0 ? 'Induces SASP rebound' : 'Neutral';

    const notes: string[] = [];
    if (causalClock) {
      notes.push(causalClock.guidance);
    }
    if (matchedSite) {
      notes.push(`${matchedSite.label}${matchedSite.detail ? ': ' + matchedSite.detail : ''}`);
    }
    if (matchedCcre) {
      notes.push(`Inside ENCODE ${matchedCcre.cls} ${matchedCcre.acc} (${matchedCcre.rel_tss >= 0 ? '+' : ''}${matchedCcre.rel_tss} bp to TSS)`);
    }
    if (somaticTissues.length > 0) {
      notes.push(`Somatic clonal driver in ${somaticTissues.length} normal tissue(s)`);
    }
    if (notes.length === 0) {
      notes.push(`Maps to ${matchedSym} ${regionLabel.toLowerCase()}`);
    }

    hits.push({
      input: v,
      symbol: matchedSym,
      geneId: prof?.id ?? '',
      regime: regimeKey,
      regimeLabel: REGIME_LABELS[regimeKey] ?? regimeKey,
      matchKind,
      regionLabel,
      matchedSite,
      matchedCcre,
      guide: matchedSite?.guide ?? null,
      epiGuide: matchedEpi,
      causalClock,
      loeuf,
      scOrgans,
      somaticTissues,
      saspRisk,
      summary: notes.join('; '),
    });
  }

  const orderRank: Record<AnalyzedVariantHit['matchKind'], number> = {
    exact_clinvar: 0,
    exact_longevity: 1,
    exact_cpg: 2,
    causal_clock_cpg: 2,
    encode_ccre: 3,
    coding_exon: 4,
    gene_locus: 5,
  };
  hits.sort((a, b) => orderRank[a.matchKind] - orderRank[b.matchKind] || a.symbol.localeCompare(b.symbol));

  const hasAnyClock = damMatched > 0 || adaptMatched > 0 || causMatched > 0;
  const clockSummary: CausalClockSummary | null = hasAnyClock
    ? {
        damageMatched: damMatched,
        damageTotal: 1089,
        adaptMatched: adaptMatched,
        adaptTotal: 999,
        causageMatched: causMatched,
        causageTotal: 585,
        hasBetaValues: damBetaCount > 0 || adaptBetaCount > 0 || causBetaCount > 0,
        damageFullYears: damBetaCount >= 870 ? Math.round((YING_CAUSAL_CLOCKS.intercepts.damage + damBetaSum) * 10) / 10 : null,
        adaptFullYears: adaptBetaCount >= 800 ? Math.round((YING_CAUSAL_CLOCKS.intercepts.adapt + adaptBetaSum) * 10) / 10 : null,
        causageFullYears: causBetaCount >= 460 ? Math.round((YING_CAUSAL_CLOCKS.intercepts.causage + causBetaSum) * 10) / 10 : null,
        damagePartialSum: damBetaCount > 0 ? Math.round(damBetaSum * 100) / 100 : null,
        adaptPartialSum: adaptBetaCount > 0 ? Math.round(adaptBetaSum * 100) / 100 : null,
      }
    : null;

  return {
    totalParsed: parsed.length,
    matchedCount: hits.length,
    unmatchedCount: parsed.length - hits.length,
    uniqueGenes: new Set(hits.map((h) => h.symbol)).size,
    clinvarMatches: hits.filter((h) => h.matchKind === 'exact_clinvar').length,
    longevityMatches: hits.filter((h) => h.matchKind === 'exact_longevity').length,
    cpgMatches: hits.filter((h) => h.matchKind === 'exact_cpg' || h.matchKind === 'causal_clock_cpg').length,
    damageCpgHits: hits.filter((h) => h.causalClock?.causalClass === 'damage').length,
    adaptCpgHits: hits.filter((h) => h.causalClock?.causalClass === 'adapt').length,
    ccreOverlaps: hits.filter((h) => h.matchedCcre != null).length,
    somaticDriverHits: hits.filter((h) => h.somaticTissues.length > 0).length,
    safeEditableHits: hits.filter((h) => h.regime === 'safe_editable').length,
    guideReadyHits: hits.filter((h) => Boolean((h.guide && h.guide.spacer) || h.epiGuide)).length,
    clockSummary,
    hits,
    unmatchedSample,
  };
}

export function vcfReportToTsv(report: VcfAnalysisReport): string {
  const header = [
    'input_id', 'chrom', 'pos', 'ref', 'alt', 'gene', 'regime', 'match_kind', 'region',
    'encode_ccre', 'guide_mode', 'spacer_20nt', 'pam', 'bystanders', 'oligo_bsmbi_fwd', 'oligo_bsmbi_rev', 'loeuf', 'sc_organs', 'somatic_tissues', 'summary',
  ];
  const rows = report.hits.map((h) => [
    h.input.rawId,
    h.input.chrom || (h.matchedSite ? '' : ''),
    h.input.pos ?? h.matchedSite?.pos ?? '',
    h.input.ref,
    h.input.alt,
    h.symbol,
    h.regime,
    h.matchKind,
    h.regionLabel,
    h.matchedCcre ? `${h.matchedCcre.acc} (${h.matchedCcre.cls})` : '',
    h.guide?.mode ?? h.epiGuide?.modality ?? '',
    h.guide?.spacer ?? h.epiGuide?.spacer ?? '',
    h.guide?.pam ?? h.epiGuide?.pam ?? '',
    h.guide?.bystanders ?? '',
    h.epiGuide?.oligo_fwd ?? '',
    h.epiGuide?.oligo_rev ?? '',
    h.loeuf != null ? h.loeuf.toFixed(3) : '',
    h.scOrgans.join('|'),
    h.somaticTissues.join('|'),
    h.summary,
  ]);
  return [header, ...rows].map((r) => r.map((c) => String(c).replace(/[\t\r\n]+/g, ' ')).join('\t')).join('\n') + '\n';
}
