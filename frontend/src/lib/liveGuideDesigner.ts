/**
 * Browser-local CRISPR Base, Prime (epegRNA + PE3), and Epigenetic Guide + IDT Cloning Oligo Designer.
 * Includes live JASPAR 2024 human aging TF motif overlap and disruption scoring (zero server upload).
 */
import { HALO_SHARED_SEEDS } from '../data/haloSeedIndex';
import { analyzeEditMotifDelta, scanGuideMotifOverlap, type MotifHitSummary } from './motifScanner';

export type LiveDesignMode = 'epigenetic' | 'base_abe' | 'base_cbe' | 'prime';

const IMPROVED_PE_SCAFFOLD =
  'GTTTAAGAGCTATGCTGGAAACAGCATAGCAAGTTTAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC';
const TEVOPREQ1_MOTIF = 'CGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAA';
const PE_LINKER = 'AGTCCTAG';

export interface Pe3NickCandidate {
  strand: '+' | '-';
  spacer: string;
  pam: string;
  distBp: number;
  oligoFwd: string;
  oligoRev: string;
}

export interface LiveGuideCandidate {
  rank: number;
  mode: string;
  cas: 'SpCas9 (NGG)' | 'SpCas9-NG (NG)' | 'Cas12a (TTTV)';
  strand: '+' | '-';
  spacer: string;
  pam: string;
  cutIndex1: number;
  targetPosInSpacer: number | null;
  bystanders: number | null;
  bystanderPositions: number[];
  peNickDist: number | null;
  pePbs13: string | null;
  peRtt: string | null;
  peEpegRna: string | null;
  pe3Nick: Pe3NickCandidate | null;
  gcPct: number;
  hasPolyT: boolean;
  score: number;
  oligoBsmbiFwd: string;
  oligoBsmbiRev: string;
  motifImpacts: MotifHitSummary[];
  spliceImpact?: string | null;
  seedCollisions?: string[];
  specificityNote?: string;
  specificityClean?: boolean;
}

export function ucscBlatHg38Url(spacer: string, pam = ''): string {
  const query = `${spacer}${pam}`.toUpperCase().replace(/[^ACGT]/g, '');
  return `https://genome.ucsc.edu/cgi-bin/hgBlat?db=hg38&type=DNA&userSeq=${encodeURIComponent(query)}`;
}

const ALU_SINE_CORES = [
  'CCTGTAATCCC',
  'GGATTACAGGC',
  'CCAGCCTGGG',
  'CCCAGGCTGG',
  'CTCAGCCTCC',
  'GGAGGCTGAG',
  'TCCCAGCACT',
  'AGTGCTGGGA',
];

function detectRepeatRisk(spacer: string): string | null {
  const s = spacer.toUpperCase();
  for (const core of ALU_SINE_CORES) {
    if (s.includes(core)) return 'Alu/SINE repeat core (high hg38 off-target risk)';
  }
  if (/([ACGT]{2})\1{3,}/.test(s) && !/(AAAA|CCCC|GGGG|TTTT){2}/.test(s)) {
    return 'Dinucleotide tandem repeat';
  }
  if (/([ACGT]{3})\1{2,}/.test(s)) {
    return 'Trinucleotide tandem repeat';
  }
  return null;
}

function detectSpliceSiteImpact(wtSeq: string, mutSeq: string, t0: number): string | null {
  if (wtSeq.length !== mutSeq.length || t0 < 3 || t0 + 5 >= wtSeq.length) return null;
  // Check 9-mer splice donor consensus [AC]AG|GT[AG]AGT overlapping t0 at the GT dinucleotide
  const checkDonor = (s: string, pos: number): boolean => {
    for (const gtStart of [pos - 1, pos]) {
      if (gtStart < 3 || gtStart + 6 > s.length) continue;
      if (s.slice(gtStart, gtStart + 2) !== 'GT') continue;
      let score = 0;
      if (s[gtStart - 1] === 'G') score += 2;
      if (s[gtStart - 2] === 'A') score += 1;
      if (s[gtStart + 2] === 'A' || s[gtStart + 2] === 'G') score += 2;
      if (s[gtStart + 3] === 'A') score += 1;
      if (s[gtStart + 4] === 'G') score += 2;
      if (score >= 5) return true;
    }
    return false;
  };
  // Check splice acceptor consensus: polypyrimidine tract + [CT]AG|G overlapping t0 at AG
  const checkAcceptor = (s: string, pos: number): boolean => {
    for (const agStart of [pos - 1, pos]) {
      if (agStart < 8 || agStart + 3 > s.length) continue;
      if (s.slice(agStart, agStart + 2) !== 'AG') continue;
      const upstream = s.slice(agStart - 8, agStart - 1);
      const pyCount = (upstream.match(/[CT]/g) || []).length;
      if (pyCount >= 5 && (s[agStart - 1] === 'C' || s[agStart - 1] === 'T')) return true;
    }
    return false;
  };
  const wtD = checkDonor(wtSeq, t0);
  const mutD = checkDonor(mutSeq, t0);
  if (wtD && !mutD) return 'Disrupts canonical GT splice donor consensus';
  if (!wtD && mutD) return 'Creates cryptic GT splice donor consensus';
  const wtA = checkAcceptor(wtSeq, t0);
  const mutA = checkAcceptor(mutSeq, t0);
  if (wtA && !mutA) return 'Disrupts canonical AG splice acceptor consensus';
  if (!wtA && mutA) return 'Creates cryptic AG splice acceptor consensus';
  return null;
}

export const LIVE_DESIGNER_DEMOS: {
  id: string;
  label: string;
  mode: LiveDesignMode;
  targetIndex1: number;
  primeEdit: string;
  citation: string;
  sequence: string;
}[] = [
  {
    id: 'lmna_progeria',
    label: 'LMNA c.1824C>T progeria locus (101 bp)',
    mode: 'base_abe',
    targetIndex1: 51,
    primeEdit: 'C',
    citation: 'GRCh38 chr1:156,138,658-156,138,758 mutant allele (c.1824C>T); positive control from Koblan et al., Nature 2021.',
    sequence:
      'GCTGGCCCAGGTGGGCGGACCCATCTCCTCTGGCTCTTCTGCCTCCAGTGTCAAGGCCCAGGTGGGTGGACCCATCTCCTCTGGCTCTTCTGCCTCCAGTG',
  },
  {
    id: 'cdkn1a_enhancer',
    label: 'CDKN1A distal enhancer EH38E3704814 (120 bp)',
    mode: 'epigenetic',
    targetIndex1: 60,
    primeEdit: 'T',
    citation: 'GRCh38 ENCODE SCREEN V3 distal enhancer EH38E3704814 overlapping longevity SNP rs1059234 (Moore et al., Nature 2020).',
    sequence:
      'GAGGAGGCGCCATGTCAGAACCGGCTGGGGATGTCCGTCAGAACCCATGCGGCAGCAAGGCCTGCCGCCGCCTCTTCGGCCCAGTGGACAGCGAGCAGCTGAGCCGCGACTGTGATGC',
  },
  {
    id: 'foxo3_prime_locus',
    label: 'FOXO3 longevity enhancer rs2802292 (138 bp, Prime epegRNA)',
    mode: 'prime',
    targetIndex1: 66,
    primeEdit: 'G',
    citation: 'GRCh38 FOXO3 intron-2 longevity enhancer window around rs2802292 (Willcox et al., PNAS 2008; HAGR LongevityMap).',
    sequence:
      'GCTGAATGACACAGAACCTTCCAGCATTTCTCTGGAACTGTGAGGAGGTTCAGCCTCTTCCTGCATGGTTACAGCACAGCTTAGAGGCCCAGGTAACCTCAGCATGAGGCTGCAGTCAGTCCTGGAGGTGTGAACTGG',
  },
];

const COMP_MAP: Record<string, string> = { A: 'T', T: 'A', C: 'G', G: 'C', N: 'N' };

export function revcomp(seq: string): string {
  let out = '';
  for (let i = seq.length - 1; i >= 0; i--) {
    out += COMP_MAP[seq[i]] ?? 'N';
  }
  return out;
}

export function cleanDnaSequence(raw: string): string {
  return raw
    .split(/\r?\n/)
    .filter((l) => !l.trim().startsWith('>'))
    .join('')
    .toUpperCase()
    .replace(/[^ACGT]/g, '');
}

export function gcPercent(spacer: string): number {
  if (!spacer.length) return 0;
  let gc = 0;
  for (let i = 0; i < spacer.length; i++) {
    if (spacer[i] === 'G' || spacer[i] === 'C') gc++;
  }
  return Math.round((1000 * gc) / spacer.length) / 10;
}

export function bsmbiOligos(spacer: string): { fwd: string; rev: string } {
  const sp = spacer.toUpperCase();
  if (sp.startsWith('G')) {
    return { fwd: `CACC${sp}`, rev: `AAAC${revcomp(sp)}` };
  }
  return { fwd: `CACCG${sp}`, rev: `AAAC${revcomp(sp)}C` };
}

function scoreSpCas9Spacer(spacer: string, isNgg: boolean, distPenalty: number): number {
  const gc = gcPercent(spacer);
  let sc = 60;
  if (gc >= 45 && gc <= 65) sc += 18;
  else if (gc >= 35 && gc <= 75) sc += 8;
  else sc -= 18;
  sc += isNgg ? 12 : 2;
  if (spacer.includes('TTTT')) sc -= 30;
  if (/AAAA|CCCC|GGGG/.test(spacer)) sc -= 8;
  if (spacer[spacer.length - 1] === 'G') sc += 5;
  else if (spacer[spacer.length - 1] === 'C') sc -= 3;
  if (!spacer.slice(-4).includes('T')) sc += 4;
  sc -= distPenalty;
  return Math.max(1, Math.min(99, Math.round(sc * 10) / 10));
}

function parsePrimeEdit(
  seq: string,
  t0: number,
  rawEdit: string,
): { mutSeq: string; wtEnd0: number; mutEnd0: number; label: string } {
  const spec = (rawEdit || '').trim().toUpperCase();
  const wtBase = seq[t0];

  // Format: del:N (delete N bases starting at t0)
  const delM = spec.match(/^DEL[:\s-]?(\d+)$/);
  if (delM) {
    const n = Math.max(1, Math.min(15, Number(delM[1])));
    const mutSeq = seq.slice(0, t0) + seq.slice(t0 + n);
    return { mutSeq, wtEnd0: Math.min(seq.length - 1, t0 + n - 1), mutEnd0: t0, label: `del ${n} bp` };
  }

  // Format: ins:ACGT (insert bases right after t0)
  const insM = spec.match(/^INS[:\s-]?([ACGT]{1,15})$/);
  if (insM) {
    const ins = insM[1];
    const mutSeq = seq.slice(0, t0 + 1) + ins + seq.slice(t0 + 1);
    return { mutSeq, wtEnd0: t0, mutEnd0: t0 + ins.length, label: `ins ${ins}` };
  }

  // Format: single base or X>Y substitution
  const subM = spec.match(/^(?:[ACGT]\s*>\s*)?([ACGT])$/);
  let altBase = subM ? subM[1] : '';
  if (!altBase || altBase === wtBase) {
    // Default to canonical transition
    const transitions: Record<string, string> = { A: 'G', G: 'A', C: 'T', T: 'C' };
    altBase = transitions[wtBase] ?? 'C';
  }
  const mutSeq = seq.slice(0, t0) + altBase + seq.slice(t0 + 1);
  return { mutSeq, wtEnd0: t0, mutEnd0: t0, label: `${wtBase}>${altBase}` };
}

function findPe3Nick(seq: string, primaryStrand: '+' | '-', primaryNick0: number): Pe3NickCandidate | null {
  let best: Pe3NickCandidate | null = null;
  const wantStrand: '+' | '-' = primaryStrand === '+' ? '-' : '+';

  for (let i = 0; i <= seq.length - 23; i++) {
    if (wantStrand === '-') {
      const pamM = seq.slice(i, i + 3);
      if (pamM.slice(0, 2) !== 'CC') continue;
      const nick0 = i + 6;
      const dist = nick0 - primaryNick0;
      if (dist < 35 || dist > 105) continue;
      const spacer = revcomp(seq.slice(i + 3, i + 23));
      const oligos = bsmbiOligos(spacer);
      const cand: Pe3NickCandidate = {
        strand: '-',
        spacer,
        pam: revcomp(pamM),
        distBp: dist,
        oligoFwd: oligos.fwd,
        oligoRev: oligos.rev,
      };
      if (!best || Math.abs(dist - 55) < Math.abs(best.distBp - 55)) best = cand;
    } else {
      const pamP = seq.slice(i + 20, i + 23);
      if (pamP.slice(1) !== 'GG') continue;
      const nick0 = i + 17;
      const dist = primaryNick0 - nick0;
      if (dist < 35 || dist > 105) continue;
      const spacer = seq.slice(i, i + 20);
      const oligos = bsmbiOligos(spacer);
      const cand: Pe3NickCandidate = {
        strand: '+',
        spacer,
        pam: pamP,
        distBp: dist,
        oligoFwd: oligos.fwd,
        oligoRev: oligos.rev,
      };
      if (!best || Math.abs(dist - 55) < Math.abs(best.distBp - 55)) best = cand;
    }
  }
  return best;
}

export function designGuidesLive(
  rawInput: string,
  mode: LiveDesignMode,
  targetIndex1: number,
  includeCas12a = false,
  primeEditSpec = '',
): { seq: string; guides: LiveGuideCandidate[]; note: string; editLabel: string } {
  const seq = cleanDnaSequence(rawInput);
  if (seq.length < 26) {
    return { seq, guides: [], note: 'Enter at least 26 bp of DNA (A, C, G, T) to scan protospacers.', editLabel: '' };
  }
  const t0 = Math.max(0, Math.min(seq.length - 1, Math.round(targetIndex1) - 1));
  const cands: LiveGuideCandidate[] = [];
  let editLabel = '';

  if (mode === 'base_abe' || mode === 'base_cbe') {
    const targetBase = mode === 'base_abe' ? 'A' : 'C';
    const wantPlus = seq[t0] === targetBase;
    const wantMinus = seq[t0] === COMP_MAP[targetBase];
    if (!wantPlus && !wantMinus) {
      return {
        seq,
        guides: [],
        note: `Position ${t0 + 1} is '${seq[t0]}'. ${mode === 'base_abe' ? 'ABE edits A (or T on minus strand)' : 'CBE edits C (or G on minus strand)'}. Switch mode or adjust target position.`,
        editLabel: '',
      };
    }

    const editedBase =
      mode === 'base_abe'
        ? (seq[t0] === 'A' ? 'G' : 'C')
        : (seq[t0] === 'C' ? 'T' : 'A');
    const mutSeq = seq.slice(0, t0) + editedBase + seq.slice(t0 + 1);
    editLabel = `${seq[t0]}>${editedBase}`;
    const motifDelta = analyzeEditMotifDelta(seq, mutSeq, t0, t0, t0);
    const spliceHit = detectSpliceSiteImpact(seq, mutSeq, t0);

    const strands: ('+' | '-')[] = [];
    if (wantPlus) strands.push('+');
    if (wantMinus) strands.push('-');

    for (const st of strands) {
      for (let winPos = 3; winPos <= 9; winPos++) {
        let spacer = '';
        let pam = '';
        let cutIdx1 = 0;
        if (st === '+') {
          const spStart = t0 - (winPos - 1);
          if (spStart < 0 || spStart + 23 > seq.length) continue;
          spacer = seq.slice(spStart, spStart + 20);
          pam = seq.slice(spStart + 20, spStart + 23);
          cutIdx1 = spStart + 18;
        } else {
          const pamStart = t0 + (winPos - 1) - 22;
          if (pamStart < 0 || pamStart + 23 > seq.length) continue;
          pam = revcomp(seq.slice(pamStart, pamStart + 3));
          spacer = revcomp(seq.slice(pamStart + 3, pamStart + 23));
          cutIdx1 = pamStart + 6;
        }
        const isNgg = pam.slice(1) === 'GG';
        const isNg = pam[1] === 'G';
        if (!isNgg && !isNg) continue;

        const bystPos: number[] = [];
        for (let p = 4; p <= 8; p++) {
          if (p !== winPos && spacer[p - 1] === targetBase) bystPos.push(p);
        }
        const inCore = winPos >= 4 && winPos <= 8;
        const pen = (inCore ? 0 : 12) + bystPos.length * 10 + Math.abs(winPos - 6) * 1.5;
        const sc = scoreSpCas9Spacer(spacer, isNgg, pen);
        const oligos = bsmbiOligos(spacer);
        cands.push({
          rank: 0,
          mode: `${mode === 'base_abe' ? 'ABE' : 'CBE'}_${isNgg ? 'NGG' : 'NG'}`,
          cas: isNgg ? 'SpCas9 (NGG)' : 'SpCas9-NG (NG)',
          strand: st,
          spacer,
          pam,
          cutIndex1: cutIdx1,
          targetPosInSpacer: winPos,
          bystanders: bystPos.length,
          bystanderPositions: bystPos,
          peNickDist: null,
          pePbs13: null,
          peRtt: null,
          peEpegRna: null,
          pe3Nick: null,
          gcPct: gcPercent(spacer),
          hasPolyT: spacer.includes('TTTT'),
          score: sc,
          oligoBsmbiFwd: oligos.fwd,
          oligoBsmbiRev: oligos.rev,
          motifImpacts: motifDelta,
          spliceImpact: spliceHit,
        });
      }
    }
  } else if (mode === 'prime') {
    const parsed = parsePrimeEdit(seq, t0, primeEditSpec);
    editLabel = parsed.label;
    const motifDelta = analyzeEditMotifDelta(seq, parsed.mutSeq, t0, parsed.wtEnd0, parsed.mutEnd0);
    const spliceHit = detectSpliceSiteImpact(seq, parsed.mutSeq, t0);
    const lenDelta = parsed.mutSeq.length - seq.length;

    for (let i = 0; i <= seq.length - 23; i++) {
      // Plus strand canonical NGG nick at i + 17
      const pamP = seq.slice(i + 20, i + 23);
      if (pamP.slice(1) === 'GG') {
        const nick0 = i + 17;
        const dist = t0 - nick0 + 1;
        if (dist >= 1 && dist <= 25) {
          const spacer = seq.slice(i, i + 20);
          const pbs = i + 17 >= 13 ? revcomp(seq.slice(i + 4, i + 17)) : '';
          // RTT encodes desired edited sequence from nick0 to (mutEnd0 + 10 nt homology arm) in reverse complement
          const rttEndMut = Math.min(parsed.mutSeq.length, parsed.mutEnd0 + 11);
          const rttSlice = parsed.mutSeq.slice(nick0, rttEndMut);
          const rtt = rttSlice.length >= dist ? revcomp(rttSlice) : '';
          const epeg = pbs && rtt ? `${spacer}${IMPROVED_PE_SCAFFOLD}${rtt}${pbs}${PE_LINKER}${TEVOPREQ1_MOTIF}` : null;
          const pe3 = findPe3Nick(seq, '+', nick0);
          const pen = dist <= 12 ? Math.abs(dist - 5) * 0.8 : (dist - 12) * 1.4;
          const oligos = bsmbiOligos(spacer);
          cands.push({
            rank: 0,
            mode: 'PE_NGG',
            cas: 'SpCas9 (NGG)',
            strand: '+',
            spacer,
            pam: pamP,
            cutIndex1: nick0 + 1,
            targetPosInSpacer: null,
            bystanders: 0,
            bystanderPositions: [],
            peNickDist: dist,
            pePbs13: pbs || null,
            peRtt: rtt || null,
            peEpegRna: epeg,
            pe3Nick: pe3,
            gcPct: gcPercent(spacer),
            hasPolyT: spacer.includes('TTTT'),
            score: scoreSpCas9Spacer(spacer, true, pen) + (pe3 ? 3 : 0),
            oligoBsmbiFwd: oligos.fwd,
            oligoBsmbiRev: oligos.rev,
            motifImpacts: motifDelta,
            spliceImpact: spliceHit,
          });
        }
      }
      // Minus strand canonical CCN -> PAM NGG on minus, nick at i + 6
      const pamM = seq.slice(i, i + 3);
      if (pamM.slice(0, 2) === 'CC') {
        const nick0 = i + 6;
        const dist = nick0 - t0;
        if (dist >= 1 && dist <= 25) {
          const spacer = revcomp(seq.slice(i + 3, i + 23));
          const pbs = i + 19 <= seq.length ? seq.slice(i + 6, i + 19) : '';
          const rttStartMut = Math.max(0, t0 - 10);
          const nickInMut = nick0 + lenDelta;
          const rtt = nickInMut > rttStartMut ? parsed.mutSeq.slice(rttStartMut, nickInMut) : '';
          const epeg = pbs && rtt ? `${spacer}${IMPROVED_PE_SCAFFOLD}${rtt}${pbs}${PE_LINKER}${TEVOPREQ1_MOTIF}` : null;
          const pe3 = findPe3Nick(seq, '-', nick0);
          const pen = dist <= 12 ? Math.abs(dist - 5) * 0.8 : (dist - 12) * 1.4;
          const oligos = bsmbiOligos(spacer);
          cands.push({
            rank: 0,
            mode: 'PE_NGG',
            cas: 'SpCas9 (NGG)',
            strand: '-',
            spacer,
            pam: revcomp(pamM),
            cutIndex1: nick0,
            targetPosInSpacer: null,
            bystanders: 0,
            bystanderPositions: [],
            peNickDist: dist,
            pePbs13: pbs || null,
            peRtt: rtt || null,
            peEpegRna: epeg,
            pe3Nick: pe3,
            gcPct: gcPercent(spacer),
            hasPolyT: spacer.includes('TTTT'),
            score: scoreSpCas9Spacer(spacer, true, pen) + (pe3 ? 3 : 0),
            oligoBsmbiFwd: oligos.fwd,
            oligoBsmbiRev: oligos.rev,
            motifImpacts: motifDelta,
            spliceImpact: spliceHit,
          });
        }
      }
    }
  } else {
    // Epigenetic / cis-regulatory CRISPRi / CRISPRa / CRISPRoff / dCas9-TET1
    for (let i = 0; i <= seq.length - 23; i++) {
      const pamP = seq.slice(i + 20, i + 23);
      if (pamP.slice(1) === 'GG') {
        const spacer = seq.slice(i, i + 20);
        const cut0 = i + 17;
        const dist = Math.abs(cut0 - t0);
        const oligos = bsmbiOligos(spacer);
        cands.push({
          rank: 0,
          mode: 'dCas9_NGG',
          cas: 'SpCas9 (NGG)',
          strand: '+',
          spacer,
          pam: pamP,
          cutIndex1: cut0 + 1,
          targetPosInSpacer: null,
          bystanders: null,
          bystanderPositions: [],
          peNickDist: dist,
          pePbs13: null,
          peRtt: null,
          peEpegRna: null,
          pe3Nick: null,
          gcPct: gcPercent(spacer),
          hasPolyT: spacer.includes('TTTT'),
          score: scoreSpCas9Spacer(spacer, true, Math.min(18, dist * 0.12)),
          oligoBsmbiFwd: oligos.fwd,
          oligoBsmbiRev: oligos.rev,
          motifImpacts: scanGuideMotifOverlap(seq, i, i + 19),
        });
      }
      const pamM = seq.slice(i, i + 3);
      if (pamM.slice(0, 2) === 'CC') {
        const spacer = revcomp(seq.slice(i + 3, i + 23));
        const cut0 = i + 6;
        const dist = Math.abs(cut0 - t0);
        const oligos = bsmbiOligos(spacer);
        cands.push({
          rank: 0,
          mode: 'dCas9_NGG',
          cas: 'SpCas9 (NGG)',
          strand: '-',
          spacer,
          pam: revcomp(pamM),
          cutIndex1: cut0 + 1,
          targetPosInSpacer: null,
          bystanders: null,
          bystanderPositions: [],
          peNickDist: dist,
          pePbs13: null,
          peRtt: null,
          peEpegRna: null,
          pe3Nick: null,
          gcPct: gcPercent(spacer),
          hasPolyT: spacer.includes('TTTT'),
          score: scoreSpCas9Spacer(spacer, true, Math.min(18, dist * 0.12)),
          oligoBsmbiFwd: oligos.fwd,
          oligoBsmbiRev: oligos.rev,
          motifImpacts: scanGuideMotifOverlap(seq, i + 3, i + 22),
        });
      }
      if (includeCas12a && i <= seq.length - 27) {
        const pam12 = seq.slice(i, i + 4);
        if (pam12.startsWith('TTT') && pam12[3] !== 'T') {
          const spacer = seq.slice(i + 4, i + 24);
          const dist = Math.abs(i + 18 - t0);
          const oligos = bsmbiOligos(spacer);
          cands.push({
            rank: 0,
            mode: 'dCas12a_TTTV',
            cas: 'Cas12a (TTTV)',
            strand: '+',
            spacer,
            pam: pam12,
            cutIndex1: i + 19,
            targetPosInSpacer: null,
            bystanders: null,
            bystanderPositions: [],
            peNickDist: dist,
            pePbs13: null,
            peRtt: null,
            peEpegRna: null,
            pe3Nick: null,
            gcPct: gcPercent(spacer),
            hasPolyT: spacer.includes('TTTT'),
            score: scoreSpCas9Spacer(spacer, true, Math.min(18, dist * 0.12) + 2),
            oligoBsmbiFwd: oligos.fwd,
            oligoBsmbiRev: oligos.rev,
            motifImpacts: scanGuideMotifOverlap(seq, i + 4, i + 23),
          });
        }
      }
    }
  }

  // Enrich every candidate with 12-nt PAM-proximal seed collision, repeat/Alu, homopolymer, and hairpin audit
  for (const c of cands) {
    const isCas12a = c.cas === 'Cas12a (TTTV)';
    const seed12 = isCas12a ? c.spacer.slice(0, 12) : c.spacer.slice(-12);
    const hits = isCas12a ? [] : (HALO_SHARED_SEEDS[seed12] ?? []);
    const repeatRisk = detectRepeatRisk(c.spacer);
    const hasHomo = /(AAAA|CCCC|GGGG|TTTT)/.test(c.spacer);
    let hasHairpin = false;
    for (let k = 0; k <= c.spacer.length - 15; k++) {
      const sub6 = c.spacer.slice(k, k + 6);
      if (c.spacer.indexOf(revcomp(sub6), k + 9) !== -1) {
        hasHairpin = true;
        break;
      }
    }
    const repeatPen = repeatRisk ? (repeatRisk.startsWith('Alu') ? 12 : 8) : 0;
    const pen = (hits.length > 0 ? 5 : 0) + repeatPen + (hasHairpin ? 4 : 0) + (hasHomo ? 3 : 0);
    c.score = Math.max(10, Math.round((c.score - pen) * 10) / 10);
    c.seedCollisions = hits;
    if (repeatRisk) {
      c.specificityNote = repeatRisk;
      c.specificityClean = false;
    } else if (hits.length > 0) {
      c.specificityNote = `Shared 12-nt seed (${hits.slice(0, 3).join(', ')})`;
      c.specificityClean = false;
    } else if (hasHairpin) {
      c.specificityNote = 'Internal 6-bp hairpin';
      c.specificityClean = false;
    } else if (hasHomo) {
      c.specificityNote = 'Homopolymer run';
      c.specificityClean = false;
    } else {
      c.specificityNote = 'Clean 12-nt seed';
      c.specificityClean = true;
    }
  }

  cands.sort((a, b) => b.score - a.score || (a.bystanders ?? 0) - (b.bystanders ?? 0) || Number(a.hasPolyT) - Number(b.hasPolyT));
  const top = cands.slice(0, 20).map((c, idx) => ({ ...c, rank: idx + 1 }));
  return {
    seq,
    guides: top,
    editLabel,
    note: top.length > 0 ? `Found ${cands.length} valid guides across ${seq.length} bp (showing top ${top.length}).` : 'No canonical PAM found in this window.',
  };
}

export function guidesToOrderTsv(guides: LiveGuideCandidate[], label = 'custom_target'): string {
  const header = [
    'rank', 'target', 'mode', 'cas', 'strand', 'spacer_20nt', 'pam', 'gc_pct', 'score',
    'oligo_bsmbi_fwd', 'oligo_bsmbi_rev', 'pe_pbs13', 'pe_rtt', 'pe3_nick_spacer', 'jaspar_tf_impact', 'splice_impact', 'seed_specificity',
  ];
  const rows = guides.map((g) => [
    g.rank, label, g.mode, g.cas, g.strand, g.spacer, g.pam, g.gcPct, g.score,
    g.oligoBsmbiFwd, g.oligoBsmbiRev, g.pePbs13 ?? '', g.peRtt ?? '', g.pe3Nick?.spacer ?? '',
    g.motifImpacts.map((m) => `${m.effect}:${m.tf}`).join(';'), g.spliceImpact ?? '', g.specificityNote ?? '',
  ]);
  return [header, ...rows].map((r) => r.join('\t')).join('\n') + '\n';
}

export function epegRnasToFasta(guides: LiveGuideCandidate[], label = 'custom_target', editLabel = ''): string {
  const lines: string[] = [];
  for (const g of guides.slice(0, 5)) {
    if (!g.peEpegRna) continue;
    const wrapped = g.peEpegRna.match(/.{1,80}/g)?.join('\n') ?? g.peEpegRna;
    lines.push(
      `>${label}_epegRNA_rank${g.rank}|edit=${editLabel}|spacer=${g.spacer}|pam=${g.pam}|nick=${g.peNickDist}bp|rtt=${g.peRtt?.length ?? 0}nt|pbs=13nt|tevopreQ1`,
    );
    lines.push(wrapped);
    if (g.pe3Nick) {
      lines.push(
        `>${label}_PE3_nick_rank${g.rank}|strand=${g.pe3Nick.strand}|dist=${g.pe3Nick.distBp}bp|pam=${g.pe3Nick.pam}|bsmbi_fwd=${g.pe3Nick.oligoFwd}`,
      );
      lines.push(g.pe3Nick.spacer);
    }
  }
  return lines.join('\n') + (lines.length ? '\n' : '');
}
