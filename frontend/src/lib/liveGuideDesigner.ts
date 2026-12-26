/**
 * Browser-local CRISPR Base, Prime, and Epigenetic Guide + IDT Cloning Oligo Designer.
 * Pure client-side nucleotide engine (zero server upload).
 */

export type LiveDesignMode = 'epigenetic' | 'base_abe' | 'base_cbe' | 'prime';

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
  gcPct: number;
  hasPolyT: boolean;
  score: number;
  oligoBsmbiFwd: string;
  oligoBsmbiRev: string;
}

export const LIVE_DESIGNER_DEMOS: {
  id: string;
  label: string;
  mode: LiveDesignMode;
  targetIndex1: number;
  citation: string;
  sequence: string;
}[] = [
  {
    id: 'lmna_progeria',
    label: 'LMNA c.1824C>T progeria locus (101 bp)',
    mode: 'base_abe',
    targetIndex1: 51,
    citation: 'GRCh38 chr1:156,138,658-156,138,758 mutant allele (c.1824C>T); positive control from Koblan et al., Nature 2021.',
    sequence:
      'GCTGGCCCAGGTGGGCGGACCCATCTCCTCTGGCTCTTCTGCCTCCAGTGTCAAGGCCCAGGTGGGTGGACCCATCTCCTCTGGCTCTTCTGCCTCCAGTG',
  },
  {
    id: 'cdkn1a_enhancer',
    label: 'CDKN1A distal enhancer EH38E3704814 (120 bp)',
    mode: 'epigenetic',
    targetIndex1: 60,
    citation: 'GRCh38 ENCODE SCREEN V3 distal enhancer EH38E3704814 overlapping longevity SNP rs1059234 (Moore et al., Nature 2020).',
    sequence:
      'GAGGAGGCGCCATGTCAGAACCGGCTGGGGATGTCCGTCAGAACCCATGCGGCAGCAAGGCCTGCCGCCGCCTCTTCGGCCCAGTGGACAGCGAGCAGCTGAGCCGCGACTGTGATGC',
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

export function designGuidesLive(
  rawInput: string,
  mode: LiveDesignMode,
  targetIndex1: number,
  includeCas12a = false,
): { seq: string; guides: LiveGuideCandidate[]; note: string } {
  const seq = cleanDnaSequence(rawInput);
  if (seq.length < 26) {
    return { seq, guides: [], note: 'Enter at least 26 bp of DNA (A, C, G, T) to scan protospacers.' };
  }
  const t0 = Math.max(0, Math.min(seq.length - 1, Math.round(targetIndex1) - 1));
  const cands: LiveGuideCandidate[] = [];

  if (mode === 'base_abe' || mode === 'base_cbe') {
    const targetBase = mode === 'base_abe' ? 'A' : 'C';
    const wantPlus = seq[t0] === targetBase;
    const wantMinus = seq[t0] === COMP_MAP[targetBase];
    if (!wantPlus && !wantMinus) {
      return {
        seq,
        guides: [],
        note: `Position ${t0 + 1} is '${seq[t0]}'. ${mode === 'base_abe' ? 'ABE edits A (or T on minus strand)' : 'CBE edits C (or G on minus strand)'}. Switch mode or adjust target position.`,
      };
    }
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
          gcPct: gcPercent(spacer),
          hasPolyT: spacer.includes('TTTT'),
          score: sc,
          oligoBsmbiFwd: oligos.fwd,
          oligoBsmbiRev: oligos.rev,
        });
      }
    }
  } else if (mode === 'prime') {
    for (let i = 0; i <= seq.length - 23; i++) {
      // Plus strand canonical NGG nick at i + 17 (between 17 and 18 -> 0-based edit downstream >= i+17)
      const pamP = seq.slice(i + 20, i + 23);
      if (pamP.slice(1) === 'GG') {
        const nick0 = i + 17;
        const dist = t0 - nick0 + 1;
        if (dist >= 1 && dist <= 25) {
          const spacer = seq.slice(i, i + 20);
          const pbs = i + 17 >= 13 ? revcomp(seq.slice(i + 4, i + 17)) : '';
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
            gcPct: gcPercent(spacer),
            hasPolyT: spacer.includes('TTTT'),
            score: scoreSpCas9Spacer(spacer, true, pen),
            oligoBsmbiFwd: oligos.fwd,
            oligoBsmbiRev: oligos.rev,
          });
        }
      }
      // Minus strand canonical CCN -> PAM NGG on minus, nick at i + 6 (upstream of edit moving 5'->3' on minus -> edit at t0 <= i+5)
      const pamM = seq.slice(i, i + 3);
      if (pamM.slice(0, 2) === 'CC') {
        const nick0 = i + 6;
        const dist = nick0 - t0;
        if (dist >= 1 && dist <= 25) {
          const spacer = revcomp(seq.slice(i + 3, i + 23));
          const pbs = i + 19 <= seq.length ? seq.slice(i + 6, i + 19) : '';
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
            gcPct: gcPercent(spacer),
            hasPolyT: spacer.includes('TTTT'),
            score: scoreSpCas9Spacer(spacer, true, pen),
            oligoBsmbiFwd: oligos.fwd,
            oligoBsmbiRev: oligos.rev,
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
          gcPct: gcPercent(spacer),
          hasPolyT: spacer.includes('TTTT'),
          score: scoreSpCas9Spacer(spacer, true, Math.min(18, dist * 0.12)),
          oligoBsmbiFwd: oligos.fwd,
          oligoBsmbiRev: oligos.rev,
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
          gcPct: gcPercent(spacer),
          hasPolyT: spacer.includes('TTTT'),
          score: scoreSpCas9Spacer(spacer, true, Math.min(18, dist * 0.12)),
          oligoBsmbiFwd: oligos.fwd,
          oligoBsmbiRev: oligos.rev,
        });
      }
      // Optional Cas12a TTTV (5' PAM + 23-nt spacer)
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
            gcPct: gcPercent(spacer),
            hasPolyT: spacer.includes('TTTT'),
            score: scoreSpCas9Spacer(spacer, true, Math.min(18, dist * 0.12) + 2),
            oligoBsmbiFwd: oligos.fwd,
            oligoBsmbiRev: oligos.rev,
          });
        }
      }
    }
  }

  cands.sort((a, b) => b.score - a.score || (a.bystanders ?? 0) - (b.bystanders ?? 0) || Number(a.hasPolyT) - Number(b.hasPolyT));
  const top = cands.slice(0, 20).map((c, idx) => ({ ...c, rank: idx + 1 }));
  return {
    seq,
    guides: top,
    note: top.length > 0 ? `Found ${cands.length} valid guides across ${seq.length} bp (showing top ${top.length}).` : 'No canonical PAM found in this window.',
  };
}

export function guidesToOrderTsv(guides: LiveGuideCandidate[], label = 'custom_target'): string {
  const header = ['rank', 'target', 'mode', 'cas', 'strand', 'spacer_20nt', 'pam', 'gc_pct', 'score', 'oligo_bsmbi_fwd', 'oligo_bsmbi_rev'];
  const rows = guides.map((g) => [
    g.rank, label, g.mode, g.cas, g.strand, g.spacer, g.pam, g.gcPct, g.score, g.oligoBsmbiFwd, g.oligoBsmbiRev,
  ]);
  return [header, ...rows].map((r) => r.join('\t')).join('\n') + '\n';
}
