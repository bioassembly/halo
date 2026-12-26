/**
 * Browser-local JASPAR 2024 Human Aging TF Motif Scanner & Edit Impact Engine.
 * Scans DNA windows against 33 flagship JASPAR 2024 CORE human PFMs (CC BY 4.0)
 * to report TF motifs overlapped by epigenetic guides or disrupted/created by base/prime edits.
 */
import { JASPAR_AGING_PFMS, type JasparPfmEntry } from '../data/jasparAgingPfms';

const COMP: Record<string, string> = { A: 'T', T: 'A', C: 'G', G: 'C', N: 'N' };
const BASE_IDX: Record<string, number> = { A: 0, C: 1, G: 2, T: 3 };

interface CompiledPwm {
  id: string;
  name: string;
  role: string;
  width: number;
  pwm: [number, number, number, number][];
  minS: number;
  spanS: number;
}

let cachedPwms: CompiledPwm[] | null = null;

function rc(seq: string): string {
  let out = '';
  for (let i = seq.length - 1; i >= 0; i--) out += COMP[seq[i]] ?? 'N';
  return out;
}

function getPwms(): CompiledPwm[] {
  if (cachedPwms) return cachedPwms;
  const pseudo = 0.8;
  cachedPwms = JASPAR_AGING_PFMS.map((entry: JasparPfmEntry) => {
    const width = entry.pfm[0].length;
    const pwm: [number, number, number, number][] = [];
    let minS = 0;
    let maxS = 0;
    for (let pos = 0; pos < width; pos++) {
      const col = [entry.pfm[0][pos], entry.pfm[1][pos], entry.pfm[2][pos], entry.pfm[3][pos]];
      const n = col[0] + col[1] + col[2] + col[3];
      const scores = col.map((c) => Math.log2(((c + pseudo * 0.25) / (n + pseudo)) / 0.25)) as [
        number,
        number,
        number,
        number,
      ];
      pwm.push(scores);
      minS += Math.min(...scores);
      maxS += Math.max(...scores);
    }
    return { id: entry.id, name: entry.name, role: entry.role, width, pwm, minS, spanS: maxS - minS };
  });
  return cachedPwms;
}

function bestOverlapScore(
  seqU: string,
  rcU: string,
  targetStart0: number,
  targetEnd0: number,
  m: CompiledPwm,
): number {
  const w = m.width;
  const len = seqU.length;
  if (len < w || m.spanS <= 0) return 0;
  let best = 0;

  for (let strand = 0; strand < 2; strand++) {
    const sStr = strand === 0 ? seqU : rcU;
    for (let i = 0; i <= len - w; i++) {
      const gStart = strand === 0 ? i : len - i - w;
      const gEnd = gStart + w - 1;
      if (gEnd < targetStart0 || gStart > targetEnd0) continue;
      let sc = 0;
      let ok = true;
      for (let j = 0; j < w; j++) {
        const idx = BASE_IDX[sStr[i + j]];
        if (idx === undefined) {
          ok = false;
          break;
        }
        sc += m.pwm[j][idx];
      }
      if (!ok) continue;
      const rel = (sc - m.minS) / m.spanS;
      if (rel > best) best = rel;
    }
  }
  return best;
}

export interface MotifHitSummary {
  tf: string;
  matrixId: string;
  score: number;
  effect: 'blocks' | 'disrupts' | 'creates';
}

/** Find flagship aging TF motifs overlapped by a 20-nt dCas9 guide footprint. */
export function scanGuideMotifOverlap(
  seq: string,
  spacerStart0: number,
  spacerEnd0: number,
  cutoff = 0.86,
): MotifHitSummary[] {
  const winStart = Math.max(0, spacerStart0 - 20);
  const winEnd = Math.min(seq.length, spacerEnd0 + 21);
  const sub = seq.slice(winStart, winEnd).toUpperCase();
  const subRc = rc(sub);
  const relStart = spacerStart0 - winStart;
  const relEnd = spacerEnd0 - winStart;

  const hits: MotifHitSummary[] = [];
  for (const m of getPwms()) {
    const sc = bestOverlapScore(sub, subRc, relStart, relEnd, m);
    if (sc >= cutoff) {
      hits.push({ tf: m.name, matrixId: m.id, score: Math.round(sc * 100) / 100, effect: 'blocks' });
    }
  }
  hits.sort((a, b) => b.score - a.score || a.tf.localeCompare(b.tf));
  return hits.slice(0, 3);
}

/** Compare wildtype vs edited DNA window to detect disrupted or newly created aging TF motifs. */
export function analyzeEditMotifDelta(
  wtSeq: string,
  mutSeq: string,
  editStart0: number,
  wtEnd0: number,
  mutEnd0: number,
  cutoff = 0.85,
  minDelta = 0.055,
): MotifHitSummary[] {
  const pad = 22;
  const wStart = Math.max(0, editStart0 - pad);
  const wEnd = Math.min(wtSeq.length, wtEnd0 + pad + 1);
  const mEnd = Math.min(mutSeq.length, mutEnd0 + pad + 1);

  const wtSub = wtSeq.slice(wStart, wEnd).toUpperCase();
  const mutSub = mutSeq.slice(wStart, mEnd).toUpperCase();
  const wtRc = rc(wtSub);
  const mutRc = rc(mutSub);

  const relStart = editStart0 - wStart;
  const relWtEnd = wtEnd0 - wStart;
  const relMutEnd = mutEnd0 - wStart;

  const hits: MotifHitSummary[] = [];
  for (const m of getPwms()) {
    const wtScore = bestOverlapScore(wtSub, wtRc, relStart, relWtEnd, m);
    const mutScore = bestOverlapScore(mutSub, mutRc, relStart, relMutEnd, m);
    if (wtScore >= cutoff && wtScore - mutScore >= minDelta) {
      hits.push({ tf: m.name, matrixId: m.id, score: Math.round(wtScore * 100) / 100, effect: 'disrupts' });
    } else if (mutScore >= cutoff && mutScore - wtScore >= minDelta) {
      hits.push({ tf: m.name, matrixId: m.id, score: Math.round(mutScore * 100) / 100, effect: 'creates' });
    }
  }
  hits.sort((a, b) => b.score - a.score || a.tf.localeCompare(b.tf));
  return hits.slice(0, 3);
}
