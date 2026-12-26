import { useMemo, useState } from 'react';
import { downloadText } from '../lib/download';
import {
  LIVE_DESIGNER_DEMOS,
  designGuidesLive,
  epegRnasToFasta,
  guidesToOrderTsv,
  ucscBlatHg38Url,
  type LiveDesignMode,
} from '../lib/liveGuideDesigner';

const MODE_OPTIONS: { id: LiveDesignMode; label: string }[] = [
  { id: 'epigenetic', label: 'Epigenetic / CRISPRi / CRISPRa / CRISPRoff' },
  { id: 'base_abe', label: 'Base edit ABE (A>G / T>C)' },
  { id: 'base_cbe', label: 'Base edit CBE (C>T / G>A)' },
  { id: 'prime', label: 'Prime edit epegRNA + PE3' },
];

function readInitialGuideParams(): {
  seq: string;
  mode: LiveDesignMode;
  targetIdx: number;
  primeEdit: string;
  demoId: string;
} {
  const def = LIVE_DESIGNER_DEMOS[0];
  if (typeof window === 'undefined') {
    return { seq: def.sequence, mode: def.mode, targetIdx: def.targetIndex1, primeEdit: def.primeEdit, demoId: def.id };
  }
  const p = new URLSearchParams(window.location.search);
  const seqParam = (p.get('seq') || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (seqParam.length >= 26) {
    const mRaw = p.get('mode') || '';
    const mode: LiveDesignMode =
      mRaw === 'epigenetic' || mRaw === 'base_abe' || mRaw === 'base_cbe' || mRaw === 'prime'
        ? mRaw
        : 'base_abe';
    const tIdx = Math.max(1, Math.min(seqParam.length, Number(p.get('target')) || Math.ceil(seqParam.length / 2)));
    return {
      seq: seqParam,
      mode,
      targetIdx: tIdx,
      primeEdit: p.get('edit') || 'C',
      demoId: '',
    };
  }
  return { seq: def.sequence, mode: def.mode, targetIdx: def.targetIndex1, primeEdit: def.primeEdit, demoId: def.id };
}

export default function LiveGuidePanel() {
  const init = useMemo(() => readInitialGuideParams(), []);
  const [rawSeq, setRawSeq] = useState(init.seq);
  const [mode, setMode] = useState<LiveDesignMode>(init.mode);
  const [targetIdx, setTargetIdx] = useState<number>(init.targetIdx);
  const [primeEdit, setPrimeEdit] = useState<string>(init.primeEdit);
  const [includeCas12a, setIncludeCas12a] = useState(false);
  const [activeDemoId, setActiveDemoId] = useState<string>(init.demoId);
  const [copiedRank, setCopiedRank] = useState<number | null>(null);

  const result = useMemo(
    () => designGuidesLive(rawSeq, mode, targetIdx, includeCas12a, primeEdit),
    [rawSeq, mode, targetIdx, includeCas12a, primeEdit],
  );

  const activeDemo = LIVE_DESIGNER_DEMOS.find((d) => d.id === activeDemoId) ?? null;
  const hasEpeg = mode === 'prime' && result.guides.some((g) => Boolean(g.peEpegRna));

  const loadDemo = (demoId: string) => {
    const demo = LIVE_DESIGNER_DEMOS.find((d) => d.id === demoId);
    if (!demo) return;
    setActiveDemoId(demo.id);
    setRawSeq(demo.sequence);
    setMode(demo.mode);
    setTargetIdx(demo.targetIndex1);
    setPrimeEdit(demo.primeEdit);
  };

  const copyOligos = (rank: number, text: string) => {
    if (!navigator.clipboard) return;
    navigator.clipboard.writeText(text).then(() => {
      setCopiedRank(rank);
      setTimeout(() => setCopiedRank((prev) => (prev === rank ? null : prev)), 1600);
    }).catch(() => {});
  };

  return (
    <section aria-label="Browser-local live CRISPR guide and BsmBI oligo designer">
      <div className="enrich-card">
        <div className="enrich-form">
          <div className="field-head">
            <label htmlFor="guide-seq-input">Target DNA sequence (FASTA or raw 26 to 2,000 bp)</label>
            <span className="an-privacy-note">Client-side PAM, epegRNA &amp; JASPAR 2024 motif scan</span>
          </div>

          <div className="an-controls-row">
            <label>
              <span>Editor mode</span>
              <select
                aria-label="CRISPR editor mode"
                value={mode}
                onChange={(e) => setMode(e.target.value as LiveDesignMode)}
              >
                {MODE_OPTIONS.map((m) => (
                  <option key={m.id} value={m.id}>{m.label}</option>
                ))}
              </select>
            </label>

            <label>
              <span>Target nucleotide</span>
              <input
                type="number"
                min={1}
                max={Math.max(1, result.seq.length)}
                value={targetIdx}
                onChange={(e) => setTargetIdx(Math.max(1, Number(e.target.value) || 1))}
                style={{ width: 88 }}
              />
            </label>

            {mode === 'prime' && (
              <label>
                <span>Desired edit</span>
                <input
                  type="text"
                  aria-label="Desired prime edit"
                  value={primeEdit}
                  onChange={(e) => setPrimeEdit(e.target.value)}
                  placeholder="C, del:3, ins:GTA"
                  style={{ width: 120 }}
                />
              </label>
            )}

            <label>
              <span>GRCh38 example</span>
              <select
                aria-label="Load GRCh38 DNA example"
                value={activeDemoId}
                onChange={(e) => loadDemo(e.target.value)}
              >
                <option value="">Custom sequence</option>
                {LIVE_DESIGNER_DEMOS.map((d) => (
                  <option key={d.id} value={d.id}>{d.label}</option>
                ))}
              </select>
            </label>

            {mode === 'epigenetic' && (
              <label className="an-inline-check">
                <input
                  type="checkbox"
                  checked={includeCas12a}
                  onChange={(e) => setIncludeCas12a(e.target.checked)}
                />
                <span>Include Cas12a (TTTV)</span>
              </label>
            )}
          </div>

          <textarea
            id="guide-seq-input"
            rows={4}
            value={rawSeq}
            onChange={(e) => {
              setRawSeq(e.target.value);
              setActiveDemoId('');
            }}
            placeholder="Paste 26 to 2,000 bp of human DNA sequence (A, C, G, T)..."
          />

          <div className="enrich-actions-row">
            <span className="an-seq-status">
              Cleaned length: <strong>{result.seq.length} bp</strong>
              {result.seq.length >= targetIdx ? ` | nt ${targetIdx} = ${result.seq[targetIdx - 1]}` : ''}
              {result.editLabel ? ` (${result.editLabel})` : ''}
            </span>
            <div style={{ display: 'flex', flexWrap: 'wrap', gap: 8, marginLeft: 'auto' }}>
              {hasEpeg && (
                <button
                  type="button"
                  className="btn-quiet"
                  onClick={() =>
                    downloadText(
                      'halo-prime-epegrna-pe3.fasta',
                      epegRnasToFasta(result.guides, activeDemoId || 'custom_locus', result.editLabel),
                      'text/plain;charset=utf-8',
                    )
                  }
                >
                  Download epegRNA + PE3 (.fasta)
                </button>
              )}
              <button
                type="button"
                className="btn-primary"
                disabled={result.guides.length === 0}
                onClick={() =>
                  downloadText(
                    'halo-crispr-bsmbi-oligos.tsv',
                    guidesToOrderTsv(result.guides, activeDemoId || 'custom_locus'),
                    'text/tab-separated-values;charset=utf-8',
                  )
                }
              >
                Download IDT Oligos (.tsv)
              </button>
            </div>
          </div>
        </div>

        {activeDemo && (
          <div className="demo-note">
            <span>
              <strong>Example sequence:</strong> {activeDemo.label}. {activeDemo.citation}
            </span>
          </div>
        )}
      </div>

      <div className="enrich-results">
        <div className="enrich-summary">
          <p className="enrich-status">{result.note}</p>
        </div>

        {result.guides.length > 0 && (
          <div className="table-scroll" style={{ marginTop: 14 }}>
            <table className="data-table" aria-label="Designed CRISPR guides and BsmBI cloning oligos">
              <thead>
                <tr>
                  <th>#</th>
                  <th>Spacer (20 nt) &amp; PAM</th>
                  <th>Window, epegRNA &amp; JASPAR TF Impact</th>
                  <th>GC / Score</th>
                  <th>Cloning Oligos / epegRNA</th>
                </tr>
              </thead>
              <tbody>
                {result.guides.map((g) => (
                  <tr key={`${g.rank}-${g.spacer}-${g.pam}`}>
                    <td><strong>{g.rank}</strong></td>
                    <td>
                      <span style={{ whiteSpace: 'nowrap' }}>
                        <code className="an-spacer">
                          {g.spacer.split('').map((ch, idx) => {
                            const p1 = idx + 1;
                            const isT = g.targetPosInSpacer === p1;
                            const isB = g.bystanderPositions.includes(p1);
                            return (
                              <span
                                key={p1}
                                className={isT ? 'nt-target' : isB ? 'nt-byst' : undefined}
                              >
                                {ch}
                              </span>
                            );
                          })}
                        </code>{' '}
                        <code className="an-pam">{g.pam}</code>
                      </span>
                      <small>Strand {g.strand}, cut at nt {g.cutIndex1}{g.hasPolyT ? ' (contains TTTT)' : ''}</small>
                    </td>
                    <td>
                      <strong>{g.cas}</strong>
                      <small>
                        {g.targetPosInSpacer != null
                          ? `Target nt ${g.targetPosInSpacer}, ${g.bystanders ?? 0} bystander(s)`
                          : g.pePbs13
                            ? `Nick ${g.peNickDist} bp | PBS13: ${g.pePbs13}${g.peRtt ? ` | RTT (${g.peRtt.length} nt): ${g.peRtt}` : ''}`
                            : `Distance ${g.peNickDist ?? 0} bp from target`}
                      </small>
                      {g.pe3Nick && (
                        <small style={{ color: '#166534' }}>
                          PE3 nick (+{g.pe3Nick.distBp} bp, {g.pe3Nick.strand}): <code>{g.pe3Nick.spacer}</code> [{g.pe3Nick.pam}]
                        </small>
                      )}
                      {g.motifImpacts.length > 0 && (
                        <small style={{ color: '#4338ca' }}>
                          JASPAR 2024:{' '}
                          {g.motifImpacts
                            .map((m) => `${m.effect === 'blocks' ? 'blocks' : m.effect === 'disrupts' ? 'disrupts' : 'creates'} ${m.tf}`)
                            .join(', ')}
                        </small>
                      )}
                      {g.spliceImpact && (
                        <small style={{ color: '#b45309', fontWeight: 600 }}>
                          Splice check: {g.spliceImpact}
                        </small>
                      )}
                    </td>
                    <td>
                      <strong>{g.score.toFixed(0)}</strong>
                      <small>{g.gcPct.toFixed(0)}% GC</small>
                      {g.specificityNote && (
                        <small style={{ color: g.specificityClean ? '#15803d' : '#b45309' }}>
                          {g.specificityNote}
                        </small>
                      )}
                    </td>
                    <td>
                      <div className="an-oligo-cell">
                        <code>Fwd: {g.oligoBsmbiFwd}</code>
                        <code>Rev: {g.oligoBsmbiRev}</code>
                        <div style={{ display: 'flex', flexWrap: 'wrap', gap: '4px 12px' }}>
                          <button
                            type="button"
                            className="link-btn"
                            style={{ fontSize: '.76rem', whiteSpace: 'nowrap' }}
                            onClick={() => copyOligos(g.rank, `Fwd\t${g.oligoBsmbiFwd}\nRev\t${g.oligoBsmbiRev}`)}
                          >
                            {copiedRank === g.rank ? 'Copied' : 'Copy Fwd + Rev'}
                          </button>
                          {g.peEpegRna && (
                            <button
                              type="button"
                              className="link-btn"
                              style={{ fontSize: '.76rem', whiteSpace: 'nowrap' }}
                              onClick={() => copyOligos(g.rank * 100, g.peEpegRna!)}
                            >
                              {copiedRank === g.rank * 100 ? 'Copied epegRNA' : `Copy epegRNA (${g.peEpegRna.length} nt)`}
                            </button>
                          )}
                          <a
                            href={ucscBlatHg38Url(g.spacer, g.pam)}
                            target="_blank"
                            rel="noreferrer"
                            style={{ fontSize: '.76rem', whiteSpace: 'nowrap' }}
                            title="Run whole-genome 3-Gb GRCh38 BLAT alignment on UCSC Genome Browser"
                          >
                            Check hg38
                          </a>
                        </div>
                      </div>
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        )}
      </div>
    </section>
  );
}
