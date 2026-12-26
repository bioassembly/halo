import { useEffect, useState } from 'react';
import { api, type CrossSourceIndex, type GeneDnaLocus } from '../lib/api';
import { REGIME_META, type GenomicRegimeKey } from '../lib/dnaPlanner';
import { downloadText } from '../lib/download';
import { ucscBlatHg38Url } from '../lib/liveGuideDesigner';
import { entityPath, sitePath } from '../lib/site';
import {
  DEMO_CPG_CITATION,
  DEMO_VCF_CITATION,
  analyzeVariantsLocal,
  vcfReportToTsv,
  type VcfAnalysisReport,
} from '../lib/vcfAnalyzer';

export default function VcfAnalyzerPanel() {
  const [cross, setCross] = useState<CrossSourceIndex | null>(null);
  const [loci, setLoci] = useState<Record<string, GeneDnaLocus> | null>(null);
  const [loadErr, setLoadErr] = useState<string | null>(null);

  const [rawText, setRawText] = useState('');
  const [dragOver, setDragOver] = useState(false);
  const [demoMode, setDemoMode] = useState<'none' | 'vcf' | 'cpg'>('none');
  const [fileLabel, setFileLabel] = useState('');
  const [report, setReport] = useState<VcfAnalysisReport | null>(null);
  const [copiedKey, setCopiedKey] = useState('');

  useEffect(() => {
    let active = true;
    Promise.all([api.crossSource(), api.dnaLoci()])
      .then(([cs, dl]) => {
        if (!active) return;
        setCross(cs);
        setLoci(dl);
      })
      .catch((e) => {
        if (active) setLoadErr(String(e));
      });
    return () => { active = false; };
  }, []);

  const runAnalysis = (text: string) => {
    if (!cross || !loci) return;
    setReport(analyzeVariantsLocal(text, cross, loci));
  };

  const handleLoadDemo = (kind: 'vcf' | 'cpg') => {
    const payload = kind === 'vcf' ? DEMO_VCF_CITATION.vcf : DEMO_CPG_CITATION.text;
    setRawText(payload);
    setDemoMode(kind);
    setFileLabel('');
    if (cross && loci) {
      setReport(analyzeVariantsLocal(payload, cross, loci));
    }
  };

  const handleFile = (file: File | null | undefined) => {
    if (!file) return;
    setDemoMode('none');
    setFileLabel(file.name);
    const reader = new FileReader();
    reader.onload = () => {
      const content = String(reader.result || '');
      setRawText(content);
      if (cross && loci) setReport(analyzeVariantsLocal(content, cross, loci));
    };
    reader.readAsText(file);
  };

  const copySeq = (key: string, value: string) => {
    if (!navigator.clipboard) return;
    navigator.clipboard.writeText(value).then(() => {
      setCopiedKey(key);
      setTimeout(() => setCopiedKey((prev) => (prev === key ? '' : prev)), 1600);
    }).catch(() => {});
  };

  if (loadErr) return <p role="alert">Could not load GRCh38 reference index: {loadErr}</p>;
  const ready = Boolean(cross && loci);

  return (
    <section aria-label="Browser-local VCF and variant aging analyzer">
      <div className="enrich-card">
        <div className="enrich-form">
          <div className="field-head">
            <label htmlFor="vcf-input">GRCh38 VCF, coordinates, rsIDs, or Illumina CpG probes</label>
            <span className="an-privacy-note">Runs 100% locally in your browser (zero server upload)</span>
          </div>

          <label
            className={`deg-dropzone${dragOver ? ' is-drag' : ''}`}
            onDragOver={(e) => { e.preventDefault(); setDragOver(true); }}
            onDragLeave={() => setDragOver(false)}
            onDrop={(e) => {
              e.preventDefault();
              setDragOver(false);
              handleFile(e.dataTransfer.files?.[0]);
            }}
          >
            <input
              type="file"
              accept=".vcf,.txt,.tsv,.csv"
              style={{ display: 'none' }}
              onChange={(e) => handleFile(e.target.files?.[0])}
            />
            <strong>{fileLabel ? `Loaded: ${fileLabel}` : 'Drop a .vcf or CpG methylation file here, or click to choose'}</strong>
            <span>Accepts GRCh38 VCFv4.2, chr:pos ref&gt;alt lines, rsIDs, or Illumina cg######## probe lists (add a beta column 0..1 to score Ying 2024 DamAge &amp; AdaptAge)</span>
          </label>

          <textarea
            id="vcf-input"
            rows={6}
            value={rawText}
            onChange={(e) => {
              setRawText(e.target.value);
              setDemoMode('none');
            }}
            placeholder={'chr1:156138708 C>T\nrs429358\ncg07491249'}
          />

          <div className="enrich-actions-row">
            <button
              type="button"
              className="btn-primary"
              disabled={!ready || !rawText.trim()}
              onClick={() => runAnalysis(rawText)}
            >
              {ready ? 'Analyze variants & CpGs' : 'Loading GRCh38 index...'}
            </button>
            <button
              type="button"
              className="btn-quiet"
              disabled={!ready}
              onClick={() => handleLoadDemo('vcf')}
            >
              Try demo VCF
            </button>
            <button
              type="button"
              className="btn-quiet"
              disabled={!ready}
              onClick={() => handleLoadDemo('cpg')}
            >
              Try demo CpGs
            </button>
            {rawText.trim() && (
              <button
                type="button"
                className="btn-quiet clear-btn"
                onClick={() => {
                  setRawText('');
                  setFileLabel('');
                  setDemoMode('none');
                  setReport(null);
                }}
              >
                Clear
              </button>
            )}
          </div>
        </div>

        {demoMode !== 'none' && (
          <div className="demo-note">
            <span>
              <strong>Demo dataset:</strong>{' '}
              {demoMode === 'vcf'
                ? `${DEMO_VCF_CITATION.title}. ${DEMO_VCF_CITATION.citation}`
                : `${DEMO_CPG_CITATION.title}. ${DEMO_CPG_CITATION.citation}`}
            </span>
          </div>
        )}
      </div>

      {report && (
        <div className="enrich-results">
          <div className="enrich-summary">
            <div>
              <p className="enrich-status">
                Matched <strong>{report.matchedCount}</strong> of <strong>{report.totalParsed}</strong> inputs across <strong>{report.uniqueGenes}</strong> HALO aging gene{report.uniqueGenes === 1 ? '' : 's'}
              </p>
              <p className="enrich-sub">
                ClinVar: {report.clinvarMatches}, LongevityMap: {report.longevityMatches}, Aging CpGs: {report.cpgMatches}
                {(report.damageCpgHits > 0 || report.adaptCpgHits > 0)
                  ? ` (Ying 2024: ${report.damageCpgHits} DamAge, ${report.adaptCpgHits} AdaptAge)`
                  : ''}, ENCODE cCREs: {report.ccreOverlaps}, Somatic drivers: {report.somaticDriverHits}, Safe Editable: {report.safeEditableHits}, Guide-ready: {report.guideReadyHits}.
              </p>
              {report.clockSummary && (
                <p className="enrich-sub" style={{ color: '#0f172a', marginTop: 4 }}>
                  <strong>Ying 2024 Causal Clocks (browser-local):</strong>{' '}
                  DamAge {report.clockSummary.damageMatched}/{report.clockSummary.damageTotal} probes
                  {report.clockSummary.damageFullYears != null
                    ? ` = ${report.clockSummary.damageFullYears} yr`
                    : report.clockSummary.damagePartialSum != null
                      ? ` (partial weighted sum ${report.clockSummary.damagePartialSum >= 0 ? '+' : ''}${report.clockSummary.damagePartialSum})`
                      : ''}
                  {' | '}
                  AdaptAge {report.clockSummary.adaptMatched}/{report.clockSummary.adaptTotal} probes
                  {report.clockSummary.adaptFullYears != null
                    ? ` = ${report.clockSummary.adaptFullYears} yr`
                    : report.clockSummary.adaptPartialSum != null
                      ? ` (partial weighted sum ${report.clockSummary.adaptPartialSum >= 0 ? '+' : ''}${report.clockSummary.adaptPartialSum})`
                      : ''}
                  {report.clockSummary.causageFullYears != null
                    ? ` | CausAge = ${report.clockSummary.causageFullYears} yr`
                    : report.clockSummary.causageMatched > 0
                      ? ` | CausAge ${report.clockSummary.causageMatched}/${report.clockSummary.causageTotal} probes`
                      : ''}
                </p>
              )}
            </div>
            <div className="summary-tools">
              <button
                type="button"
                className="btn-quiet"
                disabled={report.hits.length === 0}
                onClick={() => downloadText('halo-vcf-aging-report.tsv', vcfReportToTsv(report), 'text/tab-separated-values;charset=utf-8')}
              >
                Download TSV
              </button>
            </div>
          </div>

          {report.hits.length === 0 ? (
            <p className="section-note" style={{ marginTop: 14 }}>
              No variants overlapped HALO&apos;s 1,060 human aging gene loci (+-10 kb on GRCh38). Verify your coordinates use GRCh38 (hg38).
            </p>
          ) : (
            <div className="table-scroll" style={{ marginTop: 14 }}>
              <table className="data-table" aria-label="Annotated GRCh38 aging variants">
                <thead>
                  <tr>
                    <th>Variant / Probe</th>
                    <th>Gene &amp; Regime</th>
                    <th>Region &amp; ENCODE cCRE</th>
                    <th>GRCh38 Guide</th>
                    <th>Aging &amp; Safety Context</th>
                  </tr>
                </thead>
                <tbody>
                  {report.hits.map((h, idx) => {
                    const rm = REGIME_META[(h.regime in REGIME_META ? h.regime : 'peripheral') as GenomicRegimeKey];
                    const rowKey = `${h.input.rawId}-${idx}`;
                    const g = h.guide;
                    return (
                      <tr key={rowKey}>
                        <td>
                          <strong>{h.input.rawId}</strong>
                          {h.input.beta != null && <small>beta = {h.input.beta.toFixed(2)}</small>}
                          {h.input.chrom && h.input.pos != null && (
                            <small>
                              chr{h.input.chrom}:{h.input.pos.toLocaleString('en-US')}
                              {h.input.ref && h.input.alt ? ` ${h.input.ref}>${h.input.alt}` : ''}
                            </small>
                          )}
                        </td>
                        <td>
                          <a href={h.geneId ? entityPath(h.geneId) : sitePath(`dna/?gene=${encodeURIComponent(h.symbol)}`)}>
                            <strong>{h.symbol}</strong>
                          </a>
                          <small style={{ color: rm.color, fontWeight: 600 }}>{rm.short}</small>
                          <small>
                            <a href={sitePath(`dna/?gene=${encodeURIComponent(h.symbol)}`)}>Locus map</a>
                            {h.loeuf != null ? ` (LOEUF ${h.loeuf.toFixed(2)})` : ''}
                          </small>
                        </td>
                        <td>
                          <div>{h.regionLabel}</div>
                          {h.matchedCcre && (
                            <small>{h.matchedCcre.acc} ({h.matchedCcre.cls})</small>
                          )}
                        </td>
                        <td>
                          {g && g.spacer ? (
                            <div>
                              <span style={{ whiteSpace: 'nowrap' }}>
                                <code style={{ fontSize: '.78rem' }}>{g.spacer}</code>{' '}
                                <code style={{ fontSize: '.76rem', color: '#0369a1' }}>{g.pam}</code>
                              </span>
                              <small>
                                {g.mode.split('_')[0]} ({g.cas}
                                {g.bystanders != null ? `, ${g.bystanders} byst.` : g.pe_nick != null ? `, nick ${g.pe_nick} bp` : ''})
                                {' '}
                                <button
                                  type="button"
                                  className="link-btn"
                                  style={{ fontSize: '.76rem' }}
                                  onClick={() => copySeq(rowKey, `${g.spacer}\t${g.pam}`)}
                                >
                                  {copiedKey === rowKey ? 'Copied' : 'Copy'}
                                </button>
                                {' | '}
                                <a href={ucscBlatHg38Url(g.spacer, g.pam)} target="_blank" rel="noreferrer" style={{ fontSize: '.76rem' }}>
                                  Check hg38
                                </a>
                              </small>
                            </div>
                          ) : h.epiGuide ? (
                            <div>
                              <span style={{ whiteSpace: 'nowrap' }}>
                                <code style={{ fontSize: '.78rem' }}>{h.epiGuide.spacer}</code>{' '}
                                <code style={{ fontSize: '.76rem', color: '#0369a1' }}>{h.epiGuide.pam}</code>
                              </span>
                              <small>
                                {h.epiGuide.modality} ({h.epiGuide.dist_bp} bp){' '}
                                <button
                                  type="button"
                                  className="link-btn"
                                  style={{ fontSize: '.76rem' }}
                                  onClick={() => copySeq(rowKey, `Fwd\t${h.epiGuide!.oligo_fwd}\nRev\t${h.epiGuide!.oligo_rev}`)}
                                >
                                  {copiedKey === rowKey ? 'Copied oligos' : 'Copy BsmBI oligos'}
                                </button>
                                {' | '}
                                <a href={ucscBlatHg38Url(h.epiGuide.spacer, h.epiGuide.pam)} target="_blank" rel="noreferrer" style={{ fontSize: '.76rem' }}>
                                  Check hg38
                                </a>
                              </small>
                            </div>
                          ) : (
                            <small>No precomputed guide</small>
                          )}
                        </td>
                        <td>
                          <div>{h.summary}</div>
                          <small>
                            {h.scOrgans.length > 0 ? `Aging SC organs (${h.scOrgans.length}/6): ${h.scOrgans.join(', ')}` : '0/6 SC organs'}
                            {h.somaticTissues.length > 0 ? ` | Somatic: ${h.somaticTissues.join(', ')}` : ''}
                            {h.saspRisk !== 'Not tested' ? ` | CRISPRi: ${h.saspRisk}` : ''}
                          </small>
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          )}

          {report.unmatchedCount > 0 && (
            <details className="unmatched-details" style={{ marginTop: 12 }}>
              <summary>{report.unmatchedCount} variant(s) outside HALO&apos;s 1,060 GRCh38 aging loci</summary>
              <p>{report.unmatchedSample.join(', ')}{report.unmatchedCount > report.unmatchedSample.length ? ', ...' : ''}</p>
            </details>
          )}
        </div>
      )}
    </section>
  );
}
