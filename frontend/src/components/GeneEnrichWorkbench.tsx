import { useEffect, useMemo, useRef, useState, type ChangeEvent, type DragEvent } from 'react';
import { api, type CrossSourceIndex, type MapSnapshot } from '../lib/api';
import { countLabel } from '../lib/assays';
import {
  parseDegTable,
  splitDegSignature,
  type ParsedDegTable,
} from '../lib/degParser';
import { downloadText } from '../lib/download';
import {
  buildEnrichmentDossierMarkdown,
  buildSignatureDossierMarkdown,
  computeBidirectionalSignature,
  computeGeneSetEnrichment,
  computeMultiOmicEnrichment,
  formatClinicalStage,
  formatCompoundName,
  parseGeneInput,
  type EnrichmentRow,
} from '../lib/enrichment';
import { buildSubnetworkGraphML, type GraphMLEdge, type GraphMLNode } from '../lib/graphml';
import {
  DrugImpactChart,
  EnrichmentDotPlot,
  InterventionAlignmentChart,
  SubnetworkDiagram,
  type DotPlotItem,
} from './EnrichVisuals';
import { atlasSelectionPath, entityPath, genePairPath, sitePath } from '../lib/site';

function formatGeneSample(genes: string[], max = 6) {
  if (genes.length <= max) return genes.join(', ');
  return `${genes.slice(0, max).join(', ')} (+${genes.length - max} more)`;
}

function formatP(value: number) {
  if (value >= 0.01) return value.toFixed(3);
  if (value >= 0.0001) return value.toFixed(4);
  return value.toExponential(2);
}

function serializeTsv(rows: (string | number | null | undefined)[][]) {
  return rows.map(fields => fields.map(v => {
    const s = v == null ? '' : String(v);
    return /[\t\n\r"]/.test(s) ? '"' + s.replaceAll('"', '""') + '"' : s;
  }).join('\t')).join('\n') + '\n';
}

const paperUrl = (pmid: string) => 'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(pmid) + '/';

interface DemoNotice {
  summary: string;
  cite: string;
  doi: string;
  fileHref: string;
  fileName: string;
}

export default function GeneEnrichWorkbench() {
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [map, setMap] = useState<MapSnapshot>();
  const [failed, setFailed] = useState(false);
  const [tab, setTab] = useState<'single' | 'signature'>('single');
  const [singleView, setSingleView] = useState<'pathways' | 'drugs' | 'network'>('pathways');
  const [sigView, setSigView] = useState<'drugs' | 'regulators' | 'pathways'>('drugs');
  const [input, setInput] = useState('');
  const [submitted, setSubmitted] = useState<string[]>([]);
  const [upInput, setUpInput] = useState('');
  const [downInput, setDownInput] = useState('');
  const [submittedSig, setSubmittedSig] = useState<{ up: string[]; down: string[] } | null>(null);
  const geneFileRef = useRef<HTMLInputElement>(null);
  const degFileRef = useRef<HTMLInputElement>(null);
  const exportMenuRef = useRef<HTMLDetailsElement>(null);
  const sigExportMenuRef = useRef<HTMLDetailsElement>(null);
  const [dragGene, setDragGene] = useState(false);
  const [dragDeg, setDragDeg] = useState(false);
  const [degFile, setDegFile] = useState<{ name: string; table: ParsedDegTable } | null>(null);
  const [degError, setDegError] = useState('');
  const [degGeneCol, setDegGeneCol] = useState(0);
  const [degLfcCol, setDegLfcCol] = useState(1);
  const [degPCol, setDegPCol] = useState(-1);
  const [minAbsLfc, setMinAbsLfc] = useState(0.5);
  const [maxPadj, setMaxPadj] = useState(0.05);
  const [drugScope, setDrugScope] = useState<'clinical' | 'all'>('clinical');
  const [excludeHighRisk, setExcludeHighRisk] = useState(false);
  const [demoNote, setDemoNote] = useState<DemoNotice | null>(null);
  const [sigSourceLabel, setSigSourceLabel] = useState<string | null>(null);

  useEffect(() => {
    let active = true;
    Promise.all([api.crossSource(), api.map().catch(() => undefined)])
      .then(([cs, mp]) => {
        if (!active) return;
        setCross(cs);
        setMap(mp);
      })
      .catch(() => { if (active) setFailed(true); });
    const params = new URLSearchParams(location.search);
    if (params.get('mode') === 'signature') {
      setTab('signature');
      const u = params.get('up')?.trim() ?? '';
      const d = params.get('down')?.trim() ?? '';
      if (u || d) {
        setUpInput(u);
        setDownInput(d);
        setSubmittedSig({ up: parseGeneInput(u), down: parseGeneInput(d) });
        const lbl = params.get('label')?.trim();
        if (lbl) setSigSourceLabel(lbl);
      }
    } else {
      const initial = params.get('genes')?.trim();
      if (initial) {
        setInput(initial);
        setSubmitted(parseGeneInput(initial));
      }
    }
    return () => { active = false; };
  }, []);

  const switchTab = (next: 'single' | 'signature') => {
    setTab(next);
    setDemoNote(null);
    const url = new URL(location.href);
    if (next === 'signature') url.searchParams.set('mode', 'signature');
    else url.searchParams.delete('mode');
    history.replaceState(null, '', url);
  };

  const runAnalysis = (text: string) => {
    const parsed = parseGeneInput(text);
    setInput(text);
    setSubmitted(parsed);
    const url = new URL(location.href);
    url.searchParams.delete('mode');
    if (parsed.length && parsed.length <= 60) url.searchParams.set('genes', parsed.join(','));
    else url.searchParams.delete('genes');
    history.replaceState(null, '', url);
  };

  const runSignature = (uText: string, dText: string) => {
    const up = parseGeneInput(uText);
    const down = parseGeneInput(dText);
    setUpInput(uText);
    setDownInput(dText);
    setSubmittedSig(up.length || down.length ? { up, down } : null);
    if (!up.length && !down.length) setSigSourceLabel(null);
    const url = new URL(location.href);
    url.searchParams.set('mode', 'signature');
    if (up.length && up.length <= 40) url.searchParams.set('up', up.join(','));
    else url.searchParams.delete('up');
    if (down.length && down.length <= 40) url.searchParams.set('down', down.join(','));
    else url.searchParams.delete('down');
    history.replaceState(null, '', url);
  };

  const degPreview = useMemo(() => {
    if (!degFile) return null;
    return splitDegSignature(degFile.table, {
      geneCol: degGeneCol,
      lfcCol: degLfcCol,
      pCol: degPCol,
      minAbsLfc,
      maxPadj,
    });
  }, [degFile, degGeneCol, degLfcCol, degPCol, minAbsLfc, maxPadj]);

  // Keep DEG boxes and results synced automatically when column mapping or cutoffs change.
  const applyDegSplit = (
    table: ParsedDegTable,
    cols: { geneCol: number; lfcCol: number; pCol: number; minAbsLfc: number; maxPadj: number },
  ) => {
    const split = splitDegSignature(table, cols);
    runSignature(split.up.join(', '), split.down.join(', '));
  };

  const loadDegText = (name: string, raw: string) => {
    const parsed = parseDegTable(raw);
    if ('error' in parsed) {
      setDegError(parsed.error);
      setDegFile(null);
      return;
    }
    setDegError('');
    setDegFile({ name, table: parsed });
    setDegGeneCol(parsed.detectedGeneCol);
    setDegLfcCol(parsed.detectedLfcCol);
    setDegPCol(parsed.detectedPCol);
    applyDegSplit(parsed, {
      geneCol: parsed.detectedGeneCol,
      lfcCol: parsed.detectedLfcCol,
      pCol: parsed.detectedPCol,
      minAbsLfc,
      maxPadj,
    });
  };

  const readGeneFile = (file: File) => {
    setDemoNote(null);
    const reader = new FileReader();
    reader.onload = () => {
      const genesOnly = parseGeneInput(String(reader.result ?? '')).join(', ');
      runAnalysis(genesOnly);
    };
    reader.readAsText(file);
  };

  const readDegFile = (file: File) => {
    setDemoNote(null);
    const reader = new FileReader();
    reader.onload = () => loadDegText(file.name, String(reader.result ?? ''));
    reader.onerror = () => setDegError('Unable to read the selected file.');
    reader.readAsText(file);
  };

  const handleGeneFileChange = (e: ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (file) readGeneFile(file);
    e.target.value = '';
  };

  const handleDegFileChange = (e: ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (file) readDegFile(file);
    e.target.value = '';
  };

  const handleGeneDrop = (e: DragEvent<HTMLTextAreaElement>) => {
    e.preventDefault();
    setDragGene(false);
    const file = e.dataTransfer.files?.[0];
    if (file) readGeneFile(file);
  };

  const handleDegDrop = (e: DragEvent<HTMLDivElement>) => {
    e.preventDefault();
    setDragDeg(false);
    const file = e.dataTransfer.files?.[0];
    if (file) readDegFile(file);
  };

  const loadDemoGeneList = async () => {
    try {
      const resp = await fetch(sitePath('demo/saul2022_senmayo_sasp.txt'));
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      const raw = await resp.text();
      runAnalysis(parseGeneInput(raw).join(', '));
      setDemoNote({
        summary: '125-gene human SenMayo SASP panel',
        cite: 'Saul et al. (2022), Nature Communications (CC BY 4.0)',
        doi: '10.1038/s41467-022-32552-1',
        fileHref: sitePath('demo/saul2022_senmayo_sasp.txt'),
        fileName: 'saul2022_senmayo_sasp.txt',
      });
    } catch {
      setDemoNote(null);
    }
  };

  const loadDemoDeg = async () => {
    try {
      const resp = await fetch(sitePath('demo/peters2015_human_blood_aging_deg.csv'));
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      const text = await resp.text();
      loadDegText('peters2015_human_blood_aging_deg.csv', text);
      setDemoNote({
        summary: '122 human whole-blood aging DEGs (N=14,983)',
        cite: 'Peters et al. (2015), Nature Communications (CC BY 4.0)',
        doi: '10.1038/ncomms9570',
        fileHref: sitePath('demo/peters2015_human_blood_aging_deg.csv'),
        fileName: 'peters2015_human_blood_aging_deg.csv',
      });
    } catch {
      setDegError('Could not load the published Peters et al. (2015) demo CSV.');
      setDemoNote(null);
    }
  };

  const result = useMemo(
    () => (cross && submitted.length ? computeGeneSetEnrichment(submitted, cross, map) : undefined),
    [cross, map, submitted],
  );

  const sigResult = useMemo(
    () => (cross && submittedSig ? computeBidirectionalSignature(submittedSig.up, submittedSig.down, cross, map) : undefined),
    [cross, map, submittedSig],
  );

  const multiOmicRows = useMemo(
    () => (cross && result ? computeMultiOmicEnrichment(cross, result.matched_genes.map(g => g.symbol)) : []),
    [cross, result],
  );

  const sigMultiOmicRows = useMemo(() => {
    if (!cross || !sigResult) return [];
    const sigSyms = [...new Set([
      ...sigResult.up_enrichment.senescence.flatMap(r => r.genes),
      ...sigResult.down_enrichment.senescence.flatMap(r => r.genes),
      ...sigResult.up_enrichment.processes.flatMap(r => r.genes),
      ...sigResult.down_enrichment.processes.flatMap(r => r.genes),
    ])];
    return computeMultiOmicEnrichment(cross, sigSyms);
  }, [cross, sigResult]);

  const closeExportMenu = () => {
    if (exportMenuRef.current) exportMenuRef.current.open = false;
  };

  const exportMatchedTsv = () => {
    if (!result) return;
    closeExportMenu();
    const procNames = new Map((cross?.processes ?? []).map(p => [p.id, p.name]));
    const header = ['symbol', 'ncbi_gene_id', 'cellage_effect', 'cellage_cancer', 'genage_basis', 'biogrid_partners', 'reaction_count', 'reactome_processes'];
    const body = result.matched_genes.map(g => [
      g.symbol,
      Object.entries(cross?.gene_profiles ?? {}).find(([, p]) => p.id === g.id)?.[0] ?? '',
      g.cellage_effect ?? '',
      g.cellage_cancer ?? '',
      g.genage_basis ?? '',
      g.biogrid_partners,
      g.reaction_count,
      g.processes.map(pid => procNames.get(pid) ?? pid).join('|'),
    ]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-enrichment-genes.tsv');
  };

  const exportSubnetworkGraphML = () => {
    if (!result || !cross) return;
    closeExportMenu();
    const entrezById = new Map(Object.entries(cross.gene_profiles).map(([entrez, p]) => [p.id, entrez]));
    const idBySym = new Map(result.matched_genes.map(g => [g.symbol, g.id]));
    const nodes: GraphMLNode[] = result.matched_genes.map(g => ({
      id: g.id,
      symbol: g.symbol,
      entrez: entrezById.get(g.id) ?? '',
      role: 'matched_gene',
      cellage_effect: g.cellage_effect ?? '',
      clinical_stage: g.clinical?.max_clinical_stage ?? '',
    }));
    const edges: GraphMLEdge[] = [
      ...result.internal_causal_edges.map(e => ({
        source: e.from_id,
        target: e.to_id,
        source_layer: 'SIGNOR_causal',
        polarity: e.polarity,
        mechanisms: e.mechanisms.join('|'),
        residues: e.residues.join('|'),
        pmids: e.pmids.join('|'),
      })),
      ...result.internal_physical_pairs
        .map(p => {
          const s = idBySym.get(p.genes[0]);
          const t = idBySym.get(p.genes[1]);
          return s && t ? {
            source: s,
            target: t,
            source_layer: 'BioGRID_physical',
            polarity: 'undirected',
            mechanisms: `${p.assays} assays across ${p.papers} papers`,
          } : null;
        })
        .filter((e): e is NonNullable<typeof e> => e !== null),
    ];
    const xml = buildSubnetworkGraphML('halo_enriched_subnetwork', nodes, edges, true);
    downloadText(xml, 'application/graphml+xml;charset=utf-8', 'halo-enriched-subnetwork.graphml');
  };

  if (failed) {
    return <p role="alert">Unable to load the HALO index. <a href={sitePath('enrich/')}>Retry</a></p>;
  }

  const clinGenes = result
    ? result.matched_genes.filter(g => (g.clinical?.clinical_drug_count ?? 0) > 0 || (g.clinical?.clinvar_count ?? 0) > 0)
    : [];

  return <div className="enrich-shell">
    <div className="enrich-card">
      <div className="mode-switch" role="tablist" aria-label="Input mode">
        <button type="button" role="tab" aria-selected={tab === 'single'} onClick={() => switchTab('single')}>
          Gene list
        </button>
        <button type="button" role="tab" aria-selected={tab === 'signature'} onClick={() => switchTab('signature')}>
          Up / Down DEG
        </button>
      </div>

      {tab === 'single' ? (
        <form className="enrich-form" onSubmit={e => { e.preventDefault(); setDemoNote(null); runAnalysis(input); }}>
          <input
            ref={geneFileRef}
            type="file"
            accept=".txt,.csv,.tsv,text/plain,text/csv"
            aria-label="Upload gene list file"
            onChange={handleGeneFileChange}
            hidden
          />
          <div className="field-head">
            <label htmlFor="enrich-input">Gene symbols, aliases, or NCBI Gene IDs</label>
            <button type="button" className="link-btn" disabled={!cross} onClick={() => geneFileRef.current?.click()}>
              Upload file (.txt, .csv)
            </button>
          </div>
          <textarea
            id="enrich-input"
            className={dragGene ? 'is-drag' : undefined}
            rows={4}
            placeholder="Paste or drop a gene list (for example: TP53, CDKN1A, IL6, MTOR, FOXO3, BECN1)"
            value={input}
            onChange={e => setInput(e.target.value)}
            onDragOver={e => { e.preventDefault(); setDragGene(true); }}
            onDragLeave={() => setDragGene(false)}
            onDrop={handleGeneDrop}
            spellCheck={false}
          />
          <div className="enrich-actions-row">
            <button type="submit" className="btn-primary" disabled={!cross || !input.trim()}>Analyze</button>
            <button
              type="button"
              className="btn-quiet"
              disabled={!cross}
              onClick={() => void loadDemoGeneList()}
            >
              Try demo
            </button>
            {(input.trim() || submitted.length > 0) && (
              <button
                type="button"
                className="link-btn clear-btn"
                onClick={() => { setDemoNote(null); runAnalysis(''); }}
              >
                Clear
              </button>
            )}
          </div>
        </form>
      ) : (
        <form className="enrich-form" onSubmit={e => { e.preventDefault(); setDemoNote(null); runSignature(upInput, downInput); }}>
          <input
            ref={degFileRef}
            type="file"
            accept=".csv,.tsv,.txt,text/csv,text/tab-separated-values,text/plain"
            aria-label="Import DESeq2, edgeR, limma, or Scanpy DEG table"
            onChange={handleDegFileChange}
            hidden
          />
          {!degFile ? (
            <div
              className={`deg-dropzone${dragDeg ? ' is-drag' : ''}`}
              role="button"
              tabIndex={0}
              onClick={() => cross && degFileRef.current?.click()}
              onKeyDown={e => { if ((e.key === 'Enter' || e.key === ' ') && cross) { e.preventDefault(); degFileRef.current?.click(); } }}
              onDragOver={e => { e.preventDefault(); setDragDeg(true); }}
              onDragLeave={() => setDragDeg(false)}
              onDrop={handleDegDrop}
            >
              <strong>Drop a DEG file (.csv, .tsv) or click to browse</strong>
              <span>DESeq2, edgeR, limma, or Scanpy. Parsed locally in your browser.</span>
            </div>
          ) : degPreview && (
            <div className="deg-config">
              <div className="deg-config-meta">
                <span>
                  <strong>{degFile.name}</strong> ({degPreview.totalRows} rows):{' '}
                  <strong>{degPreview.up.length} Up</strong>, <strong>{degPreview.down.length} Down</strong>
                </span>
                <button
                  type="button"
                  className="deg-clear-btn"
                  onClick={() => { setDegFile(null); setDegError(''); setDemoNote(null); }}
                >
                  Close file
                </button>
              </div>
              <div className="deg-config-controls">
                <label>
                  Gene
                  <select
                    value={degGeneCol}
                    onChange={e => {
                      const next = Number(e.target.value);
                      setDegGeneCol(next);
                      applyDegSplit(degFile.table, { geneCol: next, lfcCol: degLfcCol, pCol: degPCol, minAbsLfc, maxPadj });
                    }}
                  >
                    {degFile.table.headers.map((h, i) => <option key={`g-${i}`} value={i}>{h}</option>)}
                  </select>
                </label>
                <label>
                  log2FC / stat
                  <select
                    value={degLfcCol}
                    onChange={e => {
                      const next = Number(e.target.value);
                      setDegLfcCol(next);
                      applyDegSplit(degFile.table, { geneCol: degGeneCol, lfcCol: next, pCol: degPCol, minAbsLfc, maxPadj });
                    }}
                  >
                    {degFile.table.headers.map((h, i) => <option key={`l-${i}`} value={i}>{h}</option>)}
                  </select>
                </label>
                <label>
                  FDR / p-val
                  <select
                    value={degPCol}
                    onChange={e => {
                      const next = Number(e.target.value);
                      setDegPCol(next);
                      applyDegSplit(degFile.table, { geneCol: degGeneCol, lfcCol: degLfcCol, pCol: next, minAbsLfc, maxPadj });
                    }}
                  >
                    <option value={-1}>None</option>
                    {degFile.table.headers.map((h, i) => <option key={`p-${i}`} value={i}>{h}</option>)}
                  </select>
                </label>
                <label>
                  |log2FC| &gt;=
                  <input
                    type="number"
                    step="0.1"
                    min="0"
                    max="10"
                    value={minAbsLfc}
                    onChange={e => {
                      const next = Math.max(0, Number(e.target.value) || 0);
                      setMinAbsLfc(next);
                      applyDegSplit(degFile.table, { geneCol: degGeneCol, lfcCol: degLfcCol, pCol: degPCol, minAbsLfc: next, maxPadj });
                    }}
                  />
                </label>
                {degPCol >= 0 && (
                  <label>
                    FDR &lt;=
                    <input
                      type="number"
                      step="0.01"
                      min="0"
                      max="1"
                      value={maxPadj}
                      onChange={e => {
                        const next = Math.min(1, Math.max(0, Number(e.target.value) || 0.05));
                        setMaxPadj(next);
                        applyDegSplit(degFile.table, { geneCol: degGeneCol, lfcCol: degLfcCol, pCol: degPCol, minAbsLfc, maxPadj: next });
                      }}
                    />
                  </label>
                )}
              </div>
            </div>
          )}
          {degError && <p className="deg-error" role="alert">{degError}</p>}

          <div className="sig-inputs">
            <div>
              <label htmlFor="sig-up-input">Up-regulated genes</label>
              <textarea
                id="sig-up-input"
                rows={3}
                placeholder="CDKN2A, CDKN1A, IL6, SERPINE1, TNF, MAPK14"
                value={upInput}
                onChange={e => setUpInput(e.target.value)}
                spellCheck={false}
              />
            </div>
            <div>
              <label htmlFor="sig-down-input">Down-regulated genes</label>
              <textarea
                id="sig-down-input"
                rows={3}
                placeholder="CDK2, CCNA2, BRCA1, FOXO3, SIRT1, BECN1, TERT"
                value={downInput}
                onChange={e => setDownInput(e.target.value)}
                spellCheck={false}
              />
            </div>
          </div>

          <div className="enrich-actions-row">
            <button type="submit" className="btn-primary" disabled={!cross || (!upInput.trim() && !downInput.trim())}>
              Analyze
            </button>
            <button
              type="button"
              className="btn-quiet"
              disabled={!cross}
              onClick={() => void loadDemoDeg()}
            >
              Try demo
            </button>
            {(upInput.trim() || downInput.trim() || degFile) && (
              <button
                type="button"
                className="link-btn clear-btn"
                onClick={() => { setDegFile(null); setDegError(''); setDemoNote(null); runSignature('', ''); }}
              >
                Clear
              </button>
            )}
          </div>
        </form>
      )}

      {demoNote && (
        <div className="demo-note" role="status">
          <span>
            Demo: {demoNote.summary}. Source: {demoNote.cite},{' '}
            <a href={`https://doi.org/${demoNote.doi}`} target="_blank" rel="noopener noreferrer">doi:{demoNote.doi}</a>.
          </span>
          <span className="demo-note-actions">
            <a href={demoNote.fileHref} download={demoNote.fileName}>Download file</a>
            <button type="button" className="link-btn" onClick={() => setDemoNote(null)}>Dismiss</button>
          </span>
        </div>
      )}
    </div>

    {((tab === 'single' && !result) || (tab === 'signature' && !sigResult)) && (
      <p className="enrich-guide-note">
        Runs locally in your browser. Paste a gene list for Fisher exact enrichment (FDR &lt; 0.05), or switch to <strong>Up / Down DEG</strong> to rank clinical drugs against a differential expression table.
      </p>
    )}

    {!cross && <p role="status">Loading HALO index...</p>}

    {tab === 'single' && result && <div className="enrich-results" aria-live="polite">
      <div className="enrich-summary">
        <div>
          <p className="enrich-status" role="status">
            Matched <strong>{result.matched_count}</strong> of {result.input_count} input {result.input_count === 1 ? 'gene' : 'genes'} in HALO ({result.background.universe_size.toLocaleString('en-US')}-gene aging atlas).
          </p>
          {result.unmatched_terms.length > 0 && (
            <details className="unmatched-details">
              <summary>{result.unmatched_terms.length} not in HALO atlas</summary>
              <p>{result.unmatched_terms.slice(0, 40).join(', ')}{result.unmatched_terms.length > 40 ? ` (+${result.unmatched_terms.length - 40} more)` : ''}</p>
            </details>
          )}
        </div>
        {result.matched_count > 0 && (
          <div className="summary-tools">
            <a className="action-link" href={atlasSelectionPath(result.matched_genes.map(g => g.id), true)}>View on Atlas</a>
            <details className="export-menu" ref={exportMenuRef}>
              <summary>Export</summary>
              <div className="export-popover">
                <button
                  type="button"
                  onClick={() => {
                    closeExportMenu();
                    downloadText(buildEnrichmentDossierMarkdown(result, multiOmicRows), 'text/markdown;charset=utf-8', 'halo-enrichment-dossier.md');
                  }}
                >
                  Summary dossier (MD)
                </button>
                <button type="button" onClick={exportMatchedTsv}>Matched genes (TSV)</button>
                <button type="button" onClick={exportSubnetworkGraphML}>Subnetwork (GraphML)</button>
                <button
                  type="button"
                  onClick={() => {
                    closeExportMenu();
                    downloadText(JSON.stringify(result, null, 2) + '\n', 'application/json', 'halo-enrichment-report.json');
                  }}
                >
                  Full report (JSON)
                </button>
              </div>
            </details>
          </div>
        )}
      </div>

      {result.matched_count > 0 && <>
        {(() => {
          const sigHallmarks = result.process_enrichment.filter(r => r.overlap > 0 && r.fdr < 0.05);
          const sigOrgans = result.organ_enrichment.filter(r => r.overlap > 0 && r.fdr < 0.05);
          const sigMarkers = [...result.senescence_enrichment, ...multiOmicRows]
            .filter(r => r.overlap > 0 && r.fdr < 0.05)
            .sort((a, b) => a.fdr - b.fdr || b.fold_enrichment - a.fold_enrichment);
          const clinDrugs = result.repurposing_compounds.filter(c => c.is_clinical);
          const saferDrug = clinDrugs.find(c => c.safety_risk !== 'high');
          const topDrug = clinDrugs[0] ?? result.repurposing_compounds[0];
          const topReg = result.upstream_regulators[0];
          const safeEditable = result.matched_genes.filter(g => g.genomic_regime?.regime === 'safe_editable');
          const lockedClonal = result.matched_genes.filter(g => g.genomic_regime?.regime === 'locked_clonal');
          const withClean3d = safeEditable.filter(g => (g.clean_organ_enhancers?.length ?? 0) > 0);
          const damageCpgGenes = result.matched_genes.filter(g => (g.causal_cpg_summary?.damage_count ?? 0) > 0);
          const wave44 = result.matched_genes.filter(g => g.aging_wave?.crest_44).length;
          const wave60 = result.matched_genes.filter(g => g.aging_wave?.crest_60).length;
          const centYouth = result.matched_genes.filter(g => g.centenarian_proteome?.centenarian_class === 'youth_preserved');
          return (
            <section className="enrich-takeaways" aria-label="Key findings">
              <h2>Key findings</h2>
              <ul>
                <li>
                  <strong>Top biological signals:</strong>{' '}
                  {sigMarkers.length > 0
                    ? `${sigMarkers[0].name} (${sigMarkers[0].overlap}/${sigMarkers[0].background}, ${sigMarkers[0].fold_enrichment.toFixed(1)}x, FDR ${formatP(sigMarkers[0].fdr)})`
                    : 'No aging marker set crossed FDR < 0.05'}
                  {sigOrgans.length > 0
                    ? `; strongest organ match: ${sigOrgans.slice(0, 2).map(o => `${o.name} (FDR ${formatP(o.fdr)})`).join(', ')}`
                    : ''}
                  {sigHallmarks.length > 0
                    ? `; ${sigHallmarks.length} enriched Reactome ${sigHallmarks.length === 1 ? 'hallmark' : 'hallmarks'} led by ${sigHallmarks[0].name}`
                    : '; no Reactome hallmark crossed FDR < 0.05'}
                  .
                </li>
                <li>
                  <strong>Genomic editability &amp; 3D enhancers:</strong>{' '}
                  {safeEditable.length} Safe Editable Subspace, {lockedClonal.length} Locked Clonal driver{lockedClonal.length === 1 ? '' : 's'}
                  {withClean3d.length > 0 && (
                    <>
                      ; single-organ bystander-free 3D enhancers:{' '}
                      {withClean3d.slice(0, 4).map((g, i) => (
                        <span key={g.id}>
                          {i > 0 ? ', ' : ''}
                          <a href={sitePath(`dna/?gene=${encodeURIComponent(g.symbol)}`)}>{g.symbol}</a>
                          {` (${g.clean_organ_enhancers!.slice(0, 2).join('/')})`}
                        </span>
                      ))}
                    </>
                  )}
                  {damageCpgGenes.length > 0 ? `; Ying 2024 DamAge causal CpGs in ${damageCpgGenes.slice(0, 3).map(g => g.symbol).join(', ')}` : ''}.
                </li>
                {(wave44 > 0 || wave60 > 0 || centYouth.length > 0) && (
                  <li>
                    <strong>Human aging waves &amp; centenarians:</strong>{' '}
                    Age ~44 crest: {wave44}, Age ~60 crest: {wave60} (Shen 2024)
                    {centYouth.length > 0 ? `; SWISS100 centenarian youth-preserved: ${centYouth.slice(0, 4).map(g => g.symbol).join(', ')}` : ''}.
                  </li>
                )}
                {result.senmayo_benchmark.total_matched > 0 && (
                  <li>
                    <strong>SenMayo SASP benchmark:</strong> {result.senmayo_benchmark.total_matched} of {result.senmayo_benchmark.panel_size} human SASP genes matched ({result.senmayo_benchmark.atlas_matched.length} inside HALO&apos;s aging atlas).
                  </li>
                )}
                <li>
                  <strong>Candidate drugs &amp; regulators:</strong>{' '}
                  {topDrug
                    ? `${clinDrugs.length} clinical ${clinDrugs.length === 1 ? 'drug' : 'drugs'} (${result.repurposing_compounds.length} total compounds) reach 2+ matched genes; top hit ${formatCompoundName(topDrug.compound)} (${topDrug.decreased_genes.length} down, ${topDrug.increased_genes.length} up, ${topDrug.safety_risk} risk)`
                    : 'No compound reached 2+ matched genes within 2 signaling steps'}
                  {saferDrug && saferDrug !== topDrug
                    ? `; top lower-risk clinical option: ${formatCompoundName(saferDrug.compound)} (${saferDrug.safety_risk === 'low' ? 'low risk' : 'caution'})`
                    : ''}
                  {topReg ? `. Top upstream regulator: ${topReg.symbol} (${topReg.total_hits} targets).` : '.'}
                </li>
                <li>
                  <strong>Internal network:</strong> {countLabel(result.internal_causal_edges.length, 'SIGNOR directed edge')} and {countLabel(result.internal_physical_pairs.length, 'BioGRID physical pair')} connect genes inside your list.
                </li>
              </ul>
            </section>
          );
        })()}

        <div className="result-tabs" role="tablist" aria-label="Enrichment results">
          <button type="button" role="tab" aria-selected={singleView === 'pathways'} onClick={() => setSingleView('pathways')}>
            Pathways &amp; aging
          </button>
          <button type="button" role="tab" aria-selected={singleView === 'drugs'} onClick={() => setSingleView('drugs')}>
            Drugs &amp; regulators ({result.repurposing_compounds.length})
          </button>
          <button type="button" role="tab" aria-selected={singleView === 'network'} onClick={() => setSingleView('network')}>
            Network ({result.internal_causal_edges.length})
          </button>
        </div>

        {singleView === 'pathways' && (() => {
          const hallmarkRows = result.process_enrichment.filter(r => r.overlap > 0);
          const organRows = result.organ_enrichment.filter(r => r.overlap > 0);
          const markerRows = [
            ...result.senescence_enrichment.filter(r => r.overlap > 0),
            ...multiOmicRows.filter(r => r.overlap > 0),
          ].sort((a, b) => a.fdr - b.fdr || b.fold_enrichment - a.fold_enrichment);
          const dotItems: DotPlotItem[] = [
            ...hallmarkRows.map(r => ({ ...r, id: `h:${r.id}`, category: 'Hallmark' })),
            ...organRows.map(r => ({ ...r, id: `o:${r.id}`, category: 'Organ' })),
            ...markerRows.map(r => ({ ...r, id: `m:${r.id}`, category: 'Aging marker' })),
          ].sort((a, b) => a.fdr - b.fdr || b.fold_enrichment - a.fold_enrichment);
          const sigHallmarkCount = hallmarkRows.filter(r => r.fdr < 0.05).length;

          return <>
          <EnrichmentDotPlot
            title="Top enriched aging categories across HALO"
            subtitle="Combines Reactome hallmarks, human aging organs, and multi-omic aging markers ranked by Fisher exact FDR. Terms right of the red dashed line pass FDR < 0.05."
            items={dotItems}
          />

          <section className="enrich-section" aria-labelledby="enrich-processes">
            <h2 id="enrich-processes">Reactome aging hallmarks</h2>
            <p className="section-note">
              One-sided Fisher exact test with Benjamini-Hochberg FDR against HALO&apos;s 1,060-gene atlas.
              {hallmarkRows.length > 0 && sigHallmarkCount === 0 && ' None crossed FDR < 0.05 for this input; raw overlaps are shown below in gray.'}
            </p>
            <EnrichmentBars
              rows={hallmarkRows}
              emptyText="No matched genes map to the 14 Reactome aging processes."
            />
          </section>

          <section className="enrich-section" aria-labelledby="enrich-organs">
            <h2 id="enrich-organs">Human aging organs</h2>
            <p className="section-note">Overlap with GTEx organ-enriched genes and Oh et al. (2023) organ plasma aging clocks. Click an organ to open its profile.</p>
            <EnrichmentBars
              rows={organRows}
              initialCount={5}
              linkForRow={row => sitePath(`organs/?organ=${encodeURIComponent(row.id)}`)}
              emptyText="No organ-enriched aging gene overlaps."
            />
          </section>

          <section className="enrich-section" aria-labelledby="enrich-senescence">
            <h2 id="enrich-senescence">Senescence &amp; human aging markers</h2>
            <p className="section-note">Tests overlap against curated human senescence panels, plasma proteomics, single-cell aging atlases, DNA methylation clocks, and DNA layers.</p>
            <EnrichmentBars
              rows={markerRows}
              initialCount={7}
              emptyText="No senescence or human biomarker overlaps."
            />
          </section>

          {result.senmayo_benchmark.total_matched > 0 && (
            <details className="fold-box">
              <summary>
                SenMayo SASP panel: {result.senmayo_benchmark.total_matched} of {result.senmayo_benchmark.panel_size} matched ({result.senmayo_benchmark.atlas_matched.length} in HALO atlas)
              </summary>
              <div className="table-scroll"><table className="data-table" aria-label="SenMayo SASP matches">
                <thead><tr>
                  <th scope="col">Gene</th>
                  <th scope="col">State &amp; class</th>
                  <th scope="col">HALO status</th>
                </tr></thead>
                <tbody>
                  {result.senmayo_benchmark.atlas_matched.map(g => (
                    <tr key={`sm-in-${g.symbol}`}>
                      <th scope="row"><a href={entityPath(g.id)}>{g.symbol}</a></th>
                      <td><strong>{g.state}</strong>, {g.classification}</td>
                      <td>
                        {g.cellage_effect ? `CellAge: ${g.cellage_effect}` : 'GenAge only'}
                        {g.clinical_stage ? `; ${g.clinical_stage === 'APPROVAL' ? 'Approved drug' : g.clinical_stage.replaceAll('_', ' ')}` : ''}
                      </td>
                    </tr>
                  ))}
                  {result.senmayo_benchmark.external_sasp_matched.map(g => (
                    <tr key={`sm-ext-${g.symbol}`}>
                      <th scope="row">{g.symbol}</th>
                      <td><strong>{g.state}</strong>, {g.classification}</td>
                      <td>SenMayo SASP marker outside HALO atlas</td>
                    </tr>
                  ))}
                </tbody>
              </table></div>
            </details>
          )}
        </>;
        })()}

        {singleView === 'drugs' && (() => {
          const allDrugs = result.repurposing_compounds;
          const clinicalDrugs = allDrugs.filter(c => c.is_clinical);
          const effectiveScope = drugScope === 'clinical' && clinicalDrugs.length > 0 ? 'clinical' : 'all';
          const scoped = effectiveScope === 'clinical' ? clinicalDrugs : allDrugs;
          const visibleDrugs = excludeHighRisk ? scoped.filter(c => c.safety_risk !== 'high') : scoped;
          return <>
          <section className="enrich-section" aria-labelledby="enrich-repurposing">
            <h2 id="enrich-repurposing">Candidate drugs ({visibleDrugs.length})</h2>
            <p className="section-note">Open Targets clinical drugs and SIGNOR compounds predicted to reach at least two genes in your list within 1 to 2 signaling steps, ranked with human single-cell and trial safety checks.</p>
            {allDrugs.length > 0 && (
              <div className="drug-filters">
                <div className="seg-mini" role="group" aria-label="Drug catalog filter">
                  <button
                    type="button"
                    aria-pressed={effectiveScope === 'clinical'}
                    disabled={clinicalDrugs.length === 0}
                    onClick={() => setDrugScope('clinical')}
                  >
                    Clinical drugs ({clinicalDrugs.length})
                  </button>
                  <button
                    type="button"
                    aria-pressed={effectiveScope === 'all'}
                    onClick={() => setDrugScope('all')}
                  >
                    All compounds ({allDrugs.length})
                  </button>
                </div>
                <label className="safe-toggle">
                  <input type="checkbox" checked={excludeHighRisk} onChange={e => setExcludeHighRisk(e.target.checked)} />
                  Exclude high risk
                </label>
              </div>
            )}
            {visibleDrugs.length > 0 && <DrugImpactChart mode="single" listDrugs={visibleDrugs} />}
            {visibleDrugs.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-repurposing">
              <thead><tr>
                <th scope="col">Compound</th>
                <th scope="col">Human safety</th>
                <th scope="col">Predicted decreased</th>
                <th scope="col">Predicted increased</th>
                <th scope="col">Signaling</th>
              </tr></thead>
              <tbody>{visibleDrugs.slice(0, 15).map(cmp => {
                const label = formatCompoundName(cmp.compound);
                const riskLabel = cmp.safety_risk === 'low' ? 'Low risk' : cmp.safety_risk === 'moderate' ? 'Caution' : 'High risk';
                return <tr key={`${cmp.db}-${cmp.compound}`}>
                  <th scope="row">
                    <div className="cmp-name" title={label !== cmp.compound ? cmp.compound : undefined}>{label}</div>
                    <small className="cmp-meta">
                      <span className={cmp.is_clinical ? 'meta-stage' : undefined}>{formatClinicalStage(cmp.max_stage)}</span>
                      {' | '}
                      {cmp.targets.slice(0, 4).map((t, i) => <span key={`${t.symbol}-${t.polarity}`}>
                        {i > 0 && ', '}
                        <a href={entityPath('gene:' + t.symbol.toLowerCase(), 'risk-check')}>{t.symbol}</a> ({t.polarity})
                      </span>)}
                      {cmp.targets.length > 4 && ` (+${cmp.targets.length - 4})`}
                      {cmp.drugage ? `; DrugAge: ${cmp.drugage.name}` : ''}
                    </small>
                    {(cmp.crispri_sasp || (cmp.lincs && cmp.lincs.concordance !== 'no_overlap')) && (
                      <small className="cmp-checks">
                        {cmp.crispri_sasp && `CRISPRi: ${cmp.crispri_sasp === 'suppresses' ? 'suppresses SASP' : 'induces SASP'}`}
                        {cmp.crispri_sasp && cmp.lincs && cmp.lincs.concordance !== 'no_overlap' ? ' | ' : ''}
                        {cmp.lincs && cmp.lincs.concordance !== 'no_overlap' && (
                          <span className={`tone-lincs-${cmp.lincs.concordance}`}>
                            L1000: {cmp.lincs.concordance} ({cmp.lincs.net_suppression >= 0 ? `+${cmp.lincs.net_suppression}` : cmp.lincs.net_suppression})
                          </span>
                        )}
                      </small>
                    )}
                  </th>
                  <td>
                    <span className={`risk-text risk-${cmp.safety_risk}`}>{riskLabel}</span>
                    <small>{cmp.safety_flags.length ? cmp.safety_flags.slice(0, 2).join('; ') : 'No HPA or trial flags'}</small>
                    {cmp.lincs && cmp.lincs.aggravates_organs.length > 0 && (
                      <small>L1000 aggravates: {cmp.lincs.aggravates_organs.slice(0, 3).join(', ')}</small>
                    )}
                  </td>
                  <td>
                    <strong>{cmp.decreased_genes.length}</strong>
                    {cmp.decreased_genes.length > 0 && <small title={cmp.decreased_genes.join(', ')}>{formatGeneSample(cmp.decreased_genes, 6)}</small>}
                  </td>
                  <td>
                    <strong>{cmp.increased_genes.length}</strong>
                    {cmp.increased_genes.length > 0 && <small title={cmp.increased_genes.join(', ')}>{formatGeneSample(cmp.increased_genes, 6)}</small>}
                  </td>
                  <td>
                    <a href={sitePath(`cascade/?compound=${encodeURIComponent(cmp.compound)}&depth=2`)}>Inspect</a>
                    <small><a href={sitePath(`cascade/?tab=combo&a=${encodeURIComponent('compound:' + cmp.compound)}`)}>Pair</a></small>
                  </td>
                </tr>;
              })}</tbody>
            </table></div> : <p className="section-note">No compounds match the current filter.</p>}
          </section>

          <section className="enrich-section" aria-labelledby="enrich-regulators">
            <h2 id="enrich-regulators">Upstream regulators ({result.upstream_regulators.length})</h2>
            {result.upstream_regulators.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-regulators">
              <thead><tr>
                <th scope="col">Regulator</th>
                <th scope="col">Activates</th>
                <th scope="col">Inhibits</th>
                <th scope="col">Signaling</th>
              </tr></thead>
              <tbody>{result.upstream_regulators.slice(0, 12).map(reg => <tr key={reg.id}>
                <th scope="row">
                  <a href={entityPath(reg.id)}>{reg.symbol}</a>
                  {reg.in_query && <small>In input list</small>}
                </th>
                <td>{reg.activates_genes.length > 0 ? `${reg.activates_genes.length}: ${reg.activates_genes.join(', ')}` : '0'}</td>
                <td>{reg.inhibits_genes.length > 0 ? `${reg.inhibits_genes.length}: ${reg.inhibits_genes.join(', ')}` : '0'}</td>
                <td>
                  <a href={sitePath(`cascade/?gene=${encodeURIComponent(reg.symbol)}&action=inhibit`)}>Inhibit</a>
                  {' / '}
                  <a href={sitePath(`cascade/?gene=${encodeURIComponent(reg.symbol)}&action=activate`)}>Activate</a>
                </td>
              </tr>)}</tbody>
            </table></div> : <p>No upstream SIGNOR regulator hits multiple genes in this list.</p>}
          </section>

          {(clinGenes.length > 0 || result.chemical_modulators.length > 0) && (
            <details className="fold-box">
              <summary>
                Direct clinical drugs, ClinVar conditions &amp; chemical modulators ({clinGenes.length} genes, {result.chemical_modulators.length} chemicals)
              </summary>
              {clinGenes.length > 0 && (
                <div className="table-scroll" style={{ marginBottom: '14px' }}><table className="data-table" aria-label="Clinical druggability and ClinVar diseases">
                  <thead><tr>
                    <th scope="col">Gene</th>
                    <th scope="col">Open Targets clinical drugs</th>
                    <th scope="col">Safety</th>
                    <th scope="col">ClinVar conditions</th>
                  </tr></thead>
                  <tbody>{clinGenes.slice(0, 20).map(g => <tr key={g.id}>
                    <th scope="row"><a href={entityPath(g.id)}>{g.symbol}</a></th>
                    <td>{g.clinical && g.clinical.clinical_drug_count > 0
                      ? `${g.clinical.max_clinical_stage?.replaceAll('_', ' ') ?? 'Clinical'} (${g.clinical.clinical_drug_count}): ${g.clinical.top_drugs.slice(0, 2).map(d => d.name).join(', ')}`
                      : 'None'}</td>
                    <td>{g.clinical?.is_essential === true ? 'Essential' : g.clinical?.is_essential === false ? 'Non-essential' : 'n/a'}, {g.clinical?.safety_liability_count ?? 0} flags</td>
                    <td>{g.clinical?.clinvar_diseases.slice(0, 2).join('; ') || 'None'}</td>
                  </tr>)}</tbody>
                </table></div>
              )}
              {result.chemical_modulators.length > 0 && (
                <div className="table-scroll"><table className="data-table" aria-label="Direct SIGNOR chemical modulators">
                  <thead><tr>
                    <th scope="col">Compound</th>
                    <th scope="col">Direct target</th>
                    <th scope="col">DrugAge lifespan</th>
                  </tr></thead>
                  <tbody>{result.chemical_modulators.slice(0, 20).map(chem => <tr key={`${chem.compound}-${chem.gene_id}`}>
                    <th scope="row">{chem.compound}<small>{chem.db}: {chem.compound_id}</small></th>
                    <td>
                      <span className={`pol-tag pol-${chem.polarity}`}>{chem.polarity}</span>{' '}
                      <a href={entityPath(chem.gene_id)}>{chem.gene}</a>
                      {chem.pmids[0] && <small><a href={paperUrl(chem.pmids[0])} target="_blank" rel="noreferrer">PMID {chem.pmids[0]}</a></small>}
                    </td>
                    <td>{chem.drugage
                      ? `${chem.drugage.name}: ${chem.drugage.significant_increases}/${chem.drugage.assays} sig+ (${chem.drugage.species.slice(0, 3).join(', ')})`
                      : 'Not in DrugAge'}</td>
                  </tr>)}</tbody>
                </table></div>
              )}
            </details>
          )}
        </>;
        })()}

        {singleView === 'network' && <>
          {(result.internal_causal_edges.length > 0 || result.internal_physical_pairs.length > 0) && (
            <SubnetworkDiagram
              causalEdges={result.internal_causal_edges}
              physicalPairs={result.internal_physical_pairs}
              matchedIdsBySymbol={new Map(result.matched_genes.map(g => [g.symbol, g.id]))}
            />
          )}

          <section className="enrich-section" aria-labelledby="enrich-causal">
            <h2 id="enrich-causal">Internal signaling edges ({result.internal_causal_edges.length})</h2>
            <p className="section-note">SIGNOR directed signaling edges inside your gene list (plus {countLabel(result.internal_physical_pairs.length, 'BioGRID physical pair')}).</p>
            {result.internal_causal_edges.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-causal">
              <thead><tr>
                <th scope="col">Edge</th>
                <th scope="col">Mechanism</th>
                <th scope="col">PubMed</th>
              </tr></thead>
              <tbody>{result.internal_causal_edges.slice(0, 35).map(edge => <tr key={`${edge.from_id}-${edge.to_id}`}>
                <th scope="row">
                  <a href={genePairPath(edge.from, edge.to)}>{edge.from} to {edge.to}</a>
                  <small><span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span>{edge.direct ? ' direct' : ' indirect'}{edge.in_biogrid ? ', BioGRID' : ''}</small>
                </th>
                <td>
                  {edge.mechanisms.length ? edge.mechanisms.join(', ') : edge.effects.join(', ')}
                  {edge.residues.length > 0 && <small>Sites: {edge.residues.slice(0, 4).join(', ')}</small>}
                </td>
                <td>{edge.pmids.slice(0, 3).map((pmid, i) => <span key={pmid}>
                  {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
                </span>)}</td>
              </tr>)}</tbody>
            </table></div> : <p>No SIGNOR signaling edges connect pairs inside this gene list.</p>}
          </section>

          {result.switchpoint_reactions.length > 0 && (
            <section className="enrich-section" aria-labelledby="enrich-switchpoints">
              <h2 id="enrich-switchpoints">Opposing-senescence Reactome reactions ({result.switchpoint_reactions.length})</h2>
              <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-switchpoints">
                <thead><tr>
                  <th scope="col">Reaction</th>
                  <th scope="col">Matched genes</th>
                  <th scope="col">Senescence mix</th>
                </tr></thead>
                <tbody>{result.switchpoint_reactions.slice(0, 15).map(rxn => <tr key={rxn.id}>
                  <th scope="row">
                    <a href={sitePath(`pathway/${rxn.diagram}/#${rxn.glyph}`)}>{rxn.name}</a>
                    <small>{rxn.id}</small>
                  </th>
                  <td>{rxn.matched_genes.join(', ')}</td>
                  <td>{rxn.total_induces} induce, {rxn.total_inhibits} inhibit</td>
                </tr>)}</tbody>
              </table></div>
            </section>
          )}

          {result.gap_candidates_hit.length > 0 && (
            <details className="fold-box">
              <summary>GenAge genes without CellAge entries ({result.gap_candidates_hit.length})</summary>
              <ul>{result.gap_candidates_hit.map(gap => <li key={gap.id}>
                <a href={entityPath(gap.id)}><strong>{gap.symbol}</strong></a> ({gap.inclusion_basis}; co-reacts with {gap.co_reaction_partners.slice(0, 3).map(p => p.symbol).join(', ')})
              </li>)}</ul>
            </details>
          )}
        </>}
      </>}
    </div>}

    {tab === 'signature' && sigResult && <div className="enrich-results" aria-live="polite">
      <div className="enrich-summary">
        <div>
          <p className="enrich-status" role="status">
            Matched <strong>{sigResult.summary.up_matched}</strong> of {sigResult.summary.up_input} Up and{' '}
            <strong>{sigResult.summary.down_matched}</strong> of {sigResult.summary.down_input} Down genes in HALO.
          </p>
          {sigSourceLabel && <p className="enrich-sub">Source signature: {sigSourceLabel}.</p>}
          <p className="enrich-sub">Ranks compounds predicted to lower Up genes and raise Down genes via SIGNOR 4.0 signaling and empirical NIH LINCS L1000 human cell-line profiles.</p>
          {sigResult.summary.overlap_excluded.length > 0 && (
            <p className="enrich-sub">Excluded genes listed in both Up and Down: {sigResult.summary.overlap_excluded.join(', ')}</p>
          )}
        </div>
        <div className="summary-tools">
          <details className="export-menu" ref={sigExportMenuRef}>
            <summary>Export</summary>
            <div className="export-popover">
              <button
                type="button"
                onClick={() => {
                  if (sigExportMenuRef.current) sigExportMenuRef.current.open = false;
                  downloadText(buildSignatureDossierMarkdown(sigResult), 'text/markdown;charset=utf-8', 'halo-deg-reversal-dossier.md');
                }}
              >
                Summary dossier (MD)
              </button>
              <button
                type="button"
                onClick={() => {
                  if (sigExportMenuRef.current) sigExportMenuRef.current.open = false;
                  downloadText(JSON.stringify(sigResult, null, 2) + '\n', 'application/json', 'halo-deg-signature.json');
                }}
              >
                Full report (JSON)
              </button>
            </div>
          </details>
        </div>
      </div>

      {(() => {
        const topDrug = sigResult.reversing_compounds.find(c => c.is_clinical) ?? sigResult.reversing_compounds[0];
        const saferDrug = sigResult.reversing_compounds.find(c => c.is_clinical && c.safety_risk !== 'high');
        const topUp = [...sigResult.up_enrichment.processes, ...sigResult.up_enrichment.senescence, ...sigResult.up_enrichment.organs]
          .filter(r => r.overlap > 0 && r.fdr < 0.05)
          .sort((a, b) => a.fdr - b.fdr)[0];
        const topDown = [...sigResult.down_enrichment.processes, ...sigResult.down_enrichment.senescence, ...sigResult.down_enrichment.organs]
          .filter(r => r.overlap > 0 && r.fdr < 0.05)
          .sort((a, b) => a.fdr - b.fdr)[0];
        const strongestIv = [...(sigResult.human_intervention_alignment ?? [])]
          .filter(iv => iv.concordant + iv.opposite > 0)
          .sort((a, b) => Math.abs(b.net) - Math.abs(a.net))[0];
        const topReg = sigResult.master_regulators[0];
        return (
          <section className="enrich-takeaways" aria-label="Signature key findings">
            <h2>Key findings</h2>
            <ul>
              <li>
                <strong>Top reversing drug:</strong>{' '}
                {topDrug
                  ? `${formatCompoundName(topDrug.compound)} (net +${topDrug.net_reversal}: reverses ${topDrug.total_reversed}, same direction ${topDrug.total_aggravated}; ${topDrug.safety_risk} risk)`
                  : 'No SIGNOR compound reversed this signature'}
                {saferDrug && saferDrug !== topDrug
                  ? `. Top lower-risk clinical drug: ${formatCompoundName(saferDrug.compound)} (net +${saferDrug.net_reversal}, ${saferDrug.safety_risk === 'low' ? 'low risk' : 'caution'})`
                  : ''}
                {sigResult.lincs_empirical_compounds.length > 0
                  ? `. ${sigResult.summary.lincs_empirical_found} additional empirical hits in NIH LINCS L1000.`
                  : '.'}
              </li>
              <li>
                <strong>Up vs Down biology:</strong>{' '}
                Up-regulated strongest hit: {topUp ? `${topUp.name} (FDR ${formatP(topUp.fdr)})` : 'none at FDR < 0.05'}.{' '}
                Down-regulated strongest hit: {topDown ? `${topDown.name} (FDR ${formatP(topDown.fdr)})` : 'none at FDR < 0.05'}.
              </li>
              {strongestIv && (
                <li>
                  <strong>Human cohort comparison:</strong>{' '}
                  Strongest shift vs {strongestIv.label.split(' (')[0]} ({strongestIv.net > 0 ? `similar, +${strongestIv.net}` : `opposite, ${strongestIv.net}`}: {strongestIv.concordant} same, {strongestIv.opposite} opposite).
                </li>
              )}
              {topReg && (
                <li>
                  <strong>Top upstream regulator:</strong>{' '}
                  {topReg.symbol} ({topReg.role === 'signature_driver' ? 'signature driver; test inhibiting' : 'signature repressor; test activating'}, net {topReg.net_alignment}).
                </li>
              )}
              {(() => {
                const allSigGenes = sigResult.matched_profiles ?? [];
                const safeSig = allSigGenes.filter(g => g.genomic_regime?.regime === 'safe_editable');
                const with3d = safeSig.filter(g => (g.clean_organ_enhancers?.length ?? 0) > 0);
                const w44 = allSigGenes.filter(g => g.aging_wave?.crest_44).length;
                const w60 = allSigGenes.filter(g => g.aging_wave?.crest_60).length;
                const organCounts: Record<string, number> = {};
                for (const g of allSigGenes) {
                  for (const o of g.sc_organs ?? []) organCounts[o] = (organCounts[o] ?? 0) + 1;
                }
                const topOrgans = Object.entries(organCounts).sort((a, b) => b[1] - a[1]).slice(0, 4);
                return (
                  <li>
                    <strong>Genomic &amp; multi-organ aging profile:</strong>{' '}
                    {safeSig.length} Safe Editable targets
                    {with3d.length > 0 && (
                      <>
                        {' '}(1-organ 3D enhancers:{' '}
                        {with3d.slice(0, 3).map((g, i) => (
                          <span key={g.id}>
                            {i > 0 ? ', ' : ''}
                            <a href={sitePath(`dna/?gene=${encodeURIComponent(g.symbol)}`)}>{g.symbol}</a>
                          </span>
                        ))}
                        )
                      </>
                    )}
                    {topOrgans.length > 0 ? `; top 6-organ single-cell stress: ${topOrgans.map(([o, n]) => `${o} (${n})`).join(', ')}` : ''}
                    {(w44 > 0 || w60 > 0) ? `; Shen 2024 waves: Age ~44 (${w44}), Age ~60 (${w60})` : ''}.
                  </li>
                );
              })()}
            </ul>
          </section>
        );
      })()}

      <div className="result-tabs" role="tablist" aria-label="DEG signature results">
        <button type="button" role="tab" aria-selected={sigView === 'drugs'} onClick={() => setSigView('drugs')}>
          Candidate drugs ({sigResult.reversing_compounds.length})
        </button>
        <button type="button" role="tab" aria-selected={sigView === 'regulators'} onClick={() => setSigView('regulators')}>
          Regulators ({sigResult.master_regulators.length})
        </button>
        <button type="button" role="tab" aria-selected={sigView === 'pathways'} onClick={() => setSigView('pathways')}>
          Pathways
        </button>
      </div>

      {sigView === 'drugs' && (() => {
        const allRev = sigResult.reversing_compounds;
        const clinRev = allRev.filter(c => c.is_clinical);
        const effectiveScope = drugScope === 'clinical' && clinRev.length > 0 ? 'clinical' : 'all';
        const scoped = effectiveScope === 'clinical' ? clinRev : allRev;
        const visibleRev = excludeHighRisk ? scoped.filter(c => c.safety_risk !== 'high') : scoped;
        return <section className="enrich-section" aria-labelledby="sig-compounds">
          <h2 id="sig-compounds">Drugs predicted to reverse this signature ({visibleRev.length})</h2>
          <p className="section-note">Net score = reversed genes (lowers Up + raises Down) minus genes pushed in the same direction. Toggle &quot;Exclude high risk&quot; to focus on safer clinical candidates.</p>
          {allRev.length > 0 && (
            <div className="drug-filters">
              <div className="seg-mini" role="group" aria-label="Drug catalog filter">
                <button
                  type="button"
                  aria-pressed={effectiveScope === 'clinical'}
                  disabled={clinRev.length === 0}
                  onClick={() => setDrugScope('clinical')}
                >
                  Clinical drugs ({clinRev.length})
                </button>
                <button
                  type="button"
                  aria-pressed={effectiveScope === 'all'}
                  onClick={() => setDrugScope('all')}
                >
                  All compounds ({allRev.length})
                </button>
              </div>
              <label className="safe-toggle">
                <input type="checkbox" checked={excludeHighRisk} onChange={e => setExcludeHighRisk(e.target.checked)} />
                Exclude high risk
              </label>
            </div>
          )}
          {visibleRev.length > 0 && <DrugImpactChart mode="signature" degDrugs={visibleRev} />}
          {visibleRev.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="sig-compounds">
            <thead><tr>
              <th scope="col">Compound</th>
              <th scope="col">Human safety</th>
              <th scope="col">Net score</th>
              <th scope="col">Lowers Up</th>
              <th scope="col">Raises Down</th>
              <th scope="col">Same direction</th>
              <th scope="col">Signaling</th>
            </tr></thead>
            <tbody>{visibleRev.slice(0, 15).map(cmp => {
              const label = formatCompoundName(cmp.compound);
              const riskLabel = cmp.safety_risk === 'low' ? 'Low risk' : cmp.safety_risk === 'moderate' ? 'Caution' : 'High risk';
              const total = Math.max(1, cmp.total_reversed + cmp.total_aggravated);
              const revPct = Math.round((cmp.total_reversed / total) * 100);
              const aggPct = 100 - revPct;
              const sameList = [...cmp.aggravates_up.map(g => `${g} (up)`), ...cmp.aggravates_down.map(g => `${g} (down)`)];
              return <tr key={`${cmp.db}-${cmp.compound}`}>
                <th scope="row">
                  <div className="cmp-name" title={label !== cmp.compound ? cmp.compound : undefined}>{label}</div>
                  <small className="cmp-meta">
                    <span className={cmp.is_clinical ? 'meta-stage' : undefined}>{formatClinicalStage(cmp.max_stage)}</span>
                    {cmp.bidirectional ? ' | 2-sided' : ''}
                    {' | '}
                    {cmp.targets.slice(0, 3).map((t, i) => <span key={`${t.symbol}-${t.polarity}`}>
                      {i > 0 && ', '}
                      <a href={entityPath('gene:' + t.symbol.toLowerCase(), 'risk-check')}>{t.symbol}</a> ({t.polarity})
                    </span>)}
                    {cmp.targets.length > 3 && ` (+${cmp.targets.length - 3})`}
                    {cmp.drugage ? `; DrugAge: ${cmp.drugage.name}` : ''}
                  </small>
                  {(cmp.crispri_sasp || (cmp.lincs && cmp.lincs.concordance !== 'no_overlap')) && (
                    <small className="cmp-checks">
                      {cmp.crispri_sasp && `CRISPRi: ${cmp.crispri_sasp === 'suppresses' ? 'suppresses SASP' : 'induces SASP'}`}
                      {cmp.crispri_sasp && cmp.lincs && cmp.lincs.concordance !== 'no_overlap' ? ' | ' : ''}
                      {cmp.lincs && cmp.lincs.concordance !== 'no_overlap' && (
                        <span className={`tone-lincs-${cmp.lincs.concordance}`}>
                          L1000: {cmp.lincs.concordance} ({cmp.lincs.net_reversal >= 0 ? `+${cmp.lincs.net_reversal}` : cmp.lincs.net_reversal})
                        </span>
                      )}
                    </small>
                  )}
                </th>
                <td>
                  <span className={`risk-text risk-${cmp.safety_risk}`}>{riskLabel}</span>
                  <small>{cmp.safety_flags.length ? cmp.safety_flags.slice(0, 2).join('; ') : 'No HPA or trial flags'}</small>
                  {cmp.lincs && cmp.lincs.aggravates_organs.length > 0 && (
                    <small>L1000 aggravates: {cmp.lincs.aggravates_organs.slice(0, 3).join(', ')}</small>
                  )}
                </td>
                <td>
                  <strong>{cmp.net_reversal > 0 ? `+${cmp.net_reversal}` : cmp.net_reversal}</strong>
                  <div className="rev-bar" title={`${cmp.total_reversed} reversed, ${cmp.total_aggravated} same direction`}>
                    <div className="rev-pos" style={{ width: `${revPct}%` }} />
                    <div className="rev-neg" style={{ width: `${aggPct}%` }} />
                  </div>
                </td>
                <td>
                  <strong>{cmp.reverses_up.length}</strong>
                  {cmp.reverses_up.length > 0 && <small title={cmp.reverses_up.join(', ')}>{formatGeneSample(cmp.reverses_up, 5)}</small>}
                </td>
                <td>
                  <strong>{cmp.reverses_down.length}</strong>
                  {cmp.reverses_down.length > 0 && <small title={cmp.reverses_down.join(', ')}>{formatGeneSample(cmp.reverses_down, 5)}</small>}
                </td>
                <td>
                  <strong>{cmp.total_aggravated}</strong>
                  {sameList.length > 0 && <small title={sameList.join(', ')}>{formatGeneSample(sameList, 4)}</small>}
                </td>
                <td>
                  <a href={sitePath(`cascade/?compound=${encodeURIComponent(cmp.compound)}&depth=2`)}>Inspect</a>
                  <small><a href={sitePath(`cascade/?tab=combo&a=${encodeURIComponent('compound:' + cmp.compound)}`)}>Pair</a></small>
                </td>
              </tr>;
            })}</tbody>
          </table></div> : <p className="section-note">No compounds match the current filter.</p>}

          {sigResult.lincs_empirical_compounds.length > 0 && (
            <details className="fold-box">
              <summary>
                Empirical human cell-line hits in NIH LINCS L1000 ({sigResult.summary.lincs_empirical_found} matched, showing top {Math.min(12, sigResult.lincs_empirical_compounds.length)})
              </summary>
              <p className="section-note">Measured mRNA reversal across 587 HALO clinical, SIGNOR, and DrugAge compounds in human cell lines, paired with 10-organ GTEx v8 aging trade-offs.</p>
              <div className="table-scroll"><table className="data-table" aria-label="Empirical LINCS L1000 signature reversal hits">
                <thead><tr>
                  <th scope="col">Compound</th>
                  <th scope="col">L1000 net</th>
                  <th scope="col">Reversed genes</th>
                  <th scope="col">GTEx organ trade-offs</th>
                </tr></thead>
                <tbody>{sigResult.lincs_empirical_compounds.slice(0, 12).map(hit => {
                  const tot = Math.max(1, hit.total_reversed + hit.total_aggravated);
                  const revPct = Math.round((hit.total_reversed / tot) * 100);
                  const label = formatCompoundName(hit.compound);
                  const tags = [
                    hit.is_clinical ? formatClinicalStage(hit.max_stage) : null,
                    hit.catalog_sources.includes('drugage') ? 'DrugAge' : null,
                    hit.bidirectional ? '2-sided' : null,
                    hit.bbb ? hit.bbb.bbb_class : null,
                    hit.exercise_concordance?.flag === 'exercise_mimetic' ? 'Exercise mimetic' : null,
                  ].filter(Boolean);
                  const warnings = [
                    hit.pv?.withdrawn ? 'Withdrawn' : null,
                    hit.pv?.black_box_warning && !hit.pv?.withdrawn ? 'FDA black-box' : null,
                    hit.exercise_concordance?.flag === 'disuse_mimetic' ? 'Mimics disuse' : null,
                  ].filter(Boolean);
                  return <tr key={hit.compound_key}>
                    <th scope="row">
                      <div className="cmp-name">{label}</div>
                      {tags.length > 0 && <small className="cmp-meta">{tags.join(' | ')}</small>}
                      {warnings.length > 0 && <small className="risk-text risk-high">{warnings.join(' | ')}</small>}
                      {hit.senmayo_net !== 0 && (
                        <small>SenMayo SASP net: {hit.senmayo_net > 0 ? `+${hit.senmayo_net} suppressed` : `${hit.senmayo_net} induced`}</small>
                      )}
                      {hit.pv && hit.pv.faers_total_signals > 0 && (
                        <small>FAERS ({hit.pv.faers_total_signals}): {hit.pv.top_faers_events.slice(0, 2).map(e => e.name).join(', ')}</small>
                      )}
                    </th>
                    <td>
                      <strong>+{hit.net_reversal}</strong>
                      <div className="rev-bar" title={`${hit.total_reversed} reversed, ${hit.total_aggravated} same direction`}>
                        <div className="rev-pos" style={{ width: `${revPct}%` }} />
                        <div className="rev-neg" style={{ width: `${100 - revPct}%` }} />
                      </div>
                      <small>{hit.total_reversed} reversed, {hit.total_aggravated} same</small>
                    </td>
                    <td>
                      {hit.reverses_up.length > 0 && <div>Lowers Up ({hit.reverses_up.length}): {formatGeneSample(hit.reverses_up, 5)}</div>}
                      {hit.reverses_down.length > 0 && <div>Raises Down ({hit.reverses_down.length}): {formatGeneSample(hit.reverses_down, 5)}</div>}
                    </td>
                    <td>
                      <div><strong>Reverses:</strong> {hit.reverses_organs.length ? hit.reverses_organs.join(', ') : 'none'}</div>
                      <small><strong>Aggravates:</strong> {hit.aggravates_organs.length ? hit.aggravates_organs.join(', ') : 'none'}</small>
                    </td>
                  </tr>;
                })}</tbody>
              </table></div>
            </details>
          )}

          {(() => {
            const visibleCombos = excludeHighRisk
              ? sigResult.reversing_combinations.filter(c => c.safety_risk !== 'high')
              : sigResult.reversing_combinations;
            if (!visibleCombos.length) return null;
            return <details className="fold-box">
              <summary>Synergistic 2-drug clinical combinations ({visibleCombos.length})</summary>
              <p className="section-note">Disjoint clinical drug pairs beating the stronger single agent by at least +2 net reversed genes, ranked to avoid overlapping HPA tissue toxicity.</p>
              <div className="table-scroll"><table className="data-table" aria-label="Synergistic 2-drug clinical combinations">
                <thead><tr>
                  <th scope="col">Clinical pair</th>
                  <th scope="col">Combined safety</th>
                  <th scope="col">Net score</th>
                  <th scope="col">Lowers Up / Raises Down</th>
                  <th scope="col">Signaling</th>
                </tr></thead>
                <tbody>{visibleCombos.map(pair => {
                  const riskLabel = pair.safety_risk === 'low' ? 'Low risk' : pair.safety_risk === 'moderate' ? 'Caution' : 'High risk';
                  const tot = Math.max(1, pair.total_reversed + pair.total_aggravated);
                  const revPct = Math.round((pair.total_reversed / tot) * 100);
                  return <tr key={`${pair.drug_a}__${pair.drug_b}`}>
                    <th scope="row">
                      <div className="cmp-name">{formatCompoundName(pair.drug_a)} + {formatCompoundName(pair.drug_b)}</div>
                      <small className="cmp-meta">
                        {formatClinicalStage(pair.stage_a)} + {formatClinicalStage(pair.stage_b)} | {pair.targets_a.join(', ')} + {pair.targets_b.join(', ')}
                      </small>
                    </th>
                    <td>
                      <span className={`risk-text risk-${pair.safety_risk}`}>{riskLabel}</span>
                      <small>{pair.safety_flags.length ? pair.safety_flags.slice(0, 2).join('; ') : 'No overlapping HPA or trial flags'}</small>
                    </td>
                    <td>
                      <strong>+{pair.net_reversal}</strong> <small>(+{pair.synergy_gain} vs single)</small>
                      <div className="rev-bar" title={`${pair.total_reversed} reversed, ${pair.total_aggravated} same direction`}>
                        <div className="rev-pos" style={{ width: `${revPct}%` }} />
                        <div className="rev-neg" style={{ width: `${100 - revPct}%` }} />
                      </div>
                    </td>
                    <td>
                      <strong>{pair.reverses_up.length} Up</strong>, <strong>{pair.reverses_down.length} Down</strong>
                      <small>{pair.total_aggravated} same direction</small>
                    </td>
                    <td>
                      <a href={sitePath(`cascade/?tab=combo&a=${encodeURIComponent('compound:' + pair.drug_a)}&b=${encodeURIComponent('compound:' + pair.drug_b)}`)}>
                        Simulate pair
                      </a>
                    </td>
                  </tr>;
                })}</tbody>
              </table></div>
            </details>;
          })()}
        </section>;
      })()}

      {sigView === 'regulators' && <section className="enrich-section" aria-labelledby="sig-regulators">
        <h2 id="sig-regulators">Upstream regulators ({sigResult.master_regulators.length})</h2>
        {sigResult.master_regulators.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="sig-regulators">
          <thead><tr>
            <th scope="col">Regulator</th>
            <th scope="col">Role</th>
            <th scope="col">Aligned targets</th>
            <th scope="col">Signaling</th>
          </tr></thead>
          <tbody>{sigResult.master_regulators.slice(0, 15).map(reg => <tr key={reg.id}>
            <th scope="row">
              <a href={entityPath(reg.id)}>{reg.symbol}</a>
              {reg.bidirectional && <small><span className="pol-tag pol-activates">2-sided</span></small>}
            </th>
            <td>
              <span className={`pol-tag ${reg.role === 'signature_driver' ? 'pol-inhibits' : 'pol-activates'}`}>
                {reg.role === 'signature_driver' ? 'Driver' : 'Repressor'}
              </span>
              <small>Net {reg.net_alignment}</small>
            </td>
            <td>
              {reg.role === 'signature_driver' ? <>
                {reg.activates_up.length > 0 && <div>Activates Up: {reg.activates_up.join(', ')}</div>}
                {reg.inhibits_down.length > 0 && <div>Inhibits Down: {reg.inhibits_down.join(', ')}</div>}
              </> : <>
                {reg.inhibits_up.length > 0 && <div>Inhibits Up: {reg.inhibits_up.join(', ')}</div>}
                {reg.activates_down.length > 0 && <div>Activates Down: {reg.activates_down.join(', ')}</div>}
              </>}
            </td>
            <td>
              <a href={sitePath(`cascade/?gene=${encodeURIComponent(reg.symbol)}&action=${reg.recommended_action}`)}>
                {reg.recommended_action === 'inhibit' ? `Inhibit ${reg.symbol}` : `Activate ${reg.symbol}`}
              </a>
            </td>
          </tr>)}</tbody>
        </table></div> : <p>No upstream SIGNOR regulator aligns with at least two signature genes.</p>}
      </section>}

      {sigView === 'pathways' && (() => {
        const upCombined = [...sigResult.up_enrichment.processes, ...sigResult.up_enrichment.senescence.filter(r => r.overlap > 0)]
          .sort((a, b) => a.fdr - b.fdr || b.fold_enrichment - a.fold_enrichment);
        const downCombined = [...sigResult.down_enrichment.processes, ...sigResult.down_enrichment.senescence.filter(r => r.overlap > 0)]
          .sort((a, b) => a.fdr - b.fdr || b.fold_enrichment - a.fold_enrichment);
        const degDotItems: DotPlotItem[] = [
          ...upCombined.map(r => ({ ...r, id: `up:${r.id}`, category: 'Up-regulated', tone: 'up' as const })),
          ...sigResult.up_enrichment.organs.filter(r => r.overlap > 0).map(r => ({ ...r, id: `up-org:${r.id}`, category: 'Up organ', tone: 'up' as const })),
          ...downCombined.map(r => ({ ...r, id: `dn:${r.id}`, category: 'Down-regulated', tone: 'down' as const })),
          ...sigResult.down_enrichment.organs.filter(r => r.overlap > 0).map(r => ({ ...r, id: `dn-org:${r.id}`, category: 'Down organ', tone: 'down' as const })),
        ].sort((a, b) => a.fdr - b.fdr || b.fold_enrichment - a.fold_enrichment);

        return <>
        <EnrichmentDotPlot
          title="Top Up vs Down enriched pathways and organs"
          subtitle="Red dots show enriched Up-regulated categories; teal dots show enriched Down-regulated categories; gray dots did not cross FDR < 0.05."
          items={degDotItems}
          isBidirectional
        />

        {sigResult.human_intervention_alignment && (
          <InterventionAlignmentChart items={sigResult.human_intervention_alignment} />
        )}

        <section className="enrich-section" aria-labelledby="sig-split-heading">
          <h2 id="sig-split-heading">Up vs Down pathway enrichment</h2>
          <p className="section-note">Colored bars mark significant enrichment (FDR &lt; 0.05); gray bars mark raw overlaps that did not reach FDR significance.</p>
          <div className="pathway-split">
            <div>
              <h3>Up-regulated ({sigResult.summary.up_matched} matched)</h3>
              <EnrichmentBars
                rows={upCombined}
                tone="up"
                initialCount={6}
                emptyText="No pathway overlaps for up-regulated genes."
              />
            </div>
            <div>
              <h3>Down-regulated ({sigResult.summary.down_matched} matched)</h3>
              <EnrichmentBars
                rows={downCombined}
                tone="down"
                initialCount={6}
                emptyText="No pathway overlaps for down-regulated genes."
              />
            </div>
          </div>
        </section>

        {(sigResult.up_enrichment.organs.length > 0 || sigResult.down_enrichment.organs.length > 0) && (
          <section className="enrich-section" aria-labelledby="sig-organs-heading">
            <h2 id="sig-organs-heading">Human aging organ enrichment</h2>
            <div className="pathway-split">
              <div>
                <h3>Up-regulated organs</h3>
                <EnrichmentBars
                  rows={sigResult.up_enrichment.organs}
                  tone="up"
                  initialCount={5}
                  linkForRow={row => sitePath(`organs/?organ=${encodeURIComponent(row.id)}`)}
                  emptyText="No organ-enriched overlaps."
                />
              </div>
              <div>
                <h3>Down-regulated organs</h3>
                <EnrichmentBars
                  rows={sigResult.down_enrichment.organs}
                  tone="down"
                  initialCount={5}
                  linkForRow={row => sitePath(`organs/?organ=${encodeURIComponent(row.id)}`)}
                  emptyText="No organ-enriched overlaps."
                />
              </div>
            </div>
          </section>
        )}

        {sigMultiOmicRows.length > 0 && (
          <details className="fold-box" open={sigMultiOmicRows.some(r => r.fdr < 0.05)}>
            <summary>Single-cell senescence, aging waves, centenarians &amp; human biomarkers ({sigMultiOmicRows.filter(r => r.overlap > 0).length} categories)</summary>
            <EnrichmentBars
              rows={sigMultiOmicRows.filter(r => r.overlap > 0)}
              emptyText="No multi-omic overlaps."
            />
          </details>
        )}
      </>;
      })()}
    </div>}
  </div>;
}

function EnrichmentBars({
  rows,
  tone = 'default',
  initialCount = 10,
  linkForRow,
  emptyText = 'No overlaps.',
}: {
  rows: EnrichmentRow[];
  tone?: 'default' | 'up' | 'down';
  initialCount?: number;
  linkForRow?: (row: EnrichmentRow) => string;
  emptyText?: string;
}) {
  if (!rows.length) return <p className="section-note">{emptyText}</p>;
  const scores = rows.map(r => Math.min(10, Math.max(0.08, -Math.log10(Math.max(r.fdr, 1e-10)))));
  const maxScore = Math.max(1.8, ...scores);
  const fdrThresholdPct = Math.min(95, Math.round((-Math.log10(0.05) / maxScore) * 100));
  // Always keep all FDR < 0.05 hits visible, then fold trailing non-significant rows.
  const sigCount = rows.filter(r => r.fdr < 0.05).length;
  const visibleCount = Math.min(rows.length, Math.max(initialCount, sigCount));
  const renderRow = (row: EnrichmentRow, idx: number) => {
    const pct = Math.max(3, Math.round((scores[idx] / maxScore) * 100));
    const sig = row.fdr < 0.05;
    const fillClass = !sig ? 'muted' : tone === 'up' ? 'up' : tone === 'down' ? 'down' : '';
    const href = linkForRow ? linkForRow(row) : undefined;
    return <div className="bar-row" role="listitem" key={row.id}>
      <div className="bar-label">
        <div className="bar-title">{href ? <a href={href}>{row.name}</a> : row.name}</div>
        <div className="bar-genes">
          {row.genes.slice(0, 8).map((sym, i) => <span key={sym}>
            {i > 0 && ', '}<a href={entityPath('gene:' + sym.toLowerCase())}>{sym}</a>
          </span>)}
          {row.genes.length > 8 && ` (+${row.genes.length - 8})`}
        </div>
      </div>
      <div className="bar-track" aria-hidden="true" title={`-log10(FDR) = ${scores[idx].toFixed(2)}; dashed line marks FDR = 0.05`}>
        <div className={`bar-fill ${fillClass}`.trim()} style={{ width: `${pct}%` }} />
        <span className="bar-cutoff" style={{ left: `${fdrThresholdPct}%` }} />
      </div>
      <div className="bar-metrics">
        <span><strong>{row.overlap}</strong>/{row.background}</span>
        <span>{row.fold_enrichment.toFixed(1)}x</span>
        <span className={sig ? 'fdr-sig' : undefined}>FDR {formatP(row.fdr)}</span>
      </div>
    </div>;
  };
  return <>
    <div className="bar-list" role="list">
      {rows.slice(0, visibleCount).map((row, idx) => renderRow(row, idx))}
    </div>
    {rows.length > visibleCount && (
      <details className="bar-more">
        <summary>Show {rows.length - visibleCount} more (FDR &gt;= 0.05)</summary>
        <div className="bar-list" role="list">
          {rows.slice(visibleCount).map((row, idx) => renderRow(row, visibleCount + idx))}
        </div>
      </details>
    )}
  </>;
}
