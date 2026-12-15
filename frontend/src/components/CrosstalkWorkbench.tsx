import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex } from '../lib/api';
import { countLabel } from '../lib/assays';
import { computeCrosstalkAnalysis, type CrosstalkAnalysis, type MatrixCell } from '../lib/crosstalk';
import { downloadText } from '../lib/download';
import { entityPath, genePairPath, isPages, sitePath } from '../lib/site';

type ViewTab = 'matrix' | 'loops' | 'paradoxes' | 'diseases';
type MatrixMetric = 'causal' | 'net' | 'bridges';
type DiseaseMetric = 'total' | 'genetic' | 'clinical';
const pageSize = 30;
const paperUrl = (pmid: string) => 'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(pmid) + '/';
const tsvPath = (table: string) => isPages ? sitePath('data/' + table + '.tsv') : sitePath('api/v1/export/cross-source/' + table + '.tsv');

function shortProc(name: string) {
  const map: Record<string, string> = {
    'Autophagy': 'Autophagy',
    'Cell Cycle Checkpoints': 'Cell cycle chk.',
    'Cellular Senescence': 'Senescence',
    'Chromatin organization': 'Chromatin org.',
    'DNA Repair': 'DNA repair',
    'Detoxification of Reactive Oxygen Species': 'ROS detox.',
    'FOXO-mediated transcription': 'FOXO transc.',
    'Insulin receptor signalling cascade': 'Insulin sig.',
    'Intrinsic Pathway for Apoptosis': 'Apoptosis',
    'MTOR signalling': 'mTOR sig.',
    'Mitochondrial biogenesis': 'Mito. biogen.',
    'Respiratory electron transport': 'Resp. ETC',
    'Telomere Maintenance': 'Telomere',
    'Unfolded Protein Response (UPR)': 'UPR',
  };
  return map[name] ?? (name.length > 16 ? name.slice(0, 15) + '…' : name);
}

function serializeTsv(rows: (string | number | null | undefined)[][]) {
  return rows.map(fields => fields.map(v => {
    const s = v == null ? '' : String(v);
    return /[\t\n\r"]/.test(s) ? '"' + s.replaceAll('"', '""') + '"' : s;
  }).join('\t')).join('\n') + '\n';
}

export default function CrosstalkWorkbench() {
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [failed, setFailed] = useState(false);
  const [tab, setTab] = useState<ViewTab>('matrix');
  const [demoNote, setDemoNote] = useState(false);

  useEffect(() => {
    let active = true;
    api.crossSource()
      .then(data => { if (active) setCross(data); })
      .catch(() => { if (active) setFailed(true); });
    const view = new URLSearchParams(location.search).get('view');
    if (view === 'loops' || view === 'paradoxes' || view === 'matrix' || view === 'diseases') setTab(view);
    return () => { active = false; };
  }, []);

  const analysis = useMemo(() => (cross ? computeCrosstalkAnalysis(cross) : undefined), [cross]);

  const switchTab = (next: ViewTab) => {
    setTab(next);
    const url = new URL(location.href);
    if (next === 'matrix') url.searchParams.delete('view');
    else url.searchParams.set('view', next);
    history.replaceState(null, '', url);
  };

  if (failed) return <p role="alert">Unable to load hallmark crosstalk analysis. <a href={sitePath('crosstalk/')}>Retry</a></p>;
  if (!analysis) return <p role="status">Computing inter-hallmark crosstalk, feedback loops and paradoxes…</p>;

  return <div className="crosstalk-shell">
    <div className="ct-tabs" role="group" aria-label="Crosstalk analysis views">
      <button type="button" aria-pressed={tab === 'matrix'} onClick={() => switchTab('matrix')}>
        14x14 Hallmark matrix
      </button>
      <button type="button" aria-pressed={tab === 'loops'} onClick={() => switchTab('loops')}>
        Signed feedback loops ({analysis.feedbackLoops.length})
      </button>
      <button type="button" aria-pressed={tab === 'paradoxes'} onClick={() => switchTab('paradoxes')}>
        Causal-vs-senescence paradoxes ({analysis.paradoxes.length})
      </button>
      <button type="button" aria-pressed={tab === 'diseases'} onClick={() => switchTab('diseases')}>
        Age-related disease proxies ({analysis.ageDiseases.length})
      </button>
      <button
        type="button"
        className="demo-btn"
        style={{ marginLeft: 'auto' }}
        title="Jump to the 14x12 age-related disease proxy matrix and 138 pleiotropic targets"
        onClick={() => {
          switchTab('diseases');
          setDemoNote(true);
        }}
      >
        Try demo data
      </button>
    </div>
    {demoNote && (
      <div className="demo-banner" role="status">
        <span>
          Demo loaded: 14 aging hallmarks mapped to 12 major human age-related diseases (138 pleiotropic multi-disease genes). Sources: Open Targets Platform 26.09 (Ochoa et al., 2023,{' '}
          <a href="https://doi.org/10.1093/nar/gkac1046" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkac1046</a>) and Reactome 98 (Milacic et al., 2024,{' '}
          <a href="https://doi.org/10.1093/nar/gkad1025" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkad1025</a>).
        </span>
        <button type="button" onClick={() => setDemoNote(false)}>Dismiss</button>
      </div>
    )}

    {tab === 'matrix' && <HallmarkMatrixView analysis={analysis} />}
    {tab === 'loops' && <FeedbackLoopsView analysis={analysis} />}
    {tab === 'paradoxes' && <ParadoxesView analysis={analysis} />}
    {tab === 'diseases' && <DiseaseProxiesView analysis={analysis} />}
  </div>;
}

function HallmarkMatrixView({ analysis }: { analysis: CrosstalkAnalysis }) {
  const [metric, setMetric] = useState<MatrixMetric>('causal');
  const [selectedKey, setSelectedKey] = useState('R-HSA-69620|R-HSA-2559583'); // Cell Cycle Checkpoints -> Cellular Senescence
  const procNames = useMemo(() => new Map(analysis.processes.map(p => [p.id, p.name])), [analysis]);

  const maxVal = useMemo(() => {
    let m = 1;
    for (const cell of analysis.cellMap.values()) {
      const v = metric === 'bridges' ? cell.physical_bridges : metric === 'net' ? Math.abs(cell.activates - cell.inhibits) : cell.causal_total;
      if (v > m) m = v;
    }
    return m;
  }, [analysis, metric]);

  const selectedCell: MatrixCell | undefined = analysis.cellMap.get(selectedKey);

  const cellBg = (cell: MatrixCell) => {
    if (cell.from_process === cell.to_process) return '#f1f5f7';
    if (metric === 'bridges') {
      if (!cell.physical_bridges) return '#fff';
      const alpha = Math.min(0.85, 0.14 + (cell.physical_bridges / maxVal) * 0.72);
      return `rgba(29, 78, 216, ${alpha.toFixed(2)})`;
    }
    if (metric === 'net') {
      const diff = cell.activates - cell.inhibits;
      if (!cell.causal_total) return '#fff';
      const alpha = Math.min(0.82, 0.16 + (Math.abs(diff) / maxVal) * 0.68);
      if (diff > 0) return `rgba(21, 128, 61, ${alpha.toFixed(2)})`;
      if (diff < 0) return `rgba(200, 30, 30, ${alpha.toFixed(2)})`;
      return 'rgba(162, 28, 175, 0.25)';
    }
    if (!cell.causal_total) return '#fff';
    const alpha = Math.min(0.85, 0.14 + (cell.causal_total / maxVal) * 0.72);
    return `rgba(43, 95, 115, ${alpha.toFixed(2)})`;
  };

  return <section aria-labelledby="matrix-heading">
    <div className="matrix-head">
      <div>
        <h2 id="matrix-heading">Directed inter-hallmark signaling matrix (rows regulate columns)</h2>
        <p>Select any cell to inspect the exact SIGNOR 4.0 directed causal edges and BioGRID physical bridges connecting two Reactome aging processes.</p>
      </div>
      <label className="metric-select">Cell metric
        <select value={metric} onChange={e => setMetric(e.target.value as MatrixMetric)}>
          <option value="causal">SIGNOR causal edges (total)</option>
          <option value="net">Net causal sign (green = activates, red = inhibits)</option>
          <option value="bridges">BioGRID physical bridges</option>
        </select>
      </label>
    </div>

    <div className="matrix-legend" aria-label="Matrix color scale">
      <span>Color scale:</span>
      {metric === 'net' ? <>
        <span className="lg-swatch lg-neg" /> Net inhibiting
        <span className="lg-swatch lg-mix" /> Balanced / mixed
        <span className="lg-swatch lg-pos" /> Net activating
      </> : metric === 'bridges' ? <>
        <span className="lg-swatch lg-empty" /> 0 bridges
        <span className="lg-swatch lg-blue-low" /> Few BioGRID bridges
        <span className="lg-swatch lg-blue-high" /> High bridge density (max {maxVal})
      </> : <>
        <span className="lg-swatch lg-empty" /> 0 causal edges
        <span className="lg-swatch lg-teal-low" /> Few edges
        <span className="lg-swatch lg-teal-high" /> High causal flow (max {maxVal})
      </>}
    </div>

    <div className="table-scroll">
      <table className="matrix-table" aria-label="14 by 14 inter-hallmark crosstalk matrix">
        <thead>
          <tr>
            <th scope="col" className="matrix-corner">From \ To</th>
            {analysis.processes.map(p => (
              <th scope="col" key={p.id} title={p.name}><span>{shortProc(p.name)}</span></th>
            ))}
          </tr>
        </thead>
        <tbody>
          {analysis.processes.map(rowP => (
            <tr key={rowP.id}>
              <th scope="row" title={rowP.name}>{shortProc(rowP.name)}</th>
              {analysis.processes.map(colP => {
                const key = `${rowP.id}|${colP.id}`;
                const cell = analysis.cellMap.get(key)!;
                const same = rowP.id === colP.id;
                const val = metric === 'bridges'
                  ? cell.physical_bridges
                  : metric === 'net'
                    ? (cell.causal_total ? cell.activates - cell.inhibits : 0)
                    : cell.causal_total;
                const display = same ? '' : (metric === 'net' ? (cell.causal_total ? (val > 0 ? `+${val}` : String(val)) : '') : (val || ''));
                const darkText = metric !== 'net'
                  ? (val / maxVal) > 0.55
                  : (Math.abs(val) / maxVal) > 0.52;
                return <td key={key} className={selectedKey === key ? 'selected-cell' : ''}>
                  {same ? <span className="diag-cell" aria-hidden="true" /> : (
                    <button
                      type="button"
                      className="matrix-btn"
                      style={{ background: cellBg(cell), color: darkText ? '#fff' : '#18334b' }}
                      aria-label={`${rowP.name} to ${colP.name}: ${cell.causal_total} SIGNOR causal edges (${cell.activates} activates, ${cell.inhibits} inhibits) and ${cell.physical_bridges} BioGRID bridges`}
                      aria-pressed={selectedKey === key}
                      onClick={() => setSelectedKey(key)}
                    >
                      {display}
                    </button>
                  )}
                </td>;
              })}
            </tr>
          ))}
        </tbody>
      </table>
    </div>

    {selectedCell && <div className="cell-inspector" role="region" aria-label="Selected hallmark pair details">
      <h3>
        {procNames.get(selectedCell.from_process)} to {procNames.get(selectedCell.to_process)}
      </h3>
      <p>
        <strong>{countLabel(selectedCell.causal_total, 'directed SIGNOR causal edge')}</strong>{' '}
        ({selectedCell.activates} activates, {selectedCell.inhibits} inhibits{selectedCell.mixed ? `, ${selectedCell.mixed} mixed` : ''}) and{' '}
        <strong>{countLabel(selectedCell.physical_bridges, 'BioGRID cross-process physical bridge')}</strong>.{' '}
        <a href={sitePath(`targets/?process=${encodeURIComponent(selectedCell.from_process)}`)}>Filter {procNames.get(selectedCell.from_process)} in Targets</a>
        {' | '}
        <a href={sitePath(`targets/?process=${encodeURIComponent(selectedCell.to_process)}`)}>Filter {procNames.get(selectedCell.to_process)} in Targets</a>
      </p>
      {selectedCell.causal_edges.length > 0 && <div className="table-scroll">
        <table className="data-table" aria-label="Directed causal edges between selected hallmarks">
          <thead><tr>
            <th scope="col">Directed pair</th>
            <th scope="col">Mechanism and site</th>
            <th scope="col">PubMed</th>
          </tr></thead>
          <tbody>{selectedCell.causal_edges.slice(0, 20).map(edge => <tr key={`${edge.from_id}-${edge.to_id}`}>
            <th scope="row">
              <a href={genePairPath(edge.from, edge.to)}>{edge.from} to {edge.to}</a>
              <small><span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span>{edge.direct ? ' direct' : ' indirect'}</small>
            </th>
            <td>
              {edge.mechanisms.length ? edge.mechanisms.join(', ') : edge.effects.join(', ')}
              {edge.residues.length > 0 && <small>Sites: {edge.residues.slice(0, 4).join(', ')}</small>}
            </td>
            <td>{edge.pmids.slice(0, 2).map((pmid, i) => <span key={pmid}>
              {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
            </span>)}</td>
          </tr>)}</tbody>
        </table>
      </div>}
    </div>}
  </section>;
}

function FeedbackLoopsView({ analysis }: { analysis: CrosstalkAnalysis }) {
  const [query, setQuery] = useState('');
  const [loopType, setLoopType] = useState('');
  const [lengthFilter, setLengthFilter] = useState('');
  const [crossOnly, setCrossOnly] = useState(false);
  const [limit, setLimit] = useState(pageSize);

  const procNames = useMemo(() => new Map(analysis.processes.map(p => [p.id, p.name])), [analysis]);
  const term = query.trim().toLowerCase();
  const shown = useMemo(() => analysis.feedbackLoops.filter(row => {
    if (loopType && row.loop_type !== loopType) return false;
    if (lengthFilter && String(row.length) !== lengthFilter) return false;
    if (crossOnly && !row.cross_process) return false;
    if (!term) return true;
    return row.nodes.some(n => n.toLowerCase().includes(term))
      || row.processes.some(pid => (procNames.get(pid) ?? pid).toLowerCase().includes(term));
  }), [analysis, loopType, lengthFilter, crossOnly, term, procNames]);

  const exportFiltered = () => {
    const header = ['length', 'loop_type', 'nodes', 'cross_process', 'steps', 'pmids'];
    const body = shown.map(r => [
      r.length, r.loop_type, r.nodes.join(' -> '), r.cross_process ? 'YES' : 'NO',
      r.steps.map(s => `${s.from} ${s.polarity} ${s.to}`).join(' ; '),
      [...new Set(r.steps.flatMap(s => s.pmids))].join('|'),
    ]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-feedback-loops.tsv');
  };

  return <section aria-labelledby="loops-heading">
    <h2 id="loops-heading">Global signed causal feedback loops ({analysis.feedbackLoops.length})</h2>
    <p>Closed 2-node and 3-node cycles in SIGNOR 4.0 across HALO's human aging genes. Negative feedback loops (odd count of inhibitions) create homeostatic buffering and drug-rebound resistance; positive feedback loops (even count of inhibitions) form bistable cell-fate switches.</p>
    <div className="ct-filters">
      <label>Gene or process <input type="search" value={query} onChange={e => { setQuery(e.target.value); setLimit(pageSize); }} /></label>
      <label>Feedback sign <select value={loopType} onChange={e => { setLoopType(e.target.value); setLimit(pageSize); }}>
        <option value="">All ({analysis.feedbackLoops.length})</option>
        <option value="negative">Negative / homeostatic ({analysis.feedbackLoops.filter(r => r.loop_type === 'negative').length})</option>
        <option value="positive">Positive / bistable ({analysis.feedbackLoops.filter(r => r.loop_type === 'positive').length})</option>
        <option value="ambiguous">Ambiguous ({analysis.feedbackLoops.filter(r => r.loop_type === 'ambiguous').length})</option>
      </select></label>
      <label>Cycle length <select value={lengthFilter} onChange={e => { setLengthFilter(e.target.value); setLimit(pageSize); }}>
        <option value="">2 and 3 nodes</option>
        <option value="2">2-node loops ({analysis.feedbackLoops.filter(r => r.length === 2).length})</option>
        <option value="3">3-node loops ({analysis.feedbackLoops.filter(r => r.length === 3).length})</option>
      </select></label>
      <label><input type="checkbox" checked={crossOnly} onChange={e => { setCrossOnly(e.target.checked); setLimit(pageSize); }} /> Spans multiple hallmarks</label>
    </div>
    <div className="ct-bar">
      <p role="status">{countLabel(shown.length, 'signed feedback loop')}.</p>
      <div className="ct-actions">
        <button type="button" disabled={!shown.length} onClick={exportFiltered}>Download filtered (TSV)</button>
        <a href={tsvPath('feedback-loops')} download="feedback-loops.tsv">Full table (TSV)</a>
      </div>
    </div>
    <div className="table-scroll">
      <table className="data-table" aria-labelledby="loops-heading">
        <thead><tr>
          <th scope="col">Loop type</th>
          <th scope="col">Directed cycle</th>
          <th scope="col">Hallmarks and signaling</th>
        </tr></thead>
        <tbody>{shown.slice(0, limit).map((loop, idx) => <tr key={`${loop.nodes.join('-')}-${idx}`}>
          <th scope="row">
            <span className={`pol-tag loop-${loop.loop_type}`}>{loop.loop_type}</span>
            <small>{loop.length}-node{loop.direct_all ? ', all direct' : ''}</small>
          </th>
          <td>
            {loop.steps.map((s, si) => <span key={`${s.from}-${s.to}`}>
              {si === 0 && <strong>{s.from}</strong>}
              {' '}<span className={`step-${s.polarity}`}>--[{s.polarity}]--&gt;</span>{' '}
              <strong>{s.to}</strong>
            </span>)}
            <small>{[...new Set(loop.steps.flatMap(s => s.pmids))].slice(0, 4).map((pmid, i) => <span key={pmid}>
              {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
            </span>)}</small>
          </td>
          <td>
            {loop.processes.length > 0 ? loop.processes.map(pid => procNames.get(pid) ?? pid).join(', ') : 'Outside 14 processes'}
            <small><a href={sitePath(`cascade/?gene=${encodeURIComponent(loop.nodes[0])}&action=inhibit`)}>Trace {loop.nodes[0]} signaling</a></small>
          </td>
        </tr>)}</tbody>
      </table>
    </div>
    {limit < shown.length && <p><button type="button" onClick={() => setLimit(limit + pageSize)}>Show more loops ({shown.length - limit} remaining)</button></p>}
  </section>;
}

function ParadoxesView({ analysis }: { analysis: CrosstalkAnalysis }) {
  const [query, setQuery] = useState('');
  const [ptype, setPtype] = useState('');
  const [context, setContext] = useState('');
  const [directOnly, setDirectOnly] = useState(false);
  const [limit, setLimit] = useState(pageSize);

  const term = query.trim().toLowerCase();
  const shown = useMemo(() => analysis.paradoxes.filter(row => {
    if (ptype && row.paradox_type !== ptype) return false;
    if (context && row.context_match !== context) return false;
    if (directOnly && !row.direct) return false;
    if (!term) return true;
    return [row.from, row.to, ...row.mechanisms, ...row.residues].some(v => v.toLowerCase().includes(term));
  }), [analysis, ptype, context, directOnly, term]);

  const exportFiltered = () => {
    const header = ['paradox_type', 'from_gene', 'to_gene', 'signor_polarity', 'from_effect', 'to_effect', 'context_match', 'direct', 'mechanisms', 'pmids'];
    const body = shown.map(r => [
      r.paradox_type, r.from, r.to, r.polarity, r.effects[0], r.effects[1],
      r.context_match, r.direct ? 'YES' : 'NO', r.mechanisms.join('|'), r.pmids.join('|'),
    ]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-causal-paradoxes.tsv');
  };

  return <section aria-labelledby="paradoxes-heading">
    <h2 id="paradoxes-heading">Causal-vs-senescence paradoxes ({analysis.paradoxes.length})</h2>
    <p>Curated SIGNOR directed pairs whose molecular polarity appears opposite to their CellAge senescence effects (either A activates B while A and B have opposite senescence effects, or A inhibits B while both share the same senescence effect). Filter by cell context to separate primary/cancer cell-line mismatches from genuine feedback and pleiotropy.</p>
    <div className="ct-filters">
      <label>Gene or mechanism <input type="search" value={query} onChange={e => { setQuery(e.target.value); setLimit(pageSize); }} /></label>
      <label>Paradox type <select value={ptype} onChange={e => { setPtype(e.target.value); setLimit(pageSize); }}>
        <option value="">All paradoxes ({analysis.paradoxes.length})</option>
        <option value="activates_opposite">Activates yet opposite senescence ({analysis.paradoxes.filter(r => r.paradox_type === 'activates_opposite').length})</option>
        <option value="inhibits_concordant">Inhibits yet same senescence ({analysis.paradoxes.filter(r => r.paradox_type === 'inhibits_concordant').length})</option>
      </select></label>
      <label>CellAge context <select value={context} onChange={e => { setContext(e.target.value); setLimit(pageSize); }}>
        <option value="">All cell contexts</option>
        <option value="both_non_cancer">Both non-cancer cells ({analysis.paradoxes.filter(r => r.context_match === 'both_non_cancer').length})</option>
        <option value="both_cancer">Both cancer cells ({analysis.paradoxes.filter(r => r.context_match === 'both_cancer').length})</option>
        <option value="mixed">Mixed cancer and non-cancer ({analysis.paradoxes.filter(r => r.context_match === 'mixed').length})</option>
      </select></label>
      <label><input type="checkbox" checked={directOnly} onChange={e => { setDirectOnly(e.target.checked); setLimit(pageSize); }} /> Direct SIGNOR only</label>
    </div>
    <div className="ct-bar">
      <p role="status">{shown.length === 1 ? '1 causal-senescence paradox.' : `${shown.length} causal-senescence paradoxes.`}</p>
      <div className="ct-actions">
        <button type="button" disabled={!shown.length} onClick={exportFiltered}>Download filtered (TSV)</button>
        <a href={tsvPath('causal-paradoxes')} download="causal-paradoxes.tsv">Full table (TSV)</a>
      </div>
    </div>
    <div className="table-scroll">
      <table className="data-table" aria-labelledby="paradoxes-heading">
        <thead><tr>
          <th scope="col">SIGNOR edge</th>
          <th scope="col">CellAge phenotypes and context</th>
          <th scope="col">Mechanism and PubMed</th>
        </tr></thead>
        <tbody>{shown.slice(0, limit).map(row => <tr key={`${row.from_id}-${row.to_id}`}>
          <th scope="row">
            <a href={genePairPath(row.from, row.to)}>{row.from} to {row.to}</a>
            <small><span className={`pol-tag pol-${row.polarity}`}>{row.polarity}</span>{row.direct ? ' direct' : ' indirect'}{row.in_biogrid ? ', BioGRID' : ''}</small>
          </th>
          <td>
            {row.from}: {row.effects[0].toLowerCase()}; {row.to}: {row.effects[1].toLowerCase()}
            <small>Context: {row.context_match.replaceAll('_', ' ')}</small>
          </td>
          <td>
            {row.mechanisms.length ? row.mechanisms.join(', ') : 'Curated regulation'}
            {row.residues.length > 0 && ` (${row.residues.slice(0, 3).join(', ')})`}
            <small>{row.pmids.slice(0, 3).map((pmid, i) => <span key={pmid}>
              {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
            </span>)}</small>
          </td>
        </tr>)}</tbody>
      </table>
    </div>
    {limit < shown.length && <p><button type="button" onClick={() => setLimit(limit + pageSize)}>Show more paradoxes ({shown.length - limit} remaining)</button></p>}
  </section>;
}

function shortDisease(name: string) {
  const map: Record<string, string> = {
    'Alzheimer disease': 'Alzheimer',
    'Parkinson disease': 'Parkinson',
    'Coronary artery disease': 'CAD',
    'Atherosclerosis': 'Atheroscl.',
    'Heart failure': 'Heart fail.',
    'Type 2 diabetes': 'T2D',
    'Idiopathic pulmonary fibrosis': 'IPF',
    'Osteoarthritis': 'Osteoarth.',
    'Osteoporosis': 'Osteopor.',
    'Sarcopenia': 'Sarcopenia',
    'Chronic kidney disease': 'CKD',
    'Age-related macular degeneration': 'AMD',
  };
  return map[name] ?? name;
}

function DiseaseProxiesView({ analysis }: { analysis: CrosstalkAnalysis }) {
  const [metric, setMetric] = useState<DiseaseMetric>('total');
  const [selectedKey, setSelectedKey] = useState('R-HSA-2559583|EFO_0000768'); // Cellular Senescence x IPF
  const [pleioQuery, setPleioQuery] = useState('');
  const [pleioDisease, setPleioDisease] = useState('');
  const [limit, setLimit] = useState(25);

  const procNames = useMemo(() => new Map(analysis.processes.map(p => [p.id, p.name])), [analysis]);
  const disNames = useMemo(() => new Map(analysis.ageDiseases.map(d => [d.id, d.name])), [analysis]);

  const maxVal = useMemo(() => {
    let m = 1;
    for (const cell of analysis.diseaseCellMap.values()) {
      const v = metric === 'genetic' ? cell.genetic_genes : metric === 'clinical' ? cell.clinical_genes : cell.total_genes;
      if (v > m) m = v;
    }
    return m;
  }, [analysis, metric]);

  const selectedCell = analysis.diseaseCellMap.get(selectedKey);

  const shownPleio = useMemo(() => {
    const term = pleioQuery.trim().toLowerCase();
    return analysis.pleiotropicDiseaseGenes.filter(g => {
      if (pleioDisease && !g.diseases.some(d => d.id === pleioDisease)) return false;
      if (!term) return true;
      return g.symbol.toLowerCase().includes(term)
        || g.diseases.some(d => d.name.toLowerCase().includes(term));
    });
  }, [analysis, pleioQuery, pleioDisease]);

  const cellBg = (val: number) => {
    if (!val) return '#fff';
    const alpha = Math.min(0.86, 0.14 + (val / maxVal) * 0.72);
    if (metric === 'clinical') return `rgba(21, 128, 61, ${alpha.toFixed(2)})`;
    if (metric === 'genetic') return `rgba(29, 78, 216, ${alpha.toFixed(2)})`;
    return `rgba(43, 95, 115, ${alpha.toFixed(2)})`;
  };

  return <section aria-labelledby="disease-matrix-heading">
    <div className="matrix-head">
      <div>
        <h2 id="disease-matrix-heading">14 Aging hallmarks by 12 human age-related disease proxies</h2>
        <p>Open Targets Platform 26.09 (CC0 1.0) links restricted strictly to human genetic associations (GWAS credible sets, ClinVar/EVA, gene burden, ClinGen) or clinical trial precedence, excluding text-mining-only scores. Select any cell to inspect the genes bridging that aging process to a clinical indication.</p>
      </div>
      <label className="metric-select">Evidence layer
        <select value={metric} onChange={e => setMetric(e.target.value as DiseaseMetric)}>
          <option value="total">All genetic or clinical genes</option>
          <option value="genetic">Human genetic evidence only</option>
          <option value="clinical">Clinical trial / drug precedence only</option>
        </select>
      </label>
    </div>

    <div className="matrix-legend" aria-label="Disease matrix color scale">
      <span>Color scale:</span>
      <span className="lg-swatch lg-empty" /> 0 genes
      <span className={`lg-swatch ${metric === 'clinical' ? 'lg-pos-low' : metric === 'genetic' ? 'lg-blue-low' : 'lg-teal-low'}`} /> Lower overlap
      <span className={`lg-swatch ${metric === 'clinical' ? 'lg-pos' : metric === 'genetic' ? 'lg-blue-high' : 'lg-teal-high'}`} /> Higher overlap (max {maxVal} genes)
    </div>

    <div className="table-scroll">
      <table className="matrix-table" aria-label="14 aging hallmarks by 12 age-related disease proxies matrix">
        <thead>
          <tr>
            <th scope="col" className="matrix-corner">Aging process \ Disease</th>
            {analysis.ageDiseases.map(d => (
              <th scope="col" key={d.id} title={`${d.name} (${d.gene_count} HALO genes)`}><span>{shortDisease(d.name)}</span></th>
            ))}
          </tr>
        </thead>
        <tbody>
          {analysis.processes.map(proc => (
            <tr key={proc.id}>
              <th scope="row" title={proc.name}>{shortProc(proc.name)}</th>
              {analysis.ageDiseases.map(dis => {
                const key = `${proc.id}|${dis.id}`;
                const cell = analysis.diseaseCellMap.get(key);
                const val = !cell ? 0 : metric === 'genetic' ? cell.genetic_genes : metric === 'clinical' ? cell.clinical_genes : cell.total_genes;
                const darkText = (val / maxVal) > 0.54;
                return <td key={key} className={selectedKey === key ? 'selected-cell' : ''}>
                  <button
                    type="button"
                    className="matrix-btn"
                    style={{ background: cellBg(val), color: darkText ? '#fff' : '#18334b' }}
                    aria-label={`${proc.name} in ${dis.name}: ${cell?.total_genes ?? 0} genes (${cell?.genetic_genes ?? 0} genetic, ${cell?.clinical_genes ?? 0} clinical)`}
                    aria-pressed={selectedKey === key}
                    onClick={() => setSelectedKey(key)}
                  >
                    {val || ''}
                  </button>
                </td>;
              })}
            </tr>
          ))}
        </tbody>
      </table>
    </div>

    {selectedCell && <div className="cell-inspector" role="region" aria-label="Selected hallmark and disease proxy details">
      <h3>{procNames.get(selectedCell.process_id)} in {disNames.get(selectedCell.disease_id)}</h3>
      <p>
        <strong>{countLabel(selectedCell.total_genes, 'HALO gene')}</strong> with human genetic ({selectedCell.genetic_genes}) or clinical trial ({selectedCell.clinical_genes}) evidence in Open Targets 26.09.{' '}
        <a href={sitePath(`targets/?disease=${encodeURIComponent(selectedCell.disease_id)}&process=${encodeURIComponent(selectedCell.process_id)}`)}>
          Filter these genes in Targets
        </a>
        {' | '}
        <a href={sitePath(`targets/?disease=${encodeURIComponent(selectedCell.disease_id)}`)}>
          All {disNames.get(selectedCell.disease_id)} targets
        </a>
      </p>
      {selectedCell.genes.length > 0 && <div className="table-scroll">
        <table className="data-table" aria-label="Genes linking selected aging hallmark to selected disease">
          <thead><tr>
            <th scope="col">Gene</th>
            <th scope="col">Open Targets score</th>
            <th scope="col">CellAge &amp; DepMap</th>
            <th scope="col">Clinical drug stage</th>
          </tr></thead>
          <tbody>{selectedCell.genes.map(g => <tr key={g.id}>
            <th scope="row">
              <a href={sitePath(`?view=atlas&node=${encodeURIComponent(g.id)}`)}>{g.symbol}</a>
              <small><a href={entityPath(g.id)}>Records</a></small>
            </th>
            <td>
              {g.genetic_score !== null && <span>Genetics: {g.genetic_score.toFixed(2)}</span>}
              {g.genetic_score !== null && g.clinical_score !== null && '; '}
              {g.clinical_score !== null && <strong>Clinical: {g.clinical_score.toFixed(2)}</strong>}
            </td>
            <td>
              {g.cellage_effect ?? 'No CellAge'}
              <small>{g.is_essential === true ? 'DepMap essential' : g.is_essential === false ? 'Non-essential' : 'Essentiality n/a'}</small>
            </td>
            <td>
              {g.max_clinical_stage ? g.max_clinical_stage.replaceAll('_', ' ') : 'None'}
              {g.top_drugs.length > 0 && <small>{g.top_drugs.join(', ')}</small>}
            </td>
          </tr>)}</tbody>
        </table>
      </div>}
    </div>}

    <section className="pleio-section" aria-labelledby="pleio-heading">
      <h3 id="pleio-heading">Pleiotropic multi-disease aging targets ({analysis.pleiotropicDiseaseGenes.length} genes spanning 3+ age-related diseases)</h3>
      <p>Geroscience targets supported by human genetic or clinical evidence across three or more distinct age-related clinical indications.</p>
      <div className="ct-filters">
        <label>Gene or disease <input type="search" value={pleioQuery} onChange={e => { setPleioQuery(e.target.value); setLimit(25); }} /></label>
        <label>Includes disease <select value={pleioDisease} onChange={e => { setPleioDisease(e.target.value); setLimit(25); }}>
          <option value="">Any of 12 age-related diseases</option>
          {analysis.ageDiseases.map(d => <option key={d.id} value={d.id}>{d.name} ({d.gene_count})</option>)}
        </select></label>
        <a href={tsvPath('age-disease-proxies')} download="age-disease-proxies.tsv">Download all 1,155 links (TSV)</a>
      </div>
      <div className="table-scroll">
        <table className="data-table" aria-labelledby="pleio-heading">
          <thead><tr>
            <th scope="col">Gene</th>
            <th scope="col">Indications</th>
            <th scope="col">Age-related diseases (genetic / clinical)</th>
            <th scope="col">Clinical &amp; essentiality</th>
          </tr></thead>
          <tbody>{shownPleio.slice(0, limit).map(g => <tr key={g.id}>
            <th scope="row">
              <a href={sitePath(`?view=atlas&node=${encodeURIComponent(g.id)}`)}>{g.symbol}</a>
              <small><a href={entityPath(g.id)}>Records</a></small>
            </th>
            <td><strong>{g.disease_count}</strong><small>{g.genetic_disease_count} gen, {g.clinical_disease_count} clin</small></td>
            <td>{g.diseases.map(d => `${d.name} (${[d.g !== null && 'gen', d.c !== null && 'clin'].filter(Boolean).join('+')})`).join('; ')}</td>
            <td>
              {g.max_clinical_stage ? g.max_clinical_stage.replaceAll('_', ' ') : 'No drug'}
              <small>{g.is_essential === true ? 'DepMap essential' : g.is_essential === false ? 'Non-essential' : 'n/a'}{g.cellage_effect ? `; CellAge: ${g.cellage_effect}` : ''}</small>
            </td>
          </tr>)}</tbody>
        </table>
      </div>
      {limit < shownPleio.length && <p><button type="button" onClick={() => setLimit(limit + 25)}>Show more multi-disease targets ({shownPleio.length - limit} remaining)</button></p>}
    </section>
  </section>;
}
