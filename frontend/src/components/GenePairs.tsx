import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type StudyPair } from '../lib/api';
import { assaysByPaper, countLabel } from '../lib/assays';
import { downloadText } from '../lib/download';
import { cellAgePapers, compareGenes, type GeneComparison } from '../lib/genePairs';
import { geneSuggestions, reactionGenes, resolveGene } from '../lib/reactionGenes';
import { diagramLink, loadReactionIndex } from '../lib/reactionSearch';
import { atlasSelectionPath, entityPath, genePairPath, isPages, sitePath } from '../lib/site';

const paperUrl = (pmid: string) => 'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(pmid) + '/';
const tsvPath = (table: string) => isPages ? sitePath('data/' + table + '.tsv') : sitePath('api/v1/export/cross-source/' + table + '.tsv');
const pageSize = 25;

type DirectoryTab =
  | 'same-paper'
  | 'causal'
  | 'opposing'
  | 'concordant'
  | 'gap-candidates'
  | 'process-bridges'
  | 'chemicals';
const validTabs = new Set<DirectoryTab>([
  'same-paper', 'causal', 'opposing', 'concordant', 'gap-candidates', 'process-bridges', 'chemicals',
]);

function formatCellContext(flag: string | null) {
  if (flag === 'Yes') return 'cancer cells';
  if (flag === 'No') return 'non-cancer cells';
  if (flag === 'Mixed') return 'cancer and non-cancer cells';
  return 'no CellAge study';
}

function formatContextMatch(match: string) {
  if (match === 'both_non_cancer') return 'Both genes tested in non-cancer cells';
  if (match === 'both_cancer') return 'Both genes tested in cancer cells';
  if (match === 'mixed') return 'Mixed cancer and non-cancer cell contexts';
  return 'Cell context incomplete';
}

function formatEffect(effect: string | null) {
  if (effect === 'Induces') return 'induces senescence';
  if (effect === 'Inhibits') return 'inhibits senescence';
  if (effect === 'Unclear') return 'unclear senescence effect';
  return 'no CellAge record';
}

function serializeTsv(rows: (string | number | null | undefined)[][]) {
  return rows.map(fields => fields.map(value => {
    const text = value == null ? '' : String(value);
    return /[\t\n\r"]/.test(text) ? '"' + text.replaceAll('"', '""') + '"' : text;
  }).join('\t')).join('\n') + '\n';
}

function PaperCitation({ pmid }: { pmid: string }) {
  const paper = cellAgePapers[pmid];
  return paper ? <><a href={paperUrl(pmid)}>{paper.title}</a><small>{paper.journal}, {paper.date}. PMID {pmid}</small></>
    : <a href={paperUrl(pmid)}>PMID {pmid}</a>;
}

export default function GenePairs() {
  const [terms, setTerms] = useState<[string, string]>();
  const [tab, setTab] = useState<DirectoryTab>('same-paper');
  const [demoNote, setDemoNote] = useState(false);
  useEffect(() => {
    const read = () => {
      const params = new URLSearchParams(location.search);
      setTerms([params.get('a')?.trim() ?? '', params.get('b')?.trim() ?? '']);
      const view = params.get('view') as DirectoryTab;
      setTab(validTabs.has(view) ? view : 'same-paper');
    };
    read();
    window.addEventListener('popstate', read);
    return () => window.removeEventListener('popstate', read);
  }, []);
  const switchTab = (next: DirectoryTab) => {
    setTab(next);
    const url = new URL(location.href);
    url.searchParams.delete('a');
    url.searchParams.delete('b');
    if (next === 'same-paper') url.searchParams.delete('view');
    else url.searchParams.set('view', next);
    history.pushState(null, '', url);
  };
  const [left, right] = terms ?? ['', ''];
  const a = resolveGene(left), b = resolveGene(right);
  const first = a ? reactionGenes[a].symbol : left;
  const second = b ? reactionGenes[b].symbol : right;
  const unknown = [left, right].filter(term => term && !resolveGene(term));
  return <>
    <form className="pair-form" method="get" action={genePairPath()} key={JSON.stringify(terms)}>
      <label>First gene<input name="a" defaultValue={first} list="pair-gene-symbols" required disabled={!terms}
        autoComplete="off" spellCheck={false} aria-describedby="pair-input-hint" /></label>
      <label>Second gene<input name="b" defaultValue={second} list="pair-gene-symbols" required disabled={!terms}
        autoComplete="off" spellCheck={false} aria-describedby="pair-input-hint" /></label>
      {terms && <datalist id="pair-gene-symbols">{geneSuggestions.map(name => <option key={name} value={name} />)}</datalist>}
      <button type="submit" disabled={!terms}>Compare genes</button>
      <button
        type="button"
        className="demo-btn"
        disabled={!terms}
        title="Compare ATM and CDK2 (directed 2-hop phosphorylation inhibition path)"
        onClick={() => {
          setTerms(['ATM', 'CDK2']);
          const url = new URL(location.href);
          url.searchParams.set('a', 'ATM');
          url.searchParams.set('b', 'CDK2');
          url.searchParams.delete('view');
          history.pushState(null, '', url);
          setDemoNote(true);
        }}
      >
        Try demo data
      </button>
    </form>
    {demoNote && (
      <div className="demo-banner" role="status">
        <span>
          Demo loaded: ATM vs CDK2 (directed causal inhibition path ATM -&gt; CDKN1B -&gt; CDK2, shared pathways and assays). Sources: SIGNOR 4.0 (Lo Surdo et al., 2023,{' '}
          <a href="https://doi.org/10.1093/nar/gkac883" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkac883</a>), BioGRID 4.4.244 (Oughtred et al., 2021,{' '}
          <a href="https://doi.org/10.1002/pro.3978" target="_blank" rel="noopener noreferrer">doi:10.1002/pro.3978</a>), and Reactome 98 (Milacic et al., 2024,{' '}
          <a href="https://doi.org/10.1093/nar/gkad1025" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkad1025</a>).
        </span>
        <button type="button" onClick={() => setDemoNote(false)}>Dismiss</button>
      </div>
    )}
    <p className="pair-hint" id="pair-input-hint">Use a gene symbol, alias or NCBI Gene ID.</p>
    {unknown.length > 0 ? <p role="alert">No unique atlas gene matches {unknown.map(term => '“' + term + '”').join(', ')}.</p>
      : a && a === b ? <p role="alert">Both entries refer to {first}. Choose a different second gene.</p>
      : null}
    {terms && (a && b && a !== b
      ? <PairResults first={first} second={second} />
      : <CrossSourceDirectory tab={tab} onTab={switchTab} />)}
  </>;
}

function CrossSourceDirectory({ tab, onTab }: { tab: DirectoryTab; onTab: (next: DirectoryTab) => void }) {
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [crossFailed, setCrossFailed] = useState(false);
  useEffect(() => {
    let active = true;
    api.crossSource().then(data => { if (active) setCross(data); })
      .catch(() => { if (active) setCrossFailed(true); });
    return () => { active = false; };
  }, []);

  const causalCount = cross?.causal_interactions?.length;
  const chemCount = cross?.chemical_modulators?.length;
  const opposingCount = useMemo(() => cross?.reaction_pairs.filter(r => r.category === 'opposing').length, [cross]);
  const concordantCount = useMemo(() => cross?.reaction_pairs.filter(r => r.category === 'concordant').length, [cross]);
  const gapCount = cross?.gap_candidates.length;
  const bridgeCount = cross?.process_bridges.length;

  return <div className="cross-source-shell">
    <div className="directory-tabs" role="group" aria-label="Cross-source pair views">
      <button type="button" aria-pressed={tab === 'same-paper'} onClick={() => onTab('same-paper')}>Same paper</button>
      <button type="button" aria-pressed={tab === 'causal'} onClick={() => onTab('causal')}>
        Causal signaling{causalCount !== undefined ? ` (${causalCount.toLocaleString('en-US')})` : ''}
      </button>
      <button type="button" aria-pressed={tab === 'opposing'} onClick={() => onTab('opposing')}>
        Opposing in reaction{opposingCount !== undefined ? ` (${opposingCount})` : ''}
      </button>
      <button type="button" aria-pressed={tab === 'concordant'} onClick={() => onTab('concordant')}>
        Concordant in reaction{concordantCount !== undefined ? ` (${concordantCount})` : ''}
      </button>
      <button type="button" aria-pressed={tab === 'gap-candidates'} onClick={() => onTab('gap-candidates')}>
        GenAge not in CellAge{gapCount !== undefined ? ` (${gapCount})` : ''}
      </button>
      <button type="button" aria-pressed={tab === 'process-bridges'} onClick={() => onTab('process-bridges')}>
        Process bridges{bridgeCount !== undefined ? ` (${bridgeCount.toLocaleString('en-US')})` : ''}
      </button>
      <button type="button" aria-pressed={tab === 'chemicals'} onClick={() => onTab('chemicals')}>
        Chemical modulators{chemCount !== undefined ? ` (${chemCount})` : ''}
      </button>
    </div>
    {tab === 'same-paper' && <StudyDirectory />}
    {tab === 'causal' && <CausalSignalingDirectory data={cross} failed={crossFailed} />}
    {tab === 'opposing' && <ReactionPairsDirectory key="opposing" data={cross} failed={crossFailed} category="opposing" />}
    {tab === 'concordant' && <ReactionPairsDirectory key="concordant" data={cross} failed={crossFailed} category="concordant" />}
    {tab === 'gap-candidates' && <GapCandidatesDirectory data={cross} failed={crossFailed} />}
    {tab === 'process-bridges' && <ProcessBridgesDirectory data={cross} failed={crossFailed} />}
    {tab === 'chemicals' && <ChemicalModulatorsDirectory data={cross} failed={crossFailed} />}
  </div>;
}

function StudyDirectory() {
  const [rows, setRows] = useState<StudyPair[]>();
  const [failed, setFailed] = useState(false);
  const [query, setQuery] = useState('');
  const [both, setBoth] = useState(false);
  useEffect(() => {
    let current = true;
    api.studyPairs().then(result => { if (current) setRows(result); })
      .catch(() => { if (current) setFailed(true); });
    return () => { current = false; };
  }, []);
  const term = query.trim().toUpperCase().replace(/^PMID\s*:?\s*(?=\d)/, '');
  const shown = rows?.filter(row => (!both || row.cellage_genes.length === 2) &&
    [...row.genes, row.pmid, cellAgePapers[row.pmid]?.title].some(value => value?.toUpperCase().includes(term)));
  return <section className="study-directory" aria-labelledby="study-pairs-heading">
    <h2 id="study-pairs-heading">Gene pairs studied in the same paper</h2>
    <p>BioGRID cites the paper for a physical association between the two gene products. CellAge cites it for a senescence observation in one or both genes.</p>
    {failed ? <p role="alert">The study list could not be loaded. <a href={genePairPath()}>Retry</a></p>
      : !shown ? <p role="status">Loading study pairs…</p> : <>
        <div className="study-filters"><label>Gene, paper title or PMID <input type="search" value={query}
          onChange={e => setQuery(e.target.value)} /></label>
          <label><input type="checkbox" checked={both} onChange={e => setBoth(e.target.checked)} /> Both genes in the CellAge study</label>
        </div>
        <p role="status">{countLabel(new Set(shown.map(row => row.relation_id)).size, 'gene pair')} in {countLabel(new Set(shown.map(row => row.pmid)).size, 'paper')}.</p>
        {shown.length > 0 && <table className="data-table" aria-labelledby="study-pairs-heading">
          <thead><tr><th scope="col">Gene pair</th><th scope="col">Paper</th></tr></thead>
          <tbody>{shown.map(row => <tr key={row.relation_id + '-' + row.pmid}>
            <th scope="row"><a href={genePairPath(...row.genes)}>{row.genes.join(' and ')}</a>
              <small>CellAge study of {row.cellage_genes.join(' and ')}</small></th>
            <td><PaperCitation pmid={row.pmid} /></td>
          </tr>)}</tbody>
        </table>}
      </>}
  </section>;
}

function ReactionPairsDirectory({ data, failed, category }: {
  data?: CrossSourceIndex; failed: boolean; category: 'opposing' | 'concordant';
}) {
  const [query, setQuery] = useState('');
  const [context, setContext] = useState('');
  const [effect, setEffect] = useState('');
  const [limit, setLimit] = useState(pageSize);

  const isOpposing = category === 'opposing';
  const baseRows = useMemo(
    () => (data?.reaction_pairs ?? []).filter(row => row.category === category),
    [data, category],
  );
  const term = query.trim().toLowerCase();
  const shown = useMemo(() => baseRows.filter(row => {
    if (context && row.context_match !== context) return false;
    if (!isOpposing && effect && row.effects[0] !== effect) return false;
    if (!term) return true;
    const rxnText = row.shared_reactions.map(id => id + ' ' + (data?.reactions[id]?.name ?? '')).join(' ');
    return [...row.genes, rxnText, ...row.methods].some(v => v.toLowerCase().includes(term));
  }), [baseRows, context, effect, isOpposing, term, data]);

  const exportFiltered = () => {
    const header = ['gene_a', 'gene_b', 'effect_a', 'effect_b', 'cancer_cell_a', 'cancer_cell_b',
      'context_match', 'biogrid_papers', 'biogrid_assays', 'low_throughput_assays', 'shared_reaction_count', 'shared_reaction_ids'];
    const body = shown.map(r => [r.genes[0], r.genes[1], r.effects[0], r.effects[1], r.cancer_cells[0], r.cancer_cells[1],
      r.context_match, r.papers, r.assays, r.low_throughput_assays, r.reaction_count, r.shared_reactions.join('|')]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8',
      `halo-${category}-reaction-pairs.tsv`);
  };

  return <section className="study-directory" aria-labelledby="reaction-pairs-heading">
    <h2 id="reaction-pairs-heading">
      {isOpposing ? 'Opposing senescence pairs in the same reaction' : 'Concordant senescence pairs in the same reaction'}
    </h2>
    <p>{isOpposing
      ? 'Both gene products have a BioGRID physical association and share at least one Reactome reaction, while CellAge reports opposite senescence effects (one induces, one inhibits). Check whether both genes were tested in cancer or non-cancer cells.'
      : 'Both gene products have a BioGRID physical association, share at least one Reactome reaction, and carry the same reported CellAge senescence effect.'}</p>
    {failed ? <p role="alert">The cross-source index could not be loaded. <a href={sitePath('compare/?view=' + category)}>Retry</a></p>
      : !data ? <p role="status">Loading reaction pairs…</p> : <>
        <div className="study-filters">
          <label>Gene or reaction <input type="search" value={query} onChange={e => { setQuery(e.target.value); setLimit(pageSize); }} /></label>
          <label>Cell context <select value={context} onChange={e => { setContext(e.target.value); setLimit(pageSize); }}>
            <option value="">All cell contexts ({baseRows.length})</option>
            <option value="both_non_cancer">Both non-cancer cells ({baseRows.filter(r => r.context_match === 'both_non_cancer').length})</option>
            <option value="both_cancer">Both cancer cells ({baseRows.filter(r => r.context_match === 'both_cancer').length})</option>
            <option value="mixed">Mixed cancer and non-cancer ({baseRows.filter(r => r.context_match === 'mixed').length})</option>
          </select></label>
          {!isOpposing && <label>Effect <select value={effect} onChange={e => { setEffect(e.target.value); setLimit(pageSize); }}>
            <option value="">Both effects</option>
            <option value="Induces">Both induce senescence</option>
            <option value="Inhibits">Both inhibit senescence</option>
          </select></label>}
        </div>
        <div className="directory-bar">
          <p role="status">{countLabel(shown.length, 'gene pair')}.</p>
          <div className="directory-actions">
            <button type="button" disabled={!shown.length} onClick={exportFiltered}>Download filtered (TSV)</button>
            {isOpposing && <a href={tsvPath('opposing-reaction-pairs')} download="opposing-reaction-pairs.tsv">Full table (TSV)</a>}
          </div>
        </div>
        {shown.length > 0 && <table className="data-table" aria-labelledby="reaction-pairs-heading">
          <thead><tr>
            <th scope="col">Gene pair</th>
            <th scope="col">Shared Reactome reactions</th>
            <th scope="col">BioGRID support</th>
          </tr></thead>
          <tbody>{shown.slice(0, limit).map(row => {
            const firstRxn = row.shared_reactions[0];
            const meta = data.reactions[firstRxn];
            return <tr key={row.relation_id}>
              <th scope="row">
                <a href={genePairPath(row.genes[0], row.genes[1])}>{row.genes[0]} and {row.genes[1]}</a>
                <small>{row.genes[0]}: {formatEffect(row.effects[0])} ({formatCellContext(row.cancer_cells[0])})</small>
                <small>{row.genes[1]}: {formatEffect(row.effects[1])} ({formatCellContext(row.cancer_cells[1])})</small>
              </th>
              <td>
                <strong>{countLabel(row.reaction_count, 'reaction')}</strong>
                {meta && <small><a href={sitePath('pathway/' + meta.diagram + '/#' + meta.glyph)}>{meta.name}</a> ({firstRxn})</small>}
              </td>
              <td>
                {countLabel(row.papers, 'paper')}, {countLabel(row.assays, 'assay')}
                <small>{countLabel(row.low_throughput_assays, 'low-throughput assay')}</small>
              </td>
            </tr>;
          })}</tbody>
        </table>}
        {limit < shown.length && <p><button type="button" onClick={() => setLimit(limit + pageSize)}>Show more pairs ({shown.length - limit} remaining)</button></p>}
      </>}
  </section>;
}

function GapCandidatesDirectory({ data, failed }: { data?: CrossSourceIndex; failed: boolean }) {
  const [query, setQuery] = useState('');
  const [process, setProcess] = useState('');
  const procNames = useMemo(() => new Map((data?.processes ?? []).map(p => [p.id, p.name])), [data]);
  const term = query.trim().toLowerCase();
  const shown = useMemo(() => (data?.gap_candidates ?? []).filter(row => {
    if (process && !row.processes.includes(process)) return false;
    if (!term) return true;
    return [row.symbol, row.entrez, row.inclusion_basis, ...row.co_reaction_partners.map(p => p.symbol)]
      .some(v => v.toLowerCase().includes(term));
  }), [data, process, term]);

  return <section className="study-directory" aria-labelledby="gap-candidates-heading">
    <h2 id="gap-candidates-heading">GenAge candidates without a CellAge senescence record</h2>
    <p>Human genes listed in GenAge build {data?.sources.genage.build ?? 21} with no CellAge build {data?.sources.cellage.build ?? 3} entry, ranked by how many CellAge senescence genes they both physically bind in BioGRID and share a Reactome reaction with.</p>
    {failed ? <p role="alert">The candidate table could not be loaded. <a href={sitePath('compare/?view=gap-candidates')}>Retry</a></p>
      : !data ? <p role="status">Loading GenAge candidates…</p> : <>
        <div className="study-filters">
          <label>Gene, partner or inclusion basis <input type="search" value={query} onChange={e => setQuery(e.target.value)} /></label>
          <label>Reactome process <select value={process} onChange={e => setProcess(e.target.value)}>
            <option value="">All processes</option>
            {data.processes.map(p => <option key={p.id} value={p.id}>{p.name}</option>)}
          </select></label>
        </div>
        <div className="directory-bar">
          <p role="status">{countLabel(shown.length, 'GenAge candidate')}.</p>
          <div className="directory-actions">
            <a href={tsvPath('senescence-gap-candidates')} download="senescence-gap-candidates.tsv">Download candidates (TSV)</a>
          </div>
        </div>
        {shown.length > 0 && <table className="data-table" aria-labelledby="gap-candidates-heading">
          <thead><tr>
            <th scope="col">GenAge gene</th>
            <th scope="col">Co-reaction CellAge binding partners</th>
            <th scope="col">CellAge partners</th>
          </tr></thead>
          <tbody>{shown.map(row => <tr key={row.id}>
            <th scope="row">
              <a href={entityPath(row.id)}>{row.symbol}</a>
              <small>GenAge basis: {row.inclusion_basis}</small>
              {row.processes.length > 0 && <small>{row.processes.map(id => procNames.get(id) ?? id).join(', ')}</small>}
            </th>
            <td>
              <strong>{countLabel(row.co_reaction_partners.length, 'partner')} across {countLabel(row.co_reaction_count, 'reaction')}</strong>
              <small className="inline-links">{row.co_reaction_partners.slice(0, 5).map((p, i) => <span key={p.symbol}>
                {i > 0 && ', '}<a href={genePairPath(row.symbol, p.symbol)}>{p.symbol}</a> ({p.effect.toLowerCase()})
              </span>)}{row.co_reaction_partners.length > 5 && `, plus ${row.co_reaction_partners.length - 5} more`}</small>
            </td>
            <td>
              {row.total_cellage_partners} total
              <small>{row.inducing_partners} induce, {row.inhibiting_partners} inhibit</small>
            </td>
          </tr>)}</tbody>
        </table>}
      </>}
  </section>;
}

function ProcessBridgesDirectory({ data, failed }: { data?: CrossSourceIndex; failed: boolean }) {
  const [query, setQuery] = useState('');
  const [firstProc, setFirstProc] = useState('');
  const [secondProc, setSecondProc] = useState('');
  const [limit, setLimit] = useState(pageSize);
  const procNames = useMemo(() => new Map((data?.processes ?? []).map(p => [p.id, p.name])), [data]);
  const term = query.trim().toLowerCase();

  const shown = useMemo(() => (data?.process_bridges ?? []).filter(row => {
    const [pa, pb] = row.processes;
    if (firstProc && secondProc) {
      const forward = pa.includes(firstProc) && pb.includes(secondProc);
      const reverse = pb.includes(firstProc) && pa.includes(secondProc);
      if (!forward && !reverse) return false;
    } else if (firstProc || secondProc) {
      const target = firstProc || secondProc;
      if (!pa.includes(target) && !pb.includes(target)) return false;
    }
    if (!term) return true;
    return row.genes.some(g => g.toLowerCase().includes(term));
  }), [data, firstProc, secondProc, term]);

  const exportFiltered = () => {
    const header = ['gene_a', 'gene_b', 'processes_a', 'processes_b', 'effect_a', 'effect_b', 'biogrid_relation_id', 'biogrid_assays', 'biogrid_papers'];
    const body = shown.map(r => [
      r.genes[0], r.genes[1],
      r.processes[0].map(id => procNames.get(id) ?? id).join('|'),
      r.processes[1].map(id => procNames.get(id) ?? id).join('|'),
      r.effects[0] ?? '', r.effects[1] ?? '', r.relation_id, r.assays, r.papers,
    ]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-process-bridges.tsv');
  };

  return <section className="study-directory" aria-labelledby="process-bridges-heading">
    <h2 id="process-bridges-heading">Physical associations bridging disjoint aging processes</h2>
    <p>BioGRID physical pairs where the two human genes belong to non-overlapping Reactome aging processes in HALO. Select two processes to inspect cross-pathway physical coupling.</p>
    {failed ? <p role="alert">The process bridge index could not be loaded. <a href={sitePath('compare/?view=process-bridges')}>Retry</a></p>
      : !data ? <p role="status">Loading process bridges…</p> : <>
        <div className="study-filters">
          <label>Gene <input type="search" value={query} onChange={e => { setQuery(e.target.value); setLimit(pageSize); }} /></label>
          <label>First process <select value={firstProc} onChange={e => { setFirstProc(e.target.value); setLimit(pageSize); }}>
            <option value="">Any process</option>
            {data.processes.map(p => <option key={p.id} value={p.id}>{p.name}</option>)}
          </select></label>
          <label>Second process <select value={secondProc} onChange={e => { setSecondProc(e.target.value); setLimit(pageSize); }}>
            <option value="">Any process</option>
            {data.processes.map(p => <option key={p.id} value={p.id}>{p.name}</option>)}
          </select></label>
        </div>
        <div className="directory-bar">
          <p role="status">{countLabel(shown.length, 'cross-process pair')}.</p>
          <div className="directory-actions">
            <button type="button" disabled={!shown.length} onClick={exportFiltered}>Download filtered (TSV)</button>
            <a href={tsvPath('process-bridges')} download="process-bridges.tsv">Full table (TSV)</a>
          </div>
        </div>
        {shown.length > 0 && <table className="data-table" aria-labelledby="process-bridges-heading">
          <thead><tr>
            <th scope="col">Gene pair</th>
            <th scope="col">Connected Reactome processes</th>
            <th scope="col">BioGRID support</th>
          </tr></thead>
          <tbody>{shown.slice(0, limit).map(row => <tr key={row.relation_id}>
            <th scope="row">
              <a href={genePairPath(row.genes[0], row.genes[1])}>{row.genes[0]} and {row.genes[1]}</a>
              <small>{row.genes[0]}: {formatEffect(row.effects[0])}; {row.genes[1]}: {formatEffect(row.effects[1])}</small>
            </th>
            <td>
              <span>{row.genes[0]}: {row.processes[0].map(id => procNames.get(id) ?? id).join(', ')}</span>
              <small>{row.genes[1]}: {row.processes[1].map(id => procNames.get(id) ?? id).join(', ')}</small>
            </td>
            <td>{countLabel(row.papers, 'paper')}, {countLabel(row.assays, 'assay')}</td>
          </tr>)}</tbody>
        </table>}
        {limit < shown.length && <p><button type="button" onClick={() => setLimit(limit + pageSize)}>Show more pairs ({shown.length - limit} remaining)</button></p>}
      </>}
  </section>;
}

function CausalSignalingDirectory({ data, failed }: { data?: CrossSourceIndex; failed: boolean }) {
  const [query, setQuery] = useState('');
  const [polarity, setPolarity] = useState('');
  const [mechanism, setMechanism] = useState('');
  const [directOnly, setDirectOnly] = useState(false);
  const [biogridOnly, setBiogridOnly] = useState(false);
  const [limit, setLimit] = useState(pageSize);

  const allRows = data?.causal_interactions ?? [];
  const mechanisms = useMemo(() => {
    const counts = new Map<string, number>();
    for (const row of allRows) {
      for (const m of row.mechanisms) counts.set(m, (counts.get(m) ?? 0) + 1);
    }
    return [...counts.entries()].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0])).slice(0, 14);
  }, [allRows]);

  const term = query.trim().toLowerCase();
  const shown = useMemo(() => allRows.filter(row => {
    if (polarity && row.polarity !== polarity) return false;
    if (mechanism && !row.mechanisms.includes(mechanism)) return false;
    if (directOnly && !row.direct) return false;
    if (biogridOnly && !row.in_biogrid) return false;
    if (!term) return true;
    return [row.from, row.to, ...row.mechanisms, ...row.residues, ...row.pmids]
      .some(v => v.toLowerCase().includes(term));
  }), [allRows, polarity, mechanism, directOnly, biogridOnly, term]);

  const exportFiltered = () => {
    const header = ['from_gene', 'to_gene', 'polarity', 'mechanisms', 'residues', 'direct', 'records', 'pmids', 'in_biogrid'];
    const body = shown.map(r => [
      r.from, r.to, r.polarity, r.mechanisms.join('|'), r.residues.join('|'),
      r.direct ? 'YES' : 'NO', r.records, r.pmids.join('|'), r.in_biogrid ? 'YES' : 'NO',
    ]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-causal-interactions.tsv');
  };

  return <section className="study-directory" aria-labelledby="causal-signaling-heading">
    <h2 id="causal-signaling-heading">Directed causal signaling between human aging genes (SIGNOR {data?.sources.signor?.release ?? '4.0'})</h2>
    <p>Manually curated, PMID-cited directed human interactions specifying whether one gene product activates or inhibits another, with molecular mechanism and modification site.</p>
    {failed ? <p role="alert">The causal signaling index could not be loaded. <a href={sitePath('compare/?view=causal')}>Retry</a></p>
      : !data ? <p role="status">Loading causal interactions…</p> : <>
        <div className="study-filters">
          <label>Gene, site or PMID <input type="search" value={query} onChange={e => { setQuery(e.target.value); setLimit(pageSize); }} /></label>
          <label>Sign <select value={polarity} onChange={e => { setPolarity(e.target.value); setLimit(pageSize); }}>
            <option value="">All signs ({allRows.length.toLocaleString('en-US')})</option>
            <option value="activates">Activates / up-regulates ({allRows.filter(r => r.polarity === 'activates').length.toLocaleString('en-US')})</option>
            <option value="inhibits">Inhibits / down-regulates ({allRows.filter(r => r.polarity === 'inhibits').length.toLocaleString('en-US')})</option>
            <option value="mixed">Activates and inhibits ({allRows.filter(r => r.polarity === 'mixed').length})</option>
          </select></label>
          <label>Mechanism <select value={mechanism} onChange={e => { setMechanism(e.target.value); setLimit(pageSize); }}>
            <option value="">All mechanisms</option>
            {mechanisms.map(([m, n]) => <option key={m} value={m}>{m} ({n})</option>)}
          </select></label>
          <label><input type="checkbox" checked={directOnly} onChange={e => { setDirectOnly(e.target.checked); setLimit(pageSize); }} /> Direct only</label>
          <label><input type="checkbox" checked={biogridOnly} onChange={e => { setBiogridOnly(e.target.checked); setLimit(pageSize); }} /> Also in BioGRID</label>
        </div>
        <div className="directory-bar">
          <p role="status">{countLabel(shown.length, 'directed causal pair')}.</p>
          <div className="directory-actions">
            <button type="button" disabled={!shown.length} onClick={exportFiltered}>Download filtered (TSV)</button>
            <a href={tsvPath('causal-interactions')} download="causal-interactions.tsv">Full table (TSV)</a>
          </div>
        </div>
        {shown.length > 0 && <table className="data-table" aria-labelledby="causal-signaling-heading">
          <thead><tr>
            <th scope="col">Directed pair</th>
            <th scope="col">Mechanism and site</th>
            <th scope="col">PubMed support</th>
          </tr></thead>
          <tbody>{shown.slice(0, limit).map(row => <tr key={`${row.from_id}-${row.to_id}`}>
            <th scope="row">
              <a href={genePairPath(row.from, row.to)}>{row.from} to {row.to}</a>
              <small><span className={`pol-tag pol-${row.polarity}`}>{row.polarity}</span>{row.direct ? ' direct' : ' indirect'}{row.in_biogrid ? ', also in BioGRID' : ''}</small>
            </th>
            <td>
              {row.mechanisms.length ? row.mechanisms.join(', ') : row.effects.join(', ')}
              {row.residues.length > 0 && <small>Sites: {row.residues.slice(0, 5).join(', ')}{row.residues.length > 5 ? ` (+${row.residues.length - 5})` : ''}</small>}
            </td>
            <td>
              {countLabel(row.pmids.length, 'paper')}, {countLabel(row.records, 'record')}
              <small>{row.pmids.slice(0, 3).map((pmid, i) => <span key={pmid}>
                {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
              </span>)}</small>
            </td>
          </tr>)}</tbody>
        </table>}
        {limit < shown.length && <p><button type="button" onClick={() => setLimit(limit + pageSize)}>Show more pairs ({shown.length - limit} remaining)</button></p>}
      </>}
  </section>;
}

function ChemicalModulatorsDirectory({ data, failed }: { data?: CrossSourceIndex; failed: boolean }) {
  const [query, setQuery] = useState('');
  const [polarity, setPolarity] = useState('');
  const [drugAgeOnly, setDrugAgeOnly] = useState(false);
  const [limit, setLimit] = useState(pageSize);

  const allRows = data?.chemical_modulators ?? [];
  const term = query.trim().toLowerCase();
  const shown = useMemo(() => allRows.filter(row => {
    if (polarity && row.polarity !== polarity) return false;
    if (drugAgeOnly && !row.drugage) return false;
    if (!term) return true;
    return [row.compound, row.compound_id, row.gene, row.drugage?.name ?? '', ...row.mechanisms]
      .some(v => v.toLowerCase().includes(term));
  }), [allRows, polarity, drugAgeOnly, term]);

  const exportFiltered = () => {
    const header = ['compound', 'compound_id', 'target_gene', 'polarity', 'mechanisms', 'pmids', 'drugage_name', 'drugage_sig_increases', 'drugage_assays', 'drugage_species'];
    const body = shown.map(r => [
      r.compound, r.compound_id, r.gene, r.polarity, r.mechanisms.join('|'), r.pmids.join('|'),
      r.drugage?.name ?? '', r.drugage?.significant_increases ?? '', r.drugage?.assays ?? '',
      r.drugage ? r.drugage.species.join('|') : '',
    ]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-chemical-modulators.tsv');
  };

  return <section className="study-directory" aria-labelledby="chemical-modulators-heading">
    <h2 id="chemical-modulators-heading">Curated chemical modulators of human aging genes</h2>
    <p>SIGNOR {data?.sources.signor?.release ?? '4.0'} records human chemical-to-protein regulation backed by PubMed citations. Where a compound also appears in HAGR DrugAge build {data?.sources.drugage?.build ?? 5}, model-organism lifespan assays are listed separately and do not imply human lifespan extension.</p>
    {failed ? <p role="alert">The chemical modulator index could not be loaded. <a href={sitePath('compare/?view=chemicals')}>Retry</a></p>
      : !data ? <p role="status">Loading chemical modulators…</p> : <>
        <div className="study-filters">
          <label>Compound or target gene <input type="search" value={query} onChange={e => { setQuery(e.target.value); setLimit(pageSize); }} /></label>
          <label>Effect on target <select value={polarity} onChange={e => { setPolarity(e.target.value); setLimit(pageSize); }}>
            <option value="">All effects ({allRows.length})</option>
            <option value="inhibits">Inhibits target ({allRows.filter(r => r.polarity === 'inhibits').length})</option>
            <option value="activates">Activates target ({allRows.filter(r => r.polarity === 'activates').length})</option>
          </select></label>
          <label><input type="checkbox" checked={drugAgeOnly} onChange={e => { setDrugAgeOnly(e.target.checked); setLimit(pageSize); }} /> Has DrugAge lifespan data ({allRows.filter(r => r.drugage).length})</label>
        </div>
        <div className="directory-bar">
          <p role="status">{countLabel(shown.length, 'chemical-gene record')}.</p>
          <div className="directory-actions">
            <button type="button" disabled={!shown.length} onClick={exportFiltered}>Download filtered (TSV)</button>
            <a href={tsvPath('chemical-modulators')} download="chemical-modulators.tsv">Full table (TSV)</a>
          </div>
        </div>
        {shown.length > 0 && <table className="data-table" aria-labelledby="chemical-modulators-heading">
          <thead><tr>
            <th scope="col">Compound</th>
            <th scope="col">Human target (SIGNOR)</th>
            <th scope="col">Model-organism lifespan (DrugAge)</th>
          </tr></thead>
          <tbody>{shown.slice(0, limit).map(row => <tr key={`${row.compound}-${row.gene_id}`}>
            <th scope="row">
              {row.compound}
              <small>{row.db}: {row.compound_id}</small>
            </th>
            <td>
              <span className={`pol-tag pol-${row.polarity}`}>{row.polarity}</span>{' '}
              <a href={entityPath(row.gene_id)}>{row.gene}</a>
              <small>
                {row.mechanisms.length ? row.mechanisms.join(', ') + '; ' : ''}
                {row.pmids.slice(0, 2).map((pmid, i) => <span key={pmid}>
                  {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
                </span>)}
              </small>
            </td>
            <td>
              {row.drugage ? <>
                <strong>{row.drugage.name}</strong>: {row.drugage.significant_increases} of {row.drugage.assays} assays increased lifespan
                {row.drugage.max_avg_change_percent !== null && ` (max +${row.drugage.max_avg_change_percent}%)`}
                <small>{row.drugage.species.join(', ')}{row.drugage.itp ? '; tested in NIA ITP' : ''}</small>
              </> : <small>Not in DrugAge build {data.sources.drugage?.build ?? 5}</small>}
            </td>
          </tr>)}</tbody>
        </table>}
        {limit < shown.length && <p><button type="button" onClick={() => setLimit(limit + pageSize)}>Show more records ({shown.length - limit} remaining)</button></p>}
      </>}
  </section>;
}

function PairResults({ first, second }: { first: string; second: string }) {
  const [report, setReport] = useState<GeneComparison>();
  const [failed, setFailed] = useState(false);
  useEffect(() => {
    const controller = new AbortController();
    Promise.all([
      api.entity('gene:' + first.toLowerCase()),
      api.entity('gene:' + second.toLowerCase()),
      loadReactionIndex(controller.signal),
      api.studyPairs(),
      api.crossSource().catch(() => undefined),
    ])
      .then(([left, right, index, studies, cross]) => {
        if (!controller.signal.aborted) setReport(compareGenes(left, right, index, studies, cross));
      }).catch(() => { if (!controller.signal.aborted) setFailed(true); });
    return () => controller.abort();
  }, [first, second]);
  if (failed) return <p role="alert">The comparison could not be loaded. <a href={genePairPath(first, second)}>Retry</a></p>;
  if (!report) return <p role="status">Loading records for {first} and {second}…</p>;
  const pair = report.physical_association, matches = report.papers_in_both_sources;
  const [a, b] = report.genes;
  const releases = report.sources;
  const align = report.senescence_alignment;
  const methods = pair ? Object.entries(pair.assay_methods) : [];
  const mutual = report.mutual_physical_partners;
  const alignmentSummary = align.category === 'opposing'
    ? `Opposite reported CellAge effects (${a.symbol} ${formatEffect(align.effects[0])}, ${b.symbol} ${formatEffect(align.effects[1])}). ${formatContextMatch(align.context_match)}.`
    : align.category === 'concordant'
      ? `Concordant CellAge effects (${a.symbol} and ${b.symbol} both ${align.effects[0] === 'Induces' ? 'induce' : 'inhibit'} senescence). ${formatContextMatch(align.context_match)}.`
      : align.category === 'genage_gap'
        ? `One gene has a CellAge senescence record (${a.observations.length ? a.symbol : b.symbol}) and the other is listed in GenAge Human without a CellAge record (${a.observations.length ? b.symbol : a.symbol}).`
        : align.category === 'genage_pair'
          ? 'Both genes are listed in GenAge Human without CellAge senescence records.'
          : `${a.symbol}: ${formatEffect(align.effects[0])}; ${b.symbol}: ${formatEffect(align.effects[1])}.`;

  return <article className="pair-report" aria-labelledby="pair-result-title">
    <header><h2 id="pair-result-title">{a.symbol} and {b.symbol}</h2>
      <div><a href={atlasSelectionPath([a.id, b.id], true)}>View both genes on the map</a>
        <button type="button" onClick={() => downloadText(JSON.stringify(report, null, 2) + '\n',
          'application/json', 'halo-' + first.toLowerCase() + '-' + second.toLowerCase() + '.json')}>Download comparison (JSON)</button></div></header>

    <section aria-labelledby="pair-profile">
      <h3 id="pair-profile">Cross-source profile</h3>
      <dl className="pair-summary">
        <div>
          <dt>Senescence alignment</dt>
          <dd>{alignmentSummary}</dd>
        </div>
        <div>
          <dt>GenAge Human (build {releases.genage.build})</dt>
          <dd>
            {a.symbol}: {a.genage ? <><a href={entityPath(a.id, a.genage.relation_id)}>listed</a> ({a.genage.inclusion_basis})</> : 'not listed'}.{' '}
            {b.symbol}: {b.genage ? <><a href={entityPath(b.id, b.genage.relation_id)}>listed</a> ({b.genage.inclusion_basis})</> : 'not listed'}.
          </dd>
        </div>
        <div>
          <dt>Reactome aging processes</dt>
          <dd>
            {report.process_membership.shared.length > 0
              ? `Shared: ${report.process_membership.shared.map(p => p.name).join(', ')}.`
              : report.process_membership.distinct_bridge
                ? `Disjoint processes bridged: ${a.symbol} (${a.processes.map(p => p.name).join(', ')}) and ${b.symbol} (${b.processes.map(p => p.name).join(', ')}).`
                : `${a.symbol}: ${a.processes.length ? a.processes.map(p => p.name).join(', ') : 'none in the 14 selected processes'}. ${b.symbol}: ${b.processes.length ? b.processes.map(p => p.name).join(', ') : 'none in the 14 selected processes'}.`}
          </dd>
        </div>
      </dl>
    </section>

    <section aria-labelledby="pair-causal"><h3 id="pair-causal">Directed causal signaling (SIGNOR {releases.signor.release})</h3>
      {report.causal_interactions.length > 0 ? <>
        <p>SIGNOR curates direct or indirect human causal regulation between these two gene products:</p>
        <ul>{report.causal_interactions.map(edge => <li key={`${edge.from_id}-${edge.to_id}`}>
          <strong>{edge.from}</strong> <span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span> <strong>{edge.to}</strong>
          <small>
            {[
              edge.effects.join(', '),
              edge.mechanisms.length ? `mechanism: ${edge.mechanisms.join(', ')}` : '',
              edge.residues.length ? `sites: ${edge.residues.slice(0, 6).join(', ')}` : '',
              edge.direct ? 'direct' : 'indirect',
            ].filter(Boolean).join('; ')}
            {edge.pmids.length > 0 && <> ({edge.pmids.slice(0, 3).map((pmid, i) => <span key={pmid}>
              {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
            </span>)})</>}
          </small>
        </li>)}</ul>
      </> : <p>No direct SIGNOR causal edge connects {a.symbol} and {b.symbol}.</p>}
      {(report.causal_paths.a_to_b.length > 0 || report.causal_paths.b_to_a.length > 0) && (() => {
        const multiHop = [...report.causal_paths.a_to_b, ...report.causal_paths.b_to_a].filter(p => p.hops > 1);
        if (!multiHop.length) return null;
        return <div className="causal-paths">
          <p><strong>Shortest multi-hop causal paths (up to 3 hops):</strong></p>
          <ul>{multiHop.slice(0, 6).map((path, idx) => <li key={`${path.nodes.join('-')}-${idx}`}>
            <span className={`pol-tag pol-${path.net_effect}`}>net: {path.net_effect}</span>{' '}
            {path.steps.map((step, si) => <span key={`${step.from}-${step.to}`}>
              {si === 0 && <strong>{step.from}</strong>}
              {' '}<em className={`step-${step.polarity}`}>--[{step.polarity}{step.mechanisms[0] ? ', ' + step.mechanisms[0] : ''}{step.residues[0] ? ' ' + step.residues[0] : ''}]--&gt;</em>{' '}
              <strong>{step.to}</strong>
            </span>)}
            <small>
              {path.steps.map((s, si) => <span key={`${s.from}-${s.to}-p`}>
                {si > 0 && '; '}
                {s.from} to {s.to}: {s.pmids.slice(0, 2).map((pmid, pi) => <span key={pmid}>
                  {pi > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
                </span>)}
              </span>)}
            </small>
          </li>)}</ul>
        </div>;
      })()}
    </section>

    <section aria-labelledby="pair-papers"><h3 id="pair-papers">Papers cited by both BioGRID and CellAge</h3>
      {pair && matches.length ? matches.map(row => <div className="shared-paper" key={row.pmid}>
        <PaperCitation pmid={row.pmid} />
        <p>BioGRID cites this paper for <a href={entityPath(a.id, pair.relation_id, row.pmid)}>{countLabel(row.assays, 'assay')}</a> on
          {' '}{first} and {second}. CellAge cites it for {row.cellage_genes.join(' and ')}.</p>
      </div>) : <p>No paper appears in both sets of records for this pair.</p>}
    </section>

    <section aria-labelledby="pair-physical"><h3 id="pair-physical">Physical association</h3>
      {pair ? <>
        <p><a href={entityPath(a.id, pair.relation_id)}>{countLabel(pair.assays.length, 'assay record')}</a> from
          {' '}{countLabel(assaysByPaper(pair.assays).size, 'paper')} in BioGRID {releases.biogrid.release} ({countLabel(pair.low_throughput_assays, 'low-throughput assay')}). The assays report a physical association between the gene products.</p>
        {methods.length > 0 && <p className="method-list">Experimental methods:{' '}
          {methods.map(([method, count], i) => <span key={method}>
            {i > 0 && ', '}
            <a href={sitePath(`entity/?id=${encodeURIComponent(a.id)}&method=${encodeURIComponent(method)}#record-${encodeURIComponent(pair.relation_id)}`)}>
              {method} ({count})
            </a>
          </span>)}
        </p>}
      </> : <p>No assay for this pair in the BioGRID {releases.biogrid.release} multi-validated physical interaction dataset.</p>}
      {mutual.length > 0 && <div className="mutual-partners">
        <p><strong>Shared physical partners in BioGRID ({mutual.length}):</strong>{' '}
          {mutual.slice(0, 10).map((partner, i) => <span key={partner.id}>
            {i > 0 && ', '}<a href={entityPath(partner.id)}>{partner.symbol}</a>
          </span>)}
          {mutual.length > 10 && ` and ${mutual.length - 10} more`}
        </p>
        {mutual.length > 10 && <details><summary>Show all {mutual.length} shared physical partners</summary>
          <p className="inline-links">{mutual.map((partner, i) => <span key={partner.id}>
            {i > 0 && ', '}<a href={entityPath(partner.id)}>{partner.symbol}</a>
          </span>)}</p>
        </details>}
      </div>}
    </section>

    <section aria-labelledby="pair-reactions"><h3 id="pair-reactions">Shared pathway reactions ({report.shared_reactions.length})</h3>
      {report.shared_reactions.length ? <>
        <p>Reactome assigns both genes to each reaction. Open its diagram to see which molecules take part and what they do.</p>
        <ul>{report.shared_reactions.map(event => <li key={event.id}>
          <a href={diagramLink(event.occurrences[0])}>{event.name}</a>{' '}
          <a className="reactome-id" href={event.url}>{event.id}</a>
          {a.ncbi_gene_id && b.ncbi_gene_id && <small>
            {a.symbol}: {event.assignments[a.ncbi_gene_id].join(', ')}; {b.symbol}: {event.assignments[b.ncbi_gene_id].join(', ')}
          </small>}
        </li>)}</ul>
      </> : <p>No reaction is assigned to both genes in the {releases.reactome.diagram_count} diagrams from Reactome {releases.reactome.release} in HALO.</p>}
    </section>

    {report.consecutive_reactions.length > 0 && <section aria-labelledby="pair-consecutive">
      <h3 id="pair-consecutive">Consecutive pathway reactions ({report.consecutive_reactions.length})</h3>
      <p>Directed steps in the same Reactome diagram where a reaction assigned to one gene produces a molecular participant consumed by a reaction assigned to the other.</p>
      <ul>{report.consecutive_reactions.map(step => <li key={`${step.diagram}-${step.from_glyph}-${step.to_glyph}-${step.participant}`}>
        <strong>{step.from_gene}</strong> in <a href={sitePath('pathway/' + step.diagram + '/#' + step.from_glyph)}>{step.from_name}</a>{' '}
        produces <em>{step.participant}</em> consumed by <strong>{step.to_gene}</strong> in{' '}
        <a href={sitePath('pathway/' + step.diagram + '/#' + step.to_glyph)}>{step.to_name}</a>
        <small>{step.diagram_name} ({step.from_reaction} to {step.to_reaction})</small>
      </li>)}</ul>
    </section>}

    {report.chemical_modulators.length > 0 && <section aria-labelledby="pair-chemicals">
      <h3 id="pair-chemicals">Curated chemical modulators ({report.chemical_modulators.length})</h3>
      <p>Human chemical-to-target regulation curated in SIGNOR {releases.signor.release}, paired with HAGR DrugAge build {releases.drugage.build} model-organism lifespan records where matched.</p>
      <ul>{report.chemical_modulators.slice(0, 12).map(chem => <li key={`${chem.compound}-${chem.gene_id}`}>
        <strong>{chem.compound}</strong> <span className={`pol-tag pol-${chem.polarity}`}>{chem.polarity}</span> <strong>{chem.gene}</strong>
        <small>
          {chem.db}: {chem.compound_id}
          {chem.mechanisms.length ? `; ${chem.mechanisms.join(', ')}` : ''}
          {chem.pmids.length > 0 && <> ({chem.pmids.slice(0, 2).map((pmid, i) => <span key={pmid}>
            {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
          </span>)})</>}
          {chem.drugage && ` | DrugAge (${chem.drugage.name}): ${chem.drugage.significant_increases} of ${chem.drugage.assays} model-organism assays increased lifespan (${chem.drugage.species.slice(0, 3).join(', ')})`}
        </small>
      </li>)}</ul>
    </section>}

    <section aria-labelledby="pair-cell"><h3 id="pair-cell">Cellular senescence studies</h3>
      <p>Effects and cell context as reported by CellAge build {releases.cellage.build}.</p>
      <table className="data-table" aria-labelledby="pair-cell"><thead><tr>
        <th scope="col">Gene and paper</th><th scope="col">Reported effect and cell context</th>
      </tr></thead>
      {report.genes.map(gene => <CellStudies key={gene.id} gene={gene} />)}</table>
    </section>
    <p><a href={genePairPath()}>Browse pairs by paper</a></p>
  </article>;
}

function CellStudies({ gene }: { gene: GeneComparison['genes'][number] }) {
  const geneLink = <a href={entityPath(gene.id)}>{gene.symbol}</a>;
  const pmids = [...new Set(gene.observations.map(row => row.pmid))];
  return <tbody>{pmids.length ? pmids.map(pmid => <tr key={pmid ?? ''}>
    <th scope="row">{geneLink}<div className="cell-paper">{pmid ? <PaperCitation pmid={pmid} /> : 'PMID unavailable'}</div></th>
    <td>{gene.observations.filter(row => row.pmid === pmid).map((row, index) => <div className="cell-observation" key={row.relation_id + '-' + index}>
      <a href={entityPath(gene.id, row.relation_id)}>{row.reported_effect ?? 'Unspecified'}</a>
      <small>{[row.senescence_type, row.cancer_cell === 'Yes' ? 'cancer cells' : row.cancer_cell === 'No' ? 'non-cancer cells' : row.cancer_cell].filter(Boolean).join(', ')}</small>
    </div>)}</td></tr>) : <tr><th scope="row">{geneLink}</th><td>No CellAge observation for this gene.</td></tr>}</tbody>;
}
