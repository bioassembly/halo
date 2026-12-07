import { useEffect, useState } from 'react';
import { api, type StudyPair } from '../lib/api';
import { assaysByPaper, countLabel } from '../lib/assays';
import { downloadText } from '../lib/download';
import { cellAgePapers, compareGenes, type GeneComparison } from '../lib/genePairs';
import { geneSuggestions, reactionGenes, resolveGene } from '../lib/reactionGenes';
import { diagramLink, loadReactionIndex } from '../lib/reactionSearch';
import { atlasSelectionPath, entityPath, genePairPath } from '../lib/site';

const paperUrl = (pmid: string) => 'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(pmid) + '/';

function PaperCitation({ pmid }: { pmid: string }) {
  const paper = cellAgePapers[pmid];
  return paper ? <><a href={paperUrl(pmid)}>{paper.title}</a><small>{paper.journal}, {paper.date}. PMID {pmid}</small></>
    : <a href={paperUrl(pmid)}>PMID {pmid}</a>;
}

export default function GenePairs() {
  const [terms, setTerms] = useState<[string, string]>();
  useEffect(() => {
    const params = new URLSearchParams(location.search);
    setTerms([params.get('a')?.trim() ?? '', params.get('b')?.trim() ?? '']);
  }, []);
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
    </form>
    <p className="pair-hint" id="pair-input-hint">Use a gene symbol, alias or NCBI Gene ID.</p>
    {unknown.length > 0 ? <p role="alert">No unique atlas gene matches {unknown.map(term => '“' + term + '”').join(', ')}.</p>
      : a && a === b ? <p role="alert">Both entries refer to {first}. Choose a different second gene.</p>
      : null}
    {terms && (a && b && a !== b
      ? <PairResults first={first} second={second} />
      : <StudyDirectory />)}
  </>;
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

function PairResults({ first, second }: { first: string; second: string }) {
  const [report, setReport] = useState<GeneComparison>();
  const [failed, setFailed] = useState(false);
  useEffect(() => {
    const controller = new AbortController();
    Promise.all([api.entity('gene:' + first.toLowerCase()), api.entity('gene:' + second.toLowerCase()),
      loadReactionIndex(controller.signal), api.studyPairs()])
      .then(([left, right, index, studies]) => {
        if (!controller.signal.aborted) setReport(compareGenes(left, right, index, studies));
      }).catch(() => { if (!controller.signal.aborted) setFailed(true); });
    return () => controller.abort();
  }, [first, second]);
  if (failed) return <p role="alert">The comparison could not be loaded. <a href={genePairPath(first, second)}>Retry</a></p>;
  if (!report) return <p role="status">Loading records for {first} and {second}…</p>;
  const pair = report.physical_association, matches = report.papers_in_both_sources;
  const [a, b] = report.genes;
  const releases = report.sources;
  return <article className="pair-report" aria-labelledby="pair-result-title">
    <header><h2 id="pair-result-title">{a.symbol} and {b.symbol}</h2>
      <div><a href={atlasSelectionPath([a.id, b.id], true)}>View both genes on the map</a>
        <button type="button" onClick={() => downloadText(JSON.stringify(report, null, 2) + '\n',
          'application/json', 'halo-' + first.toLowerCase() + '-' + second.toLowerCase() + '.json')}>Download comparison (JSON)</button></div></header>
    <section aria-labelledby="pair-papers"><h3 id="pair-papers">Papers cited by both BioGRID and CellAge</h3>
      {pair && matches.length ? matches.map(row => <div className="shared-paper" key={row.pmid}>
        <PaperCitation pmid={row.pmid} />
        <p>BioGRID cites this paper for <a href={entityPath(a.id, pair.relation_id, row.pmid)}>{countLabel(row.assays, 'assay')}</a> on
          {' '}{first} and {second}. CellAge cites it for {row.cellage_genes.join(' and ')}.</p>
      </div>) : <p>No paper appears in both sets of records for this pair.</p>}
    </section>
    <section aria-labelledby="pair-physical"><h3 id="pair-physical">Physical association</h3>
      {pair ? <p><a href={entityPath(a.id, pair.relation_id)}>{countLabel(pair.assays.length, 'assay record')}</a> from
        {' '}{countLabel(assaysByPaper(pair.assays).size, 'paper')} in BioGRID {releases.biogrid.release}. The assays report a physical association between the gene products.</p>
        : <p>No assay for this pair in the BioGRID {releases.biogrid.release} multi-validated physical interaction dataset.</p>}
    </section>
    <section aria-labelledby="pair-reactions"><h3 id="pair-reactions">Shared pathway reactions ({report.shared_reactions.length})</h3>
      {report.shared_reactions.length ? <>
        <p>Reactome assigns both genes to each reaction. Open its diagram to see which molecules take part and what they do.</p>
        <ul>{report.shared_reactions.map(event => <li key={event.id}>
          <a href={diagramLink(event.occurrences[0])}>{event.name}</a>{' '}
          <a className="reactome-id" href={event.url}>{event.id}</a></li>)}</ul>
      </> : <p>No reaction is assigned to both genes in the {releases.reactome.diagram_count} diagrams from Reactome {releases.reactome.release} in HALO.</p>}
    </section>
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
