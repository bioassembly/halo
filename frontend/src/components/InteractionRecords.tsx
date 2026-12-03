import { useState } from 'react';
import type { Evidence, Relation } from '../lib/api';
import { assayMethods, assaysByPaper, countLabel } from '../lib/assays';
import { downloadText } from '../lib/download';
import { entityPath } from '../lib/site';

const pageSize = 15;
const paperCount = (rows: Evidence[]) => new Set(rows.flatMap(row => row.pmid ? [row.pmid] : [])).size;
type Filters = { method: string; pmid: string };

function downloadAssays(relation: Relation, rows: Evidence[], pair: string[], { method, pmid }: Filters) {
  const header = ['relation_id', 'entity_a', 'entity_b', 'biogrid_id', 'pmid', 'publication_author',
    'experimental_method', 'throughput', 'species', 'source_a', 'source_b', 'source_database', 'source_release'];
  const data = rows.map(row => [relation.id, relation.from, relation.to, row.source_id, row.pmid,
    row.publication_author, row.experimental_method, row.throughput, row.species,
    row.source_participants?.[0], row.source_participants?.[1], row.source_database, row.source]);
  const lines = [header, ...data].map(fields => fields.map(value => {
    const text = value ?? '';
    return /[\t\n\r"]/.test(text) ? '"' + text.replaceAll('"', '""') + '"' : text;
  }).join('\t'));
  const slug = ['halo', ...pair, pmid && 'pmid-' + pmid, method].filter(Boolean).join('-').toLowerCase().replace(/[^a-z0-9]+/g, '-');
  downloadText(lines.join('\n') + '\n', 'text/tab-separated-values;charset=utf-8', slug + '.tsv');
}

export default function InteractionRecords({ relation, partnerId, labels, initialOpen }: {
  relation: Relation; partnerId: string; labels: Record<string, string>; initialOpen: boolean;
}) {
  const [open, setOpen] = useState(initialOpen);
  const [limit, setLimit] = useState(pageSize);
  const all = relation.evidence;
  const [filters, setFilters] = useState<Filters>(() => {
    const saved = new URLSearchParams(initialOpen ? location.search : '');
    const method = saved.get('method') ?? '', pmid = saved.get('pmid') ?? '';
    return { method: all.some(row => row.experimental_method === method) ? method : '',
      pmid: /^[1-9]\d*$/.test(pmid) ? pmid : '' };
  });
  const { method, pmid } = filters;
  const pair = [labels[relation.from], labels[relation.to]];
  const anchor = 'record-' + relation.id;
  const partner = labels[partnerId];
  const methods = open ? assayMethods(all) : [];
  const papers = open ? [...assaysByPaper(all)].map(([id, assays]) => ({
    id, author: assays[0].publication_author ?? ''
  })).sort((a, b) => a.author.localeCompare(b.author) || a.id.localeCompare(b.id)) : [];
  const rows = method || pmid ? all.filter(row =>
    (!method || row.experimental_method === method) && (!pmid || row.pmid === pmid)) : all;
  const sources = open ? [...new Set(all.flatMap(row => row.source ?? []))] : [];
  const changeFilters = (next: Filters) => {
    setFilters(next);
    setLimit(pageSize);
    const url = new URL(location.href);
    url.hash = anchor;
    for (const [key, value] of Object.entries(next)) {
      if (value) url.searchParams.set(key, value);
      else url.searchParams.delete(key);
    }
    history.replaceState(null, '', url);
  };
  return <details id={anchor} tabIndex={-1} className="card interaction-card" open={open}
    onToggle={event => setOpen(event.currentTarget.open)}>
    <summary><strong>{partner}</strong> <small>{countLabel(paperCount(all), 'paper')}, {countLabel(all.length, 'record')} total</small></summary>
    {open && <>
      <p className="entity-links"><a href={entityPath(partnerId)}>Open {partner} gene page</a>
        <span>{sources.join(', ')}</span></p>
      <div className="assay-filters">
        {(papers.length > 0 || pmid) && <div className="evidence-filter">
          <label htmlFor={anchor + '-pmid'}>Paper</label>
          <select id={anchor + '-pmid'} value={pmid} onChange={event => changeFilters({ method, pmid: event.target.value })}>
            <option value="">All papers</option>
            {pmid && !papers.some(paper => paper.id === pmid) && <option value={pmid}>PMID {pmid}</option>}
            {papers.map(paper => <option key={paper.id} value={paper.id}>
              PMID {paper.id}{paper.author && ' · ' + paper.author}</option>)}
          </select></div>}
        {methods.length > 1 && <div className="evidence-filter">
          <label htmlFor={anchor + '-method'}>Experimental method</label>
          <select id={anchor + '-method'} value={method} onChange={event => changeFilters({ method: event.target.value, pmid })}>
            <option value="">All methods</option>
            {methods.map(value => <option key={value}>{value}</option>)}
          </select></div>}
      </div>
      <div className="assay-tools">
        <p role="status">{rows.length ? `${countLabel(rows.length, 'assay record')} from ${countLabel(paperCount(rows), 'paper')}.` : 'No assays match these filters.'}</p>
        {!rows.length && (method || pmid) && <button type="button" onClick={() => changeFilters({ method: '', pmid: '' })}>Clear filters</button>}
        <button type="button" disabled={!rows.length} onClick={() => downloadAssays(relation, rows, pair, filters)}>Download assays (TSV)</button>
      </div>
      {!!rows.length && <table className="data-table assay-table" aria-label={pair.join(' and ') + ' assay records'}>
        <thead><tr><th scope="col">Study</th><th scope="col">Experimental method</th><th scope="col">BioGRID ID</th></tr></thead>
        <tbody>{rows.slice(0, limit).map((row, index) => <tr key={row.source_id ?? index}>
          <td>{row.publication_author && <span>{row.publication_author}</span>}
            {row.pmid && <a href={'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(row.pmid) + '/'}>PMID {row.pmid}</a>}
            {row.doi && <a href={'https://doi.org/' + encodeURI(row.doi)}>DOI {row.doi}</a>}
            {row.url && /^https?:\/\//i.test(row.url) && <a href={row.url}>Source record</a>}
            {row.summary && <p>{row.summary}</p>}{row.quote && <blockquote>{row.quote}</blockquote>}
          </td>
          <td>{row.experimental_method ?? row.study_type?.replaceAll('_', ' ')}
            <span className="muted">{[row.throughput, row.species].filter(Boolean).join(', ')}</span></td>
          <td>{row.source_id ?? 'Unspecified'}</td>
        </tr>)}</tbody>
      </table>}
      {limit < rows.length && <button type="button" onClick={() => setLimit(limit + pageSize)}>Show more records</button>}
    </>}
  </details>;
}
