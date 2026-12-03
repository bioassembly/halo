import { useState } from 'react';
import type { Evidence, Relation } from '../lib/api';
import { downloadText } from '../lib/download';
import { entityPath } from '../lib/site';

const pageSize = 15;
const countLabel = (n: number, singular: string) => `${n} ${singular}${n === 1 ? '' : 's'}`;
const paperCount = (rows: Evidence[]) => new Set(rows.flatMap(row => row.pmid ? [row.pmid] : [])).size;

function downloadAssays(relation: Relation, rows: Evidence[], pair: string[], method: string) {
  const header = ['relation_id', 'entity_a', 'entity_b', 'biogrid_id', 'pmid', 'publication_author',
    'experimental_method', 'throughput', 'species', 'source_a', 'source_b', 'source_database', 'source_release'];
  const data = rows.map(row => [relation.id, relation.from, relation.to, row.source_id, row.pmid,
    row.publication_author, row.experimental_method, row.throughput, row.species,
    row.source_participants?.[0], row.source_participants?.[1], row.source_database, row.source]);
  const lines = [header, ...data].map(fields => fields.map(value => {
    const text = value ?? '';
    return /[\t\n\r"]/.test(text) ? '"' + text.replaceAll('"', '""') + '"' : text;
  }).join('\t'));
  const slug = ['halo', ...pair, method].filter(Boolean).join('-').toLowerCase().replace(/[^a-z0-9]+/g, '-');
  downloadText(lines.join('\n') + '\n', 'text/tab-separated-values;charset=utf-8', slug + '.tsv');
}

export default function InteractionRecords({ relation, partnerId, labels, initialOpen }: {
  relation: Relation; partnerId: string; labels: Record<string, string>; initialOpen: boolean;
}) {
  const [open, setOpen] = useState(initialOpen);
  const [limit, setLimit] = useState(pageSize);
  const all = relation.evidence;
  const [method, setMethod] = useState(() => {
    const saved = initialOpen ? new URLSearchParams(location.search).get('method') : '';
    return saved && all.some(row => row.experimental_method === saved) ? saved : '';
  });
  const pair = [labels[relation.from], labels[relation.to]];
  const anchor = 'record-' + relation.id;
  const partner = labels[partnerId];
  const methods = open ? [...new Set(all.flatMap(row => row.experimental_method ?? []))].sort() : [];
  const rows = method ? all.filter(row => row.experimental_method === method) : all;
  const sources = open ? [...new Set(rows.flatMap(row => row.source ?? []))] : [];
  return <details id={anchor} tabIndex={-1} className="card interaction-card" open={open}
    onToggle={event => setOpen(event.currentTarget.open)}>
    <summary><strong>{partner}</strong> <small>{countLabel(paperCount(all), 'paper')}, {countLabel(all.length, 'record')} total</small></summary>
    {open && <>
      <p className="entity-links"><a href={entityPath(partnerId)}>Open {partner} gene page</a>
        <span>{sources.join(', ')}</span></p>
      {methods.length > 1 && <label className="evidence-filter">Experimental method <select value={method} onChange={event => {
        const next = event.target.value;
        setMethod(next);
        setLimit(pageSize);
        const url = new URL(location.href);
        url.hash = anchor;
        if (next) url.searchParams.set('method', next);
        else url.searchParams.delete('method');
        history.replaceState(null, '', url);
      }}>
        <option value="">All methods</option>
        {methods.map(value => <option key={value}>{value}</option>)}
      </select></label>}
      <div className="assay-tools">
        <p role="status">{countLabel(rows.length, 'assay record')} from {countLabel(paperCount(rows), 'paper')}.</p>
        <button type="button" onClick={() => downloadAssays(relation, rows, pair, method)}>Download assays (TSV)</button>
      </div>
      <table className="data-table assay-table" aria-label={pair.join(' and ') + ' assay records'}>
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
      </table>
      {limit < rows.length && <button type="button" onClick={() => setLimit(limit + pageSize)}>Show more records</button>}
    </>}
  </details>;
}
