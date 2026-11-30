import { entityPath } from "../lib/site";
import { useEffect, useState } from 'react';
import { api } from '../lib/api';

const pageSize = 10;

export default function SearchIsland() {
  const [query, setQuery] = useState('FOXO3');
  const [result, setResult] = useState<{
    query: string;
    page: Awaited<ReturnType<typeof api.search>>;
  } | null>(null);
  const [error, setError] = useState('');
  const [loading, setLoading] = useState(false);
  const [ready, setReady] = useState(false);
  useEffect(() => setReady(true), []);

  const run = async (term: string, offset = 0) => {
    setError('');
    setLoading(true);
    try {
      setResult({ query: term, page: await api.search(term, offset, pageSize) });
    } catch (e) {
      setError(e instanceof Error ? e.message : 'Search failed. Try again.');
    } finally {
      setLoading(false);
    }
  };

  const page = result?.page;
  return <>
    <form className="lookup" onSubmit={event => {
      event.preventDefault();
      if (ready && query.trim() && !loading) void run(query.trim());
    }}>
      <label htmlFor="query">Gene or research question</label>
      <div><input id="query" type="search" value={query} onChange={e => setQuery(e.target.value)}
        maxLength={1000} disabled={!ready} required />
        <button disabled={!ready || loading || !query.trim()}>Search</button></div>
    </form>
    <p className="muted">Try FOXO3, MTOR + RICTOR, or “genes that inhibit cellular senescence”.</p>
    <section aria-label="Search results" aria-busy={loading}>
      {error && <p role="alert">{error}</p>}
      {page?.refused && <p role="status">{page.message}</p>}
      {page?.mode === 'unsupported' && <p role="status">Try a gene symbol or one of the supported questions above.</p>}
      {page && !page.refused && page.mode !== 'unsupported' && result && (
        page.total || page.offset ? <>
          <h2>Results for {result.query}</h2>
          {page.answer_card.bullets.length
            ? <p role="status">Showing {page.offset + 1}–{page.offset + page.answer_card.bullets.length} of {page.total.toLocaleString()} records.</p>
            : <p role="status">No matching records on this page.</p>}
          <ul className="search-results">{page.answer_card.bullets.map(b => <li key={b.edge}>
            <p>{b.text}</p>
            <a href={entityPath(b.from_id, b.edge)}>
              View evidence record for {b.from_label}
            </a>{' '}
            {b.url && /^https?:\/\//i.test(b.url) && <a href={b.url} rel="noreferrer" target="_blank">{b.source}</a>}{' '}
            {b.pmid && <a href={'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(b.pmid) + '/'} rel="noreferrer" target="_blank">PMID {b.pmid}</a>}
            {b.doi && <a href={'https://doi.org/' + encodeURI(b.doi)} rel="noreferrer" target="_blank">DOI {b.doi}</a>}
          </li>)}</ul>
          {(page.offset > 0 || page.total > pageSize) && <nav aria-label="Search result pages">
            <button type="button" disabled={loading || page.offset === 0}
              onClick={() => void run(result.query, page.offset - pageSize)}>Previous page</button>
            <button type="button" disabled={loading || page.offset + pageSize >= page.total}
              onClick={() => void run(result.query, page.offset + pageSize)}>Next page</button>
          </nav>}
        </> : <p role="status">No published evidence matches this search.</p>
      )}
    </section>
    {!ready && <p role="status">Loading search…</p>}
    {loading && <p role="status">Searching…</p>}
  </>;
}
