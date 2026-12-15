import { entityPath } from "../lib/site";
import { useEffect, useRef, useState } from 'react';
import { api } from '../lib/api';

const pageSize = 10;
const examples = ['FOXO3', 'MTOR + RICTOR', 'genes that inhibit cellular senescence'];

export default function SearchIsland() {
  const [query, setQuery] = useState('');
  const [result, setResult] = useState<{
    query: string;
    page: Awaited<ReturnType<typeof api.search>>;
  } | null>(null);
  const [error, setError] = useState('');
  const [loading, setLoading] = useState(false);
  const [ready, setReady] = useState(false);
  const [demoNote, setDemoNote] = useState(false);
  const request = useRef(0);

  const run = async (term: string, offset = 0, save = true) => {
    const id = ++request.current;
    setError('');
    setLoading(true);
    if (save) {
      const url = new URL(location.href);
      url.searchParams.set('q', term);
      if (offset) url.searchParams.set('offset', String(offset));
      else url.searchParams.delete('offset');
      if (url.href !== location.href) history.pushState(null, '', url);
    }
    try {
      const page = await api.search(term, offset, pageSize);
      if (id === request.current) setResult({ query: term, page });
    } catch (e) {
      if (id === request.current) {
        setResult(null);
        setError(e instanceof Error ? e.message : 'Search failed. Try again.');
      }
    } finally {
      if (id === request.current) setLoading(false);
    }
  };

  useEffect(() => {
    const restore = () => {
      const params = new URLSearchParams(location.search);
      const term = (params.get('q') ?? '').trim().slice(0, 1000);
      const offset = Number(params.get('offset'));
      setQuery(term);
      if (term) void run(term, Number.isSafeInteger(offset) && offset > 0 ? offset : 0, false);
      else {
        request.current++;
        setResult(null);
        setError('');
        setLoading(false);
      }
    };
    setReady(true);
    restore();
    window.addEventListener('popstate', restore);
    return () => { request.current++; window.removeEventListener('popstate', restore); };
  }, []);

  const page = result?.page;
  return <>
    <form className="lookup" onSubmit={event => {
      event.preventDefault();
      if (ready && query.trim() && !loading) void run(query.trim());
    }}>
      <label htmlFor="query">Gene or research question</label>
      <div><input id="query" type="search" value={query} placeholder="Gene symbol, gene pair or question" onChange={e => setQuery(e.target.value)}
        maxLength={1000} disabled={!ready} required />
        <button disabled={!ready || loading || !query.trim()}>Search</button>
        <button
          type="button"
          className="demo-btn"
          disabled={!ready || loading}
          title="Run an example pair query (MTOR + RICTOR)"
          onClick={() => {
            setQuery('MTOR + RICTOR');
            setDemoNote(true);
            void run('MTOR + RICTOR');
          }}
        >
          Try demo data
        </button></div>
    </form>
    {demoNote && (
      <div className="demo-banner" role="status">
        <span>
          Demo loaded: Curated records linking MTOR and RICTOR. Sources: BioGRID 4.4.244 (Oughtred et al., 2021,{' '}
          <a href="https://doi.org/10.1002/pro.3978" target="_blank" rel="noopener noreferrer">doi:10.1002/pro.3978</a>), GenAge 21 (de Magalhaes and Toren, 2024,{' '}
          <a href="https://doi.org/10.1093/nar/gkad927" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkad927</a>), and CellAge 3 (Avelar et al., 2020,{' '}
          <a href="https://doi.org/10.1186/s13059-020-01990-9" target="_blank" rel="noopener noreferrer">doi:10.1186/s13059-020-01990-9</a>).
        </span>
        <button type="button" onClick={() => setDemoNote(false)}>Dismiss</button>
      </div>
    )}
    <div className="search-examples" aria-label="Example searches">
      {examples.map(example => <button type="button" key={example} disabled={!ready || loading} onClick={() => {
        setQuery(example);
        void run(example);
      }}>{example}</button>)}
    </div>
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
              Open record for {b.from_label}
            </a>{' '}
            {b.url && /^https?:\/\//i.test(b.url) && <a href={b.url} rel="noreferrer" target="_blank">{b.source}</a>}{' '}
            {b.pmid && <a href={'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(b.pmid) + '/'} rel="noreferrer" target="_blank">PMID {b.pmid}</a>}
            {b.doi && <a href={'https://doi.org/' + encodeURI(b.doi)} rel="noreferrer" target="_blank">DOI {b.doi}</a>}
            {b.source && !b.url && <small>{b.source}</small>}
          </li>)}</ul>
          {(page.offset > 0 || page.total > pageSize) && <nav aria-label="Search result pages">
            <button type="button" disabled={loading || page.offset === 0}
              onClick={() => void run(result.query, page.offset - pageSize)}>Previous page</button>
            <button type="button" disabled={loading || page.offset + pageSize >= page.total}
              onClick={() => void run(result.query, page.offset + pageSize)}>Next page</button>
          </nav>}
        </> : <p role="status">No records match this search.</p>
      )}
    </section>
    {!ready && <p role="status">Loading search…</p>}
    {loading && <p role="status">Searching…</p>}
  </>;
}
