import { useState } from 'react';
import { api } from '../lib/api';

export default function SearchIsland() {
  const [query, setQuery] = useState('FOXO3');
  const [result, setResult] = useState<Awaited<ReturnType<typeof api.search>> | null>(null);
  const [error, setError] = useState('');
  const [loading, setLoading] = useState(false);
  const run = async () => {
    setResult(null); setError(''); setLoading(true);
    try { setResult(await api.search(query)); }
    catch (e) { setError(String(e)); }
    finally { setLoading(false); }
  };
  return <>
    <form className="lookup" onSubmit={e => { e.preventDefault(); void run(); }}>
      <label htmlFor="query">Gene or research question</label>
      <div><input id="query" value={query} onChange={e => setQuery(e.target.value)} required />
        <button disabled={loading || !query.trim()}>Search</button></div>
    </form>
    <p className="muted">Try a gene symbol or “genes that inhibit cellular senescence”.</p>
    {loading && <p role="status">Searching…</p>}{error && <p role="alert">{error}</p>}
    {result?.refused ? <p>{result.message}</p> : result && <>
      <p role="status">{result.total ? `Showing ${result.answer_card.bullets.length} of ${result.total} matching records.` : result.mode === 'unsupported' ? 'This search supports gene lookup and positive evidence filters. Try a gene symbol.' : 'No published evidence matches this search.'}</p>
      <ul>{result.answer_card.bullets.map(b => <li key={b.edge}><p>{b.text}</p>
        <a href={'/entity/?id=' + encodeURIComponent(b.from_id)}>Open entity</a>{' '}
        {b.url && /^https?:\/\//i.test(b.url) && <a href={b.url} rel="noreferrer" target="_blank">{b.source}</a>}{' '}
        {b.pmid && <a href={'https://pubmed.ncbi.nlm.nih.gov/' + b.pmid + '/'} rel="noreferrer" target="_blank">PMID {b.pmid}</a>}
      </li>)}</ul>
    </>}
  </>;
}
