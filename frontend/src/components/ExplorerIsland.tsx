import { entityPath, sitePath } from "../lib/site";
import { useEffect, useState } from 'react';
import { api, type Entity, type EntityDetail } from '../lib/api';

const size = 20;

export default function ExplorerIsland() {
  const [input, setInput] = useState('');
  const [query, setQuery] = useState('');
  const [page, setPage] = useState(1);
  const [result, setResult] = useState<{data: Entity[]; total: number} | null>(null);
  const [selected, setSelected] = useState('');
  const [detail, setDetail] = useState<EntityDetail | null>(null);
  const [error, setError] = useState('');
  useEffect(() => {
    const q = new URLSearchParams(location.search).get('q') ?? '';
    setQuery(q); setInput(q);
  }, []);
  useEffect(() => {
    let current = true;
    setResult(null); setDetail(null); setSelected(''); setError('');
    api.entities(query, 'Gene', page, size).then(data => {
      if (current) { setResult(data); setSelected(data.data[0]?.id ?? ''); }
    }).catch(e => { if (current) setError(String(e)); });
    return () => { current = false; };
  }, [query, page]);
  useEffect(() => {
    if (!selected) return;
    let current = true;
    setDetail(null);
    api.entity(selected).then(data => { if (current) setDetail(data); })
      .catch(e => { if (current) setError(String(e)); });
    return () => { current = false; };
  }, [selected]);
  const partners = detail?.relations.filter(r => r.extraction_method === 'biogrid_release').length ?? 0;
  return <>
    <form className="lookup" onSubmit={e => { e.preventDefault(); setQuery(input.trim()); setPage(1); }}>
      <label htmlFor="lookup">Gene symbol, name or NCBI Gene ID</label>
      <div><input id="lookup" type="search" value={input} onChange={e => setInput(e.target.value)} /><button>Find genes</button></div>
    </form>
    {error && <p role="alert">{error}</p>}
    {!error && !result && <p role="status">Loading genes…</p>}
    {result && <>
      <p role="status">{result.total === 1 ? '1 matching gene.' : result.total ? `Showing ${(page-1)*size+1}–${(page-1)*size+result.data.length} of ${result.total} genes.` : 'No matching genes in this catalogue.'}</p>
      <div className="gene-columns">
        <section aria-label="Gene results">
          <ul className="gene-list">{result.data.map(g => <li key={g.id}>
            <button type="button" className="gene-choice" aria-pressed={selected === g.id} onClick={() => setSelected(g.id)}>
              <strong>{g.label}</strong> {g.name}
            </button>
          </li>)}</ul>
          {result.total > size && <p><button disabled={page === 1} onClick={() => setPage(p => p-1)}>Previous</button>{' '}
            <button disabled={page*size >= result.total} onClick={() => setPage(p => p+1)}>Next</button></p>}
        </section>
        {detail && <section className="card gene-summary" aria-label="Gene summary">
          <h2>{detail.entity.label}</h2>
          {detail.entity.name && <p>{detail.entity.name}</p>}
          <dl>
            {!!detail.entity.aliases?.length && <><dt>Aliases</dt><dd>{detail.entity.aliases.join(', ')}</dd></>}
            {detail.entity.ids?.entrez && <><dt>NCBI Gene ID</dt><dd><a href={`https://www.ncbi.nlm.nih.gov/gene/${encodeURIComponent(detail.entity.ids.entrez)}`}>{detail.entity.ids.entrez}</a></dd></>}
            <dt>Physical interaction partners</dt><dd>{partners}</dd>
            <dt>Aging records</dt><dd>{detail.relations.length - partners}</dd>
          </dl>
          <p className="entity-links"><a href={sitePath('?node=' + encodeURIComponent(detail.entity.id))}>Explore {detail.entity.label} in the atlas</a>
            <a href={entityPath(detail.entity.id)}>Open records for {detail.entity.label}</a></p>
        </section>}
      </div>
    </>}
  </>;
}
