import { entityPath, sitePath } from "../lib/site";
import { useEffect, useState } from 'react';
import { api, type Entity, type EntityDetail } from '../lib/api';
import GeneReactionLink from './GeneReactionLink';

const size = 20;
type Browse = { query: string; page: number; gene?: string };
type Results = { data: Entity[]; total: number; query: string; page: number };

export default function ExplorerIsland() {
  const [input, setInput] = useState('');
  const [view, setView] = useState<Browse>();
  const [results, setResults] = useState<Results>();
  const [detail, setDetail] = useState<EntityDetail | null>(null);
  const [listError, setListError] = useState('');
  const [detailError, setDetailError] = useState('');
  const { query = '', page = 1, gene } = view ?? {};
  const ready = !!view;
  const result = results?.query === query && results.page === page ? results : undefined;
  const selected = result?.data.find(item => item.id === gene)?.id ?? result?.data[0]?.id;

  const browse = (next: Browse, replace = false) => {
    const url = new URL(location.href);
    for (const [key, value] of Object.entries({ q: next.query, page: next.page > 1 ? String(next.page) : '', gene: next.gene })) {
      if (value) url.searchParams.set(key, value);
      else url.searchParams.delete(key);
    }
    if (url.href !== location.href) {
      if (replace) history.replaceState(null, '', url);
      else history.pushState(null, '', url);
    }
    setView(next);
    setInput(next.query);
  };

  useEffect(() => {
    const restore = () => {
      const params = new URLSearchParams(location.search);
      const query = params.get('q')?.trim() ?? '';
      const page = Number(params.get('page'));
      setView({ query, page: Number.isSafeInteger(page) && page > 0 ? page : 1, gene: params.get('gene') ?? undefined });
      setInput(query);
    };
    restore();
    window.addEventListener('popstate', restore);
    return () => window.removeEventListener('popstate', restore);
  }, []);
  useEffect(() => {
    if (!ready) return;
    let current = true;
    setListError('');
    api.entities(query, 'Gene', page, size).then(data => {
      if (!current) return;
      const lastPage = Math.max(1, Math.ceil(data.total / size));
      if (page > lastPage) browse({ query, page: lastPage }, true);
      else setResults({ ...data, query, page });
    }).catch(() => { if (current) setListError('Unable to load the gene catalogue.'); });
    return () => { current = false; };
  }, [ready, query, page]);
  useEffect(() => {
    if (result && gene && gene !== selected) browse({ query, page }, true);
  }, [result, gene, selected, query, page]);
  useEffect(() => {
    setDetailError('');
    if (!selected) return;
    let current = true;
    api.entity(selected).then(data => { if (current) setDetail(data); })
      .catch(() => { if (current) setDetailError('Unable to load this gene’s records.'); });
    return () => { current = false; };
  }, [selected]);
  const partners = detail?.relations.filter(r => r.extraction_method === 'biogrid_release').length ?? 0;
  return <>
    <form className="lookup" onSubmit={e => { e.preventDefault(); browse({ query: input.trim(), page: 1 }); }}>
      <label htmlFor="lookup">Gene symbol, name or NCBI Gene ID</label>
      <div><input id="lookup" type="search" disabled={!ready} value={input} onChange={e => setInput(e.target.value)} /><button className="btn-primary" disabled={!ready}>Find genes</button></div>
    </form>
    {(listError || detailError) && <p role="alert">{listError || detailError}</p>}
    {!listError && !result && <p role="status">Loading genes…</p>}
    {result && <>
      <p role="status">{result.total === 1 ? '1 matching gene.' : result.total ? `Showing ${(page-1)*size+1}–${(page-1)*size+result.data.length} of ${result.total} genes.` : 'No matching genes in this catalogue.'}</p>
      <div className="gene-columns">
        <section aria-label="Gene results">
          <ul className="gene-list">{result.data.map(g => <li key={g.id}>
            <button type="button" className="gene-choice" aria-pressed={selected === g.id} onClick={() => browse({ query, page, gene: g.id })}>
              <strong>{g.label}</strong> {g.name}
            </button>
          </li>)}</ul>
          {result.total > size && <p><button disabled={page === 1} onClick={() => browse({ query, page: page - 1 })}>Previous</button>{' '}
            <button disabled={page*size >= result.total} onClick={() => browse({ query, page: page + 1 })}>Next</button></p>}
        </section>
        {selected && !detailError && detail?.entity.id !== selected && <p role="status">Loading gene summary…</p>}
        {detail && detail.entity.id === selected && <section className="card gene-summary" aria-label="Gene summary">
          <h2>{detail.entity.label}</h2>
          {detail.entity.name && <p>{detail.entity.name}</p>}
          <dl>
            {!!detail.entity.aliases?.length && <><dt>Aliases</dt><dd>{detail.entity.aliases.join(', ')}</dd></>}
            {detail.entity.ids?.entrez && <><dt>NCBI Gene ID</dt><dd><a href={`https://www.ncbi.nlm.nih.gov/gene/${encodeURIComponent(detail.entity.ids.entrez)}`}>{detail.entity.ids.entrez}</a></dd></>}
            <dt>Physical interaction partners</dt><dd>{partners}</dd>
            <dt>Aging records</dt><dd>{detail.relations.length - partners}</dd>
          </dl>
          <p className="entity-links"><a href={sitePath('?node=' + encodeURIComponent(detail.entity.id))}>Explore {detail.entity.label} in the atlas</a>
            <GeneReactionLink entrez={detail.entity.ids?.entrez} />
            <a href={entityPath(detail.entity.id)}>Open records for {detail.entity.label}</a></p>
        </section>}
      </div>
    </>}
  </>;
}
