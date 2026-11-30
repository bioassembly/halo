import { useEffect, useRef, useState } from 'react';
import type { Core } from 'cytoscape';
import { api, type Entity, type EntityDetail } from '../lib/api';

const size = 20;

function Neighbors({ entity, relations: edges, labels }: EntityDetail) {
  const container = useRef<HTMLDivElement>(null);
  useEffect(() => {
    let disposed = false;
    let graph: Core | undefined;
    void import('cytoscape').then(({ default: cytoscape }) => {
      if (disposed || !container.current) return;
      const ids = new Set([entity.id, ...edges.flatMap(r => [r.from, r.to])]);
      // Several studies can supply the same link. Its evidence page retains each record.
      const links = new Map(edges.map(r => [JSON.stringify([r.from, r.type, r.to]), r]));
      graph = cytoscape({
        container: container.current,
        elements: [
          ...[...ids].map(id => ({ data: { id, label: labels[id] } })),
          ...[...links.values()].map(r => ({ data: { source: r.from, target: r.to, label: r.type } }))
        ],
        style: [
          { selector: 'node', style: { label: 'data(label)', 'font-size': 16, 'background-color': '#236454', 'text-margin-y': -6 } },
          { selector: 'edge', style: { label: 'data(label)', 'font-size': 10, 'text-rotation': 'autorotate', 'text-margin-y': -4, 'line-color': '#80968e', 'curve-style': 'bezier', 'target-arrow-shape': 'triangle', 'text-background-color': '#fff', 'text-background-opacity': 1 } }
        ],
        layout: { name: 'circle', padding: 26 }
      });
      graph.on('tap', 'node', ev => { window.location.href = '/entity/?id=' + encodeURIComponent(ev.target.id()); });
    });
    return () => { disposed = true; graph?.destroy(); };
  }, [entity, edges, labels]);
  return <div ref={container} style={{ height: 250, border: '1px solid #dae1de' }} aria-label={'Graph for ' + entity.label} />;
}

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
        {detail && <section aria-label="Gene neighborhood">
          <h2>{detail.entity.label}</h2>
          <p>{detail.entity.name}</p>
          <p><a href={'/entity/?id=' + encodeURIComponent(detail.entity.id)}>Read evidence for {detail.entity.label} ({detail.relations.length} records)</a></p>
          <Neighbors {...detail} />
        </section>}
      </div>
    </>}
  </>;
}
