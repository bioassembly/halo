import { useEffect, useRef, useState } from 'react';
import { API_BASE } from '../lib/api';

interface CyNode {
  id: string;
  label: string;
}
interface CyEdge {
  from: string;
  to: string;
  type: string;
}

/**
 * Cytoscape explorer island. Client-only (`client:load` from Astro).
 * Fetches entities+relations from FastAPI, renders cose layout, tap-to-inspect.
 */
export default function ExplorerIsland({ initialInfo = '' }: { initialInfo?: string }) {
  const ref = useRef<HTMLDivElement>(null);
  const [info, setInfo] = useState(initialInfo || 'loading graph…');
  const [detail, setDetail] = useState('');
  const [minConf, setMinConf] = useState(0);
  const [query, setQuery] = useState('');
  const [reloadKey, setReloadKey] = useState(0);

  useEffect(() => {
    let destroyed = false;
    let cy: { destroy: () => void } | null = null;
    (async () => {
      setInfo('loading graph…');
      const [e, r] = await Promise.all([
        fetch(`${API_BASE}/api/v1/entities?size=200${query ? `&q=${encodeURIComponent(query)}` : ''}`).then((x) => {
          if (!x.ok) throw new Error(`entities ${x.status}`);
          return x.json();
        }),
        fetch(`${API_BASE}/api/v1/relations?limit=200&min_confidence=${minConf}`).then((x) => {
          if (!x.ok) throw new Error(`relations ${x.status}`);
          return x.json();
        })
      ]);
      if (destroyed) return;
      const cytoscape = (await import('cytoscape')).default;
      const ids = new Set<string>((e.data as CyNode[]).map((n) => n.id));
      const elements = [
        ...(e.data as CyNode[]).map((n) => ({ data: { id: n.id, label: n.label } })),
        ...(r.data as CyEdge[])
          .filter((x) => ids.has(x.from) && ids.has(x.to))
          .map((x) => ({ data: { source: x.from, target: x.to, label: x.type } }))
      ];
      cy = cytoscape({
        container: ref.current ?? undefined,
        elements,
        style: [
          { selector: 'node', style: { label: 'data(label)', 'font-size': 10, 'background-color': '#1a5fb4' } },
          { selector: 'edge', style: { label: 'data(label)', 'font-size': 8, 'line-color': '#888', 'target-arrow-shape': 'triangle' } }
        ],
        layout: { name: 'cose' }
      }) as unknown as { destroy: () => void };
      (cy as unknown as { on: (ev: string, sel: string, fn: (e: { target: { data: () => object } }) => void) => void }).on(
        'tap',
        'node',
        (ev) => setDetail(JSON.stringify(ev.target.data(), null, 1))
      );
      setInfo(`${e.total} entities, ${r.total} relations loaded. Click a node for detail.`);
    })().catch((err) =>
      setInfo(`API offline? Start backend: uvicorn backend.app.main:app (API_BASE=${API_BASE}). ${String(err)}`)
    );
    return () => {
      destroyed = true;
      try {
        cy?.destroy();
      } catch {
        /* noop */
      }
    };
  }, [minConf, reloadKey, query]);

  return (
    <div>
      <form
        onSubmit={(ev) => {
          ev.preventDefault();
          setReloadKey((k) => k + 1);
        }}
        style={{ display: 'flex', gap: 8, marginBottom: 12, flexWrap: 'wrap' }}
      >
        <input
          value={query}
          onChange={(e) => setQuery(e.target.value)}
          placeholder="Filter entities (e.g. MTOR)"
          style={{ padding: 6 }}
        />
        <label>
          min confidence{' '}
          <input
            type="number"
            min={0}
            max={1}
            step={0.05}
            value={minConf}
            onChange={(e) => setMinConf(Number(e.target.value))}
            style={{ width: 70 }}
          />
        </label>
        <button type="submit">Reload</button>
      </form>
      <div ref={ref} style={{ height: 480, border: '1px solid #ccc', borderRadius: 8 }} />
      <p style={{ fontSize: 12 }}>{info}</p>
      {detail && (
        <div>
          <pre>{detail}</pre>
          {(() => {
            try {
              const d = JSON.parse(detail) as { id?: string };
              return d.id ? <a href={`/entity?id=${encodeURIComponent(d.id)}`}>open entity page →</a> : null;
            } catch {
              return null;
            }
          })()}
        </div>
      )}
    </div>
  );
}
