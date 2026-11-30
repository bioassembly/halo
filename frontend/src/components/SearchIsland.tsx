import { useState } from 'react';
import { API_BASE } from '../lib/api';

interface Bullet {
  text: string;
  edge: string;
  pmid: string | null;
}

/** NL search island: hero-question templates, RUO refusal passthrough, answer cards with citations. */
export default function SearchIsland() {
  const [query, setQuery] = useState('Show compounds that inhibit cellular senescence');
  const [result, setResult] = useState<null | {
    mode: string;
    bullets: Bullet[];
    cypher: string;
    refused?: boolean;
    message?: string;
  }>(null);
  const [error, setError] = useState('');

  const run = async () => {
    setError('');
    try {
      const r = await fetch(`${API_BASE}/api/v1/search`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ query })
      }).then((x) => {
        if (!x.ok) throw new Error(`search ${x.status}`);
        return x.json();
      });
      if (r.refused) {
        setResult({ mode: 'refused', bullets: [], cypher: '', refused: true, message: r.message });
      } else {
        setResult({ mode: r.mode, bullets: r.answer_card?.bullets ?? [], cypher: r.cypher_hint ?? '' });
      }
    } catch (e) {
      setError(`API offline? Start backend: uvicorn backend.app.main:app. ${String(e)}`);
    }
  };

  return (
    <div>
      <form
        onSubmit={(e) => {
          e.preventDefault();
          void run();
        }}
        style={{ display: 'flex', gap: 8, marginBottom: 12 }}
      >
        <input value={query} onChange={(e) => setQuery(e.target.value)} style={{ flex: 1, padding: 8 }} />
        <button type="submit">Ask HALO</button>
      </form>
      {error && <p style={{ color: 'darkred' }}>{error}</p>}
      {result?.refused && <p className="ruo">{result.message}</p>}
      {result && !result.refused && (
        <div>
          <p className="muted">mode: <code>{result.mode}</code></p>
          <ul>
            {result.bullets.map((b) => (
              <li key={b.edge}>
                {b.text} {b.pmid && <span className="muted">[PMID:{b.pmid}]</span>}
              </li>
            ))}
          </ul>
          {result.cypher && (
            <details>
              <summary>Cypher hint</summary>
              <pre>{result.cypher}</pre>
            </details>
          )}
        </div>
      )}
    </div>
  );
}
