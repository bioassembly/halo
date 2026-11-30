import { useState } from 'react';
import { API_BASE } from '../lib/api';

const FORMATS = ['json', 'csv', 'jsonld', 'graphml', 'cypher', 'turtle'] as const;

/** Export island: POST /export, preview content, download as file. */
export default function ExportIsland() {
  const [format, setFormat] = useState<(typeof FORMATS)[number]>('json');
  const [output, setOutput] = useState('');
  const [error, setError] = useState('');

  const run = async () => {
    setError('');
    try {
      const r = await fetch(`${API_BASE}/api/v1/export`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ format })
      }).then((x) => {
        if (!x.ok) throw new Error(`export ${x.status}`);
        return x.json();
      });
      const text = r.content ?? JSON.stringify({ entities: r.entities, relations: r.relations }, null, 1);
      setOutput(typeof text === 'string' ? text.slice(0, 8000) : JSON.stringify(text).slice(0, 8000));
    } catch (e) {
      setError(String(e));
    }
  };

  return (
    <div>
      <div style={{ display: 'flex', gap: 8, marginBottom: 12 }}>
        <select value={format} onChange={(e) => setFormat(e.target.value as typeof format)}>
          {FORMATS.map((f) => (
            <option key={f} value={f}>{f}</option>
          ))}
        </select>
        <button onClick={() => void run()}>Export</button>
      </div>
      {error && <p style={{ color: 'darkred' }}>{error}</p>}
      {output && <pre>{output}</pre>}
    </div>
  );
}
