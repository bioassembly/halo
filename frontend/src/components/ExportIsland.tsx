import { useEffect, useState } from 'react';
import { API_BASE } from '../lib/api';

const formats = {json: 'json', csv: 'csv', jsonld: 'jsonld', graphml: 'graphml', cypher: 'cypher', turtle: 'ttl'};

export default function ExportIsland() {
  const [format, setFormat] = useState<keyof typeof formats>('json');
  const [file, setFile] = useState<{url: string; name: string; preview: string} | null>(null);
  const [message, setMessage] = useState('');
  const [busy, setBusy] = useState(false);
  useEffect(() => () => { if (file) URL.revokeObjectURL(file.url); }, [file]);
  const run = async () => {
    setBusy(true); setMessage(''); setFile(null);
    try {
      const res = await fetch(API_BASE + '/api/v1/export', {method: 'POST',
        headers: {'Content-Type':'application/json'}, body: JSON.stringify({format})});
      if (!res.ok) throw new Error('Export failed (HTTP ' + res.status + ')');
      const data = await res.json();
      const text: string = data.content ?? JSON.stringify(data, null, 2);
      setFile({url: URL.createObjectURL(new Blob([text])), name: 'halo.' + formats[format], preview: text.slice(0, 8000)});
    } catch (e) { setMessage(String(e)); }
    finally { setBusy(false); }
  };
  return <>
    <label>Format <select disabled={busy} value={format} onChange={e => {setFormat(e.target.value as keyof typeof formats); setFile(null);}}>
      {Object.keys(formats).map(f => <option key={f} value={f}>{f.toUpperCase()}</option>)}
    </select></label>{' '}
    <button disabled={busy} onClick={() => void run()}>Export</button>
    {message && <p role="alert">{message}</p>}
    {file && <><p><a href={file.url} download={file.name}>Download {file.name}</a></p>
      <details open><summary>Preview (first 8,000 characters)</summary><pre>{file.preview}</pre></details></>}
  </>;
}
