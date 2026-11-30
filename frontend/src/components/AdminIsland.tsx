import { useState } from 'react';
import { api, type Relation } from '../lib/api';
import EvidenceList from './EvidenceList';

export default function AdminIsland() {
  const [email, setEmail] = useState('curator@halo.local');
  const [password, setPassword] = useState('');
  const [token, setToken] = useState('');
  const [rows, setRows] = useState<Relation[]>([]);
  const [message, setMessage] = useState('');
  const [busy, setBusy] = useState(false);
  const login = async () => {
    setBusy(true);
    try {
      const auth = await api.login(email, password);
      const queue = await api.reviewQueue(auth.access_token);
      setToken(auth.access_token); setRows(queue.pending); setMessage(''); setPassword('');
    } catch (e) { setMessage(String(e)); }
    finally { setBusy(false); }
  };
  const decide = async (id: string, decision: string) => {
    setBusy(true);
    try {
      await api.reviewDecide(id, decision, token);
      setRows(old => old.filter(r => r.id !== id)); setMessage('Decision saved.');
    } catch (e) { setMessage(String(e)); }
    finally { setBusy(false); }
  };
  return <>
    {!token && <form className="lookup" onSubmit={e => { e.preventDefault(); void login(); }}>
      <label>Email <input type="email" value={email} onChange={e => setEmail(e.target.value)} /></label>{' '}
      <label>Password <input type="password" value={password} onChange={e => setPassword(e.target.value)} /></label>{' '}
      <button disabled={busy}>Open review queue</button></form>}
    <p role="status">{message}</p>
    {token && <><h2>Awaiting review ({rows.length})</h2>{rows.map(r => <article className="card" key={r.id}>
      <p><code>{r.from} {r.type} {r.to}</code></p>
      <EvidenceList evidence={r.evidence} />
      <button disabled={busy} onClick={() => void decide(r.id, 'approved')}>Approve</button>{' '}
      <button disabled={busy} onClick={() => void decide(r.id, 'rejected')}>Reject</button>
    </article>)}</>}
  </>;
}
