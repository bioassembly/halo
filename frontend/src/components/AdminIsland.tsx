import { useState } from 'react';
import { API_BASE, bustApiCache } from '../lib/api';

interface Pending {
  id: string;
  from: string;
  to: string;
  type: string;
  confidence: number;
}

/** Curation queue island: curator login → pending list → approve/reject. Client-only. */
export default function AdminIsland() {
  const [email, setEmail] = useState('curator@halo.local');
  const [password, setPassword] = useState('curator-pass');
  const [tok, setTok] = useState('');
  const [pending, setPending] = useState<Pending[]>([]);
  const [msg, setMsg] = useState('Not logged in.');

  const login = async () => {
    setMsg('logging in…');
    try {
      const r = await fetch(`${API_BASE}/api/v1/auth/login`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ email, password })
      }).then((x) => {
        if (!x.ok) throw new Error(`login ${x.status}`);
        return x.json();
      });
      setTok(r.access_token);
      const q = await fetch(`${API_BASE}/api/v1/admin/review`, {
        headers: { Authorization: `Bearer ${r.access_token}` }
      }).then((x) => {
        if (!x.ok) throw new Error(`review ${x.status}`);
        return x.json();
      });
      setPending(q.pending);
      setMsg(`Logged in as ${r.role}. ${q.pending.length} pending.`);
    } catch (e) {
      setMsg(`Login failed: ${String(e)}`);
    }
  };

  const decide = async (id: string, decision: string) => {
    await fetch(`${API_BASE}/api/v1/admin/review/${encodeURIComponent(id)}`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', Authorization: `Bearer ${tok}` },
      body: JSON.stringify({ decision })
    });
    setPending((p) => p.filter((x) => x.id !== id));
    bustApiCache(); // review queue changed server state; drop stale GETs
  };

  return (
    <div>
      <p className="ruo"><strong>Research-use-only — curator access.</strong></p>
      <div style={{ display: 'flex', gap: 8, marginBottom: 12, flexWrap: 'wrap' }}>
        <input value={email} onChange={(e) => setEmail(e.target.value)} placeholder="email" style={{ padding: 6 }} />
        <input value={password} onChange={(e) => setPassword(e.target.value)} placeholder="password" type="password" style={{ padding: 6 }} />
        <button onClick={() => void login()}>Login + load queue</button>
      </div>
      <p className="muted">{msg}</p>
      <h2>Review queue ({pending.length})</h2>
      {pending.map((r) => (
        <div key={r.id} style={{ border: '1px solid #ccc', margin: 8, padding: 8, borderRadius: 6 }}>
          <code>{r.from} -[{r.type}]-&gt; {r.to}</code> conf={r.confidence}{' '}
          <button onClick={() => void decide(r.id, 'approved')}>Approve</button>{' '}
          <button onClick={() => void decide(r.id, 'rejected')}>Reject</button>
        </div>
      ))}
    </div>
  );
}
