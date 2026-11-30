import { useEffect, useState } from 'react';
import { API_BASE, bustApiCache, type Entity, type Relation } from '../lib/api';

const ID_RE = /^[A-Za-z0-9_:\- ]{1,120}$/;

/** Entity-detail island: reads ?id= from the URL, fetches entity + relations,
 *  renders IDs, evidence provenance (PMID links, species, study type,
 *  confidence, curator status). Client-only; deep-linkable on static hosting. */
export default function EntityIsland() {
  const [id, setId] = useState<string | null>(null);
  const [entity, setEntity] = useState<Entity | null>(null);
  const [relations, setRelations] = useState<Relation[]>([]);
  const [error, setError] = useState('');

  useEffect(() => {
    const eid = new URLSearchParams(window.location.search).get('id') ?? '';
    if (!eid || !ID_RE.test(eid)) {
      setError(eid ? 'Invalid entity id.' : 'No entity selected. Pick one in the explorer.');
      return;
    }
    setId(eid);
    fetch(`${API_BASE}/api/v1/entities/${encodeURIComponent(eid)}`)
      .then((r) => {
        if (!r.ok) throw new Error(`entity ${r.status}`);
        return r.json();
      })
      .then((j) => {
        setEntity(j.entity as Entity);
        setRelations((j.relations as Relation[]) ?? []);
      })
      .catch((e) => setError(`API offline? Start backend: uvicorn backend.app.main:app. ${String(e)}`));
  }, []);

  if (error) return <p style={{ color: 'darkred' }}>{error}</p>;
  if (!entity) return <p className="muted">loading…</p>;

  return (
    <div>
      <p className="ruo"><strong>Research-use-only — not medical advice.</strong></p>
      <h1>{entity.label}</h1>
      <p className="muted">
        <code>{entity.id}</code> · type <code>{entity.type}</code>
        {entity.halo_id && <> · <code>{entity.halo_id}</code></>}
      </p>
      {entity.ids && Object.keys(entity.ids).length > 0 && (
        <div className="card" style={{ marginBottom: 16 }}>
          <h3>Identifiers</h3>
          <ul>
            {Object.entries(entity.ids).map(([k, v]) => (
              <li key={k}><code>{k}</code>: <code>{v}</code></li>
            ))}
          </ul>
        </div>
      )}
      <h2>Relations ({relations.length})</h2>
      {relations.map((r) => {
        const other = r.from === entity.id ? r.to : r.from;
        return (
          <div key={r.id} className="card" style={{ marginBottom: 12 }}>
            <p>
              <code>{r.from} —[{r.type}]→ {r.to}</code> · conf {r.confidence} ·{' '}
              <span className="muted">{r.curator_status}</span>{' '}
              <a href={`/entity?id=${encodeURIComponent(other)}`}>open {other} →</a>
            </p>
            <ul>
              {r.evidence.map((e, i) => (
                <li key={i} style={{ fontSize: 13 }}>
                  {e.quote && <>“{e.quote}” </>}
                  <span className="muted">
                    {e.source ?? 'unsourced'}
                    {e.pmid && (
                      <> · <a href={`https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(e.pmid)}/`} target="_blank" rel="noreferrer">PMID:{e.pmid}</a></>
                    )}
                    {e.species && <> · {e.species}</>}
                    {e.study_type && <> · {e.study_type}</>}
                  </span>
                </li>
              ))}
            </ul>
          </div>
        );
      })}
      <p className="muted">
        <a href="/explorer">← back to explorer</a> ·{' '}
        <button onClick={() => { bustApiCache(); window.location.reload(); }}>refresh (bust cache)</button>
      </p>
    </div>
  );
}
