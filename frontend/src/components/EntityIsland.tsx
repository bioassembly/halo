import { entityPath, sitePath } from "../lib/site";
import { useEffect, useState } from 'react';
import { api, type EntityDetail } from '../lib/api';
import EvidenceList from './EvidenceList';

export default function EntityIsland() {
  const [detail, setDetail] = useState<EntityDetail | null>(null);
  const [error, setError] = useState('');
  useEffect(() => {
    const id = new URLSearchParams(location.search).get('id');
    if (!id) { setError('Select a gene in the explorer.'); return; }
    api.entity(id).then(setDetail).catch(e => setError(e instanceof Error ? e.message : 'Unable to load evidence.'));
  }, []);
  useEffect(() => {
    if (detail && location.hash.startsWith('#record-')) {
      document.getElementById(location.hash.slice(1))?.focus();
    }
  }, [detail]);
  if (error) return <p role="alert">{error} <a href={sitePath("explorer/")}>Browse genes</a></p>;
  if (!detail) return <p>Loading evidence…</p>;
  const { entity, relations } = detail;
  return <>
    <h1>{entity.label}</h1>
    <p>{entity.name} {entity.aliases?.length && '(also listed as ' + entity.aliases.join(', ') + ')'}</p>
    <details><summary>Identifiers</summary><dl>{Object.entries({HALO: entity.id, ...entity.ids}).map(([k,v]) =>
      <div key={k}><dt>{k}</dt><dd>{v}</dd></div>)}</dl></details>
    <h2>Evidence ({relations.length} records)</h2>
    {!relations.length && <p>No published relations for this entity.</p>}
    {relations.map(r => <article key={r.id} id={'record-' + r.id} tabIndex={-1} className="card">
      <p><a href={entityPath(r.from)}>{detail.labels[r.from]}</a> <code>{r.type}</code>{' '}
        <a href={entityPath(r.to)}>{detail.labels[r.to]}</a></p>
      <p className="muted">{r.curator_status === 'source_curated' ? 'Curated by the source database' : 'Approved in HALO'}{r.confidence != null && ', curator score ' + r.confidence}</p>
      <EvidenceList evidence={r.evidence} />
      <small>Record <code>{r.id}</code></small>
    </article>)}
  </>;
}
