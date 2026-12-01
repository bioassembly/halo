import { entityPath, sitePath } from "../lib/site";
import { useEffect, useState } from 'react';
import { api, type EntityDetail, type Relation } from '../lib/api';
import pathways from '../data/pathways.json';
import EvidenceList from './EvidenceList';

export default function EntityIsland() {
  const [detail, setDetail] = useState<EntityDetail | null>(null);
  const [error, setError] = useState('');
  const [partner, setPartner] = useState('');
  const [agingFilter, setAgingFilter] = useState('');
  useEffect(() => {
    const id = new URLSearchParams(location.search).get('id');
    if (!id) { setError('Select a gene in the explorer.'); return; }
    api.entity(id).then(setDetail).catch(e => setError(e instanceof Error ? e.message : 'Unable to load gene records.'));
  }, []);
  useEffect(() => {
    if (detail && location.hash.startsWith('#record-')) {
      document.getElementById(location.hash.slice(1))?.focus();
    }
  }, [detail]);
  if (error) return <p role="alert">{error} <a href={sitePath("explorer/")}>Browse genes</a></p>;
  if (!detail) return <p>Loading gene records…</p>;
  const { entity, relations } = detail;
  const pathwayLinks = pathways.pathways.flatMap(pathway => {
    const molecule = pathway.nodes.find(node => node.gene === entity.id);
    return molecule ? [{ label: pathway.title, url: sitePath(`?pathway=${pathway.id}&molecule=${molecule.id}`) }] : [];
  });
  const aging = relations.filter(r => r.extraction_method !== 'biogrid_release');
  const effects = [...new Set(aging.flatMap(r => r.evidence.flatMap(e => e.reported_effect ?? [])))].sort();
  const agingShown = aging.filter(r => !agingFilter || (agingFilter === 'genage_release'
    ? r.extraction_method === agingFilter : r.evidence.some(e => e.reported_effect === agingFilter)));
  const interactions = relations.filter(r => r.extraction_method === 'biogrid_release').map(r => ({
    relation: r, other: r.from === entity.id ? r.to : r.from
  })).sort((a, b) => detail.labels[a.other].localeCompare(detail.labels[b.other]));
  const shown = interactions.filter(item => detail.labels[item.other].toLowerCase().includes(partner.trim().toLowerCase()));
  return <>
    <div className="entity-heading"><h1>{entity.label}</h1>
    {(entity.name || !!entity.aliases?.length) && <p>{entity.name} {!!entity.aliases?.length && '(also listed as ' + entity.aliases.join(', ') + ')'}</p>}
    <p className="entity-links"><a href={sitePath('?node=' + encodeURIComponent(entity.id))}>View {entity.label} in the atlas</a>
      {!!interactions.length && <a href="#physical-interactions">Physical interactions ({interactions.length} partners)</a>}
      {pathwayLinks.map(link => <a key={link.url} href={link.url}>View in {link.label}</a>)}
    </p>
    </div>
    <details><summary>Identifiers</summary><dl>{Object.entries({HALO: entity.id, ...entity.ids}).map(([k,v]) =>
      <div key={k}><dt>{k}</dt><dd>{v}</dd></div>)}</dl></details>
    <h2>Aging records ({aging.length})</h2>
    {!!effects.length && <label className="evidence-filter">Filter aging records <select value={agingFilter} onChange={event => setAgingFilter(event.target.value)}>
      <option value="">All aging records</option>
      {aging.some(r => r.extraction_method === 'genage_release') && <option value="genage_release">GenAge catalogue</option>}
      {effects.map(effect => <option key={effect} value={effect}>{effect === 'Unclear' ? 'Unclear effect' : `${effect} senescence`}</option>)}
    </select></label>}
    {!aging.length && <p>No published aging records for this entity.</p>}
    {agingShown.map(r => <article key={r.id} id={'record-' + r.id} tabIndex={-1} className="card aging-card">
      <p><a href={entityPath(r.from)}>{detail.labels[r.from]}</a> {r.type.toLowerCase().replaceAll('_', ' ')}{' '}
        <a href={entityPath(r.to)}>{detail.labels[r.to]}</a></p>
      <p className="muted">{r.curator_status === 'source_curated' ? 'Curated by the source database' : 'Approved in HALO'}{r.confidence != null && ', curator score ' + r.confidence}</p>
      <EvidenceList evidence={r.evidence} />
      <small>Record <code>{r.id}</code></small>
    </article>)}
    {entity.type === 'Gene' && <section id="physical-interactions">
      <h2>Physical interactions</h2>
      <p>BioGRID records physical associations between gene products. The experimental method determines whether an observation shows binding, co-complex membership or another form of association.</p>
      {!!interactions.length ? <>
        <label className="evidence-filter">Filter by partner gene <input type="search" value={partner} onChange={event => setPartner(event.target.value)} /></label>
        {!shown.length && <p>No matching partners.</p>}
        {shown.map(({ relation, other }) => <InteractionEvidence key={relation.id} relation={relation}
          partner={detail.labels[other]} partnerId={other} initialOpen={location.hash === '#record-' + relation.id} />)}
      </> : <p>No BioGRID partners in this release.</p>}
    </section>}
  </>;
}

function InteractionEvidence({ relation, partner, partnerId, initialOpen }: {
  relation: Relation; partner: string; partnerId: string; initialOpen: boolean;
}) {
  const [open, setOpen] = useState(initialOpen);
  const [method, setMethod] = useState('');
  const [limit, setLimit] = useState(15);
  const papers = new Set(relation.evidence.map(record => record.pmid)).size;
  const methods = [...new Set(relation.evidence.flatMap(record => record.experimental_method ?? []))].sort();
  const evidence = method ? relation.evidence.filter(record => record.experimental_method === method) : relation.evidence;
  return <details id={'record-' + relation.id} tabIndex={-1} className="card interaction-card" open={open}
    onToggle={event => setOpen(event.currentTarget.open)}>
    <summary><strong>{partner}</strong> <small>{papers} {papers === 1 ? 'paper' : 'papers'}, {relation.evidence.length} records</small></summary>
    {open && <>
      <p><a href={entityPath(partnerId)}>Open {partner} gene page</a></p>
      {methods.length > 1 && <label>Experimental method <select value={method} onChange={event => {
        setMethod(event.target.value);
        setLimit(15);
      }}>
        <option value="">All methods</option>
        {methods.map(value => <option key={value}>{value}</option>)}
      </select></label>}
      <EvidenceList evidence={evidence.slice(0, limit)} />
      {limit < evidence.length && <button type="button" onClick={() => setLimit(limit + 15)}>Show more records</button>}
    </>}
  </details>;
}
