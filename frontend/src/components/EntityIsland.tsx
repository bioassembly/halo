import { entityPath, genePairPath, sitePath } from "../lib/site";
import { useEffect, useState } from 'react';
import { api, type EntityDetail } from '../lib/api';
import { buildTargetDossierMarkdown } from '../lib/dossier';
import { downloadText } from '../lib/download';
import { readShortlist, subscribeShortlist, toggleShortlistGene } from '../lib/shortlist';
import pathways from '../data/pathways.json';
import EvidenceList from './EvidenceList';
import PathwayMemberships from './PathwayMemberships';
import GeneReactionLink from './GeneReactionLink';
import InteractionRecords from './InteractionRecords';

export default function EntityIsland() {
  const [detail, setDetail] = useState<EntityDetail | null>(null);
  const [error, setError] = useState('');
  const [partner, setPartner] = useState('');
  const [agingFilter, setAgingFilter] = useState('');
  const [pinnedIds, setPinnedIds] = useState<Set<string>>(() => new Set());
  useEffect(() => {
    setPinnedIds(new Set(readShortlist().map(g => g.id)));
    return subscribeShortlist(items => setPinnedIds(new Set(items.map(g => g.id))));
  }, []);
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
      {entity.type === 'Gene' && <a href={sitePath(`cascade/?gene=${encodeURIComponent(entity.label)}&action=inhibit`)}>Simulate {entity.label} cascade</a>}
      {entity.type === 'Gene' && <a href={sitePath(`targets/?q=${encodeURIComponent(entity.label)}`)}>View in target workbench</a>}
      {entity.type === 'Gene' && <a href={genePairPath(entity.label)}>Compare {entity.label} with another gene</a>}
      {entity.type === 'Gene' && (
        <button
          type="button"
          className={pinnedIds.has(entity.id) ? 'pin-btn pinned' : 'pin-btn'}
          aria-pressed={pinnedIds.has(entity.id)}
          onClick={() => toggleShortlistGene({ id: entity.id, symbol: entity.label })}
        >
          {pinnedIds.has(entity.id) ? 'Pinned in shortlist' : 'Pin to shortlist'}
        </button>
      )}
      {entity.type === 'Gene' && <button type="button" onClick={() => {
        api.crossSource().then(cs => {
          const doc = buildTargetDossierMarkdown(cs, entity.id);
          if (doc) downloadText(doc.markdown, 'text/markdown;charset=utf-8', `halo-dossier-${doc.symbol.toLowerCase()}.md`);
        }).catch(() => {});
      }}>Download target dossier (MD)</button>}
      <GeneReactionLink entrez={entity.ids?.entrez} />
      {!!interactions.length && <a href="#physical-interactions">Physical interactions ({interactions.length} partners)</a>}
      {pathwayLinks.map(link => <a key={link.url} href={link.url}>View in {link.label}</a>)}
    </p>
    </div>
    <details><summary>Identifiers</summary><dl>{Object.entries({HALO: entity.id, ...entity.ids}).map(([k,v]) =>
      <div key={k}><dt>{k}</dt><dd>{v}</dd></div>)}</dl></details>
    {entity.type === 'Gene' && <PathwayMemberships entrez={entity.ids?.entrez} />}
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
        {shown.map(({ relation, other }) => <InteractionRecords key={relation.id} relation={relation}
          labels={detail.labels} partnerId={other} initialOpen={location.hash === '#record-' + relation.id} />)}
      </> : <p>No BioGRID partners in this release.</p>}
    </section>}
  </>;
}
