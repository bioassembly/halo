import { useEffect, useMemo, useRef, useState } from 'react';
import { api, type CrossSourceIndex } from '../lib/api';
import { geneReactionsUrl, geneSuggestions, reactionGenes, resolveGene } from '../lib/reactionGenes';
import { diagramLink, loadReactionIndex, matchingParticipants, roleNames, roles, textMatches, type ReactionIndex, type Role } from '../lib/reactionSearch';
import { isPages, sitePath } from '../lib/site';

type AgingFilter = '' | 'opposing' | 'induces' | 'inhibits' | 'genage-only';
const agingFilters: AgingFilter[] = ['', 'opposing', 'induces', 'inhibits', 'genage-only'];
const agingLabels: Record<AgingFilter, string> = {
  '': 'Any reaction',
  opposing: 'Opposing senescence genes',
  induces: 'Has senescence inducers',
  inhibits: 'Has senescence inhibitors',
  'genage-only': 'Has GenAge genes not in CellAge',
};

type View = { gene: boolean; term: string; role: Role | ''; aging: AgingFilter; page: number };
const first: View = { gene: false, term: '', role: '', aging: '', page: 1 };
const pageSize = 20;

function readView(): View {
  const params = new URLSearchParams(location.search);
  const gene = params.has('gene');
  const role = params.get('role') as Role;
  const aging = (params.get('aging') ?? '') as AgingFilter;
  const page = Number(params.get('page'));
  return {
    gene,
    term: params.get(gene ? 'gene' : 'q')?.trim() ?? '',
    role: !gene && roles.includes(role) ? role : '',
    aging: !gene && agingFilters.includes(aging) ? aging : '',
    page: Number.isSafeInteger(page) && page > 0 ? page : 1,
  };
}

function address(view: View) {
  const params = new URLSearchParams();
  if (view.gene) params.set('gene', resolveGene(view.term) ?? view.term);
  else if (view.term) params.set('q', view.term);
  if (!view.gene && view.role) params.set('role', view.role);
  if (!view.gene && view.aging) params.set('aging', view.aging);
  if (view.page > 1) params.set('page', String(view.page));
  return sitePath('reactions/') + (params.size ? '?' + params : '');
}

export default function ReactionSearch() {
  const [view, setView] = useState(first);
  const [draft, setDraft] = useState('');
  const [role, setRole] = useState<Role | ''>('');
  const [aging, setAging] = useState<AgingFilter>('');
  const [index, setIndex] = useState<ReactionIndex>();
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [crossFailed, setCrossFailed] = useState(false);
  const [failed, setFailed] = useState(false);
  const [demoNote, setDemoNote] = useState(false);
  const resultCount = useRef<HTMLParagraphElement>(null);
  const geneId = resolveGene(view.term);
  const gene = geneId ? reactionGenes[geneId] : undefined;
  const show = (next: View) => {
    setView(next);
    const id = resolveGene(next.term);
    setDraft(next.gene && id ? reactionGenes[id].symbol : next.term);
    setRole(next.role);
    setAging(next.aging);
  };
  const navigate = (next: View) => {
    const target = address(next);
    if (location.pathname + location.search !== target) history.pushState(null, '', target);
    show(next);
  };
  useEffect(() => {
    const restore = () => show(readView());
    restore();
    window.addEventListener('popstate', restore);
    const controller = new AbortController();
    loadReactionIndex(controller.signal).then(setIndex).catch(() => { if (!controller.signal.aborted) setFailed(true); });
    api.crossSource().then(data => { if (!controller.signal.aborted) setCross(data); })
      .catch(() => { if (!controller.signal.aborted) setCrossFailed(true); });
    return () => { controller.abort(); window.removeEventListener('popstate', restore); };
  }, []);

  const switchpointByEvent = useMemo(
    () => new Map((cross?.switchpoint_reactions ?? []).map(row => [row.id, row])),
    [cross],
  );

  const matches = useMemo(() => {
    if (!index) return [];
    if (view.gene) {
      return geneId ? index.reactions.filter(event => event.genes?.[geneId]).map(event => ({ event, locations: event.occurrences })) : [];
    }
    const base = textMatches(index, view.term, view.role);
    if (!view.aging || !cross) return base;
    const profiles = cross.gene_profiles;
    const filtered = base.filter(({ event }) => {
      if (!event.genes) return false;
      const assigned = Object.keys(event.genes).map(id => profiles[id]).filter(Boolean);
      if (view.aging === 'opposing') return !!(event.reactome && switchpointByEvent.has(event.reactome));
      if (view.aging === 'induces') return assigned.some(p => p.cellage_effect === 'Induces');
      if (view.aging === 'inhibits') return assigned.some(p => p.cellage_effect === 'Inhibits');
      return assigned.some(p => p.genage_basis && !p.cellage_effect);
    });
    if (view.aging === 'opposing') {
      filtered.sort((a, b) => {
        const sa = switchpointByEvent.get(a.event.reactome ?? '');
        const sb = switchpointByEvent.get(b.event.reactome ?? '');
        return (sb?.biogrid_opposing_pairs ?? 0) - (sa?.biogrid_opposing_pairs ?? 0)
          || ((sb?.induces.length ?? 0) + (sb?.inhibits.length ?? 0)) - ((sa?.induces.length ?? 0) + (sa?.inhibits.length ?? 0))
          || a.event.name.localeCompare(b.event.name, 'en');
      });
    }
    return filtered;
  }, [index, cross, switchpointByEvent, view.gene, view.term, view.role, view.aging, geneId]);

  const last = Math.max(1, Math.ceil(matches.length / pageSize));
  const page = Math.min(view.page, last);
  const offset = (page - 1) * pageSize;
  useEffect(() => {
    if (index && view.page > last) {
      const next = { ...view, page: last };
      history.replaceState(null, '', address(next));
      setView(next);
    }
  }, [index, view, last]);
  const move = (next: number) => {
    navigate({ ...view, page: next });
    resultCount.current?.focus();
  };
  const switchMode = (gene: boolean) => navigate({ ...first, gene, term: draft.trim() });
  const hints = view.gene && draft.trim() ? geneSuggestions
    .filter(name => name.toLowerCase().startsWith(draft.trim().toLowerCase())).slice(0, 15) : [];
  let status = 'Loading reactions…';
  if (index) {
    if (view.aging && !cross) status = 'Loading aging annotations…';
    else if (matches.length) status = (matches.length > pageSize ? (offset + 1) + '–' + Math.min(offset + pageSize, matches.length) + ' of ' : '')
      + matches.length.toLocaleString('en-US') + (matches.length === 1 ? ' reaction' : ' reactions')
      + (view.gene && gene ? ' assigned to ' + gene.symbol : '')
      + (!view.gene && view.aging === 'opposing' ? ' with opposing senescence genes' : '');
    else if (!view.gene) status = 'No reactions match this search.';
    else if (!view.term) status = 'Enter a gene symbol, alias or NCBI Gene ID.';
    else status = gene ? 'No reaction assignments for ' + gene.symbol + ' in these diagrams.' : 'No atlas gene matches “' + view.term + '”.';
  }
  const switchpointTsv = isPages
    ? sitePath('data/switchpoint-reactions.tsv')
    : sitePath('api/v1/export/cross-source/switchpoint-reactions.tsv');

  return <section className="reaction-search" aria-label="Reaction search">
    <div className="search-modes" role="group" aria-label="Search by">
      <button type="button" aria-pressed={!view.gene} onClick={() => switchMode(false)}>Reaction or participant</button>
      <button type="button" aria-pressed={view.gene} onClick={() => switchMode(true)}>Atlas gene</button>
    </div>
    <form className="reaction-form" onSubmit={e => { e.preventDefault(); navigate({ ...view, term: draft.trim(), role, aging, page: 1 }); }}>
      <label htmlFor="reaction-query">{view.gene ? 'Gene symbol, alias or NCBI Gene ID' : 'Reaction name, participant or Reactome ID'}
        <input id="reaction-query" type="search" value={draft} onChange={e => setDraft(e.target.value)}
          list={view.gene ? 'gene-suggestions' : undefined} autoComplete="off" /></label>
      {view.gene ? <datalist id="gene-suggestions">{hints.map(name => <option key={name} value={name} />)}</datalist>
        : <>
          <label htmlFor="reaction-role">Match text in
            <select id="reaction-role" value={role} onChange={e => setRole(e.target.value as Role | '')}>
              <option value="">Any field</option>{roles.map(key => <option value={key} key={key}>{roleNames[key]}</option>)}
            </select></label>
          <label htmlFor="reaction-aging">Aging filter
            <select id="reaction-aging" value={aging} onChange={e => {
              const next = e.target.value as AgingFilter;
              setAging(next);
              navigate({ ...view, term: draft.trim(), role, aging: next, page: 1 });
            }}>
              {agingFilters.map(key => <option value={key} key={key}>{agingLabels[key]}{key === 'opposing' && cross ? ` (${cross.switchpoint_reactions.length})` : ''}</option>)}
            </select></label>
        </>}
      <button type="submit">Search reactions</button>
      <button
        type="button"
        className="demo-btn"
        disabled={!index}
        title="Show reactions where senescence-inducing and senescence-inhibiting genes converge"
        onClick={() => {
          navigate({ gene: false, term: '', role: '', aging: 'opposing', page: 1 });
          setDemoNote(true);
        }}
      >
        Try demo data
      </button>
    </form>
    {demoNote && (
      <div className="demo-banner" role="status">
        <span>
          Demo loaded: 296 Reactome switchpoint reactions where senescence-inducing and senescence-inhibiting genes converge. Sources: Reactome 98 (Milacic et al., 2024,{' '}
          <a href="https://doi.org/10.1093/nar/gkad1025" target="_blank" rel="noopener noreferrer">doi:10.1093/nar/gkad1025</a>), CellAge 3 (Avelar et al., 2020,{' '}
          <a href="https://doi.org/10.1186/s13059-020-01990-9" target="_blank" rel="noopener noreferrer">doi:10.1186/s13059-020-01990-9</a>), and BioGRID 4.4.244 (Oughtred et al., 2021,{' '}
          <a href="https://doi.org/10.1002/pro.3978" target="_blank" rel="noopener noreferrer">doi:10.1002/pro.3978</a>).
        </span>
        <button type="button" onClick={() => setDemoNote(false)}>Dismiss</button>
      </div>
    )}
    {view.gene && <p className="search-note">Reactome assigns genes to reactions by NCBI Gene ID. Each diagram lists the molecules and their roles.</p>}
    {!view.gene && view.aging === 'opposing' && <p className="search-note">
      Reactions assigned both CellAge senescence inducers and inhibitors, ordered by BioGRID physical pairs between opposing members.{' '}
      <a href={switchpointTsv} download="switchpoint-reactions.tsv">Download table (TSV)</a>
    </p>}
    {!view.gene && geneId && gene && gene.count > 0 && <p className="search-note">
      <a href={geneReactionsUrl(geneId)}>View {gene.count} reaction {gene.count === 1 ? 'assignment' : 'assignments'} for {gene.symbol}</a></p>}
    {failed || (view.aging && crossFailed) ? <p role="alert">The reaction index could not be loaded. <a href={address(view)}>Retry search</a></p>
      : <p className="reaction-count" ref={resultCount} tabIndex={-1} role="status">{status}</p>}
    {index && matches.length > 0 && <ol className="reaction-results" start={offset + 1} aria-label="Matching reactions">
      {matches.slice(offset, offset + pageSize).map(({ event, locations }) => {
        const primary = locations[0];
        const samples = new Set(!view.gene && (view.term || view.role) ? locations.flatMap(location =>
          matchingParticipants(location, view.term.toLowerCase(), view.role).map(hit => hit.name + ' (' + roleNames[hit.role].toLowerCase() + ')')) : []);
        const codes = view.gene && geneId ? event.genes?.[geneId] : undefined;
        const sw = event.reactome ? switchpointByEvent.get(event.reactome) : undefined;
        return <li key={event.reactome ?? diagramLink(primary)}>
          <div className="result-name"><a href={diagramLink(primary)}>{event.name}</a>
            {event.reactome && <small>{event.reactome}</small>}</div>
          <div className="result-diagram">{index.diagrams[primary.diagram]}
            {locations.length > 1 && <details><summary>Other diagram entries ({locations.length - 1})</summary>
              <ul>{locations.slice(1).map((loc, i) => <li key={diagramLink(loc)}><a href={diagramLink(loc)}>
                {index.diagrams[loc.diagram]}{loc.diagram === primary.diagram && ' (entry ' + (i + 2) + ')'}</a></li>)}</ul></details>}</div>
          {samples.size > 0 && <p className="result-match">{[...samples].slice(0, 3).join(' / ')}{samples.size > 3 && ' (+' + (samples.size - 3) + ' more)'}</p>}
          {codes && <p className="result-match">Assignment {codes.join(', ')}</p>}
          {sw && <p className="result-match">
            Opposing CellAge genes: induces {sw.induces.slice(0, 4).join(', ')}{sw.induces.length > 4 ? ` (+${sw.induces.length - 4})` : ''};
            {' '}inhibits {sw.inhibits.slice(0, 4).join(', ')}{sw.inhibits.length > 4 ? ` (+${sw.inhibits.length - 4})` : ''}
            {sw.biogrid_opposing_pairs > 0 ? ` (${sw.biogrid_opposing_pairs} BioGRID physical ${sw.biogrid_opposing_pairs === 1 ? 'pair' : 'pairs'})` : ''}
          </p>}
        </li>;
      })}
    </ol>}
    {matches.length > pageSize && <nav className="result-pages" aria-label="Reaction result pages">
      {page > 1 && <button type="button" onClick={() => move(page - 1)}>Previous</button>}
      <span>Page {page} of {last}</span>
      {page < last && <button type="button" onClick={() => move(page + 1)}>Next</button>}
    </nav>}
    {view.gene && matches.length > 0 && <p className="search-note">TAS means traceable author statement. IEA means inferred from electronic annotation. <a href="https://geneontology.org/docs/guide-go-evidence-codes/">Assignment codes</a></p>}
  </section>;
}
