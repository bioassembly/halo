import { useEffect, useMemo, useRef, useState } from 'react';
import { geneReactionsUrl, reactionGenes } from '../lib/reactionGenes';
import { matchingParticipants, roleNames, roles, textMatches, type Occurrence, type ReactionIndex, type Role } from '../lib/reactionSearch';
import { sitePath } from '../lib/site';

type View = { gene: boolean; term: string; role: Role | ''; page: number };
const first: View = { gene: false, term: '', role: '', page: 1 };
const pageSize = 20;
const byTerm = new Map<string, string | undefined>();
const geneNames = new Set<string>();
for (const [id, gene] of Object.entries(reactionGenes)) {
  geneNames.add(gene.symbol);
  for (const name of gene.aliases ?? []) {
    const key = name.toLowerCase();
    geneNames.add(name);
    if (!byTerm.has(key)) byTerm.set(key, id);
    else if (byTerm.get(key) !== id) byTerm.set(key, undefined);
  }
}
for (const [id, gene] of Object.entries(reactionGenes)) {
  byTerm.set(id, id);
  byTerm.set(gene.symbol.toLowerCase(), id);
}
const suggestions = [...geneNames].filter(name => byTerm.get(name.toLowerCase())).sort((a, b) => a.localeCompare(b, 'en'));

function readView(): View {
  const params = new URLSearchParams(location.search);
  const gene = params.has('gene');
  const role = params.get('role') as Role;
  const page = Number(params.get('page'));
  return { gene, term: params.get(gene ? 'gene' : 'q')?.trim() ?? '', role: !gene && roles.includes(role) ? role : '',
    page: Number.isSafeInteger(page) && page > 0 ? page : 1 };
}

function address(view: View) {
  const params = new URLSearchParams();
  if (view.gene) params.set('gene', byTerm.get(view.term.toLowerCase()) ?? view.term);
  else if (view.term) params.set('q', view.term);
  if (!view.gene && view.role) params.set('role', view.role);
  if (view.page > 1) params.set('page', String(view.page));
  return sitePath('reactions/') + (params.size ? '?' + params : '');
}

const diagramLink = (occurrence: Occurrence) => sitePath('pathway/' + occurrence.diagram + '/#' + occurrence.glyph);

export default function ReactionSearch() {
  const [view, setView] = useState(first);
  const [draft, setDraft] = useState('');
  const [role, setRole] = useState<Role | ''>('');
  const [index, setIndex] = useState<ReactionIndex>();
  const [failed, setFailed] = useState(false);
  const resultCount = useRef<HTMLParagraphElement>(null);
  const geneId = byTerm.get(view.term.toLowerCase());
  const gene = geneId ? reactionGenes[geneId] : undefined;
  const show = (next: View) => {
    setView(next);
    const id = byTerm.get(next.term.toLowerCase());
    setDraft(next.gene && id ? reactionGenes[id].symbol : next.term);
    setRole(next.role);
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
    fetch(sitePath('data/reaction-index.json'), { signal: controller.signal }).then(response => {
      if (!response.ok) throw new Error(String(response.status));
      return response.json() as Promise<ReactionIndex>;
    }).then(setIndex).catch(() => { if (!controller.signal.aborted) setFailed(true); });
    return () => { controller.abort(); window.removeEventListener('popstate', restore); };
  }, []);
  const matches = useMemo(() => {
    if (!index) return [];
    if (!view.gene) return textMatches(index, view.term, view.role);
    return geneId ? index.reactions.filter(event => event.genes?.[geneId]).map(event => ({ event, locations: event.occurrences })) : [];
  }, [index, view.gene, view.term, view.role, geneId]);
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
  const hints = view.gene && draft.trim() ? suggestions
    .filter(name => name.toLowerCase().startsWith(draft.trim().toLowerCase())).slice(0, 15) : [];
  let status = 'Loading reactions…';
  if (index) {
    if (matches.length) status = (matches.length > pageSize ? (offset + 1) + '–' + Math.min(offset + pageSize, matches.length) + ' of ' : '')
      + matches.length.toLocaleString('en-US') + (matches.length === 1 ? ' reaction' : ' reactions') + (view.gene && gene ? ' assigned to ' + gene.symbol : '');
    else if (!view.gene) status = 'No reactions match this search.';
    else if (!view.term) status = 'Enter a gene symbol, alias or NCBI Gene ID.';
    else status = gene ? 'No reaction assignments for ' + gene.symbol + ' in these diagrams.' : 'No atlas gene matches “' + view.term + '”.';
  }
  return <section className="reaction-search" aria-label="Reaction search">
    <div className="search-modes" role="group" aria-label="Search by">
      <button type="button" aria-pressed={!view.gene} onClick={() => switchMode(false)}>Reaction or participant</button>
      <button type="button" aria-pressed={view.gene} onClick={() => switchMode(true)}>Atlas gene</button>
    </div>
    <form className="reaction-form" onSubmit={e => { e.preventDefault(); navigate({ ...view, term: draft.trim(), role, page: 1 }); }}>
      <label htmlFor="reaction-query">{view.gene ? 'Gene symbol, alias or NCBI Gene ID' : 'Reaction name, participant or Reactome ID'}
        <input id="reaction-query" type="search" value={draft} onChange={e => setDraft(e.target.value)}
          list={view.gene ? 'gene-suggestions' : undefined} autoComplete="off" /></label>
      {view.gene ? <datalist id="gene-suggestions">{hints.map(name => <option key={name} value={name} />)}</datalist>
        : <label htmlFor="reaction-role">Match text in
          <select id="reaction-role" value={role} onChange={e => setRole(e.target.value as Role | '')}>
            <option value="">Any field</option>{roles.map(key => <option value={key} key={key}>{roleNames[key]}</option>)}
          </select></label>}
      <button type="submit">Search reactions</button>
    </form>
    {view.gene && <p className="search-note">Reactome assigns genes to reactions by NCBI Gene ID. Each diagram lists the molecules and their roles.</p>}
    {!view.gene && geneId && gene && gene.count > 0 && <p className="search-note">
      <a href={geneReactionsUrl(geneId)}>View {gene.count} reaction {gene.count === 1 ? 'assignment' : 'assignments'} for {gene.symbol}</a></p>}
    {failed ? <p role="alert">The reaction index could not be loaded. <a href={address(view)}>Retry search</a></p>
      : <p className="reaction-count" ref={resultCount} tabIndex={-1} role="status">{status}</p>}
    {index && matches.length > 0 && <ol className="reaction-results" start={offset + 1} aria-label="Matching reactions">
      {matches.slice(offset, offset + pageSize).map(({ event, locations }) => {
        const primary = locations[0];
        const samples = new Set(!view.gene && (view.term || view.role) ? locations.flatMap(location =>
          matchingParticipants(location, view.term.toLowerCase(), view.role).map(hit => hit.name + ' (' + roleNames[hit.role].toLowerCase() + ')')) : []);
        const codes = view.gene && geneId ? event.genes?.[geneId] : undefined;
        return <li key={event.reactome ?? diagramLink(primary)}>
          <div className="result-name"><a href={diagramLink(primary)}>{event.name}</a>
            {event.reactome && <small>{event.reactome}</small>}</div>
          <div className="result-diagram">{index.diagrams[primary.diagram]}
            {locations.length > 1 && <details><summary>Other diagram entries ({locations.length - 1})</summary>
              <ul>{locations.slice(1).map((loc, i) => <li key={diagramLink(loc)}><a href={diagramLink(loc)}>
                {index.diagrams[loc.diagram]}{loc.diagram === primary.diagram && ' (entry ' + (i + 2) + ')'}</a></li>)}</ul></details>}</div>
          {samples.size > 0 && <p className="result-match">{[...samples].slice(0, 3).join(' / ')}{samples.size > 3 && ' (+' + (samples.size - 3) + ' more)'}</p>}
          {codes && <p className="result-match">Assignment {codes.join(', ')}</p>}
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
