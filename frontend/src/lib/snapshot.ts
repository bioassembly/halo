import type { Entity, EntityDetail, GraphSnapshot, MapSnapshot, Relation, SearchResponse } from './api';
import { sitePath } from './site';

let pending: Promise<GraphSnapshot> | undefined;
let mapPending: Promise<MapSnapshot> | undefined;

export async function browseData<T>(path: string, missing = 'Unable to load graph data.') {
  const response = await fetch(sitePath(`data/${path}`));
  if (!response.ok) throw new Error(response.status === 404 ? missing : 'Unable to load graph data.');
  return response.json() as Promise<T>;
}

export const map = () => mapPending ??= browseData<MapSnapshot>('map.json').catch(error => {
  mapPending = undefined;
  throw error;
});

export function loadSnapshot() {
  // Each island can ask for the same graph. Keep one request per page.
  return pending ??= browseData<GraphSnapshot>('search.json').catch(error => {
    pending = undefined;
    throw error;
  });
}

export async function download(format: string) {
  const extension = format === 'turtle' ? 'ttl' : format;
  const response = await fetch(sitePath(`data/halo.${extension}`));
  if (!response.ok) throw new Error('Unable to load graph data (HTTP ' + response.status + ').');
  return response.text();
}

function terms(entity: Entity) {
  return [entity.label, entity.id, entity.name ?? '', ...(entity.aliases ?? []), ...Object.values(entity.ids ?? {})]
    .map(term => term.toLowerCase());
}

export async function entities(query: string, type: string, page: number, limit: number) {
  const { entities } = await map();
  const q = query.trim().toLowerCase();
  const matches = entities.filter(e => (!type || e.type === type) && terms(e).some(term => term.includes(q)));
  matches.sort((a, b) => Number(b.label.toLowerCase() === q) - Number(a.label.toLowerCase() === q)
    || a.label.localeCompare(b.label) || a.id.localeCompare(b.id));
  return { data: matches.slice((page - 1) * limit, page * limit), total: matches.length };
}

export async function entity(id: string) {
  if (!/^[a-z0-9_]+:[a-z0-9_+.-]+$/.test(id)) throw new Error('This entity is not in the public graph.');
  return browseData<EntityDetail>(`entities/${encodeURIComponent(id.replace(':', '--'))}.json`,
    'This entity is not in the public graph.');
}

export async function search(query: string, offset: number, limit: number): Promise<SearchResponse> {
  const phrase = query.trim().toLowerCase().replace(/[.?!]+$/, '');
  const effect = phrase.match(/^(?:(?:show|find|list|which|what) )?(?:all )?genes (?:that |which )?(inhibit|induce) (?:cellular |cell )?senescence(?: in (?:humans?|human cells))?$/);
  const { entities, relations } = await loadSnapshot();
  const labels = new Map(entities.map(e => [e.id, e.label]));
  let matches: Relation[];
  if (effect) {
    const outcome = effect[1] === 'inhibit' ? 'Inhibits' : 'Induces';
    matches = relations.filter(r => r.evidence.some(e => e.reported_effect === outcome));
  } else {
    const q = phrase.replace(/^(what is known about|show records for|find evidence for|tell me about)\s+/, '');
    const exact = (term: string) => new Set(entities.filter(e => term && terms(e).includes(term)).map(e => e.id));
    const exactIds = exact(q);
    const plus = q.indexOf('+');
    if (!exactIds.size && plus >= 0) {
      const a = exact(q.slice(0, plus).trim()), b = exact(q.slice(plus + 1).trim());
      matches = relations.filter(r => (a.has(r.from) && b.has(r.to)) || (b.has(r.from) && a.has(r.to)));
    } else {
      const ids = exactIds.size ? exactIds : new Set(entities.filter(e => terms(e).some(term => term.includes(q))).map(e => e.id));
      matches = q ? relations.filter(r => ids.has(r.from) || ids.has(r.to)) : [];
    }
  }

  const rows = matches.slice(offset, offset + limit);
  const bullets = rows.map(r => {
    const source = r.evidence[0];
    return {
      text: source.summary || (r.extraction_method === 'biogrid_release'
        ? `BioGRID physical association between ${labels.get(r.from)} and ${labels.get(r.to)}`
        : `${labels.get(r.from)} ${r.type} ${labels.get(r.to)}`),
      edge: r.id,
      from_id: r.from,
      from_label: labels.get(r.from) ?? r.from,
      pmid: source.pmid ?? null,
      doi: source.doi,
      url: source.url,
      source: source.source ?? ''
    };
  });
  return { mode: effect ? 'senescence_genes' : 'keyword', rows, total: matches.length,
    offset, answer_card: { bullets } };
}
