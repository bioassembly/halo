import * as snapshot from "./snapshot";
import { isPages } from "./site";

export const API_BASE: string =
  import.meta.env.PUBLIC_HALO_API_URL || (typeof window !== 'undefined' && !import.meta.env.DEV
    ? window.location.origin : 'http://127.0.0.1:8000');

export interface Evidence {
  source?: string;
  pmid?: string;
  doi?: string;
  species?: string;
  study_type?: string;
  quote?: string;
  url?: string;
  summary?: string;
  reported_effect?: string;
  senescence_type?: string;
  cancer_cell?: string;
  inclusion_basis?: string;
  source_id?: string;
  experimental_method?: string;
  throughput?: string;
  publication_author?: string;
  source_database?: string;
  source_participants?: string[];
}

export interface Entity {
  id: string;
  label: string;
  type: string;
  halo_id?: string;
  name?: string;
  aliases?: string[];
  ids?: Record<string, string>;
}

export interface Relation {
  id: string;
  from: string;
  to: string;
  type: string;
  confidence: number | null;
  evidence: Evidence[];
  curator_status: string;
  extraction_method?: string;
  symmetric?: boolean;
}

export interface EntityDetail {
  entity: Entity;
  relations: Relation[];
  labels: Record<string, string>;
}

export interface GraphSnapshot {
  entities: Entity[];
  relations: Relation[];
}

export interface MapRelation extends Pick<Relation, 'id' | 'from' | 'to' | 'type' | 'extraction_method'> {
  records: number;
  publications: number;
}

export interface MapSnapshot {
  entities: Entity[];
  relations: MapRelation[];
}

export interface SearchResponse {
  mode: string;
  rows: Relation[];
  total: number;
  offset: number;
  answer_card: { bullets: { text: string; edge: string; from_id: string; from_label: string; pmid: string | null;
    doi?: string; url?: string; source: string }[] };
  refused?: boolean;
  message?: string;
}

async function get<T>(path: string, params: Record<string, string | number> = {}): Promise<T> {
  const url = new URL(path, API_BASE);
  for (const [k, v] of Object.entries(params)) if (v !== '' && v !== undefined) url.searchParams.set(k, String(v));
  const res = await fetch(url);
  if (!res.ok) throw new Error(`HALO API ${res.status} on ${path}`);
  return res.json() as Promise<T>;
}

async function post<T>(path: string, body: unknown, token?: string): Promise<T> {
  const res = await fetch(new URL(path, API_BASE).toString(), {
    method: 'POST',
    headers: {
      'Content-Type': 'application/json',
      ...(token ? { Authorization: `Bearer ${token}` } : {})
    },
    body: JSON.stringify(body)
  });
  if (!res.ok) {
    const err = await res.json().catch(() => ({}));
    throw new Error(typeof err.detail === 'string' ? err.detail : (err.detail?.violations?.join(', ') || 'HTTP ' + res.status));
  }
  return (await res.json()) as T;
}

export const api = {
  health: () => get<{ status: string }>('/healthz'),
  map: async (): Promise<MapSnapshot> => {
    if (isPages) return snapshot.map();
    const { entities, relations } = await post<GraphSnapshot>('/api/v1/export', { format: 'json' });
    return { entities, relations: relations.map(({ evidence, ...edge }) => ({
      ...edge, records: evidence.length, publications: new Set(evidence.flatMap(e => e.pmid ? [e.pmid] : [])).size
    })) };
  },
  entities: (q = '', type = '', page = 1, size = 100) =>
    isPages ? snapshot.entities(q, type, page, size) : get<{ data: Entity[]; total: number }>('/api/v1/entities', { q, type, page, size }),
  entity: (eid: string) =>
    isPages ? snapshot.entity(eid) : get<EntityDetail>(`/api/v1/entities/${encodeURIComponent(eid)}`),
  coverage: async () => {
    if (isPages) {
      const graph = await snapshot.map();
      return { genes: graph.entities.filter(e => e.type === 'Gene').length, records: graph.relations.length };
    }
    const [entities, relations] = await Promise.all([
      get<{ total: number }>('/api/v1/entities', { type: 'Gene', size: 1 }),
      get<{ total: number }>('/api/v1/relations', { limit: 1 })
    ]);
    return { genes: entities.total, records: relations.total };
  },
  search: (query: string, offset: number, limit: number) =>
    isPages ? snapshot.search(query, offset, limit)
      : post<SearchResponse>('/api/v1/search', { query, offset, limit }),
  exportGraph: async (format: string) => {
    if (isPages) return snapshot.download(format);
    const payload = await post<{ content?: string }>('/api/v1/export', { format });
    return payload.content ?? JSON.stringify(payload, null, 2);
  },
  login: (email: string, password: string) =>
    post<{ access_token: string; role: string }>('/api/v1/auth/login', { email, password }),
  reviewQueue: (token: string) =>
    fetch(new URL('/api/v1/admin/review', API_BASE).toString(), {
      headers: { Authorization: `Bearer ${token}` }
    }).then(async (r) => {
      if (!r.ok) throw new Error(`review queue ${r.status}`);
      return (await r.json()) as { pending: Relation[] };
    }),
  reviewDecide: (id: string, decision: string, token: string, note = '') =>
    post<{ id: string; status: string }>(
      `/api/v1/admin/review/${encodeURIComponent(id)}`,
      { decision, note },
      token
    )
};
