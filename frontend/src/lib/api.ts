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
}

export interface EntityDetail {
  entity: Entity;
  relations: Relation[];
  labels: Record<string, string>;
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
  entities: (q = '', type = '', page = 1, size = 100) =>
    get<{ data: Entity[]; total: number }>('/api/v1/entities', { q, type, page, size }),
  entity: (eid: string) =>
    get<EntityDetail>(`/api/v1/entities/${encodeURIComponent(eid)}`),
  relations: (opts: { type?: string; min_confidence?: number; limit?: number } = {}) =>
    get<{ data: Relation[]; total: number }>('/api/v1/relations', {
      type: opts.type ?? '',
      min_confidence: opts.min_confidence ?? 0,
      limit: opts.limit ?? 100
    }),
  search: (query: string, offset: number, limit: number) =>
    post<{
      mode: string;
      rows: Relation[];
      total: number;
      offset: number;
      answer_card: { bullets: { text: string; edge: string; from_id: string; from_label: string; pmid: string | null;
        doi?: string; url?: string; source: string }[] };
      cypher_hint: string;
      refused?: boolean;
      message?: string;
    }>('/api/v1/search', { query, offset, limit }),
  exportGraph: (format: string) =>
    post<{ format: string; content?: string; entities?: Entity[]; relations?: Relation[] }>(
      '/api/v1/export',
      { format }
    ),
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
