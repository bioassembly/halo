// Typed HALO API client shared by Astro pages (SSR/SSG fetch) and React islands.
// Zero-hallucination contract: every biological assertion must carry evidence;
// this client surfaces disclaimer + provenance fields and never invents content.

export const API_BASE: string =
  (import.meta.env.PUBLIC_HALO_API_URL as string | undefined) ?? 'http://localhost:8000';

export const RUO = 'Research-use-only — not medical advice.';

export interface Evidence {
  source?: string;
  pmid?: string;
  species?: string;
  study_type?: string;
  quote?: string;
  url?: string;
}

export interface Entity {
  id: string;
  label: string;
  type: string;
  halo_id?: string;
  ids?: Record<string, string>;
}

export interface Relation {
  id: string;
  from: string;
  to: string;
  type: string;
  confidence: number;
  evidence: Evidence[];
  curator_status: string;
  extraction_method?: string;
}

async function get<T>(path: string, params: Record<string, string | number> = {}): Promise<T> {
  const url = new URL(path, API_BASE);
  for (const [k, v] of Object.entries(params)) if (v !== '' && v !== undefined) url.searchParams.set(k, String(v));
  return cachedGet<T>(url.toString(), async () => {
    const res = await fetch(url.toString());
    if (!res.ok) throw new Error(`HALO API ${res.status} on ${path}`);
    return (await res.json()) as T;
  });
}

// SWR-lite cache for idempotent GETs: in-memory + sessionStorage, 60s TTL,
// in-flight dedupe. Mutations and /search stay uncached (freshness > speed
// for answer cards and curation). SSR-safe (storage access guarded).
const MEM = new Map<string, { at: number; value: unknown }>();
const INFLIGHT = new Map<string, Promise<unknown>>();
const TTL_MS = 60_000;

function storageGet(key: string): unknown | undefined {
  try {
    if (typeof sessionStorage === 'undefined') return undefined;
    const raw = sessionStorage.getItem('halo:' + key);
    if (!raw) return undefined;
    const rec = JSON.parse(raw) as { at: number; value: unknown };
    return Date.now() - rec.at < TTL_MS ? rec.value : undefined;
  } catch {
    return undefined;
  }
}

function storageSet(key: string, value: unknown): void {
  try {
    if (typeof sessionStorage === 'undefined') return;
    sessionStorage.setItem('halo:' + key, JSON.stringify({ at: Date.now(), value }));
  } catch {
    /* private-mode quota — memory cache still applies */
  }
}

async function cachedGet<T>(key: string, fetcher: () => Promise<T>): Promise<T> {
  const mem = MEM.get(key);
  if (mem && Date.now() - mem.at < TTL_MS) return mem.value as T;
  const stored = storageGet(key);
  if (stored !== undefined) {
    MEM.set(key, { at: Date.now(), value: stored });
    return stored as T;
  }
  const pending = INFLIGHT.get(key);
  if (pending) return pending as Promise<T>;
  const p = fetcher()
    .then((v) => {
      MEM.set(key, { at: Date.now(), value: v });
      storageSet(key, v);
      return v;
    })
    .finally(() => {
      INFLIGHT.delete(key);
    });
  INFLIGHT.set(key, p);
  return p;
}

/** Bust the GET cache after a mutation (curation decisions, proposals). */
export function bustApiCache(): void {
  MEM.clear();
  try {
    if (typeof sessionStorage !== 'undefined') {
      for (let i = sessionStorage.length - 1; i >= 0; i--) {
        const k = sessionStorage.key(i);
        if (k?.startsWith('halo:')) sessionStorage.removeItem(k);
      }
    }
  } catch {
    /* noop */
  }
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
  if (!res.ok) throw new Error(`HALO API ${res.status} on ${path}`);
  return (await res.json()) as T;
}

export const api = {
  health: () => get<{ status: string }>('/healthz'),
  entities: (q = '', type = '', page = 1, size = 100) =>
    get<{ data: Entity[]; total: number }>('/api/v1/entities', { q, type, page, size }),
  entity: (eid: string) =>
    get<{ entity: Entity; relations: Relation[] }>(`/api/v1/entities/${encodeURIComponent(eid)}`),
  relations: (opts: { type?: string; min_confidence?: number; limit?: number } = {}) =>
    get<{ data: Relation[]; total: number }>('/api/v1/relations', {
      type: opts.type ?? '',
      min_confidence: opts.min_confidence ?? 0,
      limit: opts.limit ?? 100
    }),
  search: (query: string, token?: string) =>
    post<{
      mode: string;
      rows: Relation[];
      answer_card: { bullets: { text: string; edge: string; pmid: string | null }[] };
      cypher_hint: string;
      refused?: boolean;
      message?: string;
    }>('/api/v1/search', { query }, token),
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
