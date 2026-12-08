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

export type AssayKind = 'biochemical' | 'direct' | 'complex';

export interface MapRelation extends Pick<Relation, 'id' | 'from' | 'to' | 'type' | 'extraction_method'> {
  records: number;
  publications: number;
  assay_kind?: AssayKind;
  methods?: string[];
  effect?: string;
  basis?: string;
}

export interface MapSnapshot {
  entities: Entity[];
  relations: MapRelation[];
}

export interface StudyPair {
  relation_id: string;
  genes: [string, string];
  pmid: string;
  assays: number;
  cellage_genes: string[];
}

export interface CrossSourceProcess {
  id: string;
  name: string;
}

export interface CrossSourceReactionMeta {
  name: string;
  diagram: string;
  glyph: string;
  catalysts?: string[];
  stimulators?: string[];
  inhibitors?: string[];
}

export interface GeneProfile {
  id: string;
  symbol: string;
  genage_basis: string | null;
  cellage_effect: 'Induces' | 'Inhibits' | 'Unclear' | 'Mixed' | null;
  cellage_cancer: 'Yes' | 'No' | 'Mixed' | null;
  cellage_types: string[];
  processes: string[];
  reaction_count: number;
  biogrid_partners: number;
}

export interface ReactionPair {
  relation_id: string;
  genes: [string, string];
  entrez: [string, string];
  category: 'opposing' | 'concordant' | 'genage_gap' | 'genage_pair' | 'unclear';
  effects: [string | null, string | null];
  cancer_cells: [string | null, string | null];
  context_match: 'both_non_cancer' | 'both_cancer' | 'mixed' | 'incomplete';
  assays: number;
  papers: number;
  low_throughput_assays: number;
  methods: string[];
  reaction_count: number;
  shared_reactions: string[];
  shared_pmids: string[];
}

export interface GapCandidate {
  id: string;
  symbol: string;
  entrez: string;
  inclusion_basis: string;
  co_reaction_count: number;
  co_reaction_partners: { symbol: string; effect: string; papers: number; reactions: number }[];
  total_cellage_partners: number;
  inducing_partners: number;
  inhibiting_partners: number;
  processes: string[];
}

export interface SwitchpointReaction {
  id: string;
  name: string;
  diagram: string;
  glyph: string;
  induces: string[];
  inhibits: string[];
  unclear: string[];
  genage_only: string[];
  biogrid_opposing_pairs: number;
}

export interface ProcessBridge {
  relation_id: string;
  genes: [string, string];
  processes: [string[], string[]];
  effects: [string | null, string | null];
  assays: number;
  papers: number;
}

export interface CrossSourceIndex {
  sources: {
    genage: { build: number };
    cellage: { build: number };
    biogrid: { release: string };
    reactome: { release: number; diagrams: number };
  };
  processes: CrossSourceProcess[];
  reactions: Record<string, CrossSourceReactionMeta>;
  gene_profiles: Record<string, GeneProfile>;
  reaction_pairs: ReactionPair[];
  gap_candidates: GapCandidate[];
  switchpoint_reactions: SwitchpointReaction[];
  process_bridges: ProcessBridge[];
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

let crossSourcePending: Promise<CrossSourceIndex> | undefined;

export const api = {
  health: () => get<{ status: string }>('/healthz'),
  map: (): Promise<MapSnapshot> => isPages ? snapshot.map() : get<MapSnapshot>('/api/v1/export/map'),
  studyPairs: () => isPages ? snapshot.browseData<StudyPair[]>('study-pairs.json')
    : get<StudyPair[]>('/api/v1/export/study-pairs'),
  crossSource: (): Promise<CrossSourceIndex> => crossSourcePending ??= (
    isPages ? snapshot.browseData<CrossSourceIndex>('cross-source.json')
      : get<CrossSourceIndex>('/api/v1/export/cross-source')
  ).catch(error => {
    crossSourcePending = undefined;
    throw error;
  }),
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
