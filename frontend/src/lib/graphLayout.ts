import type { Entity, MapRelation, MapSnapshot } from './api';
import type { FigureEdge, FigureNode } from '../components/PathwayFigure';

export type Layer = 'overview' | 'interactions' | 'aging';
export interface View { layer: Layer; id?: string; edge?: string; filter?: string; reactome?: string; }
type LinkKind = 'interaction' | 'cellage' | 'genage' | 'other';
export interface MapLink extends MapRelation { kind: LinkKind; }
export interface Connection { entity: Entity; link: MapLink; }

export const diagramLimit = 12;

function linkKind(record: MapRelation): LinkKind {
  switch (record.extraction_method) {
    case 'biogrid_release': return 'interaction';
    case 'cellage_release': return 'cellage';
    case 'genage_release': return 'genage';
    default: return 'other';
  }
}

export function relationLabel(link: MapLink) {
  switch (link.kind) {
    case 'interaction': return 'Physical association';
    case 'cellage': return 'Senescence observation';
    case 'genage': return 'Catalogue listing';
    default: return link.type.toLowerCase().replaceAll('_', ' ');
  }
}

export function matchesConnection({ entity, link }: Connection, filter: string) {
  const term = filter.trim().toLowerCase();
  return !term || [entity.label, entity.name, ...(entity.aliases ?? []), relationLabel(link)]
    .some(value => value?.toLowerCase().includes(term));
}

export function indexGraph(graph: MapSnapshot) {
  const entities = new Map(graph.entities.map(entity => [entity.id, entity]));
  const links = new Map<string, MapLink>();
  const connected = new Map<string, Connection[]>();
  let records = 0;
  for (const record of graph.relations) {
    if (!entities.has(record.from) || !entities.has(record.to)) {
      throw new Error('A graph record references a missing entity.');
    }
    const kind = linkKind(record);
    records += record.records;
    const key = JSON.stringify([kind, record.type, record.from, record.to]);
    const existing = links.get(key);
    if (existing) existing.records += record.records;
    else links.set(key, { ...record, kind });
  }
  for (const link of links.values()) {
    addConnection(link.from, link.to, link);
    if (link.from !== link.to) addConnection(link.to, link.from, link);
  }
  function addConnection(id: string, other: string, link: MapLink) {
    if (!connected.has(id)) connected.set(id, []);
    connected.get(id)!.push({ entity: entities.get(other)!, link });
  }
  for (const list of connected.values()) {
    list.sort((a, b) => Number(a.link.kind === 'interaction') - Number(b.link.kind === 'interaction')
      || b.link.publications - a.link.publications || a.entity.label.localeCompare(b.entity.label));
  }
  const pairs = [...links.values()].filter(link => link.kind === 'interaction'
    && entities.get(link.from)?.type === 'Gene' && entities.get(link.to)?.type === 'Gene');
  const genes = graph.entities.filter(entity => entity.type === 'Gene').length;
  return { entities, connected, records, genes, pairs };
}
export type GraphIndex = ReturnType<typeof indexGraph>;

export function layerConnections(connections: Connection[], layer: Layer) {
  if (layer === 'overview') return connections;
  return connections.filter(({ link }) => (link.kind === 'interaction') === (layer === 'interactions'));
}

export function atlasFigure(anchor: Entity, connections: Connection[], selected?: Connection) {
  const shown = selected ? [selected] : connections.slice(0, diagramLimit);
  const rows = Math.ceil(shown.length / 2);
  const nodes: FigureNode[] = [{
    id: anchor.id, label: anchor.label, kind: 'focus', column: shown.length > 1 ? 1 : 0, row: Math.max(0, (rows - 1) / 2)
  }];
  const edges: FigureEdge[] = [];
  const partners = new Map<string, string>();
  shown.forEach(({ entity, link }, i) => {
    const node = `partner-${link.id}`;
    const self = entity.id === anchor.id;
    const target = self ? anchor.id : node;
    if (!self) {
      const left = shown.length > 1 && i < rows;
      const column = left ? 0 : shown.length > 1 ? 2 : 1;
      const row = left ? i : i - rows + (shown.length === 1 ? 1 : 0);
      nodes.push({ id: node, label: entity.label, kind: entity.type === 'Gene' ? 'protein' : 'record', column, row });
      partners.set(node, entity.id);
    }
    edges.push({ id: link.id, from: anchor.id, to: target, kind: link.kind,
      label: shown.length === 1 && !self ? relationLabel(link) : '' });
  });
  return { nodes, edges, partners };
}
