import type { ElementDefinition } from 'cytoscape';
import type { Entity, MapRelation, MapSnapshot } from './api';

export type Layer = 'overview' | 'interactions' | 'aging';
export interface View { layer: Layer; id?: string; edge?: string; }
type Category = 'cellage' | 'genage' | 'both' | 'other';
type LinkKind = 'interaction' | 'cellage' | 'genage' | 'other';
export interface MapLink extends MapRelation { kind: LinkKind; }
export interface Connection { entity: Entity; link: MapLink; }

const groups = [
  ['cellage', 'CellAge only'], ['both', 'GenAge & CellAge'], ['genage', 'GenAge only'], ['other', 'Other entities']
] as const;
const portraitGroups = {
  cellage: { x: 0, columns: 45 },
  both: { x: 8, columns: 12 },
  genage: { x: 160, columns: 14 },
  other: { x: 368, columns: 4 }
};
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

export function indexGraph(graph: MapSnapshot) {
  const entities = new Map(graph.entities.map(entity => [entity.id, entity]));
  const links = new Map<string, MapLink>();
  const memberships = new Map<string, Set<LinkKind>>();
  const connected = new Map<string, Connection[]>();
  const interacting = new Set<string>();
  let records = 0;
  for (const record of graph.relations) {
    if (!entities.has(record.from) || !entities.has(record.to)) {
      throw new Error('A graph record references a missing entity.');
    }
    const kind = linkKind(record);
    records += record.records;
    if (kind === 'cellage' || kind === 'genage') {
      if (!memberships.has(record.from)) memberships.set(record.from, new Set());
      memberships.get(record.from)!.add(kind);
    }
    if (kind === 'interaction') {
      interacting.add(record.from);
      interacting.add(record.to);
    }
    const key = JSON.stringify([kind, record.type, record.from, record.to]);
    const existing = links.get(key);
    if (existing) existing.records += record.records;
    else links.set(key, { ...record, kind });
  }
  const byId = new Map<string, MapLink>();
  for (const link of links.values()) {
    byId.set(link.id, link);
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
  const categories = new Map<string, Category>();
  const catalogue = new Map<Category, Entity[]>(groups.map(([key]) => [key, []]));
  for (const entity of [...entities.values()].sort((a, b) => a.label.localeCompare(b.label))) {
    const sources = memberships.get(entity.id);
    const category = sources?.has('cellage') ? (sources.has('genage') ? 'both' : 'cellage')
      : sources?.has('genage') ? 'genage' : 'other';
    categories.set(entity.id, category);
    catalogue.get(category)!.push(entity);
  }
  return { entities, byId, connected, categories, catalogue, interacting, records };
}
export type GraphIndex = ReturnType<typeof indexGraph>;

export function layerConnections(connections: Connection[], layer: Layer) {
  if (layer === 'overview') return connections;
  return connections.filter(({ link }) => (link.kind === 'interaction') === (layer === 'interactions'));
}

export function viewElements(index: GraphIndex, view: View, vertical: boolean) {
  const nodes: ElementDefinition[] = [];
  const edges: ElementDefinition[] = [];
  const place = (entity: Entity, x: number, y: number, classes = '') => {
    nodes.push({ group: 'nodes', classes, data: { id: entity.id, label: entity.label,
      category: index.categories.get(entity.id), type: entity.type }, position: { x, y } });
  };
  if (!view.id) {
    let top = 0;
    let left = 0;
    for (const [group, label] of groups) {
      const entities = index.catalogue.get(group)!.filter(e => view.layer !== 'interactions' || index.interacting.has(e.id));
      if (!entities.length) continue;
      const columns = vertical ? Math.min(portraitGroups[group].columns, entities.length) : Math.max(2, Math.ceil(entities.length / 23));
      const width = (columns - 1) * 10;
      const x = vertical ? portraitGroups[group].x : left;
      nodes.push({ group: 'nodes', classes: vertical ? 'coverage-caption portrait' : 'coverage-caption',
        data: { id: `coverage-caption:${group}`, label: `${label}\n${entities.length}` }, position: { x: x + width / 2, y: top - 21 } });
      entities.forEach((entity, row) => place(entity, x + (row % columns) * 10, top + Math.floor(row / columns) * 10, 'coverage-node'));
      if (vertical && group === 'cellage') top += Math.ceil(entities.length / columns) * 10 + 55;
      if (!vertical) left += width + 126;
    }
    return nodes;
  }

  const anchor = index.entities.get(view.id)!;
  const available = layerConnections(index.connected.get(anchor.id) ?? [], view.layer);
  const focused = view.edge ? available.find(({ link }) => link.id === view.edge) : undefined;
  const shown = focused ? [focused] : available.slice(0, diagramLimit);
  place(anchor, shown.length === 1 ? -95 : 0, 0, 'focus-node');
  const positioned = new Set([anchor.id]);
  shown.forEach(({ entity, link }, i) => {
    if (!positioned.has(entity.id)) {
      const angle = (i / shown.length - 0.25) * Math.PI * 2;
      const radius = Math.max(112, shown.length * 17);
      place(entity, shown.length === 1 ? 95 : Math.cos(angle) * radius,
        shown.length === 1 ? 0 : Math.sin(angle) * radius * 0.75, 'neighbor');
      positioned.add(entity.id);
    }
    edges.push({ group: 'edges', data: { id: `link:${link.id}`, source: link.from, target: link.to,
      record: link.id, kind: link.kind } });
  });
  return [...nodes, ...edges];
}
