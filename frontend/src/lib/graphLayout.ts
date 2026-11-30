import type { ElementDefinition, NodeCollection } from 'cytoscape';
import type { Entity, MapSnapshot } from './api';

const senescence = 'hallmark:cellular_senescence';
const genAge = 'evidencesource:genage_human_genes';
const goldenAngle = Math.PI * (3 - Math.sqrt(5));

export function mapElements(graph: MapSnapshot) {
  const nodes: ElementDefinition[] = [];
  const entityIds = new Set(graph.entities.map(entity => entity.id));
  const hubs = new Map(graph.entities.filter(e => e.id === senescence || e.id === genAge).map(e => [e.id, e]));
  const seenIn = new Map<string, Set<string>>();
  const links = new Map<string, ElementDefinition>();

  for (const record of graph.relations) {
    if (!entityIds.has(record.from) || !entityIds.has(record.to)) {
      throw new Error('A graph record references a missing entity.');
    }
    const sourceMembership = (record.to === senescence && record.extraction_method === 'cellage_release')
      || (record.to === genAge && record.extraction_method === 'genage_release');
    if (sourceMembership) {
      if (!seenIn.has(record.from)) seenIn.set(record.from, new Set());
      seenIn.get(record.from)!.add(record.to);
    }
    // Several studies can support the same link. The detail page keeps every record.
    const key = JSON.stringify([record.from, record.to, record.type]);
    if (!links.has(key)) {
      links.set(key, {
        group: 'edges',
        classes: record.extraction_method === 'biogrid_release' ? 'filtered' : '',
        data: {
          id: 'link:' + record.id, record: record.id, source: record.from, target: record.to,
          kind: record.extraction_method === 'biogrid_release' ? 'interaction'
            : record.to === senescence ? 'cellage' : record.to === genAge ? 'genage' : 'other'
        }
      });
    }
  }

  const groups = { cellage: [] as Entity[], both: [] as Entity[], genage: [] as Entity[], other: [] as Entity[] };
  for (const entity of graph.entities) {
    if (hubs.has(entity.id)) continue;
    const memberships = seenIn.get(entity.id);
    const kind = memberships?.has(senescence)
      ? memberships.has(genAge) ? 'both' : 'cellage'
      : memberships?.has(genAge) ? 'genage' : 'other';
    groups[kind].push(entity);
  }

  const place = (entity: Entity, kind: string, x: number, y: number) => {
    nodes.push({
      group: 'nodes', data: { id: entity.id, label: entity.label, kind, type: entity.type, overviewX: x, overviewY: y },
      position: { x, y }
    });
  };

  const cellRadius = 9 * Math.sqrt(groups.cellage.length + 4) + 32;
  const sharedRadius = 9 * Math.sqrt(groups.both.length + 4);
  const genRadius = 9 * Math.sqrt(groups.genage.length + 4) + 32;
  const clusters = [
    { kind: 'cellage', nodes: groups.cellage, center: -(cellRadius + sharedRadius + 32), hub: hubs.get(senescence) },
    { kind: 'both', nodes: groups.both, center: 0, hub: undefined },
    { kind: 'genage', nodes: groups.genage, center: genRadius + sharedRadius + 32, hub: hubs.get(genAge) }
  ];
  for (const cluster of clusters) {
    if (cluster.hub) place(cluster.hub, cluster.kind + '-hub', cluster.center, 0);
    cluster.nodes.sort((a, b) => a.label.localeCompare(b.label)).forEach((entity, index) => {
      const radius = 9 * Math.sqrt(index + 4) + (cluster.hub ? 32 : 0);
      const angle = index * goldenAngle;
      place(entity, cluster.kind, cluster.center + radius * Math.cos(angle), radius * Math.sin(angle));
    });
  }

  const columns = Math.min(22, Math.max(1, Math.ceil(Math.sqrt(groups.other.length) * 2)));
  groups.other.forEach((entity, index) => {
    const x = ((index % columns) - (columns - 1) / 2) * 27;
    const y = Math.max(cellRadius, genRadius, sharedRadius) + 40 + Math.floor(index / columns) * 27;
    place(entity, 'other', x, y);
  });

  return [...nodes, ...links.values()];
}

export function placeOverview(nodes: NodeCollection, vertical: boolean) {
  nodes.positions(node => {
    const x: number = node.data('overviewX');
    const y: number = node.data('overviewY');
    return vertical ? { x: -y, y: x } : { x, y };
  });
}

export function placeNeighbors(nodes: NodeCollection, center: string) {
  const neighbors = nodes.filter(node => node.id() !== center).sort((a, b) => a.data('label').localeCompare(b.data('label')));
  const anchor = nodes.filter(node => node.id() === center);
  if (neighbors.length === 1) {
    anchor.position({ x: -84, y: 0 });
    neighbors.position({ x: 84, y: 0 });
    return;
  }
  anchor.position({ x: 0, y: 0 });
  let index = 0;
  for (let ring = 1; index < neighbors.length; ring++) {
    const slots = Math.min(5 + ring * 5, neighbors.length - index);
    const radius = 123 * ring;
    for (let slot = 0; slot < slots; slot++, index++) {
      const angle = (slot / slots - 0.25) * 2 * Math.PI + ring * 0.16;
      neighbors[index].position({ x: radius * Math.cos(angle), y: radius * Math.sin(angle) });
    }
  }
}
