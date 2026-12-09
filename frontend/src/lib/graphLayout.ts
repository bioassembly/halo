import type {
  AssayKind,
  CausalInteraction,
  CrossSourceIndex,
  CrossSourceReactionMeta,
  Entity,
  GeneProfile,
  MapRelation,
  MapSnapshot,
  ReactionPair,
} from './api';
import type { FigureEdge, FigureNode } from '../components/PathwayFigure';

export type Layer = 'overview' | 'interactions' | 'aging';
export type EdgeVisual =
  | 'inhibits'
  | 'activates'
  | 'mixed'
  | 'catalysis'
  | 'biochemical'
  | 'direct'
  | 'complex'
  | 'cellage'
  | 'genage'
  | 'other';

export type InteractionFilter =
  | ''
  | 'inhibits-edge'
  | 'activates-edge'
  | 'shared-reaction'
  | 'biochemical'
  | 'direct'
  | 'complex'
  | 'opposing'
  | 'induces'
  | 'inhibits'
  | 'genage-only';

export interface View {
  layer: Layer;
  id?: string;
  edge?: string;
  filter?: string;
  interaction?: InteractionFilter;
  reactome?: string;
}

type LinkKind = 'interaction' | 'cellage' | 'genage' | 'other';
export interface MapLink extends MapRelation { kind: LinkKind; }
export interface Connection { entity: Entity; link: MapLink; }

export interface ConnectionDetail {
  connection: Connection;
  partnerProfile?: GeneProfile;
  reactionPair?: ReactionPair;
  sharedReactions: ({ id: string } & CrossSourceReactionMeta)[];
  causalLinks: CausalInteraction[];
  edgeVisual: EdgeVisual;
  assayKind?: AssayKind;
  methods: string[];
  opposing: boolean;
}

export const assayKindLabels: Record<AssayKind, string> = {
  biochemical: 'Biochemical activity',
  direct: 'Direct binding or structural',
  complex: 'Affinity or co-complex',
};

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

export function classifyEdgeVisual(
  link: MapLink,
  causalLinks: CausalInteraction[],
  sharedReactions: ({ id: string } & CrossSourceReactionMeta)[],
): EdgeVisual {
  if (link.kind === 'cellage') return 'cellage';
  if (link.kind === 'genage') return 'genage';
  if (link.kind !== 'interaction') return 'other';

  if (causalLinks.length > 0) {
    const hasAct = causalLinks.some(c => c.polarity === 'activates' || c.polarity === 'mixed');
    const hasInh = causalLinks.some(c => c.polarity === 'inhibits' || c.polarity === 'mixed');
    if (hasAct && hasInh) return 'mixed';
    if (hasInh) return 'inhibits';
    if (hasAct) return 'activates';
  }
  if (sharedReactions.length > 0) {
    const hasInh = sharedReactions.some(r => (r.inhibitors?.length ?? 0) > 0);
    const hasStim = sharedReactions.some(r => (r.stimulators?.length ?? 0) > 0);
    if (hasInh && hasStim) return 'mixed';
    if (hasInh) return 'inhibits';
    if (hasStim) return 'activates';
    return 'catalysis';
  }
  return link.assay_kind ?? 'complex';
}

export function causalDirectionSummary(anchorId: string, causalLinks: CausalInteraction[]): string {
  if (!causalLinks.length) return '';
  const parts: string[] = [];
  for (const edge of causalLinks) {
    const mech = edge.mechanisms.length ? ` via ${edge.mechanisms[0]}` : '';
    const res = edge.residues.length ? ` (${edge.residues.slice(0, 2).join(', ')})` : '';
    const verb = edge.polarity === 'inhibits'
      ? 'inhibits'
      : edge.polarity === 'activates'
        ? 'activates'
        : edge.polarity === 'mixed'
          ? 'activates and inhibits'
          : 'regulates';
    if (edge.from_id === anchorId) {
      parts.push(`${edge.from} ${verb} ${edge.to}${mech}${res}`);
    } else {
      parts.push(`${edge.from} ${verb} ${edge.to}${mech}${res}`);
    }
  }
  return parts.join('; ');
}

export function interactionDetailText(detail: ConnectionDetail) {
  const { link } = detail.connection;
  if (link.kind === 'cellage') {
    if (link.effect === 'Induces') return 'Induces senescence';
    if (link.effect === 'Inhibits') return 'Inhibits senescence';
    return link.effect ? `${link.effect} senescence effect` : '';
  }
  if (link.kind === 'genage') return link.basis ? `GenAge: ${link.basis}` : '';
  if (link.kind !== 'interaction') return '';
  const parts: string[] = [];
  if (detail.causalLinks.length) {
    const first = detail.causalLinks[0];
    const verb = first.polarity === 'inhibits'
      ? 'inhibits'
      : first.polarity === 'activates'
        ? 'activates'
        : first.polarity === 'mixed'
          ? 'activates/inhibits'
          : 'regulates';
    const mech = first.mechanisms[0] ? ` (${first.mechanisms[0]})` : '';
    parts.push(`SIGNOR: ${first.from} ${verb} ${first.to}${mech}`);
  }
  if (detail.sharedReactions.length) {
    parts.push(`${detail.sharedReactions.length} shared ${detail.sharedReactions.length === 1 ? 'reaction' : 'reactions'}`);
  }
  if (detail.methods.length) parts.push(detail.methods[0]);
  else if (detail.assayKind) parts.push(assayKindLabels[detail.assayKind]);
  return parts.join(', ');
}

export function enrichConnections(
  anchor: Entity,
  connections: Connection[],
  cross?: CrossSourceIndex,
): ConnectionDetail[] {
  const profiles = cross?.gene_profiles;
  const anchorEffect = profiles?.[anchor.ids?.entrez ?? '']?.cellage_effect ?? null;
  const pairById = new Map((cross?.reaction_pairs ?? []).map(pair => [pair.relation_id, pair]));
  const rxnMeta = cross?.reactions ?? {};
  const causalByPartner = new Map<string, CausalInteraction[]>();
  for (const edge of cross?.causal_interactions ?? []) {
    if (edge.from_id === anchor.id) {
      const list = causalByPartner.get(edge.to_id) ?? [];
      list.push(edge);
      causalByPartner.set(edge.to_id, list);
    } else if (edge.to_id === anchor.id) {
      const list = causalByPartner.get(edge.from_id) ?? [];
      list.push(edge);
      causalByPartner.set(edge.from_id, list);
    }
  }

  return connections.map(connection => {
    const { entity, link } = connection;
    const partnerProfile = entity.type === 'Gene' ? profiles?.[entity.ids?.entrez ?? ''] : undefined;
    const reactionPair = link.kind === 'interaction' ? pairById.get(link.id) : undefined;
    const sharedReactions = (reactionPair?.shared_reactions ?? [])
      .filter(id => rxnMeta[id])
      .map(id => ({ id, ...rxnMeta[id] }));
    const causalLinks = link.kind === 'interaction' ? (causalByPartner.get(entity.id) ?? []) : [];
    const partnerEffect = partnerProfile?.cellage_effect ?? null;
    const opposing = Boolean(
      anchorEffect && partnerEffect &&
      ((anchorEffect === 'Induces' && partnerEffect === 'Inhibits') ||
       (anchorEffect === 'Inhibits' && partnerEffect === 'Induces')),
    );
    return {
      connection,
      partnerProfile,
      reactionPair,
      sharedReactions,
      causalLinks,
      edgeVisual: classifyEdgeVisual(link, causalLinks, sharedReactions),
      assayKind: link.assay_kind,
      methods: link.methods ?? [],
      opposing,
    };
  });
}

export function matchesInteractionFilter(detail: ConnectionDetail, kind: InteractionFilter) {
  if (!kind) return true;
  const { link } = detail.connection;
  if (kind === 'inhibits-edge') return detail.edgeVisual === 'inhibits' || detail.edgeVisual === 'mixed';
  if (kind === 'activates-edge') return detail.edgeVisual === 'activates' || detail.edgeVisual === 'mixed';
  if (kind === 'shared-reaction') return detail.sharedReactions.length > 0;
  if (kind === 'biochemical') return link.kind === 'interaction' && detail.assayKind === 'biochemical';
  if (kind === 'direct') return link.kind === 'interaction' && detail.assayKind === 'direct';
  if (kind === 'complex') return link.kind === 'interaction' && detail.assayKind === 'complex';
  if (kind === 'opposing') return link.kind === 'interaction' && detail.opposing;
  if (kind === 'induces') return detail.partnerProfile?.cellage_effect === 'Induces';
  if (kind === 'inhibits') return detail.partnerProfile?.cellage_effect === 'Inhibits';
  if (kind === 'genage-only') return Boolean(detail.partnerProfile?.genage_basis && !detail.partnerProfile.cellage_effect);
  return true;
}

export function matchesConnection({ entity, link }: Connection, filter: string, detail?: ConnectionDetail) {
  const term = filter.trim().toLowerCase();
  if (!term) return true;
  const extra = detail ? [
    ...detail.methods,
    detail.assayKind ? assayKindLabels[detail.assayKind] : '',
    ...detail.sharedReactions.map(r => r.name),
    ...detail.causalLinks.flatMap(c => [c.polarity, ...c.effects, ...c.mechanisms, ...c.residues]),
    detail.partnerProfile?.cellage_effect ?? '',
  ] : [];
  return [entity.label, entity.name, ...(entity.aliases ?? []), relationLabel(link), link.effect, link.basis, ...extra]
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
    if (existing) {
      existing.records += record.records;
      if (record.effect && !existing.effect) existing.effect = record.effect;
      if (record.basis && !existing.basis) existing.basis = record.basis;
    } else {
      links.set(key, { ...record, kind });
    }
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

export function atlasFigure(anchor: Entity, connections: Connection[], selected?: Connection, detail?: ConnectionDetail) {
  const shown = selected ? [selected] : connections;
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
    const extra = shown.length === 1 && !self && detail ? interactionDetailText(detail) : '';
    const label = shown.length === 1 && !self
      ? (link.kind === 'cellage' && extra ? extra : extra ? `${relationLabel(link)} (${extra})` : relationLabel(link))
      : '';
    edges.push({ id: link.id, from: anchor.id, to: target, kind: link.kind, label });
  });
  return { nodes, edges, partners };
}
