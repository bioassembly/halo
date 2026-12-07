import { sitePath } from './site';
import type { Reaction } from './reactomeFigures';

export const roleNames = {
  inputs: 'Input', outputs: 'Output', catalysts: 'Catalyst', stimulators: 'Stimulator', inhibitors: 'Inhibitor'
} as const;
export type Role = keyof typeof roleNames;
export const roles = Object.keys(roleNames) as Role[];
export type Occurrence = Pick<Reaction, 'glyph' | 'productUses' | Role> & { diagram: string };
export interface ReactionEntry {
  name: string;
  reactome?: string;
  occurrences: Occurrence[];
  genes?: Record<string, string[]>;
}
export interface ReactionIndex {
  release: number;
  assignmentSource: string;
  diagrams: Record<string, string>;
  reactions: ReactionEntry[];
}

export const diagramLink = (location: Occurrence) => sitePath('pathway/' + location.diagram + '/#' + location.glyph);

export async function loadReactionIndex(signal?: AbortSignal): Promise<ReactionIndex> {
  const response = await fetch(sitePath('data/reaction-index.json'), { signal });
  if (!response.ok) throw new Error('Unable to load the reaction index.');
  return response.json();
}

export function matchingParticipants(location: Occurrence, term: string, role: Role | '') {
  return (role ? [role] : roles).flatMap(key =>
    (location[key] ?? []).filter(name => name.toLowerCase().includes(term)).map(name => ({ role: key, name })));
}

export function textMatches(index: ReactionIndex, query: string, role: Role | '') {
  const term = query.toLowerCase();
  const exactId = /^r-hsa-\d+$/.test(term);
  return index.reactions.flatMap(event => {
    const byName = !role && (exactId ? event.reactome?.toLowerCase() === term
      : event.name.toLowerCase().includes(term) || event.reactome?.toLowerCase().includes(term));
    const locations = byName ? event.occurrences : event.occurrences.filter(location =>
      !exactId && matchingParticipants(location, term, role).length > 0);
    return locations.length ? [{ event, locations }] : [];
  });
}
