import type { APIRoute } from 'astro';
import { events, source as assignmentSource } from '../../data/reactome-gene-events.json';
import { release, sources } from '../../data/reactome-figures.json';
import { figures, reactions } from '../../lib/reactomeFigures';
import { roles, type ReactionEntry } from '../../lib/reactionSearch';

export const GET: APIRoute = () => {
  const assignments: Record<string, Record<string, string[]>> = events;
  const entries = new Map<string, ReactionEntry>();
  for (const [diagram, rows] of Object.entries(reactions)) {
    for (const row of rows) {
      const key = row.reactome ?? diagram + '#' + row.glyph;
      let entry = entries.get(key);
      if (!entry) {
        entry = { name: row.name, reactome: row.reactome, occurrences: [], genes: row.reactome ? assignments[row.reactome] : undefined };
        entries.set(key, entry);
      }
      const participants = Object.fromEntries(roles.filter(role => row[role]).map(role => [role, row[role]]));
      const step = row.productUses?.length ? { productUses: row.productUses } : {};
      entry.occurrences.push({ diagram, glyph: row.glyph, ...participants, ...step });
    }
  }
  const catalog = { release, organism: 'Homo sapiens', source: sources['homo_sapiens.sbgn.tar.gz'], assignmentSource,
    diagrams: Object.fromEntries(Object.entries(figures).map(([id, figure]) => [id, figure.name])),
    reactions: [...entries.values()].sort((a, b) => a.name.localeCompare(b.name, 'en')) };
  return new Response(JSON.stringify(catalog), { headers: { 'Content-Type': 'application/json; charset=utf-8' } });
};
