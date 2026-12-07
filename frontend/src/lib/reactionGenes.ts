import { geneIndex } from '../data/reactome-gene-events.json';
import { sitePath } from './site';

export const reactionGenes: Record<string, { symbol: string; count: number; aliases?: string[] }> = geneIndex;
export const geneReactionsUrl = (entrez: string) => sitePath('reactions/?gene=' + encodeURIComponent(entrez));

const byTerm = new Map<string, string | undefined>();
const names = new Set<string>();
for (const [id, gene] of Object.entries(reactionGenes)) {
  names.add(gene.symbol);
  for (const alias of gene.aliases ?? []) {
    names.add(alias);
    const key = alias.toLowerCase();
    if (!byTerm.has(key)) byTerm.set(key, id);
    else if (byTerm.get(key) !== id) byTerm.set(key, undefined);
  }
}
for (const [id, gene] of Object.entries(reactionGenes)) {
  byTerm.set(id, id);
  byTerm.set(gene.symbol.toLowerCase(), id);
}
export const resolveGene = (term: string) => byTerm.get(term.trim().toLowerCase());
export const geneSuggestions = [...names].filter(resolveGene).sort((a, b) => a.localeCompare(b, 'en'));
