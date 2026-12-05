import { geneIndex } from '../data/reactome-gene-events.json';
import { sitePath } from './site';

export const reactionGenes: Record<string, { symbol: string; count: number; aliases?: string[] }> = geneIndex;
export const geneReactionsUrl = (entrez: string) => sitePath('reactions/?gene=' + encodeURIComponent(entrez));
