import type { APIRoute } from 'astro';
import { events, geneIndex, release } from '../../data/reactome-gene-events.json';

export const GET: APIRoute = () => {
  const genes: Record<string, { symbol: string }> = geneIndex;
  const rows = [['ncbi_gene_id', 'gene_symbol', 'reactome_reaction_id', 'assignment_codes', 'reactome_release']];
  for (const [event, assigned] of Object.entries(events)) {
    for (const [gene, codes] of Object.entries(assigned)) {
      rows.push([gene, genes[gene].symbol, event, codes.join('|'), String(release)]);
    }
  }
  return new Response(rows.map(row => row.join('\t')).join('\n') + '\n', {
    headers: { 'Content-Type': 'text/tab-separated-values; charset=utf-8' }
  });
};
