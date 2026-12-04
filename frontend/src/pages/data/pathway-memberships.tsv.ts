import type { APIRoute } from 'astro';
import { pathways, release } from '../../lib/atlasPathways';

export const GET: APIRoute = () => {
  const rows = [['ncbi_gene_id', 'reactome_pathway_id', 'pathway_name', 'assignment_codes', 'process_ids', 'reactome_release']];
  for (const pathway of pathways) {
    for (const [entrez, codes] of Object.entries(pathway.genes)) {
      rows.push([entrez, pathway.id, pathway.name, codes!.join('|'), pathway.topics.join('|'), String(release)]);
    }
  }
  return new Response(rows.map(row => row.join('\t')).join('\n') + '\n', {
    headers: { 'Content-Type': 'text/tab-separated-values; charset=utf-8' }
  });
};
