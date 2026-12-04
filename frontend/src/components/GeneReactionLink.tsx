import { geneReactionsUrl, reactionGenes } from '../lib/reactionGenes';

export default function GeneReactionLink({ entrez }: { entrez?: string }) {
  const gene = entrez && reactionGenes[entrez];
  if (!entrez || !gene || !gene.count) return null;
  return <a href={geneReactionsUrl(entrez)}>Pathway reactions for {gene.symbol} ({gene.count})</a>;
}
