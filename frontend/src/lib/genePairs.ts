import { biogrid, cellage } from '../../../data/sources/manifest.json';
import citations from '../data/cellage-papers.json';
import type { EntityDetail, StudyPair } from './api';
import type { ReactionIndex } from './reactionSearch';

export const cellAgePapers: Record<string, { title: string; journal: string; date: string }> = citations;

function geneStudies({ entity, relations }: EntityDetail) {
  return {
    id: entity.id, symbol: entity.label, ncbi_gene_id: entity.ids?.entrez,
    observations: relations.filter(r => r.from === entity.id && r.extraction_method === 'cellage_release')
      .flatMap(r => r.evidence.map(row => ({ relation_id: r.id, ...row }))),
  };
}

export function compareGenes(left: EntityDetail, right: EntityDetail, index: ReactionIndex, studies: StudyPair[]) {
  const genes = [geneStudies(left), geneStudies(right)];
  const [a, b] = genes;
  const pmids = new Set(genes.flatMap(gene => gene.observations.flatMap(row => row.pmid ?? [])));
  const pair = left.relations.find(r => r.extraction_method === 'biogrid_release' &&
    ((r.from === a.id && r.to === b.id) || (r.from === b.id && r.to === a.id)));
  const shared = index.reactions.flatMap(event => {
    const first = a.ncbi_gene_id, second = b.ncbi_gene_id;
    if (!event.reactome || !first || !second || !event.genes?.[first] || !event.genes[second]) return [];
    return [{
      id: event.reactome, name: event.name, url: 'https://reactome.org/content/detail/' + event.reactome,
      assignments: { [first]: event.genes[first], [second]: event.genes[second] },
      occurrences: event.occurrences.map(location => ({ ...location, diagram_name: index.diagrams[location.diagram] })),
    }];
  });
  return {
    organism: 'Homo sapiens',
    sources: {
      biogrid: { release: biogrid.build, url: biogrid.archive_url },
      cellage: { build: cellage.build, url: cellage.url },
      reactome: { release: index.release, diagram_count: Object.keys(index.diagrams).length, assignments: index.assignmentSource },
    },
    genes,
    cellage_papers: Object.fromEntries([...pmids].filter(id => cellAgePapers[id]).map(id => [id, cellAgePapers[id]])),
    physical_association: pair ? { relation_id: pair.id, from: pair.from, to: pair.to, symmetric: true, assays: pair.evidence } : null,
    papers_in_both_sources: studies.filter(study => study.relation_id === pair?.id),
    shared_reactions: shared,
  };
}

export type GeneComparison = ReturnType<typeof compareGenes>;
