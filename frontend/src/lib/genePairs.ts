import { biogrid, cellage, drugage, genage, signor } from '../../../data/sources/manifest.json';
import citations from '../data/cellage-papers.json';
import type { CausalInteraction, CausalPolarity, ChemicalModulator, CrossSourceIndex, EntityDetail, StudyPair } from './api';
import { pathwayById, pathways } from './atlasPathways';
import type { ReactionIndex } from './reactionSearch';

export const cellAgePapers: Record<string, { title: string; journal: string; date: string }> = citations;

const geneProcessMap = new Map<string, { id: string; name: string }[]>();
{
  const byGene = new Map<string, Set<string>>();
  for (const pathway of pathways) {
    for (const entrez of Object.keys(pathway.genes)) {
      let set = byGene.get(entrez);
      if (!set) { set = new Set(); byGene.set(entrez, set); }
      for (const topic of pathway.topics) set.add(topic);
    }
  }
  for (const [entrez, topicIds] of byGene) {
    geneProcessMap.set(entrez, [...topicIds]
      .map(id => ({ id, name: pathwayById.get(id)?.name ?? id }))
      .sort((a, b) => a.name.localeCompare(b.name, 'en')));
  }
}

function collapse(values: (string | undefined)[]): string | null {
  const unique = [...new Set(values.filter((v): v is string => !!v))];
  if (!unique.length) return null;
  return unique.length === 1 ? unique[0] : 'Mixed';
}

function contextMatch(a: string | null, b: string | null) {
  if (a === 'No' && b === 'No') return 'both_non_cancer' as const;
  if (a === 'Yes' && b === 'Yes') return 'both_cancer' as const;
  if ((a === 'Yes' || a === 'No' || a === 'Mixed') && (b === 'Yes' || b === 'No' || b === 'Mixed')) return 'mixed' as const;
  return 'incomplete' as const;
}

function alignmentCategory(effA: string | null, effB: string | null, gaA: boolean, gaB: boolean) {
  if (effA && effB) {
    if ((effA === 'Induces' && effB === 'Inhibits') || (effA === 'Inhibits' && effB === 'Induces')) return 'opposing' as const;
    if (effA === effB && (effA === 'Induces' || effA === 'Inhibits')) return 'concordant' as const;
    return 'unclear' as const;
  }
  if ((effA && gaB) || (effB && gaA)) return 'genage_gap' as const;
  if (gaA && gaB) return 'genage_pair' as const;
  return 'unclear' as const;
}

function geneStudies({ entity, relations }: EntityDetail) {
  const genageRel = relations.find(r => r.from === entity.id && r.extraction_method === 'genage_release');
  const genageEv = genageRel?.evidence[0];
  const entrez = entity.ids?.entrez;
  return {
    id: entity.id,
    symbol: entity.label,
    ncbi_gene_id: entrez,
    genage: genageEv ? {
      relation_id: genageRel.id,
      inclusion_basis: genageEv.inclusion_basis ?? '',
      url: genageEv.url ?? genage.url,
    } : null,
    processes: entrez ? (geneProcessMap.get(entrez) ?? []) : [],
    observations: relations.filter(r => r.from === entity.id && r.extraction_method === 'cellage_release')
      .flatMap(r => r.evidence.map(row => ({ relation_id: r.id, ...row }))),
  };
}

function bioGridPartners({ entity, relations, labels }: EntityDetail) {
  const partners = new Map<string, string>();
  for (const rel of relations) {
    if (rel.extraction_method !== 'biogrid_release') continue;
    const other = rel.from === entity.id ? rel.to : rel.from;
    if (other !== entity.id) partners.set(other, labels[other] ?? other);
  }
  return partners;
}

export interface ConsecutiveReaction {
  diagram: string;
  diagram_name: string;
  from_reaction: string;
  from_name: string;
  from_glyph: string;
  from_gene: string;
  participant: string;
  to_reaction: string;
  to_name: string;
  to_glyph: string;
  to_gene: string;
}

function consecutiveReactions(
  index: ReactionIndex,
  entrezA: string | undefined,
  entrezB: string | undefined,
  symA: string,
  symB: string,
): ConsecutiveReaction[] {
  if (!entrezA || !entrezB) return [];
  const byDiagram = new Map<string, Map<string, { event: ReactionIndex['reactions'][number]; glyph: string; productUses?: { participant: string; reactionGlyph: string }[] }>>();
  for (const event of index.reactions) {
    if (!event.reactome) continue;
    for (const occ of event.occurrences) {
      let map = byDiagram.get(occ.diagram);
      if (!map) { map = new Map(); byDiagram.set(occ.diagram, map); }
      map.set(occ.glyph, { event, glyph: occ.glyph, productUses: occ.productUses });
    }
  }
  const seen = new Set<string>();
  const results: ConsecutiveReaction[] = [];
  for (const [diagram, glyphs] of byDiagram) {
    const diagramName = index.diagrams[diagram] ?? diagram;
    for (const upstream of glyphs.values()) {
      const ev1 = upstream.event.reactome;
      const g1 = upstream.event.genes;
      if (!ev1 || !g1 || !upstream.productUses?.length) continue;
      for (const step of upstream.productUses) {
        const downstream = glyphs.get(step.reactionGlyph);
        const ev2 = downstream?.event.reactome;
        const g2 = downstream?.event.genes;
        if (!downstream || !ev2 || !g2 || ev1 === ev2) continue;
        for (const [srcId, srcSym, dstId, dstSym] of [
          [entrezA, symA, entrezB, symB],
          [entrezB, symB, entrezA, symA],
        ] as const) {
          if (g1[srcId] && g2[dstId] && !g2[srcId] && !g1[dstId]) {
            const key = `${diagram}\0${upstream.glyph}\0${downstream.glyph}\0${step.participant}`;
            if (seen.has(key)) continue;
            seen.add(key);
            results.push({
              diagram,
              diagram_name: diagramName,
              from_reaction: ev1,
              from_name: upstream.event.name,
              from_glyph: upstream.glyph,
              from_gene: srcSym,
              participant: step.participant,
              to_reaction: ev2,
              to_name: downstream.event.name,
              to_glyph: downstream.glyph,
              to_gene: dstSym,
            });
          }
        }
      }
    }
  }
  return results.sort((x, y) =>
    x.diagram_name.localeCompare(y.diagram_name, 'en')
    || x.from_name.localeCompare(y.from_name, 'en')
    || x.to_name.localeCompare(y.to_name, 'en')
    || x.participant.localeCompare(y.participant, 'en'));
}

export interface CausalPathStep {
  from: string;
  to: string;
  polarity: CausalPolarity;
  mechanisms: string[];
  residues: string[];
  direct: boolean;
  pmids: string[];
}

export interface CausalPath {
  hops: number;
  nodes: string[];
  net_effect: CausalPolarity;
  steps: CausalPathStep[];
}

function netPathPolarity(steps: CausalInteraction[]): CausalPolarity {
  let sign = 1;
  for (const step of steps) {
    if (step.polarity === 'activates') continue;
    if (step.polarity === 'inhibits') sign = -sign;
    else if (step.polarity === 'mixed') return 'mixed';
    else return 'unknown';
  }
  return sign > 0 ? 'activates' : 'inhibits';
}

export function shortestCausalPaths(
  edges: CausalInteraction[],
  sourceId: string,
  targetId: string,
  maxHops = 3,
  maxPaths = 5,
): CausalPath[] {
  if (!edges.length || sourceId === targetId) return [];
  const adj = new Map<string, CausalInteraction[]>();
  for (const edge of edges) {
    let list = adj.get(edge.from_id);
    if (!list) { list = []; adj.set(edge.from_id, list); }
    list.push(edge);
  }
  const queue: [string, CausalInteraction[]][] = [[sourceId, []]];
  const found: CausalInteraction[][] = [];
  let shortest: number | undefined;
  const bestDepth = new Map<string, number>([[sourceId, 0]]);

  for (let head = 0; head < queue.length; head++) {
    const [node, path] = queue[head];
    const depth = path.length;
    if ((shortest !== undefined && depth >= shortest) || depth >= maxHops) continue;
    const visited = new Set([sourceId, ...path.map(s => s.to_id)]);
    for (const edge of adj.get(node) ?? []) {
      const next = edge.to_id;
      if (visited.has(next)) continue;
      const nextPath = [...path, edge];
      if (next === targetId) {
        shortest = nextPath.length;
        found.push(nextPath);
        continue;
      }
      const prev = bestDepth.get(next);
      if (prev === undefined || depth + 1 <= prev) {
        bestDepth.set(next, depth + 1);
        queue.push([next, nextPath]);
      }
    }
  }

  found.sort((x, y) => {
    const dx = Number(!x.every(s => s.direct)) - Number(!y.every(s => s.direct));
    if (dx !== 0) return dx;
    const minP = Math.min(...y.map(s => s.pmids.length)) - Math.min(...x.map(s => s.pmids.length));
    if (minP !== 0) return minP;
    const sumP = y.reduce((n, s) => n + s.pmids.length, 0) - x.reduce((n, s) => n + s.pmids.length, 0);
    if (sumP !== 0) return sumP;
    return [x[0].from, ...x.map(s => s.to)].join('>').localeCompare([y[0].from, ...y.map(s => s.to)].join('>'));
  });

  return found.slice(0, maxPaths).map(steps => ({
    hops: steps.length,
    nodes: [steps[0].from, ...steps.map(s => s.to)],
    net_effect: netPathPolarity(steps),
    steps: steps.map(s => ({
      from: s.from,
      to: s.to,
      polarity: s.polarity,
      mechanisms: s.mechanisms,
      residues: s.residues,
      direct: s.direct,
      pmids: s.pmids.slice(0, 3),
    })),
  }));
}

export function compareGenes(
  left: EntityDetail,
  right: EntityDetail,
  index: ReactionIndex,
  studies: StudyPair[],
  cross?: CrossSourceIndex,
) {
  const genes = [geneStudies(left), geneStudies(right)];
  const [a, b] = genes;
  const pmids = new Set(genes.flatMap(gene => gene.observations.flatMap(row => row.pmid ?? [])));
  const pair = left.relations.find(r => r.extraction_method === 'biogrid_release' &&
    ((r.from === a.id && r.to === b.id) || (r.from === b.id && r.to === a.id)));

  const leftPartners = bioGridPartners(left);
  const rightPartners = bioGridPartners(right);
  const mutualPhysicalPartners = [...leftPartners.entries()]
    .filter(([id]) => rightPartners.has(id))
    .map(([id, symbol]) => ({ id, symbol }))
    .sort((x, y) => x.symbol.localeCompare(y.symbol, 'en'));

  const shared = index.reactions.flatMap(event => {
    const first = a.ncbi_gene_id, second = b.ncbi_gene_id;
    if (!event.reactome || !first || !second || !event.genes?.[first] || !event.genes[second]) return [];
    return [{
      id: event.reactome, name: event.name, url: 'https://reactome.org/content/detail/' + event.reactome,
      assignments: { [first]: event.genes[first], [second]: event.genes[second] },
      occurrences: event.occurrences.map(location => ({ ...location, diagram_name: index.diagrams[location.diagram] })),
    }];
  });

  const consecutive = consecutiveReactions(index, a.ncbi_gene_id, b.ncbi_gene_id, a.symbol, b.symbol);
  const effA = collapse(a.observations.map(row => row.reported_effect));
  const effB = collapse(b.observations.map(row => row.reported_effect));
  const cA = collapse(a.observations.map(row => row.cancer_cell));
  const cB = collapse(b.observations.map(row => row.cancer_cell));
  const procIdsB = new Set(b.processes.map(p => p.id));
  const sharedProcesses = a.processes.filter(p => procIdsB.has(p.id));
  const distinctBridge = a.processes.length > 0 && b.processes.length > 0 && sharedProcesses.length === 0;

  const methodCounts = new Map<string, number>();
  let lowThroughput = 0;
  for (const row of pair?.evidence ?? []) {
    if (row.experimental_method) methodCounts.set(row.experimental_method, (methodCounts.get(row.experimental_method) ?? 0) + 1);
    if (row.throughput?.includes('Low Throughput')) lowThroughput += 1;
  }
  const assayMethods = Object.fromEntries([...methodCounts.entries()].sort((x, y) => y[1] - x[1] || x[0].localeCompare(y[0])));

  const allCausal = cross?.causal_interactions ?? [];
  const directCausal = allCausal.filter(
    edge => (edge.from_id === a.id && edge.to_id === b.id) || (edge.from_id === b.id && edge.to_id === a.id),
  );
  const pathsAB = shortestCausalPaths(allCausal, a.id, b.id, 3, 5);
  const pathsBA = shortestCausalPaths(allCausal, b.id, a.id, 3, 5);
  const chemicalModulators: ChemicalModulator[] = (cross?.chemical_modulators ?? []).filter(
    row => row.gene_id === a.id || row.gene_id === b.id,
  );

  return {
    organism: 'Homo sapiens',
    sources: {
      genage: { build: genage.build, url: genage.url },
      biogrid: { release: biogrid.build, url: biogrid.archive_url },
      cellage: { build: cellage.build, url: cellage.url },
      reactome: { release: index.release, diagram_count: Object.keys(index.diagrams).length, assignments: index.assignmentSource },
      signor: { release: signor.build, url: signor.url, license: signor.license },
      drugage: { build: drugage.build, url: drugage.url, license: drugage.license },
    },
    genes,
    senescence_alignment: {
      category: alignmentCategory(effA, effB, !!a.genage, !!b.genage),
      effects: [effA, effB] as [string | null, string | null],
      cancer_cells: [cA, cB] as [string | null, string | null],
      context_match: contextMatch(cA, cB),
    },
    process_membership: {
      shared: sharedProcesses,
      distinct_bridge: distinctBridge,
    },
    cellage_papers: Object.fromEntries([...pmids].filter(id => cellAgePapers[id]).map(id => [id, cellAgePapers[id]])),
    physical_association: pair ? {
      relation_id: pair.id,
      from: pair.from,
      to: pair.to,
      symmetric: true,
      assay_methods: assayMethods,
      low_throughput_assays: lowThroughput,
      assays: pair.evidence,
    } : null,
    mutual_physical_partners: mutualPhysicalPartners,
    papers_in_both_sources: studies.filter(study => study.relation_id === pair?.id),
    shared_reactions: shared,
    consecutive_reactions: consecutive,
    causal_interactions: directCausal,
    causal_paths: {
      a_to_b: pathsAB,
      b_to_a: pathsBA,
    },
    chemical_modulators: chemicalModulators,
  };
}

export type GeneComparison = ReturnType<typeof compareGenes>;
