import pathways from '../data/pathways.json';
import { sitePath } from '../lib/site';
import PathwayFigure, { type FigureEdge, type FigureNode } from './PathwayFigure';

// The mTORC1 complex appears once. The DNA damage response has its own lane.
const positions: Record<string, [number, number]> = {
  ampk: [0, 0], 'ulk1-complex': [1, 0], becn1: [2, 0],
  'ulk1-s758': [2, .75],
  rptor: [0, 1.1], mtor: [0, 2.1], rictor: [0, 3.1],
  mtorc1: [1, 1.5], mtorc2: [1, 2.8], eif4ebp1: [2, 1.55], rps6kb1: [2, 2.25], akt1: [2, 3.05],
  dsb: [0, 4.45], atm: [1, 4.45], tp53: [2, 4.45], cdkn1a: [3, 4.45]
};

const nodes = new Map<string, FigureNode>();
const edges: FigureEdge[] = [];
for (const [i, pathway] of pathways.pathways.entries()) {
  for (const node of pathway.nodes) {
    if (nodes.has(node.id)) continue;
    const [column, row] = positions[node.id] ?? [node.column, 6 + i * 4 + node.row];
    nodes.set(node.id, {
      ...node, column, row, href: sitePath(`?pathway=${pathway.id}&molecule=${node.id}`)
    });
  }
  for (const edge of pathway.edges) {
    edges.push({ ...edge, href: sitePath(`?pathway=${pathway.id}&step=${edge.id}`) });
  }
}

export default function AtlasOverview() {
  return <PathwayFigure title="Aging pathway overview" source={`Human pathway excerpts from Reactome ${pathways.source.release}`}
    nodes={[...nodes.values()]} edges={edges} wide />;
}
