import pathways from '../data/pathways.json';
import { sitePath } from '../lib/site';
import PathwayFigure, { type FigureEdge, type FigureNode } from './PathwayFigure';

// Separate pathways occupy their own rows. The mTORC1 complex appears once.
const positions: Record<string, [number, number]> = {
  ampk: [0, 0], 'ulk1-complex': [1, 0], becn1: [2, 0],
  'ulk1-s758': [2, .75],
  rptor: [0, 1.1], mtor: [0, 2.1], rictor: [0, 3.1],
  mtorc1: [1, 1.5], mtorc2: [1, 2.8], eif4ebp1: [2, 1.55], rps6kb1: [2, 2.25], akt1: [2, 3.05],
  dsb: [0, 4.45], atm: [1, 4.45], tp53: [2, 4.45], cdkn1a: [3, 4.45],
  tert: [0, 5.65], terc: [0, 6.55], dkc1: [0, 7.45], 'telomerase-rnp': [1, 6.55],
  'telomere-bound': [2, 6.55], 'template-aligned': [3, 6.55], 'extended-end': [4, 6.55]
};

const sectionTitles: Record<string, string> = {
  ampk: 'mTOR signaling and autophagy initiation',
  dsb: 'DNA damage response',
  tert: 'Telomere extension'
};

const nodes = new Map<string, FigureNode>();
const edges: FigureEdge[] = [];
for (const [i, pathway] of pathways.pathways.entries()) {
  for (const node of pathway.nodes) {
    if (nodes.has(node.id)) continue;
    const [column, row] = positions[node.id] ?? [node.column, 6 + i * 4 + node.row];
    nodes.set(node.id, {
      ...node, column, row, sectionTitle: sectionTitles[node.id],
      href: sitePath(`?pathway=${pathway.id}&molecule=${node.id}`)
    });
  }
  for (const edge of pathway.edges) {
    edges.push({ ...edge, href: sitePath(`?pathway=${pathway.id}&step=${edge.id}`) });
  }
}

export default function AtlasOverview({ sourceDiagramCount }: { sourceDiagramCount: number }) {
  return <section className="pathway-panel" aria-labelledby="pathway-diagrams-title">
    <div className="pathway-toolbar"><div><h2 id="pathway-diagrams-title">Simplified pathway diagrams</h2>
      <p>Each diagram follows a few steps in one process. The <a href={sitePath('?view=pathways')}>pathway directory</a> links to {sourceDiagramCount} original Reactome diagrams.</p></div></div>
    <nav aria-label="Open a pathway diagram" className="diagram-links">
      {pathways.pathways.map(pathway => <a key={pathway.id} href={sitePath('?pathway=' + pathway.id)}>{pathway.title}</a>)}
    </nav>
    <PathwayFigure title="Aging pathway overview" source={`Reactions from Reactome ${pathways.source.release}`}
    nodes={[...nodes.values()]} edges={edges} wide />
  </section>;
}
