import metadata from '../data/reactome-figures.json';
import records from '../data/reactome-reactions.json';

interface Figure {
  name: string;
  width: number;
  height: number;
  viewBox: string;
  steps: number;
  svgSha256: string;
  sbgnSha256: string;
}
export interface Reaction {
  glyph: string;
  reactome?: string;
  name: string;
  type: string;
  center: number[];
  inputs?: string[];
  outputs?: string[];
  catalysts?: string[];
  stimulators?: string[];
  inhibitors?: string[];
  productUses?: { participantGlyph: string; participant: string; reactionGlyph: string }[];
}
export type ExcerptReactions = Record<string, { diagram: string; reaction: Reaction }>;

export const figures: Record<string, Figure> = metadata.figures;
export const diagramsFor: Record<string, string[]> = metadata.pathways;
export const children: Record<string, string[]> = metadata.children;
export const reactions: Record<string, Reaction[]> = records;
