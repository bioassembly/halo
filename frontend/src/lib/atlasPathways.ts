import dataset from '../data/reactome-pathways.json';
import { sitePath } from './site';

export interface AtlasPathway {
  id: string;
  name: string;
  topics: string[];
  genes: Partial<Record<string, string[]>>;
}

export const pathways: AtlasPathway[] = dataset.pathways;
export const pathwayById = new Map(pathways.map(pathway => [pathway.id, pathway]));
export const pathwayFamilies = dataset.topics.map(id => ({
  root: pathwayById.get(id)!,
  descendants: pathways.filter(pathway => pathway.id !== id && pathway.topics.includes(id))
})).sort((a, b) => a.root.name.localeCompare(b.root.name));
export const assignedGenes = new Set(pathways.flatMap(pathway => Object.keys(pathway.genes)));
export const assignmentCount = pathways.reduce((sum, pathway) => sum + Object.keys(pathway.genes).length, 0);
export const release = dataset.release;
export const pathwayUrl = (id: string) => sitePath('?view=atlas&reactome=' + encodeURIComponent(id));
export const reactionUrl = (id: string) => sitePath('pathway/' + encodeURIComponent(id) + '/');
