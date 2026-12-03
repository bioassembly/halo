import type { Evidence } from './api';

export const countLabel = (n: number, singular: string) => `${n} ${singular}${n === 1 ? '' : 's'}`;

export function assaysByPaper(rows: Evidence[]) {
  const papers = new Map<string, Evidence[]>();
  for (const row of rows) {
    if (!row.pmid) continue;
    const assays = papers.get(row.pmid);
    if (assays) assays.push(row);
    else papers.set(row.pmid, [row]);
  }
  return papers;
}

export function assayMethods(rows: Evidence[]) {
  return [...new Set(rows.flatMap(row => row.experimental_method ?? []))].sort();
}
