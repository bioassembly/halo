import type { AgeDiseaseHit, AgeDiseaseMeta, CausalInteraction, CausalPolarity, CrossSourceIndex, CrossSourceProcess, GeneProfile, ProcessBridge } from './api';

export interface MatrixCell {
  from_process: string;
  to_process: string;
  activates: number;
  inhibits: number;
  mixed: number;
  unknown: number;
  causal_total: number;
  physical_bridges: number;
  causal_edges: CausalInteraction[];
  bridge_pairs: ProcessBridge[];
}

export interface GlobalFeedbackLoop {
  length: 2 | 3;
  loop_type: 'negative' | 'positive' | 'ambiguous';
  nodes: string[];
  cross_process: boolean;
  processes: string[];
  direct_all: boolean;
  steps: {
    from: string;
    to: string;
    polarity: CausalPolarity;
    mechanisms: string[];
    residues: string[];
    direct: boolean;
    pmids: string[];
  }[];
}

export interface CausalParadox {
  paradox_type: 'activates_opposite' | 'inhibits_concordant';
  from: string;
  to: string;
  from_id: string;
  to_id: string;
  polarity: CausalPolarity;
  effects: [string, string];
  cancer_cells: [string | null, string | null];
  context_match: 'both_non_cancer' | 'both_cancer' | 'mixed' | 'incomplete';
  direct: boolean;
  mechanisms: string[];
  residues: string[];
  pmids: string[];
  in_biogrid: boolean;
}

export interface DiseaseMatrixGene {
  id: string;
  symbol: string;
  entrez: string;
  genetic_score: number | null;
  clinical_score: number | null;
  cellage_effect: string | null;
  is_essential: boolean | null;
  max_clinical_stage: string | null;
  top_drugs: string[];
}

export interface DiseaseMatrixCell {
  process_id: string;
  disease_id: string;
  total_genes: number;
  genetic_genes: number;
  clinical_genes: number;
  genes: DiseaseMatrixGene[];
}

export interface PleiotropicDiseaseGene {
  id: string;
  symbol: string;
  entrez: string;
  disease_count: number;
  genetic_disease_count: number;
  clinical_disease_count: number;
  diseases: AgeDiseaseHit[];
  cellage_effect: string | null;
  is_essential: boolean | null;
  max_clinical_stage: string | null;
  processes: string[];
}

export interface CrosstalkAnalysis {
  processes: CrossSourceProcess[];
  ageDiseases: AgeDiseaseMeta[];
  cellMap: Map<string, MatrixCell>;
  diseaseCellMap: Map<string, DiseaseMatrixCell>;
  pleiotropicDiseaseGenes: PleiotropicDiseaseGene[];
  feedbackLoops: GlobalFeedbackLoop[];
  paradoxes: CausalParadox[];
}

function edgeSign(p: CausalPolarity) {
  if (p === 'activates') return 1;
  if (p === 'inhibits') return -1;
  return 0;
}

function contextMatch(a: string | null, b: string | null): CausalParadox['context_match'] {
  if (a === 'No' && b === 'No') return 'both_non_cancer';
  if (a === 'Yes' && b === 'Yes') return 'both_cancer';
  if ((a === 'Yes' || a === 'No' || a === 'Mixed') && (b === 'Yes' || b === 'No' || b === 'Mixed')) return 'mixed';
  return 'incomplete';
}

export function computeCrosstalkAnalysis(cross: CrossSourceIndex): CrosstalkAnalysis {
  const byId = new Map(Object.values(cross.gene_profiles).map(p => [p.id, p]));
  const processes = cross.processes;
  const cellMap = new Map<string, MatrixCell>();

  for (const pa of processes) {
    for (const pb of processes) {
      cellMap.set(`${pa.id}|${pb.id}`, {
        from_process: pa.id,
        to_process: pb.id,
        activates: 0,
        inhibits: 0,
        mixed: 0,
        unknown: 0,
        causal_total: 0,
        physical_bridges: 0,
        causal_edges: [],
        bridge_pairs: [],
      });
    }
  }

  const allCausal = cross.causal_interactions ?? [];
  for (const edge of allCausal) {
    const pa = new Set(byId.get(edge.from_id)?.processes ?? []);
    const pb = new Set(byId.get(edge.to_id)?.processes ?? []);
    if (!pa.size || !pb.size) continue;
    for (const src of pa) {
      for (const dst of pb) {
        if (src !== dst && (!pa.has(dst) || !pb.has(src))) {
          const cell = cellMap.get(`${src}|${dst}`);
          if (cell) {
            cell.causal_total += 1;
            cell[edge.polarity] += 1;
            cell.causal_edges.push(edge);
          }
        }
      }
    }
  }

  for (const bridge of cross.process_bridges) {
    for (const src of bridge.processes[0]) {
      for (const dst of bridge.processes[1]) {
        if (src !== dst) {
          const fwd = cellMap.get(`${src}|${dst}`);
          const rev = cellMap.get(`${dst}|${src}`);
          if (fwd) { fwd.physical_bridges += 1; fwd.bridge_pairs.push(bridge); }
          if (rev) { rev.physical_bridges += 1; rev.bridge_pairs.push(bridge); }
        }
      }
    }
  }

  // Global 2-node and 3-node signed causal feedback loops
  const adj = new Map<string, CausalInteraction[]>();
  for (const e of allCausal) {
    let list = adj.get(e.from_id);
    if (!list) { list = []; adj.set(e.from_id, list); }
    list.push(e);
  }
  const toStep = (e: CausalInteraction) => ({
    from: e.from,
    to: e.to,
    polarity: e.polarity,
    mechanisms: e.mechanisms,
    residues: e.residues,
    direct: e.direct,
    pmids: e.pmids.slice(0, 2),
  });

  const feedbackLoops: GlobalFeedbackLoop[] = [];
  const seen2 = new Set<string>();
  const seen3 = new Set<string>();

  for (const e1 of allCausal) {
    const a = e1.from_id, b = e1.to_id;
    for (const e2 of adj.get(b) ?? []) {
      const c = e2.to_id;
      if (c === a) {
        const key2 = a < b ? `${a}|${b}` : `${b}|${a}`;
        if (!seen2.has(key2)) {
          seen2.add(key2);
          const prod = edgeSign(e1.polarity) * edgeSign(e2.polarity);
          const pa = byId.get(a)?.processes ?? [];
          const pb = byId.get(b)?.processes ?? [];
          const procs = [...new Set([...pa, ...pb])].sort();
          const crossProc = pa.length > 0 && pb.length > 0 && pa.join(',') !== pb.join(',');
          feedbackLoops.push({
            length: 2,
            loop_type: prod < 0 ? 'negative' : prod > 0 ? 'positive' : 'ambiguous',
            nodes: [e1.from, e1.to, e2.to],
            cross_process: crossProc,
            processes: procs,
            direct_all: e1.direct && e2.direct,
            steps: [toStep(e1), toStep(e2)],
          });
        }
      } else if (c !== b) {
        for (const e3 of adj.get(c) ?? []) {
          if (e3.to_id === a) {
            const cyc = [a, b, c];
            const minIdx = cyc[0] <= cyc[1] && cyc[0] <= cyc[2] ? 0 : cyc[1] <= cyc[2] ? 1 : 2;
            const key3 = [...cyc.slice(minIdx), ...cyc.slice(0, minIdx)].join('|');
            if (!seen3.has(key3)) {
              seen3.add(key3);
              const prod = edgeSign(e1.polarity) * edgeSign(e2.polarity) * edgeSign(e3.polarity);
              const pa = byId.get(a)?.processes ?? [];
              const pb = byId.get(b)?.processes ?? [];
              const pc = byId.get(c)?.processes ?? [];
              const procs = [...new Set([...pa, ...pb, ...pc])].sort();
              const nonEmpty = [pa, pb, pc].filter(p => p.length > 0).map(p => p.join(','));
              const crossProc = nonEmpty.length >= 2 && new Set(nonEmpty).size > 1;
              feedbackLoops.push({
                length: 3,
                loop_type: prod < 0 ? 'negative' : prod > 0 ? 'positive' : 'ambiguous',
                nodes: [e1.from, e1.to, e2.to, e3.to],
                cross_process: crossProc,
                processes: procs,
                direct_all: e1.direct && e2.direct && e3.direct,
                steps: [toStep(e1), toStep(e2), toStep(e3)],
              });
            }
          }
        }
      }
    }
  }
  feedbackLoops.sort((x, y) =>
    x.length - y.length
    || Number(!x.direct_all) - Number(!y.direct_all)
    || Number(x.loop_type !== 'negative') - Number(y.loop_type !== 'negative')
    || Number(!x.cross_process) - Number(!y.cross_process)
    || x.nodes.join('>').localeCompare(y.nodes.join('>')),
  );

  // Causal-vs-Senescence paradoxes
  const paradoxes: CausalParadox[] = [];
  for (const edge of allCausal) {
    const [ea, eb] = edge.senescence_effects;
    if ((ea !== 'Induces' && ea !== 'Inhibits') || (eb !== 'Induces' && eb !== 'Inhibits')) continue;
    let ptype: CausalParadox['paradox_type'] | undefined;
    if (edge.polarity === 'activates' && ea !== eb) ptype = 'activates_opposite';
    else if (edge.polarity === 'inhibits' && ea === eb) ptype = 'inhibits_concordant';
    if (!ptype) continue;
    const ca = byId.get(edge.from_id)?.cellage_cancer ?? null;
    const cb = byId.get(edge.to_id)?.cellage_cancer ?? null;
    paradoxes.push({
      paradox_type: ptype,
      from: edge.from,
      to: edge.to,
      from_id: edge.from_id,
      to_id: edge.to_id,
      polarity: edge.polarity,
      effects: [ea, eb],
      cancer_cells: [ca, cb],
      context_match: contextMatch(ca, cb),
      direct: edge.direct,
      mechanisms: edge.mechanisms,
      residues: edge.residues,
      pmids: edge.pmids,
      in_biogrid: edge.in_biogrid,
    });
  }
  paradoxes.sort((x, y) =>
    Number(x.context_match !== 'both_non_cancer' && x.context_match !== 'both_cancer')
      - Number(y.context_match !== 'both_non_cancer' && y.context_match !== 'both_cancer')
    || Number(!x.direct) - Number(!y.direct)
    || y.pmids.length - x.pmids.length
    || x.from.localeCompare(y.from)
    || x.to.localeCompare(y.to),
  );

  // 14 Hallmarks x 12 Age-Related Diseases Matrix & Pleiotropic Targets
  const ageDiseases = cross.age_diseases ?? [];
  const diseaseCellMap = new Map<string, DiseaseMatrixCell>();
  for (const proc of processes) {
    for (const dis of ageDiseases) {
      diseaseCellMap.set(`${proc.id}|${dis.id}`, {
        process_id: proc.id,
        disease_id: dis.id,
        total_genes: 0,
        genetic_genes: 0,
        clinical_genes: 0,
        genes: [],
      });
    }
  }
  const pleiotropicDiseaseGenes: PleiotropicDiseaseGene[] = [];
  for (const [entrez, prof] of Object.entries(cross.gene_profiles) as [string, GeneProfile][]) {
    const dlist = prof.age_diseases ?? [];
    if (!dlist.length) continue;
    if (dlist.length >= 3) {
      pleiotropicDiseaseGenes.push({
        id: prof.id,
        symbol: prof.symbol,
        entrez,
        disease_count: dlist.length,
        genetic_disease_count: dlist.filter(d => d.g !== null).length,
        clinical_disease_count: dlist.filter(d => d.c !== null).length,
        diseases: dlist,
        cellage_effect: prof.cellage_effect,
        is_essential: prof.clinical?.is_essential ?? null,
        max_clinical_stage: prof.clinical?.max_clinical_stage ?? null,
        processes: prof.processes,
      });
    }
    for (const pid of prof.processes) {
      for (const d of dlist) {
        const cell = diseaseCellMap.get(`${pid}|${d.id}`);
        if (!cell) continue;
        cell.total_genes += 1;
        if (d.g !== null) cell.genetic_genes += 1;
        if (d.c !== null) cell.clinical_genes += 1;
        cell.genes.push({
          id: prof.id,
          symbol: prof.symbol,
          entrez,
          genetic_score: d.g,
          clinical_score: d.c,
          cellage_effect: prof.cellage_effect,
          is_essential: prof.clinical?.is_essential ?? null,
          max_clinical_stage: prof.clinical?.max_clinical_stage ?? null,
          top_drugs: (prof.clinical?.top_drugs ?? []).slice(0, 2).map(x => x.name),
        });
      }
    }
  }
  for (const cell of diseaseCellMap.values()) {
    cell.genes.sort((a, b) =>
      Math.max(b.clinical_score ?? 0, b.genetic_score ?? 0) - Math.max(a.clinical_score ?? 0, a.genetic_score ?? 0)
      || a.symbol.localeCompare(b.symbol),
    );
  }
  pleiotropicDiseaseGenes.sort((a, b) =>
    b.disease_count - a.disease_count
    || b.clinical_disease_count - a.clinical_disease_count
    || b.genetic_disease_count - a.genetic_disease_count
    || a.symbol.localeCompare(b.symbol),
  );

  return { processes, ageDiseases, cellMap, diseaseCellMap, pleiotropicDiseaseGenes, feedbackLoops, paradoxes };
}
