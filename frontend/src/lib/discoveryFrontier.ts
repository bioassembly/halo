import type { CrossSourceIndex, GeneProfile } from './api';
import { computeTargetStressTest } from './stressTest';

export const EVIDENCE_LINE_LABELS: Record<string, string> = {
  SMR_MR: 'Causal SMR/MR (Timmers 2020)',
  UKB_pQTL: 'UKB-PPP cis-pQTL (Sun 2023)',
  SWISS100_youth: 'Centenarian youth-preserved (SWISS100)',
  SenePy_univ: 'Universal in-vivo senescence (SenePy 2025)',
  Basisty_core_SASP: 'Core secreted SASP protein (Basisty 2020)',
  Wang2026_clock: 'Multi-ancestry organ clock (Wang 2026)',
  Codd2021_LTL: 'Causal telomere locus (Codd 2021)',
  Li2025_immune: 'Multi-lineage immune clock (Li 2025)',
  Kedlian2024_MuSC: 'MuSC stem-cell aging (Kedlian 2024)',
  Shen2024_60: 'Age ~60 wave crest (Shen 2024)',
  SEAAD_brain: 'Vulnerable aged-brain neurons (SEA-AD 2024)',
  PanOrgan_SC: 'Pan-organ single-cell aging (4+ of 6 human organs)',
};

export interface FrontierTargetItem {
  id: string;
  symbol: string;
  track: 'repurpose_ready' | 'novel_frontier';
  indication_scope: string;
  max_clinical_stage: string | null;
  clinical_drug_count: number;
  top_drugs: { name: string; stage: string | null }[];
  hq_probes: string[];
  verdict: 'ready' | 'caution' | 'high_risk';
  risk_counts: { pass: number; caution: number; fail: number; unknown: number };
  evidence_count: number;
  evidence_lines: string[];
  evidence_labels: string[];
  recommended_modality: string;
  structural_class: string | null;
  mean_plddt: number | null;
  pdb_count: number;
  pd_biomarkers: string[];
  processes: string[];
  process_ids: string[];
  sc_organ_count: number;
  sc_organs: string[];
}

export interface HallmarkGapItem {
  id: string;
  name: string;
  total_genes: number;
  repurpose_ready: number;
  novel_frontier: number;
  novel_drug_needed: boolean;
}

export interface DiscoveryFrontierResult {
  parameters: {
    track: 'all' | 'repurpose' | 'novel';
    max_fails: number;
    min_lines: number;
    limit: number;
  };
  evidence_line_catalog: Record<string, string>;
  summary: {
    repurpose_total: number;
    novel_total: number;
    hallmarks_needing_novel_drugs: number;
    total_hallmarks: number;
  };
  repurpose_ready: FrontierTargetItem[];
  novel_frontier: FrontierTargetItem[];
  hallmark_gap_map: HallmarkGapItem[];
  markdown: string;
}

function evidenceLinesForProfile(prof: GeneProfile): string[] {
  const lines: string[] = [];
  if (prof.causal_genetics?.tier === 'causal_mr') lines.push('SMR_MR');
  if (prof.ukb_pqtl?.has_cis_pqtl) lines.push('UKB_pQTL');
  if (prof.centenarian_proteome?.centenarian_class === 'youth_preserved') lines.push('SWISS100_youth');
  if (prof.senepy?.universal_human) lines.push('SenePy_univ');
  if (prof.sasp_secretome?.core_sasp_3inducers) lines.push('Basisty_core_SASP');
  if (prof.multi_ancestry_clock?.in_organ_clock) lines.push('Wang2026_clock');
  if (prof.telomere_genetics?.causal_prioritized) lines.push('Codd2021_LTL');
  if ((prof.sc_immune_clock?.lineage_count ?? 0) >= 2) lines.push('Li2025_immune');
  if (prof.muscle_sc?.musc_direction) lines.push('Kedlian2024_MuSC');
  if (prof.aging_wave?.crest_60) lines.push('Shen2024_60');
  const bs = prof.brain_seaad;
  if (bs && ((bs.max_abs_enrichment ?? 0) >= 2.0 || (bs.pathology_modules?.length ?? 0) > 0)) {
    lines.push('SEAAD_brain');
  }
  if ((prof.sc_organ_count ?? 0) >= 4) lines.push('PanOrgan_SC');
  return lines;
}

function recommendedModality(prof: GeneProfile): string {
  const clin = prof.clinical;
  const st = prof.structure;
  const sasp = prof.sasp_secretome;
  const extracellular = Boolean(
    clin?.is_secreted
    || clin?.is_membrane
    || clin?.ab_tractable
    || (sasp?.n_up_conditions ?? 0) > 0,
  );
  const smOk = Boolean(
    clin?.sm_tractable
    || st?.protein_class === 'kinase'
    || st?.protein_class === 'enzyme'
    || st?.protein_class === 'receptor_channel',
  );
  if (extracellular) return smOk ? 'Small molecule or antibody' : 'Antibody / biologic';
  if (smOk) return 'Small molecule';
  if (clin?.protac_tractable) return 'PROTAC / molecular glue degrader';
  return 'Genetic / RNA therapeutic (siRNA/ASO)';
}

function pdBiomarkers(prof: GeneProfile): string[] {
  const out: string[] = [];
  const pb = prof.plasma_biomarker;
  if (pb && (pb.direction === 'increases' || pb.direction === 'decreases')) {
    const org = pb.organ_clock ? ` (${pb.organ_clock})` : '';
    out.push(`Plasma ${pb.direction}${org}`);
  }
  const mac = prof.multi_ancestry_clock;
  if (mac?.in_organ_clock && mac.clock_organs.length) {
    out.push(`Wang 2026 ${mac.clock_organs.join(', ')} clock`);
  }
  const sasp = prof.sasp_secretome;
  if (sasp?.core_sasp_3inducers) out.push('Core secreted SASP protein');
  else if (sasp?.exosome_up) out.push('Exosome SASP cargo');
  if (prof.ukb_pqtl?.has_cis_pqtl && prof.ukb_pqtl.cis_pqtl_rsid) {
    out.push(`UKB cis-pQTL ${prof.ukb_pqtl.cis_pqtl_rsid}`);
  }
  if ((prof.epigenetic_methylation?.mortality_cpgs ?? 0) > 0) {
    out.push(`${prof.epigenetic_methylation!.mortality_cpgs} mortality DNAm CpG(s)`);
  }
  return out;
}

export function computeDiscoveryFrontier(
  data: CrossSourceIndex,
  options: {
    track?: 'all' | 'repurpose' | 'novel';
    maxFails?: number;
    minLines?: number;
    limit?: number;
  } = {},
): DiscoveryFrontierResult {
  const normTrack = options.track ?? 'all';
  const mf = Math.max(0, Math.min(10, Math.trunc(options.maxFails ?? 0)));
  const ml = Math.max(1, Math.min(12, Math.trunc(options.minLines ?? 3)));
  const lim = Math.max(1, Math.min(200, Math.trunc(options.limit ?? 30)));

  const procNames = new Map((data.processes ?? []).map(p => [p.id, p.name]));
  const repurposeAll: FrontierTargetItem[] = [];
  const novelAll: FrontierTargetItem[] = [];
  const hallmarkTrack1 = new Map<string, number>();
  const hallmarkTrack2 = new Map<string, number>();
  const hallmarkTotal = new Map<string, number>();

  for (const prof of Object.values(data.gene_profiles)) {
    for (const pid of prof.processes ?? []) {
      hallmarkTotal.set(pid, (hallmarkTotal.get(pid) ?? 0) + 1);
    }

    const ev = evidenceLinesForProfile(prof);
    if (ev.length < ml) continue;

    const clin = prof.clinical;
    const scope = clin?.indication_scope;
    const isNonOnc = scope === 'non_oncology_approved' || scope === 'non_oncology_clinical';
    const isNovelEligible = !isNonOnc
      && clin?.is_essential === false
      && !clin?.is_cancer_driver
      && (clin?.safety_liability_count ?? 0) === 0;
    if (!isNonOnc && !isNovelEligible) continue;

    const rc = computeTargetStressTest(data, prof.symbol, 'inhibit');
    if ('error' in rc) continue;
    if (rc.counts.fail > mf) continue;

    const st = prof.structure;
    const item: FrontierTargetItem = {
      id: prof.id,
      symbol: prof.symbol,
      track: isNonOnc ? 'repurpose_ready' : 'novel_frontier',
      indication_scope: scope ?? 'preclinical',
      max_clinical_stage: clin?.max_clinical_stage ?? null,
      clinical_drug_count: clin?.clinical_drug_count ?? 0,
      top_drugs: (clin?.top_drugs ?? []).slice(0, 4).map(d => ({ name: d.name, stage: d.stage ?? null })),
      hq_probes: (clin?.hq_probes ?? []).slice(0, 3),
      verdict: rc.verdict,
      risk_counts: rc.counts,
      evidence_count: ev.length,
      evidence_lines: ev,
      evidence_labels: ev.map(k => EVIDENCE_LINE_LABELS[k] ?? k),
      recommended_modality: recommendedModality(prof),
      structural_class: st?.structural_class ?? null,
      mean_plddt: st?.mean_plddt ?? null,
      pdb_count: st?.pdb_count ?? 0,
      pd_biomarkers: pdBiomarkers(prof),
      processes: (prof.processes ?? []).map(pid => procNames.get(pid) ?? pid),
      process_ids: [...(prof.processes ?? [])],
      sc_organ_count: prof.sc_organ_count ?? 0,
      sc_organs: [...(prof.sc_organs ?? [])],
    };

    if (isNonOnc) {
      repurposeAll.push(item);
      for (const pid of prof.processes ?? []) {
        hallmarkTrack1.set(pid, (hallmarkTrack1.get(pid) ?? 0) + 1);
      }
    } else {
      novelAll.push(item);
      for (const pid of prof.processes ?? []) {
        hallmarkTrack2.set(pid, (hallmarkTrack2.get(pid) ?? 0) + 1);
      }
    }
  }

  repurposeAll.sort((a, b) =>
    (b.evidence_count - a.evidence_count)
    || (a.risk_counts.fail - b.risk_counts.fail)
    || ((a.verdict !== 'ready' ? 1 : 0) - (b.verdict !== 'ready' ? 1 : 0))
    || a.symbol.localeCompare(b.symbol, 'en'));

  novelAll.sort((a, b) =>
    (b.evidence_count - a.evidence_count)
    || ((a.verdict !== 'ready' ? 1 : 0) - (b.verdict !== 'ready' ? 1 : 0))
    || ((a.structural_class !== 'well_ordered' ? 1 : 0) - (b.structural_class !== 'well_ordered' ? 1 : 0))
    || a.symbol.localeCompare(b.symbol, 'en'));

  const hallmarkGapMap: HallmarkGapItem[] = (data.processes ?? []).map(p => {
    const r1 = hallmarkTrack1.get(p.id) ?? 0;
    const r2 = hallmarkTrack2.get(p.id) ?? 0;
    return {
      id: p.id,
      name: p.name,
      total_genes: hallmarkTotal.get(p.id) ?? 0,
      repurpose_ready: r1,
      novel_frontier: r2,
      novel_drug_needed: r1 === 0,
    };
  }).sort((a, b) =>
    ((a.novel_drug_needed ? 0 : 1) - (b.novel_drug_needed ? 0 : 1))
    || (a.repurpose_ready - b.repurpose_ready)
    || (b.novel_frontier - a.novel_frontier)
    || a.name.localeCompare(b.name, 'en'));

  const res: DiscoveryFrontierResult = {
    parameters: { track: normTrack, max_fails: mf, min_lines: ml, limit: lim },
    evidence_line_catalog: EVIDENCE_LINE_LABELS,
    summary: {
      repurpose_total: repurposeAll.length,
      novel_total: novelAll.length,
      hallmarks_needing_novel_drugs: hallmarkGapMap.filter(h => h.novel_drug_needed).length,
      total_hallmarks: hallmarkGapMap.length,
    },
    repurpose_ready: normTrack === 'novel' ? [] : repurposeAll.slice(0, lim),
    novel_frontier: normTrack === 'repurpose' ? [] : novelAll.slice(0, lim),
    hallmark_gap_map: hallmarkGapMap,
    markdown: '',
  };
  res.markdown = buildDiscoveryFrontierMarkdown(res);
  return res;
}

export function buildDiscoveryFrontierMarkdown(res: DiscoveryFrontierResult): string {
  const { summary: s, parameters: p } = res;
  const lines = [
    '# HALO Human Aging Discovery Frontier Brief',
    '',
    `Thresholds: **>=${p.min_lines} / 12** independent human aging evidence lines, **<=${p.max_fails}** Risk-Check fails (non-essential, zero safety flags, non-cancer-driver for Track 2).`,
    '',
    `- **Track 1 (Ready-to-Trial Human Repurposing):** ${s.repurpose_total} targets`,
    `- **Track 2 (Un-drugged Novel-Drug Frontier):** ${s.novel_total} targets`,
    `- **Aging hallmarks with 0 Track 1 candidates (new drugs needed):** ${s.hallmarks_needing_novel_drugs} / ${s.total_hallmarks}`,
    '',
  ];
  if (res.repurpose_ready.length) {
    lines.push(
      '## Track 1: Ready-to-Trial Repurposing Targets',
      '',
      '| Target | Lines | Risk Check | Scope | Top clinical drugs | PD biomarkers |',
      '|---|---:|---|---|---|---|',
    );
    for (const r of res.repurpose_ready) {
      const drugs = r.top_drugs.slice(0, 3).map(d => d.name).join(', ') || 'n/a';
      const pds = r.pd_biomarkers.slice(0, 2).join('; ') || 'n/a';
      lines.push(
        `| **${r.symbol}** | ${r.evidence_count}/12 | \`${r.verdict}\` (${r.risk_counts.fail}F/${r.risk_counts.caution}C) | \`${r.indication_scope}\` | ${drugs} | ${pds} |`,
      );
    }
    lines.push('');
  }
  if (res.novel_frontier.length) {
    lines.push(
      '## Track 2: Un-drugged Novel-Drug Frontier',
      '',
      '| Target | Lines | Risk Check | Recommended modality | Structure (AlphaFold v6) | PD biomarkers |',
      '|---|---:|---|---|---|---|',
    );
    for (const r of res.novel_frontier) {
      let st = (r.structural_class ?? 'n/a').replaceAll('_', ' ');
      if (r.mean_plddt != null) st += ` (pLDDT ${r.mean_plddt.toFixed(1)})`;
      const pds = r.pd_biomarkers.slice(0, 2).join('; ') || 'n/a';
      lines.push(
        `| **${r.symbol}** | ${r.evidence_count}/12 | \`${r.verdict}\` (${r.risk_counts.fail}F/${r.risk_counts.caution}C) | ${r.recommended_modality} | ${st} | ${pds} |`,
      );
    }
    lines.push('');
  }
  lines.push(
    '## 14-Hallmark Translational Gap Map',
    '',
    '| Aging hallmark | Track 1 (repurpose) | Track 2 (novel frontier) | Gap status |',
    '|---|---:|---:|---|',
  );
  for (const h of res.hallmark_gap_map) {
    lines.push(`| ${h.name} | ${h.repurpose_ready} | ${h.novel_frontier} | ${h.novel_drug_needed ? 'Novel drug needed' : 'Repurposing available'} |`);
  }
  lines.push('');
  return lines.join('\n');
}
