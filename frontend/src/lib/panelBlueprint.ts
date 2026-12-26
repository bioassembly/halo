/**
 * Multiplexed Aging Rejuvenation Panel Builder & Genomic Safety Auditor.
 * Computes AAV payload budgets, 6-tissue somatic clonal collision checks,
 * CRISPRi SASP rebound audits, closed feedback-loop flags, HPA single-cell
 * toxicity baselines, and ready-to-order epigenetic sgRNA oligo sheets.
 */
import type { CrossSourceIndex, EpigeneticGuideDesign, GeneDnaLocus, GeneProfile } from './api';

export interface PanelAuditResult {
  genes: GeneProfile[];
  totalCdsBp: number;
  deliveryVerdict: 'single_aav_coding' | 'dual_aav_or_mrna' | 'multiplex_sgrna_aav';
  deliverySummary: string;
  coveredOrgans: string[];
  somaticCollisionGenes: string[];
  cancerDriverGenes: string[];
  essentialGenes: string[];
  lowLoeufGenes: string[];
  saspInducerGenes: string[];
  saspSuppressorGenes: string[];
  closedLoopGenes: string[];
  plateletRiskGenes: { symbol: string; ncpm: number }[];
  sharedRegulatorTfs: { tf: string; haloSym: string; genes: string[]; role: string }[];
  organSpecificEnhancers: { symbol: string; organs: string[]; count: number }[];
  essentialBystanderGenes: string[];
  safetyGrade: 'clean' | 'caution' | 'high_risk';
  epiGuides: { symbol: string; guide: EpigeneticGuideDesign }[];
}

export function auditGenomicPanel(
  symbols: string[],
  cross: CrossSourceIndex,
  loci: Record<string, GeneDnaLocus> | null,
): PanelAuditResult {
  const profBySym = new Map<string, GeneProfile>();
  for (const p of Object.values(cross.gene_profiles)) {
    profBySym.set(p.symbol, p);
  }
  const genes = symbols.map((s) => profBySym.get(s)).filter((g): g is GeneProfile => Boolean(g));
  const totalCdsBp = genes.reduce((acc, g) => acc + (g.dna_arch?.cds_bp ?? 0), 0);

  let deliveryVerdict: PanelAuditResult['deliveryVerdict'] = 'multiplex_sgrna_aav';
  let deliverySummary =
    `Total coding size ${totalCdsBp.toLocaleString('en-US')} bp. Best delivered as multiplexed sgRNA array (U6/H1/7SK cassettes) with dCas9-KRAB, CRISPRa, or CRISPRoff via LNP-mRNA or split-intein AAV.`;
  if (totalCdsBp > 0 && totalCdsBp <= 3300) {
    deliveryVerdict = 'single_aav_coding';
    deliverySummary = `Total coding size ${totalCdsBp.toLocaleString('en-US')} bp fits inside a single AAV overexpression payload (<=3.3 kb), or as multiplexed epigenetic sgRNAs.`;
  } else if (totalCdsBp > 3300 && totalCdsBp <= 6600) {
    deliveryVerdict = 'dual_aav_or_mrna';
    deliverySummary = `Total coding size ${totalCdsBp.toLocaleString('en-US')} bp fits dual-AAV trans-splicing or LNP-mRNA, and fits easily as a single-AAV multiplexed sgRNA array.`;
  }

  const organSet = new Set<string>();
  const somaticCollisionGenes: string[] = [];
  const cancerDriverGenes: string[] = [];
  const essentialGenes: string[] = [];
  const lowLoeufGenes: string[] = [];
  const saspInducerGenes: string[] = [];
  const saspSuppressorGenes: string[] = [];
  const closedLoopGenes: string[] = [];
  const plateletRiskGenes: { symbol: string; ncpm: number }[] = [];
  const epiGuides: { symbol: string; guide: EpigeneticGuideDesign }[] = [];
  const tfGeneMap = new Map<string, { tf: string; haloSym: string; role: string; genes: Set<string> }>();
  const organSpecificEnhancers: { symbol: string; organs: string[]; count: number }[] = [];
  const essentialBystanderSet = new Set<string>();

  for (const g of genes) {
    for (const o of g.sc_organs ?? []) organSet.add(o);
    if ((g.pan_tissue_somatic?.length ?? 0) > 0) somaticCollisionGenes.push(g.symbol);
    if (g.genomic_regime?.is_cancer_driver) cancerDriverGenes.push(g.symbol);
    if (g.clinical?.is_essential) essentialGenes.push(g.symbol);
    if (g.clinical?.gnomad_loeuf != null && g.clinical.gnomad_loeuf < 0.35) lowLoeufGenes.push(g.symbol);
    const sasp = g.perturbseq?.senmayo_net_suppression;
    if (sasp != null && sasp < 0) saspInducerGenes.push(g.symbol);
    if (sasp != null && sasp > 0) saspSuppressorGenes.push(g.symbol);
    if (g.genomic_regime?.in_closed_loop) closedLoopGenes.push(g.symbol);

    // Check platelet peak from HPA single-cell expression
    const plNcpm = g.single_cell?.cells?.platelets ?? 0;
    if (plNcpm >= 100) {
      plateletRiskGenes.push({ symbol: g.symbol, ncpm: Math.round(plNcpm * 10) / 10 });
    }

    const loc = loci?.[g.symbol];
    for (const eg of loc?.epigenetic_guides ?? []) {
      epiGuides.push({ symbol: g.symbol, guide: eg });
    }
    for (const mh of loc?.tf_motifs ?? []) {
      const key = mh.tf.split('(')[0].trim().toUpperCase();
      if (!key) continue;
      let rec = tfGeneMap.get(key);
      if (!rec) {
        rec = { tf: key, haloSym: mh.halo_sym, role: mh.role, genes: new Set<string>() };
        tfGeneMap.set(key, rec);
      }
      rec.genes.add(g.symbol);
    }
    const cleanOrgans = new Set<string>();
    let cleanCount = 0;
    for (const enh of loc?.enhancer_links_3d ?? []) {
      if (enh.spec === 'organ_specific_clean') {
        cleanCount += 1;
        for (const o of enh.organs) cleanOrgans.add(o);
      }
      for (const eb of enh.byst_ess) essentialBystanderSet.add(eb);
    }
    if (cleanCount > 0) {
      organSpecificEnhancers.push({
        symbol: g.symbol,
        organs: [...cleanOrgans].sort(),
        count: cleanCount,
      });
    }
  }

  const sharedRegulatorTfs = [...tfGeneMap.values()]
    .map((r) => ({ tf: r.tf, haloSym: r.haloSym, role: r.role, genes: [...r.genes].sort() }))
    .sort((a, b) => b.genes.length - a.genes.length || a.tf.localeCompare(b.tf))
    .slice(0, 6);

  const hasHardRisk = somaticCollisionGenes.length > 0 || cancerDriverGenes.length > 0 || essentialGenes.length > 0;
  const hasCaution = lowLoeufGenes.length > 0 || saspInducerGenes.length > 0 || closedLoopGenes.length > 0 || plateletRiskGenes.length > 0;
  const safetyGrade: PanelAuditResult['safetyGrade'] = hasHardRisk ? 'high_risk' : hasCaution ? 'caution' : 'clean';

  return {
    genes,
    totalCdsBp,
    deliveryVerdict,
    deliverySummary,
    coveredOrgans: [...organSet].sort(),
    somaticCollisionGenes,
    cancerDriverGenes,
    essentialGenes,
    lowLoeufGenes,
    saspInducerGenes,
    saspSuppressorGenes,
    closedLoopGenes,
    plateletRiskGenes,
    sharedRegulatorTfs,
    organSpecificEnhancers,
    essentialBystanderGenes: [...essentialBystanderSet].sort(),
    safetyGrade,
    epiGuides,
  };
}

export function panelOligosToTsv(audit: PanelAuditResult): string {
  const header = [
    'gene', 'target_id', 'target_kind', 'element_class', 'modality', 'pam_class',
    'strand', 'spacer_20nt', 'pam', 'dist_bp', 'gc_pct', 'score', 'oligo_bsmbi_fwd', 'oligo_bsmbi_rev',
  ];
  const rows = audit.epiGuides.map(({ symbol, guide }) => [
    symbol, guide.target_id, guide.target_kind, guide.element_class, guide.modality, guide.pam_class,
    guide.strand, guide.spacer, guide.pam, guide.dist_bp, guide.gc, guide.score, guide.oligo_fwd, guide.oligo_rev,
  ]);
  return [header, ...rows].map((r) => r.join('\t')).join('\n') + '\n';
}

const HUMAN_GLY_TRNA = 'AACAAAGCACCAGTGGTCTAGTGGTAGAATAGTACCCTGCCACGGTACAGACCCGGGTTCGATTCCCGGCTGGTGCA';
const SPCAS9_SCAFFOLD = 'GTTTAAGAGCTATGCTGGAAACAGCATAGCAAGTTTAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC';

export function panelMultiplexArrayFasta(audit: PanelAuditResult): { fasta: string; cassetteBp: number; guideCount: number } {
  // Select the single top-scoring sequence-verified epigenetic/enhancer guide per gene in the panel
  const bestByGene = new Map<string, { symbol: string; guide: EpigeneticGuideDesign }>();
  for (const item of audit.epiGuides) {
    const prev = bestByGene.get(item.symbol);
    if (!prev || item.guide.score > prev.guide.score) {
      bestByGene.set(item.symbol, item);
    }
  }
  const chosen = audit.genes
    .map((g) => bestByGene.get(g.symbol))
    .filter((x): x is { symbol: string; guide: EpigeneticGuideDesign } => Boolean(x));

  if (chosen.length === 0) {
    return { fasta: '', cassetteBp: 0, guideCount: 0 };
  }

  // Standard Pol III U6 polycistronic Gly-tRNA-sgRNA array (Xie et al., PNAS 2015)
  const units = chosen.map(({ guide }) => `${HUMAN_GLY_TRNA}${guide.spacer}${SPCAS9_SCAFFOLD}`);
  const fullSeq = `${units.join('')}TTTTTTT`;
  const wrapped = fullSeq.match(/.{1,80}/g)?.join('\n') ?? fullSeq;
  const labels = chosen.map((c) => `${c.symbol}:${c.guide.target_id}`).join(',');
  const header = `>HALO_multiplex_tRNA_sgRNA_array|n=${chosen.length}|bp=${fullSeq.length}|targets=${labels}`;
  return {
    fasta: `${header}\n${wrapped}\n`,
    cassetteBp: fullSeq.length,
    guideCount: chosen.length,
  };
}

export function panelBlueprintMarkdown(audit: PanelAuditResult): string {
  const syms = audit.genes.map((g) => g.symbol).join(', ');
  const lines = [
    `# HALO Multiplexed Aging Genomic Panel Blueprint`,
    ``,
    `- **Selected genes (${audit.genes.length}):** ${syms}`,
    `- **Safety assessment:** ${audit.safetyGrade.toUpperCase()}`,
    `- **Single-cell organ coverage (${audit.coveredOrgans.length}/6):** ${audit.coveredOrgans.join(', ') || 'None'}`,
    `- **Delivery capacity:** ${audit.deliverySummary}`,
    `- **Normal-tissue somatic driver collisions:** ${audit.somaticCollisionGenes.join(', ') || 'None (0)'}`,
    `- **Essential / cancer-driver flags:** ${[...new Set([...audit.essentialGenes, ...audit.cancerDriverGenes])].join(', ') || 'None (0)'}`,
    `- **CRISPRi SASP rebound triggers:** ${audit.saspInducerGenes.join(', ') || 'None (0)'}`,
    `- **CRISPRi SASP suppressors included:** ${audit.saspSuppressorGenes.join(', ') || 'None'}`,
    `- **Closed causal feedback loops:** ${audit.closedLoopGenes.join(', ') || 'None (0)'}`,
    `- **High platelet baseline (>=100 nCPM):** ${audit.plateletRiskGenes.map((x) => `${x.symbol} (${x.ncpm} nCPM)`).join(', ') || 'None'}`,
    `- **Shared aging TF regulators (JASPAR 2024):** ${audit.sharedRegulatorTfs.map((x) => `${x.tf} (${x.genes.length}/${audit.genes.length})`).join(', ') || 'None mapped'}`,
    `- **3D organ-specific enhancers (ENCODE4 rE2G):** ${audit.organSpecificEnhancers.map((x) => `${x.symbol} (${x.organs.join(', ')})`).join('; ') || 'None mapped'}`,
    ``,
    `## Sequence-Verified GRCh38 Epigenetic & Cis-Regulatory Guides (${audit.epiGuides.length})`,
    ``,
    `| Gene | Target | Modality | Spacer (20 nt) | PAM | Score | BsmBI Forward Oligo (5'->3') |`,
    `| :--- | :--- | :--- | :--- | :--- | ---: | :--- |`,
    ...audit.epiGuides.slice(0, 40).map(
      ({ symbol, guide }) =>
        `| ${symbol} | ${guide.target_id} (${guide.element_class}) | ${guide.modality} | \`${guide.spacer}\` | \`${guide.pam}\` | ${guide.score} | \`${guide.oligo_fwd}\` |`,
    ),
    ``,
    `Generated locally by HALO (https://bioassembly.github.io/halo/).`,
  ];
  return lines.join('\n') + '\n';
}
