import type { CrossSourceIndex, DrugAgeSummary, ExerciseConcordance, GeneProfile, NiaItpOutcome } from './api';
import { canonicalCompoundKey, lookupDrugBbb, lookupDrugPv, sharedPkGenes } from './enrichment';
import { BALANCE_ORGANS, type BalanceOrganKey } from './organBalance';

const CRITICAL_HPA_CELLS: readonly [string, string][] = [
  ['platelets', 'Platelets'],
  ['cardiomyocytes', 'Cardiomyocytes'],
  ['brain_neurons', 'Brain neurons'],
  ['hepatocytes', 'Hepatocytes'],
];

const DRUG_SYNONYMS: Record<string, string> = {
  sirolimus: 'rapamycin',
  rapamycin: 'sirolimus',
  'acetylsalicylic acid': 'aspirin',
  aspirin: 'acetylsalicylic acid',
};

export interface DrugScorecardTarget {
  gene_id: string;
  symbol: string;
  polarity: string;
  action_type: string;
  is_essential: boolean | null;
  chip_role: string | null;
  aging_wave: string | null;
  centenarian_class: string | null;
  critical_cells: string[];
}

export interface DrugScorecard {
  compound: string;
  compound_key: string;
  chembl_id: string | null;
  catalog_sources: string[];
  is_clinical: boolean;
  max_stage: string | null;
  non_oncology: boolean;
  indication_scope: string;
  targets: DrugScorecardTarget[];
  safety_summary: {
    risk: 'low' | 'moderate' | 'high';
    flags: string[];
    critical_cell_peaks: Record<string, number>;
  };
  pharmacovigilance: {
    chembl_id: string;
    withdrawn: boolean;
    black_box_warning: boolean;
    toxicity_classes: string[];
    warning_summary: string | null;
    faers_total_signals: number;
    top_faers_events: { name: string; llr: number }[];
    pgx_variant_count: number;
    pk_adme_genes: string[];
  } | null;
  bbb_permeability: {
    bbb_class: 'BBB+' | 'BBB-';
    logbb: number | null;
    advisory: string;
  } | null;
  lincs_organs: {
    lincs_name: string;
    organ_scores: Record<BalanceOrganKey, number>;
    reverses_organs: string[];
    aggravates_organs: string[];
    total_organ_net: number;
    senmayo_down: number;
    senmayo_up: number;
    senmayo_net: number;
  } | null;
  exercise_concordance: ExerciseConcordance | null;
  non_human_models: {
    drugage: DrugAgeSummary | null;
    nia_itp: NiaItpOutcome | null;
  };
  highlights: string[];
}

function fmtSigned(n: number): string {
  return n > 0 ? `+${n}` : `${n}`;
}

export function buildDrugScorecard(cross: CrossSourceIndex, rawCompound: string): DrugScorecard | null {
  const raw = rawCompound.trim();
  if (!raw) return null;
  const key = canonicalCompoundKey(raw);
  const alt = DRUG_SYNONYMS[key];
  const rawUp = raw.toUpperCase();
  const profById = new Map<string, GeneProfile>(
    Object.values(cross.gene_profiles).map(p => [p.id, p]),
  );

  const clinMatches = (cross.clinical_drugs ?? []).filter(cd => {
    const ck = canonicalCompoundKey(cd.compound);
    return ck === key || (alt && ck === alt) || (cd.chembl_id || '').toUpperCase() === rawUp;
  });

  const signorMatches = (cross.chemical_modulators ?? []).filter(cm => {
    const ck = canonicalCompoundKey(cm.compound);
    return ck === key || (alt && ck === alt);
  });

  let lincsRec = null;
  for (const [lkey, rec] of Object.entries(cross.lincs_l1000_drugs ?? {})) {
    const allKeys = new Set([
      lkey,
      canonicalCompoundKey(rec.lincs_name),
      canonicalCompoundKey(rec.halo_compound),
      ...(rec.alt_keys ?? []),
    ]);
    if (allKeys.has(key) || (alt && allKeys.has(alt))) {
      lincsRec = rec;
      break;
    }
  }

  let pvRec = lookupDrugPv(cross, raw);
  if (!pvRec && clinMatches.length > 0 && clinMatches[0].chembl_id) {
    const cid = clinMatches[0].chembl_id.toUpperCase();
    pvRec = Object.values(cross.drug_pharmacovigilance ?? {}).find(v => v.chembl_id.toUpperCase() === cid) ?? null;
  }
  if (!pvRec && lincsRec) {
    pvRec = lookupDrugPv(cross, lincsRec.halo_compound) ?? lookupDrugPv(cross, lincsRec.lincs_name);
  }

  let bbbRec = lookupDrugBbb(cross, raw);
  if (!bbbRec && lincsRec) {
    bbbRec = lookupDrugBbb(cross, lincsRec.halo_compound) ?? lookupDrugBbb(cross, lincsRec.lincs_name);
  }

  const itpRec = (cross.nia_itp_outcomes ?? []).find(row => {
    const ik = canonicalCompoundKey(row.compound);
    return ik === key || (alt && ik === alt);
  }) ?? null;

  if (!clinMatches.length && !signorMatches.length && !lincsRec && !pvRec && !bbbRec && !itpRec) {
    return null;
  }

  const displayName = clinMatches[0]?.compound
    ?? lincsRec?.halo_compound
    ?? signorMatches[0]?.compound
    ?? itpRec?.compound
    ?? raw;
  const chemblId = clinMatches[0]?.chembl_id || pvRec?.chembl_id || null;

  const catalogSources: string[] = [];
  if (clinMatches.length) catalogSources.push('clinical');
  if (signorMatches.length) catalogSources.push('signor');
  if (lincsRec) catalogSources.push('lincs_l1000');
  if (pvRec) catalogSources.push('pharmacovigilance');
  if (bbbRec) catalogSources.push('b3db');
  if (itpRec) catalogSources.push('nia_itp_mouse');

  const seenTargets = new Set<string>();
  const rawTargets: { gene_id: string; symbol: string; polarity: string; action_type: string }[] = [];
  let drugage: DrugAgeSummary | null = null;
  let maxStage: string | null = null;
  let nonOncology = false;
  let indicationScope = 'preclinical';

  for (const cd of clinMatches) {
    if (cd.max_stage && !maxStage) maxStage = cd.max_stage;
    if (cd.non_oncology) nonOncology = true;
    if (cd.indication_scope) indicationScope = cd.indication_scope;
    if (cd.drugage && !drugage) drugage = cd.drugage;
    for (const t of cd.targets ?? []) {
      const tk = `${t.gene_id}|${t.polarity}`;
      if (!seenTargets.has(tk)) {
        seenTargets.add(tk);
        rawTargets.push({ gene_id: t.gene_id, symbol: t.symbol, polarity: t.polarity, action_type: t.action_type });
      }
    }
  }
  for (const cm of signorMatches) {
    if (cm.drugage && !drugage) drugage = cm.drugage;
    const tk = `${cm.gene_id}|${cm.polarity}`;
    if (!seenTargets.has(tk)) {
      seenTargets.add(tk);
      rawTargets.push({ gene_id: cm.gene_id, symbol: cm.gene, polarity: cm.polarity, action_type: 'SIGNOR' });
    }
  }
  if (!maxStage) maxStage = lincsRec?.max_stage ?? pvRec?.max_stage ?? null;

  const highFlags: string[] = [];
  const modFlags: string[] = [];
  const peaks: Record<string, number> = {};
  for (const [ck] of CRITICAL_HPA_CELLS) peaks[ck] = 0;

  const targets: DrugScorecardTarget[] = rawTargets.map(t => {
    const prof = profById.get(t.gene_id);
    const critHits: string[] = [];
    if (prof) {
      for (const [ck, clbl] of CRITICAL_HPA_CELLS) {
        const val = Number(prof.single_cell?.cells?.[ck] ?? 0);
        if (val > peaks[ck]) peaks[ck] = val;
        if (val >= 50) {
          const msg = `${clbl} ${Math.round(val)} nCPM (${prof.symbol})`;
          highFlags.push(msg);
          critHits.push(msg);
        } else if (val >= 15) {
          const msg = `${clbl} ${Math.round(val)} nCPM (${prof.symbol})`;
          modFlags.push(msg);
          critHits.push(msg);
        }
      }
      if ((prof.clinical_trials?.safety_stopped ?? 0) > 0) {
        highFlags.push(`Safety-stopped trial (${prof.symbol})`);
      }
      if (t.polarity === 'inhibits' && prof.clinical?.is_essential === true) {
        modFlags.push(`Essential gene (${prof.symbol})`);
      }
      if ((prof.clinical?.safety_liability_count ?? 0) > 0) {
        modFlags.push(`OT safety flag (${prof.symbol})`);
      }
      if ((prof.chip?.somatic_carriers ?? 0) > 0) {
        modFlags.push(`CHIP somatic driver (${prof.symbol}, ${prof.chip!.somatic_carriers.toLocaleString('en-US')} UKB carriers)`);
      }
      return {
        ...t,
        is_essential: prof.clinical?.is_essential ?? null,
        chip_role: prof.chip?.chip_role ?? null,
        aging_wave: prof.aging_wave?.wave_class ?? null,
        centenarian_class: prof.centenarian_proteome?.centenarian_class ?? null,
        critical_cells: critHits,
      };
    }
    return {
      ...t,
      is_essential: null,
      chip_role: null,
      aging_wave: null,
      centenarian_class: null,
      critical_cells: [],
    };
  });

  if (pvRec?.withdrawn) highFlags.unshift('Market withdrawn');
  else if (pvRec?.black_box_warning) modFlags.unshift('FDA black-box warning');

  const flags = [...new Set([...highFlags, ...modFlags])].slice(0, 6);
  const risk: 'low' | 'moderate' | 'high' = highFlags.length > 0 || modFlags.length >= 2
    ? 'high'
    : modFlags.length === 1
      ? 'moderate'
      : 'low';

  const pvSummary = pvRec
    ? {
        chembl_id: pvRec.chembl_id,
        withdrawn: pvRec.withdrawn,
        black_box_warning: pvRec.black_box_warning,
        toxicity_classes: pvRec.toxicity_classes,
        warning_summary: pvRec.warning_summary,
        faers_total_signals: pvRec.faers_total_signals,
        top_faers_events: pvRec.top_faers_events.slice(0, 6),
        pgx_variant_count: pvRec.pgx_variant_count,
        pk_adme_genes: sharedPkGenes(
          { chembl_id: pvRec.chembl_id, withdrawn: false, black_box_warning: false, toxicity_classes: [], faers_total_signals: 0, top_faers_events: [], pgx_variant_count: pvRec.pgx_variant_count, pgx_genes: pvRec.pgx_genes },
          { chembl_id: pvRec.chembl_id, withdrawn: false, black_box_warning: false, toxicity_classes: [], faers_total_signals: 0, top_faers_events: [], pgx_variant_count: pvRec.pgx_variant_count, pgx_genes: pvRec.pgx_genes },
        ).slice(0, 10),
      }
    : null;

  let lincsOrgans: DrugScorecard['lincs_organs'] = null;
  if (lincsRec) {
    const scores = {} as Record<BalanceOrganKey, number>;
    let net = 0;
    for (const o of BALANCE_ORGANS) {
      const v = Number(lincsRec.organ_scores?.[o] ?? 0);
      scores[o] = v;
      net += v;
    }
    lincsOrgans = {
      lincs_name: lincsRec.lincs_name,
      organ_scores: scores,
      reverses_organs: [...lincsRec.reverses_organs],
      aggravates_organs: [...lincsRec.aggravates_organs],
      total_organ_net: net,
      senmayo_down: lincsRec.senmayo_down,
      senmayo_up: lincsRec.senmayo_up,
      senmayo_net: lincsRec.senmayo_net,
    };
  }

  let bbbSummary: DrugScorecard['bbb_permeability'] = null;
  if (bbbRec) {
    const bcls = bbbRec.bbb_class;
    let advisory = bcls === 'BBB+' ? 'BBB+ CNS-penetrant' : 'BBB- peripherally restricted';
    if (lincsOrgans) {
      if (bcls === 'BBB-' && lincsOrgans.reverses_organs.includes('brain')) {
        advisory = 'BBB- brain access barrier: cell-line signature reverses brain aging, but drug does not cross human BBB';
      } else if (bcls === 'BBB-' && lincsOrgans.aggravates_organs.includes('brain')) {
        advisory = 'BBB- CNS-sparing: cell-line signature aggravates brain aging, but peripheral restriction shields CNS';
      } else if (bcls === 'BBB+' && lincsOrgans.aggravates_organs.includes('brain')) {
        advisory = 'BBB+ CNS exposure caution: crosses BBB and aggravates brain aging signature in human cells';
      } else if (bcls === 'BBB+' && lincsOrgans.reverses_organs.includes('brain')) {
        advisory = 'BBB+ CNS-penetrant brain aging reverser';
      }
    }
    bbbSummary = { bbb_class: bcls, logbb: bbbRec.logbb, advisory };
  }

  const exConc = lincsRec?.exercise_concordance ?? null;
  const highlights: string[] = [];
  if (clinMatches.length) {
    highlights.push(`Clinical stage: ${maxStage ?? 'clinical'} (${nonOncology ? 'non-oncology' : indicationScope.replaceAll('_', ' ')})`);
  } else if (maxStage) {
    highlights.push(`Clinical stage: ${maxStage}`);
  }
  if (lincsOrgans) {
    highlights.push(
      `10-organ GTEx x LINCS balance: reverses ${lincsOrgans.reverses_organs.length} (${lincsOrgans.reverses_organs.join(', ') || 'none'}), aggravates ${lincsOrgans.aggravates_organs.length} (${lincsOrgans.aggravates_organs.join(', ') || 'none'}), SenMayo SASP net ${fmtSigned(lincsOrgans.senmayo_net)}`,
    );
  }
  if (exConc) {
    highlights.push(
      `MetaMEx human skeletal muscle (66 trials): ${exConc.flag.replaceAll('_', ' ')} (TR ${fmtSigned(exConc.tr_net)}, IN ${fmtSigned(exConc.in_net)})`,
    );
  }
  if (bbbSummary) highlights.push(`Blood-brain barrier (B3DB): ${bbbSummary.advisory}`);
  if (itpRec) {
    highlights.push(`Non-human NIA ITP mouse lifespan: ${itpRec.verdict.replaceAll('_', ' ')} (${itpRec.sig_increases}/${itpRec.cohorts} cohorts)`);
  }

  return {
    compound: displayName,
    compound_key: canonicalCompoundKey(displayName),
    chembl_id: chemblId,
    catalog_sources: catalogSources,
    is_clinical: clinMatches.length > 0,
    max_stage: maxStage,
    non_oncology: nonOncology,
    indication_scope: indicationScope,
    targets,
    safety_summary: {
      risk,
      flags,
      critical_cell_peaks: Object.fromEntries(Object.entries(peaks).map(([k, v]) => [k, Math.round(v * 10) / 10])),
    },
    pharmacovigilance: pvSummary,
    bbb_permeability: bbbSummary,
    lincs_organs: lincsOrgans,
    exercise_concordance: exConc,
    non_human_models: { drugage, nia_itp: itpRec },
    highlights,
  };
}

export function buildDrugScorecardMarkdown(sc: DrugScorecard): string {
  const lines: string[] = [
    `# HALO Human Translational Drug Dossier: ${sc.compound}`,
    '',
    `- **Clinical stage & scope:** ${sc.max_stage ?? 'Preclinical'} (${sc.non_oncology ? 'non-oncology' : sc.indication_scope.replaceAll('_', ' ')})${sc.chembl_id ? ` | **ChEMBL ID:** \`${sc.chembl_id}\`` : ''}`,
    `- **Data layers matched:** ${sc.catalog_sources.join(', ')}`,
    `- **Human safety risk verdict:** \`${sc.safety_summary.risk.toUpperCase()}\`${sc.safety_summary.flags.length ? ` (${sc.safety_summary.flags.join('; ')})` : ' (no HPA, withdrawal, black-box, or trial-stop flags)'}`,
    '',
    '## 1. Direct HALO Aging Targets & Human Safety',
    '',
  ];
  if (sc.targets.length) {
    lines.push('| Target | Polarity | Essentiality | Aging wave (Shen 2024) | Centenarians (SWISS100) | CHIP / HPA flags |');
    lines.push('| --- | --- | --- | --- | --- | --- |');
    for (const t of sc.targets) {
      const ess = t.is_essential === true ? 'Essential' : t.is_essential === false ? 'Non-essential' : 'n/a';
      const fp = [...t.critical_cells, ...(t.chip_role ? [`CHIP: ${t.chip_role.replaceAll('_', ' ')}`] : [])];
      lines.push(
        `| **${t.symbol}** | ${t.polarity} | ${ess} | ${(t.aging_wave ?? 'n/a').replaceAll('_', ' ')} | ${(t.centenarian_class ?? 'n/a').replaceAll('_', ' ')} | ${fp.join('; ') || 'None'} |`,
      );
    }
  } else {
    lines.push('No direct HALO 1,060-gene target annotation in ChEMBL/SIGNOR; evaluated via empirical human cell-line / pharmacovigilance profiles.');
  }

  lines.push('', '## 2. Human Pharmacovigilance, FDA FAERS & PK/ADME (Open Targets 26.09)', '');
  if (sc.pharmacovigilance) {
    const pv = sc.pharmacovigilance;
    lines.push(`- **Market withdrawn:** ${pv.withdrawn ? 'YES' : 'No'} | **FDA Black-Box Warning:** ${pv.black_box_warning ? 'YES' : 'No'}`);
    if (pv.toxicity_classes.length) lines.push(`- **ChEMBL toxicity classes:** ${pv.toxicity_classes.join(', ')}`);
    lines.push(`- **FDA FAERS post-marketing signals (${pv.faers_total_signals} total):** ${pv.top_faers_events.map(e => `${e.name} (LLR ${e.llr.toFixed(1)})`).join(', ') || 'None recorded'}`);
    lines.push(`- **ClinPGx PK/ADME clearance & transporter genes (${pv.pgx_variant_count} variants):** ${pv.pk_adme_genes.join(', ') || 'None'}`);
  } else {
    lines.push('No ChEMBL / FDA FAERS pharmacovigilance record matched.');
  }

  lines.push('', '## 3. Blood-Brain Barrier Permeability (B3DB, CC0 1.0)', '');
  if (sc.bbb_permeability) {
    const b = sc.bbb_permeability;
    lines.push(`- **Class:** \`${b.bbb_class}\`${b.logbb != null ? ` (logBB ${b.logbb.toFixed(2)})` : ''} | **Advisory:** ${b.advisory}`);
  } else {
    lines.push('Not measured in B3DB experimental BBB dataset.');
  }

  lines.push('', '## 4. Empirical Human 10-Organ Aging & SASP Balance (NIH LINCS L1000 x GTEx v8)', '');
  if (sc.lincs_organs) {
    const lo = sc.lincs_organs;
    lines.push(
      `- **LINCS L1000 profile (\`${lo.lincs_name}\`):** Reverses ${lo.reverses_organs.length} organs (${lo.reverses_organs.join(', ') || 'none'}), aggravates ${lo.aggravates_organs.length} (${lo.aggravates_organs.join(', ') || 'none'}), total organ net ${fmtSigned(lo.total_organ_net)}; SenMayo SASP ${lo.senmayo_down} down / ${lo.senmayo_up} up (net ${fmtSigned(lo.senmayo_net)})`,
    );
    lines.push('', '| Organ | Score | Status |', '| --- | ---: | --- |');
    for (const o of BALANCE_ORGANS) {
      const v = lo.organ_scores[o] ?? 0;
      const st = v >= 2 ? 'Reverses aging' : v <= -2 ? 'Aggravates aging' : 'Neutral';
      lines.push(`| ${o} | ${fmtSigned(v)} | ${st} |`);
    }
  } else {
    lines.push("Not profiled in HALO's 587 NIH LINCS L1000 consensus signatures.");
  }

  lines.push('', '## 5. Human Skeletal-Muscle Exercise vs. Disuse Check (MetaMEx, 66 Trials)', '');
  if (sc.exercise_concordance) {
    const ex = sc.exercise_concordance;
    lines.push(
      `- **Classification:** \`${ex.flag.replaceAll('_', ' ')}\` (Resistance training net ${fmtSigned(ex.tr_net)} [${ex.tr_concordant}/${ex.tr_discordant}]; Physical inactivity reversal ${fmtSigned(ex.in_net)} [${ex.in_reverses} rev / ${ex.in_mimics} mimic])`,
    );
  } else {
    lines.push('Requires NIH LINCS L1000 profile for MetaMEx concordance scoring.');
  }

  lines.push('', '## 6. Strictly Separated Non-Human Model Lifespan Ground Truth (DrugAge 5 / NIA ITP)', '');
  const itp = sc.non_human_models.nia_itp;
  const da = sc.non_human_models.drugage;
  if (itp) {
    const mTxt = itp.male_best_pct != null ? `${itp.male_best_pct >= 0 ? '+' : ''}${itp.male_best_pct.toFixed(1)}%` : 'n/a';
    const fTxt = itp.female_best_pct != null ? `${itp.female_best_pct >= 0 ? '+' : ''}${itp.female_best_pct.toFixed(1)}%` : 'n/a';
    lines.push(
      `- **NIA ITP UM-HET3 mice (non-human):** \`${itp.verdict.replaceAll('_', ' ')}\` (${itp.sig_increases} significant increases / ${itp.cohorts} cohorts; male best ${mTxt}, female best ${fTxt}; PMIDs: ${itp.pmids.join(', ')})`,
    );
  } else if (da) {
    lines.push(`- **HAGR DrugAge build 5 (non-human):** ${da.significant_increases}/${da.assays} significant lifespan increases across ${da.species.join(', ')}`);
  } else {
    lines.push('No HAGR DrugAge 5 or NIA ITP mouse lifespan record matched.');
  }

  lines.push(
    '',
    '---',
    'Generated locally by HALO (https://bioassembly.github.io/halo/). Research catalogue only; not for clinical decision-making.',
  );
  return lines.join('\n') + '\n';
}
