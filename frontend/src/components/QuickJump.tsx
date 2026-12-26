import { useEffect, useMemo, useRef, useState } from 'react';
import { api, type CrossSourceIndex } from '../lib/api';
import { entityPath, sitePath } from '../lib/site';

interface JumpAction {
  label: string;
  href: string;
}

interface JumpItem {
  id: string;
  group: 'Workflows' | 'Genes' | 'Compounds' | 'Age diseases' | 'Aging hallmarks';
  title: string;
  subtitle: string;
  href: string;
  actions?: JumpAction[];
  keywords: string;
}

let cachedCross: CrossSourceIndex | undefined;

const coreWorkflows: JumpItem[] = [
  {
    id: 'wf-genome',
    group: 'Workflows',
    title: 'Genome & Editing studio (GRCh38 loci & guides)',
    subtitle: 'Inspect 381 Safe Editable genes, ENCODE V3 cCREs, and 1,787 epigenetic CRISPR guides with BsmBI oligos',
    href: sitePath('dna/'),
    keywords: 'dna genome editing locus crispr guide abe cbe prime epigenetic cpg ccre safe editable bsmbi oligos',
  },
  {
    id: 'wf-blueprint',
    group: 'Workflows',
    title: 'Rejuvenation Blueprint & Multiplex Panel Builder',
    subtitle: 'Constraint-Plasticity Map, 6-tissue somatic clone audit, and tRNA-sgRNA array FASTA export',
    href: sitePath('dna/?tab=blueprint'),
    keywords: 'blueprint multiplex panel trna sgrna fasta aav somatic clone loeuf rejuvenation',
  },
  {
    id: 'wf-vcf',
    group: 'Workflows',
    title: 'Analyze Variants, VCFs & Methylation CpGs',
    subtitle: 'Browser-local GRCh38 VCF, rsID, and Illumina CpG annotator with instant guide lookup',
    href: sitePath('enrich/'),
    keywords: 'vcf variants cpg methylation ewas clinvar longevitymap analyze local private',
  },
  {
    id: 'wf-live-guide',
    group: 'Workflows',
    title: 'Live CRISPR Base, Prime & Epigenetic Guide Designer',
    subtitle: 'Paste any human DNA sequence for instant SpCas9/Cas12a guides and IDT BsmBI cloning oligos',
    href: sitePath('enrich/?tool=guide'),
    keywords: 'live guide designer spacer pam abe cbe prime pbs cas12a bsmbi idt oligo',
  },
  {
    id: 'wf-organs',
    group: 'Workflows',
    title: '6-Organ Single-Cell Aging Atlas & Waves',
    subtitle: '81 pan-organ single-cell drivers, bulk GTEx blindness, Age 44/60 waves, and mRNA-vs-plasma inversions',
    href: sitePath('organs/'),
    keywords: 'organs single cell brain muscle heart adipose skin immune gtex blindness waves sex dimorphism',
  },
  {
    id: 'wf-cascade',
    group: 'Workflows',
    title: 'Causal Networks & Feedback Loops (SIGNOR 4.0)',
    subtitle: 'Follow 1-to-2-hop directed causal signaling, 225 closed feedback loops, and CRISPRi cascades',
    href: sitePath('cascade/?gene=MTOR&action=inhibit'),
    keywords: 'networks signaling causal simulate inhibit activate mtor feedback loop cascade',
  },
  {
    id: 'wf-rna',
    group: 'Workflows',
    title: 'RNA-seq & Gene-List Aging Enrichment',
    subtitle: 'Drop a DESeq2/edgeR/Scanpy CSV or gene list for exact Fisher + BH-FDR enrichment',
    href: sitePath('enrich/?tool=rna'),
    keywords: 'enrich enrichment gene list deg rnaseq deseq2 crispr fisher fdr senmayo',
  },
  {
    id: 'wf-atlas',
    group: 'Workflows',
    title: 'Gene Atlas & Reactome Pathway Diagrams',
    subtitle: 'Browse the interactive 1,060-gene network with Constraint-Plasticity and single-cell overlays',
    href: sitePath('?view=atlas'),
    keywords: 'atlas map network graph radial connections pathways diagrams reactome',
  },
  {
    id: 'wf-export',
    group: 'Workflows',
    title: 'Data Downloads, RO-Crate 1.1 & Research Tables',
    subtitle: 'Download all 62 TSV tables, JSON, GraphML, Cypher, Turtle, and FAIR RO-Crate 1.1 metadata',
    href: sitePath('export/'),
    keywords: 'export download data tsv json graphml cypher rdf turtle ro-crate fair mcp',
  },
];

export default function QuickJump() {
  const [open, setOpen] = useState(false);
  const [query, setQuery] = useState('');
  const [cross, setCross] = useState<CrossSourceIndex | undefined>(cachedCross);
  const [loading, setLoading] = useState(false);
  const [activeIndex, setActiveIndex] = useState(0);
  const inputRef = useRef<HTMLInputElement>(null);
  const triggerRef = useRef<HTMLButtonElement>(null);

  const openModal = () => {
    setOpen(true);
    setActiveIndex(0);
    if (!cachedCross && !loading) {
      setLoading(true);
      api.crossSource()
        .then(data => {
          cachedCross = data;
          setCross(data);
        })
        .catch(() => {})
        .finally(() => setLoading(false));
    }
  };

  const closeModal = () => {
    setOpen(false);
    setQuery('');
    requestAnimationFrame(() => triggerRef.current?.focus());
  };

  useEffect(() => {
    const onKeyDown = (event: KeyboardEvent) => {
      if ((event.metaKey || event.ctrlKey) && event.key.toLowerCase() === 'k') {
        event.preventDefault();
        if (open) closeModal();
        else openModal();
        return;
      }
      if (!open && event.key === '/' && !event.metaKey && !event.ctrlKey && !event.altKey) {
        const target = event.target as HTMLElement | null;
        const tag = target?.tagName;
        if (tag !== 'INPUT' && tag !== 'TEXTAREA' && tag !== 'SELECT' && !target?.isContentEditable) {
          event.preventDefault();
          openModal();
        }
      }
      if (open && event.key === 'Escape') {
        event.preventDefault();
        closeModal();
      }
    };
    window.addEventListener('keydown', onKeyDown);
    return () => window.removeEventListener('keydown', onKeyDown);
  }, [open]);

  useEffect(() => {
    if (open) requestAnimationFrame(() => inputRef.current?.focus());
  }, [open]);

  const items = useMemo<JumpItem[]>(() => {
    const term = query.trim().toLowerCase();
    if (!term) return coreWorkflows;

    const results: JumpItem[] = [];

    if (cross) {
      // 1. Genes
      const geneHits: { rank: number; item: JumpItem }[] = [];
      for (const [entrez, prof] of Object.entries(cross.gene_profiles)) {
        const sym = prof.symbol.toLowerCase();
        const clinDiseases = (prof.clinical?.clinvar_diseases ?? []).join(' ').toLowerCase();
        const topDrugs = (prof.clinical?.top_drugs ?? []).map(d => d.name).join(' ').toLowerCase();
        let rank = -1;
        if (sym === term || entrez === term) rank = 0;
        else if (sym.startsWith(term)) rank = 1;
        else if (sym.includes(term)) rank = 2;
        else if (topDrugs.includes(term) || clinDiseases.includes(term)) rank = 3;
        if (rank < 0) continue;

        const parts: string[] = [];
        if (prof.layer_count != null) parts.push(`${prof.layer_count}/10 layers`);
        if (prof.clinical?.max_clinical_stage === 'APPROVAL') parts.push('Approved drug');
        else if ((prof.clinical?.clinical_drug_count ?? 0) > 0) parts.push('Clinical drug');
        if (prof.cellage_effect) parts.push(`${prof.cellage_effect} senescence`);
        if (prof.senmayo) parts.push(`SenMayo ${prof.senmayo.state}`);
        if ((prof.age_disease_count ?? 0) > 0) parts.push(`${prof.age_disease_count} age diseases`);

        geneHits.push({
          rank,
          item: {
            id: `gene-${prof.id}`,
            group: 'Genes',
            title: prof.symbol,
            subtitle: parts.join(' | ') || `NCBI ${entrez}`,
            href: sitePath(`?view=atlas&node=${encodeURIComponent(prof.id)}`),
            actions: [
              { label: 'Locus', href: sitePath(`dna/?gene=${encodeURIComponent(prof.symbol)}`) },
              { label: 'Networks', href: sitePath(`cascade/?gene=${encodeURIComponent(prof.symbol)}&action=inhibit`) },
              { label: 'Records', href: entityPath(prof.id) },
            ],
            keywords: sym,
          },
        });
      }
      geneHits.sort((a, b) => a.rank - b.rank || a.item.title.localeCompare(b.item.title));
      for (const hit of geneHits.slice(0, 6)) results.push(hit.item);

      // 2. Curated SIGNOR, clinical, LINCS L1000, and senolytic compounds
      const compMap = new Map<string, {
        name: string;
        hasSignor: boolean;
        hasClinical: boolean;
        hasLincs: boolean;
        targets: number;
        drugageName?: string;
        drugageSpecies: number;
        senolyticClass?: string;
      }>();
      for (const row of cross.chemical_modulators ?? []) {
        const key = row.compound.toLowerCase();
        const prev = compMap.get(key) ?? { name: row.compound, hasSignor: false, hasClinical: false, hasLincs: false, targets: 0, drugageSpecies: 0 };
        prev.hasSignor = true;
        prev.targets += 1;
        if (row.drugage) {
          prev.drugageName = row.drugage.name;
          prev.drugageSpecies = row.drugage.species.length;
        }
        compMap.set(key, prev);
      }
      for (const cd of cross.clinical_drugs ?? []) {
        const key = cd.compound.toLowerCase();
        const prev = compMap.get(key) ?? { name: cd.compound, hasSignor: false, hasClinical: false, hasLincs: false, targets: 0, drugageSpecies: 0 };
        prev.hasClinical = true;
        if (!prev.hasSignor) prev.targets = Math.max(prev.targets, cd.targets?.length ?? 0);
        compMap.set(key, prev);
      }
      for (const rec of Object.values(cross.lincs_l1000_drugs ?? {})) {
        const key = rec.halo_compound.toLowerCase();
        const prev = compMap.get(key) ?? { name: rec.halo_compound, hasSignor: false, hasClinical: false, hasLincs: false, targets: 0, drugageSpecies: 0 };
        prev.hasLincs = true;
        compMap.set(key, prev);
      }
      for (const [skey, srec] of Object.entries(cross.drug_senolytics ?? {})) {
        const hit = compMap.get(skey);
        if (hit && srec.senolytic_class !== 'screened_negative') {
          hit.senolyticClass = srec.senolytic_class;
        }
      }
      const compHits: { rank: number; item: JumpItem }[] = [];
      for (const [key, comp] of compMap) {
        const da = (comp.drugageName ?? '').toLowerCase();
        let rank = -1;
        if (key === term || da === term) rank = 0;
        else if (key.startsWith(term) || da.startsWith(term)) rank = 1;
        else if (key.includes(term) || da.includes(term)) rank = 2;
        if (rank < 0) continue;

        const details: string[] = [];
        if (comp.hasSignor) details.push(`${comp.targets} SIGNOR target${comp.targets === 1 ? '' : 's'}`);
        else if (comp.hasClinical) details.push(`Clinical drug (${comp.targets} target${comp.targets === 1 ? '' : 's'})`);
        if (comp.hasLincs) details.push('LINCS L1000');
        if (comp.senolyticClass === 'peer_reviewed_senolytic') details.push('Peer-reviewed senolytic');
        if (comp.drugageName) details.push(`DrugAge: ${comp.drugageName} (${comp.drugageSpecies} sp.)`);
        const cascadeHref = sitePath(`cascade/?compound=${encodeURIComponent(comp.name)}`);
        compHits.push({
          rank,
          item: {
            id: `comp-${key}`,
            group: 'Compounds',
            title: comp.name,
            subtitle: details.join(' | ') || 'Aging compound',
            href: cascadeHref,
            actions: comp.hasSignor
              ? [{ label: 'Partner screen', href: sitePath(`cascade/?tab=screen&anchor=${encodeURIComponent(comp.name)}`) }]
              : [],
            keywords: key,
          },
        });
      }
      compHits.sort((a, b) => a.rank - b.rank || a.item.title.localeCompare(b.item.title));
      for (const hit of compHits.slice(0, 6)) results.push(hit.item);

      // 3. Age-related disease proxies
      for (const dis of cross.age_diseases ?? []) {
        if (dis.name.toLowerCase().includes(term) || dis.id.toLowerCase().includes(term)) {
          results.push({
            id: `dis-${dis.id}`,
            group: 'Age diseases',
            title: dis.name,
            subtitle: `${dis.gene_count} aging genes (${dis.genetic_count} genetic, ${dis.clinical_count} clinical)`,
            href: sitePath(`targets/?disease=${encodeURIComponent(dis.id)}`),
            actions: [
              { label: 'Disease matrix', href: sitePath('crosstalk/?view=diseases') },
            ],
            keywords: dis.name.toLowerCase(),
          });
        }
      }

      // 4. Reactome aging hallmarks
      for (const proc of cross.processes ?? []) {
        if (proc.name.toLowerCase().includes(term) || proc.id.toLowerCase().includes(term)) {
          results.push({
            id: `proc-${proc.id}`,
            group: 'Aging hallmarks',
            title: proc.name,
            subtitle: `${proc.id} | Filter targets or inspect inter-hallmark crosstalk`,
            href: sitePath(`targets/?process=${encodeURIComponent(proc.id)}`),
            actions: [
              { label: 'Crosstalk', href: sitePath('crosstalk/') },
            ],
            keywords: proc.name.toLowerCase(),
          });
        }
      }
    }

    // 5. Matching workflows
    for (const wf of coreWorkflows) {
      if (wf.title.toLowerCase().includes(term) || wf.subtitle.toLowerCase().includes(term) || wf.keywords.includes(term)) {
        results.push(wf);
      }
    }

    return results;
  }, [query, cross]);

  const clampedIndex = items.length ? Math.min(activeIndex, items.length - 1) : 0;

  const onInputKeyDown = (event: React.KeyboardEvent<HTMLInputElement>) => {
    if (event.key === 'ArrowDown') {
      event.preventDefault();
      if (items.length) setActiveIndex((clampedIndex + 1) % items.length);
    } else if (event.key === 'ArrowUp') {
      event.preventDefault();
      if (items.length) setActiveIndex((clampedIndex - 1 + items.length) % items.length);
    } else if (event.key === 'Enter' && items[clampedIndex]) {
      event.preventDefault();
      window.location.href = items[clampedIndex].href;
    }
  };

  return <>
    <button
      ref={triggerRef}
      type="button"
      className="quick-jump-trigger"
      aria-label="Quick jump search"
      aria-haspopup="dialog"
      aria-expanded={open}
      onClick={openModal}
    >
      <span className="qj-label">Jump</span>
      <kbd className="qj-kbd">Ctrl K</kbd>
    </button>

    {open && (
      <div className="qj-backdrop" role="presentation" onClick={e => { if (e.target === e.currentTarget) closeModal(); }}>
        <div className="qj-dialog" role="dialog" aria-modal="true" aria-label="Quick jump across HALO">
          <div className="qj-head">
            <label htmlFor="qj-search" className="qj-sr">Search genes, compounds, diseases, hallmarks or tools</label>
            <input
              ref={inputRef}
              id="qj-search"
              type="search"
              value={query}
              placeholder="Jump to gene (MTOR, FOXO3), drug (rapamycin), disease (Alzheimer) or tool..."
              onChange={e => { setQuery(e.target.value); setActiveIndex(0); }}
              onKeyDown={onInputKeyDown}
              autoComplete="off"
              spellCheck={false}
            />
            <button type="button" className="qj-close" onClick={closeModal} aria-label="Close quick jump">Esc</button>
          </div>

          <div className="qj-body">
            {loading && !cross && <p className="qj-status" role="status">Loading index of 1,060 genes, 226 compounds and 12 diseases...</p>}
            {items.length > 0 ? (
              <ul className="qj-list" role="listbox" aria-label="Jump destinations">
                {items.map((item, idx) => {
                  const showGroup = idx === 0 || items[idx - 1].group !== item.group;
                  const active = idx === clampedIndex;
                  return (
                    <li key={item.id} className={active ? 'qj-row active' : 'qj-row'}>
                      {showGroup && <div className="qj-group">{item.group}</div>}
                      <div className="qj-entry">
                        <a
                          href={item.href}
                          className="qj-main-link"
                          onMouseEnter={() => setActiveIndex(idx)}
                        >
                          <strong>{item.title}</strong>
                          <span>{item.subtitle}</span>
                        </a>
                        {item.actions && item.actions.length > 0 && (
                          <div className="qj-actions">
                            {item.actions.map(act => (
                              <a key={act.label} href={act.href} className="qj-pill">{act.label}</a>
                            ))}
                          </div>
                        )}
                      </div>
                    </li>
                  );
                })}
              </ul>
            ) : (
              <p className="qj-empty">No matching genes, compounds, diseases or workflows for "{query}".</p>
            )}
          </div>

          <div className="qj-foot">
            <span>Use Up/Down arrows and Enter to jump, or press Esc to close.</span>
          </div>
        </div>
      </div>
    )}
  </>;
}
