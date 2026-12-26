import { useEffect, useRef, useState } from 'react';
import { sitePath } from '../lib/site';

interface Recipe {
  title: string;
  goal: string;
  steps: { text: string; label?: string; href?: string }[];
}

const recipes: Recipe[] = [
  {
    title: '1. Design a safe multiplexed epigenetic editing panel',
    goal: 'Select aging drivers in the Safe Editable Subspace, audit somatic clone risk, and export ready-to-clone oligos or a tRNA-sgRNA array.',
    steps: [
      {
        text: 'Open Genome & Editing and filter to the Safe Editable Subspace (381 genes with relaxed coding constraint, zero somatic clone drivers, and rich ENCODE V3 cCREs).',
        label: 'Open Genome & Editing',
        href: sitePath('dna/'),
      },
      {
        text: 'Click any aging CpG or ENCODE promoter/enhancer on the GRCh38 Locus Map to copy sequence-verified dCas9-TET1, CRISPRoff, or CRISPRi/a BsmBI oligos.',
      },
      {
        text: 'Switch to Rejuvenation Blueprint to audit 1 to 8 genes against 6-tissue somatic clones, CRISPRi SASP rebound, and export IDT oligos (.tsv) or a polycistronic tRNA-sgRNA FASTA.',
        label: 'Open Rejuvenation Blueprint',
        href: sitePath('dna/?tab=blueprint'),
      },
    ],
  },
  {
    title: '2. Annotate a human VCF or methylation CpG EWAS privately',
    goal: 'Map GRCh38 variants or Illumina CpG probes against HALO aging loci, ENCODE cCREs, and precomputed repair or epigenetic guides with zero server upload.',
    steps: [
      {
        text: 'Open Analyze (Variants & CpGs), drop a .vcf or CpG EWAS file, or load one of the cited benchmark demos.',
        label: 'Open Variants & CpGs',
        href: sitePath('enrich/'),
      },
      {
        text: 'Need a custom guide for a sequence outside HALO? Switch to Live Guide Designer for instant ABE, CBE, Prime (with 13-nt PBS), and epigenetic BsmBI oligos.',
        label: 'Open Live Guide Designer',
        href: sitePath('enrich/?tool=guide'),
      },
    ],
  },
  {
    title: '3. Expose bulk GTEx blindness across 6 single-cell human organs',
    goal: 'Find pan-organ aging drivers missed by bulk tissue homogenates and check Age ~44/~60 waves and mRNA-vs-plasma inversions.',
    steps: [
      {
        text: 'Open the 6-Organ Single-Cell Atlas to inspect the 81 pan-organ drivers recurring across Brain, Muscle, Heart, Adipose, Skin, and Immune cohorts.',
        label: 'Open Organs Atlas',
        href: sitePath('organs/'),
      },
      {
        text: 'Switch to Waves, Compartments & Sex to inspect Age ~44 and ~60 crests, SWISS100 centenarian proteins, and 23 blood-mRNA vs. plasma-protein sign inversions.',
        label: 'Open Waves & Sex',
        href: sitePath('organs/?view=waves'),
      },
    ],
  },
  {
    title: '4. Audit causal signaling feedback loops and RNA-seq signatures',
    goal: 'Check whether perturbing a gene triggers homeostatic feedback rebound or test your own RNA-seq DEGs.',
    steps: [
      {
        text: 'Trace downstream SIGNOR 4.0 signaling across 2 hops and inspect closed negative or positive feedback loops.',
        label: 'Open Causal Networks',
        href: sitePath('cascade/?gene=MTOR&action=inhibit'),
      },
      {
        text: 'Upload a DESeq2, edgeR, or Scanpy Up/Down DEG CSV in Analyze (RNA-seq & Gene List) for exact Fisher + BH-FDR enrichment.',
        label: 'Open RNA-seq Enrichment',
        href: sitePath('enrich/?tool=rna'),
      },
    ],
  },
];

const glossary: { term: string; meaning: string }[] = [
  {
    term: 'Constraint-Plasticity Regimes',
    meaning: 'Partition of HALO 1,060 aging genes into Safe Editable Subspace (381), Locked Clonal Drivers (139), Essential Developmental Hubs (289), and Peripheral Loci (251) based on gnomAD LOEUF, 6-tissue somatic clones, DepMap essentiality, and uncapped ENCODE V3 cCRE counts.',
  },
  {
    term: 'ENCODE V3 cCREs (PLS, pELS, dELS, CTCF)',
    meaning: 'GRCh38 candidate cis-regulatory elements (promoters, proximal/distal enhancers, insulators) from Moore et al. (Nature 2020) used to target epigenetic editors (CRISPRi, CRISPRa, CRISPRoff, dCas9-TET1) without cutting coding DNA.',
  },
  {
    term: 'LOEUF (gnomAD constraint)',
    meaning: 'Loss-of-function intolerance upper bound from human population sequencing. Values below 0.35 indicate strong evolutionary constraint (higher systemic risk if inhibited); values above 0.60 are more tolerant.',
  },
  {
    term: 'DepMap Essentiality',
    meaning: 'Whether CRISPR knockout kills human cells broadly. Non-essential targets generally carry lower acute cytotoxicity risk than core essential genes.',
  },
  {
    term: 'SenMayo SASP (Saul et al., 2022)',
    meaning: 'A 125-gene human in-vivo senescence-associated secretory phenotype panel (CC BY 4.0) separating secreted cytokines/biomarkers from transmembrane and intracellular factors.',
  },
  {
    term: 'CellAge Cancer vs Non-Cancer Context',
    meaning: 'Tracks whether senescence perturbation experiments were conducted in primary/non-cancer cells or cancer cell lines, preventing tumor-arrest artifacts from skewing normal aging interpretations.',
  },
  {
    term: 'SIGNOR Polarity vs BioGRID Physical',
    meaning: 'SIGNOR 4.0 provides directed molecular sign (activates or inhibits, plus phosphorylation sites); BioGRID provides undirected physical binding and co-complex assay records.',
  },
  {
    term: 'Signed Feedback Loops',
    meaning: 'Closed 2-node and 3-node causal cycles. Negative feedback loops (odd number of inhibitions) cause homeostatic buffering and drug rebound; positive loops (even inhibitions) form bistable cell-fate switches.',
  },
  {
    term: 'Opposing Switchpoints & Paradoxes',
    meaning: 'Reactome reactions or SIGNOR edges where a senescence inducer and inhibitor directly interact or where molecular activation/inhibition appears opposite to reported CellAge senescence polarity.',
  },
  {
    term: 'Mouse KO Model (IMPC/MGI, non-human)',
    meaning: 'Strictly separated mammalian knockout bridge via Open Targets 26.09 showing viable adult knockouts vs developmentally lethal knockouts (which require inducible adult Cre models or selective chemical probes).',
  },
  {
    term: 'BH-FDR (Benjamini-Hochberg)',
    meaning: 'Multiple-testing adjusted one-sided Fisher exact p-value. Values below 0.05 indicate enrichment after accounting for testing multiple senescence or hallmark categories.',
  },
];

export default function GuideDrawer() {
  const [open, setOpen] = useState(false);
  const [tab, setTab] = useState<'workflows' | 'glossary'>('workflows');
  const [filter, setFilter] = useState('');
  const triggerRef = useRef<HTMLButtonElement>(null);
  const closeRef = useRef<HTMLButtonElement>(null);

  const close = () => {
    setOpen(false);
    requestAnimationFrame(() => triggerRef.current?.focus());
  };

  useEffect(() => {
    if (!open) return;
    requestAnimationFrame(() => closeRef.current?.focus());
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') {
        e.preventDefault();
        close();
      }
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [open]);

  const term = filter.trim().toLowerCase();
  const shownGlossary = term
    ? glossary.filter(g => g.term.toLowerCase().includes(term) || g.meaning.toLowerCase().includes(term))
    : glossary;

  return <>
    <button
      ref={triggerRef}
      type="button"
      className="guide-trigger"
      aria-haspopup="dialog"
      aria-expanded={open}
      onClick={() => setOpen(true)}
    >
      ? Guide
    </button>

    {open && (
      <div className="gd-backdrop" role="presentation" onClick={e => { if (e.target === e.currentTarget) close(); }}>
        <aside className="gd-panel" role="dialog" aria-modal="true" aria-label="HALO research guide and glossary">
          <div className="gd-head">
            <div>
              <h2>HALO Research Guide</h2>
              <p>Step-by-step workflows and metric definitions.</p>
            </div>
            <button ref={closeRef} type="button" className="qj-close" onClick={close} aria-label="Close research guide">Close</button>
          </div>

          <div className="gd-tabs" role="tablist" aria-label="Guide sections">
            <button type="button" role="tab" aria-selected={tab === 'workflows'} onClick={() => setTab('workflows')}>
              Guided workflows ({recipes.length})
            </button>
            <button type="button" role="tab" aria-selected={tab === 'glossary'} onClick={() => setTab('glossary')}>
              Metrics glossary ({glossary.length})
            </button>
          </div>

          <div className="gd-body">
            {tab === 'workflows' ? (
              <div className="gd-recipes">
                {recipes.map(rec => (
                  <section key={rec.title} className="gd-card">
                    <h3>{rec.title}</h3>
                    <p className="gd-goal">{rec.goal}</p>
                    <ol>
                      {rec.steps.map((st, idx) => (
                        <li key={idx}>
                          <span>{st.text}</span>
                          {st.href && st.label && <a className="gd-step-link" href={st.href}>{st.label}</a>}
                        </li>
                      ))}
                    </ol>
                  </section>
                ))}
              </div>
            ) : (
              <div>
                <label className="gd-search-label">
                  Filter glossary terms
                  <input
                    type="search"
                    value={filter}
                    placeholder="e.g. LOEUF, SenMayo, SIGNOR, mouse KO..."
                    onChange={e => setFilter(e.target.value)}
                  />
                </label>
                <dl className="gd-glossary">
                  {shownGlossary.map(item => (
                    <div key={item.term} className="gd-term">
                      <dt>{item.term}</dt>
                      <dd>{item.meaning}</dd>
                    </div>
                  ))}
                </dl>
                {!shownGlossary.length && <p className="muted">No glossary terms match "{filter}".</p>}
              </div>
            )}
          </div>
        </aside>
      </div>
    )}
  </>;
}
