import { useEffect, useRef, useState } from 'react';
import { sitePath } from '../lib/site';

interface Recipe {
  title: string;
  goal: string;
  steps: { text: string; label?: string; href?: string }[];
}

const recipes: Recipe[] = [
  {
    title: '1. Find a safe, druggable human aging target',
    goal: 'Prioritize targets with human genetics, clinical drugs, low safety risk and viable mouse models.',
    steps: [
      {
        text: 'Open the Target Workbench filtered to approved drugs and human longevity genetics.',
        label: 'Open Target Workbench',
        href: sitePath('targets/?clinical=approved'),
      },
      {
        text: 'Expand "More evidence filters" to require Non-essential (DepMap), Zero safety liabilities, or Viable adult Mouse KO.',
      },
      {
        text: 'Click "Cascade" or "Dossier" on any ranked row (such as IL6 or TERT) to trace signaling ripples or download a Markdown report.',
        label: 'Inspect IL6 on Atlas',
        href: sitePath('?view=atlas&node=gene%3Ail6'),
      },
    ],
  },
  {
    title: '2. Counter drug-rebound feedback loops',
    goal: 'See why a geroprotector triggers compensatory feedback and rank orthogonal combination partners.',
    steps: [
      {
        text: 'Simulate Rapamycin (sirolimus) across 2 signed SIGNOR hops to map its 315 downstream genes and 28 feedback loops.',
        label: 'Simulate Rapamycin',
        href: sitePath('cascade/?compound=sirolimus'),
      },
      {
        text: 'Screen all 226 compounds for orthogonal partners whose cascades intercept and counter sirolimus feedback loops.',
        label: 'Rank orthogonal partners',
        href: sitePath('cascade/?tab=screen&anchor=sirolimus'),
      },
      {
        text: 'Run a 2-arm synergy comparison (Rapamycin + Trametinib) and export the Cytoscape GraphML subnetwork.',
        label: 'Open 2-arm combo',
        href: sitePath('cascade/?tab=combo'),
      },
    ],
  },
  {
    title: '3. Reverse a human aging RNA-seq signature',
    goal: 'Turn Up-regulated and Down-regulated DEG lists into mechanistic drug-repurposing hypotheses.',
    steps: [
      {
        text: 'Open the Bidirectional DEG Signature tab and paste your Up and Down gene lists (or click a built-in senescence/mTOR preset).',
        label: 'Open Bidirectional DEG tool',
        href: sitePath('enrich/?mode=signature'),
      },
      {
        text: 'Inspect "Bidirectional 2-hop causal compound reversal" for drugs predicted to decrease Up genes AND increase Down genes.',
      },
      {
        text: 'Check "Master switch regulators" and click Inhibit or Activate to validate the full downstream cascade.',
      },
    ],
  },
  {
    title: '4. Bridge aging hallmarks to 12 human age diseases',
    goal: 'Find pleiotropic geroscience targets linking an aging hallmark to 3+ clinical indications.',
    steps: [
      {
        text: 'Open the 14x12 Hallmark-by-Disease matrix (restricted strictly to human genetic and clinical trial evidence).',
        label: 'Open Disease Proxy Matrix',
        href: sitePath('crosstalk/?view=diseases'),
      },
      {
        text: 'Click any cell (such as Cellular Senescence in Alzheimer disease) and click "Filter these genes in Targets".',
      },
    ],
  },
];

const glossary: { term: string; meaning: string }[] = [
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
              <p>Step-by-step workflows and plain-English metric definitions.</p>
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
