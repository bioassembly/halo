import { useEffect, useRef, useState } from 'react';
import { api } from '../lib/api';
import { buildTargetDossierMarkdown } from '../lib/dossier';
import { downloadText } from '../lib/download';
import {
  clearShortlist,
  readShortlist,
  removeShortlistGene,
  subscribeShortlist,
  type ShortlistGene,
} from '../lib/shortlist';
import { atlasSelectionPath, entityPath, genePairPath, sitePath } from '../lib/site';

export default function ShortlistDrawer() {
  const [items, setItems] = useState<ShortlistGene[]>([]);
  const [open, setOpen] = useState(false);
  const [exporting, setExporting] = useState(false);
  const triggerRef = useRef<HTMLButtonElement>(null);
  const closeRef = useRef<HTMLButtonElement>(null);

  useEffect(() => {
    setItems(readShortlist());
    return subscribeShortlist(setItems);
  }, []);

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

  const exportCombinedDossiers = () => {
    if (!items.length || exporting) return;
    setExporting(true);
    api.crossSource()
      .then(cross => {
        const sections = items
          .map(item => buildTargetDossierMarkdown(cross, item.id)?.markdown)
          .filter((doc): doc is string => Boolean(doc));
        if (!sections.length) return;
        const header = [
          `# HALO Combined Translational Target Dossier Packet (${sections.length} genes)`,
          '',
          `Shortlisted genes: ${items.map(i => i.symbol).join(', ')}`,
          '',
          '---',
          '',
        ].join('\n');
        downloadText(header + sections.join('\n---\n\n'), 'text/markdown;charset=utf-8', 'halo-shortlist-dossiers.md');
      })
      .catch(() => {})
      .finally(() => setExporting(false));
  };

  const exportShortlistTsv = () => {
    if (!items.length || exporting) return;
    setExporting(true);
    api.crossSource()
      .then(cross => {
        const byId = new Map(Object.entries(cross.gene_profiles).map(([entrez, prof]) => [prof.id, { entrez, prof }]));
        const header = [
          'gene_symbol', 'ncbi_gene_id', 'layer_count', 'max_clinical_stage', 'depmap_essential',
          'gnomad_loeuf', 'cellage_effect', 'senmayo_state', 'age_disease_count', 'gtex_top_organ',
          'mouse_ko_lethal', 'hq_probes',
        ];
        const rows = items.map(item => {
          const hit = byId.get(item.id);
          if (!hit) return [item.symbol, '', '', '', '', '', '', '', '', '', '', ''];
          const { entrez, prof } = hit;
          const cl = prof.clinical;
          return [
            prof.symbol,
            entrez,
            prof.layer_count ?? 0,
            cl?.max_clinical_stage ?? '',
            cl?.is_essential === true ? 'YES' : cl?.is_essential === false ? 'NO' : '',
            cl?.gnomad_loeuf != null ? cl.gnomad_loeuf.toFixed(3) : '',
            prof.cellage_effect ?? '',
            prof.senmayo?.state ?? '',
            prof.age_disease_count ?? 0,
            prof.tissue_expression?.top_organ ?? '',
            prof.mouse_ko ? (prof.mouse_ko.developmental_lethal ? 'YES' : 'NO') : '',
            (cl?.hq_probes ?? []).join('|'),
          ];
        });
        const tsv = [header, ...rows].map(r => r.join('\t')).join('\n') + '\n';
        downloadText(tsv, 'text/tab-separated-values;charset=utf-8', 'halo-shortlist-targets.tsv');
      })
      .catch(() => {})
      .finally(() => setExporting(false));
  };

  const symbols = items.map(i => i.symbol);
  const ids = items.map(i => i.id);

  return <>
    <button
      ref={triggerRef}
      type="button"
      className={items.length > 0 ? 'shortlist-trigger has-items' : 'shortlist-trigger'}
      aria-haspopup="dialog"
      aria-expanded={open}
      onClick={() => setOpen(true)}
    >
      Shortlist{items.length > 0 ? ` (${items.length})` : ''}
    </button>

    {open && (
      <div className="gd-backdrop" role="presentation" onClick={e => { if (e.target === e.currentTarget) close(); }}>
        <aside className="gd-panel" role="dialog" aria-modal="true" aria-label="Pinned target shortlist">
          <div className="gd-head">
            <div>
              <h2>Target Shortlist ({items.length})</h2>
              <p>Pin candidate genes across Targets, Atlas, Cascade or Entity pages to analyze or export together.</p>
            </div>
            <button ref={closeRef} type="button" className="qj-close" onClick={close} aria-label="Close shortlist">Close</button>
          </div>

          <div className="gd-body">
            {items.length > 0 ? <>
              <div className="sl-actions">
                <a className="sl-primary-link" href={sitePath('enrich/?genes=' + encodeURIComponent(symbols.join(',')))}>
                  Enrich shortlist ({items.length})
                </a>
                <a className="sl-link" href={atlasSelectionPath(ids, true)}>Highlight on Atlas</a>
                {items.length >= 2 && (
                  <a className="sl-link" href={genePairPath(symbols[0], symbols[1])}>
                    Compare {symbols[0]} &amp; {symbols[1]}
                  </a>
                )}
                <button type="button" disabled={exporting} onClick={exportCombinedDossiers}>
                  {exporting ? 'Preparing...' : 'Combined dossiers (MD)'}
                </button>
                <button type="button" disabled={exporting} onClick={exportShortlistTsv}>Export TSV</button>
                <button type="button" onClick={() => clearShortlist()}>Clear all</button>
              </div>

              <ul className="sl-list">
                {items.map(item => (
                  <li key={item.id} className="sl-item">
                    <div>
                      <a href={sitePath(`?view=atlas&node=${encodeURIComponent(item.id)}`)}><strong>{item.symbol}</strong></a>
                      <div className="row-actions">
                        <a href={sitePath(`cascade/?gene=${encodeURIComponent(item.symbol)}&action=inhibit`)}>Cascade</a>
                        <a href={sitePath(`targets/?q=${encodeURIComponent(item.symbol)}`)}>Target profile</a>
                        <a href={entityPath(item.id)}>Records</a>
                      </div>
                    </div>
                    <button
                      type="button"
                      className="sl-remove"
                      aria-label={`Remove ${item.symbol} from shortlist`}
                      onClick={() => removeShortlistGene(item.id)}
                    >
                      Remove
                    </button>
                  </li>
                ))}
              </ul>
            </> : (
              <div className="gd-card">
                <h3>Your shortlist is empty</h3>
                <p className="gd-goal">
                  Click <strong>Pin</strong> on any gene row in the Target Workbench, inside the Atlas Gene Inspector, or on a Gene Entity page to collect candidates as you explore.
                </p>
                <p>
                  <a className="gd-step-link" href={sitePath('targets/')}>Browse Target Workbench</a>
                  <a className="gd-step-link" href={sitePath('?view=atlas')}>Open Gene Atlas</a>
                </p>
              </div>
            )}
          </div>
        </aside>
      </div>
    )}
  </>;
}
