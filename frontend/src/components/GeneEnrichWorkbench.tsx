import { useEffect, useMemo, useState } from 'react';
import { api, type CrossSourceIndex, type MapSnapshot } from '../lib/api';
import { countLabel } from '../lib/assays';
import { downloadText } from '../lib/download';
import { computeGeneSetEnrichment, parseGeneInput, type EnrichmentRow } from '../lib/enrichment';
import { buildSubnetworkGraphML, type GraphMLEdge, type GraphMLNode } from '../lib/graphml';
import { atlasSelectionPath, entityPath, genePairPath, sitePath } from '../lib/site';

const examples: { label: string; genes: string }[] = [
  {
    label: 'DNA damage and p53 checkpoint (10)',
    genes: 'TP53, CDKN1A, ATM, CHEK2, MDM2, RB1, CDK2, BRCA1, H2AFX, RPA1',
  },
  {
    label: 'mTOR, autophagy and nutrient sensing (12)',
    genes: 'MTOR, RPTOR, RICTOR, AKT1, EIF4EBP1, RPS6KB1, ULK1, BECN1, BCL2, FOXO3, SIRT1, PRKAA2',
  },
  {
    label: 'Senescence and SASP inflammation (12)',
    genes: 'CDKN2A, CDKN1A, IL6, TNF, NFKB1, RELA, STAT3, MAPK14, SERPINE1, TGFB1, HMGB1, IGFBP7',
  },
  {
    label: 'SenMayo in-vivo SASP panel (16)',
    genes: 'IL6, IL1A, IL1B, CXCL8, CCL2, CXCL1, GDF15, SERPINE1, IGFBP7, TNF, VEGFA, AXL, MMP1, MMP3, MMP9, SPP1',
  },
];

function formatP(value: number) {
  if (value >= 0.01) return value.toFixed(3);
  if (value >= 0.0001) return value.toFixed(4);
  return value.toExponential(2);
}

function serializeTsv(rows: (string | number | null | undefined)[][]) {
  return rows.map(fields => fields.map(v => {
    const s = v == null ? '' : String(v);
    return /[\t\n\r"]/.test(s) ? '"' + s.replaceAll('"', '""') + '"' : s;
  }).join('\t')).join('\n') + '\n';
}

const paperUrl = (pmid: string) => 'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(pmid) + '/';

export default function GeneEnrichWorkbench() {
  const [cross, setCross] = useState<CrossSourceIndex>();
  const [map, setMap] = useState<MapSnapshot>();
  const [failed, setFailed] = useState(false);
  const [input, setInput] = useState('');
  const [submitted, setSubmitted] = useState<string[]>([]);

  useEffect(() => {
    let active = true;
    Promise.all([api.crossSource(), api.map().catch(() => undefined)])
      .then(([cs, mp]) => {
        if (!active) return;
        setCross(cs);
        setMap(mp);
      })
      .catch(() => { if (active) setFailed(true); });
    const params = new URLSearchParams(location.search);
    const initial = params.get('genes')?.trim();
    if (initial) {
      setInput(initial);
      setSubmitted(parseGeneInput(initial));
    }
    return () => { active = false; };
  }, []);

  const runAnalysis = (text: string) => {
    const parsed = parseGeneInput(text);
    setInput(text);
    setSubmitted(parsed);
    const url = new URL(location.href);
    if (parsed.length && parsed.length <= 60) url.searchParams.set('genes', parsed.join(','));
    else url.searchParams.delete('genes');
    history.replaceState(null, '', url);
  };

  const result = useMemo(
    () => (cross && submitted.length ? computeGeneSetEnrichment(submitted, cross, map) : undefined),
    [cross, map, submitted],
  );

  const exportMatchedTsv = () => {
    if (!result) return;
    const procNames = new Map((cross?.processes ?? []).map(p => [p.id, p.name]));
    const header = ['symbol', 'ncbi_gene_id', 'cellage_effect', 'cellage_cancer', 'genage_basis', 'biogrid_partners', 'reaction_count', 'reactome_processes'];
    const body = result.matched_genes.map(g => [
      g.symbol,
      Object.entries(cross?.gene_profiles ?? {}).find(([, p]) => p.id === g.id)?.[0] ?? '',
      g.cellage_effect ?? '',
      g.cellage_cancer ?? '',
      g.genage_basis ?? '',
      g.biogrid_partners,
      g.reaction_count,
      g.processes.map(pid => procNames.get(pid) ?? pid).join('|'),
    ]);
    downloadText(serializeTsv([header, ...body]), 'text/tab-separated-values;charset=utf-8', 'halo-enrichment-genes.tsv');
  };

  const exportSubnetworkGraphML = () => {
    if (!result || !cross) return;
    const entrezById = new Map(Object.entries(cross.gene_profiles).map(([entrez, p]) => [p.id, entrez]));
    const idBySym = new Map(result.matched_genes.map(g => [g.symbol, g.id]));
    const nodes: GraphMLNode[] = result.matched_genes.map(g => ({
      id: g.id,
      symbol: g.symbol,
      entrez: entrezById.get(g.id) ?? '',
      role: 'matched_gene',
      cellage_effect: g.cellage_effect ?? '',
      clinical_stage: g.clinical?.max_clinical_stage ?? '',
    }));
    const edges: GraphMLEdge[] = [
      ...result.internal_causal_edges.map(e => ({
        source: e.from_id,
        target: e.to_id,
        source_layer: 'SIGNOR_causal',
        polarity: e.polarity,
        mechanisms: e.mechanisms.join('|'),
        residues: e.residues.join('|'),
        pmids: e.pmids.join('|'),
      })),
      ...result.internal_physical_pairs
        .map(p => {
          const s = idBySym.get(p.genes[0]);
          const t = idBySym.get(p.genes[1]);
          return s && t ? {
            source: s,
            target: t,
            source_layer: 'BioGRID_physical',
            polarity: 'undirected',
            mechanisms: `${p.assays} assays across ${p.papers} papers`,
          } : null;
        })
        .filter((e): e is NonNullable<typeof e> => e !== null),
    ];
    const xml = buildSubnetworkGraphML('halo_enriched_subnetwork', nodes, edges, true);
    downloadText(xml, 'application/graphml+xml;charset=utf-8', 'halo-enriched-subnetwork.graphml');
  };

  if (failed) {
    return <p role="alert">Unable to load the HALO cross-source index. <a href={sitePath('enrich/')}>Retry</a></p>;
  }

  return <div className="enrich-shell">
    <form className="enrich-form" onSubmit={e => { e.preventDefault(); runAnalysis(input); }}>
      <label htmlFor="enrich-input">Human gene list (symbols, aliases or NCBI Gene IDs)</label>
      <textarea
        id="enrich-input"
        rows={4}
        placeholder="Paste gene symbols separated by commas, spaces or newlines (for example: TP53, CDKN1A, ATM, MTOR, BECN1, FOXO3)"
        value={input}
        onChange={e => setInput(e.target.value)}
        spellCheck={false}
      />
      <div className="enrich-controls">
        <button type="submit" disabled={!cross || !input.trim()}>Analyze gene set</button>
        {submitted.length > 0 && <button type="button" onClick={() => runAnalysis('')}>Clear</button>}
        <span className="enrich-examples-label">Examples:</span>
        {examples.map(ex => (
          <button key={ex.label} type="button" className="example-btn" disabled={!cross} onClick={() => runAnalysis(ex.genes)}>
            {ex.label}
          </button>
        ))}
      </div>
    </form>

    {!cross && <p role="status">Loading HALO atlas index…</p>}

    {result && <div className="enrich-results" aria-live="polite">
      <div className="enrich-summary-bar">
        <div>
          <p className="enrich-status" role="status">
            Matched <strong>{result.matched_count}</strong> of {result.input_count} input {result.input_count === 1 ? 'term' : 'terms'} in HALO ({result.background.universe_size.toLocaleString('en-US')} human aging genes).
          </p>
          <p className="enrich-method">{result.background.description}</p>
          {result.unmatched_terms.length > 0 && (
            <p className="enrich-unmatched">Not in HALO ({result.unmatched_terms.length}): {result.unmatched_terms.slice(0, 20).join(', ')}{result.unmatched_terms.length > 20 ? ` (+${result.unmatched_terms.length - 20} more)` : ''}</p>
          )}
        </div>
        {result.matched_count > 0 && <div className="enrich-actions">
          <a className="action-link" href={atlasSelectionPath(result.matched_genes.map(g => g.id), true)}>Highlight matched genes on Atlas</a>
          <button type="button" onClick={exportSubnetworkGraphML}>Download subnetwork (GraphML)</button>
          <button type="button" onClick={() => downloadText(JSON.stringify(result, null, 2) + '\n', 'application/json', 'halo-enrichment-report.json')}>Download report (JSON)</button>
          <button type="button" onClick={exportMatchedTsv}>Download matched genes (TSV)</button>
        </div>}
      </div>

      {result.matched_count > 0 && <>
        {result.senmayo_benchmark.total_matched > 0 && (
          <section aria-labelledby="enrich-senmayo">
            <h2 id="enrich-senmayo">
              SenMayo in-vivo SASP benchmark ({result.senmayo_benchmark.total_matched} of {result.senmayo_benchmark.panel_size} matched)
            </h2>
            <p>
              Matched <strong>{result.senmayo_benchmark.atlas_matched.length}</strong> SenMayo genes with full mechanistic coverage in HALO's 1,060-gene atlas
              {result.senmayo_benchmark.external_sasp_matched.length > 0 && (
                <> plus <strong>{result.senmayo_benchmark.external_sasp_matched.length}</strong> additional SenMayo SASP markers outside GenAge/CellAge</>
              )} (Saul et al., 2022, CC BY 4.0).
            </p>
            <table className="data-table" aria-labelledby="enrich-senmayo">
              <thead><tr>
                <th scope="col">SenMayo gene</th>
                <th scope="col">Cellular state &amp; class</th>
                <th scope="col">HALO mechanistic &amp; clinical status</th>
              </tr></thead>
              <tbody>
                {result.senmayo_benchmark.atlas_matched.map(g => (
                  <tr key={`sm-in-${g.symbol}`}>
                    <th scope="row"><a href={entityPath(g.id)}>{g.symbol}</a></th>
                    <td><strong>{g.state}</strong>; {g.classification}</td>
                    <td>
                      In HALO atlas ({g.cellage_effect ? `CellAge: ${g.cellage_effect}` : 'GenAge only'})
                      {g.clinical_stage ? `; Open Targets: ${g.clinical_stage === 'APPROVAL' ? 'Approved drug' : g.clinical_stage.replaceAll('_', ' ')}` : ''}
                    </td>
                  </tr>
                ))}
                {result.senmayo_benchmark.external_sasp_matched.map(g => (
                  <tr key={`sm-ext-${g.symbol}`}>
                    <th scope="row">{g.symbol}</th>
                    <td><strong>{g.state}</strong>; {g.classification}</td>
                    <td>SenMayo SASP marker outside GenAge 21 / CellAge 3</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </section>
        )}

        <section aria-labelledby="enrich-senescence">
          <h2 id="enrich-senescence">Senescence polarity and catalogue coverage</h2>
          <EnrichmentTable rows={result.senescence_enrichment} label="Senescence and catalogue enrichment" />
        </section>

        <section aria-labelledby="enrich-processes">
          <h2 id="enrich-processes">Reactome aging processes (14 selected processes)</h2>
          <EnrichmentTable rows={result.process_enrichment.filter(r => r.overlap > 0)} label="Reactome aging process enrichment" emptyText="No matched genes are assigned to the 14 selected Reactome aging processes." />
        </section>

        <section aria-labelledby="enrich-causal">
          <h2 id="enrich-causal">Internal SIGNOR directed causal subnetwork ({result.internal_causal_edges.length})</h2>
          {result.internal_causal_edges.length > 0 ? <>
            <p>Curated human causal signaling edges connecting genes within your input list (plus {countLabel(result.internal_physical_pairs.length, 'internal BioGRID physical association')}).</p>
            <table className="data-table" aria-labelledby="enrich-causal">
              <thead><tr>
                <th scope="col">Directed edge</th>
                <th scope="col">Mechanism and site</th>
                <th scope="col">PubMed support</th>
              </tr></thead>
              <tbody>{result.internal_causal_edges.slice(0, 35).map(edge => <tr key={`${edge.from_id}-${edge.to_id}`}>
                <th scope="row">
                  <a href={genePairPath(edge.from, edge.to)}>{edge.from} to {edge.to}</a>
                  <small><span className={`pol-tag pol-${edge.polarity}`}>{edge.polarity}</span>{edge.direct ? ' direct' : ' indirect'}{edge.in_biogrid ? ', also in BioGRID' : ''}</small>
                </th>
                <td>
                  {edge.mechanisms.length ? edge.mechanisms.join(', ') : edge.effects.join(', ')}
                  {edge.residues.length > 0 && <small>Sites: {edge.residues.slice(0, 4).join(', ')}</small>}
                </td>
                <td>{edge.pmids.slice(0, 3).map((pmid, i) => <span key={pmid}>
                  {i > 0 && ', '}<a href={paperUrl(pmid)} target="_blank" rel="noreferrer">PMID {pmid}</a>
                </span>)}</td>
              </tr>)}</tbody>
            </table>
          </> : <p>No curated SIGNOR causal edges connect pairs inside this gene list ({countLabel(result.internal_physical_pairs.length, 'internal BioGRID physical association')}).</p>}
        </section>

        <section aria-labelledby="enrich-switchpoints">
          <h2 id="enrich-switchpoints">Opposing-senescence Reactome reactions hit ({result.switchpoint_reactions.length})</h2>
          {result.switchpoint_reactions.length > 0 ? <table className="data-table" aria-labelledby="enrich-switchpoints">
            <thead><tr>
              <th scope="col">Reactome reaction</th>
              <th scope="col">Matched genes from your list</th>
              <th scope="col">Reaction polarity</th>
            </tr></thead>
            <tbody>{result.switchpoint_reactions.slice(0, 15).map(rxn => <tr key={rxn.id}>
              <th scope="row">
                <a href={sitePath(`pathway/${rxn.diagram}/#${rxn.glyph}`)}>{rxn.name}</a>
                <small>{rxn.id}</small>
              </th>
              <td>
                {rxn.matched_genes.join(', ')}
                {rxn.matched_induces.length > 0 && rxn.matched_inhibits.length > 0 && <small>Hits both inducing and inhibiting regulators in this reaction.</small>}
              </td>
              <td>{rxn.total_induces} induce, {rxn.total_inhibits} inhibit</td>
            </tr>)}</tbody>
          </table> : <p>No opposing-senescence Reactome reactions match this gene list.</p>}
        </section>

        {result.gap_candidates_hit.length > 0 && <section aria-labelledby="enrich-gaps">
          <h2 id="enrich-gaps">GenAge-only senescence gap candidates in your list ({result.gap_candidates_hit.length})</h2>
          <p>Genes in your list recorded in GenAge Human without a CellAge senescence entry that physically bind and share Reactome reactions with CellAge genes.</p>
          <ul>{result.gap_candidates_hit.map(gap => <li key={gap.id}>
            <a href={entityPath(gap.id)}><strong>{gap.symbol}</strong></a> (GenAge basis: {gap.inclusion_basis}; co-reacts with {countLabel(gap.co_reaction_partners.length, 'CellAge partner')}, e.g. {gap.co_reaction_partners.slice(0, 3).map(p => p.symbol).join(', ')})
          </li>)}</ul>
        </section>}

        <section aria-labelledby="enrich-clinical">
          <h2 id="enrich-clinical">Clinical druggability and ClinVar diseases in matched genes</h2>
          {(() => {
            const clinGenes = result.matched_genes.filter(g => (g.clinical?.clinical_drug_count ?? 0) > 0 || (g.clinical?.clinvar_count ?? 0) > 0);
            if (!clinGenes.length) return <p>No matched genes carry clinical drugs in Open Targets 26.09 or ClinVar clinical conditions.</p>;
            return <table className="data-table" aria-labelledby="enrich-clinical">
              <thead><tr>
                <th scope="col">Gene</th>
                <th scope="col">Open Targets clinical drugs</th>
                <th scope="col">Essentiality &amp; safety</th>
                <th scope="col">ClinVar human conditions</th>
              </tr></thead>
              <tbody>{clinGenes.slice(0, 20).map(g => <tr key={g.id}>
                <th scope="row"><a href={entityPath(g.id)}>{g.symbol}</a></th>
                <td>{g.clinical && g.clinical.clinical_drug_count > 0
                  ? `${g.clinical.max_clinical_stage?.replaceAll('_', ' ') ?? 'Clinical'} (${g.clinical.clinical_drug_count}): ${g.clinical.top_drugs.slice(0, 2).map(d => d.name).join(', ')}`
                  : 'None'}</td>
                <td>{g.clinical?.is_essential === true ? 'Essential' : g.clinical?.is_essential === false ? 'Non-essential' : 'n/a'}; {g.clinical?.safety_liability_count ?? 0} safety flags</td>
                <td>{g.clinical?.clinvar_diseases.slice(0, 2).join('; ') || 'None'}</td>
              </tr>)}</tbody>
            </table>;
          })()}
        </section>

        <section aria-labelledby="enrich-repurposing">
          <h2 id="enrich-repurposing">2-hop compound directional reversibility and repurposing ({result.repurposing_compounds.length})</h2>
          {result.repurposing_compounds.length > 0 ? <>
            <p>Curated SIGNOR 4.0 compounds whose 1-to-2-hop signed causal cascades reach multiple genes in your input list, ordered by predicted downregulation (useful for identifying candidate suppressors of upregulated DEG or SASP lists).</p>
            <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-repurposing">
              <thead><tr>
                <th scope="col">Compound</th>
                <th scope="col">Predicted decreased in list</th>
                <th scope="col">Predicted increased in list</th>
                <th scope="col">Simulate</th>
              </tr></thead>
              <tbody>{result.repurposing_compounds.slice(0, 12).map(cmp => <tr key={cmp.compound}>
                <th scope="row">
                  {cmp.compound}
                  <small>{cmp.targets.map(t => `${t.symbol} (${t.polarity})`).join(', ')}{cmp.drugage ? ` | DrugAge: ${cmp.drugage.name}` : ''}</small>
                </th>
                <td>
                  <strong>{cmp.decreased_genes.length}</strong>
                  {cmp.decreased_genes.length > 0 && <small>{cmp.decreased_genes.join(', ')}</small>}
                </td>
                <td>
                  <strong>{cmp.increased_genes.length}</strong>
                  {cmp.increased_genes.length > 0 && <small>{cmp.increased_genes.join(', ')}</small>}
                </td>
                <td><a href={sitePath(`cascade/?compound=${encodeURIComponent(cmp.compound)}&depth=2`)}>Cascade</a></td>
              </tr>)}</tbody>
            </table></div>
          </> : <p>No curated SIGNOR compound reaches at least two genes in this list across 1-to-2 signed causal hops.</p>}
        </section>

        <section aria-labelledby="enrich-regulators">
          <h2 id="enrich-regulators">Upstream SIGNOR master regulators ({result.upstream_regulators.length})</h2>
          {result.upstream_regulators.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-regulators">
            <thead><tr>
              <th scope="col">Upstream regulator</th>
              <th scope="col">Activates in list</th>
              <th scope="col">Inhibits in list</th>
              <th scope="col">Perturbation</th>
            </tr></thead>
            <tbody>{result.upstream_regulators.slice(0, 12).map(reg => <tr key={reg.id}>
              <th scope="row">
                <a href={entityPath(reg.id)}>{reg.symbol}</a>
                {reg.in_query && <small>Also in input list</small>}
              </th>
              <td>{reg.activates_genes.length > 0 ? `${reg.activates_genes.length}: ${reg.activates_genes.join(', ')}` : '0'}</td>
              <td>{reg.inhibits_genes.length > 0 ? `${reg.inhibits_genes.length}: ${reg.inhibits_genes.join(', ')}` : '0'}</td>
              <td>
                <a href={sitePath(`cascade/?gene=${encodeURIComponent(reg.symbol)}&action=inhibit`)}>Inhibit</a>
                {' | '}
                <a href={sitePath(`cascade/?gene=${encodeURIComponent(reg.symbol)}&action=activate`)}>Activate</a>
              </td>
            </tr>)}</tbody>
          </table></div> : <p>No upstream SIGNOR regulator hits multiple genes in this input list.</p>}
        </section>

        <section aria-labelledby="enrich-chemicals">
          <h2 id="enrich-chemicals">Curated chemical modulators targeting matched genes ({result.chemical_modulators.length})</h2>
          {result.chemical_modulators.length > 0 ? <table className="data-table" aria-labelledby="enrich-chemicals">
            <thead><tr>
              <th scope="col">Compound</th>
              <th scope="col">Human target (SIGNOR)</th>
              <th scope="col">Model-organism lifespan (DrugAge)</th>
            </tr></thead>
            <tbody>{result.chemical_modulators.slice(0, 25).map(chem => <tr key={`${chem.compound}-${chem.gene_id}`}>
              <th scope="row">{chem.compound}<small>{chem.db}: {chem.compound_id}</small></th>
              <td>
                <span className={`pol-tag pol-${chem.polarity}`}>{chem.polarity}</span>{' '}
                <a href={entityPath(chem.gene_id)}>{chem.gene}</a>
                {chem.pmids[0] && <small><a href={paperUrl(chem.pmids[0])} target="_blank" rel="noreferrer">PMID {chem.pmids[0]}</a></small>}
              </td>
              <td>{chem.drugage
                ? `${chem.drugage.name}: ${chem.drugage.significant_increases}/${chem.drugage.assays} sig+ assays (${chem.drugage.species.slice(0, 3).join(', ')})`
                : 'Not in DrugAge'}</td>
            </tr>)}</tbody>
          </table> : <p>No curated SIGNOR chemical modulators match these genes.</p>}
        </section>
      </>}
    </div>}
  </div>;
}

function EnrichmentTable({ rows, label, emptyText = 'No overlaps.' }: { rows: EnrichmentRow[]; label: string; emptyText?: string }) {
  if (!rows.length) return <p>{emptyText}</p>;
  return <table className="data-table" aria-label={label}>
    <thead><tr>
      <th scope="col">Category</th>
      <th scope="col">Overlap</th>
      <th scope="col">Fold</th>
      <th scope="col">p-value</th>
      <th scope="col">BH-FDR</th>
      <th scope="col">Matched genes</th>
    </tr></thead>
    <tbody>{rows.map(row => <tr key={row.id}>
      <th scope="row">{row.name}</th>
      <td>{row.overlap} / {row.background}</td>
      <td>{row.fold_enrichment.toFixed(2)}x</td>
      <td>{formatP(row.p_value)}</td>
      <td>{formatP(row.fdr)}</td>
      <td>{row.genes.length ? row.genes.slice(0, 12).map((sym, i) => <span key={sym}>
        {i > 0 && ', '}<a href={entityPath('gene:' + sym.toLowerCase())}>{sym}</a>
      </span>) : 'None'}{row.genes.length > 12 ? ` (+${row.genes.length - 12})` : ''}</td>
    </tr>)}</tbody>
  </table>;
}
