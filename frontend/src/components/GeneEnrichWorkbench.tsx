import { useEffect, useMemo, useRef, useState, type ChangeEvent } from 'react';
import { api, type CrossSourceIndex, type MapSnapshot } from '../lib/api';
import { countLabel } from '../lib/assays';
import {
  parseDegTable,
  SAMPLE_DESEQ2_CSV,
  splitDegSignature,
  type ParsedDegTable,
} from '../lib/degParser';
import { downloadText } from '../lib/download';
import {
  computeBidirectionalSignature,
  computeGeneSetEnrichment,
  computeMultiOmicEnrichment,
  parseGeneInput,
  type EnrichmentRow,
} from '../lib/enrichment';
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

const signaturePresets: { label: string; up: string; down: string }[] = [
  {
    label: 'Replicative senescence & SASP (14 Up / 14 Down)',
    up: 'CDKN2A, CDKN1A, TP53, IL6, IL1A, SERPINE1, IGFBP7, TNF, NFKB1, RELA, MAPK14, TGFB1, GDF15, CCL2',
    down: 'CDK2, CDK1, CCNA2, CCNB1, E2F1, PCNA, BRCA1, RAD51, BLM, EZH2, FOXM1, MYC, TERT, SIRT1',
  },
  {
    label: 'mTOR hyperactivation vs autophagy (10 Up / 10 Down)',
    up: 'MTOR, RPTOR, RPS6KB1, AKT1, IGF1R, IL6, STAT3, NFKB1, TNF, SERPINE1',
    down: 'ULK1, BECN1, FOXO3, FOXO1, SIRT1, PRKAA2, PRKAA1, ATG5, ATG7, PPARGC1A',
  },
  {
    label: 'Genomic instability & telomere attrition (10 Up / 10 Down)',
    up: 'ATM, ATR, CHEK2, TP53, CDKN1A, BAX, BBC3, GADD45A, H2AFX, MAPK14',
    down: 'TERT, TERC, DKC1, WRN, BLM, BRCA1, BRCA2, RAD51, XRCC6, SIRT6',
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
  const [tab, setTab] = useState<'single' | 'signature'>('single');
  const [singleView, setSingleView] = useState<'enrichment' | 'drugs' | 'network' | 'clinical'>('enrichment');
  const [sigView, setSigView] = useState<'compounds' | 'regulators' | 'enrichment'>('compounds');
  const [input, setInput] = useState('');
  const [submitted, setSubmitted] = useState<string[]>([]);
  const [upInput, setUpInput] = useState('');
  const [downInput, setDownInput] = useState('');
  const [submittedSig, setSubmittedSig] = useState<{ up: string[]; down: string[] } | null>(null);
  const fileInputRef = useRef<HTMLInputElement>(null);
  const [degFile, setDegFile] = useState<{ name: string; table: ParsedDegTable } | null>(null);
  const [degError, setDegError] = useState('');
  const [degGeneCol, setDegGeneCol] = useState(0);
  const [degLfcCol, setDegLfcCol] = useState(1);
  const [degPCol, setDegPCol] = useState(-1);
  const [minAbsLfc, setMinAbsLfc] = useState(0.5);
  const [maxPadj, setMaxPadj] = useState(0.05);
  const [demoNote, setDemoNote] = useState<{ text: string; cite: string; doi: string } | null>(null);

  const loadDemoGeneList = async () => {
    try {
      const resp = await fetch(sitePath('demo/saul2022_senmayo_sasp.txt'));
      const raw = resp.ok ? await resp.text() : examples[3].genes;
      const genesOnly = parseGeneInput(raw).join(', ');
      runAnalysis(genesOnly);
    } catch {
      runAnalysis(examples[3].genes);
    }
    setDemoNote({
      text: 'Demo loaded: Complete 125-gene human SenMayo in-vivo senescence and SASP panel (verbatim from data/sources/senmayo_human.tsv).',
      cite: 'Saul et al. (2022), Nature Communications 13:4827 (CC BY 4.0)',
      doi: '10.1038/s41467-022-32552-1',
    });
  };

  const loadDemoDesEq2 = async () => {
    try {
      const resp = await fetch(sitePath('demo/peters2015_human_blood_aging_deg.csv'));
      const text = resp.ok ? await resp.text() : SAMPLE_DESEQ2_CSV;
      loadDegText('peters2015_human_blood_aging_deg.csv', text);
    } catch {
      loadDegText('sample_deseq2_aging.csv', SAMPLE_DESEQ2_CSV);
    }
    setDemoNote({
      text: 'Demo loaded: 122 Bonferroni-replicated human whole-blood aging DEGs (N=14,983; 54 Up, 68 Down, verbatim meta-analysis Z-scores and p-values).',
      cite: 'Peters et al. (2015), Nature Communications 6:8570 (CC BY 4.0)',
      doi: '10.1038/ncomms9570',
    });
  };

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
    if (params.get('mode') === 'signature') {
      setTab('signature');
      const u = params.get('up')?.trim() ?? '';
      const d = params.get('down')?.trim() ?? '';
      if (u || d) {
        setUpInput(u);
        setDownInput(d);
        setSubmittedSig({ up: parseGeneInput(u), down: parseGeneInput(d) });
      }
    } else {
      const initial = params.get('genes')?.trim();
      if (initial) {
        setInput(initial);
        setSubmitted(parseGeneInput(initial));
      }
    }
    return () => { active = false; };
  }, []);

  const switchTab = (next: 'single' | 'signature') => {
    setTab(next);
    const url = new URL(location.href);
    if (next === 'signature') url.searchParams.set('mode', 'signature');
    else url.searchParams.delete('mode');
    history.replaceState(null, '', url);
  };

  const runAnalysis = (text: string) => {
    const parsed = parseGeneInput(text);
    setInput(text);
    setSubmitted(parsed);
    const url = new URL(location.href);
    url.searchParams.delete('mode');
    if (parsed.length && parsed.length <= 60) url.searchParams.set('genes', parsed.join(','));
    else url.searchParams.delete('genes');
    history.replaceState(null, '', url);
  };

  const runSignature = (uText: string, dText: string) => {
    const up = parseGeneInput(uText);
    const down = parseGeneInput(dText);
    setUpInput(uText);
    setDownInput(dText);
    setSubmittedSig(up.length || down.length ? { up, down } : null);
    const url = new URL(location.href);
    url.searchParams.set('mode', 'signature');
    if (up.length && up.length <= 40) url.searchParams.set('up', up.join(','));
    else url.searchParams.delete('up');
    if (down.length && down.length <= 40) url.searchParams.set('down', down.join(','));
    else url.searchParams.delete('down');
    history.replaceState(null, '', url);
  };

  const degPreview = useMemo(() => {
    if (!degFile) return null;
    return splitDegSignature(degFile.table, {
      geneCol: degGeneCol,
      lfcCol: degLfcCol,
      pCol: degPCol,
      minAbsLfc,
      maxPadj,
    });
  }, [degFile, degGeneCol, degLfcCol, degPCol, minAbsLfc, maxPadj]);

  const loadDegText = (name: string, raw: string) => {
    const parsed = parseDegTable(raw);
    if ('error' in parsed) {
      setDegError(parsed.error);
      setDegFile(null);
      return;
    }
    setDegError('');
    setDegFile({ name, table: parsed });
    setDegGeneCol(parsed.detectedGeneCol);
    setDegLfcCol(parsed.detectedLfcCol);
    setDegPCol(parsed.detectedPCol);
    const split = splitDegSignature(parsed, {
      geneCol: parsed.detectedGeneCol,
      lfcCol: parsed.detectedLfcCol,
      pCol: parsed.detectedPCol,
      minAbsLfc,
      maxPadj,
    });
    if (split.up.length > 0 || split.down.length > 0) {
      runSignature(split.up.join(', '), split.down.join(', '));
    }
  };

  const handleDegFileChange = (e: ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = () => {
      loadDegText(file.name, String(reader.result ?? ''));
    };
    reader.onerror = () => setDegError('Unable to read the selected file.');
    reader.readAsText(file);
    e.target.value = '';
  };

  const result = useMemo(
    () => (cross && submitted.length ? computeGeneSetEnrichment(submitted, cross, map) : undefined),
    [cross, map, submitted],
  );

  const sigResult = useMemo(
    () => (cross && submittedSig ? computeBidirectionalSignature(submittedSig.up, submittedSig.down, cross, map) : undefined),
    [cross, map, submittedSig],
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
    <div className="enrich-tabs" role="tablist" aria-label="Enrichment analysis mode">
      <button type="button" role="tab" aria-selected={tab === 'single'} onClick={() => switchTab('single')}>
        Single gene list
      </button>
      <button type="button" role="tab" aria-selected={tab === 'signature'} onClick={() => switchTab('signature')}>
        Bidirectional DEG signature (Up + Down)
      </button>
    </div>

    {tab === 'single' ? <>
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
        <button
          type="button"
          className="demo-btn"
          disabled={!cross}
          title="Load the published 125-gene human SenMayo SASP panel (Saul et al. 2022)"
          onClick={() => void loadDemoGeneList()}
        >
          Try demo data
        </button>
        <a className="example-btn" href={sitePath('demo/saul2022_senmayo_sasp.txt')} download="saul2022_senmayo_sasp.txt">
          Download SenMayo demo (.txt)
        </a>
        {submitted.length > 0 && <button type="button" onClick={() => { setDemoNote(null); runAnalysis(''); }}>Clear</button>}
        <span className="enrich-examples-label">Examples:</span>
        {examples.map(ex => (
          <button key={ex.label} type="button" className="example-btn" disabled={!cross} onClick={() => { setDemoNote(null); runAnalysis(ex.genes); }}>
            {ex.label}
          </button>
        ))}
      </div>
    </form>
    {demoNote && (
      <div className="demo-banner" role="status">
        <span>
          {demoNote.text} Source: {demoNote.cite},{' '}
          <a href={`https://doi.org/${demoNote.doi}`} target="_blank" rel="noopener noreferrer">doi:{demoNote.doi}</a>.
        </span>
        <button type="button" onClick={() => setDemoNote(null)}>Dismiss</button>
      </div>
    )}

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
        <div className="sub-tabs" role="tablist" aria-label="Enrichment results">
          <button type="button" role="tab" aria-selected={singleView === 'enrichment'} onClick={() => setSingleView('enrichment')}>
            Enrichment &amp; SASP
          </button>
          <button type="button" role="tab" aria-selected={singleView === 'drugs'} onClick={() => setSingleView('drugs')}>
            Drugs &amp; regulators ({result.repurposing_compounds.length})
          </button>
          <button type="button" role="tab" aria-selected={singleView === 'network'} onClick={() => setSingleView('network')}>
            Causal network ({result.internal_causal_edges.length})
          </button>
          <button type="button" role="tab" aria-selected={singleView === 'clinical'} onClick={() => setSingleView('clinical')}>
            Clinical &amp; direct chemicals
          </button>
        </div>

        {singleView === 'enrichment' && <>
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
            <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-senmayo">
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
            </table></div>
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

        {cross && <section aria-labelledby="enrich-multiomic">
          <h2 id="enrich-multiomic">Multi-omic human aging &amp; druggability overlap</h2>
          <p>Exact Fisher enrichment across HALO&apos;s 1,060-gene atlas for circulating plasma biomarkers, human blood and brain aging mRNA, DNA methylation mortality and clock CpGs, causal aging genetics, AlphaFold v6 structural order and clinical druggability.</p>
          <EnrichmentTable
            rows={computeMultiOmicEnrichment(cross, result.matched_genes.map(g => g.symbol))}
            label="Multi-omic human aging and biomarker enrichment"
            emptyText="No multi-omic aging biomarker overlaps for this gene list."
          />
        </section>}
        </>}

        {singleView === 'network' && <>
        <section aria-labelledby="enrich-causal">
          <h2 id="enrich-causal">Internal SIGNOR directed causal subnetwork ({result.internal_causal_edges.length})</h2>
          {result.internal_causal_edges.length > 0 ? <>
            <p>Curated human causal signaling edges connecting genes within your input list (plus {countLabel(result.internal_physical_pairs.length, 'internal BioGRID physical association')}).</p>
            <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-causal">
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
            </table></div>
          </> : <p>No curated SIGNOR causal edges connect pairs inside this gene list ({countLabel(result.internal_physical_pairs.length, 'internal BioGRID physical association')}).</p>}
        </section>

        <section aria-labelledby="enrich-switchpoints">
          <h2 id="enrich-switchpoints">Opposing-senescence Reactome reactions hit ({result.switchpoint_reactions.length})</h2>
          {result.switchpoint_reactions.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-switchpoints">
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
          </table></div> : <p>No opposing-senescence Reactome reactions match this gene list.</p>}
        </section>

        {result.gap_candidates_hit.length > 0 && <section aria-labelledby="enrich-gaps">
          <h2 id="enrich-gaps">GenAge-only senescence gap candidates in your list ({result.gap_candidates_hit.length})</h2>
          <p>Genes in your list recorded in GenAge Human without a CellAge senescence entry that physically bind and share Reactome reactions with CellAge genes.</p>
          <ul>{result.gap_candidates_hit.map(gap => <li key={gap.id}>
            <a href={entityPath(gap.id)}><strong>{gap.symbol}</strong></a> (GenAge basis: {gap.inclusion_basis}; co-reacts with {countLabel(gap.co_reaction_partners.length, 'CellAge partner')}, e.g. {gap.co_reaction_partners.slice(0, 3).map(p => p.symbol).join(', ')})
          </li>)}</ul>
        </section>}
        </>}

        {singleView === 'clinical' && <>
        <section aria-labelledby="enrich-clinical">
          <h2 id="enrich-clinical">Clinical druggability and ClinVar diseases in matched genes</h2>
          {(() => {
            const clinGenes = result.matched_genes.filter(g => (g.clinical?.clinical_drug_count ?? 0) > 0 || (g.clinical?.clinvar_count ?? 0) > 0);
            if (!clinGenes.length) return <p>No matched genes carry clinical drugs in Open Targets 26.09 or ClinVar clinical conditions.</p>;
            return <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-clinical">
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
            </table></div>;
          })()}
        </section>
        <section aria-labelledby="enrich-chemicals">
          <h2 id="enrich-chemicals">Curated chemical modulators targeting matched genes ({result.chemical_modulators.length})</h2>
          {result.chemical_modulators.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-chemicals">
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
          </table></div> : <p>No curated SIGNOR chemical modulators match these genes.</p>}
        </section>
        </>}

        {singleView === 'drugs' && <>
        <section aria-labelledby="enrich-repurposing">
          <h2 id="enrich-repurposing">2-hop compound directional reversibility and repurposing ({result.repurposing_compounds.length})</h2>
          {result.repurposing_compounds.length > 0 ? <>
            <p>Curated SIGNOR 4.0 compounds whose 1-to-2-hop signaling paths reach multiple genes in your input list, ordered by predicted downregulation (useful for identifying candidate suppressors of upregulated DEG or SASP lists).</p>
            <div className="table-scroll"><table className="data-table" aria-labelledby="enrich-repurposing">
              <thead><tr>
                <th scope="col">Compound</th>
                <th scope="col">Predicted decreased in list</th>
                <th scope="col">Predicted increased in list</th>
                <th scope="col">Signaling</th>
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
                <td><a href={sitePath(`cascade/?compound=${encodeURIComponent(cmp.compound)}&depth=2`)}>View signaling</a></td>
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
              <th scope="col">Direction</th>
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
        </>}
      </>}
    </div>}
    </> : <>
      <form className="enrich-form" onSubmit={e => { e.preventDefault(); runSignature(upInput, downInput); }}>
        <div className="deg-import-bar" aria-label="Browser-local DEG CSV or TSV import">
          <div className="deg-import-head">
            <input
              ref={fileInputRef}
              type="file"
              accept=".csv,.tsv,.txt,text/csv,text/tab-separated-values,text/plain"
              aria-label="Import DESeq2, edgeR or Scanpy DEG table (CSV or TSV)"
              onChange={handleDegFileChange}
              hidden
            />
            <button
              type="button"
              className="example-btn"
              disabled={!cross}
              onClick={() => fileInputRef.current?.click()}
            >
              Import DEG table (CSV / TSV)
            </button>
            <button
              type="button"
              className="demo-btn"
              disabled={!cross}
              title="Load the published Peters et al. (2015) N=14,983 human whole-blood aging DEG CSV"
              onClick={() => void loadDemoDesEq2()}
            >
              Try demo data
            </button>
            <button
              type="button"
              className="example-btn"
              disabled={!cross}
              onClick={() => loadDegText('sample_deseq2_aging.csv', SAMPLE_DESEQ2_CSV)}
            >
              Load sample DESeq2 CSV
            </button>
            <a className="example-btn" href={sitePath('demo/peters2015_human_blood_aging_deg.csv')} download="peters2015_human_blood_aging_deg.csv">
              Download Peters 2015 CSV
            </a>
            <span className="deg-privacy-note">Parsed locally in your browser (DESeq2, edgeR, limma, Scanpy; no server upload).</span>
          </div>
          {demoNote && (
            <div className="demo-banner" role="status">
              <span>
                {demoNote.text} Source: {demoNote.cite},{' '}
                <a href={`https://doi.org/${demoNote.doi}`} target="_blank" rel="noopener noreferrer">doi:{demoNote.doi}</a>.
              </span>
              <button type="button" onClick={() => setDemoNote(null)}>Dismiss</button>
            </div>
          )}
          {degError && <p className="deg-error" role="alert">{degError}</p>}
          {degFile && degPreview && (
            <div className="deg-config">
              <div className="deg-config-meta">
                <strong>{degFile.name}</strong> ({degPreview.totalRows} rows):{' '}
                <strong>{degPreview.up.length} Up</strong>, <strong>{degPreview.down.length} Down</strong> pass cutoffs.
                <button
                  type="button"
                  className="deg-clear-btn"
                  onClick={() => { setDegFile(null); setDegError(''); }}
                >
                  Close file
                </button>
              </div>
              <div className="deg-config-controls">
                <label>
                  Gene
                  <select value={degGeneCol} onChange={e => setDegGeneCol(Number(e.target.value))}>
                    {degFile.table.headers.map((h, i) => <option key={`g-${i}`} value={i}>{h}</option>)}
                  </select>
                </label>
                <label>
                  log2FC
                  <select value={degLfcCol} onChange={e => setDegLfcCol(Number(e.target.value))}>
                    {degFile.table.headers.map((h, i) => <option key={`l-${i}`} value={i}>{h}</option>)}
                  </select>
                </label>
                <label>
                  FDR / p-val
                  <select value={degPCol} onChange={e => setDegPCol(Number(e.target.value))}>
                    <option value={-1}>None (ignore p-val)</option>
                    {degFile.table.headers.map((h, i) => <option key={`p-${i}`} value={i}>{h}</option>)}
                  </select>
                </label>
                <label>
                  |log2FC| &gt;=
                  <input
                    type="number"
                    step="0.1"
                    min="0"
                    max="10"
                    value={minAbsLfc}
                    onChange={e => setMinAbsLfc(Math.max(0, Number(e.target.value) || 0))}
                  />
                </label>
                {degPCol >= 0 && (
                  <label>
                    FDR &lt;=
                    <input
                      type="number"
                      step="0.01"
                      min="0"
                      max="1"
                      value={maxPadj}
                      onChange={e => setMaxPadj(Math.min(1, Math.max(0, Number(e.target.value) || 0.05)))}
                    />
                  </label>
                )}
                <button
                  type="button"
                  disabled={!cross || (degPreview.up.length === 0 && degPreview.down.length === 0)}
                  onClick={() => runSignature(degPreview.up.join(', '), degPreview.down.join(', '))}
                >
                  Apply cutoffs
                </button>
              </div>
            </div>
          )}
        </div>
        <div className="sig-inputs">
          <div>
            <label htmlFor="sig-up-input">Up-regulated genes (e.g. increased in aging or senescence)</label>
            <textarea
              id="sig-up-input"
              rows={4}
              placeholder="e.g. CDKN2A, CDKN1A, IL6, SERPINE1, TNF, NFKB1, MAPK14"
              value={upInput}
              onChange={e => setUpInput(e.target.value)}
              spellCheck={false}
            />
          </div>
          <div>
            <label htmlFor="sig-down-input">Down-regulated genes (e.g. reduced in aging or senescence)</label>
            <textarea
              id="sig-down-input"
              rows={4}
              placeholder="e.g. CDK2, CCNA2, BRCA1, RAD51, FOXO3, SIRT1, BECN1, TERT"
              value={downInput}
              onChange={e => setDownInput(e.target.value)}
              spellCheck={false}
            />
          </div>
        </div>
        <div className="enrich-controls">
          <button type="submit" disabled={!cross || (!upInput.trim() && !downInput.trim())}>Analyze bidirectional signature</button>
          {submittedSig && <button type="button" onClick={() => runSignature('', '')}>Clear</button>}
          <span className="enrich-examples-label">Signature presets:</span>
          {signaturePresets.map(ex => (
            <button key={ex.label} type="button" className="example-btn" disabled={!cross} onClick={() => runSignature(ex.up, ex.down)}>
              {ex.label}
            </button>
          ))}
        </div>
      </form>

      {!cross && <p role="status">Loading HALO atlas index…</p>}

      {sigResult && <div className="enrich-results" aria-live="polite">
        <div className="enrich-summary-bar">
          <div>
            <p className="enrich-status" role="status">
              Matched <strong>{sigResult.summary.up_matched}</strong> of {sigResult.summary.up_input} Up-regulated and{' '}
              <strong>{sigResult.summary.down_matched}</strong> of {sigResult.summary.down_input} Down-regulated genes in HALO.
            </p>
            <p className="enrich-method">
              Mechanistic bidirectional scoring counts compounds predicted via 1-to-2-hop SIGNOR 4.0 cascades to decrease Up-list genes AND increase Down-list genes (net reversal = total reversed minus total aggravated).
            </p>
            {sigResult.summary.overlap_excluded.length > 0 && (
              <p className="enrich-unmatched">Excluded ambiguous genes present in both lists: {sigResult.summary.overlap_excluded.join(', ')}</p>
            )}
          </div>
          <div className="enrich-actions">
            <button type="button" onClick={() => downloadText(JSON.stringify(sigResult, null, 2) + '\n', 'application/json', 'halo-bidirectional-signature.json')}>Download report (JSON)</button>
          </div>
        </div>

        <div className="sub-tabs" role="tablist" aria-label="Signature results">
          <button type="button" role="tab" aria-selected={sigView === 'compounds'} onClick={() => setSigView('compounds')}>
            Compound reversal ({sigResult.reversing_compounds.length})
          </button>
          <button type="button" role="tab" aria-selected={sigView === 'regulators'} onClick={() => setSigView('regulators')}>
            Master regulators ({sigResult.master_regulators.length})
          </button>
          <button type="button" role="tab" aria-selected={sigView === 'enrichment'} onClick={() => setSigView('enrichment')}>
            Up vs Down enrichment
          </button>
        </div>

        {sigView === 'compounds' && <section aria-labelledby="sig-compounds">
          <h2 id="sig-compounds">Bidirectional 2-hop causal compound reversal ({sigResult.reversing_compounds.length})</h2>
          {sigResult.reversing_compounds.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="sig-compounds">
            <thead><tr>
              <th scope="col">Compound</th>
              <th scope="col">Net reversal</th>
              <th scope="col">Reverses Up (decreases)</th>
              <th scope="col">Reverses Down (increases)</th>
              <th scope="col">Aggravates (same direction)</th>
              <th scope="col">Simulate</th>
            </tr></thead>
            <tbody>{sigResult.reversing_compounds.slice(0, 15).map(cmp => <tr key={cmp.compound}>
              <th scope="row">
                {cmp.compound}
                {cmp.bidirectional && <span className="pol-tag pol-activates" style={{ marginLeft: '6px' }}>2-sided</span>}
                <small>{cmp.targets.map(t => `${t.symbol} (${t.polarity})`).join(', ')}{cmp.drugage ? ` | DrugAge: ${cmp.drugage.name}` : ''}</small>
              </th>
              <td>
                <strong>{cmp.net_reversal > 0 ? `+${cmp.net_reversal}` : cmp.net_reversal}</strong>
                <small>{cmp.total_reversed} rev / {cmp.total_aggravated} agg</small>
              </td>
              <td>
                <strong>{cmp.reverses_up.length}</strong>
                {cmp.reverses_up.length > 0 && <small>{cmp.reverses_up.join(', ')}</small>}
              </td>
              <td>
                <strong>{cmp.reverses_down.length}</strong>
                {cmp.reverses_down.length > 0 && <small>{cmp.reverses_down.join(', ')}</small>}
              </td>
              <td>
                <strong>{cmp.total_aggravated}</strong>
                {(cmp.aggravates_up.length > 0 || cmp.aggravates_down.length > 0) && (
                  <small>{[...cmp.aggravates_up.map(g => `${g} (up)`), ...cmp.aggravates_down.map(g => `${g} (down)`)].join(', ')}</small>
                )}
              </td>
              <td><a href={sitePath(`cascade/?compound=${encodeURIComponent(cmp.compound)}&depth=2`)}>Cascade</a></td>
            </tr>)}</tbody>
          </table></div> : <p>No curated SIGNOR compound reverses at least two signature genes across 1-to-2 causal hops.</p>}
        </section>}

        {sigView === 'regulators' && <section aria-labelledby="sig-regulators">
          <h2 id="sig-regulators">Bidirectional upstream SIGNOR master switch regulators ({sigResult.master_regulators.length})</h2>
          {sigResult.master_regulators.length > 0 ? <div className="table-scroll"><table className="data-table" aria-labelledby="sig-regulators">
            <thead><tr>
              <th scope="col">Regulator</th>
              <th scope="col">Role &amp; net score</th>
              <th scope="col">Causal alignment with signature</th>
              <th scope="col">Recommended test</th>
            </tr></thead>
            <tbody>{sigResult.master_regulators.slice(0, 15).map(reg => <tr key={reg.id}>
              <th scope="row">
                <a href={entityPath(reg.id)}>{reg.symbol}</a>
                {reg.bidirectional && <small><span className="pol-tag pol-activates">2-sided switch</span></small>}
              </th>
              <td>
                <span className={`pol-tag ${reg.role === 'signature_driver' ? 'pol-inhibits' : 'pol-activates'}`}>
                  {reg.role === 'signature_driver' ? 'Signature driver' : 'Protective repressor'}
                </span>
                <small>Net {reg.net_alignment} ({reg.driver_score} driver vs {reg.repressor_score} repressor)</small>
              </td>
              <td>
                {reg.role === 'signature_driver' ? <>
                  {reg.activates_up.length > 0 && <div>Activates Up: {reg.activates_up.join(', ')}</div>}
                  {reg.inhibits_down.length > 0 && <div>Inhibits Down: {reg.inhibits_down.join(', ')}</div>}
                </> : <>
                  {reg.inhibits_up.length > 0 && <div>Inhibits Up: {reg.inhibits_up.join(', ')}</div>}
                  {reg.activates_down.length > 0 && <div>Activates Down: {reg.activates_down.join(', ')}</div>}
                </>}
              </td>
              <td>
                <a href={sitePath(`cascade/?gene=${encodeURIComponent(reg.symbol)}&action=${reg.recommended_action}`)}>
                  {reg.recommended_action === 'inhibit' ? `Inhibit ${reg.symbol}` : `Activate ${reg.symbol}`}
                </a>
              </td>
            </tr>)}</tbody>
          </table></div> : <p>No upstream SIGNOR regulator aligns with at least two signature genes.</p>}
        </section>}

        {sigView === 'enrichment' && <>
        <section aria-labelledby="sig-up-enr">
          <h2 id="sig-up-enr">Up-regulated arm enrichment ({sigResult.summary.up_matched} genes)</h2>
          <EnrichmentTable rows={sigResult.up_enrichment.senescence.filter(r => r.overlap > 0)} label="Up-regulated senescence enrichment" emptyText="No matched up-regulated genes." />
          {sigResult.up_enrichment.processes.length > 0 && <>
            <h3>Up-regulated Reactome hallmarks</h3>
            <EnrichmentTable rows={sigResult.up_enrichment.processes} label="Up-regulated Reactome hallmark enrichment" />
          </>}
        </section>

        <section aria-labelledby="sig-down-enr">
          <h2 id="sig-down-enr">Down-regulated arm enrichment ({sigResult.summary.down_matched} genes)</h2>
          <EnrichmentTable rows={sigResult.down_enrichment.senescence.filter(r => r.overlap > 0)} label="Down-regulated senescence enrichment" emptyText="No matched down-regulated genes." />
          {sigResult.down_enrichment.processes.length > 0 && <>
            <h3>Down-regulated Reactome hallmarks</h3>
            <EnrichmentTable rows={sigResult.down_enrichment.processes} label="Down-regulated Reactome hallmark enrichment" />
          </>}
        </section>

        {cross && (() => {
          const sigSyms = [...new Set([
            ...sigResult.up_enrichment.senescence.flatMap(r => r.genes),
            ...sigResult.down_enrichment.senescence.flatMap(r => r.genes),
            ...sigResult.up_enrichment.processes.flatMap(r => r.genes),
            ...sigResult.down_enrichment.processes.flatMap(r => r.genes),
          ])];
          return <section aria-labelledby="sig-multiomic">
            <h2 id="sig-multiomic">Combined signature multi-omic human aging overlap</h2>
            <EnrichmentTable
              rows={computeMultiOmicEnrichment(cross, sigSyms)}
              label="Signature multi-omic human aging enrichment"
              emptyText="No multi-omic aging biomarker overlaps for this signature."
            />
          </section>;
        })()}
        </>}
      </div>}
    </>}
  </div>;
}

function EnrichmentTable({ rows, label, emptyText = 'No overlaps.' }: { rows: EnrichmentRow[]; label: string; emptyText?: string }) {
  if (!rows.length) return <p>{emptyText}</p>;
  return <div className="table-scroll"><table className="data-table" aria-label={label}>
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
  </table></div>;
}
