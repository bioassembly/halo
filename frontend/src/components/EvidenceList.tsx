import type { Evidence } from '../lib/api';

export default function EvidenceList({ evidence }: { evidence: Evidence[] }) {
  return <ul>{evidence.map((e, i) => <li key={i}>
    <strong>{e.source}</strong>{e.summary && <p>{e.summary}</p>}{e.quote && <blockquote>{e.quote}</blockquote>}
    <p>{[e.publication_author, e.species, e.experimental_method ?? e.study_type?.replaceAll('_', ' '), e.throughput,
      e.senescence_type && 'Senescence type: ' + e.senescence_type,
      e.cancer_cell && 'Cancer cell: ' + e.cancer_cell].filter(Boolean).join(', ')}</p>
    {e.url && /^https?:\/\//i.test(e.url) && <a href={e.url} target="_blank" rel="noreferrer">Source</a>}{' '}
    {e.pmid && <a href={'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(e.pmid) + '/'} target="_blank" rel="noreferrer">PMID {e.pmid}</a>}
    {e.doi && <a href={'https://doi.org/' + encodeURI(e.doi)} target="_blank" rel="noreferrer"> DOI {e.doi}</a>}
    {e.source_id && <> <small>BioGRID record {e.source_id}</small></>}
  </li>)}</ul>;
}
