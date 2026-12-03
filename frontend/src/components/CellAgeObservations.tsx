import { useEffect, useState } from 'react';
import { api, type Evidence } from '../lib/api';
import { entityPath } from '../lib/site';
import type { MapLink } from '../lib/graphLayout';

type Observation = { id: string; row: Evidence };

export default function CellAgeObservations({ record }: { record: MapLink }) {
  const [rows, setRows] = useState<Observation[]>();
  const [failed, setFailed] = useState(false);
  useEffect(() => {
    let current = true;
    api.entity(record.from).then(detail => {
      if (!current) return;
      const rows = detail.relations.filter(r => r.extraction_method === 'cellage_release'
        && r.from === record.from && r.to === record.to && r.type === record.type)
        .flatMap(r => r.evidence.map(row => ({ id: r.id, row })));
      setRows(rows);
    }).catch(() => { if (current) setFailed(true); });
    return () => { current = false; };
  }, [record]);

  if (failed || rows?.length === 0) return <p role="status">Unable to load the CellAge observations.</p>;
  if (!rows) return <p role="status">Loading CellAge observations…</p>;
  const studies = new Map<string, Observation[]>();
  for (const observation of rows) {
    const pmid = observation.row.pmid ?? '';
    if (!studies.has(pmid)) studies.set(pmid, []);
    studies.get(pmid)!.push(observation);
  }
  const papers = studies.size - Number(studies.has(''));
  const sources = [...new Set(rows.flatMap(({ row }) => row.source ?? []))];
  return <>
    <p role="status">{rows.length} {rows.length === 1 ? 'observation' : 'observations'} from {papers} {papers === 1 ? 'paper' : 'papers'}.</p>
    <table className="data-table cellage-table" aria-label="CellAge observations">
      <caption>{sources.join(', ')}</caption>
      <thead><tr><th scope="col">Study</th><th scope="col">Reported effect</th><th scope="col">Cell context</th></tr></thead>
      {[...studies].map(([pmid, observations]) => <tbody key={pmid}>
        {observations.map(({ id, row }, i) => <tr key={id + '-' + i}>
          {i === 0 && <th scope="rowgroup" rowSpan={observations.length}>{pmid
            ? <a href={'https://pubmed.ncbi.nlm.nih.gov/' + encodeURIComponent(pmid) + '/'}>PMID {pmid}</a>
            : 'PMID unavailable'}</th>}
          <td>{row.reported_effect ?? 'Unspecified'}</td>
          <td><a href={entityPath(record.from, id)}>{row.senescence_type ?? 'Unspecified type'}</a>
            {row.cancer_cell && <span>{row.cancer_cell === 'Yes' ? 'Cancer cells' : row.cancer_cell === 'No' ? 'Non-cancer cells' : row.cancer_cell}</span>}</td>
        </tr>)}
      </tbody>)}
    </table>
  </>;
}
