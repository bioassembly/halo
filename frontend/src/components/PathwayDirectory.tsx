import { useEffect, useState } from 'react';
import { assignedGenes, pathwayFamilies, pathways, pathwayUrl, reactionUrl, release } from '../lib/atlasPathways';
import diagrams from '../data/pathways.json';
import { sitePath } from '../lib/site';

const excerpts = new Map(diagrams.pathways.map(pathway => [pathway.reactome, pathway.id]));

export default function PathwayDirectory() {
  const [query, setQuery] = useState('');
  const [family, setFamily] = useState('');
  useEffect(() => {
    const restore = () => {
      const params = new URLSearchParams(location.search);
      setQuery(params.get('q') ?? '');
      const id = params.get('process') ?? '';
      setFamily(pathwayFamilies.some(({ root }) => root.id === id) ? id : '');
    };
    restore();
    window.addEventListener('popstate', restore);
    return () => window.removeEventListener('popstate', restore);
  }, []);
  const filter = (text: string, process: string) => {
    setQuery(text);
    setFamily(process);
    const params = new URLSearchParams({ view: 'pathways' });
    if (text) params.set('q', text);
    if (process) params.set('process', process);
    history.replaceState(null, '', '?' + params);
  };
  const term = query.trim().toLowerCase();
  const filtered = pathways.filter(pathway => (!family || pathway.topics.includes(family))
    && [pathway.name, pathway.id].some(value => value.toLowerCase().includes(term)));
  return <section className="pathway-panel pathway-directory" aria-labelledby="pathway-index-title">
    <div className="pathway-toolbar"><div><h2 id="pathway-index-title">Reactome pathway directory</h2>
      <p>Release {release} covers {assignedGenes.size} atlas genes across {pathwayFamilies.length} selected human processes. <a href={sitePath('reactions/')}>Search pathway reactions</a></p>
    </div></div>
    <div className="directory-controls">
      <div><label htmlFor="directory-query">Find a pathway</label><input id="directory-query" type="search" value={query} onChange={e => filter(e.target.value, family)} placeholder="Name or Reactome ID" /></div>
      <div><label htmlFor="directory-process">Process</label><select id="directory-process" value={family} onChange={e => filter(query, e.target.value)}>
        <option value="">All processes</option>
        {pathwayFamilies.map(({ root }) => <option key={root.id} value={root.id}>{root.name}</option>)}
      </select></div>
      <span role="status">{filtered.length} of {pathways.length} pathways</span>
    </div>
    {filtered.length ? <table className="data-table" aria-label="Reactome pathways">
      <thead><tr><th scope="col">Pathway</th><th scope="col">Atlas genes</th><th scope="col">Source</th></tr></thead>
      <tbody>{filtered.map(pathway => <tr key={pathway.id}>
        <th scope="row"><a href={reactionUrl(pathway.id)}>{pathway.name}</a><small>{pathway.id}</small></th>
        <td><a href={pathwayUrl(pathway.id)} aria-label={'Explore ' + pathway.name + ' genes'}>{Object.keys(pathway.genes).length}</a></td>
        <td><a href={'https://reactome.org/PathwayBrowser/#/' + pathway.id} aria-label={'Reactome diagram for ' + pathway.name}>Reactome diagram</a>
          {excerpts.has(pathway.id) && <a href={sitePath('?pathway=' + excerpts.get(pathway.id))}>Simplified diagram</a>}</td>
      </tr>)}</tbody>
    </table> : <p role="status">No pathways match this selection.</p>}
  </section>;
}
