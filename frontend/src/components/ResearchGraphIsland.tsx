import { useEffect, useState } from 'react';
import { sitePath } from '../lib/site';
import GraphMapIsland from './GraphMapIsland';
import PathwayIsland from './PathwayIsland';

export default function ResearchGraphIsland() {
  const [atlas, setAtlas] = useState(false);
  useEffect(() => {
    const select = () => {
      const params = new URLSearchParams(location.search);
      setAtlas(params.get('view') === 'atlas' || params.has('node') || params.has('layer'));
    };
    select();
    window.addEventListener('popstate', select);
    return () => window.removeEventListener('popstate', select);
  }, []);
  return <>
    <nav className="graph-views" aria-label="Graph views">
      <a href={sitePath()} aria-current={atlas ? undefined : 'page'}>Pathway graph</a>
      <a href={sitePath('?view=atlas')} aria-current={atlas ? 'page' : undefined}>Full gene atlas</a>
    </nav>
    {atlas ? <GraphMapIsland /> : <PathwayIsland />}
  </>;
}
