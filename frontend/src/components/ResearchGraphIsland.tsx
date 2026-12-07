import { lazy, Suspense, useEffect, useState } from 'react';
import type { ExcerptReactions } from '../lib/reactomeFigures';
import { sitePath } from '../lib/site';
import AtlasOverview from './AtlasOverview';
import PathwayIsland from './PathwayIsland';

const GraphMapIsland = lazy(() => import('./GraphMapIsland'));
const PathwayDirectory = lazy(() => import('./PathwayDirectory'));
type Tab = 'atlas' | 'pathways' | 'diagrams' | 'pathway';

export default function ResearchGraphIsland({ pathwayCount, diagramCount, sourceDiagramCount, excerptReactions }: {
  pathwayCount: number;
  diagramCount: number;
  sourceDiagramCount: number;
  excerptReactions: ExcerptReactions;
}) {
  const [tab, setTab] = useState<Tab>();
  useEffect(() => {
    const select = () => {
      const params = new URLSearchParams(location.search);
      if (params.has('pathway') || params.has('step') || params.has('molecule')) setTab('pathway');
      else if (params.get('view') === 'pathways') setTab('pathways');
      else if (params.get('view') === 'diagrams') setTab('diagrams');
      else setTab('atlas');
    };
    select();
    window.addEventListener('popstate', select);
    return () => window.removeEventListener('popstate', select);
  }, []);
  return <>
    <nav className="graph-views" aria-label="Graph views">
      <a href={sitePath('?view=atlas')} aria-current={tab === 'atlas' ? 'page' : undefined}>Gene atlas</a>
      <a href={sitePath('?view=pathways')} aria-current={tab === 'pathways' ? 'page' : undefined}>Pathways ({pathwayCount})</a>
      <a href={sitePath('?view=diagrams')} aria-current={tab === 'pathway' || tab === 'diagrams' ? 'page' : undefined}>Simplified diagrams ({diagramCount})</a>
    </nav>
    {tab === 'pathways' && <Suspense fallback={<p role="status">Loading pathways…</p>}><PathwayDirectory /></Suspense>}
    {tab === 'pathway' && <PathwayIsland excerptReactions={excerptReactions} />}
    {tab === 'diagrams' && <AtlasOverview sourceDiagramCount={sourceDiagramCount} />}
    {tab === 'atlas' && <Suspense fallback={<p role="status">Loading gene atlas…</p>}><GraphMapIsland /></Suspense>}
  </>;
}
