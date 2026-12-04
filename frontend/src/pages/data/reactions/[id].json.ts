import type { APIRoute } from 'astro';
import { figures, reactions } from '../../../lib/reactomeFigures';
import index from '../../../data/reactome-figures.json';

export const getStaticPaths = () => Object.keys(figures).map(id => ({ params: { id } }));

export const GET: APIRoute = ({ params }) => {
  const id = params.id!;
  return new Response(JSON.stringify({ diagram: id, name: figures[id].name, release: index.release,
    source: index.sources['homo_sapiens.sbgn.tar.gz'], sbgnSha256: figures[id].sbgnSha256, reactions: reactions[id] }),
  { headers: { 'Content-Type': 'application/json; charset=utf-8' } });
};
