import type { APIRoute } from 'astro';
import index from '../../data/reactome-figures.json';

export const GET: APIRoute = () => new Response(JSON.stringify(index), {
  headers: { 'Content-Type': 'application/json; charset=utf-8' }
});
