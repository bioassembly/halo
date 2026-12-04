import type { APIRoute } from 'astro';
import assignments from '../../data/reactome-gene-events.json';

export const GET: APIRoute = () => new Response(JSON.stringify(assignments), {
  headers: { 'Content-Type': 'application/json; charset=utf-8' }
});
