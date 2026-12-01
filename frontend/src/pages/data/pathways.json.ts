import type { APIRoute } from 'astro';
import pathways from '../../data/pathways.json';

export const GET: APIRoute = () => new Response(JSON.stringify(pathways), {
  headers: { 'Content-Type': 'application/json; charset=utf-8' }
});
