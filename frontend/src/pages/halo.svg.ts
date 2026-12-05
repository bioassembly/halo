import type { APIRoute } from 'astro';
import mark from '../assets/halo.svg?raw';

export const GET: APIRoute = () => new Response(mark, {
  headers: { 'Content-Type': 'image/svg+xml; charset=utf-8' }
});
