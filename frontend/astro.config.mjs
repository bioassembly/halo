import { defineConfig } from 'astro/config';
import react from '@astrojs/react';

// HALO web — Astro 4 static-first + React islands for explorer/admin.
// API base injected at build/dev via PUBLIC_HALO_API_URL (defaults to local FastAPI).
export default defineConfig({
  integrations: [react()],
  output: 'static',
  server: { port: 4321 },
  vite: {
    define: {
      'import.meta.env.PUBLIC_HALO_API_URL': JSON.stringify(
        process.env.PUBLIC_HALO_API_URL ?? 'http://localhost:8000'
      )
    }
  }
});
