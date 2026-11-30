import { defineConfig } from 'astro/config';
import react from '@astrojs/react';

const pages = process.env.PUBLIC_HALO_PAGES === 'true';

export default defineConfig({
  integrations: [react()],
  output: 'static',
  site: pages ? 'https://bioassembly.github.io' : undefined,
  base: pages ? '/halo' : '/',
  server: { port: 4321 }
});
