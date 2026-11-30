# HALO web (Astro)

Static-first explorer for the Hallmarks of Aging Linked Ontology.
Interactive graph + curation queue ship as React islands (`client:load`);
everything else is zero-JS static HTML.

> Research-use-only — not medical advice.

## Dev

```bash
npm install
PUBLIC_HALO_API_URL=http://localhost:8000 npm run dev   # http://localhost:4321
```

Backend in another shell:

```bash
pip install -r ../backend/requirements.txt
uvicorn backend.app.main:app --reload   # http://localhost:8000
```

## Build

```bash
npm run build   # -> dist/
npm run preview
```

Docker: `docker compose up --build web` (see `infra/docker-compose.yml`).
`PUBLIC_HALO_API_URL` build-arg points the static bundle at the API;
runtime search/export calls go directly to that URL from the browser.

## Smoke tests

- `npm run smoke` — zero-dependency fetch checks (API shapes + dist routes).
  Needs the API reachable at `PUBLIC_HALO_API_URL` (default `:8000`).
- `npm run smoke:browser` — real headless-Chromium run (Playwright-core):
  boots the API + a static server, drives all 6 routes, asserts island
  hydration (Cytoscape canvas, cited search bullets, entity PMID links,
  CSV export, curation queue). Needs system Chrome
  (`PW_CHROME` overrides `/usr/bin/google-chrome`).
