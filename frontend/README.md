# HALO web interface

The public catalogue is served at [HALO on GitHub Pages](https://bioassembly.github.io/halo/). The commands here are for developers.

From the project root, run `make run` to serve the built interface and API together. The first run builds the static Astro pages and React components. Open [local HALO](http://127.0.0.1:8000/).

For development, use `make setup` once, start `.venv/bin/python -m uvicorn backend.app.main:app --reload` from the root, and run `npm run --prefix frontend dev` in a second terminal. In development the frontend calls the API at port 8000. Built pages use their own origin. Set `PUBLIC_HALO_API_URL` at build time if you serve the UI and API separately.

Use `npm run --prefix frontend typecheck` for TypeScript, `npm run --prefix frontend build` for the production build and `npm run --prefix frontend smoke:browser` to exercise the built UI in Chromium. The browser check starts its own API with a temporary SQLite database. Set `PW_CHROME` to choose the Chromium executable.
