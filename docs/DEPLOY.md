# Deployment and maintainer storage

GitHub Actions builds and deploys the public Astro catalogue to [GitHub Pages](https://bioassembly.github.io/halo/). The public data comes from the pinned releases in the repository. See the [contributor guide](../CONTRIBUTING.md#github-pages) for setup.

## Cloudflare Web Analytics (GitHub Pages)

HALO supports cookieless aggregate page-view analytics via Cloudflare Web Analytics without cookie banners or external requests on localhost/CI:

1. In the Cloudflare dashboard (`Analytics & Logs -> Web Analytics`), add `bioassembly.github.io` and copy the beacon `token` from the snippet (`{"token": "..."}`).
2. In GitHub (`Settings -> Secrets and variables -> Actions -> Variables`), add a repository variable named `PUBLIC_CF_ANALYTICS_TOKEN` with that token.
3. Re-run or push to `main`. `.github/workflows/ci.yml` passes `PUBLIC_CF_ANALYTICS_TOKEN` into `make pages`, and `BaseLayout.astro` loads the Cloudflare beacon only when `location.hostname === 'bioassembly.github.io'`. Local servers, offline builds, and CI tests emit zero external requests.

## Development server

Run `make run` from the project root and open the local site. Run `make setup` to install dependencies and build assets without starting the server. Set `PORT` to change the listen port or `HALO_DB_PATH` to select a separate database.

```sh
HALO_DB_PATH=/tmp/halo-sandbox.db make run PORT=8001
```

The optional container profile builds the web interface and API into one image, binds to loopback and keeps the SQLite file in a named volume. Put local import files in `data/inbox/` on the host.

```sh
docker compose -f infra/docker-compose.yml up --build
```

## Back up SQLite

The state file includes local credentials and curator decisions. Use SQLite's backup API to copy a consistent snapshot, including while the application is running. This example creates a new file with private permissions and refuses to overwrite an existing backup.

```sh
.venv/bin/python - <<'PY'
import os
import sqlite3
from pathlib import Path
source = Path(os.environ.get("HALO_DB_PATH", "data/halo_state.db"))
dest = Path.home() / "halo-backup.db"
dest.touch(mode=0o600, exist_ok=False)
with sqlite3.connect(source.resolve().as_uri() + "?mode=ro", uri=True) as src, sqlite3.connect(dest) as backup:
    src.backup(backup)
    assert backup.execute("PRAGMA integrity_check").fetchone() == ("ok",)
PY
```

Open a backup with `HALO_DB_PATH="$HOME/halo-backup.db" make run PORT=8001` to inspect it independently. For a container installation the corresponding live path is `/state/halo_state.db` inside the API container.

## Check a running instance

```sh
curl -fsS http://127.0.0.1:8000/healthz
npm run --prefix frontend smoke
```
