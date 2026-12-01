# Contributing to HALO

## Development setup

Use Python 3.12, Node.js 22 or later, npm and Make. Clone the repository and run `make test` before opening a pull request. The checks use temporary databases and Chromium. Set `PW_CHROME` to your Chrome or Chromium executable if it is outside `/usr/bin/google-chrome`.

Use `make run` to develop against the FastAPI service at [the loopback address](http://127.0.0.1:8000/). Use `make pages` and `node frontend/pw-pages-smoke.cjs` to verify the hosted build.

For changes to graph data, identify the upstream release or the cited study and preserve the reported species, study context and outcome. Put local research inputs in the [inbox](data/inbox/README.md). Use an isolated database during development with `HALO_DB_PATH=/tmp/halo-dev.db make run PORT=8001`.

Reproduce the BioGRID slice with `python scripts/prepare_biogrid.py <release.zip> /tmp/biogrid.tsv`. Get the pinned archive from the source manifest and compare the generated checksum to `biogrid.sha256`. [Source manifest](data/sources/manifest.json)

## Reviewing studies and sources

On the development server, the demo curation account is `curator@halo.local` with password `curator-pass`. Existing account records take precedence. Inspect sources and study context before approving an assertion. To correct a draft, submit the corrected relation through the API and reject the earlier draft. SQLite stores research proposals and decisions in `data/halo_state.db` unless `HALO_DB_PATH` overrides it. [Storage and backup guide](docs/DEPLOY.md)

## GitHub Pages

Set **Source** to **GitHub Actions** in the repository's Pages settings. The workflow builds the static Astro site under `/halo/`, generates downloads from the pinned source releases, and tests the site without FastAPI before deployment. Run `make pages` and `node frontend/pw-pages-smoke.cjs` to exercise the same artifact locally.

If a push runs both **HALO checks** and a separate **pages build and deployment** job that uses Jekyll, check the Pages source setting. GitHub uses Jekyll for branch publishing by default and tries to parse the Astro page files as YAML.

## Releasing

HALO uses [Semantic Versioning](https://semver.org/) and is in initial development (`0.y.z`). Keep incremental work under **Unreleased** in the changelog. Bundle changes into a release when they deliver a meaningful research capability, a substantial data update or an important fix. In the release commit, update `VERSION`, `CITATION.cff` (version, release date and preferred citation), and `CHANGELOG.md`. Update the web package and lockfile together with `npm --prefix frontend version <version> --no-git-tag-version`.

Update both citation blocks in the README and check the release year in `frontend/src/components/CiteHalo.astro`. Run `make test` and commit the release changes. Create an annotated tag named `v<version>` on the checked commit, then push the branch and tag. Only a pushed version tag triggers publication of a GitHub Release after its checks pass.
