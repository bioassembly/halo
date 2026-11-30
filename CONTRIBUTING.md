# Contributing to HALO

Run `make test` from the repository root before opening a pull request. The tests use temporary databases and Chromium. See the [local setup guide](README.md#run-locally).

For changes to graph data, identify the upstream release or the cited study and preserve the reported species, study context and outcome. Put local research inputs in the [inbox](data/inbox/README.md). Use an isolated database during development with `HALO_DB_PATH=/tmp/halo-dev.db make run PORT=8001`.

## GitHub Pages

Set **Source** to **GitHub Actions** in the repository's Pages settings. The workflow builds the static Astro site under `/halo/`, generates downloads from the pinned source releases, and tests the site without FastAPI before deployment. Run `make pages` and `node frontend/pw-pages-smoke.cjs` to exercise the same artifact locally.

## Releasing

HALO uses [Semantic Versioning](https://semver.org/) and is in initial development (`0.y.z`). Update `VERSION`, `CITATION.cff` (version, release date and preferred citation), and `CHANGELOG.md` in the release commit. Update the web package and lockfile together with `npm --prefix frontend version <version> --no-git-tag-version`.

Run `make test` and commit the release changes. Create an annotated tag named `v<version>` on the checked commit, then push the branch and tag. GitHub Actions runs the suite for the tag and publishes the matching changelog entry as release notes.
