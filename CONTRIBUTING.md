# Contributing to HALO

## Development setup

Use Python 3.12, Node.js 22 or later, npm and Make. Clone the repository and run `make test` before opening a pull request. The checks use temporary databases and Chromium. Set `PW_CHROME` to your Chrome or Chromium executable if it is outside `/usr/bin/google-chrome`.

Use `make run` to develop against the FastAPI service at [the loopback address](http://127.0.0.1:8000/). Use `make pages` and `node frontend/pw-pages-smoke.cjs` to verify the hosted build.

For changes to graph data, identify the upstream release or the cited study and preserve the reported species, study context and outcome. Put local research inputs in the [inbox](data/inbox/README.md). Use an isolated database during development with `HALO_DB_PATH=/tmp/halo-dev.db make run PORT=8001`.

Reproduce the BioGRID slice with `python scripts/prepare_biogrid.py <release.zip> /tmp/biogrid.tsv`. Get the pinned archive from the source manifest and compare the generated checksum to `biogrid.sha256`. [Source manifest](data/sources/manifest.json)

Rebuild gene-to-pathway assignments with Python 3.12 and `python scripts/prepare_reactome.py <directory>`. Place `ReactomePathways.txt`, `ReactomePathwaysRelation.txt` and `NCBI2Reactome_All_Levels.txt` from release 98 in that directory. The script verifies each checksum and matches human NCBI Gene IDs under the 14 selected processes. The prepared index includes each Reactome mapping code. [Reactome release 98 files](https://reactome.org/download/98/)

Regenerate plot coordinates with `OPENBLAS_NUM_THREADS=1 uv run --python 3.12 scripts/prepare_network_layout.py`. The script pins its layout dependencies and reads the bundled BioGRID pairs. Both generated JSON files live in `frontend/src/data/`.

Run `python scripts/prepare_cellage_citations.py` to refresh the titles, journals and publication dates for the PMIDs in the bundled CellAge table. The comparison page reads the saved PubMed citations from `frontend/src/data/cellage-papers.json`.

To rebuild the original diagrams, add `diagrams.svg.tgz`, `homo_sapiens.sbgn.tar.gz` and `NCBI2ReactomeReactions.txt` from the same release to the Reactome directory. Run `python scripts/prepare_reactome_figures.py <directory>`. HALO checks both archives and the pathway hierarchy, copies the selected SVG and SBGN files, and rebuilds the reaction index from the SBGN arcs. The public diagram index records checksums for individual source files. [Reactome downloads](https://reactome.org/download-data)

## Release polish

Run `make polish` from the checkout to start or resume work on the next release. It uses the signed-in Codex CLI for review and repair. The loop runs the backend tests, TypeScript checks, Ruff and the browser journeys against both the API and the static Pages build. It captures the mTOR and telomerase pathways, full and filtered gene networks, original Reactome diagram, reaction search, selected reaction symbol, gene pair, assay table and CellAge observations at desktop and phone widths.

Each review answers four questions.

- **Desktop.** Can a reader distinguish genes, complexes, regulatory arrows and physical associations, and identify the selected relationship?
- **Phone.** Can a reader reach the same source, read the labels and use the filters? Wide figures may scroll within their own panel.
- **Relationships.** Does selecting a pathway step open its Reactome record and listed papers? Do the assay counts and methods for each cited paper agree with the gene pair, shared URL and downloaded rows? Does a linked-data identifier open the same record? Can a reader return to the same gene and result page afterward?
- **Copy.** Do labels name the relationship, source, assay or action precisely? Remove filler, repeated instructions and claims beyond the published data.

When a check fails or a review identifies a defect, the loop attempts a focused repair and verifies the edited tree. A passing build and a completed review close the candidate. An interrupted run resumes with the same command. A repair that leaves the files unchanged or cycles back to an earlier candidate stops for inspection. Publication follows the separate release steps below.

`make polish-status` shows the state of the current files and whether a run is active. The check log, screenshots and review for each candidate are in `.state/polish/<candidate>/`. A change to the working files opens a new candidate. Committing identical files preserves their review. Running `make polish-check` again captures fresh screenshots and requests a new review.

For an attended pass, run `make polish-check`, inspect the figures and check log, and save a JSON object with the full `candidate` from `make polish-status` and string fields `desktop`, `phone`, `relationships`, `copy` and `finding`. Record what you observed in each area. Use an empty `finding` when the checks above pass, or give the route and reproducible problem. Save the file under `.state/` and run `python3 scripts/polish.py --review .state/my-review.json`.

Run `make atlas-polish` to work through the [gene network goals](docs/atlas-improvements.md) with the same review and repair loop. Use a separate worktree when you will also be editing HALO. Run `make atlas-polish-status` in that worktree to check progress. The loop records each reviewed set of files and resumes from the latest edits when rerun. Stop the process to pause it. Publication follows the release steps below.

## Reviewing studies and sources

On the development server, the demo curation account is `curator@halo.local` with password `curator-pass`. Existing account records take precedence. Inspect sources and study context before approving an assertion. To correct a draft, submit the corrected relation through the API and reject the earlier draft. SQLite stores research proposals and decisions in `data/halo_state.db` unless `HALO_DB_PATH` overrides it. [Storage and backup guide](docs/DEPLOY.md)

## GitHub Pages

Set **Source** to **GitHub Actions** in the repository's Pages settings. The workflow builds the static Astro site under `/halo/`, generates downloads from the pinned source releases, and tests the site without FastAPI before deployment. Run `make pages` and `node frontend/pw-pages-smoke.cjs` to exercise the same artifact locally.

If a push runs both **HALO checks** and a separate **pages build and deployment** job that uses Jekyll, check the Pages source setting. GitHub uses Jekyll for branch publishing by default and tries to parse the Astro page files as YAML.

## Releasing

HALO uses [Semantic Versioning](https://semver.org/) (`major.minor.patch`, currently `1.0.0`). Keep incremental work under **Unreleased** in `CHANGELOG.md`. Bundle changes into a release when they deliver a meaningful research capability, a substantial data update or an important fix. In the release commit, update `VERSION`, `CITATION.cff` (version, release date and preferred citation), `halo_aging/__init__.py` fallback version, and `CHANGELOG.md`. Update the web package and lockfile together with `npm --prefix frontend version <version> --no-git-tag-version`.

Update both citation blocks in `README.md` and check the release year in `frontend/src/components/CiteHalo.astro`. Run `make test`, `.venv/bin/python scripts/verify_manifest.py`, and `make pages` + `node frontend/pw-pages-smoke.cjs`, then commit the release changes. Create an annotated tag named `v<version>` on the checked commit, then push the branch and tag. Only a pushed version tag triggers publication of a GitHub Release after its checks pass.
