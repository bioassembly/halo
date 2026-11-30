# Changelog

## 0.4.0 (2026-11-30)

- Build a static Astro catalogue for GitHub Pages. Gene lookup, cited evidence search and graph downloads run in the browser.
- Match Bioassembly's citation format and link the preferred citation to this release.

## 0.3.0 (2026-11-30)

First tagged release of HALO.

- Explore 1,060 distinct human genes and 1,256 records from GenAge Human build 21 and CellAge build 3.
- Page through evidence search results and open the exact record behind each summary.
- Review proposed claims in a local queue with decisions persisted in SQLite.
- Export the graph with record IDs and source evidence.
- Run the local app and its checks with `make run` and `make test`. GitHub Actions verifies the project before publishing tagged releases.
