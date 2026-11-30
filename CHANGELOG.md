# Changelog

## 0.6.0 (2026-11-30)

- Give each selected gene a labeled neighborhood and an inspector for interaction partners and paper previews.
- Keep the selected gene, pair and map layer in the URL. Share and restore evidence searches, including the result page.
- Filter CellAge evidence by reported effect on each gene page.
- Download all six formats directly from GitHub Pages with links to the source manifest, license and citation.

## 0.5.0 (2026-11-30)

- Add 6,932 human gene pairs from pinned BioGRID release 4.4.244, supported by 32,182 study records. Keep PubMed references, experimental methods and BioGRID record IDs.
- Explore physical interactions on the map, filter each gene's partners, and open the studies for any pair. Search two gene symbols using `+`.
- Serve a compact map and separate gene evidence files on GitHub Pages. Keep the complete graph available in all export formats.
- Export one row per evidence record in CSV. Use `id` and `evidence_index` to identify a row.
- Add the HALO logo and favicon.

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
