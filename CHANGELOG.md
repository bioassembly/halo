# Changelog

## Unreleased

- Use a serif HALO mark in the header and browser tab. Lighten the site panels and graph colors.

- Search reactions across 57 human pathway diagrams by atlas gene, event ID or molecular participant. Follow a product to the next reaction or trace an input to its producer. The reaction index and 3,031 gene assignments are available for download.
- Select a reaction symbol in an original Reactome drawing to open its record. Use **Locate in diagram** on a reaction to center its symbol at the drawing’s original scale.

- Return to the same gene, zoom and open gene index after inspecting a network node. Keyboard selection moves focus to the gene record.

- Open the original Reactome diagram for each of the 178 pathways, including the named parent diagram where applicable. Search 1,248 diagram entries by reaction or molecular participant and download source SVG, SBGN-ML or reaction JSON.

- Open the gene atlas on all 1,060 human genes and 6,932 reported physical associations. Filter by 178 Reactome pathways, inspect pathway memberships on gene records and download the selected network as SVG.
- Use the same HALO mark in the site header, browser tab and README.

- Follow human telomerase from complex assembly through chromosome-end extension in a fourth Reactome pathway, with linked TERT, TERC and DKC1 gene records.
- Follow a paper in the atlas to all its assays for a gene pair. Filter by paper, method or both and download the matching records with their source release, participant symbols and BioGRID identifiers.
- Select a CellAge connection to see the reported effect and cell context for each observation, grouped by paper.
- Open HALO gene and relationship URLs from JSON-LD and Turtle. The downloadable vocabulary defines the HALO terms used in the snapshot.
- Filter a gene's diagram and connection table together. Shared atlas links retain the filter and selected relationship.
- Return from the atlas to the same gene, query and result page in the gene explorer.
- Read the full relationship label on narrow screens and identify the selected pathway step with a screen reader.

## 0.8.0 (2026-12-01)

- Explore 2D figures for mTOR signaling, autophagy initiation and the DNA damage response. Select a relationship to see its Reactome record, cited papers and linked HALO genes.
- Open the gene atlas on a pathway overview and find connection figures and filterable tables for all 1,060 genes.
- Download editable SVG figures with legends and source labels, or export the pathway data as JSON.
- Use consistent typography and controls across HALO, with tables for coverage and downloads.

## 0.7.0 (2026-12-01)

- Open on a coverage map of all published entities. Render up to 12 connections in a selected neighborhood and show the complete set in a filterable evidence table.
- Distinguish BioGRID physical associations, CellAge senescence observations, and GenAge catalogue listings with labeled line styles and evidence links.
- Give HALO a light, publication-inspired palette and include the user research and evidence definitions behind the graph design.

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
