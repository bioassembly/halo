# Changelog

## Unreleased

- Replace the two-column single-gene connection stack with a 360-degree radial neighborhood diagram (concentric pill rings up to 36 connections and a zoomable circular hub for high-degree genes like TP53 and MYC). Encode partner senescence effects, BioGRID assay categories (biochemical activity, direct binding/structural, affinity/co-complex) and shared Reactome reactions directly on the diagram, connection table, interaction-type filter and pair preview (with SBGN catalysts, stimulators and inhibitors).
- Browse four cross-source discovery views on **Gene pairs**: 116 opposing and 157 concordant physically bound co-reaction pairs with cancer/non-cancer cell context filters, 44 GenAge Human candidates absent from CellAge embedded in senescence reactions, and 1,111 BioGRID physical bridges across disjoint Reactome aging processes.
- Expand two-gene comparisons and JSON downloads with GenAge inclusion basis, senescence effect and cell-context alignment, BioGRID experimental method and throughput counts, shared physical partners and consecutive SBGN diagram steps.
- Filter **Reactions** by CellAge senescence opposition (296 reactions containing both inducing and inhibiting genes), annotate assigned atlas genes on pathway diagram pages, and color the 1,060-gene atlas by senescence effect or database coverage with matching SVG export legends.
- Publish cross-source JSON and four TSV research tables on **Export** and in the static Pages build, add `/api/v1/compare` and `/api/v1/export/cross-source` endpoints, and ship a working stdio JSON-RPC MCP server (`python -m backend.app.services.mcp`).
- Compare two genes across BioGRID assays, Reactome reactions and CellAge studies. Browse pairs whose records cite the same paper and download a comparison as JSON.
- Drag and zoom the gene network, then return to the same view after inspecting a gene. Highlight several genes, hide or restore them, and switch between overview and all gene labels.
- Zoom in, zoom out, or reset the view from the toolbar beside the gene map.
- Keep the map layout steady when scrollbars appear and use black hand cursors on the plot.
- Browse all connections for the selected gene in the figure and table.
- Inspect directed participant roles for ten steps in the simplified pathway diagrams, with links to the original Reactome diagrams.

## 0.9.1 (2026-12-05)

- Open the atlas on all 1,060 human genes and 6,932 reported physical associations. Filter by 178 Reactome pathways, inspect pathway memberships on gene records and download the selected network as SVG.
- Browse 57 original Reactome diagrams from the pathway directory. Each pathway links to its own diagram or the nearest parent diagram. Select a reaction symbol to open its record, or use **Locate in diagram** to center the symbol at the drawing’s original scale. Download the source SVG, SBGN-ML or reaction JSON.
- Search 1,248 diagram entries by atlas gene, event ID, reaction name or molecular participant. Follow a product to the next reaction or trace an input to its producer. Download the reaction index and 3,031 gene-to-reaction assignments.
- Follow human telomerase from complex assembly through chromosome-end extension in a new diagram, with links to the TERT, TERC and DKC1 gene records.
- Follow a paper in the atlas to all its assays for a gene pair. Filter by paper, method or both and download the matching records with their source release, participant symbols and BioGRID identifiers.
- Select a CellAge connection to see the reported effect and cell context for each observation, grouped by paper.
- Open HALO gene and relationship URLs from JSON-LD and Turtle. The downloadable vocabulary defines the HALO terms used in the snapshot.
- Filter a gene's diagram and connection table together. Shared atlas links retain the filter and selected relationship.
- Restore the selected gene, zoom and open gene index after inspecting a network node. Return from the atlas to the same query and result page in the gene explorer. Keyboard selection moves focus to the gene record.
- Read the full relationship label on narrow screens and identify the selected pathway step with a screen reader.
- Use the new book-and-path logo in the site header, browser tab and README. Site panels and graph colors are lighter.
- Wait for the gene index to render before counting its rows in the Pages browser test.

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
