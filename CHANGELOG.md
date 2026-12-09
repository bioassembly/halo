# Changelog

## Unreleased

- Integrate **Open Targets 26.09 / ChEMBL Clinical Trial Indication Scope** (`clinical_indications.tsv`, CC0 1.0, all 255 clinical-stage HALO targets: 116 non-oncology approved/Phase 4, 73 non-oncology Phase 1-3, 56 oncology-only caution, 10 unspecified) so geroscience researchers can filter for non-oncology chronic repurposing precedence directly inside `/targets/`, `GET /api/v1/targets?clinical_stage=non_oncology_approved`, MCP `halo.targets`, Atlas Gene Inspector, Markdown dossiers and `clinical-indications.tsv` (16th RO-Crate TSV table).
- Add a persistent cross-workbench **Target Shortlist** drawer (`Shortlist` in the header, persisted in `localStorage`) so researchers can pin candidate genes across `/targets/`, the Atlas Gene Inspector and `/entity/` pages, then send the accumulated shortlist straight to `/enrich/`, highlight it on the Atlas, compare the top two genes, or export a combined multi-gene Markdown Translational Target Dossier Packet or TSV table.
- Integrate **Open Targets 26.09 / GTEx Human Baseline Organ Expression** (`tissue_expression.tsv`, CC0 1.0, 1,058 of 1,060 HALO genes aggregated across 10 aging organ systems: brain, heart, vascular, lung, liver, kidney, muscle, adipose, immune and skin; 87 organ-specific, 69 selective, 880 ubiquitous); add human organ expression filtering in `/targets/`, `GET /api/v1/targets?organ=...` and MCP `halo.targets`, render a live top-5 organ TPM bar profile inside the Atlas Gene Inspector, include organ windows in Markdown target dossiers and export `tissue-expression.tsv` (15th SHA-256-verified TSV table in RO-Crate 1.1).
- Add a slide-over **HALO Research Guide (`? Guide`)** drawer across every page featuring 4 one-click guided research walkthroughs and a searchable 9-term plain-English geroscience metrics glossary (LOEUF, DepMap essentiality, SenMayo SASP, CellAge cancer context, SIGNOR polarity vs BioGRID, feedback loops, switchpoints, IMPC/MGI mouse KO and BH-FDR).
- Integrate **Open Targets 26.09 IMPC/MGI Mammalian Mouse Knockout Phenotypes** (`mouse_knockouts.tsv`, CC0 1.0, 891 of 1,060 HALO genes strictly separated from human genetics: 501 viable adult KOs, 390 developmentally lethal KOs, 9 extended-lifespan KOs, 213 premature-aging/short-life KOs); expose mouse KO filters in `/targets/`, `GET /api/v1/targets?mouse_ko=...`, MCP `halo.targets`, Atlas Gene Inspector, Markdown target dossiers and `mouse-knockouts.tsv` (14th RO-Crate TSV table).
- Launch **Bidirectional RNA-seq (Up + Down) Signature Reversal** inside `/enrich/` (`POST /api/v1/enrich/signature`, 13th MCP tool `halo.enrich_signature`, full offline Pages parity) accepting simultaneous Up-regulated and Down-regulated gene lists for opposing senescence/hallmark enrichment and true two-sided 2-hop causal compound and master-regulator reversal across all 226 curated SIGNOR compounds (rediscovering `wortmannin` net +11 and `everolimus`/`Temsirolimus`/`Ku-0063794` net +10 on mTOR-vs-autophagy signatures).
- Overhaul navigation and workbench ergonomics across HALO: introduce a grouped 2-tier header separating the 5 Core Workbenches (`Atlas`, `Targets`, `Cascade`, `Crosstalk`, `Enrich`) from `Browse & data`, modern system typography, a zero-overhead Global **Quick jump** command palette (`Ctrl+K` or `/`) across all 1,060 genes, 226 compounds, 12 age diseases, 14 hallmarks and workflows, a collapsible 5-workbench task launcher on `/`, progressive disclosure (`More evidence filters`), removable active filter chips, URL query sync and per-row `Cascade`/`Records`/`Dossier` actions on `/targets/`, KPI summary cards and in-page section jump bars on `/enrich/` and `/cascade/`, heatmap color legends and 1-click `Filter in Targets` deep links on `/crosstalk/`, and cross-workbench links on `/entity/`.
- Add **2-hop compound directional reversibility** and **Upstream SIGNOR master regulator** analysis directly to `/enrich/`, `POST /api/v1/enrich` and MCP `halo.enrich_genes` (closing the loop from RNA-seq/CRISPR gene lists to signed causal interventions, automatically surfacing p38 MAPK SASP suppressors `SB 203580` / `VX-745` on SenMayo SASP panels and `dactolisib` on mTOR/autophagy panels), plus fix table `<small>` line wrapping on `/cascade/`.
- Add a **Compound screener (226)** and **Orthogonal Feedback-Loop-Canceling Partner Recommender** tab inside `/cascade/` (`GET /api/v1/cascade/screen`, 12th MCP tool `halo.screen_compounds`, 13th export table `compound-hallmark-screen.tsv`) ranking all 226 curated SIGNOR chemical modulators by 2-hop Reactome aging hallmark reach, CellAge senescence balance, SenMayo SASP suppression and orthogonal partner loop interception (surfacing `wortmannin`, `dactolisib`, `pictrelisib`, `chloroquine` and `etanercept` as top orthogonal partners countering sirolimus feedback loops, with one-click jump into 2-arm combination simulation).
- Integrate **Open Targets 26.09 Translational Safety and Wet-Lab Validation** (`opentargets_validation.tsv`, CC0 1.0, 100% coverage of all 1,060 HALO genes: gnomAD LOEUF constraint on 1,033 genes, high-quality selective wet-lab chemical probes on 142 genes, secreted [112] and membrane [186] localization, IntOGen cancer-driver flags [121] and mouse ortholog sequence identity), and launch a one-click **Target Validation Dossier (Markdown)** exporter across the Atlas Gene Inspector, Gene Entity Page, `GET /api/v1/targets/{gene}/dossier` and 11th MCP tool `halo.target_dossier`.
- Package every static Pages snapshot as a FAIR **RO-Crate 1.1** research object (`ro-crate-metadata.json`) recording SHA-256 checksums, byte sizes, MIME types and source dataset DOIs/licenses for all graph exports and cross-source TSV tables, and add executable Python, base-R and MCP agent cookbooks in `examples/`.
- Integrate **Open Targets 26.09 Age-Related Disease Proxies** (CC0 1.0, `age_disease_proxies.tsv`: 1,155 strictly human genetic and clinical trial target-disease associations across 559 HALO genes and 12 canonical age-related diseases, excluding text-mining-only noise); add an interactive **14x12 Hallmark-by-Disease Proxy Matrix** and **138-gene Pleiotropic Multi-Disease Aging Target Auditor** tab to `/crosstalk/`, add disease-proxy filtering and multi-disease presets to `/targets/` (surfacing 42 non-essential approved-drug multi-disease targets), display disease proxies in the Atlas Gene Inspector, and expose `age-disease-proxies.tsv`, `GET /api/v1/targets?disease=...`, and MCP `halo.hallmark_crosstalk(view="disease_proxies")`.
- Pin the complete 125-gene human **SenMayo** in-vivo senescence and SASP benchmark from Saul et al. (2022, *Nature Communications*, CC BY 4.0) with SHA-256 verification (`senmayo_human.tsv`, 33 matched to HALO's 1,060 atlas genes: 23 secreted, 7 transmembrane, 3 intracellular; 15 with clinical-stage drugs and 6 approved non-essential targets); integrate SenMayo as a 10th independent evidence layer in `/targets/`, add SenMayo Fisher enrichment and full 125-gene SASP recognition to `/enrich/`, display SenMayo SASP badges in the Gene Inspector, and export `senmayo-sasp.tsv`.
- Add a **Combination (2-arm synergy)** perturbation simulator inside `/cascade/` (`GET /api/v1/cascade/combo`, MCP `halo.combo_cascade`) comparing two simultaneous gene or compound cascades across SIGNOR 4.0 to classify convergent reinforcing targets, opposing/buffering targets, Reactome hallmark breadth expansion and partner-arm feedback-loop interceptions (for example, `sirolimus + trametinib` reaching 326 genes with 48 convergent, 37 opposing and 18 intercepted Arm A feedback loops), and add Cytoscape/Gephi GraphML subnetwork export to both `/cascade/` and `/enrich/`.
- Integrate Open Targets Platform 26.09 (CC0 1.0, 100% coverage of all 1,060 HALO genes: clinical-stage drugs on 255 genes with 108 approved, small-molecule/antibody/PROTAC tractability, DepMap essentiality across 852 non-essential and 198 essential genes, and curated safety liabilities on 203 genes) and NCBI ClinVar (Public Domain, 1,669 exact human gene-condition associations across 522 HALO genes); surface clinical filters, presets and inspector cards across `/targets/`, the Gene Inspector, `/enrich/`, `/api/v1/targets`, MCP `halo.targets` and `clinical-tractability.tsv`.
- Add a 14x14 Inter-Hallmark Causal and Physical Crosstalk Matrix, 225-loop global signed feedback-loop auditor and 784-edge SIGNOR-vs-CellAge causal-phenotype paradox auditor (`/crosstalk/`, `GET /api/v1/crosstalk`, MCP `halo.hallmark_crosstalk`, `feedback-loops.tsv`, `causal-paradoxes.tsv`).
- Add a Signed Causal Perturbation and Cascade Explorer (`/cascade/`, `GET /api/v1/cascade`, MCP `halo.causal_cascade`) simulating gene inhibition/activation and curated compound perturbations (including sirolimus/rapamycin, metformin and trametinib) across 1-to-2-hop SIGNOR causal paths with conflicting-path flags, CellAge senescence balance, 2-to-3-node feedback-loop alerts and downloadable SVG diagrams.
- Integrate HAGR LongevityMap build 3 (CC BY 3.0, 550 human longevity genetics studies covering 182 HALO genes, 86 significant) and CellAge Expression Signatures build 1 (CC BY 3.0, 190 matched HALO genes, 20 GenAge-only differentially expressed genes), and launch the nine-layer Human Aging Target Workbench (`/targets/`, `GET /api/v1/targets`, MCP `halo.targets`, `target-profiles.tsv`).
- Integrate SHA-256-verified SIGNOR 4.0 (CC BY 4.0) strictly human causal signaling (2,545 directed protein-to-protein pairs across 708 aging genes, 953 overlapping BioGRID, plus 325 chemical-to-protein modulators) and HAGR DrugAge build 5 (CC BY 3.0, 3,423 model-organism lifespan assays cross-linked to 11 matched compounds).
- Make radial single-gene interaction lines visually distinct by mechanism with midpoint badges and an interactive legend bar: crimson dash-dot (`−`) for inhibition, emerald solid (`+`) for activation, magenta double-dash (`±`) for context-dependent regulation, royal blue (`○`) for shared Reactome catalysis, burnt orange short-dash for BioGRID biochemical activity, indigo long-dash for direct binding and slate dotted for co-complex affinity.
- Add an interactive Gene-set aging and senescence enrichment workbench (`/enrich/`, `POST /api/v1/enrich`, MCP `halo.enrich_genes`) computing exact one-sided Fisher p-values and Benjamini-Hochberg FDR across CellAge senescence polarity, GenAge inclusion basis and 14 Reactome aging processes, with internal SIGNOR causal subnetworks, hit switchpoint reactions, chemical modulators and one-click atlas highlighting.
- Add **Causal signaling** and **Chemical modulators** directories to **Gene pairs**, compute shortest signed multi-hop causal paths (up to 3 hops) in two-gene comparisons and `/api/v1/compare`, and publish `causal-interactions.tsv` and `chemical-modulators.tsv` exports.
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
