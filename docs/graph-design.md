# Research and graph design

## Community findings

Alzahrani and Fernstad surveyed 98 users of complex biological network tools and interviewed five. Respondents ranked filtering as the most important general feature. Interviewees wanted to isolate relevant data and described difficulty working with large networks. The study covers biological network tool users across backgrounds. HALO applies those findings to aging research. [Alzahrani and Fernstad, 2023](https://journals.sagepub.com/doi/10.1177/14738716231181545)

A controlled visualization study found that matrices supported many adjacency and comparison tasks in denser graphs. Biological network figure guidance recommends choosing a representation for the specific question and labeling what the marks mean. HALO opens the atlas on the complete gene network. Pathway filters and one-gene figures let readers inspect a smaller set of associations and open the corresponding studies. [Ghoniem et al., 2005](https://journals.sagepub.com/doi/abs/10.1057/palgrave.ivs.9500092) · [Marai et al., 2019](https://doi.org/10.1371/journal.pcbi.1007244)

## Reading a connection

The gene network shows all 1,060 catalogue genes. A line joins two gene products with a physical association in the imported BioGRID release. Genes with no partner in the current view appear below the connected genes. Point size follows the number of partners. Drag to pan, or focus the plot and use the arrow keys. Highlight two genes to open their comparison from the map. The overview prioritizes highlighted genes, their neighbors and hubs. **All labels** gives each gene a labeled slot. Select a gene to inspect its records and return to the same viewpoint.

The pathway selector covers 14 human processes in Reactome release 98 and their descendants. These include DNA repair, autophagy, cell cycle checkpoints, telomere maintenance and mitochondrial biogenesis. HALO matches NCBI Gene IDs in GenAge and CellAge to Reactome’s all-levels assignments. The 178 pathways include 328 catalogue genes, with 2,064 memberships. Parent processes inherit members from their subpathways. A membership describes participation in that process. Filtering retains observed BioGRID pairs for which both genes belong to the selection. Each pathway links to a record with the original Reactome figure. [Reactome release 98 gene assignments](https://reactome.org/download/98/NCBI2Reactome_All_Levels.txt) · [Reactome downloads](https://reactome.org/download-data)

Reactome provides diagram artwork as SVG and the underlying process descriptions as SBGN-ML. HALO serves the release files byte for byte. Of the 178 pathways, 56 have their own diagram and the other 122 use their nearest diagrammed parent in the human pathway hierarchy. One parent, Signaling by Insulin receptor, adds a 57th figure. The record names the parent when applicable. High-level overviews link to the corresponding subpathways. [Reactome diagrams and data](https://reactome.org/download-data) · [Reactome artwork license](https://reactome.org/license/)

The 57 source figures contain 1,248 drawn reaction entries. A reaction can appear in more than one diagram. HALO reads the supplied reaction and participant names from SBGN glyphs, resolves arc endpoints through their ports and preserves whether a participant is an input, output, catalyst, stimulator or inhibitor. For 1,217 entries, the archived human NCBI-to-reaction table confirms the reaction vertex identifier and exact event name. The reaction search groups these by 1,191 distinct Reactome event IDs. Each of the other 31 entries retains its own diagram and glyph identifier. Each diagram has a downloadable reaction table in JSON as well as the original SBGN-ML. [SBGN process description](https://sbgn.github.io/)

Two reactions are connected when a production arc in one reaction and a consumption arc in the other meet at the same participant glyph in the same diagram. The 1,062 such connections retain the participant and both reaction glyphs. A reader can follow the product or trace an input back to its producer. The diagram can branch or revisit a reaction.

The 48 molecular diagrams support selection on the original artwork. HALO places a clickable target at the center of each SBGN reaction glyph using the SVG view box. Tests check all 1,248 centers against the corresponding square or circle in the release SVG. The nine overview drawings show subpathways. The downloadable artwork is the original Reactome file.

The release 98 reaction assignment table links 332 HALO genes to 903 of the displayed events, including events drawn in a parent figure. These counts use human NCBI Gene and verified event IDs. The 3,031 gene-to-event pairs retain the source codes TAS (traceable author statement) or IEA (inferred from electronic annotation). Participant roles come from the SBGN arcs and apply to the named molecular species, which may be a complex. [Reactome reaction assignments](https://download.reactome.org/98/NCBI2ReactomeReactions.txt)  [Gene Ontology assignment codes](https://geneontology.org/docs/guide-go-evidence-codes/)

The overview groups genes by connectivity using seeded Louvain community detection on the BioGRID pairs. Each group uses a precomputed force-directed layout. Lines between groups are drawn more lightly so local connections remain visible. Radial spreading and point separation make each gene easier to select. Small selections are laid out by connected component. Distances and orientation are drawing choices.

The pathway view contains four simplified diagrams of selected human reactions from Reactome release 98. In the overview, arrows mark regulatory or reaction steps. Dashed lines indicate complex membership, and double borders mark molecular complexes. Selecting a step with a matching bundled reaction displays its inputs, outputs, catalysts, stimulators and inhibitors around the recorded event. That event links to its glyph in the source diagram. Each overview relationship retains its Reactome record and selected papers. [mTOR signaling](https://reactome.org/content/detail/R-HSA-165159), [macroautophagy](https://reactome.org/content/detail/R-HSA-1632852), [DNA damage response](https://reactome.org/content/detail/R-HSA-2559586), [telomere extension](https://reactome.org/content/detail/R-HSA-171319), [pathway JSON](../frontend/src/data/pathways.json)

The telomere extension diagram follows the human telomerase complex from recruitment through RNA-template alignment and G-strand extension. Its three displayed components are TERT, TERC RNA and dyskerin. The assembly record lists additional subunits. [Reactome assembly record](https://reactome.org/content/detail/R-HSA-164616), [human telomerase structure](https://pubmed.ncbi.nlm.nih.gov/29695869/), [DNA-bound human telomerase structure](https://pubmed.ncbi.nlm.nih.gov/33883742/)

Cite the Reactome pathway along with release 98 and its DOI or stable identifier. The relationship panel also links to papers for individual reactions. [Reactome citation guide](https://reactome.org/cite) · [The Reactome Knowledgebase 2026](https://doi.org/10.1093/nar/gkaf1223) · [Reactome data license](https://reactome.org/license/)

Selecting a gene opens a figure with three relationship types.

| Line | Meaning | What to inspect |
| --- | --- | --- |
| Solid purple | BioGRID physical association between products of two human genes | Experimental method, paper, and individual BioGRID record |
| Dotted blue | CellAge senescence observations | Reported effect, senescence type, cell context and PMID |
| Dashed ochre | GenAge catalogue listing | Source entry and reasons for inclusion |

BioGRID includes assays that can capture direct binding or association within a larger complex. HALO shows these as undirected relationships, with interpretation grounded in the experimental methods. The publication count measures how many distinct articles appear in the imported slice. [BioGRID evidence codes](https://wiki.thebiogrid.org/doku.php/experimental_systems)

The curated diagram overview joins mTOR signaling and autophagy at the shared mTORC1 node. The DNA damage response and telomere extension occupy separate labeled rows. Search the atlas to open a gene's complete set of connections. Aging-related connections appear first, with physical associations ordered by distinct cited papers. The figure and table share the same filters and scroll within their panels.

Each figure exports as a standalone SVG with editable text, a legend and its source. HALO uses simplified relationship diagrams whose symbols are defined in the legend. [Systems Biology Graphical Notation specifications](https://sbgn.github.io/specifications)

## Example checks

In **Gene pairs**, a paper appears in both databases when its PMID occurs in a BioGRID assay for the exact pair and in a CellAge observation for at least one member. “Both genes in the CellAge study” requires a CellAge record for each member with that PMID. Multiple assays and observations can come from one paper. A shared reaction requires assignments for both NCBI Gene IDs to the same Reactome event in the bundled diagrams. Open the diagram for molecular roles. The JSON comparison retains assignment codes, individual assay and observation records, and PubMed citations.

**View both genes on the map** opens a two-gene figure. A physical association line shows the number of assays and papers and opens the assay records. The SVG download includes both gene names and the counts. When the pair has no BioGRID record, the figure shows the genes separately.

- Search `FRAP1`, select `MTOR`, and switch to Aging records. The two connections show a GenAge listing and a CellAge observation, each with a link to its source.
- Switch to physical associations and filter for `RICTOR`. The pair preview shows 55 papers and links to 85 BioGRID assay records. Selecting `Affinity Capture-MS` narrows the table and its TSV download to 10 records from eight papers.
- In the same preview, open the three assays for Sarbassov et al. (2004). Filtering that paper to `Affinity Capture-Western` returns BioGRID records 251020 and 251021. The paper and method are preserved in the shared URL. [Sarbassov et al.](https://pubmed.ncbi.nlm.nih.gov/15268862/)
- Select the CellAge connection for `ATF6`. Six observations come from two papers. Each observation links to its reported senescence type and cancer-cell context on the gene page.
- Open the whole graph export for analysis across multiple genes. The atlas figures and connection tables serve as entry points to the same published records.
