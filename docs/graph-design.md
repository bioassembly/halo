# Research and graph design

## Community findings

Alzahrani and Fernstad surveyed 98 users of complex biological network tools and interviewed five. Respondents ranked filtering as the most important general feature. Interviewees wanted to isolate relevant data and described difficulty working with large networks. The study covers biological network tool users across backgrounds. HALO applies those findings to aging research. [Alzahrani and Fernstad, 2023](https://journals.sagepub.com/doi/10.1177/14738716231181545)

A controlled visualization study found that matrices supported many adjacency and comparison tasks in denser graphs. Biological network figure guidance recommends choosing a representation for the specific question and labeling what the marks mean. HALO uses a coverage map for scope, a small link diagram for a selected neighborhood, and a table for checking and filtering all of its connections. [Ghoniem et al., 2005](https://journals.sagepub.com/doi/abs/10.1057/palgrave.ivs.9500092) · [Marai et al., 2019](https://doi.org/10.1371/journal.pcbi.1007244)

## Reading a connection

The upcoming pathway view opens in 3D and offers a 2D view for close reading. Three human excerpts use Reactome release 98. Solid arrows show regulatory steps and dashed arrows show complex membership. Select a relationship for its Reactome identifier, experimental context and cited papers. The mTORC1 node links mTOR signaling to autophagy initiation. The downloadable JSON contains the same nodes, relationships and identifiers. [mTOR signaling](https://reactome.org/content/detail/R-HSA-165159) · [Macroautophagy](https://reactome.org/content/detail/R-HSA-1632852) · [DNA damage response](https://reactome.org/content/detail/R-HSA-2559586) · [Reactome data license](https://reactome.org/license/) · [Pathway JSON](../frontend/src/data/pathways.json)

Cite the Reactome pathway along with release 98 and its DOI or stable identifier. The relationship panel also links to papers for individual reactions. [Reactome citation guide](https://reactome.org/cite) · [The Reactome Knowledgebase 2026](https://doi.org/10.1093/nar/gkaf1223)

The full gene atlas has its own legend for physical associations and catalogue entries.

| Line | Meaning | What to inspect |
| --- | --- | --- |
| Solid purple | BioGRID physical association between products of two human genes | Experimental method, paper, and individual BioGRID record |
| Dotted blue | CellAge senescence observations | Reported effect, senescence type, cell context and PMID |
| Dashed ochre | GenAge catalogue listing | Source entry and reasons for inclusion |

BioGRID includes assays that can capture direct binding or association within a larger complex. HALO shows these as undirected relationships, with interpretation grounded in the experimental methods. The publication count measures how many distinct articles appear in the imported slice. [BioGRID evidence codes](https://wiki.thebiogrid.org/doku.php/experimental_systems)

The coverage map arranges entities by source membership. A focused diagram shows up to 12 connections. Aging-related connections appear first, with physical associations ordered by the number of distinct cited papers. Use the table for the full list and apply the relationship type or text filter to find a specific connection.

## Example checks

- Search `FRAP1`, select `MTOR`, and switch to Aging records. The two connections show a GenAge listing and a CellAge observation, each with a link to its source.
- Switch to physical associations and filter for `RICTOR`. The pair preview shows 55 papers and links to 85 BioGRID records. Method labels distinguish affinity capture with western blotting and mass spectrometry.
- Open the whole graph export for analysis across multiple genes. The coverage map and focused diagrams serve as entry points to the same published records.
