# Research and graph design

## Community findings

Alzahrani and Fernstad surveyed 98 users of complex biological network tools and interviewed five. Respondents ranked filtering as the most important general feature. Interviewees wanted to isolate relevant data and described difficulty working with large networks. The study covers biological network tool users across backgrounds. HALO applies those findings to aging research. [Alzahrani and Fernstad, 2023](https://journals.sagepub.com/doi/10.1177/14738716231181545)

A controlled visualization study found that matrices supported many adjacency and comparison tasks in denser graphs. Biological network figure guidance recommends choosing a representation for the specific question and labeling what the marks mean. HALO opens the atlas on a curated pathway overview and uses a focused figure and a searchable table for each gene’s connections. [Ghoniem et al., 2005](https://journals.sagepub.com/doi/abs/10.1057/palgrave.ivs.9500092) · [Marai et al., 2019](https://doi.org/10.1371/journal.pcbi.1007244)

## Reading a connection

The pathway view contains four human excerpts from Reactome release 98. Arrows mark regulatory or reaction steps. Dashed lines indicate complex membership, and double borders mark molecular complexes. Each relationship links to its Reactome record and selected papers. The downloadable JSON preserves the same participants and identifiers. [mTOR signaling](https://reactome.org/content/detail/R-HSA-165159), [macroautophagy](https://reactome.org/content/detail/R-HSA-1632852), [DNA damage response](https://reactome.org/content/detail/R-HSA-2559586), [telomere extension](https://reactome.org/content/detail/R-HSA-171319), [pathway JSON](../frontend/src/data/pathways.json)

The telomere excerpt follows the human telomerase complex from recruitment through RNA-template alignment and G-strand extension. Its three displayed components are TERT, TERC RNA and dyskerin. The assembly record lists additional subunits. [Reactome assembly record](https://reactome.org/content/detail/R-HSA-164616), [human telomerase structure](https://pubmed.ncbi.nlm.nih.gov/29695869/), [DNA-bound human telomerase structure](https://pubmed.ncbi.nlm.nih.gov/33883742/)

Cite the Reactome pathway along with release 98 and its DOI or stable identifier. The relationship panel also links to papers for individual reactions. [Reactome citation guide](https://reactome.org/cite) · [The Reactome Knowledgebase 2026](https://doi.org/10.1093/nar/gkaf1223) · [Reactome data license](https://reactome.org/license/)

The full gene atlas has its own legend for physical associations and catalogue entries.

| Line | Meaning | What to inspect |
| --- | --- | --- |
| Solid purple | BioGRID physical association between products of two human genes | Experimental method, paper, and individual BioGRID record |
| Dotted blue | CellAge senescence observations | Reported effect, senescence type, cell context and PMID |
| Dashed ochre | GenAge catalogue listing | Source entry and reasons for inclusion |

BioGRID includes assays that can capture direct binding or association within a larger complex. HALO shows these as undirected relationships, with interpretation grounded in the experimental methods. The publication count measures how many distinct articles appear in the imported slice. [BioGRID evidence codes](https://wiki.thebiogrid.org/doku.php/experimental_systems)

The overview joins mTOR signaling and autophagy at the shared mTORC1 node. The DNA damage response and telomere extension occupy separate labeled rows. Search the atlas to open a figure with up to 12 connections for any gene. Aging-related connections appear first, with physical associations ordered by distinct cited papers. The connection table covers all partners, and its filters also apply to the figure.

Each figure exports as a standalone SVG with editable text, a legend and its source. HALO uses simplified relationship diagrams whose symbols are defined in the legend. [Systems Biology Graphical Notation specifications](https://sbgn.github.io/specifications)

## Example checks

- Search `FRAP1`, select `MTOR`, and switch to Aging records. The two connections show a GenAge listing and a CellAge observation, each with a link to its source.
- Switch to physical associations and filter for `RICTOR`. The pair preview shows 55 papers and links to 85 BioGRID assay records. Selecting `Affinity Capture-MS` narrows the table and its TSV download to 10 records from eight papers.
- In the same preview, open the three assays for Sarbassov et al. (2004). Filtering that paper to `Affinity Capture-Western` returns BioGRID records 251020 and 251021. The paper and method are preserved in the shared URL. [Sarbassov et al.](https://pubmed.ncbi.nlm.nih.gov/15268862/)
- Select the CellAge connection for `ATF6`. Six observations come from two papers. Each observation links to its reported senescence type and cancer-cell context on the gene page.
- Open the whole graph export for analysis across multiple genes. The atlas figures and connection tables serve as entry points to the same published records.
