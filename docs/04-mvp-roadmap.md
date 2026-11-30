# HALO research roadmap

HALO helps researchers find what connects an aging gene to other genes, pathways and studies. The public graph and its exports should let a reader follow each claim to its source and judge how much the evidence applies to their question.

## Published in 0.5.0

- GenAge and CellAge provide the initial 1,060 human genes. BioGRID adds physical interaction records for 6,932 distinct pairs among those genes.
- Gene and pair pages link to the underlying papers and record the experimental method. The map, search and downloads use the same versioned data.
- The source manifest records which releases and filters produced the graph. Checks verify the import, entity pages, search and exports.

## Next research milestones

1. Add pathway membership from a pinned human pathway release. Map by stable IDs, retain pathway hierarchy and distinguish membership from a direct physical or regulatory interaction. Validate the mappings against a set of known genes, including genes with multiple names.
2. Add study context to evidence where the source supplies it. Preserve organism, tissue or cell model, intervention, outcome and reported direction. Keep disagreement visible when studies report different outcomes. Test that human, animal and cell-culture evidence can be retrieved independently.
3. Audit coverage and evidence quality with a benchmark of real aging research questions. Record the expected genes, relationships and citations for each question. Report how often HALO finds them, and which gaps come from the source coverage or the search implementation.
4. Track changes between releases. Report added and removed entities, changed evidence and unmapped identifiers. Keep versioned snapshots and stable record links usable from scripts, papers and research assistants.

Each milestone should ship with a reproducible import, a source-level validation check, and a browser test for a research question that the previous release could not answer.
