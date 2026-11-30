# HALO Ontology Foundation — Phase 0

Follows OBO Foundry (open, versioned, orthogonal reuse, common relations) + BioCypher
(adapters → ontology mapping → property-graph/RDF outputs) + W3C PROV-O/SKOS/SHACL/JSON-LD.
Neo4j is primary store; Neosemantics provides RDF exposure; OWL 2 RL reasoning is
materialized, never on hot read path.

## Design decisions

1. **Property graph first, RDF as export.** Cypher + Cytoscape.js give fastest MVP;
   JSON-LD/RDF-Turtle/OWL generated from same schema so agents + OBO tooling interoperate.
2. **Reuse, don't reinvent.** Genes→HGNC/Ensembl, proteins→UniProt, compounds→ChEMBL/PubChem,
   processes→GO, diseases→MONDO, anatomy→UBERON, cells→CL, chemicals→ChEBI, lit→MeSH/PMID.
   HALO mints `HALO:xxxxxxx` only for hallmarks, mechanisms, and unmapped interventions.
3. **Every assertion is a qualified edge.** Edge props: `evidence[]` (source, PMID/DOI,
   quote, species, study_type, method), `confidence` 0–1, `curator_status`
   (pending/approved/rejected), `created_at`, `extraction_method`. No bare triples.
4. **Hierarchies via RO-style relations:** SUBCLASS_OF, PART_OF, PARTICIPATES_IN,
   REGULATES, MEMBER_OF + MAPPED_TO for cross-refs. Enables OWL/SHACL validation.

## Node labels (22) & key props

Hallmark, Gene(symbol,hgnc,ensembl), Protein(uniprot), Pathway(reactome,kegg),
Mechanism, Compound(chembl,pubchem), Drug, Supplement, Disease(mondo),
Phenotype(hp), Biomarker, Study(pmid,doi,study_type,species), Paper, Trial(nct),
Tissue(uberon), CellType(cl), Organism(taxon), Intervention, Author(orcid),
Institution(ror), Patent, Company, OntologyClass(iri,ontology), EvidenceSource.

## Relationship types (25)

INHIBITS, ACTIVATES, UPREGULATES, DOWNREGULATES, METHYLATES, DEMETHYLATES,
ACETYLATES, DEACETYLATES, PHOSPHORYLATES, INTERACTS_WITH, TARGETS, MODULATES,
EXTENDS_LIFESPAN_IN, IMPROVES_HEALTHSPAN_IN, ASSOCIATED_WITH, CAUSES, REDUCES,
INCREASES, BIOMARKER_FOR, SUPPORTED_BY, CONTRADICTED_BY, CITED_IN, TESTED_IN,
PATENTED_BY, DEVELOPED_BY, MAPPED_TO, SUBCLASS_OF, PART_OF, PARTICIPATES_IN,
REGULATES, HAS_EVIDENCE.

Full property schemas + constraints + indexes + SHACL shapes:
`ontology/halo-schema.yaml`. JSON-LD context: `ontology/context.jsonld`.

## Normalization

`backend/app/services/normalizer.py` (Phase 4): case/punct folding → ChEBI/HGNC
lookup → synonym table (`data/seed/synonyms.json`) → curator review on collision.
Duplicate detection: same canonical ID OR (same label + same type + Jaro ≥0.92)
→ `REQUIRES_VALIDATION` merge task.

## Validation (SHACL-equivalent, enforced in API + tests)

- Every non-ontology edge has ≥1 evidence with source + species-or-in_vitro + study_type.
- confidence ≥0.8 requires ≥2 independent PMIDs OR 1 human study + curator approval.
- Drug→Gene must be directional (INHIBITS/ACTIVATES/MODULATES/TARGETS).
- EXTENDS_LIFESPAN_IN requires organism ≠ Homo sapiens (humans use TESTED_IN/ASSOCIATED_WITH).
- CONTRADICTED_BY edges never auto-approve; route to curator.
