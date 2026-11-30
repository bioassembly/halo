// HALO Neo4j constraints + indexes v1 (Phase 3) — apply via cypher-shell
CREATE CONSTRAINT halo_hallmark_id IF NOT EXISTS FOR (h:Hallmark) REQUIRE h.halo_id IS UNIQUE;
CREATE CONSTRAINT halo_study_pmid IF NOT EXISTS FOR (s:Study) REQUIRE s.pmid IS UNIQUE;
CREATE CONSTRAINT halo_trial_nct IF NOT EXISTS FOR (t:Trial) REQUIRE t.nct IS UNIQUE;
CREATE CONSTRAINT halo_gene_hgnc IF NOT EXISTS FOR (g:Gene) REQUIRE g.hgnc IS UNIQUE;
CREATE CONSTRAINT halo_protein_uniprot IF NOT EXISTS FOR (p:Protein) REQUIRE p.uniprot IS UNIQUE;
CREATE CONSTRAINT halo_compound_chembl IF NOT EXISTS FOR (c:Compound) REQUIRE c.chembl IS UNIQUE;
CREATE INDEX halo_gene_symbol IF NOT EXISTS FOR (g:Gene) ON (g.symbol);
CREATE INDEX halo_entity_type IF NOT EXISTS FOR (n:EvidenceSource) ON (n.source);
CREATE INDEX halo_rel_conf IF NOT EXISTS FOR ()-[r:ASSOCIATED_WITH]-() ON (r.confidence);
