// HALO hero queries (Phase 3) — all parameterized, read-only
// Q1: compounds inhibiting senescence with human evidence
MATCH (c:Compound|Drug)-[r:INHIBITS|REDUCES|TARGETS]->(m:Mechanism|Hallmark)
WHERE (m.halo_id='HALO:000008' OR m.label CONTAINS 'senescence') AND r.confidence >= 0.5
AND ANY(e IN r.evidence WHERE e.species='Homo sapiens')
RETURN c, r, m LIMIT 50;
// Q2: genes linking mitochondrial dysfunction <-> chronic inflammation
MATCH (g:Gene)-[:PARTICIPATES_IN|ASSOCIATED_WITH|REGULATES]-(h1:Hallmark),
      (g)-[:PARTICIPATES_IN|ASSOCIATED_WITH|REGULATES]-(h2:Hallmark)
WHERE h1.halo_id='HALO:000007' AND h2.halo_id='HALO:000011'
RETURN g, h1, h2 LIMIT 50;
// Q3: mTOR compounds with senescence effects
MATCH (c)-[r1:INHIBITS|TARGETS]->(g:Gene {symbol:'MTOR'}),
      (c)-[r2:MODULATES|REDUCES|ASSOCIATED_WITH]-(m)
WHERE m.halo_id='HALO:000008' OR m.label CONTAINS 'senescence'
RETURN c, r1, g, r2, m LIMIT 50;
// Q4: biomarkers for epigenetic age acceleration
MATCH (b:Biomarker)-[r:BIOMARKER_FOR]->(h:Hallmark {halo_id:'HALO:000003'})
RETURN b, r ORDER BY r.confidence DESC LIMIT 50;
// Q5: mouse-healthspan interventions with human trial data
MATCH (i:Intervention|Compound|Drug)-[r1:IMPROVES_HEALTHSPAN_IN|EXTENDS_LIFESPAN_IN]->(o:Organism),
      (i)-[r2:TESTED_IN]->(t:Trial)
WHERE o.taxon='Mus musculus'
RETURN i, r1, o, r2, t LIMIT 50;
// Q6: pathways linking proteostasis <-> macroautophagy
MATCH (p:Pathway)-[:PART_OF|PARTICIPATES_IN|ASSOCIATED_WITH]-(h1:Hallmark),
      (p)-[:PART_OF|PARTICIPATES_IN|ASSOCIATED_WITH]-(h2:Hallmark)
WHERE h1.halo_id='HALO:000004' AND h2.halo_id='HALO:000005'
RETURN p, h1, h2 LIMIT 50;
