// Pathway -> Disease edges, DERIVED (not an Open Targets relation).
//
// Open Targets gives pathways no disease relations at all, so the
// drug -> gene -> pathway -> disease route is not traversable in a graph
// built straight from the source files. derive_pathway_disease.py
// materialises this layer: for each pathway with >= 5 members, the mean
// member association with each disease, kept when that mean clears the
// build's own 0.25 association cutoff AND a 1,000-permutation null at
// alpha = 0.01 (seed 42). 4,794 edges as of the 26.06 build.
//
// The edge carries `score` (the mean member association) so every
// projection that asks for properties: ['score'] keeps working, plus the
// permutation p-value for provenance.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///pathwayDisease.csv' AS row
    RETURN row
    ",
    "
    MATCH (pathway:Pathway {PathwayID: row.pathwayId})
    MATCH (disease:Disease {DiseaseID: row.diseaseId})
    MERGE (pathway)-[r:IS_IMPLICATED_IN]->(disease)
    SET r.score = toFloat(row.score), r.pval = toFloat(row.pval)
    ",
    {batchSize: 10000, parallel: false}
)
