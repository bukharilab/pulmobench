// Target -> Disease association edges, filtered at score >= 0.25.
// Source: association_overall_direct (was: associationByOverallDirect).
// Port of Scripts/associationfiltered.txt.
//
// This is the only relationship type carrying a real score; everything else
// gets a constant 1.0 in 20_scores.cypher.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///association_filtered.csv' AS row
    RETURN row
    ",
    "
    MATCH (disease:Disease {DiseaseID: row.diseaseId})
    MATCH (target:Target {TargetID: row.targetId})
    MERGE (target)-[r:IS_ASSOCIATED_WITH]->(disease)
    SET r.score = toFloat(row.score)
    ",
    {batchSize: 10000, parallel: false}
)
