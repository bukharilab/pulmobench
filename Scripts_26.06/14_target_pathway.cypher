// Target -> Pathway edges. Source: target.pathways.
//
// No loader for this existed in Scripts/, even though the 2024 graph holds
// 46,373 HAS_PATHWAY edges -- it was run ad hoc and never saved.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///targetPathway.csv' AS row
    RETURN row
    ",
    "
    MATCH (target:Target {TargetID: row.targetId})
    MATCH (pathway:Pathway {PathwayID: row.pathwayId})
    MERGE (target)-[:HAS_PATHWAY]->(pathway)
    ",
    {batchSize: 10000, parallel: false}
)
