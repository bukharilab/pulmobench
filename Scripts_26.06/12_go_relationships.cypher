// Target -> GO term edges, one statement per aspect.
//
// Scripts/gorelationships.txt matched the GO node through apoc.cypher.doIt with
// a dynamic label, then created the edge with apoc.create.relationship and a
// CASE on the category. Both go away here: three static statements are
// index-backed, idempotent, and read as ordinary Cypher.

CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///go_relationships.csv' AS row
    WITH row WHERE row.category = 'GO biological process'
    RETURN row
    ",
    "
    MATCH (target:Target {TargetID: row.id})
    MATCH (go:`GO biological process` {id: row.go_id})
    MERGE (target)-[:HAS_PROCESS]->(go)
    ",
    {batchSize: 10000, parallel: false}
);

CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///go_relationships.csv' AS row
    WITH row WHERE row.category = 'GO cellular component'
    RETURN row
    ",
    "
    MATCH (target:Target {TargetID: row.id})
    MATCH (go:`GO cellular component` {id: row.go_id})
    MERGE (target)-[:HAS_COMPONENT]->(go)
    ",
    {batchSize: 10000, parallel: false}
);

CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///go_relationships.csv' AS row
    WITH row WHERE row.category = 'GO molecular function'
    RETURN row
    ",
    "
    MATCH (target:Target {TargetID: row.id})
    MATCH (go:`GO molecular function` {id: row.go_id})
    MERGE (target)-[:HAS_FUNCTION]->(go)
    ",
    {batchSize: 10000, parallel: false}
)
