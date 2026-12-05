// GO term nodes, one label per aspect. Source: target.go.
//
// Scripts/go.txt used apoc.create.node([row.category], ...) to get a dynamic
// label. Split into three static-label statements instead: MERGE is idempotent
// (apoc.create.node is not, so re-running the old script duplicated every term)
// and each statement is backed by the index from 00_constraints.cypher.
//
// GO nodes carry only `id`, matching the 2024 graph.

CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///go.csv' AS row
    WITH row WHERE row.category = 'GO biological process'
    RETURN row
    ",
    "
    MERGE (g:`GO biological process` {id: row.id})
    ",
    {batchSize: 10000, parallel: true}
);

CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///go.csv' AS row
    WITH row WHERE row.category = 'GO cellular component'
    RETURN row
    ",
    "
    MERGE (g:`GO cellular component` {id: row.id})
    ",
    {batchSize: 10000, parallel: true}
);

CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///go.csv' AS row
    WITH row WHERE row.category = 'GO molecular function'
    RETURN row
    ",
    "
    MERGE (g:`GO molecular function` {id: row.id})
    ",
    {batchSize: 10000, parallel: true}
)
