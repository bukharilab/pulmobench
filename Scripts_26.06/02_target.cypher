// Target nodes. Source: target (was: targets). Port of Scripts/target.txt.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///target.csv' AS row
    RETURN row
    ",
    "
    MERGE (t:Target {TargetID: row.id})
    SET t.TargetSymbol = row.approvedSymbol, t.TargetName = row.approvedName
    ",
    {batchSize: 10000, parallel: true}
)
