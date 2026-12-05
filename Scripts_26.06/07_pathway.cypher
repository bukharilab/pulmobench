// Pathway nodes (Reactome). Source: target.pathways. Port of
// Scripts/Pathway.txt. The CSV header stays `pathwayName` even though the
// upstream field is now called `pathway`.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///pathways.csv' AS row
    RETURN row
    ",
    "
    MERGE (p:Pathway {PathwayID: row.pathwayId}) SET p.PathwayName = row.pathwayName
    ",
    {batchSize: 10000, parallel: true}
)
