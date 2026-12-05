// Drug nodes. Source: drug_molecule (was: drugs). Port of Scripts/drug.txt with
// the Google Drive URL replaced by the bind-mounted import directory.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///drug.csv' AS row
    RETURN row
    ",
    "
    MERGE (d:Drug {DrugID: row.id}) SET d.DrugName = row.name
    ",
    {batchSize: 10000, parallel: true}
)
