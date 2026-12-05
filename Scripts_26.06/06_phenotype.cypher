// Phenotype nodes (HPO). Source: disease_hpo (was: hpo). Port of
// Scripts/Phenotype.txt -- note the `PhentoypeName` misspelling is the actual
// property name in the 2024 graph and is preserved deliberately.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///phenotype.csv' AS row
    RETURN row
    ",
    "
    MERGE (p:Phenotype {PhenotypeID: row.id}) SET p.PhentoypeName = row.name
    ",
    {batchSize: 10000, parallel: true}
)
