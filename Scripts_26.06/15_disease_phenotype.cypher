// Disease -> Phenotype edges. Source: disease_phenotype (was: diseaseToPhenotype).
//
// No loader for this existed in Scripts/ either, despite 150,974 HAS_PHENOTYPE
// edges in the 2024 graph.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///diseaseToPhenotype.csv' AS row
    RETURN row
    ",
    "
    MATCH (disease:Disease {DiseaseID: row.disease})
    MATCH (phenotype:Phenotype {PhenotypeID: row.phenotype})
    MERGE (disease)-[:HAS_PHENOTYPE]->(phenotype)
    ",
    {batchSize: 10000, parallel: false}
)
