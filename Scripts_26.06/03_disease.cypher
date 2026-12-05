// Disease nodes. Source: disease (was: diseases). Port of Scripts/disease.txt.
// The WHERE guards against an unfiltered disease.csv: only genuine disease
// ontologies (MONDO/EFO/Orphanet) become Disease nodes -- OBA/HP/GO et al.
// are measurements, phenotypes and processes, not treatable diseases.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///disease.csv' AS row
    WITH row WHERE row.id STARTS WITH 'MONDO_' OR row.id STARTS WITH 'EFO_' OR row.id STARTS WITH 'Orphanet_'
    RETURN row
    ",
    "
    MERGE (d:Disease {DiseaseID: row.id}) SET d.DiseaseName = row.name
    ",
    {batchSize: 10000, parallel: true}
)
