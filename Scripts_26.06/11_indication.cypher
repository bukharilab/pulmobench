// Drug -> Disease TREATS edges. Source: clinical_indication (was: indication).
// Port of Scripts/indication.txt.
//
// Unlike 2024 this covers ALL clinical stages, not just approved indications.
// maxClinicalStage is kept on the edge so approval-only can be recovered with
//   MATCH ()-[t:TREATS]->() WHERE t.maxClinicalStage = 'APPROVAL'
// TREATS is the pipeline's prediction target, so this changes what it learns.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///indication.csv' AS row
    RETURN row
    ",
    "
    MATCH (drug:Drug {DrugID: row.id})
    MATCH (disease:Disease {DiseaseID: row.approvedIndications})
    MERGE (drug)-[t:TREATS]->(disease)
    SET t.maxClinicalStage = row.maxClinicalStage
    ",
    {batchSize: 10000, parallel: false}
)
