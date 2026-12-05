// Drug -> SideEffect edges. Source: openfda_significant_adverse_drug_reactions.
// Port of Scripts/sideeffectrelationships.txt.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///sideeffect_relationships.csv' AS row
    RETURN row
    ",
    "
    MATCH (drug:Drug {DrugID: row.chembl_id})
    MATCH (sideEffect:SideEffect {event: row.event})
    MERGE (drug)-[:CAUSES]->(sideEffect)
    ",
    {batchSize: 10000, parallel: false}
)
