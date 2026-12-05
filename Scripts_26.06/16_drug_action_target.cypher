// Drug -> Target edges, typed by mechanism of action.
// Source: drug_mechanism_of_action (was: mechanismOfAction).
//
// No loader existed in Scripts/ for this, yet these 29 relationship types are
// what run_pipeline.py projects in place of the non-existent TARGETS type
// (INHIBITOR, ANTAGONIST, AGONIST, ...). See PROJECT-GUIDE section 4.
//
// The type name comes from the data, so this needs apoc.merge.relationship --
// the same dynamic-type trick Scripts/gorelationships.txt used, but merging
// rather than blindly creating so a re-run does not duplicate edges.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///drugActionTarget.csv' AS row
    RETURN row
    ",
    "
    MATCH (drug:Drug {DrugID: row.chemblIds})
    MATCH (target:Target {TargetID: row.targets})
    CALL apoc.merge.relationship(drug, row.actionType, {}, {}, target, {}) YIELD rel
    RETURN rel
    ",
    {batchSize: 10000, parallel: false}
)
