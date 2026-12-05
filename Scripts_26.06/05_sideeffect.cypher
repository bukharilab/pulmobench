// SideEffect nodes. Source: openfda_significant_adverse_drug_reactions
// (was: sideeffects). Port of Scripts/sideeffect.txt.
//
// Keyed on `event`, not MeddraCode. Open Targets no longer publishes MedDRA
// codes -- the column survives in 26.06 but is empty on every row, MedDRA being
// a licensed vocabulary. Nodes therefore carry only `event`, where the 2024
// graph had MeddraCode + event.
CALL apoc.periodic.iterate(
    "
    LOAD CSV WITH HEADERS FROM 'file:///sideeffect.csv' AS row
    RETURN row
    ",
    "
    MERGE (s:SideEffect {event: row.event})
    ",
    {batchSize: 10000, parallel: true}
)
