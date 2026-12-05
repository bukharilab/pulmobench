// Uniqueness constraints and indexes.
//
// The 2024 graph had NO constraints and no property indexes -- only the two
// built-in token lookups. Every relationship loader below does
// MATCH (:Drug {DrugID: ...}), which without an index is a full label scan per
// row. These must exist before the relationship loaders run.
//
// GO nodes get plain indexes rather than constraints: they carry only an `id`
// property and are split across three labels.

CREATE CONSTRAINT drug_id IF NOT EXISTS FOR (n:Drug) REQUIRE n.DrugID IS UNIQUE;

CREATE CONSTRAINT disease_id IF NOT EXISTS FOR (n:Disease) REQUIRE n.DiseaseID IS UNIQUE;

CREATE CONSTRAINT target_id IF NOT EXISTS FOR (n:Target) REQUIRE n.TargetID IS UNIQUE;

// Keyed on `event`: Open Targets 26.06 no longer publishes MedDRA codes.
CREATE CONSTRAINT sideeffect_event IF NOT EXISTS FOR (n:SideEffect) REQUIRE n.event IS UNIQUE;

CREATE CONSTRAINT phenotype_id IF NOT EXISTS FOR (n:Phenotype) REQUIRE n.PhenotypeID IS UNIQUE;

CREATE CONSTRAINT pathway_id IF NOT EXISTS FOR (n:Pathway) REQUIRE n.PathwayID IS UNIQUE;

CREATE INDEX go_process_id IF NOT EXISTS FOR (n:`GO biological process`) ON (n.id);

CREATE INDEX go_component_id IF NOT EXISTS FOR (n:`GO cellular component`) ON (n.id);

CREATE INDEX go_function_id IF NOT EXISTS FOR (n:`GO molecular function`) ON (n.id)
