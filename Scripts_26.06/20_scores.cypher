// Give every relationship without a real score a constant 1.0.
//
// run_pipeline.py projects the graph with properties: ['score'] on EVERY
// relationship type, and gds.beta.pipeline.linkPrediction uses `score` as the
// FastRP relationshipWeightProperty. A missing property projects as NaN, which
// would poison the embeddings.
//
// Verified against the 2024 graph before it was rebuilt: all 38 relationship
// types had 100% score coverage, and every type except IS_ASSOCIATED_WITH had
// exactly one distinct value, 1.0. No script in Scripts/ ever set it -- this
// pass was run by hand in 2024 and never recorded.
CALL apoc.periodic.iterate(
    "
    MATCH ()-[r]->() WHERE r.score IS NULL RETURN r
    ",
    "
    SET r.score = 1.0
    ",
    {batchSize: 10000, parallel: false}
)
