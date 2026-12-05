# Competency questions

Fourteen plain-language questions that each graph should be able to answer about
PAH and IPF, answered on all five graphs. The answers are in `tab_cq.tex`
(Appendix table of the paper).

## Numbering

The code uses the IDs of an earlier framing. The paper numbers them CQ1–CQ14 in
the same order.

| Code | Paper | Code | Paper |
|---|---|---|---|
| D1-1 | CQ1 | D4-1 | CQ8 |
| D1-2 | CQ2 | D4-2 | CQ9 |
| D1-3 | CQ3 | D4-3 | CQ10 |
| D2-1 | CQ4 | D5-1 | CQ11 |
| D2-2 | CQ5 | D5-2 | CQ12 |
| D3-1 | CQ6 | D6-1 | CQ13 |
| D3-2 | CQ7 | D6-2 | CQ14 |

## Cross-checks

The primary answer to every question comes from Python code that uses the
benchmark's loaders and identifier mapping (`code/run_cqs.py`). The answers were
checked in five ways (`CQ_cross_check_counts.csv`):

| Check | Checks | Scope |
|---|---|---|
| Reconciliation: direct query vs re-run benchmark function vs stored result | 61 | 9 questions, 5 graphs |
| Re-implementation from the original release files, without the study's loaders | 150 | 7 questions, 4 public graphs |
| Cypher on the PulmoKG Neo4j 5.20 store | 51 | 9 questions, PulmoKG |
| SPARQL on an RDF (Turtle) export of each graph's relevant subgraph | 30 | 6 questions, 5 graphs |
| Full re-execution of all question code | 295 | 14 questions × 5 graphs |

Every check agreed. CQ5, CQ12 and CQ14 have no independent second implementation
and are checked only by the re-execution. All checks share the identifier
mapping and the graph content, so they confirm that the code reads each graph as
described, not that the graph itself is correct.

## Code

| File | Purpose |
|---|---|
| `code/run_cqs.py` | Answers the 14 questions on the five graphs and reconciles them with the benchmark |
| `code/cq_answerability_audit.py` | Records, for each question and graph, whether it can be answered and why not |
| `code/make_v15_assets.py`, `code/make_v16_assets.py` | Write the LaTeX tables and number macros |

These scripts were run in the authors' working tree and write to a
`PulmoBench_V1.5/` folder beside the repository root. They import the benchmark
modules from `pulmobench/`, read the inputs that `reproduce_v5.sh` downloads, and
the Cypher check needs the PulmoKG Neo4j store. They are provided as the record
of how the answers were produced.
