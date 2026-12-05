# Results

The files behind every number in the paper.

## Provenance

- `released/` holds the v5 release results, written by the code in this
  repository. Their canonical digests match
  `../pulmobench/release_v5/expected_results.sha256`; check with
  `python pulmobench/result_digest.py check pulmobench/release_v5/expected_results.sha256`
  after copying them to `tempResults/`, or after a fresh run.
- `released/pulmokg_association_nokd_v5.tsv` is the rebuilt gene–disease edge set
  without known-drug evidence (written E_GX^- in the paper), from the same run.
- `new_computations/` holds the tables added for the preprint, written by
  `pulmobench/specificity_graph_level.py` and `pulmobench/path_level.py`. Both
  scripts reproduce these files exactly.

## Files

| Path | Contents |
|---|---|
| `released/pulmobench_v5.json` | Graph-level measurements, downstream ranking, sensitivity runs, extension tier |
| `released/pulmobench_mapping_v5.tsv` | Every mapping attempt (entity × graph): route, status, flags |
| `released/pulmokg_association_rebuild_v5.json` | Known-drug ablation: recovered weights, validation, edges kept and lost |
| `released/pulmokg_association_nokd_v5.tsv` | PulmoKG gene–disease edges without known-drug evidence |
| `released/pulmobench_v5_learned.json` | Learned link-prediction models |
| `new_computations/specificity_graph_level.csv` | Graph-level specificity per graph |
| `new_computations/specificity_per_drug.csv` | Per-drug counts behind graph-level specificity |
| `new_computations/path_level_per_therapy.csv` | Path-level tests per therapy and graph |
| `new_computations/graph_level_shares.csv` | Graph-level shares for the four properties |
| `new_computations/known_drug_loss_vs_controls.csv` | Share of each disease's gene–disease edges lost to the known-drug ablation, PAH and IPF vs matched controls |

## Paper quantity → file and field

`G` is a graph name in `graphs`.

| Paper | Symbol | File and field |
|---|---|---|
| Reachability, graph: panel entities with a node | R̄_N | `pulmobench_v5.json` → `graphs.G.mapping` (`mapped` / `attempts`) |
| Reachability, graph: therapies with an edge to a recorded target | R̄_DG | `graphs.G.D4.drug_target` ([hit, n]) |
| Reachability, graph: recorded genes with an edge to their disease | R̄_GX(x) | `graphs.G.D4.disease_gene.PAH` / `.IPF` (`hit`, `n`, `evaluable`) |
| Specificity, graph | S̄ | `specificity_graph_level.csv` (`S_bar`) |
| Provenance, graph | P̄ | `graphs.G.D5a_provenance.edge.originating_source` (percent of edges) |
| Provenance, graph, nodes | – | `graphs.G.D5a_provenance.node.originating_source` |
| Independence, graph | Ī | `pulmokg_association_rebuild_v5.json`: (edges published − edges lost) / edges published |
| Reachability, specificity, provenance and independence, path | R(d), S(d), P(d), I(d) | `path_level_per_therapy.csv` (`R`, `S`, `P`, `I`, `ready`) |
| Independence, effect on ranking | – | `graphs.PulmoKG-noKD` vs `graphs.PulmoKG` in `pulmobench_v5.json` |
| Downstream ranking (degree, mechanistic, analogue scorers) | – | `pulmobench_v5.json` → `graphs.G.downstream`; pooled: `downstream` |
| Learned models | – | `pulmobench_v5_learned.json` → `results` |
| Known-drug loss, PAH and IPF vs controls | – | `known_drug_loss_vs_controls.csv` |
| Rare-disease sparsity | – | `graphs.G.D6.PAH` / `.IPF` |
| Sensitivity: label-based mappings dropped | – | `sensitivity_exclude_label_mappings.G` |
| Drug–disease edges (define the ranking's held-out edges) | – | `graphs.G.D3` |

## Earlier dimension names

The code uses the six dimensions of an earlier framing. D1 (coverage) is now
part of reachability; D2 (disease classification) is reported only as
competency questions CQ4–CQ5; D3 (therapy edges) sets up the ranking task;
D4 (mechanistic connectivity) is reachability and specificity; D5 (provenance)
is provenance; D6 (sparsity) is the rare-disease analysis.

## Path-level conventions

A path is d → g → x_d, where x_d is the panel disease or one of its panel
subtypes. Paths are counted once per middle gene, and an edge on several paths
is counted once. Specificity is undefined for pirfenidone, which has no recorded
target, so its denominator is the number of evaluable therapies with a target.
