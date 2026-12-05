# PulmoBench — Benchmark Card

**Version** 0.5 (manuscript v5) · **Date** 2026-10-12 · **Status** prepared for release; not yet public, no DOI

## What this benchmark measures

Whether a biomedical knowledge graph represents what is needed to reason about
drug repurposing for rare pulmonary diseases, before any model is trained on
it. It measures the graph, not a method. PulmoBench is the framework; PulmoKG
is one of the graphs it evaluates.

**Self-evaluation.** The authors built both PulmoKG and PulmoBench. Every
metric runs through the same code for every graph, and `REPRODUCE.md` lets an
outside party regenerate every number from public inputs.

## Composition

| Component | Contents |
|---|---|
| Core panel v1.2 | PAH and IPF: 2 concepts, 9 PAH Group 1 subtypes, 15 therapies with targets, 23 disease genes (49 assertions) |
| Extension tier v5 | CF, LAM, CTEPH, AATD: OLS-verified identifiers, approved therapies derived from FDA label indication text (12 therapies). No gene lists. |
| Graphs | PulmoKG (Open Targets 26.06), PrimeKG (Dataverse v2.1), Hetionet v1.0, DRKG (2020), BioKG v1.0.0 |
| Cross-graph dimensions | D1 coverage, D2 granularity, D3 therapeutic, D4 mechanism, D5 provenance and composition, D6 matched rare-vs-common controls |
| Single-graph diagnostics | D7 temporal stability, D8 leakage (PulmoKG only; adapted from prior work) |
| Downstream | Native and common (1,441-drug) pools; three hand-built scorers; per-positive ranks; exact permutation tests; leakage control |
| Learned robustness check | DistMult, ComplEx, RotatE, R-GCN; 5 seeds; fixed hyperparameters. A robustness check, not a model leaderboard. |
| Confound test | PulmoKG association layer rebuilt without known-drug evidence (Open Targets `clinical_precedence`) |

## Intended use

Comparing biomedical KGs for disease-specific repurposing readiness, and
establishing what a graph can support before a modelling programme commits to
it.

## Out of scope

Therapeutic claims. A path in a graph is not evidence of a mechanism, and a
ranked candidate is not a treatment.

## Known limitations

- **Clinical review pending** for both panel tiers. This is required before
  external submission; `PulmoBench_clinical_review_packet_v1.2.xlsx` is the
  review instrument.
- **Small numbers of positives** (PAH 7, CF 4 in the common pool), so
  per-positive ranks are reported alongside every lift.
- **Unresolved disease entities** in the MeSH-keyed graphs (DRKG, BioKG).
- **The extension tier is automatically derived** and has no gene lists.
- **D7 and D8 cover PulmoKG only**, one release pair.

## Ontology-drift and representation findings

- DOID has no PAH term, and DRKG has only MeSH *Hypertension, Pulmonary*, so
  PAH is not evaluable in Hetionet or DRKG.
- 7 of the 9 MONDO subtype IDs used by PrimeKG are obsolete, and 6 Group 1
  subtypes have no current MONDO term.
- CTEPH has no DOID term and no exact MeSH term; LAM has no DOID term.
- SSc-ILD has no term in MONDO, EFO or ORDO.

## Reproduction

See `REPRODUCE.md` and `reproduce_v5.sh`. Inputs are pinned by checksum in
`input_checksums.sha256`; results are compared with `expected_results.sha256`.
