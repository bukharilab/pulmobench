> **Part of [RESPOND](https://github.com/bukharilab/RESPOND-Research)** — NIH/NHLBI research on hybrid neuro-symbolic drug repurposing for respiratory disorders. PulmoBench remains an independent benchmark repository with its own artifacts, releases and citation. [Explore the research atlas](https://huggingface.co/spaces/BukhariLab/ResearchAtlas).

<p align="center">
  <img src="logo.svg"
       alt="PulmoBench" width="630">
</p>

<h3 align="center">
  Evaluating Biomedical Knowledge Graph Readiness for
  Explainable Drug Repurposing in Pulmonary Diseases
</h3>

<p align="center">
  An NIH-funded research initiative<br>
  <strong>Bukhari Lab | St. John's University</strong>
</p>

Khawar Shakeel, Neeam Shahriar Hayder, Behraj Khan, Syed Ahmad Chan Bukhari
St. John's University

Preprint: arXiv (link to be added on posting)

[![Hugging Face benchmark card](https://img.shields.io/badge/Hugging_Face-Benchmark_Card-DAA520?style=for-the-badge)](https://huggingface.co/datasets/BukhariLab/PulmoBench)

The Hugging Face card documents the benchmark and release plan. Code, public panel files and reproducibility materials remain here; no source graph data or benchmark files have been uploaded to Hugging Face.

---

Knowledge graphs (KGs) are often proposed as the explanation layer for drug
repurposing models: a ranked drug is justified by a drug → gene → disease path in
the graph. PulmoBench asks whether a graph actually holds such a path before any
model is trained on it. It tests five public and project-built biomedical KGs
against an independent reference panel of 49 assertions about two rare pulmonary
diseases, pulmonary arterial hypertension (PAH) and idiopathic pulmonary fibrosis
(IPF).

PulmoBench asks four questions of a path:

| Property | Question |
|---|---|
| **Reachability** | Does a drug → gene → disease path exist? |
| **Specificity** | Does it run through a target the panel records for the drug? |
| **Provenance** | Does every edge on it name a source? |
| **Independence** | Does it survive when evidence from the drug's own approval is removed? |

Each property is measured at two scopes: at **graph level**, as a share of the
graph's entities or edges, and at **path level**, for each of the panel's 15
therapies.

## Results at a glance

No therapy in any graph had a path that satisfied all four properties, and the
graphs stopped at different tests.

| Graph | Therapies with a path | Path through a recorded target | Path edges with a source | Paths kept without known-drug evidence |
|---|---|---|---|---|
| PulmoKG | 14/15 | 14/14 | 0/60 | 0/33 |
| DRKG | 2/2 | 0/1 | 8/8 | n/a |
| PrimeKG | 0/14 | – | – | – |
| BioKG | 0/14 | – | – | – |
| Hetionet | not evaluable (no PAH node; both IPF therapies absent) | | | |

Graph-level shares look far better than these path-level counts. For example,
PulmoKG keeps 92% of its gene–disease edges after the known-drug ablation, but
none of its 33 panel paths. The full tables and figures are in `results/` and
`figures/`.

## Repository layout

```
.
├── pulmobench/                 benchmark code and reference panel
│   ├── panel_v1.2.json         reference panel; pipeline input of record
│   ├── panel_v1.3.json         released panel: v1.2 plus a verification record per assertion
│   ├── assertion_verification_v1_3.json
│   ├── extension_panel_v5.json extension tier (CF, LAM, CTEPH, AATD); not in the main text
│   ├── benchmark_v3.py, benchmark_v4.py, benchmark_v5.py
│   │                           graph loaders, identifier mapping and graph-level measurements
│   ├── xrefs.py                canonical disease, drug and gene indexes
│   ├── association_rebuild_v5.py
│   │                           known-drug ablation of PulmoKG's gene–disease edges
│   ├── learned_v5.py, models_v5.py
│   │                           learned link-prediction models (DistMult, ComplEx, RotatE, R-GCN)
│   ├── specificity_graph_level.py
│   │                           graph-level specificity
│   ├── path_level.py           path-level tests, graph-level shares, known-drug loss vs controls
│   ├── removal_sensitivity_v5.py
│   │                           known-drug removal by gene and at five thresholds (0.10–0.50)
│   ├── drkg_gnbr_ablation_v5.py
│   │                           DRKG with its two drug-literature gene–disease relations removed
│   ├── verify_panel_v4.py, make_panel_v1_2.py, make_panel_v1_3.py, extension_panel_v5.py
│   │                           panel construction and verification
│   ├── result_digest.py        canonical digests of the result files
│   └── release_v5/             reproduction script, checksums, lock file, panel documents
├── build_csvs.py, derive_pathway_disease.py, run_load.py, Scripts_26.06/
│                               build PulmoKG from Open Targets 26.06 into Neo4j 5.20
├── download_ot.sh              download the Open Targets 26.06 inputs
├── experiments/ot_releases.py  Open Targets archive layout, read by the known-drug removal scripts
├── docker-compose.yml          Neo4j 5.20 for PulmoKG
├── results/
│   ├── released/               result files behind every number in the paper
│   └── new_computations/       path-level and graph-level tables added for the preprint
├── competency_questions/       14 competency questions and their cross-checks
└── figures/                    paper figures (PDF, PNG or SVG) and the scripts for Figures 1 and 3
```

## Using the released results

Every number in the paper can be read from `results/` without running anything.
`results/README.md` maps each quantity in the paper to the file and field that
holds it.

```python
import json, pandas as pd
res = json.load(open("results/released/pulmobench_v5.json"))
path = pd.read_csv("results/new_computations/path_level_per_therapy.csv")
print(path.groupby("graph")[["R", "S", "P", "ready"]].sum())
```

## Reproducing the paper

The full run downloads every input at a pinned version, checks each against its
SHA-256 checksum, rebuilds PulmoKG, re-runs the pipeline and compares each result
file with the released digest.

**Requirements.** macOS or Linux with bash, curl, Docker (at least 8 GB of memory
for Docker) and Python 3.13; about 20 GB of free disk; network access to EBI,
Harvard Dataverse, GitHub, AWS S3, Google Cloud Storage and NLM. The learned models
take several CPU hours; everything else takes about 30 minutes.

```bash
bash pulmobench/release_v5/reproduce_v5.sh                 # everything
SKIP_LEARNED=1 bash pulmobench/release_v5/reproduce_v5.sh  # without the learned models
REVERIFY=1 bash pulmobench/release_v5/reproduce_v5.sh      # also re-query OLS4 and openFDA
```

The script prints `MATCH` or `DIFFERS` for each result file. The graph-level
measurements, the known-drug ablation and the downstream ranking should match
exactly. The learned models match exactly on the same CPU architecture and thread
count, with small floating-point differences possible elsewhere.

The tables added for the preprint are computed from the same inputs:

```bash
python pulmobench/specificity_graph_level.py --kg-dir external_kgs \
    --out results/new_computations
python pulmobench/path_level.py
```

`path_level.py` reads the released result files by default; pass
`--results tempResults` to use a fresh run instead.

The known-drug removal by gene and by threshold (Table 7, Table 14, Figure 5)
and the DRKG relation-removal test are computed by:

```bash
PYTHONHASHSEED=0 python pulmobench/removal_sensitivity_v5.py
PYTHONHASHSEED=0 python pulmobench/drkg_gnbr_ablation_v5.py --kg-dir external_kgs
```

Both write to `results/new_computations/` and reproduce the files there exactly.

## Evaluating another disease

The reference panel is the only disease-specific input. Every step reads the
panel's diseases from the panel file, so a panel of the same shape for another
disease runs without changes to the code. Point `PULMOBENCH_PANEL` at it:

```bash
PULMOBENCH_PANEL=path/to/my_panel.json PYTHONHASHSEED=0 \
    python pulmobench/benchmark_v5.py --kg-dir external_kgs --output-dir my_results
```

The default is `pulmobench/panel_v1.2.json`, the PAH and IPF panel of the paper.
A panel needs, for each disease, its identifiers and subtypes, its therapies with
approval status and recorded targets, and its disease genes (see
`panel_v1.2.json`). Learned models are trained for a panel disease only when the
panel records at least 3 approved therapies for it (`MIN_LEARNED_POSITIVES` in
`learned_v5.py`). A new graph needs its own loader in `benchmark_v4.py` or
`benchmark_v5.py`.

## Graphs and inputs

| Graph | Version | Source |
|---|---|---|
| PulmoKG | built from Open Targets Platform 26.06 | this repository |
| PrimeKG | Harvard Dataverse v2.1 | https://doi.org/10.7910/DVN/IXA7BM |
| Hetionet | v1.0 | https://github.com/hetio/hetionet |
| DRKG | 2020 release | https://github.com/gnn4dr/DRKG |
| BioKG | v1.0.0 | https://github.com/dsi-bdi/biokg |

Identifiers are mapped through MONDO (v2026-09-01), the Disease Ontology
(v2026-09-30), HGNC (monthly release 2026-10-06) and MeSH 2025. The four public
graphs are not redistributed here; `reproduce_v5.sh` downloads them from their
maintainers and checks them against `pulmobench/release_v5/input_checksums.sha256`.

## A note on naming

The code was written under an earlier framing with six dimensions (D1–D6). The
paper reports four properties at two scopes. `results/README.md` gives the
crosswalk; in short, D1 and D4 become reachability and specificity, D5 becomes
provenance, the known-drug ablation becomes independence, and D6 holds the
rare-disease sparsity analysis. Competency questions D1-1 to D6-2 in the code are
CQ1 to CQ14 in the paper.

## Scope

PulmoBench measures graphs, not methods. A path in a graph is not evidence of a
mechanism, and a ranked candidate is not a treatment. The authors built both
PulmoKG and PulmoBench; every measurement runs through the same code for every
graph, and the reproduction script lets anyone check the numbers from public
inputs.

## Citation

If you use PulmoBench, please cite the preprint (see `CITATION.cff`).

## License

Code is released under the MIT License (`LICENSE`). The reference panel and the
result files are released under CC BY 4.0. The five evaluated graphs and the
ontologies remain under their own licenses.

## Contact

Syed Ahmad Chan Bukhari (corresponding author), bukharis@stjohns.edu
