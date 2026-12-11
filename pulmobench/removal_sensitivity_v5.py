"""
PulmoBench v5 -- known-drug removal: gene-level table and threshold sensitivity.
Added 2026-12-07 for the advisor review (items B2 and B3).

Recomputes every Open Targets 26.06 gene--disease score with and without the
clinical_precedence datasource, with the weights estimated exactly as in
association_rebuild_v5.py, then reports

  1. gene_level_removal.csv: for every panel disease gene and every recorded
     target of a panel therapy, at the disease and each subtype node:
     published score, recomputed score, score without clinical_precedence,
     kept at 0.25, and the datasources that remain with their scores;
  2. threshold_sensitivity.csv: at cutoffs 0.10, 0.20, 0.25, 0.30, 0.50, the
     gene--disease edges kept for the whole graph, for the panel disease nodes
     and for the panel paths (counted by gene, as in the paper).

The graph is PulmoKG's node set (csvExports_26.06 disease.csv and target.csv).
At 0.25 the script must reproduce 304,530 / 331,217, 114 / 219 and 0 / 33.

    ./.venv/bin/python pulmobench/removal_sensitivity_v5.py
"""
import csv
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
sys.path.insert(0, os.path.join(BASE, "pulmobench"))
from experiments.ot_releases import dataset_path            # noqa: E402
from association_rebuild_v5 import (association_frame,      # noqa: E402
                                    calibrate_missing_weights, log)

KD = "clinical_precedence"
CUTS = [0.10, 0.20, 0.25, 0.30, 0.50]
OUT = Path(BASE) / "results" / "new_computations"
CSV = Path(BASE) / "csvExports_26.06"
RES = Path(BASE) / "results" / "released"


def harmonic_scores(frame, weights, norm):
    f = frame.copy()
    f["ws"] = f["s"] * f["source"].map(weights)
    f = f.sort_values(["diseaseId", "targetId", "ws"], ascending=[True, True, False])
    f["rank"] = f.groupby(["diseaseId", "targetId"]).cumcount() + 1
    f["term"] = f["ws"] / f["rank"] ** 2
    return f.groupby(["diseaseId", "targetId"])["term"].sum().div(norm)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", default=str(OUT))
    out_dir = Path(ap.parse_args().output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    src = Path(BASE) / "Data_26.06"
    ds = association_frame(dataset_path(src, "26.06", "association_by_datasource_direct"), with_source=True)
    ov = association_frame(dataset_path(src, "26.06", "association_overall_direct"))
    sources = sorted(ds["source"].unique())
    norm = float((1 / np.arange(1, len(sources) + 1) ** 2).sum())
    nsrc = ds.groupby(["diseaseId", "targetId"])["source"].transform("size")
    single = ds[nsrc == 1].merge(ov, on=["diseaseId", "targetId"])
    single = single[single["s"] > 0]
    weights = (single["overall"] * norm / single["s"]).groupby(single["source"]).median().to_dict()
    weights.update(calibrate_missing_weights(ds, ov, weights, set(sources) - weights.keys(), norm))
    log(f"{len(sources)} datasources; weights estimated")

    full = harmonic_scores(ds, weights, norm).rename("recomputed")
    nokd = harmonic_scores(ds[ds["source"] != KD], weights, norm).rename("score_nokd")
    sc = ov.set_index(["diseaseId", "targetId"])[["overall"]].join(full).join(nokd)
    sc["score_nokd"] = sc["score_nokd"].fillna(0.0)
    kdpairs = set(map(tuple, ds.loc[ds["source"].eq(KD) & ds["s"].gt(0), ["diseaseId", "targetId"]].values))
    sc["has_kd"] = [k in kdpairs for k in sc.index]

    # PulmoKG node set
    dis = set(pd.read_csv(CSV / "disease.csv")["id"])
    tgt = set(pd.read_csv(CSV / "target.csv")["id"])
    ingraph = sc[[d in dis and t in tgt for d, t in sc.index]]
    log(f"pairs with both nodes in PulmoKG: {len(ingraph):,}")

    # panel: diseases, subtypes, genes, therapies
    panel = json.load(open(os.environ.get("PULMOBENCH_PANEL", Path(BASE) / "pulmobench" / "panel_v1.2.json")))
    X, drug_id = {d["abbrev"]: set() for d in panel["diseases"]}, {}
    with open(RES / "pulmobench_mapping_v5.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["graph"] != "PulmoKG" or r["status"] != "mapped":
                continue
            if r["kind"] in ("disease", "disease_subtype"):
                key = r["panel_assertion"].split("-")[2]  # PB-D-<abbrev>, PB-S-<abbrev>-NN
                X[key].add(r["graph_id"])
            if r["kind"] == "drug":
                drug_id[r["panel_assertion"]] = r["graph_id"]
    dg = pd.read_csv(CSV / "drugActionTarget.csv")
    dg_by_drug = dg.groupby("chemblIds")["targets"].apply(set).to_dict()
    sym = pd.read_csv(CSV / "target.csv").set_index("id")["approvedSymbol"].to_dict()
    dname = pd.read_csv(CSV / "disease.csv").set_index("id")["name"].to_dict()

    # 1. gene-level table
    genes = []
    for g in panel["disease_genes"]:
        if g.get("ensembl"):
            genes.append((g["disease"], g["gene"], g["ensembl"], g["evidence_category"]))
    for t in panel["therapies"]:
        for s_, e in (t.get("target_ensembl") or {}).items():
            genes.append((t["disease"], s_, e, f"recorded target of {t['drug']}"))
    merged = {}
    for d, s_, e, cat in genes:
        merged.setdefault((d, s_, e), []).append(cat)
    srcs = ds.set_index(["diseaseId", "targetId"]).sort_index()
    rows = []
    for (d, s_, e), cats in sorted(merged.items()):
        for x in sorted(X[d]):
            if (x, e) not in sc.index:
                continue
            o = sc.loc[(x, e)]
            if o["overall"] < 0.25:
                continue
            here = srcs.loc[[(x, e)]]
            rem = here[(here["source"] != KD) & (here["s"] > 0)].sort_values("s", ascending=False)
            kd = here.loc[here["source"] == KD, "s"]
            rows.append({"disease": d, "gene": s_, "ensembl": e,
                         "category": "; ".join(sorted(set(cats))),
                         "node": x, "node_name": dname.get(x, ""),
                         "published": round(o["overall"], 4), "recomputed": round(o["recomputed"], 4),
                         "clinical_precedence": round(float(kd.iloc[0]), 4) if len(kd) else 0.0,
                         "without_kd": round(o["score_nokd"], 4),
                         "kept_025": bool(o["score_nokd"] >= 0.25),
                         "remaining_sources": "; ".join(f"{a}={b:.2f}" for a, b in zip(rem["source"], rem["s"]))})
    gl = pd.DataFrame(rows)
    gl.to_csv(out_dir / "gene_level_removal.csv", index=False)
    log(f"gene-level rows: {len(gl)}")

    # 2. threshold sensitivity
    panel_nodes = set().union(*X.values())
    at_panel = ingraph[[d in panel_nodes for d, _ in ingraph.index]]
    out = []
    for c in CUTS:
        G = ingraph[ingraph["overall"] >= c]
        N = at_panel[at_panel["overall"] >= c]
        paths = kept_paths = 0
        for t in panel["therapies"]:
            dd = drug_id.get(t["id"])
            if dd is None:
                continue
            for g in dg_by_drug.get(dd, ()):
                pub = [x for x in X[t["disease"]] if (x, g) in sc.index and sc.loc[(x, g), "overall"] >= c]
                if pub:
                    paths += 1
                    if any(sc.loc[(x, g), "score_nokd"] >= c for x in pub):
                        kept_paths += 1
        out.append({"cutoff": c,
                    "graph_edges": len(G), "graph_kept": int((G["score_nokd"] >= c).sum()),
                    "panel_disease_edges": len(N), "panel_disease_kept": int((N["score_nokd"] >= c).sum()),
                    "panel_paths": paths, "panel_paths_kept": kept_paths})
        log(str(out[-1]))
    pd.DataFrame(out).to_csv(out_dir / "threshold_sensitivity.csv", index=False)


if __name__ == "__main__":
    main()
