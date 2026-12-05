"""
PulmoBench v5 -- rebuild PulmoKG's association layer without known-drug evidence.

v4 attributed PulmoKG's drug-target-disease chain recall to known-drug evidence
inside the Open Targets overall association score. v5 tests that directly.

Open Targets 26.06 publishes per-datasource association scores
(association_by_datasource_direct). Known-drug evidence is the
`clinical_precedence` datasource. The overall score is a weighted harmonic sum
of datasource scores. Rather than assume the weights, this script

  1. estimates each datasource's weight from pairs supported by that
     datasource alone, where overall = weight * score / normaliser;
  2. recomputes the overall score for every pair and reports how closely it
     reproduces the published score and the >= 0.25 edge set PulmoKG uses;
  3. recomputes it without clinical_precedence and keeps pairs >= 0.25,
     the same cutoff PulmoKG's builder applies (build_csvs.py).

Output: tempResults/pulmokg_association_nokd_v5.tsv and a validation report.

    ./.venv/bin/python pulmobench/association_rebuild_v5.py
"""
import glob
import json
import os
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = f"{BASE}/Data_26.06"
OUT = f"{BASE}/tempResults/pulmokg_association_nokd_v5.tsv"
REPORT = f"{BASE}/tempResults/pulmokg_association_rebuild_v5.json"
CUTOFF = 0.25            # build_csvs.py ASSOCIATION_SCORE_CUTOFF
KNOWN_DRUG = "clinical_precedence"


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def harmonic(scores, norm):
    s = np.sort(np.asarray(scores))[::-1]
    return float((s / (np.arange(1, len(s) + 1) ** 2)).sum() / norm)


def main():
    cols = ["diseaseId", "targetId", "aggregationValue", "associationScore"]
    ds = pd.concat([pq.read_table(f, columns=cols).to_pandas()
                    for f in sorted(glob.glob(f"{SRC}/association_by_datasource_direct/*.parquet"))],
                   ignore_index=True)
    ds = ds.rename(columns={"aggregationValue": "source", "associationScore": "s"})
    ov = pd.concat([pq.read_table(f, columns=["diseaseId", "targetId", "associationScore"]).to_pandas()
                    for f in sorted(glob.glob(f"{SRC}/association_overall_direct/*.parquet"))],
                   ignore_index=True).rename(columns={"associationScore": "overall"})
    log(f"{len(ds):,} datasource rows; {len(ov):,} overall pairs; "
        f"{ds['source'].nunique()} datasources")

    sources = sorted(ds["source"].unique())
    k = len(sources)
    norm = float((1 / np.arange(1, k + 1) ** 2).sum())
    # 1. weights from single-source pairs: overall = w * s / norm
    nsrc = ds.groupby(["diseaseId", "targetId"])["source"].transform("size")
    single = ds[nsrc == 1].merge(ov, on=["diseaseId", "targetId"])
    single = single[single["s"] > 0]
    w = (single["overall"] * norm / single["s"]).groupby(single["source"]).median()
    w_iqr = (single["overall"] * norm / single["s"]).groupby(single["source"]).quantile([.25, .75]).unstack()
    weights = {s_: float(w.get(s_, 1.0)) for s_ in sources}
    log("estimated weights: " + ", ".join(f"{s_}={v:.3f}" for s_, v in weights.items()))

    # 2. recompute overall for every pair
    ds["ws"] = ds["s"] * ds["source"].map(weights)
    ds = ds.sort_values(["diseaseId", "targetId", "ws"], ascending=[True, True, False])
    ds["rank"] = ds.groupby(["diseaseId", "targetId"]).cumcount() + 1
    ds["term"] = ds["ws"] / ds["rank"] ** 2
    full = ds.groupby(["diseaseId", "targetId"])["term"].sum().div(norm).rename("recomputed")
    chk = ov.merge(full.reset_index(), on=["diseaseId", "targetId"], how="left")
    diff = (chk["recomputed"] - chk["overall"]).abs()
    pub = set(map(tuple, chk.loc[chk["overall"] >= CUTOFF, ["diseaseId", "targetId"]].values))
    rec = set(map(tuple, chk.loc[chk["recomputed"] >= CUTOFF, ["diseaseId", "targetId"]].values))
    jacc = len(pub & rec) / len(pub | rec)
    log(f"reconstruction: max |diff| {diff.max():.2e}, 99.9th pct {diff.quantile(.999):.2e}; "
        f">= {CUTOFF} edge sets: published {len(pub):,}, recomputed {len(rec):,}, Jaccard {jacc:.5f}")

    # 3. without known-drug evidence
    nk = ds[ds["source"] != KNOWN_DRUG].copy()
    nk = nk.sort_values(["diseaseId", "targetId", "ws"], ascending=[True, True, False])
    nk["rank"] = nk.groupby(["diseaseId", "targetId"]).cumcount() + 1
    nk["term"] = nk["ws"] / nk["rank"] ** 2
    nokd = nk.groupby(["diseaseId", "targetId"])["term"].sum().div(norm).rename("score_nokd").reset_index()
    keep = nokd[nokd["score_nokd"] >= CUTOFF]
    keep_set = set(map(tuple, keep[["diseaseId", "targetId"]].values))
    kd_pairs = set(map(tuple, ds.loc[ds["source"] == KNOWN_DRUG, ["diseaseId", "targetId"]].values))
    keep.loc[:, ["diseaseId", "targetId", "score_nokd"]].to_csv(OUT, sep="\t", index=False)
    lost = pub - keep_set
    report = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "known_drug_datasource": KNOWN_DRUG, "cutoff": CUTOFF, "datasources": k,
        "normaliser": norm, "weights_estimated": weights,
        "weights_iqr": {s_: [float(a), float(b)] for s_, (a, b) in w_iqr.iterrows()},
        "reconstruction": {"max_abs_diff": float(diff.max()),
                           "p999_abs_diff": float(diff.quantile(.999)),
                           "published_edges": len(pub), "recomputed_edges": len(rec),
                           "jaccard": jacc},
        "pairs_with_known_drug_evidence": len(kd_pairs),
        "edges_published": len(pub), "edges_without_known_drug": len(keep_set),
        "edges_lost": len(lost), "edges_gained": len(keep_set - pub),
        "edges_lost_that_had_known_drug_evidence": len(lost & kd_pairs)}
    json.dump(report, open(REPORT, "w"), indent=2)
    log(f"without {KNOWN_DRUG}: {len(keep_set):,} edges (lost {len(lost):,}, "
        f"of which {len(lost & kd_pairs):,} carried known-drug evidence)")
    log(f"wrote {OUT} and {REPORT}")


if __name__ == "__main__":
    main()
