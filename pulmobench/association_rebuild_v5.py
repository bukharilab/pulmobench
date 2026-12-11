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
import argparse
import sys
from pathlib import Path
import json
import os
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyarrow.dataset as ds_arrow

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
from experiments.ot_releases import RELEASES, dataset_path, score_column

CUTOFF = 0.25            # build_csvs.py ASSOCIATION_SCORE_CUTOFF
KNOWN_DRUG = "clinical_precedence"


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def harmonic(scores, norm):
    s = np.sort(np.asarray(scores))[::-1]
    return float((s / (np.arange(1, len(s) + 1) ** 2)).sum() / norm)


def calibrate_missing_weights(ds, overall, weights, missing, norm):
    """Infer a source weight from pairs with known other source weights."""
    if not missing:
        return {}
    pair = ["diseaseId", "targetId"]
    unexplained = ds.loc[ds["source"].isin(missing), pair].value_counts()
    resolved = {}
    for source in sorted(missing):
        rows = ds[ds["source"].eq(source) & ds["s"].gt(0)]
        candidates = [key for key in rows[pair].itertuples(index=False, name=None)
                      if unexplained[key] == 1][:96]
        if not candidates:
            raise ValueError(f"No identifiable association pairs for the source {source}")
        frame = ds.merge(pd.DataFrame(candidates, columns=pair), on=pair)
        frame = frame.merge(overall, on=pair)
        inferred = []
        for _, group in frame.groupby(pair, sort=False):
            own = group.loc[group["source"].eq(source), "s"].item()
            background = group[~group["source"].eq(source)]
            other = (background["s"] * background["source"].map(weights)).tolist()
            target = group["overall"].iloc[0]
            if target <= harmonic(other, norm) + 1e-14:
                continue
            lo, hi = 0.0, target * norm / own
            for _ in range(52):
                mid = (lo + hi) / 2
                if harmonic([*other, own * mid], norm) < target:
                    lo = mid
                else:
                    hi = mid
            inferred.append((lo + hi) / 2)
        if not inferred:
            raise ValueError(f"Published associations cannot identify the source weight for {source}")
        resolved[source] = float(np.median(inferred))
    return resolved


def association_frame(path, *, with_source=False):
    dataset = ds_arrow.dataset(path, format="parquet")
    fields = dataset.schema.names
    score = score_column(fields)
    columns = ["diseaseId", "targetId", score]
    renamed = {score: "s" if with_source else "overall"}
    if with_source:
        source = "aggregationValue" if "aggregationValue" in fields else "datasourceId"
        columns.append(source)
        renamed[source] = "source"
    frames = [pq.read_table(part, columns=columns).to_pandas() for part in sorted(path.glob("*.parquet"))]
    return pd.concat(frames, ignore_index=True).rename(columns=renamed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", choices=RELEASES, default="26.06")
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    suffix = "v5" if args.release == "26.06" else args.release
    args.out = args.out or Path(BASE) / "tempResults" / f"pulmokg_association_nokd_{suffix}.tsv"
    args.report = args.report or Path(BASE) / "tempResults" / f"pulmokg_association_rebuild_{suffix}.json"
    src = args.source_dir or Path(BASE) / f"Data_{args.release}"
    ds = association_frame(dataset_path(src, args.release, "association_by_datasource_direct"), with_source=True)
    ov = association_frame(dataset_path(src, args.release, "association_overall_direct"))
    known_drug = KNOWN_DRUG if args.release == "26.06" else "chembl"
    log(f"{len(ds):,} datasource rows; {len(ov):,} overall pairs; "
        f"{ds['source'].nunique()} datasources")

    sources = sorted(ds["source"].unique())
    if known_drug not in sources:
        raise ValueError(f"Known-drug datasource {known_drug!r} absent from {args.release}")
    k = len(sources)
    norm = float((1 / np.arange(1, k + 1) ** 2).sum())
    # 1. weights from single-source pairs: overall = w * s / norm
    nsrc = ds.groupby(["diseaseId", "targetId"])["source"].transform("size")
    single = ds[nsrc == 1].merge(ov, on=["diseaseId", "targetId"])
    single = single[single["s"] > 0]
    w = (single["overall"] * norm / single["s"]).groupby(single["source"]).median()
    w_iqr = (single["overall"] * norm / single["s"]).groupby(single["source"]).quantile([.25, .75]).unstack()
    weights = {s_: float(value) for s_, value in w.items()}
    inferred = calibrate_missing_weights(ds, ov, weights, set(sources) - weights.keys(), norm)
    weights.update(inferred)
    weights = dict(sorted(weights.items()))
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
    nk = ds[ds["source"] != known_drug].copy()
    nk = nk.sort_values(["diseaseId", "targetId", "ws"], ascending=[True, True, False])
    nk["rank"] = nk.groupby(["diseaseId", "targetId"]).cumcount() + 1
    nk["term"] = nk["ws"] / nk["rank"] ** 2
    nokd = nk.groupby(["diseaseId", "targetId"])["term"].sum().div(norm).rename("score_nokd").reset_index()
    keep = nokd[nokd["score_nokd"] >= CUTOFF]
    keep_set = set(map(tuple, keep[["diseaseId", "targetId"]].values))
    kd_pairs = set(map(tuple, ds.loc[ds["source"] == known_drug, ["diseaseId", "targetId"]].values))
    keep.loc[:, ["diseaseId", "targetId", "score_nokd"]].to_csv(args.out, sep="\t", index=False)
    lost = pub - keep_set
    report = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "known_drug_datasource": known_drug, "cutoff": CUTOFF, "datasources": k,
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
    if inferred:
        report["weights_inferred_from_mixed_pairs"] = inferred
    with args.report.open("w") as stream:
        json.dump(report, stream, indent=2)
    log(f"without {known_drug}: {len(keep_set):,} edges (lost {len(lost):,}, "
        f"of which {len(lost & kd_pairs):,} carried known-drug evidence)")
    log(f"wrote {args.out} and {args.report}")


if __name__ == "__main__":
    main()
