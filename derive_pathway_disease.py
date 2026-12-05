"""
Derive the Pathway -> Disease relation layer (IS_IMPLICATED_IN).

Open Targets gives pathways no disease relations of any kind: pathways connect
only to targets, so drug -> gene -> pathway -> disease is not traversable in a
graph built straight from the source files. This script materialises the missing
layer from data already in the build:

    w(p, t) = (1 / |M(p)|) * sum over g in M(p) of a(g, t)

where M(p) is the Reactome membership of pathway p (targetPathway.csv) and
a(g, t) is the filtered association score of target g with disease t
(association_filtered.csv, restricted to diseases that survive the MONDO/EFO/
Orphanet filter -- the same restriction the loader applies, so the derived
layer sees exactly the graph's disease universe). Members with no association
to t contribute zero, i.e. the mean is over the full membership.

An edge p -> t is kept when three conditions hold:

  1. |M(p)| >= M_MIN;
  2. w(p, t) >= W_MIN, where W_MIN is the same 0.25 cutoff the graph applies
     to individual associations -- the pathway's mean member association must
     be at least as strong as the weakest single association the build admits;
  3. w(p, t) is significant against a permutation null: membership is permuted
     over the full target universe B times (sizes preserved) and the edge
     survives when p = (1 + #{w_b >= w}) / (B + 1) <= alpha.

The floor does the selecting; the permutation test removes the large-pathway
artefacts the floor alone would admit (membership sizes span two orders of
magnitude). Without the floor the test alone keeps ~63% of candidate pairs,
because most of the target universe carries no associations at all and almost
any curated gene set beats it.

Pure numpy on purpose -- this venv has no scipy, and the whole computation is
one weighted sparse product plus B shuffled replays of it.

Writes:
    neo4j_db/import/pathwayDisease.csv   (loader input, incl. header row style
                                          of the other loader CSVs)
    csvExports_26.06/pathwayDisease.csv  (archive copy)
    tempResults/pathway_disease_summary.json

    ./.venv/bin/python derive_pathway_disease.py
"""
import json
import os
import shutil
import time

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(BASE, "csvExports_26.06")
IMPORT_DIR = os.path.join(BASE, "neo4j_db", "import")
OUT_NAME = "pathwayDisease.csv"

M_MIN = 5          # minimum pathway membership
W_MIN = 0.25       # floor on mean member association (= the build's edge cutoff)
ALPHA = 0.01       # permutation significance level
B = 1000           # permutations
SEED = 42


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def main():
    rng = np.random.default_rng(SEED)

    # --- load, mirroring the loader's entity filters -----------------------
    disease = pd.read_csv(os.path.join(CSV, "disease.csv"), index_col=0)
    target = pd.read_csv(os.path.join(CSV, "target.csv"), index_col=0)
    assoc = pd.read_csv(os.path.join(CSV, "association_filtered.csv"), index_col=0)
    member = pd.read_csv(os.path.join(CSV, "targetPathway.csv"), index_col=0)

    # The archived disease.csv can predate build_csvs.py's ontology filter, so
    # apply the same MONDO/EFO/Orphanet restriction here; the DB holds 26,802.
    disease = disease[disease["id"].str.startswith(("MONDO_", "EFO_", "Orphanet_"))]
    dis_ids = pd.Index(disease["id"].unique())
    tgt_ids = pd.Index(target["id"].unique())
    n_dis, n_tgt = len(dis_ids), len(tgt_ids)

    before = len(assoc)
    assoc = assoc[assoc["diseaseId"].isin(dis_ids) & assoc["targetId"].isin(tgt_ids)]
    log(f"associations: {before:,} rows -> {len(assoc):,} after the disease filter "
        f"({n_dis:,} diseases, {n_tgt:,} targets)")

    # --- integer codes -----------------------------------------------------
    t_code = pd.Series(np.arange(n_tgt), index=tgt_ids)
    d_code = pd.Series(np.arange(n_dis), index=dis_ids)

    a_t = t_code[assoc["targetId"]].to_numpy()
    a_d = d_code[assoc["diseaseId"]].to_numpy()
    a_s = assoc["score"].to_numpy(np.float64)

    # CSR-style layout of associations by target
    order = np.argsort(a_t, kind="stable")
    a_t, a_d, a_s = a_t[order], a_d[order], a_s[order]
    indptr = np.searchsorted(a_t, np.arange(n_tgt + 1))
    deg = np.diff(indptr)

    # --- pathway membership, size filter -----------------------------------
    member = member[member["targetId"].isin(tgt_ids)]
    sizes = member.groupby("pathwayId")["targetId"].size()
    kept_paths = sizes[sizes >= M_MIN].index
    member = member[member["pathwayId"].isin(kept_paths)]
    p_ids = pd.Index(kept_paths)
    p_code = pd.Series(np.arange(len(p_ids)), index=p_ids)

    m_p = p_code[member["pathwayId"]].to_numpy()
    m_t = t_code[member["targetId"]].to_numpy()
    p_size = np.bincount(m_p, minlength=len(p_ids)).astype(np.float64)
    log(f"pathways: {sizes.size:,} with members, {len(p_ids):,} at |M| >= {M_MIN} "
        f"({len(member):,} membership rows)")

    def weights(member_targets):
        """(pathway, disease) -> mean member association, as sorted key/value
        arrays. member_targets aligns with m_p."""
        cnt = deg[member_targets]
        total = int(cnt.sum())
        starts = indptr[member_targets]
        ends_cum = np.cumsum(cnt)
        idx = np.arange(total) - np.repeat(ends_cum - cnt, cnt) + np.repeat(starts, cnt)
        keys = np.repeat(m_p, cnt).astype(np.int64) * n_dis + a_d[idx]
        vals = a_s[idx] * np.repeat(1.0 / p_size[m_p], cnt)
        srt = np.argsort(keys, kind="stable")
        keys, vals = keys[srt], vals[srt]
        bounds = np.flatnonzero(np.r_[True, keys[1:] != keys[:-1]])
        return keys[bounds], np.add.reduceat(vals, bounds)

    t0 = time.time()
    obs_keys, obs_w = weights(m_t)
    log(f"observed support: {len(obs_keys):,} candidate pathway-disease pairs "
        f"({time.time()-t0:.1f}s)")

    floor_ok = obs_w >= W_MIN
    log(f"weight floor w >= {W_MIN}: {int(floor_ok.sum()):,} of {len(obs_keys):,} "
        f"candidate pairs remain")

    # --- permutation null ---------------------------------------------------
    exceed = np.zeros(len(obs_keys), dtype=np.int32)
    t0 = time.time()
    for b in range(B):
        perm = rng.permutation(n_tgt)
        k_b, w_b = weights(perm[m_t])
        pos = np.searchsorted(obs_keys, k_b)
        ok = (pos < len(obs_keys)) & (obs_keys[np.minimum(pos, len(obs_keys) - 1)] == k_b)
        hit = pos[ok]
        np.add.at(exceed, hit[w_b[ok] >= obs_w[hit] - 1e-12], 1)
        if (b + 1) % 200 == 0:
            log(f"  permutation {b+1}/{B} ({time.time()-t0:.1f}s)")

    pval = (1.0 + exceed) / (B + 1.0)
    keep = floor_ok & (pval <= ALPHA)
    log(f"kept {int(keep.sum()):,} of {len(obs_keys):,} pairs "
        f"(w >= {W_MIN} and permutation p <= {ALPHA}, B={B}, seed {SEED})")

    out = pd.DataFrame({
        "pathwayId": p_ids[(obs_keys[keep] // n_dis)],
        "diseaseId": dis_ids[(obs_keys[keep] % n_dis)],
        "score": np.round(obs_w[keep], 6),
        "pval": np.round(pval[keep], 6),
    }).sort_values(["pathwayId", "diseaseId"]).reset_index(drop=True)

    os.makedirs(IMPORT_DIR, exist_ok=True)
    # index=True to match the column layout of every other loader CSV
    out.to_csv(os.path.join(IMPORT_DIR, OUT_NAME), index=True)
    shutil.copy2(os.path.join(IMPORT_DIR, OUT_NAME), os.path.join(CSV, OUT_NAME))
    log(f"wrote {os.path.join(IMPORT_DIR, OUT_NAME)} ({len(out):,} edges)")

    summary = {
        "edges": int(len(out)),
        "pathways_total": int(sizes.size),
        "pathways_eligible": int(len(p_ids)),
        "pathways_with_edge": int(out["pathwayId"].nunique()),
        "diseases_with_edge": int(out["diseaseId"].nunique()),
        "candidate_pairs": int(len(obs_keys)),
        "pairs_past_weight_floor": int(floor_ok.sum()),
        "m_min": M_MIN, "w_min": W_MIN, "alpha": ALPHA, "B": B, "seed": SEED,
        "median_members_per_kept_pathway": float(
            sizes[out["pathwayId"].unique()].median()) if len(out) else None,
    }
    with open(os.path.join(BASE, "tempResults", "pathway_disease_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    log(f"summary: {summary}")


if __name__ == "__main__":
    main()
