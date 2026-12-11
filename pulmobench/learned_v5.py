"""
PulmoBench v5 learned baselines -- a robustness check, not a model comparison.

Question: do the downstream conclusions hold when the ranker is learned rather
than hand-built? Four standard models (DistMult, ComplEx, RotatE, R-GCN with a
DistMult decoder), five seeds each, hyperparameters fixed in models_v5.py
before any v5 result was seen. No model is tuned and no architectural claim is
made.

Protocol (unchanged from v4 except the graph set, models and seeds):
  schema      drug-TARGETS-gene, gene-ASSOCIATED-disease, drug-INDICATION-disease
              (approved semantics; BioKG has none, so its unspecified
              drug-disease association is used and labelled as such)
  held out    positive -> disease, panel subtypes, ontology ancestors and
              descendants (incl. grouped nodes); salt/parent forms merged
  candidates  the common drug universe across all five graphs
  diseases    PAH (core panel) and CF (extension tier; FDA-label positives)

Two stages, so graphs are loaded once and training runs in parallel:

    PYTHONHASHSEED=0 ./.venv/bin/python pulmobench/learned_v5.py prepare --kg-dir external_kgs
    PYTHONHASHSEED=0 ./.venv/bin/python pulmobench/learned_v5.py train --task <name> --threads 2
    ./.venv/bin/python pulmobench/learned_v5.py collect
"""
import argparse
import glob
import json
import os
import pickle
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# A panel disease gets learned models only if the panel records at least this
# many approved therapies for it; with fewer, AUPRC rests on one or two ranks.
MIN_LEARNED_POSITIVES = 3
# Extension-tier diseases with learned models (supplement).
EXTENSION_LEARNED = ("CF",)
TASKS = f"{BASE}/tempResults/learned_v5_tasks"
OUT = f"{BASE}/tempResults/pulmobench_v5_learned.json"
SEEDS = [42, 43, 44, 45, 46]
MODELS = ["distmult", "complex", "rotate", "rgcn"]


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def prepare(kg_dir, class_holdout=False):
    """class_holdout: sensitivity run. Also removes every other drug's approved
    edge to the disease and its related concepts, so no drug-class route
    (e.g. sitaxentan or beraprost sharing targets with the positives) remains."""
    import csv
    import benchmark_v5 as B5
    B4 = B5.B4
    from xrefs import DiseaseIndex, DrugIndex, GeneIndex
    panel = json.load(open(B4.PANEL))
    ext = json.load(open(B5.EXT))
    ents = B4.disease_entities(panel)
    xents = B5.extension_entities(ext)
    DI, DR, GI = DiseaseIndex(), DrugIndex(), GeneIndex()
    hgnc = B4.load_hgnc(f"{kg_dir}/hgnc_complete_set.txt")
    hgnc_uniprot = {}
    with open(f"{kg_dir}/hgnc_complete_set.txt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("ensembl_gene_id") and r.get("uniprot_ids"):
                hgnc_uniprot[r["ensembl_gene_id"]] = [u for u in r["uniprot_ids"].split("|") if u]
    MONDO = B4.Ontology(f"{kg_dir}/mondo.obo", "MONDO:0000001")
    DOIDO = B4.Ontology(f"{kg_dir}/doid.obo", "DOID:4")
    MS = B5.MeSH(f"{kg_dir}/mesh/d2025.bin", f"{kg_dir}/mesh/c2025.bin")
    B5.CTX["mesh"] = MS
    B5.CTX["mondo_mesh"] = B5.mondo_mesh_equivalents(f"{kg_dir}/mondo.obo")
    pk = B4.load_pulmokg(DI)
    graphs = [pk, B5.pulmokg_nokd(pk), B4.load_primekg(kg_dir, DI),
              B5.load_drkg(kg_dir, MS, DOIDO), B5.load_biokg(kg_dir, MS, hgnc_uniprot)]
    lab = lambda g_: getattr(g_, "display", g_.name)
    by = {lab(g): g for g in graphs}
    by["Hetionet"] = B4.load_hetionet(kg_dir, DI)
    controls = B4.V3.build_matched_controls(DI, panel)
    common = []
    for chembl, rec in DR.by_chembl.items():
        if chembl not in pk.drug_lookup or not rec["drugbank"]:
            continue
        row, ok = {"PulmoKG": pk.drug_lookup[chembl]}, True
        for gname in ("PrimeKG", "Hetionet", "DRKG", "BioKG"):
            k = next((by[gname].drug_lookup[x] for x in sorted(rec["drugbank"])
                      if x in by[gname].drug_lookup), None)
            if k is None:
                ok = False
                break
            row[gname] = k
        if ok:
            row["PulmoKG-noKD"] = row["PulmoKG"]
            common.append(row)
    log(f"common universe: {len(common)}")
    core = [ab for ab in B4.panel_diseases(panel)
            if sum(1 for t in panel["therapies"] if t["disease"] == ab
                   and t["indication_status"] == "approved") >= MIN_LEARNED_POSITIVES]
    log(f"panel diseases with learned models: {core}")
    os.makedirs(TASKS, exist_ok=True)
    for g in graphs:
        name = lab(g)
        if not hasattr(g, "treats_all"):
            g.treats_all = getattr(g, "treats_any", set())
        _, _, K, T, _ = B4.run_graph(g, panel, ents, DI, DR, GI, hgnc, controls)
        targets = {}
        for ab in core:
            targets[ab] = (K[f"PB-D-{ab}"],
                           [K[e["panel_id"]] for e in ents if e["abbrev"] == ab
                            and K[e["panel_id"]] is not None],
                           {T[t["drug"]] for t in panel["therapies"] if t["disease"] == ab
                            and t["indication_status"] == "approved" and T[t["drug"]] is not None})
        for ab in EXTENSION_LEARNED:
            x_ent = next(e for e in xents if e["abbrev"] == ab)
            r = B4.map_disease(g, x_ent, DI)
            x_pos = set()
            for t in next(d for d in ext["diseases"] if d["abbrev"] == ab)["therapies"]:
                m = B4.map_drug(g, DR.by_chembl.get(t["chembl"]), t["name"])
                if m["key"] is not None:
                    x_pos.add(m["key"])
            targets[ab] = (r["key"], [r["key"]] if r["key"] is not None else [], x_pos)
        base = g.treats_approved if g.name != "BioKG" else g.treats_any
        for ab, (dmain, dk, pos) in targets.items():
            if class_holdout and ab not in core:
                continue
            tag = f"{name}__{ab}" + ("-classout" if class_holdout else "")
            if dmain is None:
                json.dump({"task": tag, "evaluable": False, "reason": f"{ab} absent from {name}"},
                          open(f"{TASKS}/{tag}.json", "w"))
                log(f"{tag}: not evaluable (absent)")
                continue
            dup = set()
            if hasattr(g, "family"):
                for p_ in pos:
                    dup |= g.family.get(g.parent.get(p_, p_), {p_})
                dup -= pos
            rel = set(dk)
            for k_ in dk:
                rel |= B4.disease_ancestor_keys(g, k_, MONDO, DOIDO)
            ind = {(d, x) for (d, x) in base if d not in dup and not (d in pos and x in rel)}
            if class_holdout:
                # every drug's edge to the disease, its subtypes and its
                # descendants; broad ancestors (e.g. cardiovascular disease)
                # are left for non-positive drugs
                narrow = set(dk)
                for k_ in dk:
                    narrow |= B4.disease_ancestor_keys(g, k_, MONDO, DOIDO, "descendants")
                ind = {(d, x) for (d, x) in ind if x not in narrow}
            cand = [row[name] for row in common if row[name] not in dup]
            pos_c = pos & set(cand)
            if not pos_c:
                json.dump({"task": tag, "evaluable": False,
                           "reason": "no positive inside the common drug universe"},
                          open(f"{TASKS}/{tag}.json", "w"))
                log(f"{tag}: not evaluable (no positive in common universe)")
                continue
            ent = {}

            def eid(x):
                if x not in ent:
                    ent[x] = len(ent)
                return ent[x]
            tr = [(eid(("D", d)), 0, eid(("G", t))) for (d, t) in sorted(g.drug_target, key=str)
                  if d not in dup]
            tr += [(eid(("G", t)), 1, eid(("X", x))) for (x, t) in sorted(g.disease_gene, key=str)]
            tr += [(eid(("D", d)), 2, eid(("X", x))) for (d, x) in sorted(ind, key=str)]
            didx = eid(("X", dmain))
            cidx = [eid(("D", k)) for k in cand]
            names = [g.drug_by_key.get(k, str(k)) for k in cand]
            task = {"task": tag, "evaluable": True, "graph": name, "disease": ab,
                    "triples": tr, "n_ent": len(ent), "cand_idx": cidx, "disease_idx": didx,
                    "is_pos": [k in pos_c for k in cand], "names": names,
                    "composition": {"drug_target": sum(1 for x in tr if x[1] == 0),
                                    "gene_disease": sum(1 for x in tr if x[1] == 1),
                                    "indication": sum(1 for x in tr if x[1] == 2)},
                    "held_out_concepts": len(rel), "merged_salt_forms": len(dup)}
            pickle.dump(task, open(f"{TASKS}/{tag}.pkl", "wb"))
            log(f"{tag}: {len(tr):,} triples, {len(ent):,} entities, "
                f"{len(pos_c)} positives / {len(cidx)} candidates")


def train(tag, threads, models=None):
    import torch
    import models_v5 as M
    torch.set_num_threads(threads)
    task = pickle.load(open(f"{TASKS}/{tag}.pkl", "rb"))
    is_pos = np.array(task["is_pos"])
    pidx = np.flatnonzero(is_pos)
    n, p = len(is_pos), len(pidx)
    out = {k: v for k, v in task.items() if k not in ("triples", "cand_idx", "is_pos", "names")}
    out["candidates"], out["positives"] = n, p
    out["models"] = {}
    for model in (models or MODELS):
        runs = []
        for sd in SEEDS:
            t0 = time.time()
            sc = M.train_and_score(task["triples"], task["n_ent"], model, sd,
                                   task["cand_idx"], task["disease_idx"])
            order = np.lexsort((np.random.default_rng(sd).random(n), -sc))
            where = np.empty(n, dtype=int)
            where[order] = np.arange(1, n + 1)
            ranks = np.sort(where[pidx])
            ap = float(((np.arange(p) + 1) / ranks).mean())
            runs.append({"seed": sd, "AUPRC": ap, "lift": ap / (p / n),
                         "MRR": float((1 / ranks).mean()),
                         "Hits@10": float((ranks <= 10).mean()),
                         "Hits@50": float((ranks <= 50).mean()),
                         "positive_ranks": {task["names"][j]: int(where[j]) for j in pidx},
                         "seconds": round(time.time() - t0, 1)})
            log(f"{tag} {model} seed {sd}: lift {runs[-1]['lift']:.2f} ({runs[-1]['seconds']}s)")
        out["models"][model] = {
            "per_seed": runs,
            **{k: {"mean": float(np.mean([r[k] for r in runs])),
                   "sd": float(np.std([r[k] for r in runs]))}
               for k in ("AUPRC", "lift", "MRR", "Hits@10", "Hits@50")},
            "median_positive_rank": {nm: float(np.median([r["positive_ranks"][nm] for r in runs]))
                                     for nm in runs[0]["positive_ranks"]}}
    out["random_baseline"] = p / n
    suffix = "" if models is None else "." + "-".join(models)
    json.dump(out, open(f"{TASKS}/{tag}{suffix}.result.json", "w"), indent=2)
    log(f"{tag}: done")


def collect():
    import models_v5 as M
    res = {}
    for f in sorted(glob.glob(f"{TASKS}/*.json")):
        if f.endswith(".result.json"):
            continue
        d = json.load(open(f))
        res[d["task"]] = d
    for f in sorted(glob.glob(f"{TASKS}/*.result.json")):
        d = json.load(open(f))
        prev = res.get(d["task"])
        if prev and prev.get("models"):
            # results written per model subset are merged into one task entry
            prev["models"].update(d["models"])
        else:
            res[d["task"]] = d
    json.dump({"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
               "purpose": "robustness check of the downstream conclusion; not a model comparison",
               "models": MODELS, "seeds": SEEDS, "hyperparameters": M.HP,
               "negatives_per_positive": M.NEG, "batch": M.BATCH,
               "hyperparameter_policy": "fixed before any v5 result; shared across graphs; "
                                        "no tuning on held-out edges",
               "results": res}, open(OUT, "w"), indent=2)
    log(f"wrote {OUT} ({len(res)} tasks)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["prepare", "train", "collect"])
    ap.add_argument("--kg-dir")
    ap.add_argument("--task")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--class-holdout", action="store_true")
    ap.add_argument("--models", help="comma-separated subset of models")
    a = ap.parse_args()
    if a.stage == "prepare":
        prepare(a.kg_dir, a.class_holdout)
    elif a.stage == "train":
        train(a.task, a.threads, a.models.split(",") if a.models else None)
    else:
        collect()
