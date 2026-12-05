"""
PulmoBench -- path-level tests, graph-level shares and the known-drug loss
comparison reported in the preprint (Section 7, Table 6 and the path-level table).

A path is d -> g -> x_d: a drug-gene edge followed by a gene-disease edge, where
x_d is the panel disease (PAH or IPF) or one of its panel subtypes. For every
panel therapy and every graph the script records

  R  reachability   at least one path exists
  S  specificity    at least one path runs through a recorded target of d
  P  provenance     at least one path whose two edges both name a source
  I  independence   at least one path whose gene-disease edge survives the
                    known-drug ablation (PulmoKG only)

and whether one path passes all four (ready). Edge types per graph are the same
as in specificity_graph_level.py and the v4/v5 loaders.

Inputs (paths relative to the repository root unless given):
  csvExports_26.06/drugActionTarget.csv, csvExports_26.06/association_filtered.csv
      written by build_csvs.py
  external_kgs/                   PrimeKG, Hetionet, DRKG, BioKG (reproduce.sh)
  results/released/               released v5 result files (mapping table,
                                  pulmobench_v5.json, pulmokg_association_nokd_v5.tsv)
  results/new_computations/specificity_graph_level.csv
                                  from specificity_graph_level.py

Outputs (to --out):
  path_level_per_therapy.csv, graph_level_shares.csv,
  known_drug_loss_vs_controls.csv

    python pulmobench/path_level.py
"""
import argparse
import bz2
import collections
import csv
import json
import os

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GRAPHS = ["PulmoKG", "PrimeKG", "Hetionet", "DRKG", "BioKG"]
FOCAL = {"PAH": "MONDO_0015924", "IPF": "EFO_0000768"}
DRKG_TARGET = {"DRUGBANK::target::Compound:Gene", "Hetionet::CbG::Compound:Gene"}


def load_ids(m, panel):
    """Graph IDs of panel drugs, genes and disease nodes (disease plus subtypes)."""
    drugid, geneid, X = {}, {}, {}
    for g in GRAPHS:
        mg = m[(m.graph == g) & (m.status == "mapped")]
        drugid[g] = {r.panel_assertion: r.graph_id for r in mg[mg.kind == "drug"].itertuples()}
        geneid[g] = {r.canonical_entity: r.graph_id
                     for r in mg[mg.kind.isin(["therapy_target", "gene"])].itertuples()}
        md = mg[mg.kind.isin(["disease", "disease_subtype"])]
        X[g] = {ab: set(md[md.panel_assertion.str.contains(f"-{ab}")].graph_id) for ab in FOCAL}
    return drugid, geneid, X


def load_edges(a, drugid, X):
    """Drug->gene edges of panel drugs and gene->disease edges at panel disease nodes."""
    allX = {g: set().union(*X[g].values()) for g in GRAPHS}
    dset = {g: set(drugid[g].values()) for g in GRAPHS}
    DG = {g: collections.defaultdict(set) for g in GRAPHS}
    GX = {g: collections.defaultdict(set) for g in GRAPHS}
    het_src = {}

    # PulmoKG: mechanism-of-action drug->target pairs; association edges
    dat = pd.read_csv(f"{a.csv_dir}/drugActionTarget.csv", dtype=str)
    for c, t in zip(dat.chemblIds, dat.targets):
        if c in dset["PulmoKG"]:
            DG["PulmoKG"][c].add(t)
    assoc = pd.read_csv(f"{a.csv_dir}/association_filtered.csv",
                        usecols=["diseaseId", "targetId", "score"])
    sub = assoc[assoc.diseaseId.isin(allX["PulmoKG"])]
    for x, t in zip(sub.diseaseId, sub.targetId):
        GX["PulmoKG"][x].add(t)
    nokd = pd.read_csv(f"{a.results}/pulmokg_association_nokd_v5.tsv", sep="\t")
    GXminus = collections.defaultdict(set)
    s2 = nokd[nokd.diseaseId.isin(allX["PulmoKG"])]
    for x, t in zip(s2.diseaseId, s2.targetId):
        GXminus[x].add(t)

    # PrimeKG
    k = a.kg_dir
    nid = {}
    with open(f"{k}/pkg_6180617") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            nid[int(r["node_index"])] = (r["node_type"].strip('"'), r["node_id"].strip('"'))
    with open(f"{k}/pkg_edges.csv") as f:
        for r in csv.DictReader(f):
            rel = r["relation"]
            if rel not in ("drug_protein", "disease_protein"):
                continue
            u, v = nid[int(r["x_index"])], nid[int(r["y_index"])]
            if rel == "drug_protein" and r["display_relation"] == "target":
                if u[0] != "drug":
                    u, v = v, u
                key = f"drug:{u[1]}"
                if u[0] == "drug" and v[0] == "gene/protein" and key in dset["PrimeKG"]:
                    DG["PrimeKG"][key].add(f"gene/protein:{v[1]}")
            elif rel == "disease_protein":
                if u[0] != "disease":
                    u, v = v, u
                key = f"disease:{u[1]}"
                if key in allX["PrimeKG"]:
                    GX["PrimeKG"][key].add(f"gene/protein:{v[1]}")

    # Hetionet: binds and associates; an edge names a source if data.source(s) is set
    h = json.load(bz2.open(f"{k}/hetionet.json.bz2"))
    for e in h["edges"]:
        s = f"{e['source_id'][0]}::{e['source_id'][1]}"
        t = f"{e['target_id'][0]}::{e['target_id'][1]}"
        has = bool(e["data"].get("source") or e["data"].get("sources"))
        if e["kind"] == "binds" and s in dset["Hetionet"]:
            DG["Hetionet"][s].add(t)
            het_src[(s, t)] = has
        elif e["kind"] == "associates" and s in allX["Hetionet"]:
            GX["Hetionet"][s].add(t)
            het_src[(t, s)] = has
    del h

    # DRKG: every edge type carries its source in its name
    with open(f"{k}/drkg/drkg.tsv") as f:
        for line in f:
            u, r_, v = line.rstrip("\n").split("\t")
            if r_ in DRKG_TARGET or r_.startswith("DGIDB::"):
                c, gn = (u, v) if u.startswith("Compound::") else (v, u)
                if c in dset["DRKG"] and gn.startswith("Gene::"):
                    DG["DRKG"][c].add(gn)
            elif "Gene:Disease" in r_ or "Disease:Gene" in r_:
                gn, x = (u, v) if u.startswith("Gene::") else (v, u)
                if x in allX["DRKG"] and gn.startswith("Gene::"):
                    GX["DRKG"][x].add(gn)

    # BioKG
    with open(f"{k}/biokg/biokg.links.tsv") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[1] == "DRUG_TARGET" and p[0] in dset["BioKG"]:
                DG["BioKG"][p[0]].add(p[2])
            elif p[1] == "PROTEIN_DISEASE_ASSOCIATION" and p[2] in allX["BioKG"]:
                GX["BioKG"][p[2]].add(p[0])
    return DG, GX, GXminus, het_src, assoc, nokd


def path_tests(panel, drugid, geneid, X, DG, GX, GXminus, het_src):
    def src(g, e):
        if g == "DRKG":
            return True
        if g == "Hetionet":
            return het_src.get(e, False)
        return False

    ther = {t["id"]: t for t in panel["therapies"]}
    rows = []
    for g in GRAPHS:
        for tid, t in ther.items():
            d = drugid[g].get(tid)
            Xd = X[g][t["disease"]]
            Gd = {geneid[g][s] for s in t["targets"] if s in geneid[g]}
            base = dict(graph=g, therapy=t["drug"], disease=t["disease"], has_targets=bool(t["targets"]))
            if d is None or not Xd:
                rows.append({**base, "evaluable": False,
                             "why_ne": "drug absent" if d is None else "disease absent"})
                continue
            Pi = {gn for gn in DG[g].get(d, ()) if any(gn in GX[g].get(x, ()) for x in Xd)}
            edges = {("DG", d, gn) for gn in Pi} | {
                ("GX", gn, x) for gn in Pi for x in Xd if gn in GX[g].get(x, ())}

            def sourced(gn):
                return src(g, (d, gn)) and any(
                    src(g, (gn, x)) for x in Xd if gn in GX[g].get(x, ()))

            indep = (lambda gn: any(gn in GXminus.get(x, ()) for x in Xd)) if g == "PulmoKG" else None
            rows.append({**base, "evaluable": True, "paths": len(Pi), "spec_paths": len(Pi & Gd),
                         "edges": len(edges), "sourced_edges": sum(src(g, (u, v)) for _, u, v in edges),
                         "indep_paths": (sum(indep(x) for x in Pi) if indep else np.nan),
                         "R": bool(Pi), "S": (bool(Pi & Gd) if t["targets"] else np.nan),
                         "P": any(sourced(x) for x in Pi),
                         "I": (any(indep(x) for x in Pi) if indep else np.nan),
                         "ready": any(x in Gd and sourced(x) and indep is not None and indep(x)
                                      for x in Pi)})
    path = pd.DataFrame(rows)

    # distinct edges per graph (an edge on several paths counted once)
    glob_e = {}
    for g in GRAPHS:
        es = set()
        for tid, t in ther.items():
            d = drugid[g].get(tid)
            Xd = X[g][t["disease"]]
            if d is None or not Xd:
                continue
            for gn in DG[g].get(d, ()):
                hits = [x for x in Xd if gn in GX[g].get(x, ())]
                if hits:
                    es.add(("DG", d, gn))
                    es |= {("GX", gn, x) for x in hits}
        glob_e[g] = (len(es), sum(src(g, (u, v)) for _, u, v in es))
    pl = path.groupby("graph", sort=False).agg(
        evaluable=("evaluable", "sum"), with_path=("R", "sum"),
        spec=("S", lambda s: int(np.nansum(s))), spec_n=("S", lambda s: int(s.notna().sum())),
        paths=("paths", "sum"), indep=("indep_paths", "sum"), ready=("ready", "sum"))
    pl["edges"] = [glob_e[g][0] for g in pl.index]
    pl["sourced"] = [glob_e[g][1] for g in pl.index]
    return path, pl


def graph_shares(res, spec, rb_meta):
    gl = []
    for G in GRAPHS:
        gg = res["graphs"][G]
        mp, d4 = gg["mapping"], gg["D4"]
        row = dict(graph=G, ent_hit=mp["mapped"], ent_n=mp["attempts"],
                   dt_hit=d4["drug_target"][0], dt_n=d4["drug_target"][1])
        for ab in FOCAL:
            v = d4["disease_gene"][ab]
            row[f"gx_{ab}_hit"] = v.get("hit") if v["evaluable"] else None
            row[f"gx_{ab}_n"] = v["n"]
        row.update(S_hit=int(spec.loc[G, "specific_pairs"]), S_n=int(spec.loc[G, "drug_gene_pairs"]),
                   P=gg["D5a_provenance"]["edge"]["originating_source"] / 100)
        row["I"] = rb_meta if G == "PulmoKG" else None
        gl.append(row)
    return pd.DataFrame(gl).set_index("graph")


def known_drug_loss(assoc, nokd, controls):
    pub_n = assoc.groupby("diseaseId").size()
    kept_n = nokd.groupby("diseaseId").size()
    rb = []
    for ab, focal in FOCAL.items():
        for dz in [focal] + controls[ab]["controls"]:
            n, k = int(pub_n.get(dz, 0)), int(kept_n.get(dz, 0))
            rb.append(dict(panel=ab, disease=dz, focal=dz == focal, published=n, kept=k,
                           lost_frac=(1 - k / n) if n else np.nan))
    return pd.DataFrame(rb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kg-dir", default=f"{BASE}/external_kgs")
    ap.add_argument("--csv-dir", default=f"{BASE}/csvExports_26.06")
    ap.add_argument("--results", default=f"{BASE}/results/released")
    ap.add_argument("--specificity", default=f"{BASE}/results/new_computations/specificity_graph_level.csv")
    ap.add_argument("--panel", default=f"{BASE}/pulmobench/panel_v1.2.json")
    ap.add_argument("--out", default=f"{BASE}/results/new_computations")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    panel = json.load(open(a.panel))
    res = json.load(open(f"{a.results}/pulmobench_v5.json"))
    m = pd.read_csv(f"{a.results}/pulmobench_mapping_v5.tsv", sep="\t", dtype=str)

    drugid, geneid, X = load_ids(m, panel)
    DG, GX, GXminus, het_src, assoc, nokd = load_edges(a, drugid, X)
    path, pl = path_tests(panel, drugid, geneid, X, DG, GX, GXminus, het_src)
    print(pl.to_string())
    path.to_csv(f"{a.out}/path_level_per_therapy.csv", index=False)

    spec = pd.read_csv(a.specificity).set_index("graph")
    rb = known_drug_loss(assoc, nokd, res["matched_controls"])
    for ab in FOCAL:
        s = rb[rb.panel == ab]
        f = s[s.focal].iloc[0]
        c = s[~s.focal].dropna(subset=["lost_frac"])
        print(f"{ab}: lost {f.lost_frac:.3f} ({f.published - f.kept}/{f.published}); "
              f"controls n={len(c)}, median lost {c.lost_frac.median():.3f}, "
              f"controls losing at least as much: {(c.lost_frac >= f.lost_frac).sum()}")
    print(f"whole graph lost: {1 - len(nokd) / len(assoc):.4f}")
    rb.to_csv(f"{a.out}/known_drug_loss_vs_controls.csv", index=False)

    kept_share = len(nokd) / len(assoc)
    gl = graph_shares(res, spec, kept_share)
    print(gl.to_string())
    gl.to_csv(f"{a.out}/graph_level_shares.csv")


if __name__ == "__main__":
    main()
