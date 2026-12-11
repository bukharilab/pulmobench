"""
PulmoBench -- graph-level specificity (S-bar), added 2026-12-03 for the preprint.

S-bar = share of drug--gene pairs of panel therapies with recorded targets
        whose gene is one of that drug's recorded targets.

Uses the released identifier mapping (tempResults/pulmobench_mapping_v5.tsv)
for drug and gene IDs, and the same drug--gene edge types as the v4/v5 loaders:
  PulmoKG   every mechanism-of-action drug->target pair (drugActionTarget.csv)
  PrimeKG   drug_protein with display_relation 'target'
  Hetionet  binds (Compound->Gene)
  DRKG      DRUGBANK::target, Hetionet::CbG, every DGIDB:: type (DrugBank drugs)
  BioKG     DRUG_TARGET
Pairs are counted once (sets of node pairs). As a check, the script also
prints drug-target recall, which must equal D4 "drug_target" in
tempResults/pulmobench_v5.json (14/14, 11/14, 8/14, 12/14, 11/14).

    ./.venv/bin/python pulmobench/specificity_graph_level.py --kg-dir external_kgs
"""
import argparse
import bz2
import collections
import csv
import json
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GRAPHS = ["PulmoKG", "PrimeKG", "Hetionet", "DRKG", "BioKG"]
DRKG_TARGET = {"DRUGBANK::target::Compound:Gene", "Hetionet::CbG::Compound:Gene"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kg-dir", default=f"{BASE}/external_kgs")
    ap.add_argument("--out", default=f"{BASE}/tempResults")
    a = ap.parse_args()
    k = a.kg_dir

    panel = json.load(open(os.environ.get("PULMOBENCH_PANEL", f"{BASE}/pulmobench/panel_v1.2.json")))
    tstar = {t["id"]: t["targets"] for t in panel["therapies"] if t["targets"]}
    drug, gene = {g: {} for g in GRAPHS}, {g: {} for g in GRAPHS}
    with open(f"{BASE}/tempResults/pulmobench_mapping_v5.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["graph"] not in drug or r["status"] != "mapped":
                continue
            if r["kind"] == "drug":
                drug[r["graph"]][r["panel_assertion"]] = r["graph_id"]
            elif r["kind"] in ("therapy_target", "gene"):
                gene[r["graph"]][r["canonical_entity"]] = r["graph_id"]
    Gd = {g: {drug[g][t]: {gene[g][s] for s in tg if s in gene[g]}
              for t, tg in tstar.items() if t in drug[g]} for g in GRAPHS}
    E = {g: collections.defaultdict(set) for g in GRAPHS}

    with open(f"{BASE}/csvExports_26.06/drugActionTarget.csv") as f:
        for r in csv.DictReader(f):
            if r["chemblIds"] in Gd["PulmoKG"]:
                E["PulmoKG"][r["chemblIds"]].add(r["targets"])

    nid = {}
    with open(f"{k}/pkg_6180617") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            nid[int(r["node_index"])] = (r["node_type"].strip('"'), r["node_id"].strip('"'))
    with open(f"{k}/pkg_edges.csv") as f:
        for r in csv.DictReader(f):
            if r["relation"] != "drug_protein" or r["display_relation"] != "target":
                continue
            x, y = nid[int(r["x_index"])], nid[int(r["y_index"])]
            if x[0] != "drug":
                x, y = y, x
            if x[0] == "drug" and y[0] == "gene/protein" and f"drug:{x[1]}" in Gd["PrimeKG"]:
                E["PrimeKG"][f"drug:{x[1]}"].add(f"gene/protein:{y[1]}")

    hpath = f"{k}/hetionet.json"
    h = json.load(open(hpath)) if os.path.exists(hpath) else json.load(bz2.open(hpath + ".bz2"))
    for e in h["edges"]:
        if e["kind"] == "binds" and e["source_id"][0] == "Compound":
            c = f"Compound::{e['source_id'][1]}"
            if c in Gd["Hetionet"]:
                E["Hetionet"][c].add(f"Gene::{e['target_id'][1]}")
    del h

    with open(f"{k}/drkg/drkg.tsv") as f:
        for line in f:
            x, r, y = line.rstrip("\n").split("\t")
            if r in DRKG_TARGET or r.startswith("DGIDB::"):
                c, g_ = (x, y) if x.startswith("Compound::") else (y, x)
                if c in Gd["DRKG"] and g_.startswith("Gene::"):
                    E["DRKG"][c].add(g_)

    with open(f"{k}/biokg/biokg.links.tsv") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[1] == "DRUG_TARGET" and p[0] in Gd["BioKG"]:
                E["BioKG"][p[0]].add(p[2])

    rows, summary = [], []
    for g in GRAPHS:
        tot = spec = hit = 0
        for d, gs in Gd[g].items():
            nb = E[g].get(d, set())
            s = len(nb & gs)
            tot, spec, hit = tot + len(nb), spec + s, hit + (s > 0)
            rows.append([g, d, len(nb), s, round(s / len(nb), 4) if nb else ""])
        summary.append([g, spec, tot, round(spec / tot, 3)])
        print(f"{g:9s} S-bar {spec}/{tot} = {spec / tot:.3f} | drug-target recall check {hit}/{len(tstar)}")
    with open(f"{a.out}/specificity_per_drug.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["graph", "drug", "drug_gene_pairs", "specific_pairs", "share"])
        w.writerows(rows)
    with open(f"{a.out}/specificity_graph_level.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["graph", "specific_pairs", "drug_gene_pairs", "S_bar"])
        w.writerows(summary)


if __name__ == "__main__":
    main()
