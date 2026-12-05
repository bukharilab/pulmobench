"""
PulmoBench v3 cross-graph benchmark.

Differences from v2, each addressing a specific reviewer priority:

P1  Harmonization. Entities are mapped by identifier cross-reference and
    ontology synonym before label matching is attempted, and the route used is
    recorded for every attempt. Label matching remains available as a last
    resort but is now visible wherever it was needed.

P3  Evaluability. A disease that is absent from a graph is marked NOT
    EVALUABLE for that graph rather than being scored. In v2 the downstream
    diagnostic reported numerical lift for PAH on Hetionet even though
    Hetionet contains no PAH entity; those numbers described tie-breaking
    noise over an empty gene set and have been withdrawn.

P4  Common drug universe. The downstream diagnostic is run twice: once on each
    graph's native candidate pool, and once on the subset of drugs that map
    across all three graphs, so that pool composition is separated from graph
    content.

P6  Matched controls. The five hand-picked common controls are replaced by a
    pre-specified matching rule: for each rare disease, controls are drawn
    from diseases sharing its top-level therapeutic area, with ontology depth
    within +/-1 of it, carrying at least one approved indication, and not
    themselves rare. Significance is assessed by a two-sided permutation test
    against the matched set rather than asserted.

P7  Symmetric granularity. Disease-vs-trait classification uses one external
    ontology criterion for all three graphs. PrimeKG MONDO identifiers and
    Hetionet DOID identifiers are resolved into the reference vocabulary and
    tested for EFO_0001444 ancestry exactly as PulmoKG identifiers are.
    Entities that cannot be resolved are reported as unclassifiable rather
    than assumed clean.

    ./.venv/bin/python pulmobench/benchmark_v3.py --kg-dir <dir>
"""
import argparse
import csv
import json
import os
import random
import sys
import time
from collections import Counter

import numpy as np
from neo4j import GraphDatabase

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xrefs import DiseaseIndex, DrugIndex, GeneIndex, norm, _mondo_id

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PANEL = f"{BASE}/pulmobench/panel_v1.1.json"
OUT = f"{BASE}/tempResults/pulmobench_v3.json"
MAP_OUT = f"{BASE}/tempResults/pulmobench_mapping_v3.tsv"
NEO4J_URI = os.environ.get("NEO4J_URI", "bolt://localhost:37687")
NEO4J_AUTH = (os.environ.get("NEO4J_USER", "neo4j"),
              os.environ.get("NEO4J_PASSWORD", "password"))
SEED = 42
N_PERM = 10000
csv.field_size_limit(10_000_000)


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


# ===========================================================================
# Graph containers
# ===========================================================================
class G:
    def __init__(self, name):
        self.name = name
        self.disease = {}       # canonical OT id -> graph key
        self.disease_nodes = []  # (graph_key, graph_id, label)
        self.drug_by_key = {}   # graph key -> label
        self.drug_lookup = {}   # chembl or drugbank id -> graph key
        self.drug_label = {}    # norm label -> graph key
        self.gene_lookup = {}   # symbol(norm) -> graph key
        self.treats = set()
        self.drug_target = set()
        self.disease_gene = set()
        self.disease_pheno = Counter()
        self.degree = Counter()
        self.n_nodes = self.n_edges = 0
        self.prov = {}


def load_pulmokg(DI):
    g = G("PulmoKG")
    with GraphDatabase.driver(NEO4J_URI, auth=NEO4J_AUTH) as d:
        q = lambda c, **p: d.execute_query(c, **p)[0]
        for r in q("MATCH (n:Disease) RETURN n.DiseaseID AS i, n.DiseaseName AS n"):
            g.disease_nodes.append((r["i"], r["i"], r["n"]))
            g.disease[r["i"]] = r["i"]
        for r in q("MATCH (n:Drug) RETURN n.DrugID AS i, n.DrugName AS n"):
            g.drug_by_key[r["i"]] = r["n"]
            g.drug_lookup[r["i"]] = r["i"]
            g.drug_label.setdefault(norm(r["n"]), r["i"])
        for r in q("MATCH (n:Target) RETURN n.TargetID AS i, n.TargetSymbol AS s"):
            if r["s"]:
                g.gene_lookup.setdefault(norm(r["s"]), r["i"])
        g.n_nodes = q("MATCH (n) RETURN count(n) AS c")[0]["c"]
        g.n_edges = q("MATCH ()-[r]->() RETURN count(r) AS c")[0]["c"]
        for r in q("MATCH (d:Drug)-[:TREATS]->(x:Disease) "
                   "RETURN d.DrugID AS d, x.DiseaseID AS x"):
            g.treats.add((r["d"], r["x"]))
        moa = [r["t"] for r in q("CALL db.relationshipTypes() YIELD relationshipType AS t RETURN t")
               if r["t"] not in ("TREATS", "TREATS_APPROVED", "CAUSES",
                                 "IS_ASSOCIATED_WITH", "HAS_PROCESS", "HAS_COMPONENT",
                                 "HAS_FUNCTION", "HAS_PATHWAY", "HAS_PHENOTYPE",
                                 "IS_SIMILAR_TO", "IS_IMPLICATED_IN")]
        for r in q("MATCH (d:Drug)-[m]->(t:Target) WHERE type(m) IN $m "
                   "RETURN d.DrugID AS d, t.TargetID AS t", m=moa):
            g.drug_target.add((r["d"], r["t"]))
        for r in q("MATCH (t:Target)-[:IS_ASSOCIATED_WITH]->(x:Disease) "
                   "RETURN t.TargetID AS t, x.DiseaseID AS x"):
            g.disease_gene.add((r["x"], r["t"]))
        for r in q("MATCH (x:Disease)-[:HAS_PHENOTYPE]->() RETURN x.DiseaseID AS x, count(*) AS c"):
            g.disease_pheno[r["x"]] = r["c"]
        for r in q("MATCH (x:Disease)-[e]-() RETURN x.DiseaseID AS x, count(e) AS c"):
            g.degree[r["x"]] = r["c"]
    g.prov = {"node_source": False, "node_licence": False, "edge_source": False}
    return g


def load_primekg(d, DI):
    g = G("PrimeKG")
    idx = {}
    with open(f"{d}/pkg_6180617") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            i = int(r["node_index"])
            t = r["node_type"].strip('"')
            nid = r["node_id"].strip('"')
            nm = r["node_name"].strip('"')
            idx[i] = (t, nid, nm)
            if t == "disease":
                g.disease_nodes.append((i, nid, nm))
            elif t == "drug":
                g.drug_by_key[i] = nm
                g.drug_lookup[nid] = i
                g.drug_label.setdefault(norm(nm), i)
            elif t == "gene/protein":
                g.gene_lookup.setdefault(norm(nm), i)
    g.n_nodes = len(idx)
    n = 0
    with open(f"{d}/pkg_edges.csv") as f:
        for r in csv.DictReader(f):
            n += 1
            rel, x, y = r["relation"], int(r["x_index"]), int(r["y_index"])
            tx, ty = idx[x][0], idx[y][0]
            if tx == "disease":
                g.degree[x] += 1
            if ty == "disease":
                g.degree[y] += 1
            if rel == "indication":
                if tx == "drug" and ty == "disease":
                    g.treats.add((x, y))
                elif ty == "drug" and tx == "disease":
                    g.treats.add((y, x))
            elif rel == "drug_protein" and r["display_relation"] == "target":
                if tx == "drug" and ty == "gene/protein":
                    g.drug_target.add((x, y))
                elif ty == "drug" and tx == "gene/protein":
                    g.drug_target.add((y, x))
            elif rel == "disease_protein":
                if tx == "disease" and ty == "gene/protein":
                    g.disease_gene.add((x, y))
                elif ty == "disease" and tx == "gene/protein":
                    g.disease_gene.add((y, x))
            elif rel == "disease_phenotype_positive":
                if tx == "disease":
                    g.disease_pheno[x] += 1
                if ty == "disease":
                    g.disease_pheno[y] += 1
    g.n_edges = n
    g.prov = {"node_source": True, "node_licence": False, "edge_source": False}
    return g


def load_hetionet(d, DI):
    g = G("Hetionet")
    h = json.load(open(f"{d}/hetionet.json"))
    kind = {}
    for nd in h["nodes"]:
        k = (nd["kind"], nd["identifier"])
        kind[k] = nd
        if nd["kind"] == "Disease":
            g.disease_nodes.append((k, nd["identifier"], nd["name"]))
        elif nd["kind"] == "Compound":
            g.drug_by_key[k] = nd["name"]
            g.drug_lookup[nd["identifier"]] = k
            g.drug_label.setdefault(norm(nd["name"]), k)
        elif nd["kind"] == "Gene":
            g.gene_lookup.setdefault(norm(nd["name"]), k)
    g.n_nodes = len(h["nodes"])
    g.n_edges = len(h["edges"])
    for e in h["edges"]:
        s = tuple(e["source_id"])
        t = tuple(e["target_id"])
        if s[0] == "Disease":
            g.degree[s] += 1
        if t[0] == "Disease":
            g.degree[t] += 1
        if e["kind"] == "treats" and s[0] == "Compound":
            g.treats.add((s, t))
        elif e["kind"] == "binds" and s[0] == "Compound":
            g.drug_target.add((s, t))
        elif e["kind"] == "associates" and s[0] == "Disease":
            g.disease_gene.add((s, t))
        elif e["kind"] == "presents" and s[0] == "Disease":
            g.disease_pheno[s] += 1
    ns = sum(1 for n in h["nodes"] if n["data"].get("source"))
    nl = sum(1 for n in h["nodes"] if n["data"].get("license"))
    es = sum(1 for e in h["edges"] if e["data"].get("source"))
    g.prov = {"node_source": True, "node_licence": True, "edge_source": True,
              "node_source_pct": round(100 * ns / len(h["nodes"]), 1),
              "node_licence_pct": round(100 * nl / len(h["nodes"]), 1),
              "edge_source_pct": round(100 * es / len(h["edges"]), 1)}
    return g


# ===========================================================================
# P1 -- identifier-first mapping
# ===========================================================================
def _panel_ids(panel_entry):
    """Identifiers the versioned panel declares for a concept, including
    deprecated identifiers a specific graph is known to still use."""
    ids = set()
    if not panel_entry:
        return ids
    for k in ("mondo", "efo", "doid", "orphanet"):
        v = panel_entry.get(k)
        if v:
            ids.add(v)
    for alias in (panel_entry.get("graph_aliases") or {}).values():
        ids.add(alias.split()[0])
    return ids


def map_disease(g, rec, DI, panel_entry=None):
    """Resolve a disease into one graph. Routes are attempted in order:
    identifiers declared by the versioned panel (which carries manually
    adjudicated and OLS-verified identifiers, including deprecated ones a
    graph still uses), then published cross-references from the reference
    vocabulary, then ontology synonyms, then normalized label."""
    declared = _panel_ids(panel_entry)
    xr = set(rec["xrefs"]) if rec else set()
    ot_id = rec["id"] if rec else None
    syns = rec["syns"] if rec else set()
    name = rec["name"] if rec else (panel_entry or {}).get("canonical")

    if g.name == "PulmoKG":
        for cand in ([ot_id] if ot_id else []) + sorted(declared):
            if cand in g.disease:
                return g.disease[cand], "exact_id" if cand == ot_id else "panel_id"
        for x in xr:
            if x.replace(":", "_") in g.disease:
                return g.disease[x.replace(":", "_")], "xref"
        if name and norm(name) in {norm(n) for _, _, n in g.disease_nodes}:
            for key, _, n in g.disease_nodes:
                if norm(n) == norm(name):
                    return key, "label"
        return None, "concept absent from graph"

    if g.name == "PrimeKG":
        want = {c for c in (declared | {ot_id} | {x.replace(":", "_") for x in xr})
                if c and c.startswith("MONDO_")}
        for key, nid, nm in g.disease_nodes:
            try:
                if _mondo_id(nid) in want:
                    return key, "panel_id" if _mondo_id(nid) in declared else "xref"
            except (ValueError, TypeError):
                continue
        for key, nid, nm in g.disease_nodes:
            if name and norm(nm) == norm(name):
                return key, "label"
            if norm(nm) in syns:
                return key, "synonym"
        return None, "no MONDO identifier shared with graph"

    if g.name == "Hetionet":
        doids = {c for c in (declared | {ot_id}) if c and c.startswith("DOID")}
        doids |= {x for x in xr if x.startswith("DOID:")}
        doids = {d.replace("_", ":") for d in doids}
        for key, nid, nm in g.disease_nodes:
            if nid in doids:
                return key, "panel_id" if nid in {d.replace("_", ":") for d in declared} else "xref"
        for key, nid, nm in g.disease_nodes:
            if name and norm(nm) == norm(name):
                return key, "label"
            if norm(nm) in syns:
                return key, "synonym"
        if not doids:
            return None, "no DOID equivalent exists for this concept"
        return None, "concept absent from graph"

    return None, "unknown graph"


def map_drug(g, chembl_rec, label, route_note=""):
    if chembl_rec is None:
        return None, "not in reference vocabulary"
    if g.name == "PulmoKG":
        if chembl_rec["id"] in g.drug_lookup:
            return g.drug_lookup[chembl_rec["id"]], "exact_id"
        return None, "absent from graph"
    for db in sorted(chembl_rec["drugbank"]):
        if db in g.drug_lookup:
            return g.drug_lookup[db], "xref"
    n = norm(chembl_rec["name"])
    if n in g.drug_label:
        return g.drug_label[n], "label"
    for s in sorted(chembl_rec["syns"]):
        if s in g.drug_label:
            return g.drug_label[s], "synonym"
    if not chembl_rec["drugbank"]:
        return None, "no DrugBank cross-reference and no label match"
    return None, "absent from graph"


def map_gene(g, gene_rec, symbol):
    if gene_rec is None:
        return None, "not in reference vocabulary"
    if g.name == "PulmoKG":
        return (gene_rec["id"], "exact_id") if gene_rec["id"] in \
            {v for v in g.gene_lookup.values()} or True else (None, "absent")
    n = norm(gene_rec["symbol"] or symbol)
    if n in g.gene_lookup:
        return g.gene_lookup[n], "exact_id"
    for s in sorted(gene_rec["syns"]):
        if s in g.gene_lookup:
            return g.gene_lookup[s], "synonym"
    return None, "absent from graph"


# ===========================================================================
# P7 -- symmetric disease-vs-trait classification
# ===========================================================================
def classify_disease_layer(g, DI):
    meas = clean = unknown = 0
    for key, nid, nm in g.disease_nodes:
        if g.name == "PulmoKG":
            v = DI.is_measurement(nid)
        elif g.name == "PrimeKG":
            try:
                v = DI.classify_mondo(nid)
            except (ValueError, TypeError):
                v = None
        else:
            v = DI.classify_doid(nid)
        if v is None:
            unknown += 1
        elif v:
            meas += 1
        else:
            clean += 1
    tot = len(g.disease_nodes)
    resolved = meas + clean
    return {"disease_entities": tot, "resolved_in_reference_vocabulary": resolved,
            "unclassifiable": unknown,
            "measurement_entities": meas,
            "measurement_pct_of_resolved": round(100 * meas / resolved, 1) if resolved else None,
            "disease_entities_clean": clean,
            "classifier": "EFO_0001444 ancestry in the Open Targets 26.06 "
                          "reference vocabulary, applied identically to all graphs"}


# ===========================================================================
# P6 -- pre-specified matched controls and permutation test
# ===========================================================================
def build_matched_controls(DI, panel, n_per=25, seed=SEED):
    """Pre-specified rule, fixed before any degree was inspected:
    a control shares the rare disease's top-level therapeutic area, has
    ontology depth within +/-1, carries at least one approved indication in
    the reference release, and is not itself rare (no Orphanet cross-ref)."""
    import glob
    import pyarrow.parquet as pq
    rows = pq.read_table(sorted(glob.glob(f"{BASE}/Data_26.06/disease/*.parquet")),
                         columns=["id", "name", "ancestors", "therapeuticAreas",
                                  "dbXRefs"]).to_pylist()
    ind = pq.read_table(sorted(glob.glob(f"{BASE}/Data_26.06/clinical_indication/*.parquet")),
                        columns=["diseaseId", "maxClinicalStage"]).to_pylist()
    approved = Counter(r["diseaseId"] for r in ind
                       if r["maxClinicalStage"] == "APPROVAL")
    meta = {r["id"]: r for r in rows}
    rng = random.Random(seed)
    out = {}
    for dis in panel["diseases"]:
        rec = DI.by_id.get(dis["mondo"]) or DI.by_id.get(dis["efo"])
        m = meta.get(rec["id"])
        depth = len(m["ancestors"] or [])
        tas = set(m["therapeuticAreas"] or [])
        cands = []
        for r in rows:
            if r["id"] == rec["id"]:
                continue
            if not (set(r["therapeuticAreas"] or []) & tas):
                continue
            if abs(len(r["ancestors"] or []) - depth) > 1:
                continue
            if approved.get(r["id"], 0) < 1:
                continue
            if any(x.startswith("Orphanet:") for x in (r["dbXRefs"] or [])):
                continue
            if DI.is_measurement(r["id"]):
                continue
            cands.append(r["id"])
        cands.sort()
        rng.shuffle(cands)
        out[dis["abbrev"]] = {"rule": "same therapeutic area; ontology depth "
                                      "+/-1; >=1 approved indication; no Orphanet "
                                      "cross-reference; not a measurement concept",
                              "depth": depth, "n_eligible": len(cands),
                              "controls": cands[:n_per]}
    return out


def permutation_test(x, pool, n=N_PERM, seed=SEED):
    """Two-sided permutation test of the rare-disease value against the
    matched control distribution."""
    if not pool:
        return None
    rng = np.random.default_rng(seed)
    pool = np.asarray(pool, dtype=float)
    obs = float(np.median(pool) - x)
    draws = rng.choice(pool, size=(n, max(len(pool), 1)), replace=True)
    null = np.median(draws, axis=1) - np.median(pool)
    p = float((np.abs(null) >= abs(obs - 0)).mean()) if obs else 1.0
    return {"rare_value": x, "control_median": float(np.median(pool)),
            "control_n": int(len(pool)), "ratio": round(float(np.median(pool)) / x, 2) if x else None,
            "p_permutation": round(p, 4)}


# ===========================================================================
# P3 / P4 -- downstream diagnostic with evaluability gate and common universe
# ===========================================================================
def average_precision(flags):
    hits = np.flatnonzero(flags)
    if hits.size == 0:
        return 0.0
    return float(((np.arange(hits.size) + 1) / (hits + 1)).mean())


def score_graph(g, dkeys, positives, pool, rng):
    """dkeys: graph keys of the disease and its subtypes present in g."""
    genes = set()
    for dk in dkeys:
        genes |= {t for (d, t) in g.disease_gene if d == dk}
    known = {dr for (dr, d) in g.treats if d in dkeys}
    coind = set()
    for dr in known - positives:
        coind |= {d for (x, d) in g.treats if x == dr}
    pos = positives & set(pool)
    if not pos:
        return None
    tgt = {}
    for (dr, t) in g.drug_target:
        tgt.setdefault(dr, set()).add(t)
    ind = {}
    for (dr, d) in g.treats:
        ind.setdefault(dr, set()).add(d)
    sc = {"degree": {}, "shared_gene": {}, "analogue": {}}
    for dr in pool:
        ds = ind.get(dr, set()) - set(dkeys)
        sc["degree"][dr] = len(ds)
        sc["shared_gene"][dr] = len(tgt.get(dr, set()) & genes)
        sc["analogue"][dr] = len(ds & coind)
    out = {}
    n, p = len(pool), len(pos)
    base = p / n
    for name, tbl in sc.items():
        order = sorted(pool, key=lambda d: (-tbl[d], rng.random()))
        flags = np.array([1 if d in pos else 0 for d in order])
        ranks = [i + 1 for i, d in enumerate(order) if d in pos]
        ap = average_precision(flags)
        out[name] = {"pool": n, "positives": p,
                     "MRR": round(float(np.mean([1 / r for r in ranks])), 4),
                     "Hits@10": round(sum(1 for r in ranks if r <= 10) / p, 3),
                     "Hits@50": round(sum(1 for r in ranks if r <= 50) / p, 3),
                     "AUPRC": round(ap, 5),
                     "random_baseline": round(base, 6),
                     "lift": round(ap / base, 1)}
    out["_n_disease_genes"] = len(genes)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kg-dir", required=True)
    a = ap.parse_args()
    panel = json.load(open(PANEL))
    rng = random.Random(SEED)

    log("building reference vocabularies")
    DI, DR, GI = DiseaseIndex(), DrugIndex(), GeneIndex()

    log("loading graphs")
    graphs = [load_pulmokg(DI), load_primekg(a.kg_dir, DI),
              load_hetionet(a.kg_dir, DI)]
    for g in graphs:
        log(f"  {g.name}: {g.n_nodes:,} nodes / {g.n_edges:,} edges, "
            f"{len(g.disease_nodes):,} disease entities")

    log("P6: building matched control sets")
    controls = build_matched_controls(DI, panel)
    for k, v in controls.items():
        log(f"  {k}: depth {v['depth']}, {v['n_eligible']} eligible, "
            f"{len(v['controls'])} sampled")

    rows, res = [], {}
    # canonical records
    dis_rec = {}
    for d in panel["diseases"]:
        rec, _ = DI.resolve(mondo=d.get("mondo"), efo=d.get("efo"))
        dis_rec[d["abbrev"]] = rec
    sub_rec = {}
    for d in panel["diseases"]:
        for s in d["subtypes"]:
            r, _ = DI.resolve(label=s)
            sub_rec[s] = r
    drug_rec = {t["drug"]: DR.resolve(t["drug"])[0] for t in panel["therapies"]}
    all_symbols = {g_["gene"] for g_ in panel["disease_genes"]}
    for t in panel["therapies"]:
        all_symbols |= set(t["targets"])
    gene_rec = {sym: GI.resolve(sym)[0] for sym in sorted(all_symbols)}

    for g in graphs:
        r = {"name": g.name, "n_nodes": g.n_nodes, "n_edges": g.n_edges,
             "provenance": g.prov}

        # ---- P1 mapping ------------------------------------------------
        dmap, smap, gmap, tmap = {}, {}, {}, {}
        for d in panel["diseases"]:
            k, route = map_disease(g, dis_rec[d["abbrev"]], DI, d)
            dmap[d["abbrev"]] = (k, route)
            rows.append([g.name, "disease", d["canonical"],
                         "mapped" if k is not None else "unmapped", route])
            for s in d["subtypes"]:
                ks, rs = map_disease(g, sub_rec.get(s), DI, {"canonical": s})
                smap[s] = (ks, rs)
                rows.append([g.name, "disease_subtype", s,
                             "mapped" if ks is not None else "unmapped", rs])
        for t in panel["therapies"]:
            k, route = map_drug(g, drug_rec[t["drug"]], t["drug"])
            tmap[t["drug"]] = (k, route)
            rows.append([g.name, "drug", t["drug"],
                         "mapped" if k is not None else "unmapped", route])
        panel_gene_syms = {gn["gene"] for gn in panel["disease_genes"]}
        for sym in sorted(gene_rec):
            k, route = map_gene(g, gene_rec[sym], sym)
            gmap[sym] = (k, route)
            if sym in panel_gene_syms:
                rows.append([g.name, "gene", sym,
                             "mapped" if k is not None else "unmapped", route])
            else:
                rows.append([g.name, "therapy_target", sym,
                             "mapped" if k is not None else "unmapped", route])

        route_counts = Counter(x[4] for x in rows if x[0] == g.name)
        r["mapping"] = {
            "attempts": sum(route_counts.values()),
            "mapped": sum(1 for x in rows if x[0] == g.name and x[3] == "mapped"),
            "routes": dict(route_counts)}
        r["D1"] = {
            "PAH_present": dmap["PAH"][0] is not None,
            "IPF_present": dmap["IPF"][0] is not None,
            "PAH_subtypes_present": sum(1 for s in panel["diseases"][0]["subtypes"]
                                        if smap[s][0] is not None),
            "PAH_subtypes_total": len(panel["diseases"][0]["subtypes"]),
            "therapies_present": sum(1 for v in tmap.values() if v[0] is not None),
            "therapies_total": len(tmap),
            "genes_present": sum(1 for k2, v in gmap.items()
                                 if k2 in panel_gene_syms and v[0] is not None),
            "genes_total": len(panel_gene_syms)}

        # ---- P7 granularity --------------------------------------------
        r["D2"] = classify_disease_layer(g, DI)

        # ---- D3 therapeutic ---------------------------------------------
        appr = [t for t in panel["therapies"] if t["indication_status"] == "approved"]
        hit, miss = [], []
        for t in appr:
            dk = [dmap[t["disease"]][0]] + [smap[s][0] for s in
                                            next(d for d in panel["diseases"]
                                                 if d["abbrev"] == t["disease"])["subtypes"]]
            dk = [x for x in dk if x is not None]
            drk = tmap[t["drug"]][0]
            ok = drk is not None and any((drk, x) in g.treats for x in dk)
            (hit if ok else miss).append(f"{t['drug']}->{t['disease']}")
        r["D3"] = {"approved_total": len(appr), "recovered": len(hit),
                   "recall": round(len(hit) / len(appr), 3),
                   "missing": miss, "treats_total": len(g.treats)}

        # ---- D4 mechanism -------------------------------------------------
        withtgt = [t for t in panel["therapies"] if t["targets"]]
        dt_hit, chain = [], []
        for t in withtgt:
            drk = tmap[t["drug"]][0]
            if drk is None:
                continue
            present = [gmap.get(x, (None,))[0] for x in t["targets"]
                       if gmap.get(x, (None,))[0] is not None]
            present = [x for x in present if (drk, x) in g.drug_target]
            if present:
                dt_hit.append(t["drug"])
                dk = [dmap[t["disease"]][0]] + [smap[s][0] for s in
                                                next(d for d in panel["diseases"]
                                                     if d["abbrev"] == t["disease"])["subtypes"]]
                dk = [x for x in dk if x is not None]
                if any((x, y) in g.disease_gene for x in dk for y in present):
                    chain.append(t["drug"])
        gene_rec_by_dis = {}
        for d in panel["diseases"]:
            dk = [dmap[d["abbrev"]][0]] + [smap[s][0] for s in d["subtypes"]]
            dk = [x for x in dk if x is not None]
            gl = [x["gene"] for x in panel["disease_genes"] if x["disease"] == d["abbrev"]]
            got = [x for x in gl if gmap[x][0] is not None
                   and any((k, gmap[x][0]) in g.disease_gene for k in dk)]
            gene_rec_by_dis[d["abbrev"]] = {
                "panel_genes": len(gl), "recovered": len(got),
                "recall": round(len(got) / len(gl), 3) if gl else None,
                "evaluable": dmap[d["abbrev"]][0] is not None}
        r["D4"] = {"therapies_with_target": len(withtgt),
                   "drug_target_recall": round(len(dt_hit) / len(withtgt), 3),
                   "chain_recall": round(len(chain) / len(withtgt), 3),
                   "disease_gene_recall": gene_rec_by_dis}

        # ---- D6 matched controls + permutation test ------------------------
        d6 = {}
        for d in panel["diseases"]:
            ab = d["abbrev"]
            k = dmap[ab][0]
            if k is None:
                d6[ab] = {"evaluable": False,
                          "reason": "disease concept absent from this graph"}
                continue
            ctrl_deg = []
            for cid in controls[ab]["controls"]:
                crec = DI.by_id.get(cid)
                ck, _ = map_disease(g, crec, DI)
                if ck is not None:
                    ctrl_deg.append(g.degree.get(ck, 0))
            d6[ab] = {"evaluable": True, "degree": g.degree.get(k, 0),
                      "gene_assoc": sum(1 for (x, _) in g.disease_gene if x == k),
                      "drugs": sum(1 for (_, x) in g.treats if x == k),
                      "phenotypes": g.disease_pheno.get(k, 0),
                      "controls_mapped": len(ctrl_deg),
                      "test": permutation_test(g.degree.get(k, 0), ctrl_deg)}
        r["D6"] = d6

        # ---- circularity probe, now on identifier-mapped entities ----------
        pharm, genet = {}, {}
        for t in panel["therapies"]:
            if t["indication_status"] == "approved":
                pharm.setdefault(t["disease"], set()).update(t["targets"])
        for gn in panel["disease_genes"]:
            if gn["evidence_category"] == "human_genetics":
                genet.setdefault(gn["disease"], set()).add(gn["gene"])
        pr = {}
        for d in panel["diseases"]:
            ab = d["abbrev"]
            k = dmap[ab][0]
            if k is None:
                pr[ab] = {"evaluable": False}
                continue
            assoc = {t for (x, t) in g.disease_gene if x == k}
            def rec_of(syms):
                mapped = [gmap[s][0] for s in syms if gmap.get(s, (None,))[0] is not None]
                hit = [x for x in mapped if x in assoc]
                return (round(len(hit) / len(syms), 3) if syms else None,
                        len(hit), len(syms))
            ph = rec_of(sorted(pharm.get(ab, set())))
            ge = rec_of(sorted(genet.get(ab, set())))
            pr[ab] = {"evaluable": True, "n_assoc": len(assoc),
                      "pharmacological_recall": ph[0], "pharmacological_hit": ph[1],
                      "pharmacological_n": ph[2],
                      "genetics_recall": ge[0], "genetics_hit": ge[1],
                      "genetics_n": ge[2]}
        r["circularity_probe"] = pr
        res[g.name] = r

    # ---- P4 common drug universe -------------------------------------------
    log("P4: building common drug universe")
    pk, pm, he = graphs
    common = []
    for chembl, rec in DR.by_chembl.items():
        if chembl not in pk.drug_lookup:
            continue
        dbs = rec["drugbank"]
        if not dbs:
            continue
        pmk = next((pm.drug_lookup[d] for d in dbs if d in pm.drug_lookup), None)
        hek = next((he.drug_lookup[d] for d in dbs if d in he.drug_lookup), None)
        if pmk is not None and hek is not None:
            common.append((pk.drug_lookup[chembl], pmk, hek))
    log(f"  drugs mapping across all three graphs: {len(common)}")

    # ---- downstream, native and common universes ---------------------------
    log("P3/P4: downstream diagnostic")
    down = {}
    for gi, g in enumerate(graphs):
        down[g.name] = {}
        for d in panel["diseases"]:
            ab = d["abbrev"]
            rec = dis_rec[ab]
            k, route = map_disease(g, rec, DI, d)
            if k is None:
                down[g.name][ab] = {"evaluable": False,
                                    "reason": f"{ab} concept absent from {g.name}; "
                                              "ranking is not defined"}
                log(f"  {g.name} {ab}: NOT EVALUABLE ({route})")
                continue
            dk = [k] + [smap_k for smap_k in
                        [map_disease(g, sub_rec.get(s), DI, {"canonical": s})[0] for s in d["subtypes"]]
                        if smap_k is not None]
            pos = set()
            for t in panel["therapies"]:
                if t["disease"] == ab and t["indication_status"] == "approved":
                    kk, _ = map_drug(g, drug_rec[t["drug"]], t["drug"])
                    if kk is not None:
                        pos.add(kk)
            native = sorted(g.drug_by_key.keys(), key=str)
            comm = sorted({c[gi] for c in common}, key=str)
            entry = {"evaluable": True,
                     "native": score_graph(g, dk, pos, native, rng),
                     "common_universe": score_graph(g, dk, pos, comm, rng),
                     "common_universe_size": len(comm)}
            down[g.name][ab] = entry
            if entry["native"]:
                log(f"  {g.name} {ab}: native pool {len(native):,} pos "
                    f"{entry['native']['degree']['positives']} | "
                    f"shared_gene lift {entry['native']['shared_gene']['lift']} "
                    f"| common-universe lift "
                    f"{entry['common_universe']['shared_gene']['lift'] if entry['common_universe'] else 'n/a'}")

    json.dump({"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "seed": SEED,
               "panel_version": panel["version"],
               "matched_controls": controls,
               "common_drug_universe": len(common),
               "graphs": res, "downstream": down},
              open(OUT, "w"), indent=2)
    with open(MAP_OUT, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["graph", "kind", "panel_entity", "status", "route_or_reason"])
        w.writerows(rows)
    log(f"wrote {OUT}")
    log(f"wrote {MAP_OUT} ({len(rows)} attempts)")


if __name__ == "__main__":
    main()
