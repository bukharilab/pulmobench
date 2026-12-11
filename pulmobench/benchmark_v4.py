"""
PulmoBench v4 -- cross-graph readiness benchmark.

v4 keeps the v3 architecture (identifier-first harmonization, not-evaluable
handling, pre-specified matched controls, native vs common candidate universe)
and changes what an audit of v3 found to be wrong, incomplete or asymmetric.
benchmark_v3.py is left unchanged so v3 remains reproducible.

Changes from v3, each reported in the output:

  Reference panel v1.2      subtype identifiers, corrected PAH Orphanet ID,
                            sotatercept target and independence corrected.
  Gene mapping              v3's PulmoKG gene lookup always returned "mapped"
                            (a stray `or True`). v4 tests membership. PrimeKG
                            and Hetionet genes are mapped Ensembl -> HGNC ->
                            NCBI Gene identifier instead of by symbol string.
  Mapping audit table       one row per attempt with canonical and graph IDs,
                            route, status, deprecated / approximate /
                            label-based / manual-review flags and reason.
  Treatment semantics       PulmoKG TREATS spans every clinical stage;
                            TREATS_APPROVED is approved-only. v3 compared
                            all-stage PulmoKG relations with approved-only
                            relations elsewhere. v4 uses approved semantics in
                            every graph as primary and keeps all-stage as a
                            labelled sensitivity configuration.
  D2 classifier             each graph classified in its native disease
                            vocabulary (EFO/OT, MONDO, DOID) in addition to the
                            v3 EFO-centric classifier, with every denominator
                            reported.
  D5                        split into D5a provenance completeness and D5b
                            evidence composition. Hetionet edge provenance now
                            counts both `source` and `sources`.
  D6 statistics             v3's "permutation test" bootstrapped the control
                            median; its p-value measured how precisely the
                            median is estimated, not where the rare disease
                            falls among its controls. v4 reports the rank of the
                            focal disease among its matched controls, an exact
                            rank-based two-sided p-value, percentile, IQR,
                            ratio to the control median with a bootstrap
                            interval, and a robust z-score.
  Sensitivity               every graph-level result recomputed with
                            label-only mappings treated as unmapped.

    ./.venv/bin/python pulmobench/benchmark_v4.py --kg-dir external_kgs
"""
import argparse
import copy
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
import benchmark_v3 as V3
from xrefs import DiseaseIndex, DrugIndex, GeneIndex, norm

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# The reference panel is the only disease-specific input. Point
# PULMOBENCH_PANEL at another panel file of the same shape to evaluate
# other diseases; the default is the PAH/IPF case-study panel.
PANEL = os.environ.get("PULMOBENCH_PANEL", f"{BASE}/pulmobench/panel_v1.2.json")


def panel_diseases(panel):
    """Abbreviations of the reference panel's diseases, in panel order.
    Every per-disease step reads the diseases from here, so a new panel
    needs no change to the code."""
    return [d["abbrev"] for d in panel["diseases"]]
OUT = f"{BASE}/tempResults/pulmobench_v4.json"
MAP_OUT = f"{BASE}/tempResults/pulmobench_mapping_v4.tsv"
SEED = 42
N_BOOT = 10000
MIN_CONTROLS = 5
csv.field_size_limit(10_000_000)
log = V3.log

HIGH_CONF = {"exact_id", "panel_id", "xref"}


# ===========================================================================
# Ontologies for the native-vocabulary classifier
# ===========================================================================
def parse_obo(path):
    terms, cur = {}, None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = {"is_a": [], "obsolete": False, "name": None}
                continue
            if line.startswith("[") and line.endswith("]"):
                cur = None
                continue
            if cur is None or ": " not in line:
                continue
            k, v = line.split(": ", 1)
            if k == "id":
                terms[v] = cur
                cur["id"] = v
            elif k == "name":
                cur["name"] = v
            elif k == "is_a":
                cur["is_a"].append(v.split(" ")[0])
            elif k == "is_obsolete" and v.strip() == "true":
                cur["obsolete"] = True
    version = None
    with open(path) as f:
        for line in f:
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip()
                break
            if line.startswith("[Term]"):
                break
    return terms, version


class Ontology:
    def __init__(self, path, disease_root):
        self.terms, self.version = parse_obo(path)
        self.root = disease_root
        self._anc = {}
        self.children = {}
        for t, rec in self.terms.items():
            for par in rec["is_a"]:
                self.children.setdefault(par, set()).add(t)

    def descendants(self, t):
        seen, stack = set(), [t]
        while stack:
            for c in self.children.get(stack.pop(), ()):
                if c not in seen:
                    seen.add(c)
                    stack.append(c)
        return seen

    def ancestors(self, t):
        if t in self._anc:
            return self._anc[t]
        seen, stack = set(), [t]
        while stack:
            x = stack.pop()
            for p in self.terms.get(x, {}).get("is_a", []):
                if p not in seen:
                    seen.add(p)
                    stack.append(p)
        self._anc[t] = seen
        return seen

    def classify(self, curie):
        """'disease', 'other_branch', 'obsolete' or None (not in ontology)."""
        t = self.terms.get(curie)
        if t is None:
            return None
        if t["obsolete"]:
            return "obsolete"
        return "disease" if (curie == self.root or self.root in self.ancestors(curie)) \
            else "other_branch"


# ===========================================================================
# Graph loading: v3 loaders plus what v4 needs
# ===========================================================================
PULMOKG_FAMILY = {
    "TREATS": "indication / treatment", "TREATS_APPROVED": "indication / treatment",
    "IS_ASSOCIATED_WITH": "disease-gene association", "CAUSES": "adverse event",
    "HAS_PROCESS": "GO annotation", "HAS_COMPONENT": "GO annotation",
    "HAS_FUNCTION": "GO annotation", "HAS_PATHWAY": "pathway",
    "HAS_PHENOTYPE": "phenotype"}


def primekg_family(rel):
    if rel in ("indication", "contraindication", "off-label use"):
        return "indication / treatment"
    if rel == "drug_protein":
        return "drug-target"
    if rel == "disease_protein":
        return "disease-gene association"
    if rel == "drug_effect":
        return "adverse event"
    if rel == "drug_drug":
        return "drug-drug"
    if rel == "protein_protein":
        return "gene-gene"
    if rel.startswith(("bioprocess", "molfunc", "cellcomp")):
        return "GO annotation"
    if rel.startswith("pathway"):
        return "pathway"
    if "phenotype" in rel:
        return "phenotype"
    if rel.startswith("anatomy"):
        return "expression / anatomy"
    if rel == "disease_disease":
        return "disease-disease"
    return "other"


HETIONET_FAMILY = {
    "treats": "indication / treatment", "palliates": "indication / treatment",
    "binds": "drug-target", "associates": "disease-gene association",
    "causes": "adverse event", "interacts": "gene-gene", "regulates": "gene-gene",
    "covaries": "gene-gene", "participates": "GO annotation / pathway",
    "expresses": "expression / anatomy", "upregulates": "expression / anatomy",
    "downregulates": "expression / anatomy", "localizes": "expression / anatomy",
    "presents": "phenotype", "resembles": "similarity", "includes": "drug class"}


def load_pulmokg(DI):
    import glob
    import pyarrow.parquet as pq
    g = V3.load_pulmokg(DI)
    mol = pq.read_table(sorted(glob.glob(f"{BASE}/Data_26.06/drug_molecule/*.parquet")),
                        columns=["id", "parentId"]).to_pylist()
    g.parent = {r["id"]: (r["parentId"] or r["id"]) for r in mol}
    g.family = {}
    for c, par in g.parent.items():
        g.family.setdefault(par, {par}).add(c)
    dis = pq.read_table(sorted(glob.glob(f"{BASE}/Data_26.06/disease/*.parquet")),
                        columns=["id", "ancestors", "descendants"]).to_pylist()
    g.ot_ancestors = {r["id"]: set(r["ancestors"] or []) for r in dis}
    g.ot_descendants = {r["id"]: set(r["descendants"] or []) for r in dis}
    g.graph_id = {k: k for k in list(g.disease) + list(g.drug_by_key)}
    with GraphDatabase.driver(V3.NEO4J_URI, auth=V3.NEO4J_AUTH) as d:
        q = lambda c, **p: d.execute_query(c, **p)[0]
        g.target_ids = {r["i"] for r in q("MATCH (n:Target) RETURN n.TargetID AS i")}
        g.treats_all = set(g.treats)
        g.treats_approved = {(r["d"], r["x"]) for r in q(
            "MATCH (d:Drug)-[:TREATS_APPROVED]->(x:Disease) "
            "RETURN d.DrugID AS d, x.DiseaseID AS x")}
        g.treats_stage = {(r["d"], r["x"]): r["s"] for r in q(
            "MATCH (d:Drug)-[r:TREATS]->(x:Disease) "
            "RETURN d.DrugID AS d, x.DiseaseID AS x, r.maxClinicalStage AS s")}
        rel = {r["t"]: r["c"] for r in q(
            "MATCH ()-[r]->() RETURN type(r) AS t, count(*) AS c")}
        score = {}
        for t in rel:
            r = q(f"MATCH ()-[r:`{t}`]->() WITH r.score AS s "
                  "RETURN count(s) AS n, count(DISTINCT s) AS k, "
                  "min(s) AS lo, max(s) AS hi")[0]
            score[t] = {"with_score": r["n"], "distinct": r["k"],
                        "min": r["lo"], "max": r["hi"]}
    fam = Counter()
    for t, c in rel.items():
        fam[PULMOKG_FAMILY.get(t, "drug-target")] += c
    g.composition = {"by_relation": rel, "by_family": dict(fam)}
    g.score_profile = score
    informative = sorted(t for t, s in score.items() if s["distinct"] > 1)
    g.prov5 = {
        "node": {"originating_source": 0.0, "evidence_type": 0.0, "version": 0.0,
                 "licence": 0.0, "score": 0.0},
        "edge": {"originating_source": 0.0,
                 "evidence_type": round(100 * len(g.treats_stage) / g.n_edges, 1),
                 "evidence_type_note": "only TREATS carries maxClinicalStage",
                 "version": 0.0, "licence": 0.0,
                 "score": round(100 * sum(rel[t] for t in informative) / g.n_edges, 1),
                 "score_note": "relation types whose score takes more than one value: "
                               + ", ".join(informative)}}
    return g


def load_primekg(d, DI):
    g = V3.load_primekg(d, DI)
    g.graph_id, g.gene_by_entrez = {}, {}
    src = Counter()
    with open(f"{d}/pkg_6180617") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            i = int(r["node_index"])
            nid = r["node_id"].strip('"')
            g.graph_id[i] = f"{r['node_type'].strip(chr(34))}:{nid}"
            if r["node_type"].strip('"') == "gene/protein":
                g.gene_by_entrez[nid] = i
            src[bool(r["node_source"].strip('"'))] += 1
    rel, offlabel = Counter(), set()
    node_type = {}
    with open(f"{d}/pkg_6180617") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            node_type[int(r["node_index"])] = r["node_type"].strip('"')
    with open(f"{d}/pkg_edges.csv") as f:
        for r in csv.DictReader(f):
            rel[r["relation"]] += 1
            if r["relation"] == "off-label use":
                x, y = int(r["x_index"]), int(r["y_index"])
                if node_type[x] == "drug":
                    offlabel.add((x, y))
                elif node_type[y] == "drug":
                    offlabel.add((y, x))
    fam = Counter()
    for t, c in rel.items():
        fam[primekg_family(t)] += c
    g.composition = {"by_relation": dict(rel), "by_family": dict(fam)}
    g.treats_approved = set(g.treats)
    g.treats_any = set(g.treats) | offlabel
    g.prov5 = {
        "node": {"originating_source": round(100 * src[True] / g.n_nodes, 1),
                 "evidence_type": 0.0, "version": 0.0, "licence": 0.0, "score": 0.0},
        "edge": {"originating_source": 0.0, "evidence_type": 0.0, "version": 0.0,
                 "licence": 0.0, "score": 0.0}}
    return g


def load_hetionet(d, DI):
    g = V3.load_hetionet(d, DI)
    h = json.load(open(f"{d}/hetionet.json"))
    g.graph_id = {}
    g.gene_by_entrez = {}
    for nd in h["nodes"]:
        k = (nd["kind"], nd["identifier"])
        g.graph_id[k] = f"{nd['kind']}::{nd['identifier']}"
        if nd["kind"] == "Gene":
            g.gene_by_entrez[str(nd["identifier"])] = k
    rel, pall = Counter(), set()
    e_src = e_lic = e_unb = e_score = 0
    for e in h["edges"]:
        rel[e["kind"]] += 1
        dd = e["data"]
        if dd.get("source") or dd.get("sources"):
            e_src += 1
        if dd.get("license"):
            e_lic += 1
        if "unbiased" in dd:
            e_unb += 1
        if any(k in dd for k in ("z_score", "similarity", "log2_fold_change")):
            e_score += 1
        if e["kind"] == "palliates":
            pall.add((tuple(e["source_id"]), tuple(e["target_id"])))
    fam = Counter()
    for t, c in rel.items():
        fam[HETIONET_FAMILY.get(t, "other")] += c
    n_e = len(h["edges"])
    g.composition = {"by_relation": dict(rel), "by_family": dict(fam)}
    g.treats_approved = set(g.treats)
    g.treats_any = set(g.treats) | pall
    g.prov5 = {
        "node": {"originating_source": g.prov["node_source_pct"], "evidence_type": 0.0,
                 "version": 0.0, "licence": g.prov["node_licence_pct"], "score": 0.0},
        "edge": {"originating_source": round(100 * e_src / n_e, 1),
                 "originating_source_note": "edge data carries `source` or `sources`",
                 "evidence_type": round(100 * e_unb / n_e, 1),
                 "evidence_type_note": "`unbiased` flag (systematic vs literature-curated)",
                 "version": 0.0, "licence": round(100 * e_lic / n_e, 1),
                 "score": round(100 * e_score / n_e, 1)}}
    g.prov["edge_source_pct_v3_singular_field_only"] = g.prov["edge_source_pct"]
    del h
    return g


# ===========================================================================
# Identifier handling
# ===========================================================================
def ot_form(c):
    """Panel identifier -> Open Targets identifier form."""
    if c.startswith("ORPHA:"):
        return "Orphanet_" + c.split(":")[1]
    return c.replace(":", "_")


def mondo_num(c):
    return str(int(c.replace("MONDO:", "MONDO_").split("_")[1]))


def disease_entities(panel):
    """Every disease-type panel entity with its declared identifiers."""
    out = []
    for d in panel["diseases"]:
        ids = []
        for k in ("mondo", "efo", "doid", "orphanet"):
            if d.get(k):
                dep = (k == "efo" and "obsolete" in (d.get("efo_status") or ""))
                ids.append((d[k], dep))
        for g_, alias in (d.get("graph_aliases") or {}).items():
            ids.append((alias.split()[0], True))
        out.append({"panel_id": f"PB-D-{d['abbrev']}", "kind": "disease",
                    "name": d["canonical"], "abbrev": d["abbrev"],
                    "canonical_id": d.get("mondo") or d.get("efo"), "ids": ids,
                    "has_doid": bool(d.get("doid")), "entry": d})
        for i, s in enumerate(d.get("subtype_records") or [], 1):
            ids = [(s[k], False) for k in ("mondo", "efo", "orphanet", "doid") if s.get(k)]
            if s.get("primekg_alias"):
                ids.append((s["primekg_alias"],
                            (s.get("primekg_alias_status") or "").startswith("obsolete")))
            out.append({"panel_id": f"PB-S-{d['abbrev']}-{i:02d}", "kind": "disease_subtype",
                        "name": s["name"], "abbrev": d["abbrev"],
                        "canonical_id": s.get("mondo") or s.get("efo"), "ids": ids,
                        "has_doid": bool(s.get("doid")), "entry": s})
    return out


def _row(g, ent, key, route, reason="", n_cand=1, deprecated=False, approximate=False):
    status = "unmapped" if key is None else ("ambiguous" if n_cand > 1 else "mapped")
    label_based = route in ("label", "synonym", "symbol")
    return {"key": key, "route": route if key is not None else "unmapped",
            "status": status, "graph_id": g.graph_id.get(key, str(key)) if key is not None else "",
            "deprecated_id": deprecated, "approximate": approximate,
            "label_based": label_based,
            "manual_review": label_based or approximate or status == "ambiguous",
            "confidence": ("high" if route in HIGH_CONF and not approximate
                           else "medium" if route in ("synonym", "symbol") or approximate
                           else "low") if key is not None else "",
            "reason": reason if key is None else ""}


def map_disease(g, ent, DI):
    canon = ent["canonical_id"]
    ids = ent["ids"]
    rec = None
    for c, _ in ids:
        r = DI.by_id.get(ot_form(c))
        if r:
            rec = r
            break
    xrefs = sorted(rec["xrefs"]) if rec else []
    syns = rec["syns"] if rec else set()
    names = {norm(ent["name"])} | ({norm(rec["name"])} if rec else set())

    def by_label():
        hits = [k for k, _, nm in g.disease_nodes if norm(nm) in names]
        if hits:
            return _row(g, ent, hits[0], "label", n_cand=len(set(hits)))
        hits = [k for k, _, nm in g.disease_nodes if norm(nm) in syns]
        if hits:
            return _row(g, ent, hits[0], "synonym", n_cand=len(set(hits)))
        return None

    if g.name == "PulmoKG":
        for c, dep in ids:
            oc = ot_form(c)
            if oc in g.disease:
                route = "exact_id" if c == canon else "panel_id"
                return _row(g, ent, oc, route, deprecated=dep)
        for x in xrefs:
            if x.replace(":", "_") in g.disease:
                return _row(g, ent, x.replace(":", "_"), "xref")
        return by_label() or _row(g, ent, None, "unmapped", "concept absent from graph")

    if g.name == "PrimeKG":
        single = {nid: k for k, nid, _ in g.disease_nodes if "_" not in str(nid)}
        for c, dep in ids:
            if c.startswith("MONDO"):
                n = mondo_num(c)
                if n in single:
                    route = "exact_id" if c == canon else "panel_id"
                    return _row(g, ent, single[n], route, deprecated=dep)
        for x in xrefs:
            if x.startswith("MONDO:") and mondo_num(x) in single:
                return _row(g, ent, single[mondo_num(x)], "xref")
        want = {mondo_num(c) for c, _ in ids if c.startswith("MONDO")}
        want |= {mondo_num(x) for x in xrefs if x.startswith("MONDO:")}
        grouped = [k for k, nid, _ in g.disease_nodes
                   if "_" in str(nid) and want & set(str(nid).split("_"))]
        if grouped:
            return _row(g, ent, grouped[0], "xref", n_cand=len(grouped), approximate=True)
        return by_label() or _row(g, ent, None, "unmapped",
                                  "no MONDO identifier shared with graph")

    if g.name == "Hetionet":
        dnodes = {nid: k for k, nid, _ in g.disease_nodes}
        for c, dep in ids:
            if c.startswith("DOID") and c in dnodes:
                return _row(g, ent, dnodes[c], "panel_id", deprecated=dep)
        for x in xrefs:
            if x.startswith("DOID:") and x in dnodes:
                return _row(g, ent, dnodes[x], "xref")
        lab = by_label()
        if lab:
            return lab
        has_doid = ent["has_doid"] or any(x.startswith("DOID:") for x in xrefs)
        return _row(g, ent, None, "unmapped",
                    "concept absent from graph" if has_doid
                    else "no DOID equivalent exists for this concept")
    raise ValueError(g.name)


def map_ot_disease(g, ot_id, DI):
    """Map a control disease (an Open Targets record) into a graph."""
    rec = DI.by_id.get(ot_id)
    ent = {"panel_id": ot_id, "kind": "control", "name": rec["name"] if rec else ot_id,
           "canonical_id": ot_id, "ids": [(ot_id, False)], "has_doid": False}
    return map_disease(g, ent, DI)


def map_drug(g, drec, name):
    if drec is None:
        return _row(g, None, None, "unmapped", "not in reference vocabulary")
    if g.name == "PulmoKG":
        if drec["id"] in g.drug_lookup:
            return _row(g, None, drec["id"], "exact_id")
        return _row(g, None, None, "unmapped", "absent from graph")
    for db in sorted(drec["drugbank"]):
        if db in g.drug_lookup:
            return _row(g, None, g.drug_lookup[db], "xref")
    n = norm(drec["name"])
    if n in g.drug_label:
        return _row(g, None, g.drug_label[n], "label")
    for s in sorted(drec["syns"]):
        if s in g.drug_label:
            return _row(g, None, g.drug_label[s], "synonym")
    if not drec["drugbank"]:
        return _row(g, None, None, "unmapped",
                    "no DrugBank cross-reference in the reference release and no label match")
    return _row(g, None, None, "unmapped", "absent from graph")


def map_gene(g, grec, symbol, hgnc):
    if grec is None:
        return _row(g, None, None, "unmapped", "not in reference vocabulary")
    if g.name == "PulmoKG":
        if grec["id"] in g.target_ids:
            return _row(g, None, grec["id"], "exact_id")
        return _row(g, None, None, "unmapped", "absent from graph")
    entrez = hgnc.get(grec["id"])
    if entrez and entrez in g.gene_by_entrez:
        return _row(g, None, g.gene_by_entrez[entrez], "xref")
    n = norm(grec["symbol"] or symbol)
    if n in g.gene_lookup:
        return _row(g, None, g.gene_lookup[n], "symbol")
    return _row(g, None, None, "unmapped",
                "absent from graph" if entrez else "no NCBI Gene cross-reference")


def load_hgnc(path):
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("ensembl_gene_id") and r.get("entrez_id"):
                out[r["ensembl_gene_id"]] = r["entrez_id"]
    return out


# ===========================================================================
# D2: classification of the disease layer
# ===========================================================================
def classify_native(g, DI, MONDO, DOID):
    c = Counter()
    obsolete_ids = 0
    for key, nid, nm in g.disease_nodes:
        if g.name == "PulmoKG":
            v = DI.is_measurement(nid)
            cls = None if v is None else ("measurement" if v else "disease")
            if nid.startswith("MONDO_"):
                m = MONDO.classify(nid.replace("_", ":"))
                c[f"pulmokg_mondo_namespace_{m}"] += 1
        elif g.name == "PrimeKG":
            parts = str(nid).split("_")
            try:
                labs = [MONDO.classify(f"MONDO:{int(p):07d}") for p in parts]
            except ValueError:
                labs = [None]
            c["grouped" if len(parts) > 1 else "single"] += 1
            if any(x == "obsolete" for x in labs):
                obsolete_ids += 1
            if any(x is None for x in labs):
                cls = None
            elif all(x == "disease" for x in labs):
                cls = "disease"
            elif any(x == "other_branch" for x in labs):
                cls = "non_disease_branch"
            else:
                cls = "obsolete"
        else:
            m = DOID.classify(nid)
            cls = {"disease": "disease", "other_branch": "non_disease_branch",
                   "obsolete": "obsolete", None: None}[m]
        c[cls or "unresolved"] += 1
    tot = len(g.disease_nodes)
    vocab = {"PulmoKG": "Open Targets 26.06 (EFO-based; measurement = EFO_0001444 ancestry)",
             "PrimeKG": f"MONDO {MONDO.version} (disease = descendant of MONDO:0000001)",
             "Hetionet": f"DOID {DOID.version} (disease = descendant of DOID:4)"}[g.name]
    out = {"vocabulary": vocab, "disease_entities": tot,
           "resolved": tot - c["unresolved"], "unresolved": c["unresolved"],
           "disease": c["disease"], "measurement": c["measurement"],
           "non_disease_branch": c["non_disease_branch"],
           "obsolete_identifier": c["obsolete"],
           "entities_with_any_obsolete_component": obsolete_ids}
    if g.name == "PrimeKG":
        out["single_id_nodes"], out["grouped_nodes"] = c["single"], c["grouped"]
    if g.name == "PulmoKG":
        out["mondo_namespace_check"] = {k.split("namespace_")[1]: v for k, v in c.items()
                                        if k.startswith("pulmokg_mondo_namespace_")}
    out["scope_caveat"] = ("MONDO and DOID exclude measurement concepts by design, so "
                           "for PrimeKG and Hetionet this classifier tests membership "
                           "of a disease ontology's disease branch; it cannot find "
                           "measurement concepts that the ontology does not contain.") \
        if g.name != "PulmoKG" else None
    return out


# ===========================================================================
# D6 statistics
# ===========================================================================
def rank_stats(x, ctrl, seed=SEED, n_boot=N_BOOT):
    c = np.asarray(ctrl, dtype=float)
    n = len(c)
    if n < MIN_CONTROLS:
        return {"evaluable": False, "control_n": n,
                "reason": f"fewer than {MIN_CONTROLS} mapped controls"}
    med = float(np.median(c))
    q1, q3 = (float(v) for v in np.percentile(c, [25, 75]))
    mad = float(np.median(np.abs(c - med)))
    above, below, ties = int((c > x).sum()), int((c < x).sum()), int((c == x).sum())
    p_up = (1 + above + ties) / (n + 1)
    p_lo = (1 + below + ties) / (n + 1)
    rng = np.random.default_rng(seed)
    boots = np.median(rng.choice(c, size=(n_boot, n), replace=True), axis=1)
    lo, hi = (float(v) for v in np.percentile(boots, [2.5, 97.5]))
    return {"evaluable": True, "focal": float(x), "control_n": n,
            "control_median": med, "control_iqr": [q1, q3],
            "control_range": [float(c.min()), float(c.max())],
            "percentile": round(100 * (below + 0.5 * ties) / n, 1),
            "rank_from_top": above + 1,
            "ratio_to_median": round(x / med, 2) if med else None,
            "ratio_95ci": [round(x / hi, 2) if hi else None,
                           round(x / lo, 2) if lo else None],
            "control_median_95ci": [lo, hi],
            "robust_z": round((x - med) / (1.4826 * mad), 2) if mad else None,
            "p_two_sided_rank": round(min(1.0, 2 * min(p_up, p_lo)), 4),
            "p_min_attainable": round(min(1.0, 2 / (n + 1)), 4),
            "test": "exact rank test: position of the focal disease among n matched "
                    "controls; two-sided p = 2*min((1+#controls>=x)/(n+1), "
                    "(1+#controls<=x)/(n+1)); no resampling",
            "bootstrap": {"resamples": n_boot, "seed": seed,
                          "statistic": "control median"}}


# ===========================================================================
# Main
# ===========================================================================
def run_graph(g, panel, ents, DI, DR, GI, hgnc, controls, exclude_label=False):
    """All graph-level dimensions for one graph. exclude_label treats
    label-based mappings as unmapped (sensitivity analysis)."""
    rows = []

    def keep(row):
        return row["key"] if (row["key"] is not None and
                              not (exclude_label and row["label_based"])) else None

    dmap = {}
    for e in ents:
        r = map_disease(g, e, DI)
        dmap[e["panel_id"]] = r
        rows.append({"graph": g.name, "kind": e["kind"], "panel_assertion": e["panel_id"],
                     "canonical_entity": e["name"], "canonical_id": e["canonical_id"], **r})
    drug_rec = {t["drug"]: DR.resolve(t["drug"])[0] for t in panel["therapies"]}
    tmap = {}
    for t in panel["therapies"]:
        r = map_drug(g, drug_rec[t["drug"]], t["drug"])
        tmap[t["drug"]] = r
        rows.append({"graph": g.name, "kind": "drug", "panel_assertion": t["id"],
                     "canonical_entity": t["drug"], "canonical_id": t.get("chembl"), **r})
    panel_genes = {x["gene"]: x["id"] for x in panel["disease_genes"]}
    syms = set(panel_genes)
    for t in panel["therapies"]:
        syms |= set(t["targets"])
    gmap = {}
    for s in sorted(syms):
        grec = GI.resolve(s)[0]
        r = map_gene(g, grec, s, hgnc)
        gmap[s] = r
        rows.append({"graph": g.name,
                     "kind": "gene" if s in panel_genes else "therapy_target",
                     "panel_assertion": panel_genes.get(s, ""),
                     "canonical_entity": s, "canonical_id": grec["id"] if grec else "", **r})

    K = {k: keep(v) for k, v in dmap.items()}
    T = {k: keep(v) for k, v in tmap.items()}
    Gk = {k: keep(v) for k, v in gmap.items()}

    def dkeys(ab):
        return [K[e["panel_id"]] for e in ents if e["abbrev"] == ab and K[e["panel_id"]] is not None]

    out = {"name": g.name}
    if not exclude_label:
        out.update({"n_nodes": g.n_nodes, "n_edges": g.n_edges,
                    "disease_entities": len(g.disease_nodes),
                    "drug_entities": len(g.drug_by_key)})
    cnt = Counter(r["route"] for r in rows)
    st = Counter(r["status"] for r in rows)
    out["mapping"] = {"attempts": len(rows), "mapped": st["mapped"],
                      "ambiguous": st["ambiguous"], "unmapped": st["unmapped"],
                      "routes": dict(cnt),
                      "deprecated_id_used": sum(1 for r in rows if r["deprecated_id"] and r["key"] is not None),
                      "approximate": sum(1 for r in rows if r["approximate"]),
                      "label_based": sum(1 for r in rows if r["label_based"] and r["key"] is not None)}

    # ---- D1 ----------------------------------------------------------------
    subs = [e for e in ents if e["kind"] == "disease_subtype"]
    d1 = {f"{ab}_present": K[f"PB-D-{ab}"] is not None for ab in panel_diseases(panel)}
    for ab in panel_diseases(panel):
        sub_ab = [e for e in subs if e["abbrev"] == ab]
        if sub_ab:
            d1[f"{ab}_subtypes"] = [sum(1 for e in sub_ab if K[e["panel_id"]] is not None),
                                    len(sub_ab)]
    out["D1"] = {
        **d1,
        "therapies": [sum(1 for v in T.values() if v is not None), len(T)],
        "genes": [sum(1 for s in panel_genes if Gk[s] is not None), len(panel_genes)]}

    # ---- D3 --------------------------------------------------------------
    appr = [t for t in panel["therapies"] if t["indication_status"] == "approved"]
    invest = [t for t in panel["therapies"] if t["indication_status"] != "approved"]
    per = []
    for t in panel["therapies"]:
        dk, dr = dkeys(t["disease"]), T[t["drug"]]
        per.append({"drug": t["drug"], "disease": t["disease"],
                    "status": t["indication_status"],
                    "entity_present": dr is not None,
                    "approved_relation": dr is not None and any((dr, x) in g.treats_approved for x in dk),
                    "approved_relation_incl_salt_forms": dr is not None and any(
                        (m, x) in g.treats_approved for x in dk
                        for m in (g.family.get(g.parent.get(dr, dr), {dr}) if g.name == "PulmoKG" else {dr})),
                    "any_treatment_relation": dr is not None and any(
                        (dr, x) in (g.treats_all if g.name == "PulmoKG" else g.treats_any) for x in dk)})
    out["D3"] = {
        "approved_entity_present": [sum(p["entity_present"] for p in per if p["status"] == "approved"), len(appr)],
        "approved_relation_recall": [sum(p["approved_relation"] for p in per if p["status"] == "approved"), len(appr)],
        "approved_relation_recall_incl_salt_forms": [sum(p["approved_relation_incl_salt_forms"] for p in per if p["status"] == "approved"), len(appr)],
        "approved_any_relation_recall": [sum(p["any_treatment_relation"] for p in per if p["status"] == "approved"), len(appr)],
        "investigational_any_relation": [sum(p["any_treatment_relation"] for p in per if p["status"] != "approved"), len(invest)],
        "missing_approved_relation": [f"{p['drug']}->{p['disease']}" for p in per
                                      if p["status"] == "approved" and not p["approved_relation"]],
        "approved_semantics_relations_total": len(g.treats_approved),
        "any_stage_relations_total": len(g.treats_all if g.name == "PulmoKG" else g.treats_any),
        "relation_semantics": {
            "PulmoKG": "approved = TREATS_APPROVED; any = TREATS (all clinical stages)",
            "PrimeKG": "approved = indication; any = indication + off-label use",
            "Hetionet": "approved = treats (disease-modifying); any = treats + palliates"}.get(g.name, ""),
        "per_therapy": per}

    # ---- D4 --------------------------------------------------------------
    withtgt = [t for t in panel["therapies"] if t["targets"]]
    dt_hit, chain = [], []
    present_drugs = 0
    for t in withtgt:
        dr = T[t["drug"]]
        if dr is None:
            continue
        present_drugs += 1
        tg = [Gk[s] for s in t["targets"] if Gk.get(s) is not None]
        tg = [x for x in tg if (dr, x) in g.drug_target]
        if tg:
            dt_hit.append(t["drug"])
            if any((x, y) in g.disease_gene for x in dkeys(t["disease"]) for y in tg):
                chain.append(t["drug"])
    gene_rec = {}
    for ab in panel_diseases(panel):
        gl = [x["gene"] for x in panel["disease_genes"] if x["disease"] == ab]
        dk = dkeys(ab)
        if not dk:
            gene_rec[ab] = {"evaluable": False, "n": len(gl)}
            continue
        got = [s for s in gl if Gk[s] is not None and any((k, Gk[s]) in g.disease_gene for k in dk)]
        gene_rec[ab] = {"evaluable": True, "hit": len(got), "n": len(gl),
                        "missing": sorted(set(gl) - set(got))}
    out["D4"] = {"drug_target": [len(dt_hit), len(withtgt)],
                 "drug_target_among_present": [len(dt_hit), present_drugs],
                 "evidence_chain": [len(chain), len(withtgt)],
                 "pirfenidone_targets_asserted": None,
                 "disease_gene": gene_rec}
    pf = T.get("pirfenidone")
    out["D4"]["pirfenidone_targets_asserted"] = (
        None if pf is None else sum(1 for (d, _) in g.drug_target if d == pf))

    # ---- circularity probe ------------------------------------------------
    pharm, genet = {}, {}
    for t in panel["therapies"]:
        if t["indication_status"] == "approved":
            pharm.setdefault(t["disease"], set()).update(t["targets"])
    for x in panel["disease_genes"]:
        if x["evidence_category"] == "human_genetics":
            genet.setdefault(x["disease"], set()).add(x["gene"])
    probe = {}
    for ab in panel_diseases(panel):
        k = K[f"PB-D-{ab}"]
        if k is None:
            probe[ab] = {"evaluable": False}
            continue
        assoc = {t for (x, t) in g.disease_gene if x == k}

        def rec(syms_):
            hit = [s for s in syms_ if Gk.get(s) is not None and Gk[s] in assoc]
            return [len(hit), len(syms_)]
        probe[ab] = {"evaluable": True, "n_assoc": len(assoc),
                     "pharmacological": rec(sorted(pharm.get(ab, set()))),
                     "genetics": rec(sorted(genet.get(ab, set())))}
    out["probe"] = probe

    if exclude_label:
        return out, rows, K, T, Gk

    # ---- D5 ---------------------------------------------------------------
    out["D5a_provenance"] = g.prov5
    tot = sum(g.composition["by_family"].values())
    out["D5b_composition"] = {
        "by_family": {k: [v, round(100 * v / tot, 1)] for k, v in
                      sorted(g.composition["by_family"].items(), key=lambda kv: -kv[1])},
        "by_relation": g.composition["by_relation"]}
    if g.name == "PulmoKG":
        out["D5a_provenance"]["score_profile"] = g.score_profile

    # ---- D6 ---------------------------------------------------------------
    d6 = {}
    for ab in panel_diseases(panel):
        k = K[f"PB-D-{ab}"]
        if k is None:
            d6[ab] = {"evaluable": False, "reason": "disease concept absent from this graph"}
            continue
        degs, routes = [], Counter()
        for cid in controls[ab]["controls"]:
            r = map_ot_disease(g, cid, DI)
            routes[r["route"]] += 1
            if r["key"] is not None:
                degs.append(g.degree.get(r["key"], 0))
        st_ = rank_stats(g.degree.get(k, 0), degs)
        st_["control_routes"] = dict(routes)
        st_["control_values"] = degs
        st_["controls_sampled"] = len(controls[ab]["controls"])
        st_["controls_eligible"] = controls[ab]["n_eligible"]
        st_["v3_bootstrap_median_p"] = (V3.permutation_test(g.degree.get(k, 0), degs) or {}).get("p_permutation")
        st_["other_evidence"] = {
            "gene_associations": sum(1 for (x, _) in g.disease_gene if x == k),
            "approved_relations": sum(1 for (_, x) in g.treats_approved if x == k),
            "phenotype_annotations": g.disease_pheno.get(k, 0)}
        d6[ab] = st_
    out["D6"] = d6
    return out, rows, K, T, Gk


N_TIE = 200


def score_graph(g, dkeys, positives, pool, seed=SEED, n_tie=N_TIE):
    """The three v3 scorers, with ties broken by n_tie independent random orders
    and every metric reported as mean and SD over them. v3 broke ties once;
    where most candidates tie (a scorer with little signal) a single order
    moves AP materially."""
    genes = set()
    for dk in dkeys:
        genes |= {t for (d, t) in g.disease_gene if d == dk}
    known = {dr for (dr, d) in g.treats if d in dkeys}
    coind = set()
    for dr in known - positives:
        coind |= {d for (x, d) in g.treats if x == dr}
    pool = list(pool)
    pos = positives & set(pool)
    if not pos:
        return None
    tgt, ind = {}, {}
    for (dr, t) in g.drug_target:
        tgt.setdefault(dr, set()).add(t)
    for (dr, d) in g.treats:
        ind.setdefault(dr, set()).add(d)
    dks = set(dkeys)
    sc = {"degree": [], "shared_gene": [], "analogue": []}
    for dr in pool:
        ds = ind.get(dr, set()) - dks
        sc["degree"].append(len(ds))
        sc["shared_gene"].append(len(tgt.get(dr, set()) & genes))
        sc["analogue"].append(len(ds & coind))
    is_pos = np.array([d in pos for d in pool])
    n, p = len(pool), int(is_pos.sum())
    base = p / n
    rng = np.random.default_rng(seed)
    out = {}
    for name, vals in sc.items():
        v = np.asarray(vals, dtype=float)
        m = {"AUPRC": [], "MRR": [], "Hits@10": [], "Hits@50": []}
        for _ in range(n_tie):
            order = np.lexsort((rng.random(n), -v))
            flags = is_pos[order]
            hits = np.flatnonzero(flags)
            ranks = hits + 1
            m["AUPRC"].append(float(((np.arange(hits.size) + 1) / ranks).mean()))
            m["MRR"].append(float((1 / ranks).mean()))
            m["Hits@10"].append(float((ranks <= 10).mean()))
            m["Hits@50"].append(float((ranks <= 50).mean()))
        ap = float(np.mean(m["AUPRC"]))
        out[name] = {"pool": n, "positives": p,
                     "AUPRC": round(ap, 5), "AUPRC_sd": round(float(np.std(m["AUPRC"])), 5),
                     "MRR": round(float(np.mean(m["MRR"])), 4),
                     "Hits@10": round(float(np.mean(m["Hits@10"])), 3),
                     "Hits@50": round(float(np.mean(m["Hits@50"])), 3),
                     "random_baseline": round(base, 6),
                     "lift": round(ap / base, 1),
                     "lift_sd": round(float(np.std(m["AUPRC"])) / base, 1),
                     "tied_with_zero_score": int((v == 0).sum()),
                     "tie_orders": n_tie}
    out["_n_disease_genes"] = len(genes)
    return out


def disease_ancestor_keys(g, key, MONDO, DOID, which="both"):
    """Graph keys of every ontology ancestor and descendant of a disease node.
    Descendants matter as much as ancestors: an approved edge from a positive
    to a child concept (e.g. 'idiopathic and/or familial PAH') carries the
    answer as surely as the edge to PAH itself."""
    up = which in ("both", "ancestors")
    down = which in ("both", "descendants")
    if g.name == "PulmoKG":
        rel = (g.ot_ancestors.get(key, set()) if up else set()) | \
              (g.ot_descendants.get(key, set()) if down else set())
        return {a for a in rel if a in g.disease}
    if g.name == "PrimeKG":
        nid = next(n for k, n, _ in g.disease_nodes if k == key)
        rel = set()
        for part in str(nid).split("_"):
            t = f"MONDO:{int(part):07d}"
            rel |= (MONDO.ancestors(t) if up else set()) | (MONDO.descendants(t) if down else set())
        nums = {str(int(a.split(":")[1])) for a in rel if a.startswith("MONDO:")}
        return {k for k, n, _ in g.disease_nodes if set(str(n).split("_")) & nums}
    nid = key[1]
    rel = (DOID.ancestors(nid) if up else set()) | (DOID.descendants(nid) if down else set())
    return {k for k, n, _ in g.disease_nodes if n in rel}


def downstream(g, gi, panel, ents, K, T, common, treats_attr, rng,
               leakage_control=False, MONDO=None, DOID=None):
    """leakage_control: (a) salt and parent forms of a positive are merged into
    the positive -- their treatment edges are removed and they leave the
    candidate pool; (b) treatment edges joining a positive to any ontology
    ancestor or descendant of the disease are held out with the disease's own
    edges."""
    gg = copy.copy(g)
    base = getattr(g, treats_attr)
    gg.treats = base
    res = {}
    for ab in panel_diseases(panel):
        if K[f"PB-D-{ab}"] is None:
            res[ab] = {"evaluable": False,
                       "reason": f"{ab} concept absent from {g.name}; ranking is not defined"}
            continue
        dk = [K[e["panel_id"]] for e in ents if e["abbrev"] == ab and K[e["panel_id"]] is not None]
        pos = {T[t["drug"]] for t in panel["therapies"]
               if t["disease"] == ab and t["indication_status"] == "approved"
               and T[t["drug"]] is not None}
        native = sorted(g.drug_by_key.keys(), key=str)
        comm = sorted({c[gi] for c in common}, key=str)
        ctrl = {}
        if leakage_control:
            fam = set()
            if g.name == "PulmoKG":
                for p_ in pos:
                    fam |= g.family.get(g.parent.get(p_, p_), {p_})
            dup = fam - pos
            anc = set()
            for k_ in dk:
                anc |= disease_ancestor_keys(g, k_, MONDO, DOID)
            anc -= set(dk)
            held = {(d, x) for (d, x) in base if (d in pos and x in anc)}
            gg.treats = {(d, x) for (d, x) in base if d not in dup and (d, x) not in held}
            native = [d for d in native if d not in dup]
            comm = [d for d in comm if d not in dup]
            n_anc = set()
            n_desc = set()
            for k_ in dk:
                n_anc |= disease_ancestor_keys(g, k_, MONDO, DOID, "ancestors")
                n_desc |= disease_ancestor_keys(g, k_, MONDO, DOID, "descendants")
            ctrl = {"salt_or_parent_forms_merged": len(dup & set(g.drug_by_key)),
                    "ancestor_concepts": len(n_anc - set(dk)),
                    "descendant_concepts_outside_panel": len(n_desc - set(dk)),
                    "positive_to_related_edges_held_out": len(held),
                    "positive_to_descendant_edges_held_out": sum(
                        1 for (d, x) in held if x in (n_desc - set(dk)))}
        nat = score_graph(gg, dk, pos, native)
        com = score_graph(gg, dk, pos, comm)
        res[ab] = {"evaluable": True, "native": nat, "common_universe": com,
                   "native_pool": len(native), "common_pool": len(comm),
                   "positives_native": len(pos),
                   "positives_common": len(pos & set(comm)),
                   "exploratory": len(pos) < 5, "leakage_control": ctrl or None}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kg-dir", required=True)
    a = ap.parse_args()
    panel = json.load(open(PANEL))
    ents = disease_entities(panel)
    log(f"panel v{panel['version']}: {len(ents)} disease-type entities")

    DI, DR, GI = DiseaseIndex(), DrugIndex(), GeneIndex()
    hgnc = load_hgnc(f"{a.kg_dir}/hgnc_complete_set.txt")
    MONDO = Ontology(f"{a.kg_dir}/mondo.obo", "MONDO:0000001")
    DOID = Ontology(f"{a.kg_dir}/doid.obo", "DOID:4")
    log(f"MONDO {MONDO.version}, DOID {DOID.version}, HGNC {len(hgnc):,} Ensembl->NCBI")

    graphs = [load_pulmokg(DI), load_primekg(a.kg_dir, DI), load_hetionet(a.kg_dir, DI)]
    for g in graphs:
        log(f"  {g.name}: {g.n_nodes:,} nodes / {g.n_edges:,} edges")

    controls = V3.build_matched_controls(DI, panel)
    res, sens, rows_all, keys = {}, {}, [], {}
    for g in graphs:
        log(f"{g.name}: dimensions")
        r, rows, K, T, Gk = run_graph(g, panel, ents, DI, DR, GI, hgnc, controls)
        r["D2_reference_efo"] = V3.classify_disease_layer(g, DI)
        r["D2_native"] = classify_native(g, DI, MONDO, DOID)
        res[g.name] = r
        rows_all += rows
        keys[g.name] = (K, T)
        s, _, _, _, _ = run_graph(g, panel, ents, DI, DR, GI, hgnc, controls, exclude_label=True)
        sens[g.name] = s
        m = r["mapping"]
        log(f"  mapping {m['mapped']}/{m['attempts']} mapped, {m['ambiguous']} ambiguous, "
            f"routes {m['routes']}")
        log(f"  D1 {r['D1']} | D3 approved {r['D3']['approved_relation_recall']}")
        for ab, v in r["D6"].items():
            if v.get("evaluable"):
                log(f"  D6 {ab}: focal {v['focal']} vs median {v['control_median']} "
                    f"(n={v['control_n']}) pct {v['percentile']} p {v['p_two_sided_rank']} "
                    f"[v3-style {v['v3_bootstrap_median_p']}]")

    # PulmoKG-only sanity: measurement share of association layer
    pk = graphs[0]
    meas = {nid for _, nid, _ in pk.disease_nodes if DI.is_measurement(nid)}
    res["PulmoKG"]["D2_association_share"] = [
        sum(1 for (x, _) in pk.disease_gene if x in meas), len(pk.disease_gene)]

    # ---- common universe ------------------------------------------------------
    pm, he = graphs[1], graphs[2]
    common = []
    for chembl, rec in DR.by_chembl.items():
        if chembl not in pk.drug_lookup or not rec["drugbank"]:
            continue
        pmk = next((pm.drug_lookup[x] for x in sorted(rec["drugbank"]) if x in pm.drug_lookup), None)
        hek = next((he.drug_lookup[x] for x in sorted(rec["drugbank"]) if x in he.drug_lookup), None)
        if pmk is not None and hek is not None:
            common.append((pk.drug_lookup[chembl], pmk, hek))
    log(f"common drug universe: {len(common)}")

    down = {}
    configs = [("primary_approved_leakage_controlled", "treats_approved", True, graphs),
               ("approved_uncontrolled", "treats_approved", False, graphs),
               ("pulmokg_all_stage_v3_configuration", "treats_all", False, graphs[:1]),
               ("pulmokg_all_stage_leakage_controlled", "treats_all", True, graphs[:1])]
    for cfg, attr, lc, gs in configs:
        down[cfg] = {}
        rng = random.Random(SEED)
        for gi, g in enumerate(gs):
            K, T = keys[g.name]
            down[cfg][g.name] = downstream(g, gi, panel, ents, K, T, common, attr, rng,
                                           leakage_control=lc, MONDO=MONDO, DOID=DOID)
    for cfg, by in down.items():
        for gname, dd in by.items():
            for ab, v in dd.items():
                if v.get("evaluable") and v.get("native"):
                    log(f"  [{cfg}] {gname} {ab}: native shared_gene lift "
                        f"{v['native']['shared_gene']['lift']} | common "
                        f"{(v['common_universe'] or {}).get('shared_gene', {}).get('lift', 'n/a')}")

    json.dump({"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "seed": SEED,
               "panel_version": panel["version"],
               "ontology_versions": {"MONDO": MONDO.version, "DOID": DOID.version},
               "inputs": {"PulmoKG": "Open Targets 26.06 via Neo4j 5.20",
                          "PrimeKG": "Harvard Dataverse doi:10.7910/DVN/IXA7BM files 6180617 (nodes.tab, md5 7f9ab4109c54049e819ecd14e15a6038) and 6180616 (edges.csv, md5 5d4d211a22e88544b78fde2735e797bc)",
                          "Hetionet": "hetionet-v1.0.json.bz2 from github.com/hetio/hetionet"},
               "matched_controls": controls,
               "common_drug_universe": len(common),
               "graphs": res, "sensitivity_exclude_label_mappings": sens,
               "downstream": down}, open(OUT, "w"), indent=2, default=str)
    cols = ["graph", "kind", "panel_assertion", "canonical_entity", "canonical_id",
            "graph_id", "route", "status", "deprecated_id", "approximate", "label_based",
            "manual_review", "confidence", "reason"]
    with open(MAP_OUT, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for r in rows_all:
            w.writerow([r[c] for c in cols])
    log(f"wrote {OUT}")
    log(f"wrote {MAP_OUT} ({len(rows_all)} rows)")


if __name__ == "__main__":
    main()
