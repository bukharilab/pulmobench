"""
PulmoBench v5 -- cross-graph readiness benchmark, revised after team review.

v5 keeps every v4 rule and adds what the review asked for. benchmark_v4.py is
imported, not edited, so v4 stays reproducible.

  Scope       DRKG and BioKG join PulmoKG, PrimeKG and Hetionet (five graphs).
              Four further rare pulmonary diseases (CF, LAM, CTEPH, AATD) are
              evaluated as an extension tier (extension_panel_v5.json).
  Power       Every positive's rank is reported individually (median and range
              over tie orders), with an exact permutation p-value for AUPRC
              against random placement of the same number of positives.
  Confound    PulmoKG's association layer is rebuilt without known-drug
              evidence (association_rebuild_v5.py) and the probe, chain recall
              and downstream diagnostic are re-run on it (graph "PulmoKG-noKD").
              DRKG provides a second test: its GNBR "drug targets" gene-disease
              relations play the same role.

Mapping into DRKG and BioKG uses MeSH identifiers. Only cross-references that
MONDO marks as exact equivalents (MONDO:equivalentTo) are used for panel and
extension diseases; a broader MeSH term is never substituted.

    PYTHONHASHSEED=0 ./.venv/bin/python pulmobench/benchmark_v5.py --kg-dir external_kgs
"""
import argparse
import copy
import csv
import glob
import json
import os
import random
import re
import sys
import time
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import benchmark_v4 as B4
from xrefs import DiseaseIndex, DrugIndex, GeneIndex, norm

V3 = B4.V3
BASE = B4.BASE
OUT = f"{BASE}/tempResults/pulmobench_v5.json"
MAP_OUT = f"{BASE}/tempResults/pulmobench_mapping_v5.tsv"
EXT = f"{BASE}/pulmobench/extension_panel_v5.json"
NOKD = f"{BASE}/tempResults/pulmokg_association_nokd_v5.tsv"
SEED, N_PERM = 42, 10000
log = V3.log


# ===========================================================================
# MeSH (native vocabulary of DRKG and BioKG)
# ===========================================================================
class MeSH:
    def __init__(self, d_path, c_path):
        self.name, self.trees, self.hm = {}, {}, {}
        cur = None
        with open(d_path, encoding="utf-8", errors="ignore") as f:
            for line in f:
                line = line.rstrip("\n")
                if line == "*NEWRECORD":
                    cur = {"MH": None, "MN": []}
                elif line.startswith("MH = "):
                    cur["MH"] = line[5:]
                elif line.startswith("MN = "):
                    cur["MN"].append(line[5:])
                elif line.startswith("UI = "):
                    ui = line[5:]
                    self.name[ui] = cur["MH"]
                    self.trees[ui] = cur["MN"]
        with open(c_path, encoding="utf-8", errors="ignore") as f:
            for line in f:
                line = line.rstrip("\n")
                if line == "*NEWRECORD":
                    cur = {"NM": None, "HM": []}
                elif line.startswith("NM = "):
                    cur["NM"] = line[5:]
                elif line.startswith("HM = "):
                    cur["HM"].append(line[5:])
                elif line.startswith("UI = "):
                    ui = line[5:]
                    self.name[ui] = cur["NM"]
                    self.hm[ui] = cur["HM"]
        self.by_tree = {t: ui for ui, ts in self.trees.items() for t in ts}
        self.name_index = {}
        for ui, nm in self.name.items():
            if nm:
                self.name_index.setdefault(norm(nm), ui)

    def _hm_descriptors(self, ui):
        out = set()
        for h in self.hm.get(ui, []):
            nm = h.lstrip("*").split("/")[0].strip()
            d = self.name_index.get(norm(nm))
            if d and d.startswith("D"):
                out.add(d)
        return out

    def classify(self, ui):
        """'disease' (tree C or F03), 'other_branch', or None (unknown)."""
        if ui in self.trees:
            ts = self.trees[ui]
            if not ts:
                return "other_branch"
            return "disease" if any(t.startswith(("C", "F03")) for t in ts) else "other_branch"
        if ui in self.hm:
            ds = self._hm_descriptors(ui)
            if not ds:
                return None
            return "disease" if any(self.classify(d) == "disease" for d in ds) else "other_branch"
        return None

    def ancestors(self, ui):
        out = set()
        for t in self.trees.get(ui, []):
            parts = t.split(".")
            for i in range(1, len(parts)):
                a = self.by_tree.get(".".join(parts[:i]))
                if a:
                    out.add(a)
        for d in self._hm_descriptors(ui):
            out |= {d} | self.ancestors(d)
        return out

    def descendants(self, ui):
        ts = self.trees.get(ui, [])
        return {u for t2, u in self.by_tree.items() for t in ts if t2.startswith(t + ".")}


def mondo_mesh_equivalents(path):
    """MONDO id -> MeSH ids that MONDO marks as exact equivalents."""
    out, cur = {}, None
    with open(path) as f:
        for line in f:
            if line.startswith("id: MONDO:"):
                cur = line[4:].strip()
            elif line.startswith("[Term]"):
                cur = None
            elif cur and line.startswith("xref: MESH:") and "MONDO:equivalentTo" in line:
                out.setdefault(cur, set()).add(line.split()[1].replace("MESH:", ""))
    return out


# ===========================================================================
# Graph loaders: DRKG and BioKG
# ===========================================================================
def _family(rel):
    r = rel.lower()
    if "::treats::" in r or "::ctd::" in r or "::cpd::" in r or "gnbr::t::compound:disease" in r:
        return "indication / treatment"
    if any(k in r for k in ("::target::", "::cbg::", "dgidb::", "::enzyme::", "::carrier::",
                            "::transporter::")):
        return "drug-target"
    if "gene:disease" in r or "disease:gene" in r:
        return "disease-gene association"
    if "side effect" in r or "::ccse::" in r:
        return "adverse event"
    if "compound:compound" in r:
        return "drug-drug"
    if "gene:gene" in r:
        return "gene-gene"
    if any(k in r for k in ("biological process", "molecular function", "cellular component",
                            "pathway")):
        return "GO annotation / pathway"
    if "anatomy" in r:
        return "expression / anatomy"
    if "compound:gene" in r or "gene:compound" in r:
        return "drug-gene (other)"
    if "symptom" in r:
        return "phenotype"
    return "other"


DRKG_TREATS_APPROVED = {"DRUGBANK::treats::Compound:Disease", "Hetionet::CtD::Compound:Disease"}
DRKG_TREATS_ANY = DRKG_TREATS_APPROVED | {"GNBR::T::Compound:Disease",
                                          "Hetionet::CpD::Compound:Disease"}
DRKG_TARGET = {"DRUGBANK::target::Compound:Gene", "Hetionet::CbG::Compound:Gene"}
DRKG_DRUG_EVIDENCE_GD = {"GNBR::D::Gene:Disease", "GNBR::Te::Gene:Disease"}


def load_drkg(d, MS, DOIDO):
    g = V3.G("DRKG")
    g.graph_id, g.gene_by_entrez = {}, {}
    g.treats_approved, g.treats_any, g.disease_gene_druglike = set(), set(), set()
    rel, n = Counter(), 0
    dis = {}
    with open(f"{d}/drkg/drkg.tsv") as f:
        for line in f:
            h, r, t = line.rstrip("\n").split("\t")
            n += 1
            rel[r] += 1
            for x in (h, t):
                if x.startswith("Disease::"):
                    dis.setdefault(x, x.split("::", 1)[1])
                    g.degree[x] += 1
                elif x.startswith("Compound::DB"):
                    g.drug_by_key.setdefault(x, x.split("::")[1])
                    g.drug_lookup[x.split("::")[1]] = x
                elif x.startswith("Gene::"):
                    g.gene_by_entrez.setdefault(x.split("::")[1], x)
            if r in DRKG_TREATS_ANY and h.startswith("Compound::DB") and t.startswith("Disease::"):
                g.treats_any.add((h, t))
                if r in DRKG_TREATS_APPROVED:
                    g.treats_approved.add((h, t))
            elif (r in DRKG_TARGET or r.startswith("DGIDB::")):
                c, gene = (h, t) if h.startswith("Compound::") else (t, h)
                if c.startswith("Compound::DB") and gene.startswith("Gene::"):
                    g.drug_target.add((c, gene))
            elif ("Gene:Disease" in r or "Disease:Gene" in r):
                gene, x = (h, t) if h.startswith("Gene::") else (t, h)
                if gene.startswith("Gene::") and x.startswith("Disease::"):
                    g.disease_gene.add((x, gene))
                    if r in DRKG_DRUG_EVIDENCE_GD:
                        g.disease_gene_druglike.add((x, gene))
            elif r == "Hetionet::DpS::Disease:Symptom":
                g.disease_pheno[h] += 1
    for key, nid in dis.items():
        nm = MS.name.get(nid.replace("MESH:", "")) if nid.startswith("MESH:") else \
            (DOIDO.terms.get(nid, {}).get("name"))
        g.disease_nodes.append((key, nid, nm or nid))
        g.disease[nid] = key
    g.graph_id = {k: k for k in list(dis) + list(g.drug_by_key) + list(g.gene_by_entrez.values())}
    g.treats = set(g.treats_approved)
    g.n_edges = n
    ents = set()
    with open(f"{d}/drkg/embed/entities.tsv") as f:
        for line in f:
            ents.add(line.split("\t")[0])
    g.n_nodes = len(ents)
    fam = Counter()
    for r_, c in rel.items():
        fam[_family(r_)] += c
    g.composition = {"by_relation": dict(rel), "by_family": dict(fam)}
    src_nodes = sum(1 for _ in open(f"{d}/drkg/entity2src.tsv"))
    g.prov = {}
    g.prov5 = {"node": {"originating_source": round(100 * min(src_nodes, len(ents)) / len(ents), 1),
                        "evidence_type": 0.0, "version": 0.0, "licence": 0.0, "score": 0.0},
               "edge": {"originating_source": 100.0,
                        "originating_source_note": "source database encoded in every relation name",
                        "evidence_type": 100.0,
                        "evidence_type_note": "relation name encodes source and relation type",
                        "version": 0.0, "licence": 0.0, "score": 0.0}}
    g.vocab = "mesh"
    return g


def load_biokg(d, MS, hgnc_uniprot):
    g = V3.G("BioKG")
    g.graph_id, g.gene_by_uniprot = {}, {}
    g.treats_approved, g.treats_any = set(), set()
    dname = {}
    for line in open(f"{d}/biokg/biokg.metadata.disease.tsv"):
        a, b, c = line.rstrip("\n").split("\t")[:3]
        if b == "NAME":
            dname[a] = c
    drugname = {}
    for line in open(f"{d}/biokg/biokg.metadata.drug.tsv"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[1] == "NAME":
            drugname[p[0]] = p[2]
    rel, n, nodes = Counter(), 0, set()
    dis = set(dname)
    for line in open(f"{d}/biokg/biokg.links.tsv"):
        h, r, t = line.rstrip("\n").split("\t")[:3]
        n += 1
        rel[r] += 1
        nodes.update((h, t))
        for x in (h, t):
            if x in dname:
                g.degree[x] += 1
        if r == "DRUG_DISEASE_ASSOCIATION":
            g.treats_any.add((h, t))
            dis.add(t)
        elif r == "DRUG_TARGET":
            g.drug_target.add((h, t))
        elif r == "PROTEIN_DISEASE_ASSOCIATION":
            g.disease_gene.add((t, h))
            dis.add(t)
        if r.startswith("DRUG") or r == "DDI" or r == "DPI":
            if h.startswith("DB"):
                g.drug_by_key.setdefault(h, drugname.get(h, h))
                g.drug_lookup[h] = h
    for x in dis:
        g.disease_nodes.append((x, x, dname.get(x) or MS.name.get(x) or x))
        g.disease[x] = x
    for k, v in drugname.items():
        g.drug_label.setdefault(norm(v), k)
    g.gene_by_uniprot = {u: u for (_, u) in g.disease_gene} | {u: u for (_, u) in g.drug_target}
    g.hgnc_uniprot = hgnc_uniprot
    g.graph_id = {x: x for x in nodes}
    g.n_nodes, g.n_edges = len(nodes), n
    g.treats = set()
    fam = Counter()
    for r_, c in rel.items():
        fam[{"DDI": "drug-drug", "PPI": "gene-gene", "DRUG_TARGET": "drug-target",
             "DPI": "drug-target", "DRUG_ENZYME": "drug-target", "DRUG_TRANSPORTER": "drug-target",
             "DRUG_CARRIER": "drug-target",
             "PROTEIN_DISEASE_ASSOCIATION": "disease-gene association",
             "DRUG_DISEASE_ASSOCIATION": "indication / treatment"}.get(
                 r_, "GO annotation / pathway" if "PATHWAY" in r_ or "COMPLEX" in r_ else "other")] += c
    g.composition = {"by_relation": dict(rel), "by_family": dict(fam)}
    g.prov = {}
    g.prov5 = {"node": {k: 0.0 for k in ("originating_source", "evidence_type", "version",
                                          "licence", "score")},
               "edge": {k: 0.0 for k in ("originating_source", "evidence_type", "version",
                                          "licence", "score")}}
    g.vocab = "mesh"
    g.drug_disease_semantics = "unspecified association (no approved-indication relation)"
    return g


# ===========================================================================
# Mapping into MeSH-keyed graphs, and gene mapping for BioKG
# ===========================================================================
_orig_map_disease = B4.map_disease
_orig_map_gene = B4.map_gene
_orig_anc = B4.disease_ancestor_keys
CTX = {}


def map_disease(g, ent, DI):
    if getattr(g, "vocab", None) != "mesh":
        return _orig_map_disease(g, ent, DI)
    MEQ = CTX["mondo_mesh"]
    mesh, doid = [], []
    for c, dep in ent["ids"]:
        if c.startswith("MONDO") and not dep:
            mesh += sorted(MEQ.get(c.replace("_", ":"), ()))
        if c.startswith("DOID"):
            doid.append(c)
    via_ot = []
    if not mesh:
        for c, _ in ent["ids"]:
            r = DI.by_id.get(B4.ot_form(c))
            if r:
                via_ot += sorted(x.split(":")[1] for x in r["xrefs"] if x.startswith("MESH:"))
                doid += sorted(x for x in r["xrefs"] if x.startswith("DOID:"))
                break
    keyform = (lambda m: f"MESH:{m}") if g.name == "DRKG" else (lambda m: m)
    for m in mesh:
        if keyform(m) in g.disease:
            return B4._row(g, ent, g.disease[keyform(m)], "xref")
    for m in via_ot:
        if keyform(m) in g.disease:
            return B4._row(g, ent, g.disease[keyform(m)], "xref",
                           approximate=False)
    if g.name == "DRKG":
        for c in doid:
            if c in g.disease:
                return B4._row(g, ent, g.disease[c], "panel_id" if (c, False) in ent["ids"] else "xref")
    names = {norm(ent["name"])}
    hits = [k for k, _, nm in g.disease_nodes if nm and norm(nm) in names]
    if hits:
        return B4._row(g, ent, hits[0], "label", n_cand=len(set(hits)))
    if not mesh and not via_ot:
        return B4._row(g, ent, None, "unmapped", "no exact MeSH equivalent for this concept")
    return B4._row(g, ent, None, "unmapped", "concept absent from graph")


def map_gene(g, grec, symbol, hgnc):
    if g.name != "BioKG":
        return _orig_map_gene(g, grec, symbol, hgnc)
    if grec is None:
        return B4._row(g, None, None, "unmapped", "not in reference vocabulary")
    ups = g.hgnc_uniprot.get(grec["id"], [])
    for u in ups:
        if u in g.gene_by_uniprot:
            return B4._row(g, None, u, "xref")
    return B4._row(g, None, None, "unmapped",
                   "absent from graph" if ups else "no UniProt cross-reference")


def disease_ancestor_keys(g, key, MONDO, DOID, which="both"):
    if getattr(g, "vocab", None) != "mesh":
        return _orig_anc(g, key, MONDO, DOID, which)
    MS = CTX["mesh"]
    nid = next(n for k, n, _ in g.disease_nodes if k == key)
    ui = nid.replace("MESH:", "")
    rel = set()
    if nid.startswith("DOID"):
        rel = (DOID.ancestors(nid) if which in ("both", "ancestors") else set()) | \
              (DOID.descendants(nid) if which in ("both", "descendants") else set())
        return {k for k, n, _ in g.disease_nodes if n in rel}
    if which in ("both", "ancestors"):
        rel |= MS.ancestors(ui)
    if which in ("both", "descendants"):
        rel |= MS.descendants(ui)
    form = (lambda u: f"MESH:{u}") if g.name == "DRKG" else (lambda u: u)
    return {g.disease[form(u)] for u in rel if form(u) in g.disease}


B4.map_disease = map_disease
B4.map_gene = map_gene
B4.disease_ancestor_keys = disease_ancestor_keys


# ===========================================================================
# Downstream scoring with per-positive ranks and a permutation test
# ===========================================================================
def score_graph(g, dkeys, positives, pool, seed=SEED, n_tie=B4.N_TIE):
    out = B4_score_graph(g, dkeys, positives, pool, seed, n_tie)
    if out is None:
        return None
    pool = list(pool)
    pos = [d for d in pool if d in positives]
    names = {d: g.drug_by_key.get(d, str(d)) for d in pos}
    genes = set()
    for dk in dkeys:
        genes |= {t for (d, t) in g.disease_gene if d == dk}
    known = {dr for (dr, d) in g.treats if d in dkeys}
    coind = set()
    for dr in known - positives:
        coind |= {d for (x, d) in g.treats if x == dr}
    tgt, ind = {}, {}
    for (dr, t) in g.drug_target:
        tgt.setdefault(dr, set()).add(t)
    for (dr, d) in g.treats:
        ind.setdefault(dr, set()).add(d)
    dks = set(dkeys)
    scores = {"degree": [], "shared_gene": [], "analogue": []}
    for dr in pool:
        ds = ind.get(dr, set()) - dks
        scores["degree"].append(len(ds))
        scores["shared_gene"].append(len(tgt.get(dr, set()) & genes))
        scores["analogue"].append(len(ds & coind))
    is_pos = np.array([d in positives for d in pool])
    n, p = len(pool), int(is_pos.sum())
    rng = np.random.default_rng(seed)
    # null distribution of AP for p positives placed uniformly at random
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        r = np.sort(rng.choice(n, p, replace=False)) + 1
        null[i] = ((np.arange(p) + 1) / r).mean()
    for name, vals in scores.items():
        v = np.asarray(vals, dtype=float)
        pidx = np.flatnonzero(is_pos)
        rk_all = np.empty((n_tie, len(pidx)), dtype=int)
        rr = np.random.default_rng(seed)
        for i in range(n_tie):
            order = np.lexsort((rr.random(n), -v))
            where = np.empty(n, dtype=int)
            where[order] = np.arange(1, n + 1)
            rk_all[i] = where[pidx]
        per = []
        for col_, j in enumerate(pidx):
            d = pool[j]
            rk = rk_all[:, col_]
            per.append({"drug": names[d], "score": float(v[j]),
                        "rank_median": float(np.median(rk)), "rank_min": int(rk.min()),
                        "rank_max": int(rk.max()), "tied_with": int((v == v[j]).sum()),
                        "percentile_median": round(100 * (1 - (np.median(rk) - 1) / n), 1)})
        out[name]["per_positive"] = sorted(per, key=lambda x: x["rank_median"])
        ap = out[name]["AUPRC"]
        out[name]["p_permutation"] = round(float((1 + (null >= ap).sum()) / (N_PERM + 1)), 4)
        out[name]["permutation"] = {"draws": N_PERM, "seed": seed,
                                    "null": "p positives placed uniformly at random among n"}
    return out


B4_score_graph = B4.score_graph
B4.score_graph = score_graph


# ===========================================================================
# PulmoKG without known-drug evidence
# ===========================================================================
def pulmokg_nokd(pk):
    g = copy.copy(pk)
    # v4 code branches on g.name == "PulmoKG" (salt families, ontology lookups,
    # all-stage relations); the variant keeps that name and carries a label.
    g.display = "PulmoKG-noKD"
    g.treats_any = pk.treats_all
    pairs = set()
    with open(NOKD) as f:
        next(f)
        for line in f:
            dis, tgt = line.rstrip("\n").split("\t")[:2]
            # same node restriction PulmoKG's loader applies
            if dis in pk.disease and tgt in pk.target_ids:
                pairs.add((dis, tgt))
    g.disease_gene = pairs
    g.nokd_edges = len(pairs)
    g.original_edges = len(pk.disease_gene)
    return g


# ===========================================================================
# Extension tier
# ===========================================================================
def extension_entities(ext):
    out = []
    for d in ext["diseases"]:
        ids = [(d[k], False) for k in ("mondo", "efo", "orphanet") if d.get(k)]
        out.append({"panel_id": f"PB-X-{d['abbrev']}", "kind": "extension_disease",
                    "name": d["canonical"], "abbrev": d["abbrev"],
                    "canonical_id": d["mondo"], "ids": ids, "has_doid": False,
                    "entry": d})
    return out


def moa_targets():
    import pyarrow.parquet as pq
    rows = pq.read_table(sorted(glob.glob(f"{BASE}/Data_26.06/drug_mechanism_of_action/*.parquet")),
                         columns=["chemblIds", "targets"]).to_pylist()
    out = {}
    for r in rows:
        for c in r["chemblIds"] or []:
            out.setdefault(c, set()).update(r["targets"] or [])
    return out


def run_extension(g, gi, ext, ents, DI, DR, GI, hgnc, MOA, common, MONDO, DOID):
    res = {}
    rows = []
    ctrl = V3.build_matched_controls(DI, {"diseases": [
        {"abbrev": e["abbrev"], "mondo": e["entry"]["mondo"], "efo": e["entry"].get("efo")}
        for e in ents]})
    ens2sym = {k: v["symbol"] for k, v in GI.by_ensembl.items()}
    for e, d in zip(ents, ext["diseases"]):
        r = B4.map_disease(g, e, DI)
        rows.append({"graph": g.name, "kind": "extension_disease", "panel_assertion": e["panel_id"],
                     "canonical_entity": e["name"], "canonical_id": e["canonical_id"], **r})
        out = {"present": r["key"] is not None, "route": r["route"], "reason": r["reason"]}
        tmap = {}
        for i, t in enumerate(d["therapies"], 1):
            drec = DR.by_chembl.get(t["chembl"])
            m = B4.map_drug(g, drec, t["name"])
            tmap[t["chembl"]] = m["key"]
            rows.append({"graph": g.name, "kind": "extension_drug",
                         "panel_assertion": f"{e['panel_id']}-T{i:02d}",
                         "canonical_entity": t["name"], "canonical_id": t["chembl"], **m})
        out["therapies"] = [sum(1 for v in tmap.values() if v is not None), len(tmap)]
        if r["key"] is None:
            out["evaluable"] = False
            res[e["abbrev"]] = out
            continue
        out["evaluable"] = True
        dk = [r["key"]]
        appr = getattr(g, "treats_approved", set())
        anyrel = g.treats_all if g.name == "PulmoKG" else getattr(g, "treats_any", set())
        fam = (lambda x: g.family.get(g.parent.get(x, x), {x})) if hasattr(g, "family") else (lambda x: {x})
        out["approved_relation"] = [sum(1 for k in tmap.values() if k is not None and any(
            (m_, x) in appr for x in dk for m_ in fam(k))), len(tmap)] \
            if g.name != "BioKG" else None
        out["any_relation"] = [sum(1 for k in tmap.values() if k is not None and any(
            (m_, x) in anyrel for x in dk for m_ in fam(k))), len(tmap)]
        # drug-target edges for label-derived therapies with a ChEMBL mechanism target
        dt, n_t = 0, 0
        for c, k in tmap.items():
            syms = {ens2sym.get(x) for x in MOA.get(c, set())} - {None}
            if not syms:
                continue
            n_t += 1
            if k is None:
                continue
            keys = [B4.map_gene(g, GI.resolve(s)[0], s, hgnc)["key"] for s in syms]
            if any(x is not None and (k, x) in g.drug_target for x in keys):
                dt += 1
        out["drug_target"] = [dt, n_t]
        degs, routes = [], Counter()
        for cid in ctrl[e["abbrev"]]["controls"]:
            cr = B4.map_ot_disease(g, cid, DI)
            routes[cr["route"]] += 1
            if cr["key"] is not None:
                degs.append(g.degree.get(cr["key"], 0))
        st = B4.rank_stats(g.degree.get(r["key"], 0), degs)
        st["control_routes"] = dict(routes)
        st["control_values"] = degs
        st["controls_eligible"] = ctrl[e["abbrev"]]["n_eligible"]
        out["D6"] = st
        # downstream (approved semantics where defined, leakage controlled)
        gg = copy.copy(g)
        base = appr if g.name != "BioKG" else g.treats_any
        pos = {k for k in tmap.values() if k is not None}
        dup = set()
        if hasattr(g, "family"):
            for p_ in pos:
                dup |= g.family.get(g.parent.get(p_, p_), {p_})
            dup -= pos
        anc = set()
        for k_ in dk:
            anc |= B4.disease_ancestor_keys(g, k_, MONDO, DOID)
        anc -= set(dk)
        gg.treats = {(x, y) for (x, y) in base
                     if x not in dup and not (x in pos and (y in anc or y in dk))}
        native = [x for x in sorted(g.drug_by_key, key=str) if x not in dup]
        comm = [x for x in sorted({c[gi] for c in common}, key=str) if x not in dup]
        out["downstream"] = {
            "native": score_graph(gg, dk, pos, native) if pos else None,
            "common_universe": score_graph(gg, dk, pos, comm) if pos else None,
            "positives_native": len(pos & set(native)),
            "positives_common": len(pos & set(comm)),
            "native_pool": len(native), "common_pool": len(comm)}
        res[e["abbrev"]] = out
    return res, rows, ctrl


# ===========================================================================
# Main
# ===========================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kg-dir", required=True)
    ap.add_argument("--output-dir", default=f"{BASE}/tempResults")
    a = ap.parse_args()
    os.makedirs(a.output_dir, exist_ok=True)
    output = os.path.join(a.output_dir, os.path.basename(OUT))
    mapping_output = os.path.join(a.output_dir, os.path.basename(MAP_OUT))
    panel = json.load(open(B4.PANEL))
    ext = json.load(open(EXT))
    ents = B4.disease_entities(panel)
    xents = extension_entities(ext)
    DI, DR, GI = DiseaseIndex(), DrugIndex(), GeneIndex()
    hgnc = B4.load_hgnc(f"{a.kg_dir}/hgnc_complete_set.txt")
    hgnc_uniprot = {}
    with open(f"{a.kg_dir}/hgnc_complete_set.txt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("ensembl_gene_id") and r.get("uniprot_ids"):
                hgnc_uniprot[r["ensembl_gene_id"]] = [u for u in r["uniprot_ids"].split("|") if u]
    MONDO = B4.Ontology(f"{a.kg_dir}/mondo.obo", "MONDO:0000001")
    DOIDO = B4.Ontology(f"{a.kg_dir}/doid.obo", "DOID:4")
    MS = MeSH(f"{a.kg_dir}/mesh/d2025.bin", f"{a.kg_dir}/mesh/c2025.bin")
    CTX["mesh"] = MS
    CTX["mondo_mesh"] = mondo_mesh_equivalents(f"{a.kg_dir}/mondo.obo")
    log(f"MeSH 2025: {len(MS.trees):,} descriptors, {len(MS.hm):,} supplementary")

    pk = B4.load_pulmokg(DI)
    graphs = [pk, B4.load_primekg(a.kg_dir, DI), B4.load_hetionet(a.kg_dir, DI),
              load_drkg(a.kg_dir, MS, DOIDO), load_biokg(a.kg_dir, MS, hgnc_uniprot)]
    if os.path.exists(NOKD):
        graphs.insert(1, pulmokg_nokd(pk))
    lab = lambda g_: getattr(g_, "display", g_.name)
    for g in graphs:
        log(f"  {lab(g)}: {g.n_nodes:,} nodes / {g.n_edges:,} edges, "
            f"{len(g.disease_nodes):,} diseases, {len(g.drug_by_key):,} drugs")

    controls = V3.build_matched_controls(DI, panel)
    res, rows_all, keys, sens = {}, [], {}, {}
    for g in graphs:
        log(f"{lab(g)}: dimensions")
        if not hasattr(g, "treats_all"):
            g.treats_all = getattr(g, "treats_any", set())
        r, rows, K, T, Gk = B4.run_graph(g, panel, ents, DI, DR, GI, hgnc, controls)
        if g.name in ("DRKG", "BioKG"):
            r["D2_native"] = classify_mesh(g, MS, DOIDO)
            r["D3"]["relation_semantics"] = {
                "DRKG": "approved = DRUGBANK::treats + Hetionet::CtD; any = + GNBR::T (text-mined) + Hetionet::CpD",
                "BioKG": "no approved-indication relation; any = DRUG_DISEASE_ASSOCIATION"}[g.name]
            if g.name == "BioKG":
                r["D3"]["approved_relation_recall"] = None
        elif lab(g) != "PulmoKG-noKD":
            r["D2_native"] = B4.classify_native(g, DI, MONDO, DOIDO)
        if g.name == "DRKG":
            for ab in B4.panel_diseases(panel):
                k = K[f"PB-D-{ab}"]
                if k:
                    r[f"DRKG_druglike_gene_disease_{ab}"] = sum(
                        1 for (x, _) in g.disease_gene_druglike if x == k)
        res[lab(g)] = r
        if lab(g) != "PulmoKG-noKD":
            rows_all += rows
        keys[lab(g)] = (K, T)
        if lab(g) != "PulmoKG-noKD":
            sens[g.name], _, _, _, _ = B4.run_graph(g, panel, ents, DI, DR, GI, hgnc, controls,
                                                    exclude_label=True)
        m = r["mapping"]
        log(f"  mapping {m['mapped']}/{m['attempts']}; routes {m['routes']}; D1 {r['D1']}")

    # common universe across the five distinct graphs
    by = {lab(g): g for g in graphs}
    common = []
    for chembl, rec in DR.by_chembl.items():
        if chembl not in pk.drug_lookup or not rec["drugbank"]:
            continue
        row = [pk.drug_lookup[chembl]]
        ok = True
        for gname in ("PrimeKG", "Hetionet", "DRKG", "BioKG"):
            k = next((by[gname].drug_lookup[x] for x in sorted(rec["drugbank"])
                      if x in by[gname].drug_lookup), None)
            if k is None:
                ok = False
                break
            row.append(k)
        if ok:
            common.append(tuple(row))
    common3 = []
    for chembl, rec in DR.by_chembl.items():
        if chembl not in pk.drug_lookup or not rec["drugbank"]:
            continue
        pmk = next((by["PrimeKG"].drug_lookup[x] for x in sorted(rec["drugbank"])
                    if x in by["PrimeKG"].drug_lookup), None)
        hek = next((by["Hetionet"].drug_lookup[x] for x in sorted(rec["drugbank"])
                    if x in by["Hetionet"].drug_lookup), None)
        if pmk is not None and hek is not None:
            common3.append((pk.drug_lookup[chembl], pmk, hek))
    log(f"common universe: {len(common)} drugs across five graphs "
        f"({len(common3)} across the original three)")
    col = {"PulmoKG": 0, "PulmoKG-noKD": 0, "PrimeKG": 1, "Hetionet": 2, "DRKG": 3, "BioKG": 4}

    down = {}
    for cfg, uni in (("five_graph_common", common), ("three_graph_common_v4", None)):
        down[cfg] = {}
        for g in graphs:
            if uni is None and lab(g) not in ("PulmoKG", "PulmoKG-noKD", "PrimeKG", "Hetionet"):
                continue
            K, T = keys[lab(g)]
            u = uni if uni is not None else common3
            gi = col[lab(g)] if uni is not None else {"PulmoKG": 0, "PulmoKG-noKD": 0,
                                                      "PrimeKG": 1, "Hetionet": 2}[lab(g)]
            attr = "treats_approved" if g.name != "BioKG" else "treats_any"
            down[cfg][lab(g)] = B4.downstream(g, gi, panel, ents, K, T, u, attr,
                                              random.Random(SEED), leakage_control=True,
                                              MONDO=MONDO, DOID=DOIDO)
            for ab, v in down[cfg][lab(g)].items():
                if v.get("evaluable") and v.get("common_universe"):
                    s = v["common_universe"]["shared_gene"]
                    log(f"  [{cfg}] {lab(g)} {ab}: common mechanistic lift {s['lift']} "
                        f"(p={s['p_permutation']}), {s['positives']} positives")

    MOA = moa_targets()
    extres, xrows = {}, []
    for g in graphs:
        if lab(g) == "PulmoKG-noKD":
            continue
        rr, rows, xctrl = run_extension(g, col[g.name], ext, xents, DI, DR, GI, hgnc, MOA,
                                        common, MONDO, DOIDO)
        extres[g.name] = rr
        xrows += rows
        log(f"  extension {g.name}: " + "; ".join(
            f"{k} {'present' if v['present'] else 'absent'}" for k, v in rr.items()))

    json.dump({"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "seed": SEED,
               "panel_version": panel["version"],
               "ontology_versions": {"MONDO": MONDO.version, "DOID": DOIDO.version,
                                     "MeSH": "2025"},
               "common_drug_universe_five": len(common),
               "common_drug_universe_three": len(common3),
               "matched_controls": controls, "graphs": res,
               "sensitivity_exclude_label_mappings": sens,
               "downstream": down, "extension": extres},
              open(output, "w"), indent=2, default=str)
    cols = ["graph", "kind", "panel_assertion", "canonical_entity", "canonical_id", "graph_id",
            "route", "status", "deprecated_id", "approximate", "label_based", "manual_review",
            "confidence", "reason"]
    with open(mapping_output, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for r in rows_all + xrows:
            w.writerow([r.get(c, "") for c in cols])
    log(f"wrote {output} and {mapping_output} ({len(rows_all) + len(xrows)} rows)")


def classify_mesh(g, MS, DOIDO):
    c = Counter()
    for key, nid, nm in g.disease_nodes:
        if nid.startswith("DOID"):
            v = DOIDO.classify(nid)
            cls = {"disease": "disease", "other_branch": "non_disease_branch",
                   "obsolete": "obsolete", None: None}[v]
        else:
            v = MS.classify(nid.replace("MESH:", ""))
            cls = {"disease": "disease", "other_branch": "non_disease_branch", None: None}[v]
        c[cls or "unresolved"] += 1
    tot = len(g.disease_nodes)
    return {"vocabulary": "MeSH 2025 (disease = tree C or F03; supplementary concepts via "
                          "their mapped headings); DOID for DOID-keyed nodes",
            "disease_entities": tot, "resolved": tot - c["unresolved"],
            "unresolved": c["unresolved"], "disease": c["disease"], "measurement": 0,
            "non_disease_branch": c["non_disease_branch"], "obsolete_identifier": c["obsolete"],
            "entities_with_any_obsolete_component": c["obsolete"],
            "scope_caveat": "MeSH tree C/F03 test: entities outside those trees are "
                            "counted as non-disease, not as measurements"}


if __name__ == "__main__":
    main()
