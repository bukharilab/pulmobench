"""PulmoBench V1.6 re-execution of the V1.5 competency-question code (paths redirected to PulmoBench_V1.6;
query logic unchanged). Original docstring follows.

PulmoBench V1.5 - competency questions (CQs) executed on the five knowledge graphs.

Read-only with respect to the study: graphs are loaded with the same loaders and the same
harmonization layer that produced the published results (pulmobench/benchmark_v4.py and
benchmark_v5.py, imported, not edited). Nothing under tempResults/ or pulmobench/ is written;
every output goes to PulmoBench_V1.5/Experiments/.

Each CQ is answered by a direct query over the graph's loaded edge sets (graph-native Python).
PulmoKG CQs are additionally answered in Cypher against the Neo4j 5.20 store (cq_pulmokg.cypher),
and every graph's CQ-relevant subgraph is exported to Turtle for the SPARQL cross-check
(run_sparql.py). Answers are reconciled with (a) the re-executed benchmark function run_graph and
(b) the stored v1.4 result file tempResults/pulmobench_v5.json.

Answer status vocabulary (never collapsed to zero):
  answered            the graph returns an answer (which may legitimately be an empty set)
  absent              the queried concept is looked for and not found in the graph
  not_in_schema       the graph has no relation/property type that can carry the answer
  not_evaluable       the question depends on a concept that is absent (e.g. PAH genes when PAH is absent)
  not_available       an input outside the graph needed for the answer is missing
  technical_failure   the query failed (recorded with the error)

Usage (project root, project venv):  ./.venv/bin/python PulmoBench_V1.5/Experiments/Equivalent_Graph_Queries_and_Code/run_cqs.py
"""
import csv
import json
import os
import platform
import sys
import time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
V15 = os.path.dirname(os.path.dirname(HERE))
BASE = os.path.dirname(V15)
sys.path.insert(0, f"{BASE}/pulmobench")
os.chdir(f"{BASE}/pulmobench")

import benchmark_v3 as V3  # noqa: E402
import benchmark_v4 as B4  # noqa: E402
import benchmark_v5 as B5  # noqa: E402
from xrefs import DiseaseIndex, DrugIndex, GeneIndex, norm  # noqa: E402

KG = f"{BASE}/external_kgs"
OUT = f"{V15}/supplementary/competency_questions/outputs"
LOGF = f"{V15}/reproducibility/execution_logs/run_cqs.log"
os.makedirs(OUT, exist_ok=True)
os.makedirs(os.path.dirname(LOGF), exist_ok=True)
STORED = json.load(open(f"{BASE}/tempResults/pulmobench_v5.json"))
LOG = open(LOGF, "w")


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    LOG.write(line + "\n")
    LOG.flush()


GRAPHS = ["PulmoKG", "PrimeKG", "Hetionet", "DRKG", "BioKG"]
BROADER_PH = {"MONDO_0005149", "MONDO:0005149", "DOID:6432", "D006976", "MESH:D006976",
              "Disease::MESH:D006976", "EFO_0000666"}
BROADER_PH_LABELS = {"pulmonary hypertension", "hypertension, pulmonary", "hypertension pulmonary"}

t0 = time.time()
log(f"python {platform.python_version()} on {platform.platform()}")
panel = json.load(open(B4.PANEL))
ents = B4.disease_entities(panel)
DI, DR, GI = DiseaseIndex(), DrugIndex(), GeneIndex()
hgnc = B4.load_hgnc(f"{KG}/hgnc_complete_set.txt")
hgnc_uniprot, SYMBOL = {}, {}
with open(f"{KG}/hgnc_complete_set.txt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r.get("ensembl_gene_id") and r.get("uniprot_ids"):
            hgnc_uniprot[r["ensembl_gene_id"]] = [u for u in r["uniprot_ids"].split("|") if u]
        for ident in [r.get("entrez_id"), r.get("ensembl_gene_id")] + (r.get("uniprot_ids") or "").split("|"):
            if ident:
                SYMBOL.setdefault(ident, r["symbol"])
MONDO = B4.Ontology(f"{KG}/mondo.obo", "MONDO:0000001")
DOIDO = B4.Ontology(f"{KG}/doid.obo", "DOID:4")
MS = B5.MeSH(f"{KG}/mesh/d2025.bin", f"{KG}/mesh/c2025.bin")
B5.CTX["mesh"] = MS
B5.CTX["mondo_mesh"] = B5.mondo_mesh_equivalents(f"{KG}/mondo.obo")
log(f"ontologies: MONDO {MONDO.version}, DOID {DOIDO.version}, MeSH 2025")

pk = B4.load_pulmokg(DI)
graphs = {"PulmoKG": pk, "PrimeKG": B4.load_primekg(KG, DI), "Hetionet": B4.load_hetionet(KG, DI),
          "DRKG": B5.load_drkg(KG, MS, DOIDO), "BioKG": B5.load_biokg(KG, MS, hgnc_uniprot)}
nokd = B5.pulmokg_nokd(pk)
for n, g in graphs.items():
    if not hasattr(g, "treats_all"):
        g.treats_all = getattr(g, "treats_any", set())
    log(f"loaded {n}: {g.n_nodes:,} nodes / {g.n_edges:,} edges")
controls = V3.build_matched_controls(DI, panel)

approved = [t for t in panel["therapies"] if t["indication_status"] == "approved"]
investig = [t for t in panel["therapies"] if t["indication_status"] != "approved"]
subtypes = [e for e in ents if e["kind"] == "disease_subtype"]
gene_assertions = panel["disease_genes"]

cq_rows, recon_rows, path_rows, expl_rows, prov_rows, export = [], [], [], [], [], {}


def add(cq, g, scope, answer, status, detail="", n=None, d=None):
    cq_rows.append({"cq_id": cq, "graph": g, "scope": scope, "status": status,
                    "answer": answer if isinstance(answer, str) else json.dumps(answer),
                    "numerator": "" if n is None else n, "denominator": "" if d is None else d,
                    "detail": detail})


def recon(cq, g, item, direct, rerun, stored, note=""):
    ok = (direct == rerun) and (stored is None or direct == stored)
    recon_rows.append({"cq_id": cq, "graph": g, "item": item, "direct_query": json.dumps(direct),
                       "rerun_benchmark": json.dumps(rerun),
                       "stored_v1_4": "" if stored is None else json.dumps(stored),
                       "agreement": "match" if ok else "MISMATCH", "note": note})
    if not ok:
        log(f"  MISMATCH {cq} {g} {item}: direct={direct} rerun={rerun} stored={stored}")


for gname, g in graphs.items():
    log(f"== {gname}")
    r, rows, K, T, Gk = B4.run_graph(g, panel, ents, DI, DR, GI, hgnc, controls)
    if gname in ("DRKG", "BioKG"):
        r["D2_native"] = B5.classify_mesh(g, MS, DOIDO)
    else:
        r["D2_native"] = B4.classify_native(g, DI, MONDO, DOIDO)
    S = STORED["graphs"][gname]
    sym_of = {v: k for k, v in Gk.items() if v is not None}
    tgt_of = defaultdict(set)
    for (dd, tt) in g.drug_target:
        tgt_of[dd].add(tt)
    genes_of = defaultdict(set)
    for (x, y) in g.disease_gene:
        genes_of[x].add(y)
    label = {}
    for (k, gid, lab) in g.disease_nodes:
        label[k] = lab

    def dkeys(ab):
        return [K[e["panel_id"]] for e in ents if e["abbrev"] == ab and K[e["panel_id"]] is not None]

    inv_lookup = {v: k for k, v in g.gene_lookup.items()}

    def gene_name(key):
        if key in sym_of:
            return sym_of[key]
        raw = key[1] if isinstance(key, tuple) else (str(key).split("::")[-1] if "::" in str(key) else key)
        raw = str(g.graph_id.get(key, raw)).split(":")[-1] if gname == "PrimeKG" else str(raw)
        return SYMBOL.get(raw) or inv_lookup.get(key) or str(key)

    # ---------------- D1 ----------------
    for ab in ("PAH", "IPF"):
        k = K[f"PB-D-{ab}"]
        add("CQ-D1-1", gname, ab, "present" if k is not None else "absent",
            "answered" if k is not None else "absent", detail=f"graph node {k}" if k is not None else "no node for the panel concept")
        recon("CQ-D1-1", gname, f"{ab}_present", k is not None, r["D1"][f"{ab}_present"], S["D1"][f"{ab}_present"])
    found = [e["name"] for e in subtypes if K[e["panel_id"]] is not None]
    add("CQ-D1-2", gname, "PAH", found, "answered", n=len(found), d=len(subtypes),
        detail="missing: " + "; ".join(e["name"] for e in subtypes if K[e["panel_id"]] is None))
    recon("CQ-D1-2", gname, "subtypes", [len(found), len(subtypes)], r["D1"]["PAH_subtypes"], S["D1"]["PAH_subtypes"])
    th = [t["drug"] for t in panel["therapies"] if T[t["drug"]] is not None]
    gn = [x["gene"] for x in gene_assertions if Gk.get(x["gene"]) is not None]
    add("CQ-D1-3", gname, "PAH+IPF", {"therapies": th, "genes": gn}, "answered",
        n=len(th) + len(gn), d=len(panel["therapies"]) + len(gene_assertions),
        detail="therapies missing: " + ", ".join(t["drug"] for t in panel["therapies"] if T[t["drug"]] is None)
        + " | genes missing: " + ", ".join(x["gene"] for x in gene_assertions if Gk.get(x["gene"]) is None))
    recon("CQ-D1-3", gname, "therapies", [len(th), len(panel["therapies"])], r["D1"]["therapies"], S["D1"]["therapies"])
    recon("CQ-D1-3", gname, "genes", [len(gn), len(gene_assertions)], r["D1"]["genes"], S["D1"]["genes"])

    # ---------------- D2 ----------------
    n2 = r["D2_native"]
    classifiable = n2["disease"] + n2["measurement"] + n2["non_disease_branch"]
    add("CQ-D2-1", gname, "disease layer", round(n2["disease"] / classifiable, 4), "answered",
        n=n2["disease"], d=classifiable, detail=f"unresolved entities (status unknown): {n2['unresolved']}; vocabulary: {n2['vocabulary']}")
    sd = S["D2_native"]
    recon("CQ-D2-1", gname, "disease/classifiable", [n2["disease"], classifiable],
          [n2["disease"], classifiable], [sd["disease"], sd["disease"] + sd["measurement"] + sd["non_disease_branch"]])
    broader = sorted({lab for (k, gid, lab) in g.disease_nodes
                      if str(gid) in BROADER_PH or str(k) in BROADER_PH or norm(lab) in BROADER_PH_LABELS})
    k = K["PB-D-PAH"]
    if k is not None:
        ans = "specific PAH concept present" + (f"; broader concept also present ({'; '.join(broader)})" if broader else "")
        st = "answered"
    elif broader:
        ans, st = f"PAH absent; only the broader concept is present ({'; '.join(broader)})", "absent"
    else:
        ans, st = "neither PAH nor a broader pulmonary-hypertension concept is present", "absent"
    add("CQ-D2-2", gname, "PAH", ans, st)

    # ---------------- D3 ----------------
    rel_ok = gname != "BioKG"
    rel = g.treats_approved if rel_ok else set()
    hits = []
    for t in approved:
        dr, dk = T[t["drug"]], dkeys(t["disease"])
        if not rel_ok:
            st = "not_in_schema"
        elif dr is None:
            st = "absent"
        elif not dk:
            st = "not_evaluable"
        else:
            st = "answered"
        linked = st == "answered" and any((dr, x) in rel for x in dk)
        hits.append(linked)
        add("CQ-D3-1", gname, f"{t['drug']}->{t['disease']}",
            ("linked" if linked else "not linked") if st == "answered" else st, st)
    if rel_ok:
        recon("CQ-D3-1", gname, "approved_relation_recall", [sum(hits), len(approved)],
              r["D3"]["approved_relation_recall"], S["D3"]["approved_relation_recall"],
              note="drug or disease absent is counted as not linked in the stored measure")
    for ab in ("PAH", "IPF"):
        dk = dkeys(ab)
        if not rel_ok:
            add("CQ-D3-2", gname, ab, "approved-indication relation not in schema", "not_in_schema"); continue
        if not dk:
            add("CQ-D3-2", gname, ab, "disease concept absent", "not_evaluable"); continue
        drugs = sorted({d for (d, x) in rel if x in dk})
        panel_keys = {T[t["drug"]]: t["drug"] for t in approved if t["disease"] == ab and T[t["drug"]] is not None}
        in_panel = sorted(panel_keys[d] for d in drugs if d in panel_keys)
        extra = sorted(str(g.drug_by_key.get(d, d)) for d in drugs if d not in panel_keys)
        add("CQ-D3-2", gname, ab, {"panel_therapies": in_panel, "other_drugs": extra}, "answered",
            n=len(in_panel), d=len(drugs), detail=f"{len(drugs)} drugs with an approved relation; {len(extra)} not in the panel (candidates for review, not errors)")

    # ---------------- D4 ----------------
    dt_hits, chain = [], []
    via_keys = {}
    for t in panel["therapies"]:
        dr = T[t["drug"]]
        if not t["targets"]:
            add("CQ-D4-1", gname, t["drug"], "no target recorded in the panel", "not_available"); continue
        if dr is None:
            add("CQ-D4-1", gname, t["drug"], "absent", "absent"); continue
        rec_t = [Gk[s] for s in t["targets"] if Gk.get(s) is not None]
        linked = sorted(gene_name(x) for x in rec_t if x in tgt_of[dr])
        add("CQ-D4-1", gname, t["drug"], linked, "answered", n=len(linked), d=len(t["targets"]),
            detail=f"panel targets: {', '.join(t['targets'])}; graph lists {len(tgt_of[dr])} targets for this drug")
        if linked:
            dt_hits.append(t["drug"])
    recon("CQ-D4-1", gname, "drug_target", [len(dt_hits), sum(1 for t in panel["therapies"] if t["targets"])],
          r["D4"]["drug_target"], S["D4"]["drug_target"])
    for t in panel["therapies"]:
        dr, dk = T[t["drug"]], dkeys(t["disease"])
        if dr is None:
            add("CQ-D4-2", gname, f"{t['drug']}->{t['disease']}", "drug absent", "absent"); continue
        if not dk:
            add("CQ-D4-2", gname, f"{t['drug']}->{t['disease']}", "disease concept absent", "not_evaluable"); continue
        dgenes = set().union(*[genes_of[x] for x in dk])
        via = sorted(tgt_of[dr] & dgenes, key=str)
        rec_t = {Gk[s] for s in t["targets"] if Gk.get(s) is not None}
        nokd_genes = set().union(*[{y for (x, y) in nokd.disease_gene if x == kk} for kk in dk]) if gname == "PulmoKG" else None
        for v in via:
            path_rows.append({"graph": gname, "drug": t["drug"], "disease": t["disease"],
                              "status": t["indication_status"], "via_gene": gene_name(v),
                              "via_panel_target": v in rec_t,
                              "survives_without_known_drug_evidence": "" if nokd_genes is None else v in nokd_genes})
        via_keys[t["drug"]] = via
        add("CQ-D4-2", gname, f"{t['drug']}->{t['disease']}", [gene_name(v) for v in via], "answered",
            n=len(via), detail=f"{sum(1 for v in via if v in rec_t)} through a panel-recorded target")
        if t["targets"] and any(v in rec_t for v in via):
            chain.append(t["drug"])
    recon("CQ-D4-2", gname, "evidence_chain (panel targets)", [len(chain), sum(1 for t in panel["therapies"] if t["targets"])],
          r["D4"]["evidence_chain"], S["D4"]["evidence_chain"])
    for ab in ("PAH", "IPF"):
        dk = dkeys(ab)
        gl = [x["gene"] for x in gene_assertions if x["disease"] == ab]
        if not dk:
            add("CQ-D4-3", gname, ab, "disease concept absent", "not_evaluable", d=len(gl))
            recon("CQ-D4-3", gname, f"{ab}_genes", "n/e", "n/e" if not r["D4"]["disease_gene"][ab]["evaluable"] else "e",
                  "n/e" if not S["D4"]["disease_gene"][ab]["evaluable"] else "e")
            continue
        got = [s for s in gl if Gk.get(s) is not None and any((k_, Gk[s]) in g.disease_gene for k_ in dk)]
        add("CQ-D4-3", gname, ab, got, "answered", n=len(got), d=len(gl), detail="missing: " + ", ".join(sorted(set(gl) - set(got))))
        recon("CQ-D4-3", gname, f"{ab}_genes", [len(got), len(gl)],
              [r["D4"]["disease_gene"][ab]["hit"], r["D4"]["disease_gene"][ab]["n"]],
              [S["D4"]["disease_gene"][ab]["hit"], S["D4"]["disease_gene"][ab]["n"]])

    # ---------------- D6 ----------------
    for ab in ("PAH", "IPF"):
        k = K[f"PB-D-{ab}"]
        d6 = r["D6"][ab]
        if k is None:
            add("CQ-D6-1", gname, ab, "disease concept absent", "not_evaluable")
            add("CQ-D6-2", gname, ab, "disease concept absent", "not_evaluable"); continue
        if not d6.get("evaluable"):
            add("CQ-D6-1", gname, ab, d6.get("reason"), "not_evaluable")
            add("CQ-D6-2", gname, ab, d6.get("reason"), "not_evaluable"); continue
        add("CQ-D6-1", gname, ab, {"percentile": d6["percentile"], "p": d6["p_two_sided_rank"]}, "answered",
            detail=f"degree {d6['focal']:g} vs control median {d6['control_median']:g} (n={d6['control_n']})")
        recon("CQ-D6-1", gname, f"{ab}_D6", [d6["percentile"], d6["p_two_sided_rank"]], [d6["percentile"], d6["p_two_sided_rank"]],
              [S["D6"][ab]["percentile"], S["D6"][ab]["p_two_sided_rank"]])
        gdeg = Counter(x for (x, _) in g.disease_gene)
        cvals = []
        for cid in controls[ab]["controls"]:
            mr = B4.map_ot_disease(g, cid, DI)
            if mr["key"] is not None:
                cvals.append(gdeg.get(mr["key"], 0))
        st2 = B4.rank_stats(gdeg.get(k, 0), cvals)
        if st2.get("evaluable"):
            add("CQ-D6-2", gname, ab, {"percentile": st2["percentile"], "p": st2["p_two_sided_rank"]}, "answered",
                detail=f"gene associations {st2['focal']:g} vs control median {st2['control_median']:g} (n={st2['control_n']}); NEW in V1.5")
        else:
            add("CQ-D6-2", gname, ab, st2.get("reason"), "not_evaluable")

    # ---------------- D5 (provenance of treatment and path edges) ----------------
    export[gname] = {"K": K, "T": T, "Gk": Gk}
    # raw lookups are done after all graphs, from the raw files (see below)
    g._cq = {"K": K, "T": T, "Gk": Gk, "dkeys": {ab: dkeys(ab) for ab in ("PAH", "IPF")},
             "tgt_of": tgt_of, "genes_of": genes_of, "label": label, "sym_of": sym_of, "via": via_keys}

# ---------------- D5: edge-level provenance lookups in the raw data ----------------
log("== D5 provenance lookups")
needed = {n: {"treat": set(), "path": set()} for n in GRAPHS}
for gname, g in graphs.items():
    c = g._cq
    for t in approved:
        dr = c["T"][t["drug"]]
        for x in c["dkeys"][t["disease"]]:
            if dr is not None and gname != "BioKG" and (dr, x) in g.treats_approved:
                needed[gname]["treat"].add((dr, x))
for gname, g in graphs.items():
    c = g._cq
    for t in panel["therapies"]:
        dr = c["T"][t["drug"]]
        dk = c["dkeys"][t["disease"]]
        if dr is None or not dk:
            continue
        dgenes = set().union(*[c["genes_of"][x] for x in dk])
        for v in c["tgt_of"][dr] & dgenes:
            needed[gname]["path"].add(("dt", dr, v))
            for x in dk:
                if v in c["genes_of"][x]:
                    needed[gname]["path"].add(("dg", x, v))

prov = {n: {} for n in GRAPHS}
# Hetionet: every edge carries data.source / data.sources
h = json.load(open(f"{KG}/hetionet.json"))
want = {}
for (a, b) in needed["Hetionet"]["treat"]:
    want[(tuple(a), tuple(b), "treats")] = ("treat", a, b)
for tag, a, b in needed["Hetionet"]["path"]:
    if tag == "dt":
        want[(tuple(a), tuple(b), "binds")] = ("dt", a, b)
    else:
        want[(tuple(a), tuple(b), "associates")] = ("dg", a, b)
for e in h["edges"]:
    key = (tuple(e["source_id"]), tuple(e["target_id"]), e["kind"])
    if key in want:
        d = e.get("data", {})
        src = d.get("source") or d.get("sources")
        prov["Hetionet"][want[key]] = src if isinstance(src, str) else ";".join(src or [])
del h
# DRKG: the source database is encoded in the relation name
want = defaultdict(list)
for (a, b) in needed["DRKG"]["treat"]:
    want[(a, b)].append(("treat", a, b))
for tag, a, b in needed["DRKG"]["path"]:
    want[(a, b)].append((tag, a, b))
    want[(b, a)].append((tag, a, b))
with open(f"{KG}/drkg/drkg.tsv") as f:
    for line in f:
        hh, rr, tt = line.rstrip("\n").split("\t")
        for k_ in want.get((hh, tt), []):
            prov["DRKG"].setdefault(k_, set()).add(rr.split("::")[0])
prov["DRKG"] = {k: ";".join(sorted(v)) for k, v in prov["DRKG"].items()}
# PulmoKG: query the relationship properties in Neo4j (no source/licence property exists)
from neo4j import GraphDatabase  # noqa: E402
with GraphDatabase.driver(V3.NEO4J_URI, auth=V3.NEO4J_AUTH) as drv:
    props = drv.execute_query("CALL db.schema.relTypeProperties() YIELD relType, propertyName "
                              "RETURN relType, collect(propertyName) AS p")[0]
    pk_props = {r["relType"].strip(":`"): r["p"] for r in props}
    neo_version = drv.execute_query("CALL dbms.components() YIELD versions RETURN versions[0] AS v")[0][0]["v"]
SOURCE_FIELDS = {"source", "sources", "provenance", "license", "licence", "datasource", "datasourceId"}
pk_has_source = {k: bool(SOURCE_FIELDS & set(v or [])) for k, v in pk_props.items()}
log(f"PulmoKG relationship properties: {pk_props}")

for gname, g in graphs.items():
    for (a, b) in sorted(needed[gname]["treat"], key=str):
        if gname == "Hetionet" or gname == "DRKG":
            src = prov[gname].get(("treat", a, b))
            st = "answered" if src else "technical_failure"
        elif gname == "PulmoKG":
            src = None if not pk_has_source.get("TREATS_APPROVED") else "?"
            st = "answered"
        else:  # PrimeKG edge file: relation, display_relation, x_index, y_index only
            src, st = None, "answered"
        prov_rows.append({"graph": gname, "edge_kind": "approved treatment", "head": str(a), "tail": str(b),
                          "recorded_source": src or "", "has_source": bool(src), "status": st})
    for (tag, a, b) in sorted(needed[gname]["path"], key=str):
        src = prov[gname].get((tag, a, b)) if gname in ("Hetionet", "DRKG") else None
        prov_rows.append({"graph": gname, "edge_kind": "drug-target" if tag == "dt" else "gene-disease",
                          "head": str(a), "tail": str(b), "recorded_source": src or "", "has_source": bool(src),
                          "status": "answered" if (src or gname not in ("Hetionet", "DRKG")) else "technical_failure"})
for gname in GRAPHS:
    tr = [p for p in prov_rows if p["graph"] == gname and p["edge_kind"] == "approved treatment"]
    pa = [p for p in prov_rows if p["graph"] == gname and p["edge_kind"] != "approved treatment"]
    if gname == "BioKG":
        add("CQ-D5-1", gname, "approved treatment edges", "approved-indication relation not in schema", "not_in_schema")
    elif not tr:
        add("CQ-D5-1", gname, "approved treatment edges", "no approved treatment edge for a panel therapy", "answered", n=0, d=0)
    else:
        add("CQ-D5-1", gname, "approved treatment edges", sorted({p["recorded_source"] for p in tr if p["has_source"]}),
            "answered", n=sum(p["has_source"] for p in tr), d=len(tr))
    if not pa:
        add("CQ-D5-2", gname, "explanation-path edges", "no mechanistic path for any panel therapy", "answered", n=0, d=0)
    else:
        add("CQ-D5-2", gname, "explanation-path edges", sorted({p["recorded_source"] for p in pa if p["has_source"]}),
            "answered", n=sum(p["has_source"] for p in pa), d=len(pa))

# ---------------- Explanation evaluation (per graph x therapy) ----------------
for gname, g in graphs.items():
    c = g._cq
    for t in panel["therapies"]:
        dr, dk = c["T"][t["drug"]], c["dkeys"][t["disease"]]
        rows = [p for p in path_rows if p["graph"] == gname and p["drug"] == t["drug"]]
        if dr is None:
            av = "absent"
        elif not dk:
            av = "not_evaluable"
        else:
            av = "yes" if rows else "no"
        tre = (dr is not None and bool(dk) and gname != "BioKG" and any((dr, x) in g.treats_approved for x in dk))
        edges = []
        for v in c["via"].get(t["drug"], []):
            edges.append(("dt", dr, v))
            edges += [("dg", x, v) for x in dk if v in c["genes_of"][x]]
        n_src = sum(1 for e_ in edges if prov[gname].get(e_)) if gname in ("Hetionet", "DRKG") else 0
        expl_rows.append({
            "graph": gname, "drug": t["drug"], "disease": t["disease"], "indication_status": t["indication_status"],
            "treatment_assertion": ("n/a (not in schema)" if gname == "BioKG" else "absent" if dr is None
                                    else "n/e" if not dk else "yes" if tre else "no"),
            "mechanistic_path_available": av,
            "n_paths": len(rows) if av in ("yes", "no") else "",
            "path_via_panel_target": ("yes" if any(r_["via_panel_target"] for r_ in rows) else "no") if av in ("yes", "no") else av,
            "paths_survive_without_known_drug_evidence": (
                (sum(1 for r_ in rows if r_["survives_without_known_drug_evidence"] is True)) if gname == "PulmoKG" and av in ("yes", "no")
                else "not separable"),
            "path_edges_with_recorded_source": "" if not edges else f"{n_src}/{len(edges)}",
        })

# ---------------- Export CQ-relevant subgraphs for SPARQL ----------------
os.makedirs(f"{V15}/supplementary/sparql_queries/export", exist_ok=True)
for gname, g in graphs.items():
    c = g._cq
    ids = {}

    def iri(kind, key):
        s = f"{kind}/{key}"
        ids.setdefault(s, len(ids))
        return f"<urn:pulmobench:{gname}:{kind}:{ids[s]}>"
    lines = ["@prefix pb: <urn:pulmobench:vocab:> .", "@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> ."]
    pdis = {}
    for e in ents:
        k = c["K"][e["panel_id"]]
        if k is not None:
            pdis.setdefault(k, []).append(e)
            lines.append(f"{iri('disease', k)} a pb:Disease ; pb:panelId \"{e['panel_id']}\" ; pb:abbrev \"{e['abbrev']}\" ; rdfs:label {json.dumps(str(c['label'].get(k, e['name'])))} .")
    pdrugs = {}
    for tt in panel["therapies"]:
        k = c["T"][tt["drug"]]
        if k is not None:
            pdrugs[k] = tt
            lines.append(f"{iri('drug', k)} a pb:Drug ; pb:panelId \"{tt['id']}\" ; pb:panelDisease \"{tt['disease']}\" ; pb:indicationStatus \"{tt['indication_status']}\" ; rdfs:label {json.dumps(tt['drug'])} .")
            for s in tt["targets"]:
                if c["Gk"].get(s) is not None:
                    lines.append(f"{iri('drug', k)} pb:panelTarget {iri('gene', c['Gk'][s])} .")
    for gg in gene_assertions:
        if c["Gk"].get(gg["gene"]) is not None:
            lines.append(f"{iri('gene', c['Gk'][gg['gene']])} pb:panelGeneFor \"{gg['disease']}\" ; rdfs:label {json.dumps(gg['gene'])} .")
    allg = set()
    for k in pdis:
        for y in c["genes_of"][k]:
            allg.add(y)
            lines.append(f"{iri('gene', y)} pb:associatedWith {iri('disease', k)} .")
    for d in pdrugs:
        for y in c["tgt_of"][d]:
            allg.add(y)
            lines.append(f"{iri('drug', d)} pb:targets {iri('gene', y)} .")
    if gname != "BioKG":
        for (d, x) in g.treats_approved:
            if d in pdrugs and x in pdis:
                lines.append(f"{iri('drug', d)} pb:approvedTreatmentFor {iri('disease', x)} .")
    for y in allg:
        lines.append(f"{iri('gene', y)} a pb:Gene ; rdfs:label {json.dumps(str(c['sym_of'].get(y) or y))} .")
    with open(f"{V15}/supplementary/sparql_queries/export/{gname}_cq_subgraph.ttl", "w") as f:
        f.write("\n".join(lines) + "\n")
    log(f"exported {gname}: {len(lines)} Turtle lines")

# ---------------- write outputs ----------------
def wcsv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

wcsv(f"{OUT}/cq_answers.csv", cq_rows)
wcsv(f"{OUT}/cq_reconciliation.csv", recon_rows)
wcsv(f"{OUT}/explanation_paths.csv", path_rows)
wcsv(f"{OUT}/explanation_evaluation.csv", expl_rows)
wcsv(f"{OUT}/provenance_lookups.csv", prov_rows)
json.dump({"run_date": time.strftime("%Y-%m-%d %H:%M:%S"), "python": platform.python_version(),
           "neo4j": neo_version, "pulmokg_relationship_properties": pk_props,
           "graphs": {n: {"nodes": g.n_nodes, "edges": g.n_edges} for n, g in graphs.items()},
           "pulmokg_nokd_gene_disease_edges": len(nokd.disease_gene),
           "mismatches": sum(1 for r_ in recon_rows if r_["agreement"] != "match"),
           "seconds": round(time.time() - t0, 1)},
          open(f"{OUT}/run_metadata.json", "w"), indent=1)
log(f"done in {time.time() - t0:.0f}s; {len(cq_rows)} CQ answers; "
    f"{sum(1 for r_ in recon_rows if r_['agreement'] != 'match')} reconciliation mismatches")
