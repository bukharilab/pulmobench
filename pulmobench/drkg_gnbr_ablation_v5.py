"""
PulmoBench v5 -- DRKG relation ablation (advisor review, item B4).
Added 2026-12-07.

DRKG has no per-source scores, so known-drug evidence cannot be removed by
recomputation as in PulmoKG. Its gene--disease layer does, however, contain two
relation types extracted from text about drugs: GNBR::D ("drug targets") and
GNBR::Te ("possible therapeutic effect"). This script removes those two
relation types (a gene--disease pair is kept if any other relation links it)
and re-runs, for one panel disease (--disease, default IPF), (1) the panel
paths of its therapies and
(2) the mechanistic (shared-gene) scorer in DRKG's own drug pool, with the same
mapping, leakage control and tie handling as benchmark_v5.py.

    python pulmobench/drkg_gnbr_ablation_v5.py --kg-dir external_kgs
"""
import argparse
import copy
import csv
import json
import os
import random
import sys
from collections import defaultdict

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(BASE, "pulmobench"))
import benchmark_v4 as B4                                   # noqa: E402
import benchmark_v5 as B5                                   # noqa: E402
from xrefs import DiseaseIndex, DrugIndex, GeneIndex        # noqa: E402

DROP = {"GNBR::D::Gene:Disease", "GNBR::Te::Gene:Disease"}
RES = os.path.join(BASE, "results")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kg-dir", required=True)
    ap.add_argument("--disease", default="IPF",
                    help="panel disease abbreviation (DRKG has a node for IPF, not PAH)")
    ap.add_argument("--output", default=f"{RES}/new_computations/drkg_gnbr_ablation.json")
    a = ap.parse_args()
    ab = a.disease
    panel = json.load(open(B4.PANEL))
    ents = B4.disease_entities(panel)
    DI, DR, GI = DiseaseIndex(), DrugIndex(), GeneIndex()
    hgnc = B4.load_hgnc(f"{a.kg_dir}/hgnc_complete_set.txt")
    MONDO = B4.Ontology(f"{a.kg_dir}/mondo.obo", "MONDO:0000001")
    DOIDO = B4.Ontology(f"{a.kg_dir}/doid.obo", "DOID:4")
    MS = B5.MeSH(f"{a.kg_dir}/mesh/d2025.bin", f"{a.kg_dir}/mesh/c2025.bin")
    B5.CTX["mesh"] = MS
    B5.CTX["mondo_mesh"] = B5.mondo_mesh_equivalents(f"{a.kg_dir}/mondo.obo")
    g = B5.load_drkg(a.kg_dir, MS, DOIDO)
    g.treats_all = getattr(g, "treats_any", set())
    controls = B5.V3.build_matched_controls(DI, panel)
    r, rows, K, T, Gk = B4.run_graph(g, panel, ents, DI, DR, GI, hgnc, controls)

    # relation types behind every gene--disease pair
    rels = defaultdict(set)
    with open(f"{a.kg_dir}/drkg/drkg.tsv") as f:
        for line in f:
            h, rr, t = line.rstrip("\n").split("\t")
            if "Gene:Disease" in rr or "Disease:Gene" in rr:
                gene, x = (h, t) if h.startswith("Gene::") else (t, h)
                if gene.startswith("Gene::") and x.startswith("Disease::"):
                    rels[(x, gene)].add(rr)
    kept = {p for p in g.disease_gene if rels.get(p, set()) - DROP}
    ga = copy.copy(g)
    ga.disease_gene = kept

    # recorded targets mapped into DRKG
    tgt_map = {}
    with open(f"{RES}/released/pulmobench_mapping_v5.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["graph"] == "DRKG" and row["status"] == "mapped" and row["kind"] in ("therapy_target", "gene"):
                tgt_map[row["canonical_entity"]] = row["graph_id"]

    dk = [K[e["panel_id"]] for e in ents if e["abbrev"] == ab and K[e["panel_id"]] is not None]
    out = {"dropped_relations": sorted(DROP), f"{ab.lower()}_nodes": dk}
    for lab, gg in (("original", g), ("without_GNBR_D_Te", ga)):
        genes = {t for (d, t) in gg.disease_gene if d in dk}
        tg = defaultdict(set)
        for (dr, t) in gg.drug_target:
            tg[dr].add(t)
        paths = {}
        for t in panel["therapies"]:
            if t["disease"] != ab or T.get(t["drug"]) is None:
                continue
            via = sorted(tg[T[t["drug"]]] & genes)
            rec = {tgt_map[s] for s in t["targets"] if s in tgt_map}
            paths[t["drug"]] = {"paths": len(via), "through_recorded_target": len([v for v in via if v in rec]),
                                "genes": via}
        down = B4.downstream(gg, 3, panel, ents, K, T, [], "treats_approved",
                             random.Random(B5.SEED), leakage_control=True, MONDO=MONDO, DOID=DOIDO)
        nat = down[ab]["native"]["shared_gene"]
        out[lab] = {f"{ab.lower()}_gene_disease_pairs": len(genes),
                    "graph_gene_disease_pairs": len(gg.disease_gene),
                    "paths": paths,
                    "mechanistic_native": {k: nat[k] for k in ("pool", "positives", "AUPRC", "lift", "lift_sd", "p_permutation")}}
        print(lab, json.dumps(out[lab], default=str)[:600], flush=True)
    json.dump(out, open(a.output, "w"), indent=2, default=str)


if __name__ == "__main__":
    main()
