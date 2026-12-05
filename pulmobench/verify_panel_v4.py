"""
PulmoBench v4 -- programmatic re-verification of every reference-panel assertion.

v3 verified the disease identifiers it changed. v4 re-checks all 49 assertions
rather than assuming earlier values are correct:

    disease and subtype identifiers   EBI OLS4: label, obsolescence, replacement
    ontology-drift findings           OLS4 records for each claimed absence,
                                      deprecation or obsolete cross-reference
    therapies                         ChEMBL identifier (Open Targets 26.06
                                      molecule index); FDA label indication text
                                      (openFDA drug-label API); ChEMBL mechanism
                                      targets (Open Targets 26.06 MoA dataset)
    genes and therapy targets         approved symbol and Ensembl identifier
                                      (Open Targets 26.06 target index)

The checks are evidence for a reviewer, not a substitute for one. A label check
that does not find indication text is reported as "not confirmed", never as
"not approved": openFDA covers US labels only and label wording varies.

    ./.venv/bin/python pulmobench/verify_panel_v4.py
"""
import glob
import json
import os
import sys
import time
import urllib.parse

import pyarrow.parquet as pq
import requests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xrefs import DrugIndex, GeneIndex

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PANEL = f"{BASE}/pulmobench/panel_v1.1.json"
OUT = f"{BASE}/tempResults/pulmobench_v4_panel_verification.json"
OLS = "https://www.ebi.ac.uk/ols4/api"

# MONDO identifiers for the WHO Group 1 PAH subtypes. v1.1 named the subtypes
# without identifiers, which forced label matching against PrimeKG. Each is
# verified below; a mismatch between label and panel name is reported.
SUBTYPE_MONDO = {
    "idiopathic pulmonary arterial hypertension": "MONDO:0017147",
    "heritable pulmonary arterial hypertension": "MONDO:0017148",
    "drug- or toxin-induced pulmonary arterial hypertension": "MONDO:0017149",
    "pulmonary arterial hypertension associated with connective tissue disease": "MONDO:0017151",
    "pulmonary arterial hypertension associated with congenital heart disease": "MONDO:0017152",
    "pulmonary arterial hypertension associated with HIV infection": "MONDO:0017153",
    "pulmonary arterial hypertension associated with portal hypertension": "MONDO:0017154",
    "pulmonary arterial hypertension associated with schistosomiasis": "MONDO:0017155",
    "pulmonary arterial hypertension associated with chronic hemolytic anemia": "MONDO:0017156",
}

# Indication phrases searched for in FDA label text, per panel disease.
INDICATION_TEXT = {"PAH": ["pulmonary arterial hypertension"],
                   "IPF": ["idiopathic pulmonary fibrosis"]}


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def get(url, params=None, tries=3):
    for i in range(tries):
        try:
            r = requests.get(url, params=params, timeout=30)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            return r.json()
        except requests.RequestException:
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))


def ols_term(ontology, curie):
    iri = {
        "mondo": f"http://purl.obolibrary.org/obo/{curie.replace(':', '_')}",
        "doid": f"http://purl.obolibrary.org/obo/{curie.replace(':', '_')}",
        "efo": f"http://www.ebi.ac.uk/efo/{curie.replace(':', '_')}",
        "ordo": f"http://www.orpha.net/ORDO/{curie.replace('ORPHA:', 'Orphanet_')}",
    }[ontology]
    enc = urllib.parse.quote(urllib.parse.quote(iri, safe=""), safe="")
    j = get(f"{OLS}/ontologies/{ontology}/terms/{enc}")
    if not j:
        return {"curie": curie, "ontology": ontology, "found": False}
    repl = j.get("term_replaced_by")
    return {"curie": curie, "ontology": ontology, "found": True,
            "label": j.get("label"), "obsolete": bool(j.get("is_obsolete")),
            "replaced_by": repl if isinstance(repl, str) else None,
            "ontology_version": None}


def ols_version(ontology):
    j = get(f"{OLS}/ontologies/{ontology}")
    cfg = (j or {}).get("config", {})
    return cfg.get("version") or (j or {}).get("version")


def ols_search_exact(ontology, text):
    """Exact label or synonym hits for a phrase within one ontology."""
    j = get(f"{OLS}/search", {"q": text, "ontology": ontology, "exact": "true",
                              "queryFields": "label,synonym", "rows": 20,
                              "obsoletes": "false"})
    docs = (j or {}).get("response", {}).get("docs", [])
    return [{"curie": d.get("obo_id"), "label": d.get("label")} for d in docs]


def fda_label(drug):
    """Indication text from the most recent FDA label naming the drug."""
    for field in ("openfda.generic_name", "openfda.substance_name"):
        j = get("https://api.fda.gov/drug/label.json",
                {"search": f'{field}:"{drug}"', "limit": 25})
        res = (j or {}).get("results") or []
        if res:
            texts = [" ".join(r.get("indications_and_usage") or []) for r in res]
            return {"labels_found": len(res), "indication_text": texts}
    return {"labels_found": 0, "indication_text": []}


def main():
    panel = json.load(open(PANEL))
    DR, GI = DrugIndex(), GeneIndex()
    moa = pq.read_table(sorted(glob.glob(f"{BASE}/Data_26.06/drug_mechanism_of_action/*.parquet"))).to_pylist()
    moa_by_chembl = {}
    for r in moa:
        for c in (r.get("chemblIds") or []):
            moa_by_chembl.setdefault(c, []).append(r)
    tgt_symbol = {k: v["symbol"] for k, v in GI.by_ensembl.items()}

    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
           "panel_version_checked": panel["version"],
           "ontology_versions": {o: ols_version(o) for o in ("mondo", "efo", "doid", "ordo")},
           "diseases": [], "subtypes": [], "drift": {}, "therapies": [], "genes": []}
    log(f"ontology versions: {out['ontology_versions']}")

    # ---- diseases --------------------------------------------------------
    for d in panel["diseases"]:
        rec = {"abbrev": d["abbrev"], "canonical": d["canonical"], "ids": []}
        for key, onto in (("mondo", "mondo"), ("efo", "efo"), ("doid", "doid")):
            if d.get(key):
                rec["ids"].append(ols_term(onto, d[key].replace("_", ":")))
        if d.get("orphanet"):
            rec["ids"].append(ols_term("ordo", d["orphanet"]))
        for g, alias in (d.get("graph_aliases") or {}).items():
            t = ols_term("mondo", alias.split()[0].replace("_", ":"))
            t["graph_alias_for"] = g
            rec["ids"].append(t)
        out["diseases"].append(rec)
        log(f"{d['abbrev']}: " + "; ".join(
            f"{t['curie']}={t.get('label')}{' [OBSOLETE]' if t.get('obsolete') else ''}"
            for t in rec["ids"]))

    # ---- subtypes ----------------------------------------------------------
    for name, curie in SUBTYPE_MONDO.items():
        t = ols_term("mondo", curie)
        t["panel_name"] = name
        t["label_matches_panel_name"] = (t.get("label") or "").lower() == name.lower()
        out["subtypes"].append(t)
        log(f"subtype {curie}: {t.get('label')} match={t['label_matches_panel_name']}")

    # ---- ontology-drift findings (claimed in v3) ---------------------------
    pah_doid = ols_search_exact("doid", "pulmonary arterial hypertension")
    out["drift"]["PAH_DOID_exact_label_or_synonym"] = pah_doid
    out["drift"]["DOID_6432"] = ols_term("doid", "DOID:6432")
    out["drift"]["IPF_MONDO_0008345"] = ols_term("mondo", "MONDO:0008345")
    out["drift"]["PAH_EFO_0001361"] = ols_term("efo", "EFO:0001361")
    log(f"DOID exact matches for 'pulmonary arterial hypertension': {pah_doid}")

    # ---- therapies -----------------------------------------------------------
    for t in panel["therapies"]:
        rec, route = DR.resolve(t["drug"])
        chembl = rec["id"] if rec else None
        moa_t = sorted({tgt_symbol.get(x, x) for r in moa_by_chembl.get(chembl, [])
                        for x in (r.get("targets") or [])})
        lab = fda_label(t["drug"])
        phrases = INDICATION_TEXT[t["disease"]]
        hit = any(p in txt.lower() for txt in lab["indication_text"] for p in phrases)
        panel_t, moa_set = set(t["targets"]), set(moa_t)
        out["therapies"].append({
            "id": t["id"], "drug": t["drug"], "disease": t["disease"],
            "panel_status": t["indication_status"], "chembl": chembl,
            "chembl_route": route, "drugbank": sorted(rec["drugbank"]) if rec else [],
            "fda_labels_found": lab["labels_found"],
            "fda_indication_text_mentions_disease": hit,
            "panel_targets": sorted(panel_t), "chembl_moa_targets": moa_t,
            "panel_targets_in_moa": sorted(panel_t & moa_set),
            "panel_targets_not_in_moa": sorted(panel_t - moa_set),
            "moa_targets_not_in_panel": sorted(moa_set - panel_t),
            "independence": t["independence"]})
        log(f"{t['drug']}: {chembl} | FDA label mentions {t['disease']}: {hit} "
            f"({lab['labels_found']} labels) | MoA {moa_t} vs panel {sorted(panel_t)}")
        time.sleep(0.3)

    # ---- genes and therapy targets -----------------------------------------
    syms = {g["gene"] for g in panel["disease_genes"]}
    for t in panel["therapies"]:
        syms |= set(t["targets"])
    for s in sorted(syms):
        rec, route = GI.resolve(s)
        out["genes"].append({"symbol": s, "ensembl": rec["id"] if rec else None,
                             "approved_symbol": rec["symbol"] if rec else None,
                             "route": route,
                             "is_panel_disease_gene": s in {g["gene"] for g in panel["disease_genes"]}})
    bad = [g for g in out["genes"] if g["route"] != "exact_id"]
    log(f"genes: {len(out['genes'])} symbols, {len(bad)} not resolved by approved symbol: {bad}")

    json.dump(out, open(OUT, "w"), indent=2)
    log(f"wrote {OUT}")


if __name__ == "__main__":
    main()
