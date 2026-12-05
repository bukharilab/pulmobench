"""
PulmoBench v5 -- extension disease set.

Feedback on v4 asked for more diseases. A full panel entry (subtypes, targets,
disease genes) needs clinical curation that cannot be produced automatically,
so v5 adds an *extension tier* that uses only what can be derived reproducibly
from sources outside every evaluated graph:

  disease concept     OLS4-verified MONDO / EFO / Orphanet identifiers
  approved therapies  FDA drug labels (openFDA), selected by indication text;
                      every match records the sentence that produced it
  controls            the existing pre-specified control-generation rule

Extension diseases are evaluated on D1 (presence), D3 (approved-relation
recall), D4 (drug-target edges for the label-derived therapies), D6 (matched
controls) and the downstream diagnostic. They have no curated disease-gene
list, so the genetics side of D4 and the association-layer probe are not
computed for them. Every extension assertion is flagged for clinical review.

    ./.venv/bin/python pulmobench/extension_panel_v5.py
"""
import json
import os
import re
import sys
import time

import requests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_panel_v4 import ols_term
from xrefs import DrugIndex

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{BASE}/pulmobench/extension_panel_v5.json"

# Rare pulmonary diseases with at least one FDA-approved therapy. Identifiers
# are verified in OLS4 below; the phrases select label indication text.
DISEASES = [
    {"abbrev": "CF", "canonical": "cystic fibrosis", "mondo": "MONDO_0009061",
     "efo": None, "orphanet": "ORPHA:586",
     "phrases": ["cystic fibrosis"]},
    {"abbrev": "LAM", "canonical": "lymphangioleiomyomatosis", "mondo": "MONDO_0011705",
     "efo": None, "orphanet": "ORPHA:538",
     "phrases": ["lymphangioleiomyomatosis"]},
    {"abbrev": "CTEPH", "canonical": "chronic thromboembolic pulmonary hypertension",
     "mondo": "MONDO_0013024", "efo": "EFO_0022954", "orphanet": "ORPHA:70591",
     "phrases": ["chronic thromboembolic pulmonary hypertension"]},
    {"abbrev": "AATD", "canonical": "alpha 1-antitrypsin deficiency",
     "mondo": "MONDO_0013282", "efo": None, "orphanet": "ORPHA:60",
     "phrases": ["alpha1-antitrypsin deficiency", "alpha 1-antitrypsin deficiency",
                 "alpha1-proteinase inhibitor deficiency",
                 "alpha 1-proteinase inhibitor deficiency",
                 "alpha-1 antitrypsin deficiency", "Alpha1-PI", "alpha1-antitrypsin"]},
]

# Considered and not added, with the reason (reported in the paper):
NOT_ADDED = [
    {"canonical": "systemic sclerosis-associated interstitial lung disease",
     "reason": "no exact label or synonym match in MONDO, EFO or ORDO (OLS4 exact "
               "search); the concept cannot be represented by identifier"},
]

NEGATIVE = re.compile(r"\b(not (been )?(established|indicated|recommended|approved)|"
                      r"limitations? of use|have not been studied)\b", re.I)
INDICATED = re.compile(r"\b(indicated|treatment of|management of)\b", re.I)


def phrase_ok(sentence, phrase):
    """The phrase must be what the drug is indicated for, not a mention:
    reject 'non-<phrase>' and mentions as an underlying cause ('secondary to',
    'due to ... e.g.')."""
    low = sentence.lower()
    i = low.find(phrase.lower())
    if i < 0 or not INDICATED.search(sentence) or NEGATIVE.search(sentence):
        return False
    if low[max(0, i - 4):i].endswith("non-"):
        return False
    if re.search(r"(secondary to|e\.g\.,?)[^.]{0,200}$", low[:i]):
        return False
    return True


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def label_hits(phrase):
    """All FDA labels whose indication section contains the phrase."""
    hits, skip = [], 0
    while True:
        r = requests.get("https://api.fda.gov/drug/label.json",
                         params={"search": f'indications_and_usage:"{phrase}"',
                                 "limit": 100, "skip": skip}, timeout=60)
        if r.status_code == 404:
            break
        r.raise_for_status()
        res = r.json().get("results", [])
        hits += res
        if len(res) < 100 or skip > 900:
            break
        skip += 100
        time.sleep(0.3)
    return hits


def main():
    DR = DrugIndex()
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "tier": "extension",
           "review_status": "automatically derived; clinical review pending",
           "diseases": []}
    for d in DISEASES:
        rec = dict(d)
        rec["identifier_check"] = []
        for key, onto in (("mondo", "mondo"), ("efo", "efo")):
            if d.get(key):
                rec["identifier_check"].append(ols_term(onto, d[key].replace("_", ":")))
        rec["identifier_check"].append(ols_term("ordo", d["orphanet"]))
        bad = [t for t in rec["identifier_check"] if not t.get("found") or t.get("obsolete")]
        log(f"{d['abbrev']}: " + "; ".join(f"{t['curie']}={t.get('label')}"
                                          f"{' [OBSOLETE]' if t.get('obsolete') else ''}"
                                          for t in rec["identifier_check"]))
        therapies = {}
        for ph in d["phrases"]:
            for lab in label_hits(ph):
                text = " ".join(lab.get("indications_and_usage") or [])
                sents = [s.strip() for s in re.split(r"(?<=[.;])\s+", text)
                         if phrase_ok(s, ph)]
                if not sents:
                    continue
                of = lab.get("openfda", {})
                for gname in of.get("generic_name", []) or of.get("substance_name", []):
                    for part in re.split(r",| and |/", gname.lower()):
                        part = part.strip()
                        if not part:
                            continue
                        drec, route = DR.resolve(part)
                        if drec is None:
                            continue
                        key = drec["id"]
                        t = therapies.setdefault(key, {
                            "chembl": drec["id"] if drec else None,
                            "name": drec["name"].lower() if drec else part,
                            "resolution_route": route, "labels": 0,
                            "brand_names": set(), "evidence_sentence": sents[0][:400]})
                        t["labels"] += 1
                        t["brand_names"] |= set(of.get("brand_name", []))
        rec["therapies"] = []
        for t in sorted(therapies.values(), key=lambda x: x["name"]):
            t["brand_names"] = sorted(t["brand_names"])[:6]
            t["indication_status"] = "approved"
            t["source"] = "FDA label indication text (openFDA)"
            t["independence"] = "same_source_family"
            t["review_flag"] = "auto-derived; confirm indication and approval"
            rec["therapies"].append(t)
        rec["identifier_problems"] = bad
        log(f"   {len(rec['therapies'])} label-derived therapies: "
            + ", ".join(t["name"] for t in rec["therapies"]))
        del rec["phrases"]
        rec["phrases_used"] = d["phrases"]
        out["diseases"].append(rec)
    out["not_added"] = NOT_ADDED
    json.dump(out, open(OUT, "w"), indent=2, default=list)
    log(f"wrote {OUT}")


if __name__ == "__main__":
    main()
