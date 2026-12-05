"""PulmoBench V1.6 - competency-question (CQ) answerability audit and per-instance verification table.

Inputs (all produced by executed code):
  supplementary/competency_questions/outputs/cq_answers.csv   V1.6 re-execution (identical to V1.5)
  supplementary/competency_questions/outputs/cq_reconciliation.csv, cq_cypher_vs_python_pulmokg.csv,
      cq_sparql_vs_graph_native.csv
  supplementary/native_queries/cq_raw_reimplementation_vs_v1_5.csv
  pulmobench/panel_v1.2.json (reference panel)

Definitions (one CQ instance = one CQ x graph x instantiated item, e.g. one therapy):
  executed            the query ran without technical failure
  answerable          status 'answered': the graph returned an answer of the required type
                      (which may be negative, e.g. 'not linked', or an empty list)
  non-empty           answerable and the answer contains at least one positive fact
                      (present / linked / >=1 item / a statistic)
  reference-checkable the CQ has an external reference in the panel (D1-1, D1-2, D1-3, D3-1, D4-1, D4-3)
                      and the question could be evaluated on the graph (status answered or absent;
                      not_evaluable / not_in_schema / not_available are excluded)
  reference-consistent reference-checkable and the graph's answer contains everything the panel asserts
                      (all subtypes / all therapies and genes / the approved link / all recorded targets /
                      all panel disease genes)
  reference gap       reference-checkable but not reference-consistent: the graph lacks part of what the
                      panel asserts (a coverage gap, not evidence that the graph states something false)
Computed for the primary panel (49 assertions) and the sensitivity panel (47; without PB-S-PAH-09 and AQP1).
"""
import csv
import json
import os
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
V16 = os.path.dirname(os.path.dirname(HERE))
BASE = os.path.dirname(V16)
CQO = f"{V16}/supplementary/competency_questions/outputs"
G = ["PulmoKG", "PrimeKG", "Hetionet", "DRKG", "BioKG"]
panel = json.load(open(f"{BASE}/pulmobench/panel_v1.2.json"))
A = list(csv.DictReader(open(f"{CQO}/cq_answers.csv")))
REC = list(csv.DictReader(open(f"{CQO}/cq_reconciliation.csv")))
CY = list(csv.DictReader(open(f"{CQO}/cq_cypher_vs_python_pulmokg.csv")))
SP = list(csv.DictReader(open(f"{CQO}/cq_sparql_vs_graph_native.csv")))
RAW = list(csv.DictReader(open(f"{V16}/supplementary/native_queries/cq_raw_reimplementation_vs_v1_5.csv")))
V15 = {(r["cq_id"], r["graph"], r["scope"]): r for r in csv.DictReader(open(f"{BASE}/PulmoBench_V1.5/Experiments/Outputs/cq_answers.csv"))}
targets = {t["drug"]: t["targets"] for t in panel["therapies"]}
HEM = "pulmonary arterial hypertension associated with chronic hemolytic anemia"

QUESTION = {
    "CQ-D1-1": ("D1", "Are PAH and IPF present as concepts?", "present", "panel disease identifiers", "Table IV D1 concept rows"),
    "CQ-D1-2": ("D1", "Which of the nine panel PAH subtypes are present as distinct nodes?", "all 9 (8 in the 47-assertion panel)", "panel subtype identifiers", "Table IV D1 PAH subtypes"),
    "CQ-D1-3": ("D1", "Which panel therapies and disease genes are present?", "all 15 therapies and 23 genes (22)", "panel therapies and genes", "Table IV D1 therapies, genes"),
    "CQ-D2-1": ("D2", "What share of classifiable disease-layer entities are diseases?", "proportion (descriptive)", "none", "Table IV D2 diseases among classifiable entities"),
    "CQ-D2-2": ("D2", "Is PAH represented as its own concept, or only through broader pulmonary hypertension?", "category (descriptive)", "none", "none (new in V1.5)"),
    "CQ-D3-1": ("D3", "Is each approved panel therapy linked to its indication by an approved-indication relation?", "linked", "panel approvals (FDA/EMA records)", "Table IV D3 approved-indication relation"),
    "CQ-D3-2": ("D3", "Which drugs does the graph assert as approved treatments for PAH and IPF?", "list (panel subset known)", "panel approvals for the panel subset", "none (new in V1.5)"),
    "CQ-D4-1": ("D4", "Is each panel therapy linked to the molecular targets the panel records for it?", "all recorded targets", "panel targets (ChEMBL mechanism)", "Table IV D4 drug-target edge (>=1 target)"),
    "CQ-D4-2": ("D4", "Through which target genes is each panel therapy linked to its disease?", "list of genes (no reference for the path itself)", "none for the path; panel targets define specificity", "Table IV D4 chain (paths via a recorded target); Table XI"),
    "CQ-D4-3": ("D4", "Which panel disease genes are linked to their disease?", "all panel disease genes", "panel disease genes", "Table IV D4 PAH/IPF disease genes"),
    "CQ-D5-1": ("D5", "Do the approved-treatment edges of the panel therapies record a source?", "source per edge (descriptive)", "none", "Table IV D5 edges with a recorded source (related)"),
    "CQ-D5-2": ("D5", "Do the edges of the explanation paths record a source?", "source per edge (descriptive)", "none", "Table XI path edges with a source"),
    "CQ-D6-1": ("D6", "Where do PAH and IPF rank by node degree among matched controls?", "percentile and p", "matched controls (fixed rule)", "Table V"),
    "CQ-D6-2": ("D6", "Where do PAH and IPF rank by number of gene associations among matched controls?", "percentile and p", "matched controls (fixed rule)", "none (new in V1.5)"),
}
REF_CQS = {"CQ-D1-1", "CQ-D1-2", "CQ-D1-3", "CQ-D3-1", "CQ-D4-1", "CQ-D4-3"}


def nonempty(r):
    if r["status"] != "answered":
        return False
    cq, a = r["cq_id"], r["answer"]
    if cq in ("CQ-D1-1",):
        return a == "present"
    if cq in ("CQ-D1-2", "CQ-D1-3", "CQ-D4-1", "CQ-D4-2", "CQ-D4-3"):
        return (r["numerator"] or "0") not in ("0", "")
    if cq == "CQ-D3-1":
        return a == "linked"
    if cq == "CQ-D3-2":
        return (r["denominator"] or "0") not in ("0", "")
    if cq in ("CQ-D5-1", "CQ-D5-2"):
        return (r["denominator"] or "0") not in ("0", "")
    if cq == "CQ-D2-2":
        return a.startswith("specific")
    return True  # D2-1, D6-1, D6-2 return a statistic


def consistent(r, sens):
    """True / False for reference-checkable instances, None otherwise."""
    cq, st = r["cq_id"], r["status"]
    if cq not in REF_CQS or st not in ("answered", "absent"):
        return None
    if cq == "CQ-D1-1":
        return r["answer"] == "present"
    if cq == "CQ-D1-2":
        found = json.loads(r["answer"])
        need = 8 if sens else 9
        return len([s for s in found if not (sens and s == HEM)]) == need
    if cq == "CQ-D1-3":
        ans = json.loads(r["answer"])
        genes = [g for g in ans["genes"] if not (sens and g == "AQP1")]
        return len(ans["therapies"]) == 15 and len(genes) == (22 if sens else 23)
    if cq == "CQ-D3-1":
        return r["answer"] == "linked"
    if cq == "CQ-D4-1":
        if st == "absent":
            return False
        return int(r["numerator"] or 0) == len(targets[r["scope"]])
    if cq == "CQ-D4-3":
        got = [g for g in json.loads(r["answer"]) if not (sens and g == "AQP1")]
        need = int(r["denominator"]) - (1 if sens and r["scope"] == "PAH" else 0)
        return len(got) == need


# implementation agreement per instance
raw = {(r["cq_id"], r["graph"], r["scope"]): r["agreement"] for r in RAW}
cy = {(r["cq_id"], r["scope"]): r["agreement"] for r in CY}
sp = defaultdict(list)
for r in SP:
    sp[(r["cq_id"], r["graph"])].append(r["agreement"])
rec = defaultdict(list)
for r in REC:
    rec[(r["cq_id"], r["graph"])].append(r["agreement"])

rows = []
for r in A:
    cq, g = r["cq_id"], r["graph"]
    dim, q, expected, ref, metric = QUESTION[cq]
    impl = ["Python (graph-native)"]
    checks = [f"V1.6 re-execution identical to V1.5: {'yes' if V15.get((cq, g, r['scope']), {}).get('answer') == r['answer'] else 'NO'}"]
    if (cq, g, r["scope"]) in raw:
        impl.append("raw-file re-implementation")
        checks.append(f"raw-file: {raw[(cq, g, r['scope'])]}")
    if g == "PulmoKG" and (cq, r["scope"]) in cy:
        impl.append("Cypher (Neo4j 5.20)")
        checks.append(f"Cypher: {cy[(cq, r['scope'])]}")
    if (cq, g) in sp:
        impl.append("SPARQL (RDF export)")
        checks.append(f"SPARQL: {'match' if all(x == 'match' for x in sp[(cq, g)]) else 'MISMATCH'} (aggregate)")
    if (cq, g) in rec:
        checks.append(f"metric reconciliation: {'match' if all(x == 'match' for x in rec[(cq, g)]) else 'MISMATCH'}")
    c49, c47 = consistent(r, False), consistent(r, True)
    vstat = ("reference-consistent" if c49 else "reference gap" if c49 is False else
             "consistency check only (no external reference)" if r["status"] == "answered" else "not checkable")
    rows.append({"cq_id": cq, "dimension": dim, "question": q, "graph": g, "instance": r["scope"],
                 "query_implementations": " + ".join(impl), "expected_output": expected,
                 "actual_output": (r["answer"][:200] + (" | " + r["detail"][:120] if r["detail"] else "")),
                 "reference_source": ref, "metric_correspondence": metric,
                 "execution_status": "executed" if r["status"] != "technical_failure" else "failed",
                 "answer_status": r["status"], "non_empty": nonempty(r),
                 "reference_consistent_49": "" if c49 is None else c49, "reference_consistent_47": "" if c47 is None else c47,
                 "verification_status": vstat, "implementation_checks": "; ".join(checks),
                 "evidence": "reproducibility/scripts/run_cqs.py; supplementary/competency_questions/outputs/cq_answers.csv; "
                             "reproducibility/execution_logs/run_cqs.log"})
with open(f"{V16}/supplementary/competency_questions/CQ_Verification_Audit.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

summ = {}
for g in G:
    R = [r for r in rows if r["graph"] == g]
    summ[g] = {
        "instances": len(R),
        "executed": sum(r["execution_status"] == "executed" for r in R),
        "answerable": sum(r["answer_status"] == "answered" for r in R),
        "non_empty": sum(bool(r["non_empty"]) for r in R),
        "absent": sum(r["answer_status"] == "absent" for r in R),
        "not_evaluable": sum(r["answer_status"] == "not_evaluable" for r in R),
        "not_in_schema": sum(r["answer_status"] == "not_in_schema" for r in R),
        "not_available": sum(r["answer_status"] == "not_available" for r in R),
        "technical_failure": sum(r["answer_status"] == "technical_failure" for r in R),
        "reference_checkable": sum(r["reference_consistent_49"] != "" for r in R),
        "reference_consistent_49": sum(r["reference_consistent_49"] is True for r in R),
        "reference_gaps_49": sum(r["reference_consistent_49"] is False for r in R),
        "reference_consistent_47": sum(r["reference_consistent_47"] is True for r in R),
        "reference_gaps_47": sum(r["reference_consistent_47"] is False for r in R),
        "per_cq_instances": dict(Counter(r["cq_id"] for r in R)),
    }
tot = {"distinct_cqs": len(QUESTION), "cq_graph_executions": len({(r["cq_id"], r["graph"]) for r in rows}),
       "instantiated_tests": len(rows), "per_graph": summ,
       "implementation_agreement": {
           "v1_6_reexecution_vs_v1_5": f"{sum('identical to V1.5: yes' in r['implementation_checks'] for r in rows)}/{len(rows)}",
           "raw_file_reimplementation": f"{sum(x['agreement'] == 'match' for x in RAW)}/{len(RAW)}",
           "cypher_pulmokg": f"{sum(x['agreement'] == 'match' for x in CY)}/{len(CY)}",
           "sparql_rdf_export": f"{sum(x['agreement'] == 'match' for x in SP)}/{len(SP)}",
           "metric_reconciliation": f"{sum(x['agreement'] == 'match' for x in REC)}/{len(REC)}"}}
json.dump(tot, open(f"{V16}/supplementary/competency_questions/CQ_Answerability_Summary.json", "w"), indent=1)
print(json.dumps({k: v for k, v in tot.items() if k != "per_graph"}, indent=1))
for g, s in summ.items():
    print(g, {k: v for k, v in s.items() if k != "per_cq_instances"})
print("instances per CQ per graph:", summ["PulmoKG"]["per_cq_instances"])
