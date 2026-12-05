"""
Build reference panel v1.3 from v1.2 plus the retrospective assertion verification.

v1.3 adds a documentation layer and changes nothing the pipeline reads. Every
curation field of v1.2 is carried through byte-identically; what is added is a
per-assertion "verification" block holding the retrospective verification of all
49 assertions, joined on assertion id, with named resolvable sources (PMIDs with
DOIs, openFDA drug-label set_ids, EBI OLS4 lookups, ClinicalTrials.gov NCT
numbers).

v1.2 remains the pipeline input of record: benchmark_v4.py and the asset
generators read panel_v1.2.json, reproduce_v5.sh regenerates or copies it, and
the recorded run provenance in results/raw refers to its checksum. v1.3 is the
documented panel shipped with the paper.

    ./.venv/bin/python pulmobench/make_panel_v1_3.py
"""
import collections
import json
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V12 = f"{BASE}/pulmobench/panel_v1.2.json"
VER = f"{BASE}/pulmobench/assertion_verification_v1_3.json"
OUT = f"{BASE}/pulmobench/panel_v1.3.json"
DATE = "2026-11-29"
VERIFIED_ON = "2026-11-02"

P = json.load(open(V12))
V = {r["id"]: r for r in json.load(open(VER))}
assert len(V) == 49, "expected 49 verification records, found %d" % len(V)


def block(aid):
    """One assertion's verification record, as it goes into the panel."""
    r = V[aid]
    b = collections.OrderedDict()
    b["status"] = r["status"]            # the four-class scheme used in the paper
    b["status_v13"] = r["status_v13"]    # the verification file's own two-class scheme
    if r["qualification"]:
        b["qualification"] = r["qualification"]
    if r["notes"]:
        b["notes"] = r["notes"]
    # What was recorded when the panel was curated. "none recorded" for every
    # gene assertion; the retrospective sources below do not reconstruct it.
    b["original_source"] = r["original_source"]
    b["sources"] = [
        collections.OrderedDict(
            (k, s[k]) for k in ("kind", "id", "doi", "url", "citation") if s.get(k)
        )
        for s in r["verification_sources"]
    ]
    return b


used = set()

# Disease assertions: joined on the abbreviation.
for d in P["diseases"]:
    aid = "PB-D-" + d["abbrev"]
    assert aid in V, aid
    d["assertion_id"] = aid
    d["verification"] = block(aid)
    used.add(aid)

# PAH subtype assertions: joined on the subtype name, not on list position, so
# that reordering the list cannot silently mis-key the join.
for d in P["diseases"]:
    for rec in d.get("subtype_records", []):
        hits = [k for k, r in V.items()
                if k.startswith("PB-S-") and r["entity"] == rec["name"]]
        assert len(hits) == 1, (rec["name"], hits)
        rec["assertion_id"] = hits[0]
        rec["verification"] = block(hits[0])
        used.add(hits[0])

# Therapy and gene assertions already carry their assertion id.
for key in ("therapies", "disease_genes"):
    for rec in P[key]:
        assert rec["id"] in V, rec["id"]
        rec["verification"] = block(rec["id"])
        used.add(rec["id"])

assert used == set(V), "join did not cover every assertion: %s" % (set(V) ^ used)

nq = sum(1 for r in V.values() if r["qualification"])
ns = collections.Counter(r["status"] for r in V.values())

P["verification"] = collections.OrderedDict([
    ("performed", "retrospective, against current literature, regulatory, "
                  "trial and ontology records"),
    ("date", VERIFIED_ON),
    ("merged_from", os.path.basename(VER)),
    ("merged_on", DATE),
    ("status_counts", dict(ns)),
    ("pipeline_input_of_record", "panel_v1.2.json"),
    ("note", (
        "Each assertion carries a verification block joined on its assertion id. "
        "'sources' are the records consulted during this retrospective "
        "verification; 'original_source' is what was recorded when the panel was "
        "curated, and reads 'none recorded' for all 23 disease-gene assertions. "
        "The retrospective sources therefore support the assertions but do not "
        "reconstruct the original curation. A non-empty 'qualification' appears "
        "on %d assertions while %d carry status 'Supported with qualification': "
        "on the %d 'Unsupported' assertions the field states why the panel "
        "criterion is not met. No pipeline code reads any field added in v1.3."
        % (nq, ns["Supported with qualification"], ns["Unsupported"])
    )),
])

P["version"] = "1.3"
P["changelog"].append(collections.OrderedDict([
    ("version", "1.3"),
    ("date", DATE),
    ("changes", [
        "Merged the retrospective verification of all 49 assertions into the "
        "panel file, joined on assertion id, as a 'verification' block per "
        "assertion.",
        "Each block carries named, resolvable sources: 81 PMIDs (with DOIs), 15 "
        "openFDA drug-label set_ids, 11 EBI OLS4 lookups and 2 "
        "ClinicalTrials.gov NCT numbers, every one with a URL. Previously the "
        "panel recorded sources only by type.",
        "Added 'assertion_id' to the two disease records and the nine PAH "
        "subtype records, which had no identifier field; therapy and gene "
        "records already carried one.",
        "Curation-time fields are unchanged. 'source' on therapies and "
        "'subtype_source' on PAH were not edited, and 'original_source' records "
        "that no source was captured for any of the 23 disease-gene assertions "
        "at curation time.",
        "panel_v1.2.json remains the pipeline input of record; no result "
        "changes, because no pipeline code reads the added fields.",
    ]),
]))

with open(OUT, "w") as f:
    json.dump(P, f, indent=2, ensure_ascii=False)
    f.write("\n")
print("wrote %s (version %s, %d verification blocks, %d sources)"
      % (OUT, P["version"], len(used),
         sum(len(s["verification_sources"]) for s in V.values())))
