"""
Build reference panel v1.2 from v1.1 plus the v4 verification record.

Every change is driven by tempResults/pulmobench_v4_panel_verification.json
and is written to the changelog. Assertion count is unchanged (49): v1.2
corrects identifiers, one target and one independence category, and adds
identifiers that v1.1 lacked. Clinical review remains outstanding.

    ./.venv/bin/python pulmobench/make_panel_v1_2.py
"""
import copy
import json
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V11 = f"{BASE}/pulmobench/panel_v1.1.json"
VER = f"{BASE}/tempResults/pulmobench_v4_panel_verification.json"
OUT = f"{BASE}/pulmobench/panel_v1.2.json"
DATE = "2026-10-06"

# WHO Group 1 subtypes. Current identifiers verified in OLS4 (MONDO 2026-09-01,
# EFO 3.94.0, ORDO 4.9, DOID 2026-09-30). "primekg_alias" is the identifier the
# PrimeKG 2023 release uses; where MONDO has since obsoleted it, it is kept so
# that the harmonization layer can still reach PrimeKG, and flagged deprecated.
SUBTYPES = [
    {"name": "idiopathic pulmonary arterial hypertension",
     "mondo": "MONDO_0001999", "efo": None, "orphanet": "ORPHA:275766",
     "doid": "DOID:14557", "doid_note": "DOID:14557 'primary pulmonary hypertension' "
     "carries 'idiopathic pulmonary arterial hypertension' as an exact synonym",
     "primekg_alias": "MONDO_0017147", "primekg_alias_status": "obsolete; replaced by MONDO_0001999"},
    {"name": "heritable pulmonary arterial hypertension",
     "mondo": "MONDO_0017148", "efo": None, "orphanet": "ORPHA:275777", "doid": None,
     "primekg_alias": None, "primekg_alias_status": None},
    {"name": "drug- or toxin-induced pulmonary arterial hypertension",
     "mondo": "MONDO_0017149", "efo": None, "orphanet": "ORPHA:275786", "doid": None,
     "primekg_alias": None, "primekg_alias_status": None},
    {"name": "pulmonary arterial hypertension associated with connective tissue disease",
     "mondo": None, "efo": "EFO_0009196", "orphanet": "ORPHA:275798", "doid": None,
     "primekg_alias": "MONDO_0017151", "primekg_alias_status": "obsolete (out of scope); MONDO says consider MONDO_0015924"},
    {"name": "pulmonary arterial hypertension associated with congenital heart disease",
     "mondo": None, "efo": "EFO_0009054", "orphanet": "ORPHA:275803", "doid": None,
     "primekg_alias": "MONDO_0017152", "primekg_alias_status": "obsolete (out of scope); MONDO says consider MONDO_0015924"},
    {"name": "pulmonary arterial hypertension associated with HIV infection",
     "mondo": None, "efo": "EFO_0009194", "orphanet": "ORPHA:275808", "doid": None,
     "primekg_alias": "MONDO_0017153", "primekg_alias_status": "obsolete (out of scope); MONDO says consider MONDO_0015924"},
    {"name": "pulmonary arterial hypertension associated with portal hypertension",
     "mondo": None, "efo": "EFO_0009197", "orphanet": "ORPHA:275813", "doid": None,
     "primekg_alias": "MONDO_0017154", "primekg_alias_status": "obsolete (out of scope); MONDO says consider MONDO_0015924"},
    {"name": "pulmonary arterial hypertension associated with schistosomiasis",
     "mondo": None, "efo": "EFO_0009198", "orphanet": "ORPHA:275823", "doid": None,
     "primekg_alias": "MONDO_0017155", "primekg_alias_status": "obsolete (out of scope); MONDO says consider MONDO_0015924"},
    {"name": "pulmonary arterial hypertension associated with chronic hemolytic anemia",
     "mondo": None, "efo": "EFO_0009195", "orphanet": "ORPHA:275828", "doid": None,
     "primekg_alias": "MONDO_0017156", "primekg_alias_status": "obsolete (out of scope); MONDO says consider MONDO_0015924"},
]


def main():
    p = json.load(open(V11))
    v = json.load(open(VER))
    q = copy.deepcopy(p)
    q["version"] = "1.2"
    q["created"] = DATE
    changes = []

    pah = next(d for d in q["diseases"] if d["abbrev"] == "PAH")
    pah["orphanet"] = "ORPHA:182090"
    pah["orphanet_note"] = ("v1.1 recorded ORPHA:422, which OLS4 (ORDO 4.9) labels "
                            "'Idiopathic/heritable pulmonary arterial hypertension', "
                            "a narrower concept. ORPHA:182090 is 'Pulmonary arterial "
                            "hypertension'.")
    changes.append("PAH: Orphanet identifier corrected from ORPHA:422 "
                   "(idiopathic/heritable PAH, narrower) to ORPHA:182090 (PAH).")
    pah["subtype_records"] = SUBTYPES
    pah["subtype_identifier_note"] = (
        "Six of the nine WHO Group 1 subtypes have no current MONDO term: MONDO "
        "obsoleted MONDO_0017151-0017156 as out of scope and points to the parent "
        "MONDO_0015924. MONDO_0017147 was replaced by MONDO_0001999. EFO and ORDO "
        "carry all nine.")
    changes.append("PAH subtypes: identifiers added (MONDO where current, else EFO; "
                   "ORDO for all nine; DOID:14557 for idiopathic PAH via exact "
                   "synonym). v1.1 named subtypes without identifiers, which forced "
                   "label matching against PrimeKG.")
    changes.append("PAH subtypes: recorded that 7 of the 9 MONDO identifiers used by "
                   "the PrimeKG 2023 release are obsolete in MONDO 2026-09-01 "
                   "(MONDO_0017147, 0017151-0017156); retained as flagged graph "
                   "aliases.")

    ver_t = {t["id"]: t for t in v["therapies"]}
    ver_g = {g["symbol"]: g for g in v["genes"]}
    for t in q["therapies"]:
        vt = ver_t[t["id"]]
        t["chembl"] = vt["chembl"]
        t["drugbank"] = vt["drugbank"]
        t["chembl_moa_targets"] = vt["chembl_moa_targets"]
        t["fda_label_mentions_indication"] = vt["fda_indication_text_mentions_disease"]
        t["target_ensembl"] = {s: ver_g[s]["ensembl"] for s in t["targets"]}
        t["verified"] = f"programmatic re-verification {DATE}; clinical review outstanding"
        if t["drug"] == "sotatercept":
            t["targets_v1_1"] = t["targets"]
            t["targets"] = ["INHBA"]
            t["target_ensembl"] = {"INHBA": ver_g.get("INHBA", {}).get("ensembl")}
            t["action"] = "ligand trap (activin receptor type IIA-Fc fusion)"
            t["target_note"] = ("Sotatercept is an ActRIIA-Fc fusion protein that "
                                "sequesters activin-class ligands. ACVR2A is the "
                                "receptor domain the drug is built from, not the "
                                "molecule it acts on; ChEMBL curates the mechanism "
                                "target as activin A (INHBA). Other sequestered "
                                "ligands (activin B, GDF8, GDF11) are not listed by "
                                "ChEMBL and are left for clinical review.")
            t["independence"] = "same_source_family"
            changes.append("Sotatercept: target corrected from [ACVR2A] to [INHBA] "
                           "(ChEMBL mechanism; ACVR2A is the drug's own receptor "
                           "domain). Flagged for clinical review.")
            changes.append("Sotatercept: independence corrected from 'independent' to "
                           "'same_source_family', consistent with every other "
                           "approved therapy.")
        if t["drug"] == "iloprost":
            t["fda_label_note"] = ("openFDA returned only the AURLUMYN (frostbite) "
                                   "label; inhaled iloprost (Ventavis) is FDA-approved "
                                   "for PAH (WHO Group 1) but its label was not "
                                   "returned. Status retained; manual confirmation "
                                   "recorded, clinical review to confirm.")
        flags = []
        if vt["panel_targets_not_in_moa"] and t["drug"] != "sotatercept":
            flags.append(f"panel targets not in ChEMBL mechanism: {vt['panel_targets_not_in_moa']}")
        if vt["moa_targets_not_in_panel"] and t["drug"] != "sotatercept":
            flags.append(f"ChEMBL mechanism targets not in panel: {vt['moa_targets_not_in_panel']}")
        if flags:
            t["review_flags"] = flags
    for g in q["disease_genes"]:
        g["ensembl"] = ver_g[g["gene"]]["ensembl"]

    q["superseded_controls_v2"] = q.pop("common_disease_controls")
    q["superseded_controls_note"] = ("Five hand-picked controls used by the v2 "
                                     "draft. Superseded by the pre-specified matching "
                                     "rule in inclusion_rules; retained for history "
                                     "only and not used by any v4 analysis.")
    changes.append("Hand-picked v2 common-disease controls moved to "
                   "superseded_controls_v2; the matching rule is the only control "
                   "definition used.")
    changes.append("ChEMBL and DrugBank identifiers, ChEMBL mechanism targets, FDA "
                   "label check and Ensembl identifiers added to every therapy and "
                   "gene assertion.")

    q["expert_review_status"] = ("Clinical expert review pending - required before "
                                 "external submission.")
    q["review"]["automated_verification_performed"] = {
        "date": DATE,
        "identifier_resolution": "every disease, subtype and alias identifier resolved "
                                 "in EBI OLS4 (versions in pulmobench_v4_panel_verification.json)",
        "therapy_verification": "ChEMBL identifier and mechanism targets from Open "
                                "Targets 26.06; indication text from openFDA drug labels",
        "gene_verification": "approved symbol and Ensembl identifier from Open Targets 26.06",
        "limitation": "automated verification is not clinical review and does not "
                      "substitute for it"}
    q["changelog"].append({"version": "1.2", "date": DATE, "changes": changes})

    n = (len(q["diseases"]) + sum(len(d["subtypes"]) for d in q["diseases"])
         + len(q["therapies"]) + len(q["disease_genes"]))
    assert n == 49, n
    json.dump(q, open(OUT, "w"), indent=2)
    print(f"wrote {OUT}: {n} assertions, {len(changes)} changelog entries")
    for c in changes:
        print(" -", c)


if __name__ == "__main__":
    main()
