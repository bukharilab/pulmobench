"""
Build the Neo4j loader CSVs from the Open Targets 26.06 parquet dumps.

Replaces csvcreation.ipynb, which was written against release 24.06 and cannot
run against the new files: Open Targets renamed every dataset in 25.03 and
dropped `molecule.linkedDiseases` / `molecule.linkedTargets` entirely.

Six of the CSVs the graph is built from had no generating code anywhere in the
project -- phenotype, diseaseToPhenotype, pathways, targetPathway,
drugActionTarget, smiles. Those transformations are reconstructed here from the
CSV headers and the Cypher in Scripts/.

Column headers are deliberately identical to the 2024 CSVs, including the
`PhentoypeName` spelling downstream and the `score` / `pathwayName` headers that
no longer match their upstream field names, because the loader Cypher matches on
header text.

Writes to neo4j_db/import/ (bind-mounted into the container as
/var/lib/neo4j/import, so the loaders can read it as file:///name.csv) and
archives a copy to csvExports_26.06/.

    ./.venv/bin/python build_csvs.py
"""
import os
import shutil
import sys
import time

import pandas as pd
import pyarrow.parquet as pq
import pyarrow.dataset as ds

RELEASE = "26.06"
BASE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(BASE, f"Data_{RELEASE}")
IMPORT_DIR = os.path.join(BASE, "neo4j_db", "import")
ARCHIVE = os.path.join(BASE, f"csvExports_{RELEASE}")

ASSOCIATION_SCORE_CUTOFF = 0.25

_counts = {}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def write(df, name):
    """Write one loader CSV.

    The 2024 CSVs were written with pandas' default index=True, so every file
    has a leading unnamed index column. LOAD CSV WITH HEADERS ignores it, but
    keep it so the new files are byte-comparable in shape to the old ones.
    """
    path = os.path.join(IMPORT_DIR, name)
    df.to_csv(path, index=True)
    _counts[name] = len(df)
    log(f"  -> {name}: {len(df):,} rows")


def read(dataset, columns=None):
    """Read a whole parquet dataset directory into a DataFrame."""
    path = os.path.join(SRC, dataset)
    if not os.path.isdir(path):
        sys.exit(f"missing dataset: {path} (run ./download_ot.sh first)")
    return pq.read_table(path, columns=columns).to_pandas()


def go_category(aspect):
    """GO aspect letter -> the node label the graph uses. From csvcreation.ipynb cell 28."""
    return {
        "C": "GO cellular component",
        "P": "GO biological process",
        "F": "GO molecular function",
    }.get(aspect, "Error")


# --------------------------------------------------------------------------
# drug_molecule  (was: drugs)
# --------------------------------------------------------------------------
def build_drugs():
    log("drug_molecule -> drug.csv, smiles.csv")
    df = read("drug_molecule", columns=["id", "name", "canonicalSmiles"])

    write(df.loc[:, ["id", "name"]], "drug.csv")

    # smiles.csv feeds the Tanimoto similarity step only; no Drug node in the
    # 2024 graph ever carried a canonicalSmiles property, so nothing loads it.
    smiles = df.loc[:, ["id", "canonicalSmiles"]].dropna(subset=["canonicalSmiles"])
    write(smiles, "smiles.csv")

    # linkedDiseases / linkedTargets are gone from this dataset upstream.
    # Their replacements are clinical_indication and drug_mechanism_of_action.


# --------------------------------------------------------------------------
# target  (was: targets)
# --------------------------------------------------------------------------
def build_targets():
    log("target -> target.csv, go.csv, go_relationships.csv, pathways.csv, targetPathway.csv")
    df = read("target", columns=["id", "approvedName", "approvedSymbol", "go", "pathways"])

    target = df.loc[:, ["id", "approvedName", "approvedSymbol"]].copy()
    # csvcreation.ipynb cell 20: blank names would otherwise become null nodes.
    target["approvedName"] = target["approvedName"].replace("", "no name available")
    write(target, "target.csv")

    # --- GO ---
    go = df.loc[:, ["id", "go"]]
    go = go[go["go"].notna()].explode("go")
    go = go[go["go"].notna()]
    go["go_id"] = go["go"].apply(lambda x: x["id"])
    go["category"] = go["go"].apply(lambda x: go_category(x["aspect"]))
    go = go.drop(columns=["go"])

    # go.csv is the node list: one row per distinct GO term, with the label to
    # create it under.
    nodes = go.loc[:, ["go_id", "category"]].rename(columns={"go_id": "id"})
    nodes = nodes.drop_duplicates(subset="id")
    write(nodes, "go.csv")

    # go_relationships.csv is target -> GO term.
    rels = go.loc[:, ["id", "go_id", "category"]].drop_duplicates()
    write(rels, "go_relationships.csv")

    # --- Reactome pathways ---
    pw = df.loc[:, ["id", "pathways"]]
    pw = pw[pw["pathways"].notna()].explode("pathways")
    pw = pw[pw["pathways"].notna()]
    pw["pathwayId"] = pw["pathways"].apply(lambda x: x["pathwayId"])
    # Upstream renamed this field from `pathwayName` to `pathway`; the CSV
    # header stays `pathwayName` because Scripts/Pathway.txt reads row.pathwayName.
    pw["pathwayName"] = pw["pathways"].apply(lambda x: x["pathway"])
    pw = pw.drop(columns=["pathways"])

    write(pw.loc[:, ["pathwayId", "pathwayName"]].drop_duplicates(subset="pathwayId"),
          "pathways.csv")
    write(pw.loc[:, ["id", "pathwayId"]]
            .rename(columns={"id": "targetId"})
            .drop_duplicates(),
          "targetPathway.csv")


# --------------------------------------------------------------------------
# disease  (was: diseases)
# --------------------------------------------------------------------------
def build_diseases():
    log("disease -> disease.csv (MONDO/EFO/Orphanet only)")
    df = read("disease", columns=["id", "name"])
    # Keep genuine disease ontologies only. 26.06 ships 47,080 rows of which
    # 43% are OBA measurements, HP phenotypes and GO processes -- not diseases.
    df = df[df["id"].str.startswith(("MONDO_", "EFO_", "Orphanet_"))]
    write(df.loc[:, ["id", "name"]], "disease.csv")


# --------------------------------------------------------------------------
# association_overall_direct  (was: associationByOverallDirect)
# --------------------------------------------------------------------------
def build_associations():
    log(f"association_overall_direct -> association_filtered.csv (score >= {ASSOCIATION_SCORE_CUTOFF})")
    # ~7.1M rows / ~1.1 GB across 14 parts. Filter fragment by fragment so the
    # unfiltered table never has to fit in memory at once.
    dataset = ds.dataset(os.path.join(SRC, "association_overall_direct"), format="parquet")
    kept = []
    for i, frag in enumerate(dataset.get_fragments()):
        tbl = frag.to_table(columns=["diseaseId", "targetId", "associationScore"])
        part = tbl.to_pandas()
        part = part[part["associationScore"] >= ASSOCIATION_SCORE_CUTOFF]
        kept.append(part)
        log(f"     part {i}: {tbl.num_rows:,} rows -> {len(part):,} kept")
    df = pd.concat(kept, ignore_index=True)
    # Header stays `score`: Scripts/associationfiltered.txt reads row.score.
    df = df.rename(columns={"associationScore": "score"})
    write(df.loc[:, ["diseaseId", "targetId", "score"]], "association_filtered.csv")


# --------------------------------------------------------------------------
# clinical_indication  (was: indication)
# --------------------------------------------------------------------------
def build_indications():
    log("clinical_indication -> indication.csv")
    df = read("clinical_indication", columns=["drugId", "diseaseId", "maxClinicalStage"])

    # Was one row per drug with an approvedIndications list; now one row per
    # drug-disease-stage. `id` upstream is an opaque hash, NOT the drug id.
    #
    # All clinical stages become TREATS (not just APPROVAL), with the stage
    # kept on the edge so approval-only can be recovered by filtering.
    df = df.rename(columns={"drugId": "id", "diseaseId": "approvedIndications"})
    df = df.dropna(subset=["id", "approvedIndications"])
    df = df.drop_duplicates(subset=["id", "approvedIndications"])
    write(df.loc[:, ["id", "approvedIndications", "maxClinicalStage"]], "indication.csv")


# --------------------------------------------------------------------------
# drug_mechanism_of_action  (was: mechanismOfAction)
# --------------------------------------------------------------------------
def build_moa():
    log("drug_mechanism_of_action -> drugActionTarget.csv")
    df = read("drug_mechanism_of_action", columns=["actionType", "chemblIds", "targets"])
    df = df.dropna(subset=["actionType"])

    # One row per drug x target x action type. These become the 29 named
    # relationship types the pipeline projects in place of TARGETS.
    df = df.explode("chemblIds").explode("targets")
    df = df.dropna(subset=["chemblIds", "targets"])
    df = df.drop_duplicates()
    write(df.loc[:, ["actionType", "chemblIds", "targets"]], "drugActionTarget.csv")


# --------------------------------------------------------------------------
# openfda_significant_adverse_drug_reactions  (was: sideeffects)
# --------------------------------------------------------------------------
def build_sideeffects():
    log("openfda_significant_adverse_drug_reactions -> sideeffect.csv, sideeffect_relationships.csv")
    df = read("openfda_significant_adverse_drug_reactions",
              columns=["chembl_id", "event", "meddraCode"])

    # BREAKING CHANGE from 24.06: meddraCode is still a column but is the empty
    # string on all 118,785 rows -- Open Targets stopped publishing MedDRA codes
    # (MedDRA is a licensed vocabulary). The 2024 graph keyed SideEffect nodes on
    # MeddraCode, which is no longer possible.
    #
    # Key on the MedDRA preferred term instead. 9,982 distinct events here vs
    # 10,085 SideEffect nodes in 2024, so the graph shape barely moves, and
    # nothing downstream reads MeddraCode -- run_pipeline.py only projects the
    # SideEffect label and the CAUSES edges.
    if df["meddraCode"].replace("", pd.NA).notna().any():
        log("     note: meddraCode is populated again upstream -- consider keying on it")

    df = df.dropna(subset=["chembl_id", "event"])
    df = df[df["event"] != ""]

    nodes = df.loc[:, ["event"]].drop_duplicates(subset="event")
    write(nodes, "sideeffect.csv")

    rels = df.loc[:, ["chembl_id", "event"]].drop_duplicates()
    write(rels, "sideeffect_relationships.csv")


# --------------------------------------------------------------------------
# disease_hpo  (was: hpo) and disease_phenotype  (was: diseaseToPhenotype)
# --------------------------------------------------------------------------
def build_phenotypes():
    log("disease_hpo -> phenotype.csv")
    hpo = read("disease_hpo", columns=["id", "name"])
    write(hpo.loc[:, ["id", "name"]].drop_duplicates(subset="id"), "phenotype.csv")

    log("disease_phenotype -> diseaseToPhenotype.csv")
    dp = read("disease_phenotype", columns=["disease", "phenotype"])
    dp = dp.dropna().drop_duplicates()
    write(dp.loc[:, ["disease", "phenotype"]], "diseaseToPhenotype.csv")


def main():
    os.makedirs(IMPORT_DIR, exist_ok=True)
    os.makedirs(ARCHIVE, exist_ok=True)

    log(f"reading Open Targets {RELEASE} from {SRC}")
    build_drugs()
    build_targets()
    build_diseases()
    build_associations()
    build_indications()
    build_moa()
    build_sideeffects()
    build_phenotypes()

    for name in _counts:
        shutil.copy2(os.path.join(IMPORT_DIR, name), os.path.join(ARCHIVE, name))

    print("\n=== CSV row counts ===", flush=True)
    for name, n in sorted(_counts.items()):
        print(f"{name:<32} {n:>10,}")
    print(f"\nwritten to  {IMPORT_DIR}")
    print(f"archived to {ARCHIVE}")


if __name__ == "__main__":
    sys.exit(main())
