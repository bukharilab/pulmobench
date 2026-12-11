"""Pinned Open Targets archive layouts used by the release experiment."""

from pathlib import Path

FTP = "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform"
RELEASES = ("21.06", "22.06", "23.06", "24.06", "25.06", "26.06")
LEGACY = {
    "drug_molecule": "molecule",
    "target": "targets",
    "disease": "diseases",
    "association_overall_direct": "associationByOverallDirect",
    "association_by_datasource_direct": "associationByDatasourceDirect",
    "clinical_indication": "indication",
    "drug_mechanism_of_action": "mechanismOfAction",
    "openfda_significant_adverse_drug_reactions": "fda/significantAdverseDrugReactions",
    "disease_hpo": "hpo",
    "disease_phenotype": "diseaseToPhenotype",
}
MODERN = {name: name for name in LEGACY}
DATASETS = {
    release: dict(LEGACY) for release in RELEASES[:4]
}
DATASETS["21.06"].update({
    "openfda_significant_adverse_drug_reactions": "faers/parquet/significant",
    "reactome_pathway_names": "reactome",
})
DATASETS["25.06"] = {**MODERN, "clinical_indication": "drug_indication"}
DATASETS["26.06"] = MODERN


def archive_url(release):
    layout = "output/etl/parquet" if release in RELEASES[:4] else "output"
    return f"{FTP}/{release}/{layout}/"


def dataset_url(release, name):
    if release == "21.06" and name == "faers/parquet/significant":
        return f"{FTP}/{release}/output/{name}/"
    return archive_url(release) + name + "/"


def dataset_path(source, release, dataset):
    name = DATASETS[release][dataset]
    if name is None:
        return None
    path = Path(source) / name
    # Accept the flat fda cache used by existing project downloads.
    if "/" in name and not path.is_dir():
        cached = Path(source) / name.split("/")[0]
        if any(cached.glob("*.parquet")):
            return cached
    return path


def score_column(schema):
    return "associationScore" if "associationScore" in schema else "score"
