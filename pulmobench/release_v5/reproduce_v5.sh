#!/usr/bin/env bash
# PulmoBench v5 -- independent reproduction.
#
# Downloads every public input at a pinned version, verifies its checksum,
# rebuilds PulmoKG, re-runs the full PulmoBench pipeline and compares each
# result file with the released digests. Intended to be run by someone outside
# the study on a clean machine.
#
# Requirements: bash, curl, Docker (>= 8 GB RAM to Docker), Python 3.13,
# ~20 GB free disk, network access to EBI, Harvard Dataverse, GitHub, AWS S3,
# NLM and openFDA. The learned robustness check takes several CPU hours.
#
#   bash pulmobench/release_v5/reproduce_v5.sh            # from the repository root
#   SKIP_LEARNED=1 bash pulmobench/release_v5/reproduce_v5.sh   # without learned models
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT=$(pwd)
KG=external_kgs
REL=pulmobench/release_v5
export PYTHONHASHSEED=0

say() { printf '\n== %s\n' "$*"; }

say "Python environment"
[ -d .venv ] || python3 -m venv .venv
./.venv/bin/pip install -q -r $REL/requirements-lock.txt

say "Inputs (pinned versions)"
mkdir -p $KG/drkg $KG/biokg $KG/mesh Data_26.06
bash download_ot.sh
OT=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.06/output/association_by_datasource_direct
mkdir -p Data_26.06/association_by_datasource_direct
for f in $(curl -s $OT/ | grep -oE 'part-[^"]+\.parquet' | sort -u); do
  [ -f Data_26.06/association_by_datasource_direct/$f ] || curl -s -o Data_26.06/association_by_datasource_direct/$f $OT/$f
done
fetch() { [ -f "$2" ] || curl -sL -o "$2" "$1"; }
fetch "https://dataverse.harvard.edu/api/access/datafile/6180617" $KG/pkg_6180617
fetch "https://dataverse.harvard.edu/api/access/datafile/6180616" $KG/pkg_edges.csv
fetch "https://github.com/hetio/hetionet/raw/main/hetnet/json/hetionet-v1.0.json.bz2" $KG/hetionet.json.bz2
[ -f $KG/hetionet.json ] || bunzip2 -k $KG/hetionet.json.bz2
fetch "https://dgl-data.s3-us-west-2.amazonaws.com/dataset/DRKG/drkg.tar.gz" $KG/drkg/drkg.tar.gz
[ -f $KG/drkg/drkg.tsv ] || tar -xzf $KG/drkg/drkg.tar.gz -C $KG/drkg
fetch "https://github.com/dsi-bdi/biokg/releases/download/v1.0.0/biokg.zip" $KG/biokg/biokg.zip
[ -f $KG/biokg/biokg.links.tsv ] || unzip -qo $KG/biokg/biokg.zip -d $KG/biokg
fetch "https://github.com/monarch-initiative/mondo/releases/download/v2026-09-01/mondo.obo" $KG/mondo.obo
fetch "https://raw.githubusercontent.com/DiseaseOntology/HumanDiseaseOntology/v2026-09-30/src/ontology/doid.obo" $KG/doid.obo
fetch "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2026-10-06.txt" $KG/hgnc_complete_set.txt
fetch "https://nlmpubs.nlm.nih.gov/projects/mesh/2025/asciimesh/d2025.bin" $KG/mesh/d2025.bin
fetch "https://nlmpubs.nlm.nih.gov/projects/mesh/2025/asciimesh/c2025.bin" $KG/mesh/c2025.bin

say "Checksums"
shasum -a 256 -c $REL/input_checksums.sha256 --quiet && echo "all inputs match"

say "PulmoKG (Neo4j 5.20 from Open Targets 26.06)"
./.venv/bin/python build_csvs.py
docker compose up -d
until docker compose exec -T neo4j cypher-shell -u neo4j -p password "RETURN 1" >/dev/null 2>&1; do sleep 3; done
./.venv/bin/python run_load.py

say "PulmoBench pipeline"
if [ -n "${REVERIFY:-}" ]; then
  # Live OLS4 / openFDA queries: their answers can change after the release.
  ./.venv/bin/python pulmobench/verify_panel_v4.py
  ./.venv/bin/python pulmobench/make_panel_v1_2.py
  ./.venv/bin/python pulmobench/extension_panel_v5.py
else
  cp $REL/panel_v1.2.json pulmobench/panel_v1.2.json
  cp $REL/extension_panel_v5.json pulmobench/extension_panel_v5.json
fi
./.venv/bin/python pulmobench/association_rebuild_v5.py
./.venv/bin/python pulmobench/benchmark_v5.py --kg-dir $KG
if [ -z "${SKIP_LEARNED:-}" ]; then
  # Thread counts mirror the released runs exactly (thread count affects
  # floating-point summation order): main tasks 2 threads, all models in one
  # process; BioKG tasks one process per model with 1 thread; drug-class
  # sensitivity tasks R-GCN and DistMult with 1 thread.
  ./.venv/bin/python pulmobench/learned_v5.py prepare --kg-dir $KG
  for t in $(ls tempResults/learned_v5_tasks/*.pkl | xargs -n1 basename | sed 's/\.pkl$//'); do
    case "$t" in
      *-classout) ;;
      BioKG__*) for m in distmult complex rotate rgcn; do
                  ./.venv/bin/python pulmobench/learned_v5.py train --task "$t" --threads 1 --models $m
                done ;;
      *)        ./.venv/bin/python pulmobench/learned_v5.py train --task "$t" --threads 2 ;;
    esac
  done
  ./.venv/bin/python pulmobench/learned_v5.py prepare --kg-dir $KG --class-holdout
  for t in $(ls tempResults/learned_v5_tasks/*-classout.pkl | xargs -n1 basename | sed 's/\.pkl$//'); do
    ./.venv/bin/python pulmobench/learned_v5.py train --task "$t" --threads 1 --models rgcn,distmult
  done
  ./.venv/bin/python pulmobench/learned_v5.py collect
fi

say "Comparison with released results"
./.venv/bin/python pulmobench/result_digest.py check $REL/expected_results.sha256
