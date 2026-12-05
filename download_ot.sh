#!/usr/bin/env bash
#
# Download the Open Targets Platform 26.06 parquet datasets this project needs.
#
# The 24.06 dumps in ./Data/ were fetched by hand in July-August 2024. Open
# Targets renamed every dataset to snake_case singular in release 25.03, so the
# old directory names no longer exist upstream; the mapping is in the RELEASE /
# DATASETS table below and mirrored in PROJECT-GUIDE.md section 6.
#
# Writes to ./Data_26.06/<dataset>/. Re-running skips files already present at
# the right size, so an interrupted download can be resumed.
#
# Total ~1.3 GB, of which association_overall_direct is ~1.1 GB.

set -euo pipefail

RELEASE="26.06"
BASE="https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/${RELEASE}/output"
DEST="$(cd "$(dirname "$0")" && pwd)/Data_${RELEASE}"

# New dataset name            <- what it replaced in ./Data/
DATASETS=(
  drug_molecule                                # drugs
  target                                       # targets
  disease                                      # diseases
  association_overall_direct                   # associationByOverallDirect
  clinical_indication                          # indication
  drug_mechanism_of_action                     # mechanismOfAction
  openfda_significant_adverse_drug_reactions   # sideeffects
  disease_hpo                                  # hpo
  disease_phenotype                            # diseaseToPhenotype
)

mkdir -p "$DEST"

for ds in "${DATASETS[@]}"; do
  mkdir -p "$DEST/$ds"

  # The FTP server serves an HTML index; pull the parquet hrefs out of it.
  parts=$(curl -sS --max-time 120 "$BASE/$ds/" \
          | grep -oE 'href="[^"]*\.parquet"' \
          | sed 's/href="//; s/"//' \
          | sort -u)

  if [ -z "$parts" ]; then
    echo "ERROR: no parquet files listed at $BASE/$ds/" >&2
    exit 1
  fi

  n=$(echo "$parts" | wc -l | tr -d ' ')
  echo "== $ds ($n part(s))"

  for p in $parts; do
    # -C - resumes a partial file; --remote-time keeps the upstream mtime so
    # the release date stays visible on disk.
    curl -sS --fail --max-time 1800 --retry 3 --retry-delay 5 \
         -C - --remote-time \
         -o "$DEST/$ds/$p" "$BASE/$ds/$p" \
      || { echo "ERROR: failed downloading $ds/$p" >&2; exit 1; }
    printf '   %-70s %s\n' "$p" "$(du -h "$DEST/$ds/$p" | cut -f1)"
  done
done

echo
echo "== totals"
du -sh "$DEST"/*/ | sort -k1 -h
echo
du -sh "$DEST"
