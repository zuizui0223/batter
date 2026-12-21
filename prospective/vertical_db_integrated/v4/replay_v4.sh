#!/usr/bin/env bash
# Rebuild integrated DB v4: v2 replay -> v3 build (canonical) -> v4 extension.
# Usage: bash replay_v4.sh /path/to/batter WORKDIR   (run from prospective/vertical_db_integrated/v4)
set -euo pipefail
REPO=$1; W=$2; HERE=$(dirname "$(readlink -f "$0")")
bash "$HERE/../v2/replay_v2.sh" "$REPO" "$W"
cd "$W"
python3 "$HERE/../v3/build_v3.py" integrated_v2.sqlite integrated_v3.sqlite
git -C "$REPO" cat-file -p 6ce7eb1b2d8ae2a8c58ffb12ad64509b77cd765f > ext/batter_vertical_db_v4.sqlite.zip   # v4-rank-null-holdout-audit-20261207 reversal_v4
git -C "$REPO" cat-file -p be8a23b2289ab5d33650519a4c24b661191d6a3f > ext/swiss_gap.csv                     # acoustic-forest-transition-pcc11 structure_height_transfer
git -C "$REPO" cat-file -p dfa6ebd20bd4860df98cae43f17d7bf8c681856a > ext/VP10_INPUT.json                   # vertical-profile-observation-resource-20261211
python3 "$HERE/extend_v4.py" integrated_v3.sqlite ext "$HERE/scan/scan_registry.tsv" integrated_v4.sqlite
python3 "$HERE/verify_v4.py" integrated_v3.sqlite integrated_v4.sqlite ext
python3 "$HERE/array_concordance_v4.py" integrated_v4.sqlite out_v2/cohort_species_scores.csv array_concordance_v4.json
