#!/usr/bin/env bash
# Rebuild the integrated DB from the repository, step by step.
# Needs: a batter clone with the census branch fetched, python3 with pandas, numpy, scipy.
# Usage: bash replay_chain.sh /path/to/batter WORKDIR
set -euo pipefail
REPO=$1; W=$2; mkdir -p "$W/ext" && cd "$W"
CENSUS=origin/analysis/vertical-db-expansion-census-20261221
FROZEN=origin/analysis/bat-vertical-community-v20-20261216:prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64
git -C "$REPO" show "$FROZEN" | base64 -d > frozen_inputs.zip
echo "41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2  frozen_inputs.zip" | sha256sum -c
git -C "$REPO" archive "$CENSUS" prospective/vertical_db_expansion | tar -x
S=prospective/vertical_db_expansion
python3 $S/intake_v1/restore.py frozen_inputs.zip v1.sqlite
cp v1.sqlite v2.sqlite && python3 $S/intake_v1/integrate_regional.py v2.sqlite
cp v2.sqlite v3.sqlite && (cd $S/intake_v3 && python3 build_intake.py "$W/v3.sqlite")
for v in 4 5 6 7; do p=$((v-1)); (cd $S/intake_v$v && python3 build_v$v.py "$W/v$p.sqlite" "$W/v$v.sqlite"); done
# four extra repository tables (blob ids are the git object ids)
git -C "$REPO" cat-file -p fc1ab4139bc9a91da9512b01eb2c366438ef1af9 > ext/erasmy_species_act.csv.gz          # reversal_v4, v4-rank-null-holdout-audit-20261207
git -C "$REPO" cat-file -p 21f386be16a5c01e705f2383046fcde070baf49e > ext/nouragues_sabah_pass_features.csv.gz # acoustic-forest-transition-pcc11-20261208
git -C "$REPO" cat-file -p 75c545f5435c204cf4a24c9e3532d89767006841 > ext/malaysia_observed_bands.csv          # same branch, multicontinent_strata_profiles
L=origin/analysis/integrated-3d-sdm-observation-ledger-20261205:prospective/integrated_3d_sdm
for f in observation_rows gps_sources auxiliary_sources; do git -C "$REPO" show $L/$f.csv > ext/i3d_$f.csv; done
HERE=$(dirname "$(readlink -f "$0")")
python3 "$HERE/build_integrated.py" v7.sqlite ext integrated_v1.sqlite
python3 "$HERE/verify_integrated.py" integrated_v1.sqlite ext
python3 "$HERE/cross_tier_concordance.py" integrated_v1.sqlite out_concordance --merge-plots
python3 "$HERE/within_taxon.py" integrated_v1.sqlite out_concordance
