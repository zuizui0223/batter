#!/usr/bin/env bash
# Rebuild integrated DB v2 from the repository: v1 chain, then the v2 extension.
# Usage: bash replay_v2.sh /path/to/batter WORKDIR   (run from prospective/vertical_db_integrated/v2)
set -euo pipefail
REPO=$1; W=$2; HERE=$(dirname "$(readlink -f "$0")"); V1="$HERE/../v1"
bash "$V1/replay_chain.sh" "$REPO" "$W"
cd "$W"
git -C "$REPO" cat-file -p 87f5dfe327292683113f551f9f12d9becede923d > ext/rex2011_external_heights.csv       # isotope_transfer, v4-rank-null-holdout-audit-20261207
git -C "$REPO" cat-file -p 2659578881535ac129022f0fd595eb1724831319 > ext/conenna_species.csv                # sister_vertical_contact/macro_traits
git -C "$REPO" cat-file -p a4c2ef788cf6dc36178bb69a4f7569a35600c703 > ext/measured_species.csv               # ext12_phylogenetic_fd_transfer
git -C "$REPO" cat-file -p 5799ff9d0e37a71eeccc932526c839be2c890889 > ext/macro_foraging_wings_species.csv   # outputs/macro_foraging_wings
python3 "$HERE/extend_v2.py" integrated_v1.sqlite ext "$HERE/v2_sources" integrated_v2.sqlite
python3 "$HERE/verify_v2.py" integrated_v1.sqlite integrated_v2.sqlite ext "$HERE/v2_sources"
python3 "$HERE/cross_tier_concordance_v2.py" integrated_v2.sqlite out_v2 --merge-plots
python3 "$HERE/within_taxon_v2.py" integrated_v2.sqlite out_v2
