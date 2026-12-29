#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for f in matched_food_adjustment.csv native_three_layer_pairs.csv panel_distance_correlations.csv tiered_models.csv; do gzip -n -f -k "outputs/$f"; done
