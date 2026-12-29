#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for f in afrobat_order_profiles.csv afrobat_order_coefficients.csv afrobat_same_cohort_LOO.csv plant_study_profiles.csv resource_macro_models.csv vertical_resource_recheck.csv; do gzip -n -f -k "outputs/$f"; done
