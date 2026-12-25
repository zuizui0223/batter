#!/usr/bin/env bash
# Usage: bash replay_bandwidth_v2.sh REPO_DIR INTEGRATED_V9.sqlite WORK_DIR
# Runs bandwidth_v1 first (source scores, species traits), then the finger-ratio analysis.
set -euo pipefail
REPO=$(cd "$1" && pwd); V9=$2; WORK=$3
HERE=$(cd "$(dirname "$0")" && pwd)
INTEG=cc7384416715f42d354fd325dc6f70903794d46e
bash "$HERE/../bandwidth_v1/replay_bandwidth.sh" "$REPO" "$V9" "$WORK/v1"
mkdir -p "$WORK/v2"
for f in new_digit_ratio_v14 digit_ratio_overlap_v14; do
  git -C "$REPO" show "$INTEG:prospective/vertical_db_integrated/v14/$f.csv" > "$WORK/v2/$f.csv"; done
OPENBLAS_NUM_THREADS=2 python "$HERE/band_digit.py" "$WORK/v1/out/source_species_scores.csv" "$WORK/v1/species_traits.csv" \
  "$HERE/inputs/dietz2004_digits.csv" "$WORK/v2/new_digit_ratio_v14.csv" "$WORK/v2/digit_ratio_overlap_v14.csv" "$WORK/v2/out" > "$WORK/v2/log.txt"
python "$HERE/contest.py" "$WORK/v2/out/scores_with_ratio.csv" "$WORK/v2/out/contest.csv" >> "$WORK/v2/log.txt"
for f in models_band_digit guild_axes guild_axes_loo contest europe_pooled_rho europe_pair_summary; do
  python - "$HERE/results/$f.csv" "$WORK/v2/out/$f.csv" <<'PY'
import sys, pandas as pd
a, b = (pd.read_csv(p) for p in sys.argv[1:3])
pd.testing.assert_frame_equal(a, b, check_exact=False, rtol=1e-6)
print('PASS', sys.argv[1].split('/')[-1])
PY
done
