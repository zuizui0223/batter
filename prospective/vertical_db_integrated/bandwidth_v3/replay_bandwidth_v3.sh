#!/usr/bin/env bash
# Usage: bash replay_bandwidth_v3.sh REPO_DIR INTEGRATED_V9.sqlite WORK_DIR   (runs v1 and v2 first)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); WORK=$3
bash "$HERE/../bandwidth_v2/replay_bandwidth_v2.sh" "$1" "$2" "$WORK"
mkdir -p "$WORK/v3"
python "$HERE/contest_boot.py" "$WORK/v2/out/scores_with_ratio.csv" "$WORK/v3/contest_boot.csv" > "$WORK/v3/log.txt"
OPENBLAS_NUM_THREADS=2 python "$HERE/guild_figure.py" "$WORK/v2/out/scores_with_ratio.csv" "$WORK/v3/contest_boot_species_all.csv" "$WORK/v3" >> "$WORK/v3/log.txt"
for f in guild_contrasts contest_boot contest_boot_species contest_boot_species_all species_mean_ranks; do
  python - "$HERE/results/$f.csv" "$WORK/v3/$f.csv" <<'PY'
import sys, pandas as pd
a, b = (pd.read_csv(p) for p in sys.argv[1:3])
pd.testing.assert_frame_equal(a, b, check_exact=False, rtol=1e-6)
print('PASS', sys.argv[1].split('/')[-1])
PY
done
