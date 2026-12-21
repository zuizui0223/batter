#!/usr/bin/env bash
# Rebuild integrated DB v9: canonical chain through guild v8, then the v9 consolidation.
# Usage: bash replay_v9.sh /path/to/batter WORKDIR
set -euo pipefail
REPO=$(realpath "$1"); mkdir -p "$2"; W=$(realpath "$2"); HERE=$(cd "$(dirname "$0")" && pwd)
bash "$HERE/../guild_v8/replay_v8.sh" "$REPO" "$W"
python3 "$HERE/extend_v9.py" "$W/integrated_v8.sqlite" "$W/integrated_v9.sqlite"
python3 "$HERE/verify_v9.py" "$W/integrated_v8.sqlite" "$W/integrated_v9.sqlite"
python3 "$HERE/cross_tier_concordance_v9.py" "$W/integrated_v9.sqlite" "$W/out_v9" --merge-plots
echo "V9 REPLAY PASS"
