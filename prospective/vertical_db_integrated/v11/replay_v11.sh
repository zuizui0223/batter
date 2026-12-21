#!/usr/bin/env bash
set -euo pipefail
REPO=$(realpath "$1");mkdir -p "$2"; W=$(realpath "$2"); HERE=$(cd "$(dirname "$0")" && pwd)
bash "$HERE/../v10/replay_v10.sh" "$REPO" "$W"
python "$HERE/build_v11.py" "$W/integrated_v10.sqlite" "$W/integrated_v11.sqlite" "$W/bulk_raw_v11"
