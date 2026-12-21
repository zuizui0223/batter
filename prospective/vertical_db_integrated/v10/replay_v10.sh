#!/usr/bin/env bash
set -euo pipefail
REPO=$(realpath "$1"); mkdir -p "$2"; W=$(realpath "$2"); HERE=$(cd "$(dirname "$0")" && pwd)
bash "$HERE/../v9/replay_v9.sh" "$REPO" "$W"
python "$HERE/build_v10.py" "$W/integrated_v9.sqlite" "$W/integrated_v10.sqlite" "$W/bulk_raw"
