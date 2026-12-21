#!/usr/bin/env bash
set -euo pipefail
REPO=$(realpath "$1")
mkdir -p "$2"
W=$(realpath "$2")
HERE=$(cd "$(dirname "$0")" && pwd)
bash "$HERE/../guild_v6/replay_v6.sh" "$REPO" "$W"
cp -a "$HERE" "$W/guild_v7"
python "$W/guild_v7/build_v7.py" "$W/integrated_v6.sqlite" "$W/integrated_v7.sqlite"
python - "$W" <<'PY'
import sys,sqlite3,json
from pathlib import Path
p=Path(sys.argv[1]); r=json.loads((p/'guild_v7/result.json').read_text())
assert r['base_has_repo_census_v4'] and r['total_observation_rows']==7478
assert r['classified']==255 and r['remaining']==57 and r['mbam_aux_captures']==47 and r['mbam_paired_camps']==6
c=sqlite3.connect(p/'integrated_v7.sqlite')
assert c.execute('select count(*) from int_flight_positions').fetchone()[0]==15346
assert c.execute('select count(*) from int_repo_scan').fetchone()[0]==265
print('FULL CANONICAL REPLAY PASS',json.dumps(r))
PY
