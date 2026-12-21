#!/usr/bin/env bash
set -euo pipefail
REPO=$(realpath "$1")
mkdir -p "$2"
W=$(realpath "$2")
HERE=$(cd "$(dirname "$0")" && pwd)
bash "$HERE/../guild_v5/replay_latest.sh" "$REPO" "$W"
cp -a "$HERE" "$W/guild_v6"
python "$W/guild_v6/build_v6.py" "$W/integrated_v5.sqlite" "$W/integrated_v6.sqlite"
python - "$W" <<'PY'
import sys,sqlite3,json
from pathlib import Path
p=Path(sys.argv[1]); r=json.loads((p/'guild_v6/result.json').read_text())
assert r['base_has_repo_census_v4'] and r['total_observation_rows']==7478
assert r['classified']==253 and r['remaining']==59 and r['mulanje_capture_total']==723
c=sqlite3.connect(p/'integrated_v6.sqlite')
assert c.execute('select count(*) from int_flight_positions').fetchone()[0]==15346
assert c.execute('select count(*) from int_repo_scan').fetchone()[0]==265
print('FULL CANONICAL REPLAY PASS',json.dumps(r))
PY
