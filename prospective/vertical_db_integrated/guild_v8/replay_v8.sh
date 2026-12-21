#!/usr/bin/env bash
set -euo pipefail
REPO=$(realpath "$1")
mkdir -p "$2"
W=$(realpath "$2")
HERE=$(cd "$(dirname "$0")" && pwd)
bash "$HERE/../guild_v7/replay_v7.sh" "$REPO" "$W"
cp -a "$HERE" "$W/guild_v8"
python "$W/guild_v8/build_v8.py" "$W/integrated_v7.sqlite" "$W/integrated_v8.sqlite"
python - "$W" <<'PY'
import sys,sqlite3,json
from pathlib import Path
p=Path(sys.argv[1]); r=json.loads((p/'guild_v8/result.json').read_text())
assert r['base_has_repo_census_v4'] and r['total_observation_rows']==7478
assert r['classified']==256 and r['remaining']==56 and r['dja_captures']==322 and r['dja_habitat_rows']==96
c=sqlite3.connect(p/'integrated_v8.sqlite')
assert c.execute('select count(*) from int_flight_positions').fetchone()[0]==15346
assert c.execute('select count(*) from int_repo_scan').fetchone()[0]==265
print('FULL CANONICAL REPLAY PASS',json.dumps(r))
PY
