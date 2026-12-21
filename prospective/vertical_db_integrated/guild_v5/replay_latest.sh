#!/usr/bin/env bash
set -euo pipefail
REPO=$(realpath "$1")
mkdir -p "$2"
W=$(realpath "$2")
HERE=$(cd "$(dirname "$0")" && pwd)
# Canonical census v4 includes repo-wide trait and 3D-position lineage.
bash "$HERE/../v4/replay_v4.sh" "$REPO" "$W"
# Copy scripts and their CSV snapshots to workdir, avoiding edits to tracked output.
cp -a "$HERE/../guild_recovery_20261221" "$W/guild_recovery"
cp -a "$HERE" "$W/guild_v5"
python "$W/guild_recovery/build_v4.py" "$W/integrated_v4.sqlite" "$W/integrated_v4_plus_guild.sqlite"
python "$W/guild_v5/build_latest_guild.py" "$W/integrated_v4_plus_guild.sqlite" "$W/integrated_v5.sqlite"
python - "$W" <<'PY'
import json,sys,sqlite3
from pathlib import Path
p=Path(sys.argv[1]);r=json.loads((p/'guild_v5/result.json').read_text())
assert r['base_has_repo_census_v4'] and r['total_observation_rows']==7478
assert r['legacy_guild_known']==244 and r['remaining_unknown']==68
c=sqlite3.connect(p/'integrated_v5.sqlite')
assert c.execute('select count(*) from int_flight_positions').fetchone()[0]==15346
assert c.execute('select count(*) from int_repo_scan').fetchone()[0]==265
print('FULL CANONICAL REPLAY PASS',json.dumps(r))
PY
