#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p inputs
base=https://raw.githubusercontent.com/zuizui0223/batter/00b6024c8c7b8bb82c93f4413ff1f689fbc6f79c
for f in species species_names traits trait_basis trait_values food_links; do
  test -s inputs/$f.csv.gz || curl -fsSL --retry 1 "$base/database/tables/$f.csv.gz" -o inputs/$f.csv.gz
done
base=https://raw.githubusercontent.com/zuizui0223/batter/b00152bb8b5e001665263b8424fb1af6c040743e
for f in analysis/ct_segment_roles_v1/total_traits.csv analysis/nonfruit_digit_completion_v1/target_audit.csv analysis/nonfruit_digit_completion_v1/measurement_totals.csv; do
  test -s "inputs/$(basename "$f")" || curl -fsSL "$base/$f" -o "inputs/$(basename "$f")"
done
test -s inputs/PHYLACINE_1.2.1.zip || curl -fsSL --retry 1 https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip -o inputs/PHYLACINE_1.2.1.zip
test -s inputs/wc2.1_10m_bio.zip || curl -fsSL --retry 1 https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip -o inputs/wc2.1_10m_bio.zip
python - <<'PY'
import hashlib,pandas as pd
from pathlib import Path
for r in pd.read_csv('outputs/input_receipts.csv').itertuples():
 p=Path('inputs')/r.file
 assert p.stat().st_size==r.bytes and hashlib.sha256(p.read_bytes()).hexdigest()==r.sha256,r.file
print('exact snapshot verified')
PY
