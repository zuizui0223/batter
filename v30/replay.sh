#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python v28/gap.py
for script in analysis context paired threshold thinning verify
do
  python "v30/$script.py"
done
