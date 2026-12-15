#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python v17/check.py
python v18/matched.py
for script in prepare test stress paircheck gaps deletion; do python "v19/$script.py"; done
python v20/analysis.py
python v20/verify.py
