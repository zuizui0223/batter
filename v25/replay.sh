#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
python v23/analysis.py
python v24/test.py
for job in fit expand stability verify plot; do python "v25/$job.py"; done
