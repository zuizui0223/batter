#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 prepare.py
mkdir -p results
sha256sum -c inputs.sha256
python3 -u analysis.py
python3 -u check.py data
python3 -u local.py
python3 -u diagnose.py
python3 -u bridge.py
python3 -u fixed/fixed.py data
python3 -u verify.py
if [[ "${1:-}" == "--pdf" ]]; then python3 report.py; fi
