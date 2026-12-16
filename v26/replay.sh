#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
for job in phylo genus_exact morph transfer refit check foliage figure
do
    python "v26/$job.py"
done
