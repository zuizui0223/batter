#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
for job in support anchor distance counts permutation exact exact_extra exact_sensitivity augment training recording known known_match gap verify figure
do
  echo "Running v28/$job.py"
  python "v28/$job.py"
done
