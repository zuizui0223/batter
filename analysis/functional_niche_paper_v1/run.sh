#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c inputs.sha256
for task in fit partition special figures scale crossplot check; do python "$task.py"; done
