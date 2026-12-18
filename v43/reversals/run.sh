#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
(cd ../../v42 && python3 prepare.py && sha256sum -c inputs.sha256)
sha256sum -c sources.sha256
for script in features check posterior noise sensitivity models habitat summary depth check_models; do
  python3 -u "$script.py"
done
if [[ "${1:-}" == "--figure" ]]; then python3 figure.py; fi
sha256sum -c outputs.sha256
