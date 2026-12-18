#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
(cd ../../v42 && python3 prepare.py && sha256sum -c inputs.sha256)
sha256sum -c sources.sha256
python3 analyze.py
python3 wing_check.py
python3 verify.py
python3 verify_wing.py
if [[ "${1:-}" == "--figure" ]]; then python3 figure.py; fi
sha256sum -c outputs.sha256
