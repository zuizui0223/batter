#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
(cd ../v42 && python3 prepare.py && sha256sum -c inputs.sha256)
python3 audit_presence.py
python3 sampler.py
python3 run.py
python3 predict_audit.py
python3 verify.py
if [[ "${1:-}" == "--figure" ]]; then python3 figure.py; fi
