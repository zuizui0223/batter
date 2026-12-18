#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd ../../v42 && python3 prepare.py && sha256sum -c inputs.sha256)
sha256sum -c sources.sha256
python3 records.py
python3 bridge.py --v45 inputs/v45_pairs.csv --turnover ../turnover/results/contrasts.csv
python3 conditional.py
python3 predict.py
python3 check_predictions.py
python3 alignment.py
python3 order_reference.py
python3 verify.py
if [[ "${1:-}" == "--figure" ]]; then python3 figure.py; fi
sha256sum -c outputs.sha256
