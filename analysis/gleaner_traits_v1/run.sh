#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c inputs.sha256
python fit.py
python within.py
sha256sum -c results.sha256
