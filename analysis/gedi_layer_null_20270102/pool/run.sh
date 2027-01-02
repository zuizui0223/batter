#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
(cd ../joint && python match.py)
python pool.py
python ordering.py
python vertical.py
python plot.py
