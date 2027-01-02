#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
if [ "$#" -gt 0 ]; then
 (cd .. && python profiles.py "$1")
fi
python synergy.py
python pairs.py
python audit.py
python mechanism.py
python plot.py
