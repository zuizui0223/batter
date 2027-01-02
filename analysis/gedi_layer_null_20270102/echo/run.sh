#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
if [ "$#" -gt 0 ]; then python profiles.py "$1"; fi
python model.py
python check.py
python plot.py
