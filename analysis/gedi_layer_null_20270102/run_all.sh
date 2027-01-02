#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
(cd joint; for f in match joint contrast sound reassess competition plot; do python "$f.py" > "$f.log"; done)
(cd sdm; for f in evaluate verify turnover flexible plot; do python "$f.py" > "$f.log"; done)
python validate.py
