#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
for m in main known guild wingrank no_phy; do python compare.py "$m"; done
python summarize.py
python ecology.py
python plot.py
python ablation.py
