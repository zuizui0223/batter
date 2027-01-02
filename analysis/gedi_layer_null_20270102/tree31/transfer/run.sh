#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1
python transfer/model.py "$1" 8192
python transfer/sound.py "$1"
cd transfer
python score.py
python report.py
python check.py
