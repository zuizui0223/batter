#!/bin/sh
# Python 3.11+, numpy, pandas, scipy, matplotlib. Run anywhere inside the repository; about 2 minutes on two cores.
set -e
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=2
for s in 01_voice_and_bone 02_order_food_forests 03_all_traits 04_groups_and_bone_in_insect_eaters 05_forest_counts 06_figures; do python $s.py > results/$s.log; done
sha256sum results/*.csv
