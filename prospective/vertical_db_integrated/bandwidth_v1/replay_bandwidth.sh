#!/usr/bin/env bash
# Replay of the bandwidth analysis from the repository alone.
# Usage: bash replay_bandwidth.sh REPO_DIR INTEGRATED_V9.sqlite WORK_DIR
#   INTEGRATED_V9.sqlite: output of prospective/vertical_db_integrated/v9/replay_v9.sh
set -euo pipefail
REPO=$(cd "$1" && pwd); V9=$(cd "$(dirname "$2")" && pwd)/$(basename "$2"); WORK=$3
HERE=$(cd "$(dirname "$0")" && pwd)
MACRO=689ba2da5d33c3e38c6f31d5ab9df529d122fadd        # analysis/macro-association-db-synthesis-20261220
INTEG=cc7384416715f42d354fd325dc6f70903794d46e        # analysis/vertical-db-integrated-20261221 (v24)
mkdir -p "$WORK/blobs" "$WORK/src" "$WORK/out"
cd "$WORK"
# call parameter tables (11 blobs with a bandwidth column; list in inputs/band_blobs.tsv)
cut -f1 "$HERE/inputs/band_blobs.tsv" | git -C "$REPO" -c fetch.negotiationAlgorithm=noop fetch origin --no-tags --no-write-fetch-head --filter=blob:none --stdin || true
while IFS=$'\t' read -r oid path; do git -C "$REPO" cat-file -p "$oid" > "blobs/$oid.csv"; done < "$HERE/inputs/band_blobs.tsv"
git -C "$REPO" cat-file -p 6ce7eb1b2d8ae2a8c58ffb12ad64509b77cd765f > old_db_v4.sqlite.zip
python -c "import zipfile;z=zipfile.ZipFile('old_db_v4.sqlite.zip');n=[x for x in z.namelist() if x.endswith('.sqlite')][0];open('old_db_v4.sqlite','wb').write(z.read(n))"
git -C "$REPO" show "$INTEG:prospective/vertical_db_integrated/v22/limousin.csv" > limousin.csv
git -C "$REPO" archive "$MACRO" v27/common.py v42/coverage.csv v43/tree.b64 association_review/review.py \
    prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64 | tar -x -C src
python "$HERE/prepare_traits.py" blobs "$HERE/inputs/band_blobs.tsv" "$V9" old_db_v4.sqlite src/v42/coverage.csv species_traits.csv
cmp species_traits.csv "$HERE/inputs/species_traits.csv" && echo "PASS species_traits identical"
OPENBLAS_NUM_THREADS=2 python "$HERE/band_vertical.py" "$V9" species_traits.csv limousin.csv out > out/log.txt
python "$HERE/pair_concordance.py" out/source_species_scores.csv out/pair_concordance.csv
(cd src && OPENBLAS_NUM_THREADS=2 python "$HERE/review_union.py" ../species_traits.csv ../out/review_union.csv)
python "$HERE/summary_figure.py" out > /dev/null
python - "$HERE/results/summary.json" out/summary.json <<'EOF'
import json, sys, math
a, b = (json.load(open(p)) for p in sys.argv[1:3])
def walk(x, y, path=''):
    if isinstance(x, dict):
        for k in x: walk(x[k], y[k], path + '/' + k)
    elif isinstance(x, list):
        for i, (u, v) in enumerate(zip(x, y)): walk(u, v, f'{path}[{i}]')
    elif isinstance(x, float):
        assert math.isclose(x, y, rel_tol=1e-6, abs_tol=1e-9), (path, x, y)
    else:
        assert x == y, (path, x, y)
walk(a, b); print('PASS summary.json identical')
EOF
