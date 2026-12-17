set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++17 v39/model.cpp -o "$tmp/fit"
"$tmp/fit" v39/main.csv main > "$tmp/main.csv"
python v40/fit.py "$tmp/main.csv"
python v40/check.py
