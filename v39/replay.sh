set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python v39/prepare.py
g++ -std=c++17 -O3 v39/model.cpp -o "$tmp/fit"
for mode in main edge wide ten omit null low2 bb noM noS; do
  case "$mode" in ten|omit|low2|noM|noS) input=$mode;; *) input=main;; esac
  "$tmp/fit" v39/$input.csv "$mode" > "$tmp/$mode.csv"
done
python v39/analyze.py "$tmp"
python v39/verify.py
