set -eu
export OPENBLAS_NUM_THREADS=1
[ -f ranges.npz ] || cp ../sonar_climate_v1/ranges.npz .
if [ "${1:-}" = "full" ]; then
 python acquire.py
 if [ ! -f ../sonar_climate_v1/era_sample.npz ]; then
 (cd ../sonar_climate_v1 && python weather.py 2020 2015 2024 && python sample.py 2020 2015 2024 && sha256sum --quiet -c Weather.sha256)
 fi
 if [ ! -d tiles ]; then
 mkdir -p tiles
 curl -fsSL https://geodata.ucdavis.edu/geodata/landcover/30s/ -o lc
 python ../wooded_sonar_v1/trees.py
 fi
 grep '  tiles/' ../wooded_sonar_v1/INPUTS | sha256sum --quiet -c -
 python global.py
 python mechanism.py
 python traps.py
 python reference.py
 python payoff.py
 python frame.py
 python freeze.py
 python fetch.py
 python profiles.py
fi
python tests.py
python subsets.py
python sensitivity.py
python swap.py
python vertical.py
if [ "${1:-}" = "full" ]; then python vertical_payoff.py; fi
python plot.py
python validate.py
