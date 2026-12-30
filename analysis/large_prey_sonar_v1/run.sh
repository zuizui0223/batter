set -eu
export OPENBLAS_NUM_THREADS=1
[ -e ranges.npz ] || cp ../sonar_climate_v1/ranges.npz .
if [ "${1:-}" = full ]; then
 python fetch.py
 if [ ! -d tiles ]; then
  mkdir -p tiles
  curl -fsSL https://geodata.ucdavis.edu/geodata/landcover/30s/ -o lc
  python ../wooded_sonar_v1/trees.py
 fi
 grep '  tiles/' ../wooded_sonar_v1/INPUTS | sha256sum --quiet -c -
 python life.py
 python uk.py
 python us.py
 python diet.py
 python lit.py
 python fix.py
fi
if [ ! -f ../sonar_climate_v1/era_sample.npz ]; then
 (cd ../sonar_climate_v1 && python weather.py 2020 2015 2024 && python sample.py 2020 2015 2024 && sha256sum --quiet -c Weather.sha256)
fi
python model.py
python sizes.py
python contrast.py
if [ "${1:-}" = full ]; then python matching.py; fi
python verify.py
