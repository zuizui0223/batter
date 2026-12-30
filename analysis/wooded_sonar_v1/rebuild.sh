set -eu
mkdir -p tiles
cp ../sonar_climate_v1/ranges.npz .
curl -fsSL https://geodata.ucdavis.edu/geodata/landcover/30s/ -o lc
python trees.py
curl -fsSL https://opentopography.s3.sdsc.edu/raster/GEDI_L3/GEDI_L3_vh/GEDI03_rh100_mean_2019108_2022019_002_03_EPSG4326.tif -o height.tif
sha256sum -c INPUTS
python grid.py
