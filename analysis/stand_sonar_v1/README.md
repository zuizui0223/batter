# Range biomass and bat sonar

Descriptive mean peak frequency increases from 37.5 to 66.4 kHz across quartiles of species range mean woody aboveground biomass density. There is no robust independent linear effect of biomass in the phylogenetic models. The exploratory low-height share signal weakens after climate adjustment. The unit of inference is species, not stands.

Run in this directory alongside sonar_climate_v1, eco_sonar_v1 and environmental_ou_v1. Python with numpy, scipy and pandas. The stored compressed tables suffice.

```
export OPENBLAS_NUM_THREADS=1
python analyze.py
python extra.py
python check.py
```

Optional rebuild of environmental tables, with h5py, pyproj, numcodecs and rasterio:

```
cp ../sonar_climate_v1/ranges.npz .
for v in 6.0 7.0; do
 curl -fsSL https://dap.ceda.ac.uk/neodc/esacci/biomass/data/agb/maps/v$v/netcdf/ESACCI-BIOMASS-L4-AGB-MERGED-10000m-fv$v.nc -o agb$v.nc
done
curl -fsSL https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3/land_sea_mask/1052232.0.0 -o land
curl -fsSL https://opentopography.s3.sdsc.edu/raster/GEDI_L3/GEDI_L3_vh/GEDI03_rh100_mean_2019108_2022019_002_03_EPSG4326.tif -o height.tif
sha256sum -c SHA256SUMS
python grid.py
python biomass.py
gzip -nc structure.csv > structure.csv.gz
gzip -nc biomass.csv > biomass.csv.gz
```

ESA CCI Biomass AGB v7, merged 0.1 degree layer, 2015, 2020 and 2024 mean (Mg dry matter per ha), sensitivity to individual years, v6 2020 and log(1+AGB). Nearest ERA5 land fraction >=0.5. Zero values retained. GEDI L3 RH100 mean raster from OpenTopography (2019–2022), valid values 0–100 m. Within each roughly 96 km equal-area cell compute cosine-weighted landscape mean (rh), spatial SD across GEDI pixels (sd), area share with pixel mean below 5 m (low) or at least 20 m (tall). These are landscape proxies, not canopy gap fraction or vertical foliage profiles. Require >=30 valid GEDI pixels and available AGB. Equal weight per retained range cell, including nonforest habitats. The forest sensitivity uses at least ten cells whose assigned RESOLVE points are at least half forest biomes 1–6. This does not isolate pure forest stands. Region decomposition uses the parent ecoregion method. Sources: https://climate.esa.int/en/projects/biomass/data/ and https://portal.opentopography.org/raster?opentopoID=OTSDEM.032022.4326.1

Response voice_low is negative log peak frequency. Rain is mean square-root precipitation. RH denotes nocturnal relative humidity, distinct from lower-case rh. PGLS controls log mass, family and realm combinations, ML lambda grid 0 to 1. Standardized slopes, nominal t probabilities and control-minus-model AICc gains summarized by medians across 20 PHYLACINE trees. five.csv adjusts the five separate structural screens with BH within each tree. All combinations exploratory. Multivariable slopes are unstable because precipitation, AGB, height, cover and LAI are highly correlated. No claims of mediation or causal adaptation. No direct measurement of flying insect biomass.
