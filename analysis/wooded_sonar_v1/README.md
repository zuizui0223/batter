# Vegetation height within wooded landscapes and bat sonar

## Design

WorldCover tree-class fraction in 2,651 tiles at 30 arcseconds from https://geodata.ucdavis.edu/geodata/landcover/30s/ and OpenTopography GEDI03 mean RH100 from April 2019 to January 2022. Inputs checked against the vegetation analysis hashes. WorldCover tile names do not identify the observation year. Each WorldCover pixel center samples the containing GEDI raster cell. Adjacent pixels can share a height. Thresholds of 30%, 50% and 70% refer to the fraction of land classified as trees, not crown closure. Retain RH100 between 0 and 100 m. Within each of 14,470 PHYLACINE cells area-weight by cosine latitude. Require at least 30 matched pixel equivalents per cell. Average cell metrics equally within each range. Pooled sensitivity weights all matched pixels across the range by area, including sparse cells.

Mean is conditional mean RH100, spread is the within-cell spatial SD of matched heights and short is the matched share below 10 m. Neither stem spacing, vertical foliage profiles nor gaps along flight paths are measured. The range masks represent potential distributions, not confirmed use. Spatial autocorrelation, observation error and the uneven GEDI footprint remain limitations.

The primary exploratory family includes 3 metrics at 50% by 5 responses with rainfall and range tree fraction. Also adjust for mass, family, realm and phylogeny using the parent PGLS approach. Report medians of standardized coefficients, nominal two-sided p and BH q computed per tree across 20 trees. Voice_low is minus log peak frequency. Positive coefficients mean lower calls. Other subsets and models are sensitivity analyses. Common panels require at least 10 qualifying cells at 70%.

## Reproduce

From this directory alongside the parent analysis folders, use Python with numpy, pandas and scipy. Optional grid rebuild uses bash rebuild.sh with pyproj, rasterio and Pillow. The deposited grid is sufficient for fitting.

```
export OPENBLAS_NUM_THREADS=1
python analyze.py
python check.py
```

## Results

Mean peak frequencies across quartiles of mean wooded height were 41.5, 41.7, 55.4 and 63.9 kHz (92 species each). Mean height correlates with tree fraction at 0.87 and rainfall at 0.80. None of the 15 adjusted tests in tests.csv resolves an independent effect. For mean height vs voice_low the nominal median p was 0.191, with 0.186 and 0.221 in the matched 366 species at 50% and 70%. Direct acoustic records only gave p = 0.828. These data cannot establish whether stand-scale echo clutter selects for particular calls.
