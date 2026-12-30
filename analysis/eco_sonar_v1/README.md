# Ecoregional scale of bat peak frequency

369 species intersect 754 terrestrial ecoregions at 14,049 of 14,470 sampled range cells. Excludes Rock and Ice and unassigned points. The association with dry conditions is clearest among ecoregions in the same biome. The within-ecoregion term is weak. Evidence of different slopes is inconclusive. This is a comparative study of species range summaries, not of individual behavior or species-level shifts across sites.

## Reproduce

From this directory with NumPy, SciPy and pandas, keep sibling sonar_climate_v1 and environmental_ou_v1 at the parent revision.

```
export OPENBLAS_NUM_THREADS=1
cp ../sonar_climate_v1/ranges.npz .
gzip -dc cells.csv.gz >cells.csv
python model.py
python overlap.py
```

Optional reconstruction of the gridded overlay with pyogrio, pyproj and shapely 2. Source: Dinerstein et al. (2017) RESOLVE Ecoregions 2017, CC BY 4.0, https://developers.google.com/earth-engine/datasets/catalog/RESOLVE_ECOREGIONS_2017 . Derived legend, subsampled assignments and range shares are adaptations under CC BY 4.0 https://creativecommons.org/licenses/by/4.0/ .

```
curl -fsSL https://storage.googleapis.com/teow2016/Ecoregions2017.zip -o eco.zip
echo 'be36d6209e443038d02e309f0447c6e7f2a62f5fe60c605ffe90d064952f2a60  eco.zip' | sha256sum -c -
unzip -o eco.zip
python overlay.py
```

Optional cells.py requires first rebuilding era_sample.npz per sonar_climate_v1 and inputs/bio12.gri per trait_niche_evolution_v1. cells.csv.gz stores square root precipitation and sums of RH and benefit across n eligible warm ERA5 samples per range cell. The precipitation source grid is coarse (3 degrees), limiting within-region contrasts.

## Estimates

Each equal-area range cell (~96 km wide) contains 25 sampling points. In the main overlay, assigned terrestrial points share one cell weight. Land weights by sampled terrestrial fraction. Center uses one point. points.npz uses zero-based row indices of legend.csv, -1 unassigned. membership.csv.gz uses ECO_ID. Species are not replicated by ecoregion. Biome categories in biomes.csv use the largest range fraction (not necessarily a majority), with raw means. IDs 1, 7, 4 and 13 are tropical/subtropical moist broadleaf forests, tropical/subtropical grasslands/savannas/shrublands, temperate broadleaf/mixed forests and deserts/xeric shrublands. Model fractions use all memberships.

Climate is partitioned before standardization. Over the union of sampled ranges, bio is the biome mean, eco the ecoregion mean minus biome mean, local the cell value minus ecoregion mean. Region equals bio plus eco. Aggregate each over the species range, weighting weather by eligible observations and precipitation by mapped cells. Check sums against total. benefit is predicted extra reach of 25 vs 50 kHz from the parent scenarios.

results.csv uses separate standardized PGLS models, each controlling for log mass, family and realm combinations, ML lambda grid 0 to 1 by 0.05. voice_low is negative log peak frequency. Negative slopes mean higher frequency under wetter conditions. region_minus_local compares slopes in common units. Median estimates and nominal two-sided t probabilities across 20 PHYLACINE trees (5 for overlay variants) are exploratory and uncorrected. Ranges reflect tree sensitivity. gain is control AICc minus model AICc. overlap.csv checks additional residual covariance from cosine similarity of ecoregion shares or grid occupancy via REML grid at fixed phylogenetic lambda 0.6. It cannot remove all spatial or historical confounding. The result does not isolate causes or demonstrate selection.
