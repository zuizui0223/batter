# Landscape predictors of vertical spacing

25 December 2026 · [Macro dyads](../MACRO.md) · [Model](../../rank7/README.md) · [Inputs](environment.csv) · [Macro scores](transfer.csv) · [Seven-layer scores](sdm.csv) · [Capture uncertainty](uncertainty.csv)

![Double-forest holdout comparison](transfer.png)

## Findings

The strongest exploratory signals in the seven-layer model were temperature for direction and tree cover for magnitude error. Among 45 simultaneously withheld forest pairs, the temperature model correctly identified 57.3% of expansion/compression directions and reduced MAE by 0.65 percentage points against a constant gap. For tree cover these numbers were 56.0% and 0.93 points. The latter won in 23/45 forest pairs. Predicted absolute shifts remained small, about 7 points versus 23.2 observed. Each single-predictor scale coefficient was negative in all 45 overlapping fits. The two predictors correlate (r = 0.70 across ten forests). Their exploratory joint fit reached 55.9% and a 0.28 point gain, below both individual fits. A negative coefficient contracts the latent rank scale, with the actual gap also depending on the observation link and profile.

On 391 comparisons with at least ten captures per record, temperature reached 62.7% and tree cover 58.8%. Excluding Artibeus lituratus versus Carollia perspicillata yielded 54.8% and 56.9%. The independent observation model with overdispersion 0.02 favored the temperature and cover models over constant spacing in 67.2% and 61.8% of draws. At 0.10 these declined to 55.0% and 36.4%. These are conditional draw fractions. They do not measure significance, selection uncertainty or generalization to new regions. All covariate comparisons are exploratory.

## Two different transfer tests

1. [Forest-scale contrasts](forecasts.csv). Use repeated dyads from 26 landscapes. For every forest pair fit the signed change in absolute upper-share gap on the signed change in a predictor, excluding both forests entirely from training. Zero intercept preserves contrast symmetry. Equal weight per forest pair, least squares with a fixed 1/1.1 slope multiplier. Require at least five forests and three training edges in every fold. Candidate support varies. The main scope conditions on observed order persistence, while all includes reversals. Refit with 2,000 forest label permutations per landscape variable and Holm-adjust the 11 one-sided gain tests. None survived (smallest adjusted P = 0.50). Smaller recording networks did not permit environmental transfer at these thresholds.
2. [Seven-layer model](sdm_edges.csv). Hold out both methods in each pair of ten matched forests, re-estimate on the other 28 landscapes and evaluate 1,146 stable capture comparisons, 383 dyads. Use the previous seven-layer profile throughout, substituting each covariate for the rank multiplier driver. Retain the original d30 analysis as a numerical replay check. Environment scaling is fit in training only. Other landscapes without the matched profile enter as neutral context. Double holdouts predict vertical allocation conditional on occurrence. No independent validation of the seven layers or horizontal scores is implied. Forest comparison weights and data coverage differ from the first test. The figure's focal pair is identified above. The 50% guideline is descriptive. [Uncertainty](../../rank7/noise.py) reuses each record draw across comparisons as in the parent analysis, with 3,000 draws per assumed overdispersion and the observed stable set fixed.

## Community composition

Conditional on observed survey species lists, exclude both focal species, then measure richness or mean pairwise absolute difference in log digit ratio (capture) or negative log bandwidth (acoustic) among at least three other measured taxa for dispersion. Detection and study coverage affect membership. This is not an inventory-free forecast. Across 15 capture forests (90 forest pairs), dispersion gave 59.0% accuracy and 0.54 point lower MAE. A post hoc species-label shuffle gave P = 0.0155, unadjusted. With dyads weighted equally in training and scoring, accuracy fell to 44.5% and gain to −0.70. Removing the focal pair before retraining reduced gain to −0.04. Precipitation also lost its gain after that exclusion. [Robustness](robust.csv) and [reweighting](checks.csv) show dependence on influential dyads. These post hoc comparisons do not demonstrate competition. The macro min10 check uses summed archived survey counts, which may include overlapping panels. The seven-layer deep check instead uses each record.

## Data and reproduction

[Coordinates](locations.csv) come from forest_coordinate_candidates in the BatVerticalDB v0.9 design snapshot inside BatVertical_layers_v1.zip (SHA256 a5344c28cfdb4beb15322487d694afb50561cc9a486e58b0cee75836b575c5fb). Canopy and wood fraction use forest_environment_sources. [Grid summaries](grid.csv) are the archive's results/profiles.csv, 2019–23 GEDI 12 km cells. Effective layers equal exp(Shannon entropy of normalized PAVD). The seven-layer fit uses the parent matched profiles. Landscape reference points are approximate, especially Aargau.

[Climate](power.csv) uses NASA POWER 2001–25 climatological mean temperature (°C), precipitation (mm/day) and monthly precipitation CV. [MODIS](modis.csv) uses ORNL DAAC subsets with 2 km requested on each side. MOD17A3HGF annual NPP (kg C per square metre) and MOD44B percent tree cover were averaged over 2010–19 using pixels valid in every year, range filters only. Loss is 2010–12 minus 2017–19 mean tree cover in points. It is a proxy for cover change, not a measured disturbance event. Neither climate nor satellite windows were synchronized to each survey. Query URLs, valid pixel counts and annual means are retained.

Run from this directory on Linux with parent dependencies. Optional climate.py and modis.py refresh external archives. Use frozen CSVs for replay.

~~~sh
export OPENBLAS_NUM_THREADS=1
python transfer.py
python checks.py
(cd ../../rank7 && python extend.py && python noise.py)
python combine.py
~~~

checks.py also runs robust.py. Only rank7.py's optional scale covariates were extended. Default model predictions were checked against the archived paired results.
