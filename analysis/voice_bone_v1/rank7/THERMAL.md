# Temperature and compression after environmental and community adjustment

25 December 2026 · [Regional definitions](REGIONS.md) · [Controls](controls.csv) · [Slopes](thermal_partial.csv) · [Holdouts](thermal_scores.csv) · [Forest deletions](thermal_delete.csv) · [Count uncertainty](thermal_noise.csv)

![Association sensitivity and out-of-region prediction](thermal.png)

## Interpretation

In 15 forests, the association between warmer conditions and narrower gaps persisted with site elevation, temperature seasonality, net primary productivity, tree cover and two community composition axes. It was sensitive to elevation support. In 10 forests, adding temperature improved the fully adjusted seven-layer model relative to controls alone but gave worse mean absolute error than a constant gap. The data do not establish an independent temperature mechanism or reliable transfer of compression across regions.

## Observed differences

The same dyad had to occur in two forests in the same block and retain its observed order. Each gap is the absolute difference between effort-adjusted upper shares. Fit signed differences in gaps on signed differences in environmental variables, with no intercept and equal weights per block, then forest pair, then available dyad. Species composition for this descriptive regression uses two principal components of centered capture presence/absence across all 15 forests. This fit is separate from held-region prediction. There are 399 contrasts from 194 dyads and 27 forest pairs, with three blocks and at most 12 independent within-block landscape dimensions.

| Elevation term | Points per °C | Fraction of within-block temperature contrast explained by controls |
|---|---:|---:|
| Site DEM | −5.43 | 71.4% |
| Climate grid | −2.12 | 91.6% |
| Both | +0.75 | 93.6% |

The site DEM estimate stayed negative through all 15 single-site deletions (−10.49 to −0.98). The both-elevations specification is a collinearity stress test. Mocoa has a 569 m reference point and 1,589.5 m in the POWER response. Mean climate, topography and composition cannot be cleanly separated. No slopes are causal warming responses. This exploratory comparison has no independent replication across 399 contrasts.

## Whole-region holdout

Follow the previous geographic blocks. In each fold all focal responses in the held region are excluded from training. Regional means include unlabeled environmental data and species inventories from the held region. Only within-region centered predictors enter the seven-layer scale, with standardization from training sites and clipping at ±2.5. Raw membership indicators are centered within region, training-invariant columns removed and the block scaled to unit total training variance. Presence lists are from the same capture surveys. These predictions require inventories, which depend on detectability and sampling. The roster-free sensitivity excludes that information.

The seven-layer model retains the parent digit ratio, negative log bandwidth, species effects, GEDI profile, effort offsets, panel effects and beta-binomial observation model. A positive exponential multiplier on species rank preserves the predicted order, precluding reversals. The control model includes site elevation, seasonal SD, NPP, cover and composition. The temperature model adds mean temperature. Coefficients have Gaussian regularization with SD 0.35. With 6–7 training sites per fold this is a demanding model and shrinkage matters. The sign of a latent multiplier coefficient alone does not determine observed probability-scale compression.

| Held block | Stable comparisons | Direction with temperature | Fixed MAE | Controls MAE | With temperature MAE |
|---|---:|---:|---:|---:|---:|
| North-east |495|42.7%|23.80|27.93|24.57|
| South |22|49.8%|25.94|39.61|31.30|
| West |61|65.7%|22.10|33.46|21.54|
| Equal-block mean |578 total|52.7%|23.95|33.67|25.81|

Rank accuracy in both forests was 78.1% on the 305 stable dyads and 58.2% across all 787 non-tied comparisons. Joint success for direction and both ranks was 41.6% on the stable subset. Without Mocoa the mean latent temperature slope changed from −0.208 to +0.142 per °C. Alternative partitions gave 46.5–61.6% direction. With the independent reference at rho 0.02, direction averaged 52.3% (central 95% of 3,000 draws 43.8–60.3%). MAE beat fixed spacing in 3.4% of draws conditional on the selected records and fitted predictions. These are not confidence limits over geographic regions.

The 15-forest predictive check uses direct difference regression with within-block predictors and ridge penalty 0.1 on the weighted loss. Training uses only stable dyads outside the held block. Direction accuracy was 42.1%, MAE 31.49 points, versus 27.06 for fixed spacing. The controls-only MAE was 35.78. The model conditions on observed rank persistence and does not itself predict order.

## Sources and replay

[Copernicus DEM GLO-90 via Open-Meteo](https://open-meteo.com/en/docs/elevation-api) sampled at the archived representative coordinates, [frozen response](dem_response.json). [NASA POWER climatologies](thermal_power.json) for 2001–25 give annual temperature, grid altitude and population SD of the twelve monthly T2M means in °C. The previous [environment archive](../macro/environment/ENVIRONMENT.md) supplies 2010–19 MODIS NPP and tree cover. Spatial and temporal supports differ from individual surveys. Use the frozen inputs and parent dependencies from this directory.

~~~sh
export OPENBLAS_NUM_THREADS=1
python prepare_controls.py
python thermal.py
python thermal_partial.py
python sensitivity.py
python thermal_noise.py
python thermal_plot.py
~~~

[Matched predictions](thermal_pairs.csv.gz). Main holdouts use equal region, forest pair, panel pair and dyad weighting where applicable. The all sensitivity scores all non-ties, other excludes the frequent Artibeus lituratus and Carollia perspicillata pair, and deep requires ten captures per record. Verification includes an analytical gradient check, normalization and invariance to held count perturbations with the roster fixed.
