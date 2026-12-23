# Can upper-canopy density be separated from internal troughs?

24 December 2026 · [Previous grid and six-layer comparison](../README.md)

![Matched profiles and predictive checks](matched.png)

## Manuscript results

We linked the seventh GEDI PAVD band to all 18,453 previously retained footprints across ten landscapes. Upper-canopy density (30–35 m) covaried with the relative depth of internal vegetation troughs (r = 0.870). Across 70 capture records from 16 recurring species, acoustic PC1 interacted positively with density (0.887, approximate 95% interval 0.267 to 1.507) and trough depth (0.771, 0.286 to 1.255) in separate models. Higher PC1 represents narrower, lower-frequency and longer calls. These species tended to shift toward upper captures relative to species with lower PC1 where both descriptors increased.

Conditional estimates were imprecise for density (0.568, −0.678 to 1.814) and troughs (0.315, −0.835 to 1.465). The standardized shared gradient had a larger interaction (0.853, 0.244 to 1.463) than the standardized density-minus-trough gradient (0.065, −0.525 to 0.654). The mixed-model bootstrap supported the shared association (Holm P = 0.019 for two rotated coefficients), but a separate weighted regression permuting forest labels gave weaker evidence (unadjusted P = 0.061, maximum-statistic P = 0.119). No mechanism was isolated.

Holding out two landscapes together, the mean absolute error in changes in signed interspecific differences in upper share was 0.316 for density, 0.312 for troughs, 0.311 for the shared gradient and 0.381 for the joint model. All exceeded the zero-change error (0.295). The small predictive gain previously seen for the coarser 30–35 m grid did not recur at this footprint aggregation scale. These are overlapping tests of transfer among the same landscapes. Selection of the seventh bin used previous results.

## Interpretation checks

- [Shot audit](audit.csv) and [profiles](profiles.csv). The retained sample is identical to the previous six-layer sample within 5 km of each representative coordinate. For each shot, find the greatest depression in PAVD below the smaller of the two flanking maxima, then divide by peak PAVD. Average these relative depths across shots. This describes vertical troughs without measuring connected flight corridors. Density is the mean seventh-band PAVD including zeros. Neither metric resolves net locations or flight altitudes.
- [Correlations](correlation.csv) and [fits](estimates.csv). Omitting the seventh band from the trough definition yielded r = 0.998 between trough metrics and joint slopes of 0.594 for density and 0.284 for six-layer trough depth. Covariation persisted without sharing a band. Density also correlated strongly with 25–30 m PAVD (r = 0.989). No unique 5 m altitude threshold is inferred. The archived PAI minus five times summed seven-band PAVD is often negative. This diagnostic precludes recovering missing density by subtraction. We use directly queried values throughout.
- [Influence](influence.csv) and [components](components.csv). Conditional density slopes stayed positive under single forest deletions (0.163–0.808), while trough slopes ranged from −0.189 to 0.732. Dropping Madre Selva produced a larger trough estimate than density. Omitting Paracou reduced the shared estimate to 0.292 (−0.007 to 0.592). Across alternative weighting, radius, height, quality and date filters the shared estimate ranged from 0.766 to 0.856. The near scenario has nine forests.
- [Transfer](prediction.csv) and [pair scores](edges.csv). Forest-pair omissions use training-only PCA, repeated training species and standardized predictors. The outcome is the change in signed upper-share differences in the parent analysis. Separate models cross PC1, log digit ratio and log mass with one descriptor. Shared uses the average of the training-standardized descriptors. Joint includes all six terms. Control retains both digit and mass interactions with both descriptors. The two only-PC variants add one PC1 interaction to control. Error averages over species pairs within panel pairs, then panel pairs within forest pairs, then forest pairs. [Two exclusions](excluded.csv) affected only the minimum-ten-captures sensitivity because the training design lacked full rank. All 45 main folds were estimable.

## Analysis and reproduction

The [parent fit](../../fit.py) removes species and panel intercepts from log effort-corrected capture odds. The model allows phylogenetically structured and independent species slopes, with covariance components averaged across the two standardized environments, plus residual and count variance (assumed rho = 0.02). Nominal intervals use t with nine degrees of freedom for ten landscapes. For standardized density D and trough G, shared = (D + G)/sqrt(2 + 2r) and difference = (D − G)/sqrt(2 − 2r). These are contrasts of the same joint fit. The descriptive correlation uses all ten landscapes.

[Simulation](simulation.csv) uses 1,999 draws per null from the constrained REML fit with variance components refitted under the full model. Holm adjustment is separate within the original and rotated pairs. [Permutation](permutation.csv) jointly shuffles landscape profiles 9,999 times under global exchangeability, using count weights and fixed effects without phylogenetic random slopes. Its null and statistic differ from the bootstrap. Neither accounts for all previous exploratory screens.

Run in this directory with Python, NumPy, SciPy, pandas and Matplotlib.

~~~sh
export OPENBLAS_NUM_THREADS=1
python test.py
python contrast.py
python check.py
python predict.py
python draw.py
~~~

[Shot extension](shots.csv.gz) contains the exact integer shot_number, d30 and landscape f. Source is [GFZ gediDB](https://gedidb.readthedocs.io/en/latest/user/tiledb_database.html), V003 GEDI L2B pavd_z_7. The original six-band archive and SHA256 are described in the parent README. Optional regeneration uses tiledb 0.36.1, python fetch.py and then python match.py PATH_TO_EXTRACTED_ARCHIVE. The live source can change. The join verifies coordinates, date, quality and ancillary measurements. Aggregates reproduce the original six bands and troughs before modeling. Sampling covers April 2019 to June 2025 and can differ from capture dates.
