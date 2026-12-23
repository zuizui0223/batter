# Which vegetation profiles predict acoustic differences in vertical use?

24 December 2026 · Exploratory extension of [the phylogenetic analysis](../README.md)

![Interaction estimates and predictive error](structure.png)

## Manuscript results

Across ten landscapes, species producing narrower, lower-frequency and longer calls showed a stronger relative shift toward upper captures where upper-canopy plant area volume density (PAVD) was higher. The association was strongest statistically in the 30–35 m bin of the archived grid (PC1 interaction 0.944, approximate 95% interval 0.437 to 1.451, Holm P = 0.016 across seven grid bins). The interaction stayed positive after removing any one forest (0.421–1.027) or species (minimum 0.731). The estimated phylogenetic slope variance reached zero. Restricting among-species slope variation to phylogenetic covariance yielded 0.896 (0.355 to 1.437).

In the separate footprint comparison, internal trough depth had the smallest nominal P (0.784, 0.283 to 1.284, Holm P = 0.0502 across eight descriptors). Trough depth remained associated after accounting for within-landscape heterogeneity (0.730, 0.195 to 1.266). Its correlation with 25–30 m PAVD was 0.828. When both entered the model, their respective intervals widened to −0.407 to 1.539 and −0.792 to 1.421. Heterogeneity alone had an uncertain interaction (−0.645, −1.603 to 0.313). Adjacent grid layers also proved difficult to separate in joint fits. These comparisons support an upper-canopy association while leaving the responsible vertical feature unresolved.

## Transfer and boundaries

For 45 overlapping pairs of held-out forests, mean absolute error in the change in signed interspecific upper-share difference was 0.295 for zero change, 0.297 for digit ratio and mass interacting with grid 30–35 m PAVD, and 0.285 after adding acoustic PC1 (direction accuracy 60.5%). Only this grid bin beat zero change among the 15 full models. PC1 plus mass alone yielded 0.276. The full model beat zero change in 25 pairs. Removing pairs involving Madre Selva from scoring reversed the mean gain (−0.0037). With at least ten captures per record, full-model error was 0.302 versus 0.281 for zero change. Predictive improvement is fragile. Selection across descriptors used these same folds. External validation remains open.

The response is effort-adjusted two-stratum capture allocation. Seven bins describe vegetation. No direct seven-bin bat heights, flight paths or net-level geometry were observed. Only ten of the broader database landscapes enter this matched analysis. Footprints and grid cells differ in support and time. Tree cover near the representative coordinate may include other habitats. Neither a causal gap mechanism nor a specific flight altitude follows from these results.

## Reproduction

Run inside this directory with Python, NumPy, SciPy, pandas and Matplotlib. Use the parent fit.py, tree and traits plus the [input and forest grid](../../../README.md). No external downloads are required for the models.

~~~sh
export OPENBLAS_NUM_THREADS=1
python structure.py
python joint.py
python holdout.py
python plot.py
~~~

1. [Environment](environment.csv) comes from BatVertical_footprints_v1.zip (SHA256 5bafa0a044a72de271d1a52a9633111002f244bc3df88cfc44fcd5bdd9886093). Optional reconstruction uses python aggregate.py PATH_TO_EXTRACTED_ARCHIVE. GFZ gediDB V3 L2B, April 2019 to June 2025, 18,453 of 19,610 shots within 5 km. See aggregate.py for quality filters and scenarios. d0 through d25 are mean PAVD in successive 5 m bands. For each shot, take the largest depression below the smaller of the left and right running maxima, divide by peak PAVD, then average across shots. Heterogeneity is the square root of summed across-shot variances of proportional band densities. Grid0 through grid30 use the parent archived approximately 12 km cells for 2019–2023.
2. [Fits](models_structure.csv) use the parent log-odds model, taxon and panel fixed effects, phylogenetic and independent taxon slopes, count variance with assumed rho 0.02, and standardized log digit ratio, log mass and acoustic PC1 each crossed with the descriptor. PCA uses 23 taxa (84.2% explained), with 70 records from 16 recurring species contributing to the slope. Intervals use t with nine df for ten forests. [Deletion and tree checks](robustness.csv) accompany [correlations](correlations.csv) and [joint fits](joint.csv) with all three interactions for each descriptor and covariance components averaged over descriptors.
3. [Screen](screen.csv) separates two exploratory families by source. Holm uses the approximate mixed-model tests. A separate weighted fixed-effect diagnostic permutes whole landscape profiles together 9,999 times under exchangeability, retaining count weights and refitting all interactions without random slopes. Maximum absolute t within each family gives 0.0256 for grid30 and 0.3041 for trough depth. Geography and sampling history may violate exchangeability. Corrections do not cover previous analyses.
4. [Transfer](holdouts.csv) refits PCA and share-scale mixed models on recurring training taxa after excluding both landscapes. Fixed effects predict (qA2 − qB2) − (qA1 − qB1) for shared species pairs. Average absolute errors across dyads, panel pairs and finally landscape pairs with equal weights at each level. Direction drops observed ties and gives half credit for predicted ties. Gain compares control with full. Min and max omit one landscape from scoring at a time. [Pair scores](edges_structure.csv) allow comparisons with zero change. Repeated folds share forests and taxa.
