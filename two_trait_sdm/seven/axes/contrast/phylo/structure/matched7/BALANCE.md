# Separating canopy density from internal troughs by standardizing footprint distributions

24 December 2026 · Exploratory follow-up to [the raw landscape comparison](README.md)

![Balanced profiles and joint coefficients](balance.png)

## Manuscript results

Across ten landscapes, the correlation between 30–35 m plant area volume density (PAVD) and relative trough depth changed from 0.870 for the observed means to −0.145 after reciprocal standardization of GEDI footprint distributions. In a joint phylogenetic model of 70 capture records from 16 recurring species, higher acoustic PC1 (narrower bandwidth, lower peak frequency and longer duration) was associated with relatively greater upper capture use as standardized upper-canopy density increased (interaction 0.859, approximate 95% interval 0.262 to 1.457). The interaction with standardized trough depth was imprecise (0.300, −0.588 to 1.189). Both variables were entered together with corresponding wing digit ratio and log mass interactions.

The density interaction remained positive after each landscape deletion (0.334–1.064) and each species deletion (0.622–1.013). The trough estimate changed sign across landscape deletions (−0.080 to 0.555). The standardized difference component was uncertain (0.423, −0.401 to 1.246, bootstrap P = 0.260). We cannot conclude that density has a larger effect. The density term showed model-based support (bootstrap Holm P = 0.009), but a separate landscape-label diagnostic gave a maximum-statistic P of 0.164. Both analyses reuse the same ten landscapes and prior variable selection.

Transfer remained weak. Across 45 withheld landscape pairs, mean absolute error for change in signed species differences in upper capture share was 0.318 for balanced density, 0.363 for balanced troughs, 0.367 for both, and 0.295 for no change. Density is a candidate correlate. These results give no predictive basis for replacing the constant-spacing benchmark with the joint model.

## What changed

1. Join [shot-level troughs](troughs.csv.gz) to [seventh-band density](shots.csv.gz) by landscape and integer shot ID. All 18,453 shots contribute. The original six-band archive can regenerate the trough file via python extract.py PATH_TO_ARCHIVE_DIRECTORY. The extract checks six- and seven-band means against the previous analysis.
2. Each landscape has observations in every bin. To compute D_gap7, weight its shots so the mass in each of 15 density bins equals the mean proportion across landscapes. To compute G_d30, do the reverse with eight trough bins. Both schemes isolate exact zeros. Each scheme changes the distribution of one variable and summarizes the other. Their means describe different reference populations. They are not co-located bat observations. The natural landscape means and their correlation remain unchanged.
3. [Balance diagnostics](balanced_profiles.csv) include effective sample sizes based on weights alone. Density means after density weighting span 0.0315–0.0318, and trough means after trough weighting span 0.0188–0.0212. Within-bin exponential tilting to identical means (calibrated) gave 0.859 for density and 0.317 for troughs. Further checks use minimum common bin mass, coarser bins and equal 500 m block weights. Density intervals remain positive in these variants. Spatial correlation and measurement errors are not propagated into the mixed-model intervals.
4. [Joint estimates](balanced_models.csv) use the projection, sampling variance, phylogenetic slopes and approximate t intervals in [the previous analysis](README.md). The main model is G_d30+D_gap7. Column D_inc measures trough frequency and D_depth gives conditional mean depth among positive troughs. Secondary models are exploratory. Raw trough depth paired with G_d30 still gives imprecise effects, so inference depends on how the landscape is summarized. Adjacent raw density layers remain strongly correlated. No specific height threshold or causal mechanism follows.
5. [Deletions](balanced_influence.csv) hold the environmental reference fixed. [Contrasts](balanced_components.csv) rotate the standardized variables as in the previous analysis. [Bootstrap](balanced_simulation.csv) uses 1,999 null simulations per test. [Permutation](balanced_permutation.csv) uses 9,999 joint profile permutations with count weights, fixed species and panel effects and no random slopes. The tests have different nulls. [Prediction](balanced_prediction.csv) refits reference bin masses and acoustic PCA on recurring training taxa and their forests within each fold. [Pair errors](balanced_edges.csv) and [rank exclusions](balanced_excluded.csv) are included. Two exclusions affect only the minimum-ten sensitivity.

Run from this directory with the parent repository inputs and dependencies.

~~~sh
export OPENBLAS_NUM_THREADS=1
python balance.py
python balanced_contrast.py
python balanced_check.py
python balanced_predict.py
python plot_balance.py
~~~
