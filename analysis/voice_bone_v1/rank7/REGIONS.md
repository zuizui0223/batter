# Does warmer, more wooded forest compress vertical spacing across regions?

25 December 2026 · [Prior landscape analysis](../macro/environment/ENVIRONMENT.md) · [SDM results](region_tests.csv) · [Observed contrasts](region_observed.csv) · [Fits](region_fits.csv) · [Capture uncertainty](region_noise.csv)

![Direct contrasts and geographic sensitivity](region.png)

## Conclusion

The temperature association was more consistent than the independent cover association. Joint compression did not generalize across regions. Of five within-block forest pairs where temperature and tree cover increased together, two western and one southern comparison contributed to regional means of −19.3 and −21.8 points, respectively. The two north-eastern comparisons averaged +3.5 points. The southern estimate used only three stable dyad comparisons. The equal-region mean (−12.5 points) masks the reversal. On the expanded 15-forest macro panel the respective estimates were −20.5, −35.0 and +18.7 points (2, 3 and 8 forest pairs). This is overlapping evidence. Both panels condition on observed persistence. A gap is the absolute difference in upper shares, with changes reported in percentage points.

## Geographic holdouts

The primary geographic rule assigns latitudes south of 15° S to south and remaining sites west of 70° W to west. All others are north-east. These are spatial blocks, not ecoregions. The ten matched sites comprise Madre Selva, Mocoa and Rio Itaya in west, Amana, BDFFP, Paracou and Pinkaiti in north-east, and Paranapiacaba, Rio Doce and Salto Morato in south. Only these ten forests entered any seven-layer fit. Each fit omitted every capture and acoustic panel in the target block. This also avoids borrowing from unassigned forests in that region. Both methods entered training where available. Only captures supported region-wide evaluation. All results are exploratory, given prior inspection of these data and the small number of regions.

| Scale driver with GEDI profile | Direction % | Both ranks % | MAE |
|---|---:|---:|---:|
| Profile alone |52.3|83.8|23.92|
| Longitude and latitude |52.0|84.0|24.13|
| Raw temperature and cover |52.1|84.2|23.18|
| Temperature deviation |62.5|84.2|21.52|
| Cover deviation |53.8|83.8|23.74|
| Both deviations |65.6|83.8|23.93|

Constant gap MAE was 23.95. Deviations subtract the corresponding regional environmental mean, including unlabeled target-region covariates. Predictions require regional context. The model then standardizes by training data. No held response, count or effort enters estimation. Deliberate perturbation of held observations left raw joint forecasts unchanged. A positive scale factor enforces common rank. It cannot recover true reversals. For the joint deviation model the combined hit rate for direction and both orderings was 55.3% among 578 persistent comparisons (305 dyads, 12 landscape pairs). Across 787 non-tied comparisons observed order persisted in 75.5%, and both ranks were correct in 63.9%. Score equally within panel pairs, then forest pairs, then regions. North-east accounts for 495 of the 578 persistent comparisons, west 61 and south 22.

Changing the western cutoff to 60° W moved Amana. Joint deviation accuracy fell to 54.1%. Splitting at 15° S or 55° W instead gave 44.1% and 45.7%. These alternatives change training data and which comparisons are scored. Under the parent count-only reference (3,000 samples, overdispersion 0.02), mean accuracy was 60.2% for temperature deviations and 59.6% for both. Temperature reduced expected error by 0.94 points but adding cover yielded a 2.69 point excess over a fixed gap. At 0.10 the temperature-only accuracy interval included chance. These intervals condition on the fitted models and observed stable subset.

## Macro check

Within-block differencing for the same dyad removes fixed dyad and additive regional offsets. A two-predictor regression of signed change on temperature and cover differences in 15 forests gave −3.93 points per °C and +0.09 points per ten percentage points of cover. The temperature slope stayed negative after deleting each forest and across the alternative block definitions. [Joint permutations](region_partial.csv) shuffled temperature and cover together within blocks (864 assignments on ten forests, 9,999 draws plus observed on 15). Two-sided tail fractions for the 15-forest slopes were 0.0164 and 0.9671 under a joint null. These are exploratory diagnostics, not conditional tests of a single coefficient with the other effect preserved. The ten-forest panel gave −1.84 and −2.78 with corresponding tails 0.46 and 0.73.

[Regional macro transfer](regional_transfer.csv) used the parent macro subset and equal region, forest-pair and within-pair weights, with 10% diagonal ridge stabilization in training. Temperature-only, additive and product models scored 66.5%, 64.3% and 64.5% on direction. They increased MAE by 2.31, 2.75 and 4.31 points versus constant spacing. A transferable interaction is unsupported. [Slope checks](regional_slopes.csv) include minimum three dyads per forest pair and removal of the most widespread pair. The two analyses differ in aggregation, eligibility and species coverage. Shared records, protocol differences, broad landscape covariates and geography limit causal interpretation.

## Replay

Use the parent dependencies and frozen inputs at 4db14e0. Run in this directory.

~~~sh
export OPENBLAS_NUM_THREADS=1
python regions.py
python regional_macro.py
python regional_transfer.py
python region_noise.py
python region_plot.py
~~~

[Predictions](region_pairs.csv.gz) include non-tied comparisons for the main partition. In region_tests.csv signed and compressed orient comparisons toward the warmer forest. Only aligned compares the simultaneously warmer and more wooded forest with its counterpart. In region_fits.csv beta1 and beta2 index cover and temperature respectively in two-driver models, longitude and latitude in geo, and beta1 is the single environmental slope in single-driver models.
