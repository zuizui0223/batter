# Why does Thayatal matter?

The previous within-guild analysis is reproduced from commit 844276b with its archived forest profiles, 20 phylogenies and species records. The joint partial R² is 0.0568024. The strongest local influence is Nyctalus leisleri, with four upper and one lower acoustic record in Thayatal. Omitting it leaves partial R² 0.0253 (nominal P=.132). Removing the local aerial guild leaves 0.0200, removing local gleaners leaves 0.0488. Removing the three European surveys leaves 0.0027. The largest absolute mean low-density lengths occur in these same three forests. Method, geography, community and structure therefore remain confounded.

## Held-out results

Root mean squared errors in percentage points of upper share relative to the survey × guild mean, with forests equally weighted. No random-effect prediction in this comparison.

| Analysis | Baseline | Joint | Wing ratio and mass only |
|---|---:|---:|---:|
| 20 forests | 24.41 | 22.47 | 23.21 |
| Without N. leisleri | 22.38 | 22.25 | 23.27 |
| Without Thayatal in training or testing | 22.53 | 23.05 | 23.14 |
| Thayatal test only | 34.89 | 25.06 | 23.60 |
| Thayatal test without N. leisleri | 19.34 | 14.88 | 22.83 |

The joint model improves on baseline in 12 of 20 forests, and on wing plus mass in 11. Holding out Thayatal, N. leisleri contributes 64% of the net improvement in squared error but the model still predicts the wrong side of its guild mean. Excluding Thayatal species from training gives 36.68 versus 30.59 in Thayatal (unshared case, Thayatal fold only). Pairwise order accuracy averaged across forests falls from 66.5% to 62.9%. Smaller errors in centered shares do not imply more reliable vertical ordering. The comparison is retrospective and shares the original data.

## Reproduce

From this directory run python transfer.py, python summary.py, python structure.py and python benchmark.py using numpy, pandas and scipy. Inputs are taken from sibling analysis directories. No new raw GEDI download. See echo_fragmentation_v1 for 5 m bin processing. Structural contrasts are differences between 15–30 and 0–15 m averaged across paired footprints. Actual sampling heights may differ and GEDI does not resolve individual flight paths.

- transfer.py fits GLS with within-forest, method and guild Helmert contrasts. Training folds define scaling over unique species and forests. Species covariance uses 20 trees and the preceding fixed variance weights. Baseline includes standardized short pulse distance (negative log), log III/V, log mass, short × ratio, method interactions with these terms, and interactions of each original trait with both layer contrasts. Joint adds short × ratio × each contrast. Only run and density are used in the primary comparison. Models predict centered deviations with no calibration to the held-out mean. The traits option uses fixed effects, phylo additionally predicts residuals from related and repeated species. Forest MSE averages over rows, then forests get equal weight before square root. No clipping. P values in tests.csv are conditional nested tests, not tests of transfer.
- tests.csv and cv.csv give fitted and held-out diagnostics. The empty held field denotes a full fit. Local filters affect only Thayatal. Global record thresholds change species support. Shrinkage uses n/(n+k) for deviations from each block mean as a sensitivity check, including on the test outcome. Acoustic records need not be independent animals. Only compare models against one another for the same target.
- summary.csv gives fold summaries. predictions.csv contains selected centered outcomes and predictions. pairs.csv scores all unequal pairs within blocks, descriptive only. benchmark.csv compares simpler specifications using the same folds.
- structure.csv reports forest profiles and Euclidean distances from Thayatal on separately standardized pairs of variables. swap.csv substitutes each candidate pair of contrasts for Thayatal with its community and model trained on other forests unchanged. The actual profile ranks fourth of 20 in squared error and first without N. leisleri. These ranks are exploratory, not permutation P values. Aargau and Bavarian resemble Thayatal in mean openness but Catuaba is closest in vertical contrasts and shows increased prediction error. This does not identify selection on wing or call traits.
