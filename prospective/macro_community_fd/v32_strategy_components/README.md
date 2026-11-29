# Which mapped bat foraging strategies account for the V32 climate prediction gain?

After calibrating to the target region, the climate analog improved predictions of the difference between two mapped proportions. These are the fraction of the community diet assigned to invertebrates among aerial-foraging species, and the fraction assigned to plants among arboreal-foraging species. Under the V32 incidence weights these are sums of fractional species contributions to the joint diet-by-stratum profile. A category describes the species' nominal foraging stratum and its reported dietary composition. The analysis has no observation of the substrate on which any particular food item was taken.

## Fixed-prediction comparison

T predicts the target calibration blocks' mean profile throughout the test blocks. A transfers six-variable climate analogs from the other regions, shifts their prediction to the target calibration mean, and projects the result back onto the probability simplex. All original folds, block weights, donor eligibility, category ordering, simplex projections and map versions were retained. The reported contrast is post hoc. V32 originally tested a genus-weighted prediction against four controls and its primary gate failed. These diagnostics do not change that decision.

The columns below refer to the two fixed block sizes (5×5 and 10×10 native grid cells), in that order. A contribution to the gain is a component's reduction in squared error divided by the net reduction across the 12-category joint composition. An error reduction is relative to the component's own T error. These denominators answer different questions.

| Cohort | Mapped cells | Net gain from aerial × invertebrate | Net gain from arboreal × plant | Net gain from their difference axis | Difference-axis error reduction | Remaining ten categories' error reduction |
|---|---:|---:|---:|---:|---:|---:|
| Primary, 234 wing-matched species | 7,264 | 72.1 / 71.8% | 26.6 / 26.8% | 93.2 / 93.5% | 38.2 / 36.2% | 2.9 / 3.2% |
| Higher trait coverage, same roster | 4,174 | 72.3 / 79.0% | 25.2 / 17.3% | 91.0 / 87.0% | 22.3 / 18.4% | 1.9 / 2.6% |
| Broad, 1,034 species | 7,146 | 66.7 / 62.0% | 34.1 / 38.3% | 99.3 / 99.7% | 44.8 / 47.1% | −2.3 / −1.1% |

The two coordinates originally ranked highest by net error reduction in the primary cohort. We examined their scaled difference, (aerial × invertebrate minus arboreal × plant) / √2, after identifying the pair. Along with their scaled sum, it preserves the squared error of the two original coordinates exactly. Contributions above 100% for the original coordinates are possible when the other coordinates become less predictable. The difference already accounts for 76.0 / 77.0% of the target-mean error in the primary cohort and 80.0 / 83.2% in the broad cohort. Its share of the prediction improvement exceeds its initial share of error in both cohorts. Remaining categories retain their original proportions and are not renormalized in this comparison. The broad cohort overlaps the primary data, covers a different set of locations, and has higher trait coverage. It is a scope check.

A separate orthogonal decomposition of errors over the complete 3 by 4 table attributes 21.0 / 21.1% of the primary net improvement to differences in diet margins, 34.2 / 33.9% to differences in stratum margins, and 44.8 / 45.0% to joint diet-by-stratum deviations from the two margins. For the broad cohort the corresponding percentages are 22.5 / 23.4%, 34.2 / 33.8% and 43.2 / 42.8%. These geometric components characterize prediction error. Their percentages do not estimate ecological interactions or causal mechanisms.

## Reproduction and checks

The observations for scoring are potential assemblages from the archived range maps. There are three reported coarse diet fractions (plant, vertebrate, invertebrate) and four nominal strata (A = aerial, Ar = arboreal, G = ground, S = scansorial). The components are not independent traits. Each of the 12 errors is squared on the original V32 standardized composition scale. The baseline and calibrated errors average first within regions with equal native-block weights and then equally over admitted regions. For the orthogonal decomposition of a zero-sum error table, the diet term is the sum of squared row margins divided by four, the stratum term is the sum of squared column margins divided by three, and the residual uses the squared Frobenius norm after subtracting row and column effects.

The V32 source commit is e53b2015447af920c17405d5f752e6b501446c69. Workflow run 46240401269 used six WorldClim TIFFs with SHA-256 matches to the original V32 member hashes. All previously archived regional losses for all five models and all domains match to a maximum absolute difference below 2e−15. A second implementation replayed the 12 T/A category errors in every region and grain from the saved community compositions and environmental arrays. These NPZs contain coarse, public map-derived proportions and six climate variables. They contain no survey locations or raw occurrence records.

To repeat the source acquisition and held-out predictions, run v32_strategy_components.py one directory above this one under the dedicated workflow. To replay and inspect the component scores offline from this directory, run the following commands.

```bash
OPENBLAS_NUM_THREADS=1 python balance_replay.py .
python summarize.py
```

Machine-readable results are in component_scores.json (region losses), component_gain.csv (global contrasts and region sign counts), and two_category_contrast.json (sum and difference of the leading coordinates). A negative gain is possible for any component. The errors describe composition of mapped ranges and have no signed interpretation as a temperature response.
