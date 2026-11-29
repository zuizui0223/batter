# What transfers about bat foraging strategy across regions?

## The absolute-latitude control

On the V32 mapped potential assemblages, the climate analog improved on a calibrated regional mean. Comparing it with an identically calibrated absolute-latitude analog changed the interpretation. The main 234-species cohort retained little average gain from climate once the distance from the equator was available. The broader 1,034-species cohort retained a mean gain in four of the six regions. The prespecified geographic consistency criterion (at least five regions in each cohort and grain, plus positive mean gain in every target-region omission) failed.

| Species | Native block | Climate vs regional mean | Absolute latitude vs regional mean | Climate + absolute latitude vs absolute latitude | Regions improved in last comparison |
|---|---|---:|---:|---:|---:|
| 234 | 5 × 5 | 31.17% | 32.45% | 0.52% | 3/6 |
| 234 | 10 × 10 | 29.80% | 32.66% | −1.12% | 3/6 |
| 1,034 | 5 × 5 | 36.13% | 31.47% | 8.17% | 4/6 |
| 1,034 | 10 × 10 | 39.30% | 37.90% | 5.12% | 4/6 |

Entries are relative reductions in mean squared error. All model comparisons reuse the same native cells, held-out target blocks, single target calibration fold, regional weighting and projection onto valid proportions. The 234-species cohort includes 7,264 cells with matched wing traits. The broad cohort includes 7,146 cells under its original climate, trait coverage and GEDI availability criteria. These are overlapping range maps with different inclusion rules. A climate analog can carry latitudinal structure. The results describe the predictive value of the specified covariates and distance metric, and cannot distinguish climatic selection from history, geography or trait coverage.

![Relative prediction gains by region with two different comparators](strategy_prediction_controls.png)

Circles and squares show the two block sizes. Positive values indicate that a model reduces prediction error relative to its comparator. A connecting line spans two estimates from overlapping data. In the broad cohort, Africa, Australasia, Europe and North America gain from adding climate to absolute latitude at both grains. East Asia and South America lose accuracy at both grains. In South America the broad-cohort climate analog gains appreciably over the regional mean, but adding climate to the latitude analog increases error by 10.5% and 17.9%.

Absolute latitude alone can tie many source cells. Including all cells tied at the 64th neighbor was the primary rule. Using the original stable-row-order rule with exactly 64 cells gives 0.69% and −1.53% additional gains in the 234-species cohort, and 8.34% and 5.06% in the broad cohort. All 24 archived regional climate and regional-mean scores per block size, across both cohorts, reproduced within 1.6×10⁻¹⁵. The comparator was specified in [DESIGN.md](DESIGN.md) after the V32 regional-mean result was known and before the absolute-latitude scores were inspected.

## Geographic direction of the two leading categories

The V32 strategy response has 12 components. Each species contributes its coarse diet fractions to the category for its nominal foraging stratum. An independent decomposition of the saved forecasts showed that a contrast between aerial invertebrate feeding and arboreal plant feeding accounted for 93.2% and 93.5% of the net climate-versus-mean gain in the 234-species cohort and 99.3% and 99.7% in the broad cohort. These are shares of the reduction in squared prediction error; they do not measure the fractions of species or the variance explained by latitude.

We therefore described the geographic direction of these two mapped fractions within each region after seeing the decomposition. The outcome here is the aerial–invertebrate fraction minus the arboreal–plant fraction. Each coefficient below measures percentage-point change per 10 degrees of absolute latitude. Within a region, native blocks are equally weighted; cells share a block's weight. The Africa and South America boxes include both hemispheres. The fits summarize each region over its admitted latitude range, with no projection beyond that range.

| Region | 234 species, 5 × 5 / 10 × 10 | 1,034 species, 5 × 5 / 10 × 10 |
|---|---:|---:|
| Africa | +12.2 / +11.3 | +10.1 / +10.4 |
| Australasia | +34.6 / +34.4 | +22.6 / +28.9 |
| East Asia | +13.2 / +13.4 | +11.2 / +11.3 |
| Europe | +3.4 / +1.7 | −2.1 / −2.9 |
| North America | +19.0 / +17.9 | +19.2 / +18.7 |
| South America | +19.6 / +19.8 | +22.2 / +22.7 |

Deleting any one native block preserves the sign of each regional contrast at both grains and in both cohorts. Europe's broad roster is the exception to the generally positive poleward slope. The individual category fits and block-deletion ranges are in strategy_latitude_slopes.csv. These finite-map summaries concern composition assigned from range overlap and species traits.

## Shared-cell sensitivity

The mapped cohorts differ in geographic extent. In Europe their common 388 cells cover approximately 35.1°–50.6°N. The original 234-species cohort includes 779 European cells and extends to 62.9°N. Restricting that same 234-species roster to the common European cells reverses its estimated slope to −4.34 / −5.10 percentage points per 10°. Geographic support alone is sufficient to reverse the sign within this roster. All five other regions retain positive slopes for both rosters at both grains on their common cells. See [shared-cell slopes and diagnostics](STRATEGY_LATITUDE_GRADIENTS.md).

We also rebuilt all source/target folds and both calibrated analogs on exactly 6,227 shared cells after observing the original cohort differences. In the 234-species roster, adding climate to absolute latitude reduces mean error by 4.13% / 1.42% (5/6 and 4/6 regions improve). In the 1,034-species roster the corresponding gains are 4.52% / 5.56% (5/6 at both grains). Each regional test and calibration fold retains ≥30 cells and ≥2 independent blocks. The cohorts have identical geography, predictor values and splits in this sensitivity, and different category compositions. The original cohort-level decision remains the prespecified result of this extension.

## Reproduction

Download primary_cells.npz and broad_cells.npz from the [verified V32 cohort and component archive](https://github.com/zuizui0223/batter/tree/41ff1f88a654fa3c359d8c1549b7f0f1a4f3914a/prospective/macro_community_fd/v32_strategy_components), and the [original V32 result](https://github.com/zuizui0223/batter/blob/387a51ced4cd4d0b46a300ad589d7f45072b1b79/prospective/macro_community_fd/MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json). The input SHA-256 values are in latitude_results.json. The climate feature order is BIO1, BIO4, BIO5, BIO6, BIO12, BIO15. Run on NumPy 2.x, SciPy and Matplotlib.

```sh
OPENBLAS_NUM_THREADS=1 python latitude_control.py primary_cells.npz broad_cells.npz MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json latitude_results.json
python strategy_latitude_slopes.py primary_cells.npz broad_cells.npz strategy_latitude_slopes.csv --matched-output strategy_latitude_common_cells.csv
OPENBLAS_NUM_THREADS=1 python common_support.py primary_cells.npz broad_cells.npz common_support.json
python plot_controls.py latitude_results.json strategy_prediction_controls.png
```
