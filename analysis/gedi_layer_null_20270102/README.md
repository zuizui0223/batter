# GEDI layer order and separation of co-recorded bat pairs
2027-01-02 | exploratory analysis following PR #199. The pre-null snapshot is retained under data and geo. Use the null analysis below for the current results.

## Reproduce from aggregate inputs
In geo, use Python 3 with numpy, scipy and pandas.
```
export OPENBLAS_NUM_THREADS=1
python replay.py
python inference.py
python additional.py
```
counts.csv gives per-forest counts by radius, PAVD threshold, eligible layer count n and low-layer count k. Cut 0 codes rank adjacency. replay.py reconstructs all 228 arrays of 9,999 conditional draws without shot identifiers. null_profiles.csv contains observed summaries. design.csv contains derived contrasts with species and pair indices. The archived raw pipeline (profiles.py, model.py, shuffle.py and design.py) additionally requires the BatEchoGEDI input bundle. Source snapshots include BatVertical_footprints_v1, BatVertical_GEDI_11forest_raw_20261228, BatVertical_GEDI_acoustic_raw_20261228, BatPair_Competition and BatDisplacement. No new field observations. The earlier model.py has duplicate column labels from renaming. design.py explicitly checks and selects focal wing_diff and phylo instead of also adjusting third-species similarity. The earlier estimates are historical.

## Conditional null
Eligible 5 m bins end at or below RH99 in the first 30 m. Each footprint retains its exact density multiset. Uniform random permutations induce equiprobable k-subsets of n positions. Exact enumeration gives expected longest low-density run and probability of multiple runs. Multinomial draws grouped by n and k exactly simulate independent per-shot random order for these statistics. The rank check uses the two least dense bins (n>=4, unique set) with adjacency probability 2/n. Simulations are marginal for each cutoff and rank analysis. Threshold 0.10 is primary, 0.05 and 0.15 are sensitivity analyses. Spatial correlation between shots is not modeled. Layer randomization removes natural vertical gradients too. These tests address order rather than physical flight routes.

Across 17 groups, all observed mean longest runs exceeded their conditional means (5.44 vs 5.15 m, forest equal). 5,650/36,533 shots can change longest run. Excess remains correlated with total low-bin thickness, r=0.75. Models include thickness separately. For adj the thickness covariate is the 0.10 threshold forest mean. Shot counts are not independent forest replicates.

## Interpretation
Pair and forest-by-method fixed effects with equal pair weight. Outcome gap is absolute difference in upper-use fractions. Change subtracts the estimated gap when the partner was unrecorded from matched reference species. Non-detection does not establish absence. Both configuration excess and amount interact with echo overlap distance difference, wing ratio difference, frequency difference, body size difference, shared phylogenetic history and dietary overlap. This is a covariate adjustment, not a phylogenetic random effect. Distance in metres is 0.1715 times call duration in ms. Effects are percentage points for 0.1 m greater distance difference per one forest SD of excess configuration (log variants use a unit of standardized log duration difference). Forest jackknife t intervals and species deletion ranges accompany the effect. p_order compares absolute semipartial correlation to conditional draws after refitting. forest_shuffle exchanges observed excess among forests as a diagnostic only. Null tests do not estimate uncertainty across forests. No multiple-testing adjustment. Support with fewer than five groups is skipped.

Same-guild run10 effect −0.31 points, forest interval −10.93 to 10.32, p_order=.6212. Partner contrast +0.32, p_order=.505. Fruit adj effect −3.41, interval −9.54 to 2.72, p_order=.0026. Fruit partner contrast −3.42, p_order=.0324. The fruit finding is exploratory and sensitive to spatial scale and forest coverage. fruit_previous omits thickness adjustment. fruit_matched restricts to the environmental subset. fruit_env adds distance interactions with canopy height and upper fruit potential, a regional plant-height proxy. No simultaneous insect biomass is modeled. See null_effects.csv and additional.csv.
