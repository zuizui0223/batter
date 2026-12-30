# Evolutionary associations across bat niche axes

Exploratory extension of PR 197 (6a4f4a5) using PR 196 (a6e191b) range vegetation and relative vertical scores. No independent replication is implied. 

![Rank and rate associations](comparison.svg)

## Results

* All six traits in the same 33 capture species, 24 genera and four families. The digit III/V ratio vs upper use has Spearman 0.734 and a median bivariate Brownian rate correlation of 0.793 (range 0.564 to 0.986 across trees). BH q is 0.0038 among six traits, 0.0345 in the same-species 54-test panel, and 0.0568 across 178 unique cohort-trait-axis tests. These panels reuse observations. BM is a working assumption, not the preferred model in general.
* In the 98-species global panel, low calls vs tree cover have Spearman -0.504 but median BM r -0.108. Canopy results depend on regional composition. The 60-species plant-stature analysis pools families, unlike PR 197's within-family pooling. Its median BM r is 0.151 with sign changes. Stature is not foraging height.
* BM plus independent variance generally fits the global traits better than a shared optimum OU. Half-life estimates are conditional on OU and are unreliable if OU has weak support or the likelihood profile runs to a grid edge. No adaptive optimum or causal direction is inferred.
* In split.csv and adjusted.csv the two covariance components for digit ratio vs capture upper use have positive correlations on all 20 trees. Independent variation includes biological variation, observation error and sampling effects. Estimates near ±1 can result from limited data or near-zero variance. Treat the split as exploratory.

## Reproduction

Use Python with NumPy, SciPy and pandas. In this directory run:

```bash
export OPENBLAS_NUM_THREADS=1
python fit.py
python split.py
python split.py --adjusted
python figure.py
python validate.py
```

Offline inputs are panel.csv and matched.npz. The latter prunes the full 1097-species covariance to the union of analyzed species, without re-rooting. For full regeneration, run bash inputs.sh before the above commands, then python pack.py after fitting. names.csv is the frozen taxon crosswalk from the atlas at fa8acbec. Network access to the project, PHYLACINE and WorldClim is needed only for regeneration. Use fresh runs without --resume for replication.

## Scope and estimands

The first 20 PHYLACINE 1.2.1 complete trees are a sensitivity subset of 1000. Branch lengths are in Myr per the archive metadata. We remove the common mammalian stem and keep the bat crown (66.52 Myr). Tree 0 reproduces the atlas covariance after matching names and rescaling. Tree ranges do not quantify sampling uncertainty.

Source paths and pins are in inputs.sh. Follow PR 197 signs and transforms, including negative log peak frequency, exclusion of constant-frequency lineages from voice comparisons, log digit III/V, and exclusion of Lampronycteris brachyotis duration. Climate uses the PR 197 range cells and biomod2 layers. Plant share uses the atlas primary diet filter. Tree cover, RH100 mean and LAI require at least 10 common cells and 50% range coverage. Trait and niche missing values are not filled. Fruit diet height uses the expanded food table. Verify input aggregation with prepare.py and rank.py.

Capture reuses forest-centered upper shares from PR 196, averaged by species. Acoustic within-forest records exclude Bavarian, Greensboro and Nouragues. Above-canopy scores average region-centered fractional ranks to avoid mixing raw proportions with other scales. Nouragues is included there using the original q. The five-region panel drops Nouragues and changes membership. Single species scores ignore precision and shared site baselines. These estimands differ from the original location-specific Fisher pooling. The acoustic and capture panels do not estimate the same community.

For each panel, fixed complete cases across all traits and axes. No universal intersection is assumed. Compare within panels. Capture_extended restores one species missing a valid duration. Food with all traits represents just one family. Flight call values include compiled sources. Insects are diet proportions, not prey selection relative to supply.

## Model details and files

* summary.csv reports raw species Spearman and Pearson associations, BM rate correlations and shared-rate OU correlations. BM estimates are centered, tree-whitened cross-products. BM_p_max takes the largest two-sided model-based correlation P across 20 trees (n-2 df), then BH within panels or across deduplicated tests. No repeated tree is an independent sample. The P values assume pure Gaussian BM, which is often inadequate. The region/family and body-mass-adjusted columns are sensitivity estimates without those P values.
* bivariate.csv.gz and univariate.csv.gz compare Gaussian ML with estimated mean(s) and free trait covariance. BM uses shared time, IID uses independent tips, BM_noise adds 5–95% independent variance in 5% steps. OU assumes fixed root, one optimum equal to root expectation, common alpha for paired variables, and a 64-point half-life grid from 0.001 to 10000 Myr. OU entry ij is proportional to exp(-2 alpha (T-Cij)) times (1-exp(-2 alpha Cij)). Alpha = log(2)/half-life. AICc uses species count and 2 or 5 parameters plus one for noise or OU. OU_advantage is best alternative AICc minus OU AICc. No niche-dependent optimum is fitted.
* half.csv summarizes marginal fits. Best is the modal winner. Wins counts OU advantages over two AICc units. Bounded counts likelihood profiles bounded at both ends with deviance cutoff 3.84. Zero and infinity represent unresolved lower and upper endpoints. Medians of endpoints are descriptive. No estimated half-life should be read as a dated ecological transition.
* split.py fits 11 selected bivariate models on 20 trees by restricted likelihood with separate evolutionary and independent covariance matrices, using intercept-only or family, realm and mass residual contrasts. LR values compare with one covariance set to zero. No asymptotic significance claims are based on these diagnostics. Parameters are bounded and a nested-start retry handles inferior local optima.
* validate.py checks all BM correlations with an independent contrast calculation and checks the nested likelihood inequalities. The SVG uses tree ranges, not confidence intervals.
