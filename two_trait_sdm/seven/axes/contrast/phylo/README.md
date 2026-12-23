# Phylogenetic tests of vertical order and response to vegetation

24 December 2026 • Retrospective extension of [the direct comparisons](../README.md)

![Acoustic loadings and adjusted estimates](phylo.png)

[Species scores](scores.csv) · [Models and sensitivities](models.csv) · [Null simulations](bootstrap.csv) · [Holdouts](performance.csv)

## Manuscript addition

We combined three correlated search-call measurements before estimating how bats differed in vertical position and sensitivity to forest structure. Principal component analysis on one record per taxon identified an axis of narrower bandwidth, lower peak frequency and longer call duration (84.2% of standardized log-trait variance). We analysed 77 species-panel observations of 23 taxa from ten forest landscapes. Models included log body mass and phylogenetic covariance. The within-species analysis was restricted to 70 observations of 16 taxa occurring in multiple forests.

Digit ratio predicted higher fractional rank within surveys (standardized slope 0.153, approximate 95% interval 0.019 to 0.287), whereas acoustic PC1 had a smaller coefficient (0.043, −0.100 to 0.187). The difference between slopes was uncertain (0.110, −0.130 to 0.350). A species with a larger digit ratio tended to occur relatively higher, but a unique morphological constraint cannot be inferred from these slopes.

Species with high acoustic PC1 scores shifted toward relatively greater upper-stratum capture in forests with a higher foliage centroid. In models absorbing species and survey intercepts, the interaction of PC1 with foliage centroid was 0.962 (0.288 to 1.635) in corrected log odds per product of standardized predictors. The corresponding interaction for digit ratio was −0.407 (−1.042 to 0.228). Their signed contrast was 1.369 (0.265 to 2.473). Parametric null simulations gave two-sided tail areas of 0.021 for digit ratio and rank, 0.015 for acoustic PC1 and foliage centroid, and 0.016 for the interaction contrast. All three were 0.090 after Holm adjustment across six tests. These exploratory associations warrant independent testing.

Across 20 phylogenetic draws the rank coefficient for digit ratio ranged from 0.146 to 0.171 and the PC1 interaction from 0.894 to 1.017. The PC1 interaction persisted with phylogenetic PCA (1.004), prior residualization of call traits on mass (0.954), or additional adjustment for aspect ratio (0.967). Within 12 repeatedly observed phyllostomids the PC1 interaction was 0.475 (0.117 to 0.833), although the interaction contrast was uncertain. Excluding Saccopteryx bilineata reduced the PC1 estimate to 0.640 (−0.138 to 1.418). After restricting captures to phyllostomids or increasing the minimum count to ten, the positive digit-rank interval included zero. Vegetation profiles are landscape proxies and the low foliage fraction is closely correlated with centroid. We cannot identify a specific sensory mechanism or infer movement by individual bats.

With each forest withheld, the model containing digit ratio and mass recovered 73.5% of non-tied rankings and exceeded the acoustic PC1 and mass model (41.9%) in all ten forests. The combined model recovered 75.3%. In 45 simultaneous two-forest holdouts, PC1 and mass interactions with foliage centroid predicted the direction of signed changes in interspecific upper-share contrasts in 57.6% of comparisons. Mean absolute error was 29.22 percentage points against 29.49 for no change and 30.85 for digit ratio and mass. On the corrected log-odds scale PC1 and mass gave an error of 1.632 versus 1.624 for no change. The association with vegetation thus translated into limited quantitative transfer. No update to the spatial surface is implied.

**Figure.** A, PC1 weights. B, adjusted within-panel rank slopes. C, interactions of standardized traits with standardized foliage centroid. Points and lines show estimates and approximate 95% intervals. The panels use different response scales. Aspect-ratio adjustment excludes one taxon lacking that trait.

## Reproduction

Run from this directory with Python 3.12, NumPy, pandas, SciPy and matplotlib. Outputs are written in the current directory.

```sh
export OPENBLAS_NUM_THREADS=1
python fit.py
python bootstrap.py
python transfer.py
python figure.py
```

- Input and forests CSVs are read from [seven](../../../README.md) at base f1a65fa34416c7d5f418e9ec3864b829fde876c7. DB v27 reports 217 hierarchical locations, including sites without layer-resolved data. These are not 217 independent forests. Only the existing matched capture sample enters this analysis.
- traits.csv uses unique keys from [archived scores](../../../../../prospective/vertical_db_integrated/bandwidth_v2/results/scores_with_ratio.csv), SHA256 391969d7f4dd1fa47bedbf55d42734159f77c0b8481d6c96d14f842ba0de454e, intersected with input.csv. No imputation. PCA uses standardized log bandwidth and peak frequency in kHz and duration in ms, with PC1 oriented toward longer calls. Scores are restandardized across taxa in each analysis. Body size is log adult mass. The phylo sensitivity uses the inverse mean tree covariance to center and scale log call traits and estimate their correlation matrix.
- [Source trees](https://github.com/zuizui0223/batter/blob/689ba2da5d33c3e38c6f31d5ab9df529d122fadd/v43/tree.b64) and [tree documentation](https://github.com/zuizui0223/batter/blob/689ba2da5d33c3e38c6f31d5ab9df529d122fadd/v43/README.md). Reconstruct each correlation matrix as one minus divergence age divided by maximum age. Use the mean of 20 matrices and refit individually. One old-name link, Hsunycteris thomasi to Lonchophylla thomasi, follows [v42 coverage](https://github.com/zuizui0223/batter/blob/689ba2da5d33c3e38c6f31d5ab9df529d122fadd/v42/coverage.csv). These draws measure tree sensitivity, not independent replications.
- Rank is within-panel midrank minus 0.5 divided by panel size and centered. Remove panel intercepts by orthogonal projection. REML fits phylogenetic and independent taxon intercepts plus residual variance. Response uses log((upper+0.5)/(lower+0.5)/effort ratio), removing taxon and panel intercepts by projection. Include interactions of all predictors, including mass, with standardized 0–35 m GEDI foliage centroid. Random slopes on centroid have phylogenetic and independent taxon components plus separate row variance. Count-error variance is [1/(upper+0.5)+1/(lower+0.5)] times [1+(total−1)rho], with assumed rho 0.02 and sensitivity 0 and 0.10. Share models use unweighted effort-adjusted fractions. Approximate t intervals use forests minus one degrees of freedom. Six nulls refit variance components under restrictions and use 999 Gaussian draws per null with full refitting. These are model-based checks, with no adjustment for prior exploration of this archive.
- Models.csv labels contrast as digit minus PC1 for rank and PC1 minus digit for response. forcedK omits the independent species component, fixed80 uses 80% phylogenetic and 20% independent structure in the taxon covariance. In these sensitivities phy_var labels the fitted scale of the specified covariance. Independent tree and deletion fits retain the full trait PCA. The holdout analysis instead fits PCA and scaling on training species per fold, refits the covariance and uses only fixed effects to predict. Test observations enter scoring and eligibility. Rank accuracy uses within-panel species pairs. For response, compare the change in signed relative position of the same two species across forests. A difference of differences cancels species and panel intercepts. Aggregate panels then forests or forest pairs equally. Folds overlap. Transfer is evaluated in the original archive and does not establish external validation.
