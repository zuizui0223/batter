# Phylogenetic variance decomposition of vertical allocation (2026-12-07)

## Evidence status: exploratory empirical synthesis, not a registered systematic meta-analysis

Source: parent commit 56fada319f56eb500e05440c9351564d7fceee5e.
Inputs: all_pair_layer_transfer/field_inventory.csv (blob e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d) and node_ages.npz (blob f94a6f2547711512d8191e69861d331936bfc12a). No new field data; no independent replication of the underlying studies.

Inventory: 594 rows, 194 species, 24 forests. Primary support follows existing exclusion of PedrasGrandes, minimum five records, tree match, and >=2 species per forest-condition. Capture: 231 rows, 89 species, 16 forests. Acoustic: 76 rows, 44 species, 9 forests. Combined: 23 forests, 123 species. Methods are fitted separately.

Working response: log((H_eff+0.5)/(L_eff+0.5)/effort_ratio). H_eff and L_eff preserve upper-record fraction after limiting each row's total to 30 records. Working variance = reciprocal corrected high plus reciprocal corrected low. This is a precision sensitivity convention, not a calibrated sampling variance. Uncapped and cap-100 fits plus minimum-10 fits were also evaluated.

Gaussian REML covariance = phylogenetic Brownian correlation (mean of 20 dated trees normalized to unit diagonal) + independent species intercept + forest intercept + species-by-forest intercept + diagonal working variance. Pinkaiti conditions share the forest and species-by-forest effects. Forest effects are not study-level effects. Taxon and forest are crossed, not 307 independent studies.

## Executed results

`variance_reml_executed.csv`: eight real-data fits from independent JavaScript numerical REML implementation, using two initializations each; objective differences below 1e-8. All converged. The accompanying Python implementation uses analytic-gradient bounded REML; its actual empirical execution is a separate reproducibility check, not an already observed result.

| Method | Scenario | Phylogenetic share of heterogeneity | Species | Forest | Species x forest |
|---|---|---:|---:|---:|---:|
| Capture | primary | 71.8% | 2.0% | 15.3% | 10.9% |
| Acoustic | primary | 69.2% | 0.4% | 6.9% | 23.5% |
| Capture | min10 | 77.5% | 1.5% | 9.9% | 11.1% |
| Acoustic | min10 | 73.1% | 2.0% | 1.6% | 23.3% |
| Capture | cap100 | 70.4% | 2.6% | 12.6% | 14.5% |
| Acoustic | cap100 | 68.2% | 0.0% | 3.2% | 28.6% |
| Capture | uncapped | 71.2% | 2.8% | 10.8% | 15.2% |
| Acoustic | uncapped | 66.7% | 0.0% | 0.3% | 33.1% |

Shares above exclude working sampling variance. Component I2-like quantities use typical diagonal working variance = (n-1)/(sum(w)-sum(w^2)/sum(w)), w=1/v. They are not interchangeable with the earlier genus classification statistic or a true study-level meta-analytic I2. Primary phylogenetic I2-like values: 63.2% capture, 62.1% acoustic. This remains point estimation, not uncertainty intervals or evidence that the two methods differ statistically.

Interpretation: phylogeny is the largest estimated component under all eight settings. Acoustic data show more estimated species-by-forest variation than capture, but this could reflect detection, different taxa, sources and forests, not necessarily biological plasticity.

## Next decision: forecast before mapping

Existing conditional fixed-margin pair ranking predicts relative allocation, not absolute layer probability. The new code optionally holds out one entire forest at a time, fits null (forest and species-by-forest), iid (adds independent species), and phylogenetic (adds dated-tree covariance) models on the remaining forests, and marginalizes unknown forest effects and prediction uncertainty on the logit scale. Scores are mean per-record Bernoulli cross-entropy averaged within forest-species, then across species and forests. Known and novel taxa are reported separately. This is an exploratory comparison, not a preregistered gate or proof of a true occurrence probability.

The initial all-fold JavaScript attempt hit the execution time limit before returning any forecast scores. No positive forecast claim is made. Run the Python implementation separately for capture and acoustic:

```
python prospective/phylogenetic_layer_meta_regression/analysis.py --method capture --forecast --out /tmp/meta_capture
python prospective/phylogenetic_layer_meta_regression/analysis.py --method acoustic --forecast --out /tmp/meta_acoustic
```

Do not fit a seven-layer distribution from two-layer observations alone. A future 3D range-weighted allocation must distinguish observational q from occupancy and preserve uncertainty, study/method variation, unsupported regions, and uneven layer definitions. The systematic search and study provenance/effort harmonization remain open; twenty-tree sensitivity, source-level withholding and confidence intervals remain open.
