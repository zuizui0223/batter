# Functional roster forest transfer — decision (2026-12-03 JST)
Protocol fixed before scores: 5012f732aea36544d1d0a45640128cffe0007664. Execution commit 8b70a38f0a3f1bc2412fe335bee819db722f415a; result blob d31ae094f4cb415c2dde4c4b0f9d085ecd58ecf7. All 389 repeated pair rows and 159 BM roster rows reconciled to frozen inputs; fitted normal equations checked. Independent postprocessing of stored row-level predictions: 165 fold/model MAE checks, max absolute discrepancy 7.105427357601002e-15. No source re-extraction or independent model refit.
## Primary
Acoustic 46 repeated pairs, 113 pair-forest rows, 7 folds; N=23.019909, R=24.642734, F=25.994217 pp MAE. 3/7 folds R-F>0; 1/7 fitted coefficients positive.
Capture 89 repeated pairs, 190 rows, 4 folds; N=24.347329, R=25.869969, F=26.240319. 0/4 folds R-F>0; 1/4 coefficients positive.
## Sensitivity
Values are R-F / N-F in percentage points, followed by scored/total folds.
| Setting | Acoustic | Capture |
|---|---|---|
| primary | -1.351 / -2.974 (7/7) | -0.370 / -1.893 (4/4) |
| half_bandwidth | -1.200 / -2.823 (7/7) | -0.210 / -1.732 (4/4) |
| double_bandwidth | -1.393 / -3.015 (7/7) | 0.428 / -1.094 (4/4) |
| mass_only | -1.351 / -2.974 (7/7) | -0.994 / -2.517 (4/4) |
| diet_only | STOP (0/7) | 0.288 / -1.235 (4/4) |
| threshold10 | 0.256 / -1.853 (7/7) | STOP (0/3) |
All complete method comparisons lose to N. Acoustic mass-only equals primary exactly because diet vectors have no discriminating variation in this admitted acoustic roster; diet-only rank deficient. Capture threshold10: 3 forests, insufficient training support all folds. Bandwidth and threshold changes sometimes improve over R but never over N in full evaluations. Directional screen FAIL. Fold signs not independent; do not infer a negative competitive effect from majority negative coefficients.
## Scope and next step
This is an exploratory recorded-roster transfer diagnostic, not a test of causal competition. Other species observed by the same monitoring programme, no independent pressure measure. Local roster completeness, acoustic detection, forest structure, prey, diet granularity and effort remain confounded. Mass+coarse food-category proportions are not multidomain functional overlap. No p-value or equivalence claim. The original independent temporal/competitor-density gate remains STOP. Do not retune similarity kernel on these outcomes. A useful next data step is actual within-point split of Yoh original 2024 archive, if acquired and night keys validated; past receipt confirms 287699 raw rows, but original bytes not available in this turn. Published three-night sampling design alone does not establish actual independent effort. Seek fine quantitative prey overlap or independently measured local activity. Do not promote the present negative result to evidence that niches are inherited or competition absent. Main and PR104 untouched.
