# PCC1 decision — capture context covariance supported; acoustic context covariance unresolved
2026-12-08. Outcome-aware follow-up to guild-context audit 41255bcd0a46081c3e5b20c63f632ec332ec3472. Protocol 1e409a2f632c545c414d63dd7cfd454ad0bf164a. Existing field samples only. No change to main, manuscript, or operational SDM.

## What was tested
Same field inventory and tree source as existing phylogenetic allocation models: field_inventory.csv blob e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d and node_ages.npz f94a6f2547711512d8191e69861d331936bfc12a. Tree archive CRC, symmetry, exact tip match and counts checked. No morphology/diet/guild filter. Primary capture 231 rows/89 taxa/16 forests (45 repeated taxa), acoustic 76/44/9 (19 repeated taxa). Forest-condition sampling strata, not meters or true occurrence. M0 intercept + phylogenetic baseline + iid species + forest + iid species×forest + working variance. M1 adds phylogenetic covariance of forest-specific deviations (K×F), distinct from baseline. Mean of 20 normalized dated tree kernels. No environmental gradient or individual plasticity tested.

## Executed full-roster model results
| Method | Scenario | REML objective improvement | Context share of total latent variance | Context share of forest-dependent latent variance | Nuisance-projected score z | Plug-in null p |
|---|---|---:|---:|---:|---:|---:|
| Capture | primary | 7.167882 | 31.34% | 95.52% | 5.9825 | .0002 |
| Capture | min10 | 4.741130 | 22.81% | 89.39% | 4.6280 | .0019 |
| Capture | cap100 | 7.034392 | 27.83% | 83.68% | 6.2648 | .0001 |
| Capture | uncapped | 6.869614 | 26.41% | 81.46% | 6.1492 | .0001 |
| Acoustic | primary | .937534 | 40.41% | 91.81% | .9134 | .1623 |
| Acoustic | min10 | 1.089414 | 41.13% | 93.50% | .9617 | .1536 |
| Acoustic | cap100 | .343350 | 20.15% | 52.34% | .6123 | .2412 |
| Acoustic | uncapped | .016727 | 1.86% | 5.43% | .1928 | .3944 |

16 full model fits, each fitted from two starts, convergence gates passed. Original baseline refit matched archived objectives within 6.861e-9, components within 6.286e-5, phylogenetic shares within 7.738e-6 (96 saved-output checks, arithmetic discrepancy zero; readback 32b05bd203ab5d3aaa3f1d05fa91a26fbab68202). M1 primary capture baseline phylogenetic variance share 62.55%, iid species 4.64%, iid species×forest 1.47%, context 31.34%, common forest at boundary zero. Original M0 baseline share 71.81% is not additive to new M1 context share. Common forest component zero in all M1 scenarios; context variance can absorb correlated forest effects, so forest-dependent share is not a causal fraction. Score null: 9999 Gaussian draws per condition, fixed fitted null and efficient nuisance projection, not refitted parametric likelihood-ratio bootstrap; approximate and conditional on model/detection assumptions. Capture direction robust to all pre-fixed weights, acoustic point estimate and support sensitive. No test of difference between methods. Independent M1 optimizer refit, 20 separate full-tree REML fits, and held-forest transfer not completed.

## Direct matched forest-change comparison
Protocol b8a2059412e9be6413d98e629ce4b047e36b0b9f frozen after primary model results but before this distinct statistic. Same species across forest pair; baseline cancels, within-pair Pearson association of squared differences in allocation change and phylogenetic distance; forest-equal incident-pair weights, global consistent species-tip permutation (9999; not geography-conditioned). No separate field samples.
| Method / cutoff | Forest pairs / forests / shared taxa | Correlation | 20-tree range | Permutation reference p |
|---|---|---:|---|---:|
| Capture >=5 | 35 / 11 / 40 | .178201 | .156593–.195066 | .0202 |
| Capture >=10 | 10 / 6 / 25 | .193292 | .164130–.207011 | .0362 |
| Acoustic >=5 | 5 / 6 / 15 | .176232 | .137997–.205080 | .0967 |
| Acoustic >=10 | 3 / 3 / 7 | .319554 | .272332–.343341 | .0759 |
All 20 trees positive in all four panels. Capture leave-one-forest aggregate range .091724–.234896 at >=5 and .080683–.283926 at >=10. Acoustic high count leave-one-forest minimum -.023008. Forest pairs dependent; capture comparison limited to 11 Neotropical forests, with substantial shared rosters, not a globally independent validation. Geographic species pools and observation differences remain potential explanations. The complementary statistic agrees with capture covariance model, but is descriptive and shares outcomes. 

## Decision and manuscript boundary
Robust exploratory support, in capture records, for phylogenetically structured forest-specific recorded allocation beyond a phylogenetically structured average. Acoustic data have positive direction but lack robust statistical support; no claim of convergence across methods or differences in biological plasticity. This is **not** demonstration of phylogenetically conserved reaction norms: differences between sites could reflect environmental selection, population turnover, study protocol, relative capture/detection, or clade composition. Nor does it establish which forest-structure axis or resource changes produce shared deviations. Full protocol cross-method gate not met. Maintain previous guild-context stop. Next distinct question: whether a pre-specified *measured* forest gradient (with harmonized sampling strata and effort) predicts direction of deviation in held forests, separating baseline K, K×gradient random slope, and K×forest unexplained covariance; do not promote until support and source checks pass. 
Code pcc1.cjs, matched.cjs, replay.cjs; connected JS execution, standalone Node replay not separately executed. Results CAPTURE_* / ACOUSTIC_* / MATCHED_RESULT.json / READBACK_SUMMARY.json.