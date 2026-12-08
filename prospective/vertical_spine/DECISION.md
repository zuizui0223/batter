# Decision — common vertical allocation spine (2026-12-08 JST)

## Executed, not a new primary confirmatory finding

PCC1 89 capture taxa / 16 forests / 231 rows provides the full field-roster random-effects reference: baseline 67.19%, context 32.81% (31.34% K×forest), with iid species×forest 1.47% included in that context percentage. Acoustic context covariance did not pass its gate. This is a reuse of the exact completed PCC1 result, not a rerun. In the common three-tier convention below, full PCC1 baseline 67.19%, context 31.34%, residual 1.47%; shared forest intercept at boundary zero. Do not add old M0 71.8% to M1 31.34%.

New measured (29/10/94), matched mass/diet (24/10/87), 72 conditional-mean (72/11/194), and three seeded stochastic imputation M2 fits: 11 model fits, 22 optimizer starts. All converge (max KKT 1.98e-6, max start objective difference 3.43e-6). Source blobs exact, original NPZ zip members CRC checked, 20-tree mean K exactly matches archived JDF29 triangle, 88 readback arithmetic checks max discrepancy 7.99e-15. Same numerical engine adaptation; not an independent optimizer refit or external field validation. Protocol d3e922b2a0bc533254a6add5bf7f9b76a0e70743, implementation 472d8cf25dc5796b8e79d7595332a571df99d0f9, measured results 1512ea2db41c8693b1d3687ae59f8dc59f68cf27, imputed mean a416d5b514feafb68d7ba04562a015df00e01835, draws 744088bd5f08d92f736129b9ffc1dc0ee3c90c81, readback be19ba3eaa384750f6b888add7c352311226624b.

## One-fit decomposition

Latent shares excluding diagonal working observation variance. Fixed-predictor variances evaluated on balanced Cartesian product of roster species and forests; random variance components plus those orthogonal fixed contributions. These are model-based descriptive reference shares, not variance explained in realized abundances or a causal partition.

| Roster | Baseline total | Forest context (excluding iid species×forest) | iid species×forest |
|---|---:|---:|---:|
| Full 89 PCC1, no traits | 67.19% | 31.34% | 1.47% |
| 29 measured M2 | 70.74% | 27.26% | 2.00% |
| 24 measured mass+plant diet M3 | 68.43% | 28.62% | 2.95% |
| 72 conditional means M2 | 71.68% | 26.13% | 2.19% |
| 72 stochastic draws M2 | 65.85–69.43% | 26.95–33.06% | 1.09–3.62% |

29 M2: 30.54% K baseline, 40.20% fixed baseline traits, iid species at boundary zero; 13.67% K×forest, 12.63% trait×environment, .95% common environment (fixed plus random), 2.00% iid species×forest. 72 mean: 45.50% K baseline, 2.80% species, 23.39% fixed traits, 16.30% K×forest, 9.77% trait×environment, .05% fixed common environment, 2.19% residual. Because trait-missingness is high (only 37/72 measured digits, 59 AR, 54 PF), the size of the fixed component and trait attribution is sensitive to imputation. Three univariate conditional draws do not preserve cross-trait residual covariance and are not formal multiple-imputation intervals.

29 M2 conditional fixed digit contribution is 91.93% of the fixed baseline predictor variance (not 92% of the baseline total or total heterogeneity). Conditional mean imputation 90.55%, stochastic draws 48.43–85.61%; in draw 1 AR contribution exceeds digit contribution. Signed covariance allocation can be negative; do not equate it to incremental R² or causal effect. D3/FL coefficients positive and D5/FL negative throughout 29 M2, 24 M2/M3 and 72 mean + three draws. PF×foliage coefficient negative across all these fits, but PF main effect is not stable (29 −.181, 24 adjusted +.037, 72 mean +.020, draws −.001 to +.087). Coefficients have conditional GLS SE only; not calibrated intervals for final causal or between-study claims. In 24 M3 plant fraction baseline coefficient +.894 (conditional SE .415), plant×canopy −.021 (.319). Plant diet cannot be called zero or excluded; negative covariance attribution does not imply no effect. Strong collinearity of FL/mass and possible residual source/detection confounding. Forest-specific responses may reflect population turnover and sampling, not individual plasticity.

## Claim-based evidence crosswalk, provisional

The 131-item inventory was not located; the paper branch has a conservative 118-entry coverage audit, 7 explicit and 7 partial, and a separate 63-row ledger as reported in that audit. Do not assert complete integration or independence of reused datasets. The rows below are provisional anchors, not a replacement for the entire ledger.

| Claim | Anchor evidence | Required qualification |
|---|---|---|
| Stable species/lineage allocation | PCC1 + new spine, capture/acoustic original meta fits | Method-specific observed stratum, not inheritance demonstrated experimentally; strict held-forest acoustic new-species transfer failed |
| Morphology informs allocation; voice interacts with context | new spine; JDF29 (7af4634f) and GV8 broad labels; E08 | CT morphology/strategy labels same source; broad flight-space and vertical rank distinct; JDF29 strict joint gate failed; voice main effect unstable |
| Forest-specific deviations can be phylogenetically structured | PCC1 + new spine | Same capture archive; acoustic context support unresolved; direction-specific measured gradient transfer still unproved |
| Resource geography sorts mapped distributions | E02–E05; E01 failed universal richness | Predictive association for fruit-using bats, not causal food limitation; local food height and coarse diet not equivalent; no claim diet irrelevant to height |
| Vertical allocation changes conditional geographic overlap | v0.5 section 3.6; scenario-only atlas | Relative two strata; no validated absolute flight-height occupancy or independent map validation; common reference support required |

The broad hierarchy is stable in these same-archive point estimates. No held-forest/genus or source-withheld test of this newly fitted model, formal variance-component uncertainty, systematic source independence audit, or full 131-row ledger has been completed. Next gate: freeze paired held-forest / source and strict genus transfer on the same measured support, then extend claim matrix and rewrite Results. Manuscript and main unchanged; no operational SDM update.