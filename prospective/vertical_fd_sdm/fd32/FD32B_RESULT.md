# FD32B — same-forest grain sensitivity completed
Protocol frozen at 5b69cf58c32b9b7fbee2b5ce22d76b001df9093b, after FD32 and before FD32B outcomes. First workflow 47417561804 failed YAML validation before any job or outcome; block scalar corrected in 34d020bc867f8c9fc53cb0506e63875848da74f1. Successful run [47417701216](https://github.com/zuizui0223/batter/actions/runs/47417701216), job 145337697902, [artifact 15885329066](https://github.com/zuizui0223/batter/actions/runs/47417701216/artifacts/15885329066), digest sha256:ce77c7d49966458cd0693ba671696d45d0fea5c59b235c94604003e2b0048751 (Actions metadata). Exact FD32 output hash checked; all 10206 original prediction rows reproduced, max difference 1.7383317008068389e-13; 15120 sensitivity prediction rows saved. Post-outcome support diagnostic, not independent validation.

## Primary FAT146 raw, ridge 1, MSE (pp squared)
Same seven forests at coarse and native grain, excluding Catuaba, which lacks exact native support. Baseline M1 uses observed richness, record count and exact null fraction; M2 adds three forest structure proxies. Positive gain means lower MSE.

| Domain | Coarse 8 forests M1→M2 | Same seven, coarse M1→M2 | Same seven, native M1→M2 |
|---|---:|---:|---:|
| Flight | 10.012→9.692 | 5.431→7.714 | 5.431→8.701 |
| Acoustic | 85.341→36.770 | 100.605→81.140 | 100.605→131.618 |
| Integrated I3 | 32.234→53.096 | 8.796→8.363 | 8.796→24.731 |
| A−F | 51.880→35.039 | 96.697→95.290 | 96.697→174.046 |

Acoustic apparent coarse improvement drops from 56.9% to 19.3% on fixed support, only 3/7 held forests improve. Fine resolution still worsens 30.8%; the difference is not wholly due to Catuaba's omission. I3 slight coarse matched gain 4.9%, native worsening 181.2%; no rescue of FD32 primary gate. Relative foliage center vs acoustic excess Spearman .321/.536, coarse/native, LOO ranges −.086 to .486 / .371 to .657. A−F correlation .393/.321 with positive deletion ranges .029–.600/.086–.657, descriptive and not independently replicated. The original 8-forest positive acoustic deletion range is sensitive to the cohort. Same forest support isolates input-grain difference computationally but not a biological scale effect. Actual detector/net vegetation, measurement period, local flight paths and selection remain unmatched. No new field observations, actual forest-loss response, causal inference, or global SDM promotion. Main unchanged.
