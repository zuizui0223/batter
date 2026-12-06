# FG6 independent saved-prediction scoring review

**PASS.** No fitting-code import, refit or new ecological model was used.

| Arm | Frame | Canopy gain | Positive | Understory gain | Positive |
|---|---|---:|---:|---:|---:|
| baseline6 | core | -8.2737% | 1/5 | +11.9815% | 5/5 |
| baseline6 | broad | +10.3282% | 4/6 | +6.9093% | 3/6 |
| munster6 | core | -8.3063% | 1/5 | +15.1835% | 5/5 |
| munster6 | broad | +13.5291% | 3/6 | +10.3262% | 4/6 |
| updated6 | core | -8.3339% | 1/5 | +14.9970% | 5/5 |
| updated6 | broad | +13.3803% | 3/6 | +10.2116% | 4/6 |
| expanded7_common6 | core | -13.5387% | 1/5 | +15.1300% | 5/5 |
| expanded7_common6 | broad | +6.9607% | 3/6 | +10.2178% | 4/6 |
| expanded7 | core | -13.5387% | 1/5 | +13.7481% | 5/5 |
| expanded7 | broad | +6.9607% | 3/6 | +12.0530% | 4/6 |

Species-fold loss maximum difference: 2.220e-16. All MSE/CE aggregates and six fixed contrasts maximum difference: 3.331e-16.

The expanded common-six result is exactly the six-species subset of expanded-seven predictions; no resource pools were rebuilt. All 3-versus-4-species weights, fold signs, leave-one-fold ranges and within/between-guild flags match. The four absolute-gain components telescope and the underlying own/opposing MSE changes match.

Logical evaluations: 1463; origins: {'reused_fg5': 342, 'new_fit': 1067, 'reused_fg6': 54}. Saved cache probabilities and eta agree with their declared original predictions within 0.000e+00. Numerical diagnostics satisfy every frozen threshold; this is certificate checking, not an independent coefficient refit.

Expanded understory consistency: **True**. Expanded between-guild direction consistency: **False**. These are descriptive flags, not significance tests.

All per-species mean gains and the absolute decomposition are preserved separately. A favorable guild mean need not imply every species improves; neither a new source update nor adding one genus removes complete genus–guild confounding.

Reference return-status counts are retained in independent_scoring_review.json. Passing numerical certificates must not be described as all BFGS success flags being True.
