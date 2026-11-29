# V36 decision: balanced functional analog transport across genera

Frozen protocol efd1daa4e817a4e5e71f9d8185a4342b127df4ea; implementation e49adf8fcbf81b943a8fa5b894cc3bbb64c36f72; workflow head 1870eee35deed27442ca4492f9b6b6a92a634027. Run [46264410491](https://github.com/zuizui0223/batter/actions/runs/46264410491), job 141351035773; calculations and upload succeeded. Artifact 15310654534, ZIP 265554 bytes, SHA256 0aba70df2285f320d0172825af1fa61a2778408ca9e69b8fe2f6a9e285870577 verified locally; ZIP CRC passed. Member macro_fd_v36_result.json 98683 bytes SHA256 50f0ea0cb0a8d79492d3482f9225c7f54f4acc0a429daf02b577b2157a3d8d13; macro_fd_v36_pairs.csv 668231 bytes SHA256 3678bf5daba2d2a381fb12821c204cf53deba90b07f66e665e7547658306d524. Independently recomputed region-pair-weighted MSE-free transport cost means from 1849 exported rows (no duplicate target-region/source-region/target within cohort and grain) to 2.22e-16 maximum error. J=L+penalty identity max error 4.72e-16. Every matched comparison had control-average climate distance > near distance.

## Support
139 species, 65 genera; all retained rows without COMBINE split-source annotations on selected fields. Primary 5267 eligible admitted cells/six regions, 1935 attempted target block x other-region comparisons at grain 5; 1497 admitted in all 30 directed region pairs. Climate distance mean .588806 vs 1.107560 (46.84% smaller). High coverage 1861 cells/four regions, 352/501 comparisons, all 12 directed region pairs. Grain 10 stopped on frozen pair support: primary 179 comparisons/10 directed pairs (minimum 12); high coverage 0 admitted comparisons/0 directed pairs after minimum 10 target blocks per pair. No grain-10 biological scores, no change to gates.

## Primary and secondary endpoints
Equal directed-region-pair weighted cost; reductions 100*(1-near/control). Costs in normalized squared trait distance. Lower is better.

| Endpoint | Primary near | Primary control | Reduction % | High-coverage reduction % |
|---|---:|---:|---:|---:|
| Wing | .482702 | .482244 | -.0949 | +6.4349 |
| Acoustic | .686924 | .684924 | -.2920 | -13.9683 |
| Physical mass | .326692 | .320443 | -1.9502 | +14.9882 |
| Strategy | .971933 | .990492 | +1.8737 | -12.1778 |
| Joint | .695658 | .694279 | -.1985 | -4.5040 |
| Marginal lower bound | .617063 | .619526 | +.3976 | -4.9774 |
| Coupling penalty | .078595 | .074754 | -5.1387 | +.2211 |

19/30 directed primary pairs improve but only 2/6 target regions (North America +2.3197%, South America +3.4934%). Africa -1.5998%, Australasia -3.4021%, East Asia -1.1716%, Europe -2.4099%. High coverage 5/12 pairs and 1/4 target regions improve. Leave-one-region-out gains change sign. Primary decision FAIL at scored grain 5, grain 10 not admitted, robust scope FAIL. Do not claim trait-specific positive secondary results as independent confirmation: signs can reverse across cohorts.

Joint cost exceeds marginal lower bound by .078595 near and .074754 control, equivalent to 12.74% and 12.07% of their respective marginal lower bounds. This descriptive cost is the mathematical constraint of sharing one mass allocation across trait domains; not evidence that species are irreplaceable or a causal ecological process. The near-control contrast in joint penalty is not a robust increase/decrease inference. Same trait/range sources; repeated donors (max 121 uses in primary) and target/source regions, not independent observations. No randomized causal effect or real functional substitution inferred. No changes to V35 or previous failed structural gates, no retuning/merge.
