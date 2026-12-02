# B7 results — 2026-12-02

Workflow run [46834121099](https://github.com/zuizui0223/batter/actions/runs/46834121099), job 143298187592 completed successfully; implementation commit 77dc547aff3ae666be6f57c4be76c6037f81dc2f. Artifact 15581891142, ZIP SHA256 reported by upload: f41c944d850881955c254fb47af6590c48fde594642d5495aab43a8adb1a70dc. Numerical results below verified from executed job logs; artifact contents not independently downloaded in this session.

Primary matched-primer cohort: 217/263 usable bats, 7 species, 26 sites, 46 species-site cells, 10 species pairs in 21 crossed site rectangles across 13 sites. Both primers are measured on the same bats and not independent replication.

| Cohort | Primer | Q order | Q family | Order minus family | Support | Direction gate |
|---|---|---:|---:|---:|---|---|
| paired | Epp | .576498 | .523328 | +.053170 | pass | fail |
| paired | Zeale | .638648 | .547857 | +.090791 | pass | pass |
| available | Epp | .560247 | .510272 | +.049976 | pass | pass |
| available | Zeale | .628921 | .546438 | +.082483 | pass | fail |

Additive descriptive partial SSE reduction, primary cohort:
| Primer | Species given site, order | Species given site, family | Site given species, order | Site given species, family |
|---|---:|---:|---:|---:|
| Epp | .735327 | .489095 | .692390 | .687041 |
| Zeale | .835415 | .545158 | .729187 | .710403 |

Both taxonomic resolutions show a contribution of predator identity and locality, with an aggregate tendency for relatively stronger predator identity at order than family level. The direction robustness gate fails in the paired Epp and available Zeale analyses: do NOT claim fully robust confirmation, independent replication, causal prey choice, or an explanation of R50/PAVD. The additive quantities are descriptive in-sample conditional SSE reductions, not orthogonal variance partitions, predictive R2, or causal effects. The original main 3D-SDM branch and claims are unchanged. B6 prey trait matching remains unsupported. A prospective next step requires an independently grounded ecological prey-availability axis rather than additional opportunistic recoding of the same diets.
