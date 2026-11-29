# North American monitored bat labels and lower-half PAVD

The 19 eligible species on nine genera did not reproduce the lower held-out-genus error of the European phylogenetic model. The two analyses address different response families, predictors and spatial grains. The North American result concerns how frequently a species carried the positive recorded label within equally monitored pairs under different landscape-level lower-half PAVD fractions.

| Full AR + phylogeny model, mean share [95% posterior interval] | 2×2 spatial blocks | Source-token components |
|---|---:|---:|
| Wing aspect ratio | 12.85% [0.02, 50.45] | 8.61% [0.01, 32.38] |
| Residual phylogenetic structure | 17.48% [0.43, 63.03] | 11.39% [0.38, 41.92] |
| Independent species residual | 69.67% [19.44, 97.29] | 80.00% [47.14, 98.09] |

Percentages are conditional on the fitted species roster. Shares are posterior means with marginal equal-tailed credible intervals. Beta for one SD higher log AR per 0.1 PAVD was −0.072 [−0.208, 0.066] and −0.086 [−0.233, 0.064], respectively. The independent residual includes other species differences and observation effects. The analysis cannot separately estimate detection bias, geographic effects or unmeasured biological traits.

| Leave-one-genus-out comparison, mean squared error weighting genera equally | Spatial | Source |
|---|---:|---:|
| Intercept-free independence baseline | 0.305778 | 0.305778 |
| Phylogeny, without AR | 0.327223 | 0.334644 |
| Phylogeny and AR | 0.338455 | 0.348153 |
| Change after including phylogeny | +7.01% (5/9 genera improved) | +9.44% (4/9 improved) |
| Further change after including AR | +3.43% | +4.04% |

The original V17 cohort was reproduced at 7,937 pairs, 333 units, 217 sites, 65 native cells, 46 spatial blocks, 30 source components and 23 species. Four species failed the pre-outcome screen: *Choeronycteris mexicana*, *Corynorhinus rafinesquii*, *Idionycteris phyllotis*, and *Macrotus californicus*. Retaining supported endpoints left 7,635 pairs and kept all units, sites, cells, spatial blocks and source components. The two sets of 999 resamples yielded 978 and 971 connected, converged draws. All 19 names matched the 20 checksum-verified PHYLACINE draws. Bootstrap covariance in the estimable contrast space was positive definite for both methods.

The original V17 test of trait-constrained sorting remains a separate failed test. Here, species-by-PAVD terms are free, ridge-regularized coefficients. PAVD is centered at the training-weighted mean in each fit. The unit of change is 0.1 of the GEDI lower-half PAVD fraction in approximately 96-km cells across all qualifying land cover. These data concern discordant recorded labels among taxa sampled for equal numbers of nights. Occupancy, flight height and identical sampled calendar nights were not measured. Held-out predictions target coefficients that were co-estimated using the first-stage dataset; these predictions do not test new regions or raw independent monitors.

## Execution and reproduction

Prior design 466818440ac4c39517323047d8bcdab93d84b1da and centering amendment 6a1ae435da452a3d78cd12e74498e040a3235cce precede inspection of free slopes. The original WorldClim host timed out in both attempts of run 46235945747, before any estimate. Run 46236290666 used a pinned public copy of the six input TIFFs. Individual member SHA-256, dimensions, and coverage counts matched the original V17 archive. The same run completed stage B and phylogeny recovery. The artifact ZIP (ID 15300625804) has SHA-256 2b1f48d279a1135d0ff69641fc8866a9db6c522488b59607e260a8715ff39e2c. The archive passed a full ZIP CRC check. The job subsequently exited at the European code's posterior quadrature convergence check, before reporting a stage-C conclusion.

For stage C, the model and priors were kept fixed and the half-normal prior was integrated on its native scale from zero to 14 prior SD. This resolves poorly sampled tails of the European prior-quantile quadrature. The 42×22 and 63×33 integration grids agreed within 0.000001 in posterior beta, tau and lambda means across both bootstrap sources and all model/prior combinations. An independent generalized Gauss–Laguerre integration confirmed the primary full-model posterior means. Species-level covariance was recomputed from the archived draws, and genus-equal MSE was recomputed from species predictions.

From the root of this repository, run the following offline continuation on the saved stage-B data. It writes stage-C results in place.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python prospective/macro_community_fd/batamp_response_partition/finish.py prospective/macro_community_fd/batamp_response_partition/results
```

For re-acquisition and refitting from the primary archives, the dedicated workflow runs run.py with the V17 environment and input checks.
