# R50 species-deletion sensitivity in the European archive

This is a post hoc diagnostic of the influence of *Plecotus auritus* on species-level R50 responses. Results apply to relative assignment of recorded species labels across environments, conditional on the observation archive. The taxon was chosen after inspecting the 14-species results.

## Analysis

1. The second-stage-only diagnostic retains the original slopes and their full joint bootstrap covariance for the remaining 13 species. It fits 12 new within-roster contrasts and restricts each of the same 20 PHYLACINE trees.
2. The analysis deleting the species from both stages also removes all 8,763 pairs involving it before fitting the ridge model. The sample of comparisons for each retained species pair stays the same. It re-estimates log-odds slopes, endpoint covariate scaling, standardized AR nuisance channels, cluster weights and both bootstrap distributions. All 19,521 remaining comparisons involve 1,094 endpoint cells, 45 blocks and 36 providers. All 999 spatial draws and 976 of 999 provider draws included all 13 taxa. The estimable joint R50/PAVD contrast covariance has rank 24 under both sampling schemes.
3. The second-stage fits use the original 0.10 prior scale and re-standardize log AR separately in each training roster. The code reproduces all three latent-share means from the upstream 14-species main fits before deletion. The finer quadrature check uses the original 0.002 tolerance for the mean slope, heterogeneity and phylogenetic mixing parameter.

## Deletion from both stages

Latent species variance shares are posterior means with 95% credible intervals in percent. Rows use the covariance under the named resampling scheme.

| Bootstrap scheme | Wing AR | Phylogenetically structured residual | Independent residual |
| --- | ---: | ---: | ---: |
| Spatial | 16.3 [0.02, 62.3] | 35.1 [1.0, 88.8] | 48.5 [4.4, 92.5] |
| Provider | 11.0 [0.02, 43.2] | 29.4 [0.8, 82.6] | 59.6 [10.7, 95.4] |

Leave-genus-out scores give equal weight to the six retained genera, averaging over species within each genus. For comparison, the original roster has seven genera. Negative changes indicate smaller MSE.

| Data and fitting | Tree vs IID, spatial | Tree vs IID, provider | Tree + AR vs tree, spatial | Tree + AR vs tree, provider |
| --- | ---: | ---: | ---: | ---: |
| Full 14 species | −7.63% | −5.67% | +25.08% | +29.90% |
| Omit *P. auritus* at stage 2 only | −15.81% | −13.71% | −1.94% | −4.66% |
| Omit *P. auritus* at both stages | −8.78% | −7.62% | +1.40% | +3.81% |

In the both-stage deletion, the tree-only fit reduces MSE for three of six genera in each resampling scheme; the improvement in the equal-genus mean persists. The large AR penalty depends on the roster. Removing this species also changes the represented cells, blocks and weight distribution. With six held-out genera and one archive, predictive gains are descriptive. These data cannot identify a detection mechanism or estimate transfer to a new region.

For 78 species pairs on each of two axes, bootstrap-mean-centered simultaneous bands from both resampling schemes exclude zero for two R50 contrasts. *Rhinolophus ferrumequinum* exceeds *Eptesicus serotinus* by 0.181 and *Nyctalus noctula* by 0.242 log-odds units per 0.1 R50. Using fitted-point-centered maximum deviations, zero R50 contrasts meet that criterion. No individual PAVD contrast meets it under either centering.

## Reproduction

Run from the parent european_response_partition directory with the inputs listed in eu/inputs.json. The first-stage source and phylogeny are pinned upstream at f81508312d6382992b5e32250a92348f0e71f218. The second-stage fits and pairwise simultaneous bands can also be run from the saved aggregate products.

```bash
out=posthoc_leave_plecotus
OPENBLAS_NUM_THREADS=1 python "$out/refit_13.py" . "$out/refit"
OPENBLAS_NUM_THREADS=1 python "$out/leave_plecotus.py" . "$out/leave_plecotus.json"
OPENBLAS_NUM_THREADS=1 python "$out/leave_plecotus.py" . "$out/both_stages.json" --refit-data "$out/refit"
# To check simultaneous bands from archived aggregate draws without refitting
unzip -o "$out/refit/bootstrap_samples.zip" -d "$out/refit"
OPENBLAS_NUM_THREADS=1 python audit/contrast_audit.py "$out/refit" "$out/audit"
```
