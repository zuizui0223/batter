# B59E — Old World vertical rank portability: support audit

2026-12-06. Exploratory diagnostic; no new field campaign or confirmatory test. Original capture table pinned to b792b9c4d3e28f3ba68c22305b9fb1af9ceb7580, Git blob e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d. 14 rows, 9 tree-matched pteropodid species, 2 Philippine forests, 2494 captures. 5-record threshold: 13 rows, 2490 records, 4 shared species. 10-record threshold: 11 rows, 2477 records, 3 shared species. Retain source taxonomic spelling/crosswalk (pteropus_leucopterus corresponds to source Desmalopex).

## Result

Within each forest use log((high+0.5)/(low+0.5)/effort_ratio), then compare shared-species order across forests. Exact permutation of one forest's species labels; one-sided concordance. No previous model refit.

| Minimum records per species/forest | Shared species | Concordant pairs | Exact p |
|---|---:|---:|---:|
| 0 | 5 | 5/10 | .591667 |
| 5 | 4 | 4/6 | .375 |
| 10 | 3 | 2/3 | .5 |

At pseudocount .25/1 the 5/10 threshold results remain identical; no threshold result supports transfer. For the all-row arm pc=1 changes concordance to 4/10 (p=.758333). At min5, Makiling order P. jagori > H. fischeri > E. spelaea > M. minimus; Palanan H. fischeri > E. spelaea > P. jagori > M. minimus. Small sample; even 3/3 pairs at min10 cannot attain p<.05. Common effort offset cancels within a forest's ordering, not species-dependent detection. This does not establish lack of evolutionary conservation or measure actual feeding height.

## Integration and next gate

B59C/D independently support geographical food-list information for mapped distribution in the second lineage; no vertical inference. B58Q and B58TU remain negative or unidentified on vertical proxies. A direct matched same-resource observation (Aziz et al. 2017, doi:10.1002/ece3.3213) reports nectar feeding on durian by two pteropodids across heights, showing different feeding heights on the same plant species in one orchard. Original station-by-species height table not recovered here; published supplements list videos only. Additional direct-observation candidate Sritongchuay et al. doi:10.1016/j.gecco.2019.e00702 sampled top/middle/bottom of canopy and multiple plant species; species assignments and raw observation support require audit. Do not turn fruit/nectar examples into quantitative cross-lineage calibration. Use resource presentation, accessibility and observed behavior at height, not maximum plant height or inferred GPS foraging height as replacements. Source archive acquisition from Dryad could not be performed in this runtime (DNS failure).

Decision: HORIZONTAL_RECURRENCE_RETAIN_OLD_WORLD_VERTICAL_RANK_SUPPORT_INSUFFICIENT. No new macro proxy fit, no claims of adaptive radiation. New independent branch only; main and B59C/D unchanged.

Reproduction: see stage_b59e_old_world_rank.py; arithmetic computed from the original table in the chat analysis, the saved Python implementation is a reproduction recipe and has not been run in GitHub Actions.
