# FD35B — fine mapped functional replacement across vegetation profiles: complete, no promotion

Frozen after FD35A's immediate-neighbor support stop at a45a9b660ff9525a283210962c69d67608c42abf. [Successful run 47463371333](https://github.com/zuizui0223/batter/actions/runs/47463371333), jobs 145494072545, 145494072825. Output archives [phase 0](https://github.com/zuizui0223/batter/actions/runs/47463371333/artifacts/15907743246) and [phase 1](https://github.com/zuizui0223/batter/actions/runs/47463371333/artifacts/15908123053), ZIP digests sha256:3321ce5733e05871f71901f3b0900ead1268b3835d7a6f971d8bdab0ca58ac6f, sha256:a673e53ede5c0ff08ec1a1e24ee63f13068abb75d05a168548ff121634e4fcf5 verified against Actions metadata. All seven input archives/member hashes, grid and 5760 original membership census values verified per phase. 92974179 production arithmetic checks, max discrepancy 7.993605777301127e-15; 2496 score rows. No q, predicted heights, observed occupancy, or new independent animal survey.

## Support
FD35A tested 266692 immediate-neighbor edges with zero definite two-sided crossings due to the guarded boundary design; its stop is not a negative biological result. FD35B used the original V85 fixed 16 displacements (48–407 km), both lattice phases and guard24/12. The original guard24 phase0 all-taxon 165527-pair, 7939 two-sided V85 census reproduced exactly. Exact trait names: 160 wing, 160 acoustic, 153 ABC diet, all 153 jointly available. Primary guard24 phase0: 7575 definite two-sided pairs after trait/richness filters (Africa 2824, East Asia 1808, North America 572, South America 2371), 116 fine and 56 coarse blocks. Phase1 7519 pairs. Guard12 13283/13485 respectively. All primary common-roster spatial and regional designs supported. Stricter >=2 crossing taxa on each side has incomplete support; do not use as replacement primary. The 153 taxa are the reference roster, not necessarily all taxa crossing on eligible edges. Range states are compiled map labels, ambiguous excluded, not actual species records; pairs overlap within blocks.

## Predictive result
Predict the signed difference between equal-weight gaining and losing taxa's trait centroids after subtracting global genus means; algebraic map replacement, not temporal turnover. Compare conventional model C (geography, richness, coverage, known genus mean trait contrast, climate and conventional vegetation) to P adding all 16 signed Hellinger-profile differences. Equal region, block, displacement, pair weighting; held blocks buffered by one native cell; same edges and scoring for each domain. Relative gain =100*(MSE_C-MSE_P)/MSE_C. Primary guard24 phase0, ridge .1:

| Domain | 480 km blocks | 960 km blocks | Leave region out | P>C over 36 guard/phase/penalty/design settings |
|---|---:|---:|---:|---:|
| F | -1.152% | -2.506% | -2.018% | 7/36 |
| A | -0.335% | -1.239% | -1.487% | 3/36 |
| T | -1.919% | 0.186% | 0.086% | 14/36 |
| I3 | -0.899% | -1.697% | -1.634% | 4/36 |

All four frozen primary and joint screens false. In phase0 primary joint I3, 480 km and 960 km positive folds 0/5 and 0/5, positive blocks 40/116 and 20/56; leave-region-out 0/4 positive regions. Phase1 some within-region F improvements but whole-region transfer worsens for every domain at primary guard. No robust full-profile increment; no conclusion of ecological equivalence or irrelevance. Known genus mean contrast is conditional information about the replaced taxa, not a pre-observation forecast of which species occur. The study does not show that all aspects of forest structure have no effect; conventional variables already include structure.

## Exact genus-trait arithmetic
Squared residual/raw ratio (equal region average norms; genus means include all known trait species, including target taxa):
| Domain | Phase0 | Phase1 |
|---|---:|---:|
| F | 23.74% | 24.16% |
| A | 19.54% | 18.21% |
| T | 2.95% | 1.87% |

This ratio quantifies squared discrepancy from a same-roster genus-mean reconstruction; not a causal share, independent prediction, or variance explained. Raw squared norm = genus squared norm + residual squared norm + signed cross term. East Asian T has effectively zero raw and residual contrast because the broad coded diets are identical on these edges; ratio undefined regionally. Do not equate coded diet similarity with actual prey similarity. F residual ratio varies greatly by region (primary East Asia .515 vs South America .084), also dependent on regional genus membership, traits and range roster. These descriptive findings complement previous V27 phylogenetic reconstruction but are not new independent empirical corroboration.

## Decision
FD35B successfully resolved FD35A's *support* problem using fixed V85 geometry; environmental incremental gate still fails. Stop tuning the same compiled maps/profile regressions. A genuinely distinct next direction is occurrence-based functional sorting in fixed source/year and spatial blocks, assessing the direction of recorded species replacement without assuming map-derived occurrence or actual vertical activity, with explicit effort/provider confounding and frozen held-out tests. Existing European occurrence archive can be used for a first conditional record-based test, but not as a new independent global validation. No new empirical 3D SDM or main merge.
