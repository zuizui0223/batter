# Joint functional-trait space and niche differentiation among close relatives
2026-12-28. Frozen PR134 canonical inputs. No GEDI filter, no forecast, no new observation or canonical changes.

## Functional space
79 directly trait-complete roster species with reviewed foraging guild (32 aerial, 19 fruit, 14 animal glean, 5 omnivore, 4 nectar, 2 flutter, 2 trawl, 1 blood). PCA on frozen log-standardized digit III/V, peak frequency and search-call bandwidth, one row per species. PC1 explains 62.7%: loadings +.674, -.526, -.519 respectively (larger digit ratio, lower peak and narrower bandwidth). PC2 20.6% (+.737,+.428,+.523); PC3 16.7% (+.053,+.735,-.676). All axes retained for distance; no PCA-derived outcome fitting. Trait space includes species without eligible vertical observations, and trait completeness limits representation.

## Primary: absolute functional distance vs absolute upper-share gap
Unordered pairs are co-recorded within same survey panel, same reviewed guild and same family or genus. Panel×guild×family fixed contrasts, equal forest weight, log mass difference and mean, continuous shared-history dissimilarity; endpoint species, forest and pair deletion uncertainty. K repaired and 14 verified aliases applied as PR134. Functional distance is RMS of three standardized trait differences (equals all-PC Euclidean norm / sqrt(3)); outcome is upper-layer share gap, not absolute height.
| Method | Scope | Forests/species/dyads | Beta [approx. 95% CI] |
|---|---|---|---|
| Capture | same family | 20/25/133 | -.101 [-.356,.155] |
| Capture | same genus | 10/14/13 | +.323 [-1.814,2.459] |
| Acoustic | same family | 7/19/33 | +.200 [-.659,1.058] |
| Acoustic | same genus | 1/9/16 | below gate |
All three estimable Holm p=1 (4 prespecified, one unavailable). Raw eligible joint acoustic same-genus pairs occurred in 4 forests but only 1 forest retained more than one comparable dyad per panel×guild×family; this is not a null result, it is a coverage limitation. Within-family capture fruit -.096, within-family acoustic aerial +.187, shared documented food capture -.063 (all intervals cross zero). Same-family and same-genus estimates are nested, not independent replications. No evidence that greater joint trait distance generally produces greater vertical separation.
Acoustic family slope remains positive under each single-forest/species/pair deletion, but interval wide. Equal-dyad weighting and alternative mean20 covariance dissimilarity do not change inference. Unweighted multi-membership REML including independent species, phylogenetic endpoint and repeat-dyad random effects converges: functional distance capture family -.002 [-.144,.140], capture genus +.373 [-.114,.859], acoustic family +.094 [-.277,.466] (conditional model-based intervals). Dyad-average diagnostic is descriptive only.
Axis-distance decomposition (PC1 gap plus remaining PC2–3 Euclidean gap) inconclusive: capture genus orthogonal distance +.512 [-.754,1.777], acoustic family PC1 +.121 [-.316,.557]. Not a unique or synergistic trait effect.

## Direction versus distance: separate post-fit diagnostic
Absolute distance ignores which direction a species differs. On the same complete-case functional roster, use signed PC scores and mass with PR134 phylogenetic repeated-species GLS, panel×guild×family or genus contrasts. PC1+mass model on family support:
| Method / guild | Forests/species | PC1 slope [95% CI] |
|---|---|---|
| Capture pooled within guild/family | 24/32 | +.202 [-.014,.418] |
| Capture fruit | 24/18 | +.111 [-.070,.293] |
| Acoustic pooled within guild/family | 8/20 | +.222 [-.140,.585] |
| Acoustic aerial | 8/14 | +.218 [-.091,.528] |
All four positive through every single-forest/species deletion; no unadjusted 95% interval excludes zero. Joint three-PC + mass slopes for PC1 likewise positive in these four cohorts but wide. This is a directionally consistent functional-syndrome candidate, not confirmatory evidence or independent replication of PR134. Same-genus directional capture fruit joint fit unstable, and acoustic genus deletion intervals unavailable. Do not infer close relatives always order along PC1 or that distance determines partitioning. A signed linear rotation of the raw joint traits does not create new independent information.

## Native multilayer distance
Known/equal effort: capture 3 forests/8 species/20 dyads, acoustic 2 forests/12 species/20 dyads, neither meets forest/species gates. Including unconfirmed/nonconcurrent effort, capture same-family 6 forests/15 species/54 dyads: center gap +.005 [-.547,.556], width gap -.076 [-.479,.327], Hellinger +.036 [-.546,.617]. All inconclusive. No independent width from two-layer shares; source strata normalized to rank, not metric space.

## Interpretation and next stage
The multi-trait phenotype space is structured, but absolute distances are not established as a general map of niche separation. Directional sorting (larger digit ratio coupled to lower/narrower calls) may be more informative than phenotype dissimilarity within guild, and should be tested with additional comparable data, especially multi-stratum acoustic panels and close relatives. Neither competition, causal functional synergy, true activity detection, nor evolutionary divergence is established. Shared-history dissimilarity is an approximate relatedness covariate; primary delete uncertainty is approximate, dyadic GLS sensitivity adds residual covariance but does not correct capture/acoustic detection. No significance-vs-nonsignificance claim between guilds.

## Reproduce
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/functional_trait_space_niche_v1/run.py
Then python direction.py (post-fit diagnostic, reuses PR134 function definitions and inputs) and python plot.py. Pair table compressed for transfer. Initial run hit uninitialized diagnostic accumulator after fitting the first cohort; initialized it and replayed all tests, also excluded native detection-only method from pair export. No primary specification changes. Coverage and effects tables include failed gates and all estimated terms.
