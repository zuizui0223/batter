# Within-guild phylogenetic functional traits and vertical niches
2026-12-28. PR132 snapshot, no environmental filter. Ecological association, not a predictive exercise.

## Data and method
Screened canonical forest_species DB: capture 37 landscapes/143 species, acoustic 11/62; inherited quantitative eligibility and n>=10 give 33/101 (321 panel-species observations), 9/48 (117) before trait/guild/phylogeny/within-panel matching. Uses PR131 direct trait overlay and PR123 native profiles; no imputation, no new field records. For upper-share analysis, use within-method survey panel × reviewed foraging guild fixed contrasts, repeated-species independent plus phylogenetic covariance, log mass and the three log traits simultaneously. Width is normalized height SD in native >=3 strata only; rank positions spaced 0–1, not metric flight heights. Primary width restricts known or equal-design effort. No direct acoustic detection or capture-efficiency model. All eight guilds enumerated, not pooled as a residual class; pooled model shares slopes but retains panel × guild intercepts.

The canonical 190-taxon shared-history matrix had three negative eigenvalues (min -0.06668); eigenvalue clipping/renormalization changes entries by at most 0.01215 (RMS 0.000498). After the original run, we identified 14 verified canonical taxon aliases in the existing keys.csv and applied the same join to the full matrix as to mean20 before repeating all tests. This is a join correction, not selection on effect; original exact-key-only results are preserved as a sensitivity (exact_key_only_sensitivity.csv). Duplicate tree tips within a model rejected. Exact positive-definite mean20 matrix used separately, on its own taxonomic support; it is not a perfectly matched-cohort covariance test. REML variance-component estimates; approximate conservative unadjusted 95% intervals use max(model-based SE, conditional delete-forest SE, conditional delete-species SE) and t df=min(forests,species)-1. Deletions condition on fitted covariance ratios; this is not a full Bayesian measurement-error analysis.

## Primary joint upper-layer share (coefficient per frozen 1 SD log trait)
| Method / guild | Forests | Species | Finger beta [95% interval] | Peak | Band |
|---|---:|---:|---|---|---|
| Capture pooled within guild | 24 | 34 | +.099 [-.206,.404] | -.065 [-.244,.115] | -.106 [-.323,.111] |
| Capture fruit | 24 | 18 | +.134 [-.661,.928] | +.036 [-.150,.222] | -.184 [-.464,.096] |
| Acoustic pooled within guild | 9 | 23 | +.023 [-.196,.242] | -.249 [-.571,.073] | -.082 [-.240,.076] |
| Acoustic aerial | 9 | 17 | +.005 [-.197,.206] | -.227 [-.532,.078] | -.074 [-.220,.073] |

None of 12 estimable primary contrasts is significant (Holm-adjusted p=1 throughout). Joint peak and bandwidth in aerial acoustic are negative in every single forest/species deletion; fruit finger ratio stays positive, and fruit bandwidth negative, but intervals are wide. Do not equate direction consistency with significance. Other guild complete-case estimates below coverage gates. This does not establish three independent functional associations or disprove prior broader taxonomic comparisons.

## Candidate ecological pattern: an acoustic trait complex within aerial insectivores
Available-case band + mass model (9 forests, 26 aerial species): beta -.1563 [-.2633,-.0493], unadjusted p=.00980; forest-deletion range -.176 to -.131; species-deletion range -.163 to -.135. The pooled within-guild acoustic model also shows negative association (32 species; -.184 [-.302,-.065], unadjusted p=.00716). Fruit capture band + mass association negative but not clear (23 species; -.133 [-.303,.037]). These are marginal analyses of one focal trait with mass and phylogenetic covariance, not independence from both functional traits.

Post-fit matched-cohort diagnostic (same 17 aerial species):
| Model | Band beta [95% interval] | raw p |
|---|---|---:|
| band + mass | -.120 [-.234,-.005] | .043 |
| band + mass + peak | -.070 [-.175,.036] | .168 |
| band + mass + finger | -.121 [-.273,.031] | .103 |
| band + mass + peak + finger | -.074 [-.220,.073] | .280 |

Within-panel trait correlations: bandwidth vs peak +.686, bandwidth vs finger -.837. Peak adjustment reduces the band coefficient; digit adjustment increases uncertainty; restricting coverage also attenuates the available-case effect. Neither this diagnostic nor the marginal significance can identify acoustic bandwidth as the unique functional mechanism. The pattern is consistent with a correlated acoustic/flight morphology syndrome within the same foraging mode, not established as a causal syndrome. Peak's negative joint slope is directionally stable but not independently resolved. No cross-guild slope comparison established.

## Niche width
Strict native-effort joint capture fruit: 3 landscapes/8 species/13 observations; acoustic aerial: 2 landscapes/13 species/30 observations. Coverage gates fail (at least 10 species and 3 forests). Including unknown/nonconcurrent effort in exploratory native capture fruit (6 forests/12 species/39 observations), width estimates: finger +.129 [-.110,.367]; peak -.047 [-.192,.097]; band +.021 [-.144,.186]. All intervals overlap zero. Thus width remains unresolved, not evidence of absence. No width derived from binary upper-share, no new seven-layer observations. Center-conditioned spread is secondary in effects.csv. Other guilds likewise sparse.

## Next macroecological work
Prioritize filling native >=3-stratum effort and expanding multilayer acoustic forests (currently two comparative landscapes), then broaden paired trait coverage and contrast joint trait-axis vs individual-trait associations within aerial foragers. Avoid substituting forecast metrics or more GEDI pixels for biological support. No claim of competition/causal segregation, or independent trait effect from this run alone.

## Reproduction
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/within_guild_phylo_niche_v1/run.py. Outputs coverage, effects, matched cohort diagnostics, matrix audit/aliases and within-panel correlations. PLAN frozen before fitting. The first run failed before fitting because statsmodels not installed; replaced Holm with equivalent sorted cumulative-max formula, reran successfully. Exact-key-only sensitivity recorded before verified alias correction. No canonical database edits.
