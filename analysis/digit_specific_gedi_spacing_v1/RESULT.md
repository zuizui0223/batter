# Direct digit III and V relative length versus canopy-conditioned vertical spacing
2026-12-28. Parent PR138; main #134. Whole canonical capture/acoustic DB screened. Rebuilt 208 direct same-source D3/D5/FA triplets across 133 species from canonical trait_values exactly as digit_decomposition_v1; relative lengths identical to previous direct table. Exclude estimated/incomplete/known juvenile/flagged anomaly, equal source weights on log length. No new source or canonical trait change. PR133 corrected static rank results concern a different endpoint; PR139 checks confirm A. obscurus third digit missing terminal component, A. fimbriatus full component ratio but no same-source forearm or numeric admissible acoustic pair; do not fabricate full relative lengths. No partial measurements mixed into full trait cohort.

## Primary: absolute upper-share gap in recurrent same-guild, same-family pairs
Fruit capture: 150 pair-panel observations, 12 forests, 13 species, 47 dyads, exactly same comparison count and endpoints as PR138. All eligible DB with complete direct D3,D5,FA,peak,band,mass screened without requiring prior ratio/PC; pooled capture collapses to fruit cohort after recurrence pruning. Acoustic aerial 20 candidate co-observed dyad rows but no surviving recurrent dyad with >=2 in each panel group. No acoustic estimate; other guilds fail gates. Pair and panel×guild×family FE, equal forest weighting, interaction with frozen upper30 (30–35 m PAVD SD). Absolute log relative lengths and FA in units log(1.1); other covariates frozen log SD. Approximate max delete-forest/endpoint/pair 95% intervals, four intended Holm tests (two unavailable).
| Trait difference × upper30 | beta [95% CI] | raw p | Partial R2 |
|---|---|---|---|
| D3/FA | +.0896 [-.5492,.7284] | .7633 | .00777 |
| D5/FA | -.3450 [-1.4601,.7700] | .5099 | .05768 |
| Forearm length | +.0542 [-.2024,.3107] | .6512 | .02208 |
| Mass | -.0574 [-.6518,.5369] | .8354 | .00300 |
| Peak frequency | +.0306 [-.1942,.2555] | .7699 | .00362 |
| Bandwidth | -.0737 [-.6741,.5267] | .7921 | .00858 |
Holm p=1 for both digit tests. D5 partial R2 greater but negative coefficient means larger D5 differences are associated with LESS canopy-related widening, not D5 driving expansion. Digit contrast D3 minus D5 +.435 [-.796,1.665], no reliable difference. D3 sign changes on deletion; D5 negative in 12/12 forest and 47/47 dyad deletions, changes sign in species deletion (range -.448 to +.097). Partial R2 is conditional residual variance fraction; all six terms explain 7.60% of weighted within-FE variance. D3/D5 VIF 1.34/2.98; FA/mass VIF 19.77/21.36, condition 10.56 (size covariate redundancy).

## Sensitivity and interpretation
| Model/support | D3 beta | D5 beta |
|---|---:|---:|
| Primary, both FA and mass | +.090 | -.345 |
| Same cohort, mass-only size | +.133 | -.320 |
| Same cohort, FA-only size | +.112 | -.359 |
| Exclude BDFFP | +.119 | -.377 |
| n>=20 (25 dyads) | -.015 | -.292 |
| Upper30 with lower PAVD | +.128 | -.468 |
| 20–30m, primary radius | +.094 | -.476 |
| 20–30m, near radius | +.047 | -.244 |
| Pgap | -.137 | +.676 |
| Shared documented food (39 dyads) | +.090 | -.355 |
| Castillo-only (31 dyads/11 species/9 forests) | +.302 | +.118 |
All intervals include zero; Castillo-only changes D5 sign, stricter component n>=3 8 species/15 dyads fails gate. No established D5 negative effect. Size-control sensitivity exploratory, added after observing VIF; no primary change. Same genus only 4 dyads/7 species, native effort-known 3 dyads/3 species, native all 14 dyads/7 species, no width result (binary overlap not distinct width).

## Matched direct ratio / extent
Absolute gap with direct ratio difference + absolute mean relative digit extent difference plus controls, same 47 dyads: ratio +.187 [-.268,.641], extent -.055 [-1.005,.894]. Direct ratio without extent +.197 [-.316,.711]. Canonical ratio on matched size-and-acoustic control configuration +.249 [-.480,.977] (frozen ratio SD differs from direct log1.1 unit, do not compare coefficients as equal-unit). Ratio+extent magnitude model is not linear rotation of absolute digit-gap model. Signed contrasts oriented to higher direct D3/D5, same cohort: exact signed linear rotation checked for both signed and absolute outcome. Signed gap ratio -.349 [-1.222,.524], extent +.880 [-1.178,2.937]; absolute gap ratio -.011 [-1.018,.995], extent +.525 [-2.004,3.055]. None clear; orientation is direct ratio, not PR136 PC1, so not a replication.
No single digit identified as responsible for the PR138 ratio-associated widening. D3 slight positive, D5 larger negative conditional estimate but source-dependent; candidate skeletal balance between digits rather than simple length of one, not proven. Neither cause nor biomechanics, competition, actual height, or detection-corrected niche is established. Pair FE accounts for time-invariant pair identity/ancestry, not residual phylogenetic or observation errors. Additional repeated acoustic and multistratum source-verified measurements necessary; do not move from static positional D5 finding to causal spacing claim.

Reproduce OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/digit_specific_gedi_spacing_v1/run.py. Includes source triplets, derived traits, pair table, all fit gates, effects, partial R2, collinearity. All direct trait relative lengths and signed rotation checked; no canonical DB alteration.
