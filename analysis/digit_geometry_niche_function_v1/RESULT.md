# Relative digit III and V: distinct associations with vertical niche position, rank retention and plasticity
2026-12-28. Parent PR145 e99fb92cb34f9c946995809af261cf24a720a47b; main #134. PLAN committed before fitting. No canonical DB changes, no new imputation. Source-matched D3/D5/forearm triplets from PR140 (133 taxa in direct source table), PR142 AR/WL and reviewed direct overlay mass/acoustic, no canonical digit ratio requirement. Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/digit_geometry_niche_function_v1/run.py. Source and geometry audit files regenerated; retained upstream files suffice to trace provenance.

## Primary joint models
Entire eligible capture and acoustic DB screened. Fruit capture center 113 panel-species rows, 24 forests, 14 species; repeated GEDI 64 rows, 13 forests, 11 species; rank retention 461 forest-pair × dyad transitions, 20 forests, 12 species, 53 dyads. Aerial acoustic center 25 rows, 8 forests, 12 species; repeated GEDI 10 rows, 5 forests, 4 species, below gate; rank no eligible forest-pair strata after pruning. Pooled capture center 144 rows,25 species; repeat 74,15 species; rank 464 transitions,56 dyads (not independent replication). 
Digit lengths expressed in log(1.1) units relative to same-source forearm, FA direct log(1.1), mass/AR/WL/peak/band frozen log SD. Conditional center and plasticity use respectively panel×guild×family FE and additional species FE, equal forest weights. Rank retention uses forest-pair×guild×family FE and equal dyad weights; absolute trait differences. Upper share center is not absolute altitude; plasticity change in share per frozen SD upper30 (30–35 m PAVD), relative to other species in panel. Approximate max deletion SE (forest/species, also dyad rank); rank LPM and share model unconstrained. 
| Fruit capture | D3 beta [95% interval] | D5 beta [95% interval] | D3-D5 [95% interval] |
|---|---|---|---|
| Center | +.735 [-.241,1.710] | -.292 [-1.836,1.251] | +1.027 [-.456,2.510] |
| Rank retention | +.229 [-.914,1.373] | +.003 [-.931,.937] | +.227 [-.834,1.288] |
| Plasticity (upper30) | +.097 [-1.674,1.868] | -.193 [-6.974,6.589] | +.290 [-5.959,6.538] |
| Aerial acoustic center | +.236 [-4.180,4.652] | -.277 [-5.050,4.497] | +.513 [-8.536,9.562] |
All primary digit Holm p=1 (12 slots incl unavailable). No primary interval excludes zero. D3 center positive in every single forest (.684–.780) and species (.474–1.111) omission. D5 negative across forests but changes sign with species omissions (-.503 to +.233). Direct D3-D5 center contrast remains positive in all omissions, but not statistically established. Rank D3 sign changes with forest deletion and n20/matched GEDI; D5 near zero not equivalence. Peak-frequency distance rank coefficient -.437 [-1.486,.613], all deletion directions remain negative, consistent with PR145 but not independent. No evidence for either digit explaining canopy response; upper20, near20, lower, pgap/adjusted lower effects broad and sometimes opposite signs. Full auditory plasticity model also unstable after adding FA and both digits.

## Digit-specific center and sensitivity
| Center model (fruit) | D3 beta | D5 beta |
|---|---:|---:|
| All joint | .735 | -.292 |
| Full phylo prior REML | .672 [.198,1.146] | -.019 [-.856,.819] |
| Exact recurrent cohort | .771 [-.630,2.172] | .238 [-4.410,4.886] |
| Recurrent phylo | .660 [.090,1.230] | .099 [-1.477,1.676] |
| Same cohort omit AR/WL | .740 | -.643 |
| Only mass size control (retain relative lengths) | .644 | -.766 |
| Only FA size control | .686 | -.363 |
| No BDFFP | .717 | -.417 |
| n>=20 | .782 | .300 |
| Castillo-matched direct / Castillo only (13 spp) | 1.111 | .233 |
| Castillo component n>=3 (10 spp) | .790 | 1.170 |
Full phylo D3 raw p=.009, recurrent phylo p=.027, Castillo center p=.042 (unadjusted sensitivities, not independent). Full phylo D3-D5 = .691 [-.055,1.437]; not direct superiority. Phylo uses unweighted prior panel Helmert contrasts (same PR143), full tree species iid/shared history covariance, variance ratios fixed in deletion fits. For linear contrasts conservative sum of absolute marginal model SEs combined with deletion SE. Plasticity phylo D3 .262 [-1.592,2.116], D5 -.270 [-6.691,6.151]. Signed ratio/extent rotation: ratio .513 [-.228,1.255], extent .443 [-1.671,2.557]; ratio interpreted at fixed mean log relative digit extent, not same as previous canonical frozen ratio SD; absolute rank predictor distances cannot be rotated equivalently.
Source-restricted identical coefficients for matched direct and Castillo (not independent remeasurement of observed species); same-study Crane AR/WL only 9 spp center, 6 plasticity, 7 rank below gate. Native effort-known center 6 spp, repeat 3, unrestricted 9 and 6, insufficient; no claim of actual multilayer height. 

## Conditional information and redundancy
| Partial R2 | All center | Same 64-row center | Same 64-row plasticity | All rank |
|---|---:|---:|---:|---:|
| D3 | .404 | .420 | .013 | .014 |
| D5 | .013 | .003 | .003 | .000 |
| D3+D5 | .406 | .457 | .021 | .017 |
| AR+WL | .065 | .079 | .024 | .046 |
| Acoustic | .043 | .054 | .040 | .130 |
FE residual denominators differ, block df differ; descriptive not inference of functional superiority. Full weighted center VIF D3=2.43, D5=21.53, FA=123.63, mass=84.54, WL=14.64; repeated D3=2.07, D5=43.27, FA=262.3, mass=133.1, WL=16.5. FA/mass/WL and D5 are highly redundant on complete cohort; D3 is considerably less collinear. Cannot interpret lack of D5 significance as absence or conclude D3 causal superiority. Size-only sensitivity demonstrates important conditional dependence; FA and mass are both requested, prespecified primary retained. In full model D3 contributes unique positional information even under this adjustment (exploratory), while independent D5 effect becomes unresolved. Prior PR133 wider Phyllostomidae rank finding and ratio main-effect associations address other samples/endpoints. Here full joint fruit capture center result is most specifically compatible with D3 association; rank and environment plasticity hypotheses unresolved. No experimental evidence of aerodynamic forces, competition, observation-corrected niche, or trait-mediated causation.
