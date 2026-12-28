# Individual trait differences and canopy-conditioned niche spacing
2026-12-28. PR136 continuation; #134 on main, #135/136 remain draft. Canonical capture/acoustic DB and PR132 18 eligible GEDI landscapes. Frozen PR135 trait scores/direct trait data; no imputation or additions to canonical DB.

## Design and relation to prior results
Recurrent co-observed same-guild, same-family dyads with pair and panel×guild×family fixed effects; equal forest weighting. Absolute difference in each of the three frozen standardized log traits and log-mass difference × upper30 (30–35 m PAVD per frozen landscape SD) jointly. Pair FE account for constant species identity and phylogenetic history; no separate residual phylogenetic model or observation/detection correction. Sampling unit is observed effort-adjusted upper-layer share where available, not height in meters. Primary focal groups fruit capture, aerial acoustic; six planned Holm contrasts. Primary magnitude model reproduces the prior PR131 fruit-pair result exactly on the same cohort. This is a replay and extended decomposition, not independent replication or new positive primary test.

## Primary absolute niche gap outcome
Fruit capture, 150 pair-panel rows, 12 forests, 13 species, 47 dyads. Aerial acoustic, only 3 forests/3 species/3 dyads after recurrent/panel gating -> no estimate. Other guilds also below gate. Pooled capture is mostly fruit (50 dyads/16 species/12 forests), not independent.
| Trait gap × upper30 | Beta [approx. 95% interval] | raw p | partial R2 after other traits and mass |
|---|---|---|---|
| Digit III/V | +.264 [-.412,.940] | .408 | .03326 |
| Peak frequency | +.049 [-.242,.341] | .716 | .00930 |
| Search bandwidth | +.010 [-.640,.661] | .973 | .00017 |
| Body mass | +.015 [-.174,.205] | .861 | .00397 |

All three estimable primary Holm p=1; other three unestimable. Digit III/V coefficient is positive in every forest (.180–.376), endpoint species (.154–.501), dyad (.159–.359) deletion. This does not establish a nonzero effect. Neither equal-unit coefficient difference digit minus peak +.215 [-.444,.874], nor digit minus band +.254 [-.929,1.436] excludes zero. Partial R2 is fraction of residual loss of model excluding that term, not percent of total biological variation; all four interactions jointly account for 3.70% of weighted variation remaining after pair and panel FE. Weighted within-FE VIF 1.21, 1.40, 1.17, 1.11; normalized design condition 1.85. Substantial uncertainty is not solely caused by severe collinearity of these absolute pair gaps. Matched one-trait-plus-mass digit +.205 [-.663,1.073], not independent of other traits; full and drop-model tables retain actual matched samples.

## Sensitivities of digit gap association
| Support/model (absolute gaps) | Digit beta [interval] |
|---|---|
| Primary | +.264 [-.412,.940] |
| n>=20 | +.097 [-1.235,1.430] |
| Exclude BDFFP | +.180 [-.680,1.040] |
| 20–30 m, 5 km | +.232 [-.351,.814] |
| 20–30 m, 2 km | +.239 [-.320,.799] |
| Upper30 plus lower-layer interactions | +.256 [-.860,1.373] |
| Pgap | -.337 [-.995,.320] |
| Trough | +.199 [-1.672,2.070] |
| Shared documented food (39 dyads/12 species/12 forests) | +.245 [-.383,.874] |

Direction stable across most support choices but n>=20 is unstable under endpoint/pair deletion and estimates imprecise. Shared exact documented food names do not imply identical local foods or competition. Same genus only 6 forests/7 species/4 recurrent dyads -> gate failed. Native known/equal-effort fruit capture only 2 forests/3 species/3 dyads, all native incl unknown effort 6 forests/7 species/14 dyads; no independent width fit. No binary width inference.

## Direction vs absolute trait differences
On the same complete cohort oriented high minus low PC1, signed trait contrasts in the absolute-gap model: digit +.319 [-.062,.699], peak -.090 [-.334,.153], band -.080 [-.527,.367]. These are exact rotations of PC1–3 joint coefficients from PR136 (max numerical error 2.5e-16); not new independent evidence. When lower PAVD terms are included: upper30 digit +.359 [-.123,.841], peak -.072 [-.250,.106], band -.148 [-.440,.145]. Thus the unadjusted positive lower-adjusted PC1 result in PR136 cannot be attributed uniquely to one trait. Signed-gap outcome components also inconclusive (upper30 digit +.156, peak -.107, band -.001, all intervals straddle zero).

Post-fit diagnostic (exploratory): absolute-gap model weighted within-FE R2 is 3.70% using absolute trait contrasts, 16.07% using PC1-oriented signed raw contrasts with the same 4 interaction terms, same 150 records. With lower-layer interactions (8 terms) 14.65% vs 29.27%. Non-nested descriptive fit comparison, not validation or evidence of causal synergy; signed orientation encodes the joint phenotype direction and is not a pure magnitude contrast. R2 increases with extra degrees of freedom; do not directly compare upper-only and lower-adjusted as causal evidence.

Post-fit delete-cluster ranking of unique partial R2: digit ratio top of the three traits in 11/12 forest deletions, 11/13 endpoint deletions, 47/47 dyad deletions. This is a descriptive stability check, not a p-value or independent replication. No dominance inferred from p-value differences.

## Conclusion
Digit III/V difference is the leading individual candidate for trait-mediated absolute spacing change among fruit bats in dense canopy, but explaining a small unique fraction of residual variation and no confirmed independent effect or superiority. Peak and bandwidth absolute differences contribute little in this endpoint and cohort, not evidence of absence of acoustic effect in center, detection, or other guilds. Joint directional phenotype configuration fits the same observed spacing better descriptively than simple magnitude differences, suggesting how traits are combined could matter; this does not establish causal interaction or synergy. Need additional repeated-stratum effort and detection-aware data to determine ecological effect. No forecast, competition or causal trait effect demonstrated.

## Reproduction
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/component_gap_gedi_v1/run.py; then python diagnostic.py (post-fit rank / matched R2 diagnostic). Full coverage, effects, nested models, collinearity, exact rotation, and cluster deletion diagnostics retained. Fixed diagnostic metadata complete-deletions flags after original run and replayed; primary estimates unchanged. Pair CSV compressed in repository. No canonical modifications.
