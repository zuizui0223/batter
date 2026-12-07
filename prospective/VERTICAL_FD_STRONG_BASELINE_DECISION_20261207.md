# Strong community references: completed decision (2026-12-07)

Parent 1827b9ff0ee249dc9369a3d4bbf340118581fdfc. Protocol 0f7d9fe34b4a4ab4c6b5859338956d19f5396698, code fdad418f5e3a914e0f9faeacd09c6e31eef71496, workflow 794d646fd63167f876e8154a30abda3a61c06a70. [Successful run 47819293180](https://github.com/zuizui0223/batter/actions/runs/47819293180), job 146629348884, [artifact 16057659637](https://github.com/zuizui0223/batter/actions/runs/47819293180/artifacts/16057659637), registry SHA256 080dba00b53f1888397f424a58bb0355d0237284f0f2cbcf740e6466dc2a816d. Both downloaded source archive digests matched: 16034299794 3d12334fba146fb9ab6cb65d685f2686f0a023acceaca65d3cea65e0b2815a0f and 16057009495 26e2f3a64d9902b9d6d986b32cbe8cbd10015130d8480214d6158d69287bd5ac. Exact raw metric replay max error 0. Simulation formulas checked against original functions on 3 draws per combination. 195 eligible metric-panel-holdout rows; all have >=3 training forests and >=95% defined draws in every scenario. These are not 195 independent forests. All results based on prior held forecasts, no refit or new field data.

## Primary: species-composition total variation (TV)
Forest-equal mean absolute error, smaller better. Training mean/median use only other forests, excluding all five test forests in block. Conditional simulations use the observed total records per species, not observed upper/lower counts to estimate p. Independent binomial or illustrative beta-binomial rho=.05/.15. 4096 draws per model and panel, average metric, not a fitted predictive distribution.

| Model/reference | One held forest (13) | Five jointly held (5) |
|---|---:|---:|
| Raw common allocation (zero TV) | .469803 | .378179 |
| Raw phylogeny | .239380 | .194644 |
| Raw canopy | .220819 | .192599 |
| Training mean TV | .162558 | .203127 |
| Training median TV | .184193 | .211828 |
| Binomial common allocation | .244819 | .168417 |
| Binomial phylogeny | .181867 | .156335 |
| Binomial canopy | .165599 | .154266 |
| Beta-binomial rho .05 common | .199628 | .145817 |
| Beta-binomial rho .05 phylogeny | .162847 | .145031 |
| Beta-binomial rho .05 canopy | .149594 | .144376 |
| Beta-binomial rho .15 common | .150642 | .133268 |
| Beta-binomial rho .15 phylogeny | .136356 | .148743 |
| Beta-binomial rho .15 canopy | .133918 | .144692 |

Raw canopy loses to training mean at 8/13 forests and 3/5 blocked forests. Raw TV observed-predicted Spearman: phylogeny .352 / -.600, canopy .291 / -.600. Binomial canopy .324 / .100, binomial null .049 / .100; beta-binomial .15 canopy .412 / .100, null .412 / .600. Finite-count variation and assumed extra-binomial variation can produce nonzero TV even with identical species probabilities. Binomial canopy improves against binomial null in mean, but barely misses training mean in single-forest holdout; blocked gain is small over binomial null. At rho .15, blocked null is better than both differentiated models. Cannot select rho=.15 because it lowers an inspected score: rho is a sensitivity parameter, not empirical within-species correlation estimate. The model-based raw reduction against zero differentiation survives as a mathematical comparison, not evidence that forest-to-forest variation is well predicted.

## Trait and phylogenetic between-layer Rao fractions
| Metric | Held forests (one / block) | Training mean (one / block) | Raw canopy | Binomial null | Binomial canopy |
|---|---|---|---|---|---|
| Phylogeny | 13 / 5 | .032503 / .049684 | .032631 / .053106 | .044551 / .052109 | .030130 / .049181 |
| Wing | 7 / 3 | .087059 / .112649 | .073922 / .033663 | .077986 / .010307 | .071376 / .038071 |
| Acoustic | 8 / 3 | .033619 / .024340 | .032916 / .031720 | .041882 / .031558 | .028862 / .028167 |
| Diet | 10 / 4 | .054698 / .065078 | .047266 / .062244 | .052527 / .061548 | .041657 / .059653 |
| Joint AR/PF | 11 / 4 | .058504 / .075930 | .050640 / .026621 | .066795 / .019364 | .045590 / .024437 |

Primary phylogenetic raw canopy fails to beat training mean in either scheme; binomial canopy is only slightly lower in both, wins 7/13 and 3/5 against mean; under rho=.15 blocked null .043637 beats canopy .045391. Several trait single-forest reductions remain descriptive, but small trait-block support (3–4 forests) and null winning wing/joint ARPF preclude broad transfer. Binomial canopy rank correlation of the wing fraction is zero in single-forest and -1 for three block forests; the raw prediction is not a reliable FD hotspot ordering. Training median sometimes stronger (single acoustic .025834; block .013651). All mean and median sensitivity rows preserved in summary.csv, not optimized. Plant contrast and upper mass remain separate, not used to rescue a failed FD benchmark.

## Decision and manuscript integration
STRONG_BASELINE_LIMITED / FINITE_RECORD_SENSITIVITY / NO_VALIDATED_VERTICAL_FD_GEOGRAPHY. Preserve the evidence for phylogenetic conservation of conditional stratum allocation and modeled geographical robustness of some fractional FD patterns. Replace any strong claim of forest-level FD prediction from the previous zero-null result with the two-reference interpretation: the model recovers differentiated allocation but does not robustly predict how strongly separate forests differ. No contradiction with positive species-level phylogenetic allocation or the distinct range/food-geography results. This is an important ecological distinction between allocation identities and community-level aggregate magnitude. Record-count-conditional simulations do not identify true detection or latent flight use; n is observed, so this is not a deployable unsurveyed-forest forecast. No recalibrated global SDM, no selection of rho/threshold, no further same-fold tuning. Keep conditional atlas; for macro paper emphasize regional species composition and resource geography, phylogenetic allocation and context/scale limitations. Independently replicated species-by-height-by-effort data with co-located structure remain needed for validated vertical FD geography. Prior reader failure in run 47816343337 was corrected (literal "null" retained); new run succeeded with no modeling changes.
