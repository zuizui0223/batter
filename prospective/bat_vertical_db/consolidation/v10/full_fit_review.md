# BatVerticalDB v10: review of the completed full-data fits

Date: 2026-12-14 JST. Scope: **full-data posterior description and numerical checks only**. At this review, all five full fits passed their frozen diagnostic gates. No complete held-out comparison had yet been released by the scorer. The continuing CV work must be reported separately.

## Main finding

Across M2, M3, and M4, the conditional association is consistent: **a larger third-digit/forearm ratio and a smaller fifth-digit/forearm ratio correspond to a larger recorded upper-stratum capture proportion**, after the specified effort offset, other trait terms, and hierarchical species/landscape structure. The current full fit does not establish a direction for the coarse forest-centroid main effect or the prespecified digit-by-centroid interaction.

This is an association of relative digit geometry with the recorded capture response. It is not yet evidence of successful prediction in another forest, a causal flight mechanism, or detection-corrected height use.

## 1. Completed numerical result

All models used the same 99 paired observations, 29 archive taxon keys, and 9 landscapes. M0–M3 passed on their first attempts. M4's first attempt had eight divergences and was not accepted. Its one prespecified repair, using the unchanged model and priors with longer sampling and target acceptance 0.99, passed with zero divergences.

Final M4 diagnostics: maximum parameter Rhat 1.00194; minimum bulk ESS 1,262; minimum tail ESS 1,683; minimum chainwise BFMI 0.778; no maximum-treedepth events. M4 retained 8,000 draws across four chains; the other models retained 4,000. The different sample counts reflect the frozen accuracy repair, not different statistical models or a selection of favorable draws.

All five posterior NPZ hashes were independently recalculated and matched their fit receipts. All receipts identify source-code SHA-256 `8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71` and contract SHA-256 `ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567`. The fitting implementation was frozen at [commit 1b42f45b1b9b3abb39adfa1f899a22f2350eeff8](https://github.com/zuizui0223/batter/commit/1b42f45b1b9b3abb39adfa1f899a22f2350eeff8).

## 2. Full-model coefficients

Values below are posterior medians and 95% equal-tailed credible intervals on the conditional log-odds scale. Trait predictors were standardized over unique taxa and the forest predictor over unique landscapes. The M4 main effects are conditional on the other standardized predictors, including the interaction.

| M4 term | Median | 95% credible interval | Interpretation within this fit |
|---|---:|---:|---|
| log(forearm length) | −0.010 | −0.508 to 0.471 | Direction not established |
| log(third digit / forearm) | 0.975 | 0.214 to 1.692 | Positive conditional association |
| log(fifth digit / forearm) | −1.194 | −2.086 to −0.242 | Negative conditional association |
| log(aspect ratio) | 0.137 | −0.602 to 0.916 | Direction not established |
| log(peak frequency) | −0.452 | −0.975 to 0.091 | Predominantly negative posterior, but interval spans zero |
| GEDI foliage centroid | 0.056 | −0.392 to 0.599 | Direction not established |
| log(fifth digit / forearm) × centroid | −0.088 | −0.389 to 0.219 | Moderation not established |

The digit association is similar without forest terms: M2 gives 0.954 [0.226, 1.682] for the third-digit ratio and −1.225 [−2.106, −0.323] for the fifth-digit ratio. M4 assigns posterior probability 0.98675 to the joint region in which the third-digit coefficient is positive and the fifth-digit coefficient is negative. This is a full-fit posterior summary under the specified priors, not a replication probability or a frequentist p-value.

### Data updating and correlated predictors

The digit slopes are not simply unchanged copies of their zero-centered Normal(0,1) priors. In M4 their posterior standard deviations are 0.378 and 0.462, respectively, and their posterior location has shifted. The centroid and interaction are also more concentrated than their priors: posterior SD 0.243 versus prior SD 1 for the centroid, and 0.156 versus prior SD 0.5 for the interaction. Their unresolved directions therefore do not mean that the priors remained untouched. A changed-prior sensitivity has not yet been run, so prior robustness must not be claimed.

The unique-taxon predictors are correlated: fifth-digit/forearm ratio versus aspect ratio has r = −0.804; fifth-digit/forearm versus peak frequency has r = 0.705; aspect ratio versus peak frequency has r = −0.707. M4's third- and fifth-digit coefficients have posterior correlation −0.531. Interpret the result as a conditional relative-digit pattern within a correlated trait block. It does not isolate separate anatomical causes or establish that aspect ratio and call frequency are biologically irrelevant.

M4's phylogenetic and IID species-scale parameters remain negatively correlated (r = −0.405). Their decomposition is uncertain. A reduction in a variance-component median between models must not be converted into a claimed percentage of phylogenetic variation explained by traits.

## 3. What the posterior predictive checks establish

The scorer conditions on the observed paired totals and reuses all outcomes through the full-fit posterior. Its checks are in-sample checks of the modeled count distribution.

| Coarse summary across 99 paired observations | Observed | M4 predictive expectation | M4 replicated 95% interval |
|---|---:|---:|---:|
| Mean recorded upper fraction, equal weight per pair | 0.3379 | 0.3295 | 0.2808 to 0.3800 |
| Pairs with zero upper records | 19 | 20.02 | 13 to 28 |
| Pairs with all records in the upper stratum | 4 | 3.70 | 1 to 8 |

These coarse features are compatible with M4's replicated counts. They are also reproduced by the simpler models, including M0, so they do not establish M4's comparative advantage. The nominal 90% M4 count intervals contain 98 of 99 observed upper counts. This is in-sample coverage with discrete count intervals and posterior conditioning; it is not 99% prediction accuracy or a held-out calibration result.

Finer source/panel residual structure, out-of-landscape scores, and the declared sensitivity rosters remain necessary before a transfer or robustness claim. The beta-binomial dispersion term does not identify individual recapture dependence or stratum-specific detection bias.

## 4. Suggested Japanese result text

**同じ99組の上下層データで5モデルの推定が完了し、翼指の相対長と上層捕獲割合の対応が得られた。** 他の形質・系統構造・森林間の差を同時に扱ったM4では、第三指／前腕長の比は正、第五指／前腕長の比は負の関連を示した。これらの符号と大きさは、森林情報を加える前のM2でもほぼ同じだった。

一方、GEDIの葉群重心と、第五指比との交互作用については、今回の全データ推定から方向を明確にできなかった。これは「森林構造が影響しない」という結論ではなく、今回選んだ粗い森林指標とこの観測セットでは、その追加的な対応をまだ示せていないという結果である。

現段階で示されたのは、**翼指の相対長の組合せと、観測された鉛直的な捕獲割合の対応**である。森林を丸ごと学習から外した予測比較は継続中であり、別の森林・未学習の分類群にも使える関係かどうかは、その結果を待って判断する。個体数・真の空間利用・飛行機構の因果効果としては扱わない。

## 5. Source outputs and next interpretation gate

This review used the finalized `full_M0_all99.json` through `full_M4_all99.json` receipts and their verified posterior archives, plus `parameter_summary.csv`, `posterior_predictive_checks.json`, and `summary.json` in the v10 result bundle. Predictor correlations were independently calculated from the 29 unique keys in the frozen `capture_gedi_core_n5.csv`.

Release a predictive comparison only when the scorer marks the relevant entire CV mode complete. Compare M0–M4 on identical scored observations and frozen supported folds; do not use partial success-only folds to rank models. The landscape, strict-species, and strict-genus modes have different supported targets, so their aggregate score levels must not be compared as though the denominators were identical. All remain retrospective evaluations of previously exposed observations.
