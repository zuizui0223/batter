# FG6 independent scoring and interpretation review

**PASS. The saved predictions reproduce all five arms, both scoring rules, every fixed contrast, and every reported consistency flag.** The primary expanded-seven understory comparison passes the fixed descriptive consistency rule. The canopy comparison and the between-guild direction comparison do not pass. A primary understory pass is already present in the Munster-only six-species arm.

This review reconstructs losses directly from the prediction and finite-eta CSVs using Python's standard library. It never imports the main scorer or either fitting helper, and performs no model fitting. The reported result JSON was opened only after independent scoring, decomposition and cache-prediction checks. All numbers below come from the independent reconstruction.

## 1. Verification receipt

| Check | Result |
|---|---:|
| New-arm prediction rows | 1,007 |
| Logical model evaluations | 1,463 |
| New fits / FG5 reuse / FG6 reuse | 1,067 / 342 / 54 |
| Maximum difference in species-fold losses | 2.22e-16 |
| Maximum difference in all MSE/CE aggregates and contrasts | 3.33e-16 |
| Maximum difference from original FG5 summaries | 2.22e-16 |
| Cache-source saved probabilities and eta | Exact equality |
| D common-six predictions | Exact old-six subset of D full |
| All within- and between-guild flags | Match |
| Numerical diagnostics | All fixed certificates pass |

Each prediction is bounded and agrees with the sigmoid of its saved finite eta. Cross-entropy uses the stable finite-eta expression. Species-fold losses first average held areas; guild-fold losses then average species equally; frame summaries average folds equally. This preserves the three-canopy versus four-understory species design. The D common-six arm does not rebuild resources or fit models.

The numerical audit checks saved certificates, rather than independently refitting coefficients. All 1,463 reference-optimizer entries report success=False, status=2; passing gradient/objective/coefficient/prediction tolerances must not be described as all BFGS success flags being True. Maxima are retained in independent_scoring_review.json.

## 2. Primary comparison across the five fixed arms

Gain is MSE(opposing-food model) minus MSE(own-food model), so positive values favor own food. Percentages divide the aggregate absolute gain by aggregate opposing-model MSE; they are not means of species percentages. Positive-fold counts use the aggregate guild gain within each fold.

| Arm | Core canopy | Core understory | Broad canopy | Broad understory |
|---|---:|---:|---:|---:|
| A: FG5 baseline six | −8.274%; 1/5 | +11.981%; 5/5 | +10.328%; 4/6 | +6.909%; 3/6 |
| B: Munster six | −8.306%; 1/5 | +15.184%; 5/5 | +13.529%; 3/6 | +10.326%; 4/6 |
| C: updated six | −8.334%; 1/5 | +14.997%; 5/5 | +13.380%; 3/6 | +10.212%; 4/6 |
| D: common six | −13.539%; 1/5 | +15.130%; 5/5 | +6.961%; 3/6 | +10.218%; 4/6 |
| D: full seven | −13.539%; 1/5 | +13.748%; 5/5 | +6.961%; 3/6 | +12.053%; 4/6 |

The rule requires a positive mean, at least two thirds positive folds, and every leave-one-fold mean positive in both geography frames. Understory fails in A because broad has only three positive folds, then passes in B, C, D common six and D full. Canopy fails in every arm. The primary D understory absolute gains are 0.0107165571 in core and 0.0075218261 in broad; the minimum leave-one-fold gains remain 0.0051058031 and 0.0051139632, respectively.

The separately fixed between-guild direction rule fails in every arm. In D full, the canopy-minus-understory gain is −0.0173654749 in core and −0.0013142785 in broad. Broad has four of six folds favoring understory, but its leave-one-fold maximum is +0.0055579564, reversing the expected direction. This prevents a consistent between-guild conclusion even though the full-data means favor understory in both frames.

## 3. What changes the primary contrast

All entries below are absolute MSE-gain changes. The four components telescope exactly to D full minus A; they are a decomposition of analysis changes, not causal mediation effects.

| Frame / guild | Munster study: B−A | Authored-name reassessment: C−B | Resource pools: D common6−C | Species composition: D full−D common6 | Total |
|---|---:|---:|---:|---:|---:|
| Core canopy | −0.0000415330 | −0.0000052992 | −0.0023546732 | 0 | −0.0024015054 |
| Core understory | +0.0032995270 | −0.0001721958 | +0.0001077139 | −0.0030932925 | +0.0001417526 |
| Broad canopy | +0.0028936375 | −0.0001982545 | −0.0066097615 | 0 | −0.0039143785 |
| Broad understory | +0.0024919936 | −0.0000822231 | −0.0000086181 | +0.0006938285 | +0.0030949809 |

The understory pass is first present after the new-study update in B. The authored-name reassessment in C slightly reduces the gain in both frames. Adding Sturnira tildae to the scored roster decreases the core guild gain and increases the broad guild gain. Its addition is therefore not the step that first creates the consistency pass.

A larger own-versus-opposing gain is not equivalent to uniformly better own-food predictions. For the understory A-to-B transition, own-model MSE improves by only 0.0001818239 in core and worsens by 0.0004397416 in broad; opposing-model MSE worsens by 0.0031177030 and 0.0029317352. The gain increase is chiefly a change in the comparator's loss. The underlying own and opposing losses are preserved in independent_underlying_mse_changes.csv.

The canopy resource-pool change is also mostly a comparator effect: from C to D common six, opposing-model MSE improves by 0.0024171206 in core and 0.0066120728 in broad, whereas own-model MSE improves by only 0.0000624474 and 0.0000023113. The seven-species pools therefore reduce the canopy own-versus-opposing contrast even though canopy composition is unchanged.

## 4. Species contributions in the primary expanded-seven arm

Percentages in this table use each species' own comparator loss. They are diagnostics and are not the weights used in the guild percentage.

| Species | Guild | Core relative gain | Positive folds | Broad relative gain | Positive folds |
|---|---|---:|---:|---:|---:|
| Artibeus obscurus | Canopy | −20.948% | 2/5 | −4.739% | 2/6 |
| Artibeus lituratus | Canopy | −33.444% | 2/5 | +12.923% | 4/6 |
| Chiroderma villosum | Canopy | −0.244% | 2/5 | +5.813% | 2/6 |
| Rhinophylla pumilio | Understory | +24.933% | 4/5 | +18.950% | 4/6 |
| Carollia perspicillata | Understory | +12.678% | 4/5 | +3.846% | 4/6 |
| Carollia brevicauda | Understory | +1.615% | 2/5 | +5.829% | 4/6 |
| Sturnira tildae | Understory | +3.783% | 3/5 | +19.538% | 4/6 |

All four understory species have positive mean primary gains in both frames. Core gains vary strongly by species, and Carollia brevicauda and Sturnira tildae do not individually reach the core two-thirds fold-count threshold. A passing guild average does not mean every species or every held region improves.

## 5. Fixed controls and the secondary scoring rule

The full 240-row contrast ledger, including every arm, both metrics and all six contrasts, is in independent_all_contrasts.csv. The model-level ledger is in independent_model_scores.csv.

| Expanded-seven MSE comparison | Core canopy | Core understory | Broad canopy | Broad understory |
|---|---:|---:|---:|---:|
| Own vs opposing, primary | −13.539%; 1/5 | +13.748%; 5/5 | +6.961%; 3/6 | +12.053%; 4/6 |
| Own vs background | −11.270%; 1/5 | +18.196%; 3/5 | +13.102%; 4/6 | +16.717%; 4/6 |
| Own vs same guild | −11.199%; 1/5 | +2.813%; 4/5 | −4.058%; 3/6 | +2.742%; 2/6 |
| Own conditional on opposing | −15.953%; 1/5 | +13.185%; 4/5 | +10.248%; 4/6 | +11.039%; 3/6 |
| Upper-half term given own | −45.095%; 0/5 | +3.835%; 3/5 | −18.154%; 2/6 | −17.620%; 2/6 |
| Total resource context | −8.393%; 1/5 | +29.070%; 5/5 | +28.886%; 4/6 | +33.606%; 5/6 |

The same-guild comparison gives small positive understory means, but the broad frame has only two positive folds and a negative leave-one-fold minimum. Own conditional on opposing is also positive on average for understory, but broad has only three positive folds. Background comparison has only three core positive folds. These controls do not establish that the own-food term is uniformly distinct from other food predictors. The upper-half term fails to generalize across frames and is strongly negative for broad understory and both canopy frames.

Cross-entropy preserves the primary directional pattern: canopy −4.081% in core and +4.380% in broad; understory +7.165% in core and +4.973% in broad. Understory has four of five and five of six positive CE folds. CE is secondary and does not replace the fixed primary MSE gate or rescue failures of another contrast.

## 6. Scope of the conclusion

The seven species cover five genera, with two canopy genera and three understory genera. Each genus occurs in only one guild, so the guild label remains completely confounded with genus. There is no within-genus canopy-versus-understory comparison. Core and broad share regions and are not independent replications. The bounded area-level mapped response and coarse food-resource predictors support an exploratory macroecological predictive comparison; this review does not produce a causal guild effect or a significance test.

The taxonomic reassessment was fixed before reading the new species' ecological response, but its relevance to the known input-coverage gate had already been observed. It should be described as a documented, source-specific identity-rule review, not as a fully blind decision or a genus-wide label/food transfer.

## Files

- verify_fg6_scores.py: standalone, standard-library-only auditor; requires the explicit results-ready flag.
- independent_scoring_review.json: executable audit receipt and numerical certificate maxima.
- independent_reconstructed_summaries.json: every independently reconstructed metric, contrast, flag and decomposition.
- independent_all_contrasts.csv: all five arms × two frames × two guilds × six contrasts × two metrics.
- independent_model_scores.csv: every model's aggregate MSE and cross-entropy.
- independent_species_primary.csv: primary species-level gains for all arms and frames.
- independent_gain_decomposition.csv: four absolute-gain components and totals.
- independent_underlying_mse_changes.csv: paired own/opposing loss changes underlying each component.

No main-scorer modification or model refit was needed.
