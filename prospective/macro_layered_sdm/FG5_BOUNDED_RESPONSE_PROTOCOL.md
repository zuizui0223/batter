# FG5 — Bounded-response validation of the fruit-guild macro comparison

2026-12-06 JST. Continuation of completed FG4. This specification is frozen before computing any FG5 bounded-model or clipped-prediction result. FG4 responses and scores are already known. FG5 is a post hoc, exploratory model-sensitivity analysis on the same data, not a new independent sample or confirmatory preregistration. Preserve every FG4 file and result.

## 1. Question and immutable inputs

Does the understory guild's own-food predictive advantage over the opposing guild survive a model whose fitted responses remain in[0,1]? Distinguish model sensitivity from the mechanical penalty due to unbounded predictions. Evaluate the canopy guild and the between-guild predictive-gain difference separately; a within-understory advantage does not establish a between-guild effect.

Reuse successful FG4 artifact15986380815, run47646163161, commit6a1c85574c561a190f30b4a1d86a79e9eee9df40. ZIP bytes76,479; SHA256 `e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a`. Read its saved area predictors, species-area mapped fractions, external-food sets, support metadata, predictions and losses. Do not re-fit any FG4 model or reopen the B54 packed outcome cache.

Use the original B58F native-area table from artifact15970516029 SHA256 `467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e`, plus only Piper-aduncum ID2559296's native rows from the existing FG3 candidate extraction, fileSHA256 `34c5d540ca85a3ab10ae34ec35f7cc5c2d311ba40e1739d8a1188f5cde76adfa`. Reconstruct predictor values from FG4's exact per-fold accepted-plant sets. All prior full-reference exclusions, five source-scoped author repairs and thirteen bat-concept holds are inherited through these immutable sets.

Freeze the six operational taxon units:

- Canopy: Artibeus obscurus, Artibeus lituratus, Chiroderma villosum.
- Understory: Rhinophylla pumilio, Carollia perspicillata, Carollia brevicauda.

Freeze coreWGSRPD79–84:25areas/1,094parentcells, five held groups79,80,82,83,84 and24evaluatedareas. Freeze broad79–85:30areas/1,153parentcells, six held groups adding85 and29evaluatedareas. Group81 remains training-only. There are66species-fold combinations and318held species-area predictions per model. The complete design includes1,830species-fold-area rows:1,512train and318held. Retain all rows and all species; no outcome-dependent eligibility changes. The additional NeoFrugivory/Munster intake remains unused.

The response remains the fraction of inherited parent cells covered by the bat's mapped range. Use fractions directly, including0and1. Do not treat parent-cell counts as binomial trials or weights. Every area has equal weight within a species-fold; species have equal weights within a guild; folds have equal weights within a geographic frame.

## 2. Frozen arms and models

### Primary bounded fit: penalized fractional logit

For each species, fold and model, minimize

`mean(logaddexp(0, eta) - y * eta) + (0.05 / 2) * sum(beta_slopes ** 2)`,

where `eta = intercept + standardized_training_predictors @ beta_slopes`, and prediction=`expit(eta)`. Do not transform endpoint responses, clip logistic predictions, weight by parent counts, tune the penalty or select predictors by held scores. Standardize on training means/SDs only and drop only columns with trainSD<=1e-12. The intercept is not penalized. Require0<mean(training_y)<1; otherwise stop that analysis explicitly rather than dropping a fold or choosing a fallback model.

The0.05 penalty is fixed for reproducibility. Equal numerical penalties do not imply equal effective shrinkage under squared-error and logistic losses. This fit tests sensitivity to the link, loss and their interaction with regularization. It does not isolate a pure boundary effect.

Reuse all seven fixed FG4 models and their exact predictors:

1. CF13.
2. CF13 + background.
3. CF13 + background + own food.
4. CF13 + background + opposing-guild food mean.
5. CF13 + background + other same-guild species' food mean.
6. CF13 + background + own + opposing.
7. CF13 + background + own + relative-upper-half foliage.

CF13 is bio1,bio4,bio5,bio6,bio12,bio15,within_entropy,between_js,horizontal_entropy,RH98,npp,x,y. Food fractions, species-equal comparator means and unique-taxon background union are exactly those of FG4, computed from the same excluded-reference food set for both training and held areas. Do not add the four alternative height thresholds investigated earlier.

### Diagnostic: interval projection of saved FG4 predictions

Without any fitting, apply `clip(saved_FG4_prediction, 0, 1)` identically to all seven saved prediction columns. Call this the FG5 clipped-ridge diagnostic; do not replace FG4's saved predictions or conclusions. For a response in[0,1], projection cannot increase an individual squared error. Therefore absolute improvement from clipping is guaranteed and is not biological evidence. The useful quantity is how the own-minus-comparator ordering changes.

Retain the saved, unchanged raw-ridge arm for reference. For each model calculate the MSE removed by projection and verify

`gain_clipped = gain_raw - (removed_MSE_opposing - removed_MSE_own)`.

This diagnostic is MSE-only. Do not manufacture finite cross-entropy for projected endpoint predictions using an arbitrary epsilon. Raw ridge predictions also receive no cross-entropy score.

## 3. Scores, contrasts and declared interpretation

Primary evaluation is the same held-area MSE for every arm. Secondary evaluation is fractional cross-entropy **within the fractional-logit arm only**, calculated stably from saved finite eta as `logaddexp(0,eta)-y*eta`. Fractional-logit held cross-entropy can compare own/opposing and the other fixed predictor sets; do not compare it to the invalid raw-ridge probability score.

For each guild, compute the primary gain `MSE(CF_BG_OPP)-MSE(CF_BG_OWN)`, its fraction of comparatorMSE, all fold gains, the number of positive folds, and the range of mean gains after omitting each fold. Do not average individual-species percentage gains. Recompute the same secondary contrasts as FG4: own-versus-background; own-versus-same; own conditional on opposing/background; upper-half foliage conditional on own/background; and total CF-to-own increment as context only. Save all318held predictions,66species-fold losses and462fit diagnostics for the fractional-logit arm. Save projected predictions and their losses separately.

Before new scoring, define a descriptive consistency flag for a guild and arm: mean primaryMSE gain>0, at least two-thirds of folds with positive gain, and every leave-one-fold mean>0, **in both core and broad frames**. For five folds this requires at least four positive folds; for six, at least four. Call the understory signal robust to these bounded treatments only if both the fractional-logit arm and clipped-ridge diagnostic meet that flag. This flag is not a significance test or a calibrated error rate. Report each component and all negative results even when the overall flag fails.

For the between-guild contrast retain `canopy_gain-understory_gain`. The directional question motivated by known FG4 is whether understory has the larger gain. Report a descriptive direction-consistency flag only if the difference is negative, at least two-thirds of folds are negative, and every leave-one-fold mean is negative in both frames. Do not infer this flag from the within-understory result and do not switch direction after scoring. Cross-entropy and foliage results remain secondary and cannot rescue a failed primary MSE comparison.

## 4. Numerical and provenance checks

Record protocol commit/hash, executed code hash, all input/output hashes, package versions and successful CI run. Validate archive SHA256 and CRC before reading. Compare reconstructed held food predictors to FG4 saved values (absolute tolerance1e-12), replay all old MSE summaries from saved predictions without refitting, and compare the full1,830-row design with an independently constructed matrix. Existing support thresholds and cohort must remain identical.

Use stable expit/logaddexp, analytic gradient and Hessian. The primary optimizer is damped Newton with a decreasing-objective backtracking search. Target gradient-infinity-norm<=1e-10; stop and report any unresolved nonconvergence. Independently verify the same penalized objective with a second optimizer (SciPy trust-exact or BFGS, fixed in code before fits). Require reference gradient<=1e-8, objective difference<=1e-10 and held prediction difference<=1e-6. Record termination status, iterations, actual gradients and disagreements; do not silently accept a failed numerical check or substitute a better-scoring fit. These are numerical checks of the same objective, not alternative ecological models.

Check finite eta and probabilities in[0,1], exact species-area keys, no train/held overlap, no new resources, no missing fit and no selective deletion. Re-read saved predictions and independently reconstruct every species-fold and guild-fold score. Verify projection's rowwise squared-error inequality and the gain-removal identity. An independent reviewer should reconstruct scoring from the deliverables without importing the main fitting code.

## 5. Scope and methodological source

The fractional-response conditional-mean approach permits0and1 without an invented binomial trial count: Papke & Wooldridge1996, Journal of Applied Econometrics11:619–632; working-paper source https://www.nber.org/papers/t0147. The fixed penalization and small spatial sample here do not inherit that paper's unpenalized asymptotic inference claims. Stable optimization is documented at https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html.

Six species, four genera, genus–guild confounding, historical operational name concepts, geographic overlap between core and broad frames, and checklist/range-map proxies remain limitations. Bounding predictions does not measure local fruit supply, feeding heights, abundance, detection or a causal guild effect. No naive species/area p-values, guild-label permutations, new food-source additions or penalty search are part of FG5.
