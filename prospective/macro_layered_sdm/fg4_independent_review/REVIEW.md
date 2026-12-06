# Independent FG4 protocol and result review

## Verdict

**PASS: no material implementation discrepancy found.** The reviewer did not modify the model code. Initial protocol/code/source review was performed before reading FG4 outcomes. After the parent authorized result review, all headline quantities were rebuilt from `held_predictions.csv` before opening `result.json`.

Reviewed protocol commit: `697a41a0d121c49564acd9cb9ff2a9e49bd9d5b1`.

- Model code SHA256: `0cee121e5fe2a531452ccc96f379178ab508625540bc084aa0c858f60164920d`.
- Protocol SHA256: `a8ef25d33db969320fa88eadc59631297e1ea76237d0272725c80b59d2dca425`.
- Saved prediction SHA256: `73cf99c824b2f3051f58a7fcd5b52792ea824037e13e8f18e8be5e7856859026`.

## Protocol implementation

The source gate precedes response parsing. The fixed six-species cohort, full source-site geographic exclusions, two classification-reference exclusions, thirteen scoped Carollia holds and five source-authored Piper repairs implement the frozen protocol. NeoFrugivory and Munster are not included.

Each fold creates one external plant set per bat and uses it for every training and held area. Own fractions use unique accepted plant taxa; opposing and same-guild comparators equally average the correct species, with the focal species excluded from its same-guild comparator. Background uses the unique union of all six food sets. No held responses enter those predictors.

Ridge scaling uses training means and SDs only. The intercept is unpenalized, lambda is 0.05 in mean-MSE units, and only train-constant predictors are removed. The model does not clip predictions. Losses are equally averaged over held areas, then species, then folds. Relative gains divide the aggregated gain by aggregated comparator MSE.

The run manifest's original indirect input-hash coverage was noted to the parent. The parent will supply a separate execution receipt with code hash, code commit and input pins, keeping the fitted model frozen.

## Independent numerical reconstruction

| Frame | Guild | Own MSE | Opposing MSE | Opposing minus own | Relative gain | Positive folds |
|---|---|---:|---:|---:|---:|---:|
| Core, primary | Canopy | 0.1025930445 | 0.1091086499 | 0.0065156054 | 5.9717% | 2/5 |
| Core, primary | Understory | 0.1330652734 | 0.1853982781 | 0.0523330047 | 28.2273% | 5/5 |
| Broad, sensitivity | Canopy | 0.1756424691 | 0.1799358791 | 0.0042934100 | 2.3861% | 2/6 |
| Broad, sensitivity | Understory | 0.0957919322 | 0.1044871934 | 0.0086952612 | 8.3218% | 5/6 |

For the core frame, canopy-minus-understory gain is **-0.0458173993**, negative in all five paired folds. Core canopy gain after omitting one fold ranges from **-0.0033518206 to 0.0110641581**; understory ranges from **0.0321530052 to 0.0617186159**. For the broad frame, the between-guild difference is **-0.0044018512**; its leave-one-fold range crosses zero (**-0.0168945136 to 0.0010462736**).

All means, model contrasts, fold signs and leave-one-fold summaries matched the model's saved results to **1.6654e-16**. All 66 species-fold losses matched independently reconstructed losses to **2.2205e-16**. The reconstruction used Python standard-library code, not the model implementation.

## Independent source and predictor verification

- All **2,302** external plant-set rows and their supporting reference sets exactly match a separate reconstruction from the frozen B58F and NeoBat source archives.
- Twelve unsafe references, BPR013/BPR027, and every reference intersecting the entire held level2 group are absent as required.
- The thirteen source-taxonomy exclusions and five author repairs match their exact scoped ledger keys.
- All **66** species-fold checks satisfy support: minimum accepted native taxa **3**, minimum original-name coverage **0.8125**.
- All four saved botanical predictors match the independently rebuilt estimands to **1.1103e-16**.

## Numerical and interpretation limitation

| Frame | Guild | Own predictions outside [0,1] | Opposing predictions outside [0,1] | Predictions per model |
|---|---|---:|---:|---:|
| Core | Canopy | 23 | 23 | 72 |
| Core | Understory | 21 | 21 | 72 |
| Broad | Canopy | 23 | 24 | 87 |
| Broad | Understory | 24 | 24 | 87 |

Out-of-range predictions are material, not rounding artifacts. For example, the primary understory minimum is **-1.2708** for own and **-1.6151** for opposing. This is consistent with the declared unbounded ridge prediction model and should be reported as extrapolation/fit limitation. It does not justify changing or clipping the already scored primary analysis.

The saved solver cross-check has maximum coefficient disagreement **2.6542e-15** over 462 fits, and there are no constant-training-response species-folds. Thus the observed out-of-range values are not explained by the numerical solver verification failing.

This review validates implementation and reconstruction, not an isolated biological or causal guild effect. The six species/four genera, unequal botanical pools, historical taxonomic concepts and small number of held regions remain as stated in the frozen protocol.

## Reproduction

Run `fg4_independent_review_predictions.py` first: it reads saved predictions only and writes reconstructed losses, comparisons and bounds counts. Then run `fg4_independent_review_sources.py` to independently rebuild source exclusions and all botanical fractions. `reported_result_comparison.json` records the subsequent comparison with the saved model result.
