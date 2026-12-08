# Decision — strict transfer trait-block attribution (2026-12-08 JST)

**Completed. Digit proportions add robust descriptive transfer information beyond gross wing dimensions. Peak call frequency has a smaller, conditional increment.** Outcome-aware same-archive diagnostic, not an independent replication or a causal trait test.

Protocol 0cdd7ba7882ed58ae5a55aca81edf526ca1464ba; estimator 2cae019fa79d83655abaaa4ce7605e5d937f1c71 (identical prior transfer engine, three prespecified fixed-design subsets). 69 previously eligible strict forest+genus folds, 207 new model fits/414 starts attempted, with previous P and T predictions reused. 67/69 folds and 86/88 rows scored on common support (97.73%; 29 taxa/10 forests; 86/94 original rows). Two newly failed W fits (Madre_Selva/rhinophylla and Madre_Selva/uroderma, one row each) had two-start objective differences .012857 and .000439 despite small gradients. Excluded from all five models under the fixed protocol; no selective restart or threshold relaxation. All other folds pass convergence checks. Split execution and score joining: 10 prediction batches; join code 5ed11fd168f4d406b20178a16f2d9ad604a44038; readback join commits e8e3b345094e002406b0ec829ca42a57594b9e7b and 23641084442d6afb42d4041b5e642834d549e44a; summary code 29e32a275f72b9dab0c81de81dc1d75b6eb0ba1a; 430 validation assertions, including exact two-block Shapley additivity by forest and common-row matching. Summary 540d1e5381c06c80e4fe89b24772246faa92cf97, blob e4ef527a8f83ad0b4a1ce45cedf8852fb96df1fa. No independent numerical optimizer refit.

## Prediction results

Forest-equal CE and absolute upper-fraction error, same recorded-count response and fold-local standardization as parent analysis. P = five random kernels, W = P plus log forearm length and log reported aspect ratio, D = W plus both digit ratios, A = W plus log peak frequency, T = all five traits. No environmental fixed terms in this comparison.

| Model | CE | MAE |
|---|---:|---:|
| P | 0.685616 | 0.276461 |
| W | 0.648568 | 0.248299 |
| D | 0.613139 | 0.231981 |
| A | 0.645278 | 0.235722 |
| T | 0.604240 | 0.217092 |

| Contrast (positive gain = lower loss) | CE gain | Forest wins | Leave-one-forest CE gain range | Meets descriptive robustness criterion |
|---|---:|---:|---|---|
| W-P | 0.037048 | 8/10 | 0.029523 to 0.043747 | yes |
| D-W | 0.035429 | 9/10 | 0.024350 to 0.043547 | yes |
| A-W | 0.003289 | 7/10 | -0.002620 to 0.012487 | no |
| T-D | 0.008899 | 6/10 | 0.004688 to 0.011834 | yes |
| T-A | 0.041038 | 9/10 | 0.023586 to 0.050036 | yes |
| T-W | 0.044327 | 9/10 | 0.036073 to 0.051155 | yes |
| T-P | 0.081376 | 9/10 | 0.066595 to 0.094902 | yes |
| digit | 0.038233 | 9/10 | 0.023968 to 0.046791 | yes |
| call | 0.006094 | 6/10 | 0.001444 to 0.012105 | yes |

Overall T-P CE gain .081376, 11.87% reduction. Sequential W-P plus signed two-block Shapley contributions conditional on W yields gross wing+forearm .037048 (45.53%), digit .038233 (46.98%), peak call frequency .006094 (7.49%) of net CE gain. This is a fixed-background attribution, not three-block order-free Shapley, causal mediation, a fraction of variance explained, or evidence that forearm and aspect ratio have separate effects. All three contributions pass the fixed descriptive positive-mean/majority/deletion criterion, but A-W alone does not. Frequency improves D in 6/10 forests, with positive deletion means; this does not demonstrate a statistical interaction between acoustic and digit traits (none was fitted). Digit gain after W is larger than the frequency gain after W; their fitted contributions depend on model/species support and correlated traits. A single peak-frequency trait does not represent all acoustic functions.

## Relation to the common spine and evidence matrix

The new result gives a distinct predictive boundary for the already-observed finger-ratio baseline coefficients: on this archive, measured skeletal ratios have information beyond the original random-effects model and conventional forearm/aspect ratio traits when the target genus and forest are withheld. The original full-data 70/30 allocation decomposition remains a descriptive estimate. Do not reinterpret the failed environmental transfer gate as proof of no forest effects. The atlas remains a scenario map; no operational promotion. No source-independent validation: mostly Neotropical capture records, 29 measured taxa, repeated original studies, potential observation and selection bias. No proof of actual flying height or species fitness. There is no claim of independent adaptive convergence, nor of transfer to an entirely unseen family.

Proposed Results text (for insertion in the integrated manuscript after the strict transfer comparison):

"On the common support of 86 scored species–forest-condition records, the cross-entropy of the random-effects model declined from 0.686 to 0.649 after forearm length and aspect ratio were added, and to 0.613 after adding both relative digit lengths. The digit increment improved nine of ten held forests and remained positive under all single-forest deletions. Adding peak call frequency without digit ratios yielded a smaller, deletion-sensitive increment (0.649 to 0.645); adding it to the digit model yielded a further decrease to 0.604. Conditional on conventional wing traits, the two-block prediction attribution was 0.0382 for digit ratios and 0.0061 for peak frequency. Thus digit proportions provided additional cross-genus transfer information about recorded vertical allocation, while peak call frequency provided a smaller conditional increment."

Proposed ledger anchors (new IDs, not claiming the existing 131-item inventory has been mapped):
- VS01: baseline allocation hierarchy and matched measured/imputed model, DECISION.md.
- VS02: held forest and held forest+genus transfer, TRANSFER_DECISION.md (environmental increment not supported).
- VS03: conventional forearm/aspect ratio prediction increment W-P.
- VS04: digit increment D-W and T-A, robust descriptive transfer.
- VS05: call increment T-D supported descriptively; A-W fails deletion condition.
- VS06: conditional two-block Shapley, exact additive predictive attribution.
All VS03–06 share the same strict scored roster and must not be treated as independent studies.

The manuscript and main branch are unchanged. A claim-based rewrite can now use the common spine, strict transfer and trait-block attribution as one evidence family, distinct from the CT flight-space label comparison. The complete 131-item inventory and independent survey-level provenance remain unverified. Next work should integrate the three decision files into the paper branch and map the evidence without expanding this same-data feature search.