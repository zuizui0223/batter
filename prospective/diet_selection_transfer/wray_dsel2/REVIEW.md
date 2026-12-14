# Wray DSEL2 final code and score review

Reviewed 2026-12-14 JST. **No blocking numerical, split-membership, resource-duplication or summary-aggregation defect was found in this targeted review.** The claim must remain within-species prediction of recorded DNA composition. In particular, D outperforming A does not establish species specificity against a pooled-diet predictor, which this experiment did not test.

## 1. Scope and provenance

The reviewed code and protocol are `repo_stage/prospective/diet_selection_transfer/wray_dsel2/analyze_wray.py` and `PROTOCOL.md`. Reviewed outputs are in `/workspace/scratch/01c8ab6ba3f4/dsel2_results`. The recorded pre-score protocol commit is `b9f4bb208bae1d3b3a260d26595263f5749958b6`. Current code and protocol SHA256 values both match `result.json`.

I read the code and protocol, reconstructed one primary fold independently from `context_composition.tsv`, checked fold memberships and resource counts, and reaggregated saved losses. I did not import or execute the analysis pipeline, change source data, refit its other folds, or modify the repository. This is a targeted implementation review, not independent biological replication or a complete independent reconstruction of source admission.

## 2. Independent fold reconstruction

Primary setting: treatment-only, EPFU, DNA reads, epsilon 0.02, leave the entire BAL physical site out. Training sites contain COO 9, HOR 14 and SWA 22 contexts. The independent implementation computes each site's mean first and then averages those three site means, giving each site exactly one-third of the training weight. BAL contributes 28 held contexts across 2015–2018, none included in training.

All seven models U/A/D/H/C/M/S were independently reconstructed for all 28 contexts, giving 196 forecasts. S uses the direct exponential of the mean log ratio rather than the production code's numerically rescaled exponential; those equivalent calculations agree.

| Quantity | Maximum absolute discrepancy |
|---|---:|
| Predicted composition | 8.88e-16 |
| Squared Hellinger loss | 1.67e-15 |
| Total variation loss | 4.44e-16 |

The audit also reconstructed one repeated-sample held context directly from the raw workbook: `EPFU|BAL|2015|30`, samples `VTE_070` and `VTE_156`. The equal mean of their separately normalized order-read vectors agrees with the saved context to 9.45e-17. The corresponding trap contributes its original 4,170 matched-order insects once.

## 3. Checks of material implementation risks

| Risk | Finding |
|---|---|
| Held-site diet leakage | All 42 distinct split memberships match independently constructed memberships. Leave-site-out removes every year at the held physical site and retains at least three other eligible sites. The species are fit separately. |
| Unequal training-site influence | Production weights are 1/(number of sites × contexts at that site); the independent primary-fold site-mean implementation agrees. Seasonal C recomputes equal-site weights within its season bin and falls back to D when fewer than two training sites are represented. |
| Forward chronology | Every temporal fold's training set contains only eligible 2015–2016 contexts and its test set only 2017–2018 contexts. The maximum training year precedes the minimum test year. These folds may reuse a physical site across the time boundary, as the protocol explicitly allows. |
| Trap duplication | For all 216 source-derived contexts, the nine resource counts equal the single original CSV trap record and resource proportions equal its normalized counts. There are zero repeated BL IDs within a species. Four traps are shared across species; those separate species analyses are consequently not independent biological replications. |
| H formula and fitting leakage | H uses the squared equal-site mean of square-root **unsmoothed training** diet compositions, closes it, then applies the fixed smoothing. No held diet enters H. The unregularized form minimizes the weighted training squared-Hellinger risk; the subsequently smoothed version is not claimed to remain the exact constrained optimum. |
| Loss and summary weighting | Reaggregation of saved context losses through equal-context site means and equal-site overall means matches all 336 summary rows to 1.11e-16. All 480 comparison rows, site wins and delete-one gains agree to at most 2.22e-16. Score deletion omits a scored site without refitting, as labelled. |

## 4. Supported result and required interpretation

The primary leave-site-out Hellinger results are:

| Species | Held sites | A | D | H | S |
|---|---:|---:|---:|---:|---:|
| EPFU | 4 | 0.395359 | 0.318994 | 0.329475 | 0.410109 |
| MYLU | 7 | 0.374131 | 0.277540 | 0.263810 | 0.305393 |

Lower loss is better. In MYLU the correction improves on traps A, but loses to diet-history baselines D and H. In EPFU the correction loses to A, D and H; the four primary sites also fail the prespecified minimum of five for broad descriptive support. Both species fail the primary broad-support gate against all five comparators. The primary temporal results likewise fail that gate.

Safe conclusion: **the prespecified resource-dependent correction did not demonstrate added predictive value over the full set of diet-history comparators in these data. Historical recorded diet alone predicted better than the trap-only composition in the reported settings.**

Required limits:

- D is fit within each species, but its advantage over A does **not** show that species labels add predictive information. A cross-species pooled-diet comparator was not tested. No species-specificity or interspecific partitioning conclusion follows.
- DNA reads, detected OTUs and blacklight counts are different observation processes. S can learn stable assay or trap bias as well as ecological differences. None of these losses identifies consumed biomass or causal preference.
- Nine-order conditional composition is the endpoint. Unmatched arthropods and within-order taxon differences are outside it; zero recorded reads or trap counts do not prove biological absence.
- Forward validation assesses a later period in the same region and study series. It does not constitute transfer to independent sites, an independent field campaign or a causal effect of WNS.
- Shared training folds, cross-species shared traps, regional conditions and repeated sensitivities must not be counted as independent biological replications. The score-deletion calculation is descriptive, not a refitted jackknife or a significance test.

## 5. Review artifacts

- `independent_review.py`: independent one-fold reconstruction and targeted read-only checks.
- `one_fold_reconstruction.tsv`: all 196 forecast/loss discrepancies.
- `review_checks.json`: counts, maximum discrepancies, source-count check and code/protocol hash comparison.

These artifacts are in `/workspace/scratch/01c8ab6ba3f4/fruit_source_search/wray_dsel2_review/`.
