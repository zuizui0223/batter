# Preserved independent DSEL5 primary review

The two Python scripts, completed method report, and review receipts in this directory are byte-identical copies of the executed independent review records. The pre-score method review, subsequent addendum, pre-score receipt and review plan are also preserved. `COPY_MANIFEST.json` records each original path, byte size, SHA256 and Git blob SHA1. Staging these records did not execute any test, fit or score.

## Verified scope

The frozen protocol/config commit is `4a6de53f85f5d2f16568b05a0e74e71de1185491`. Independent verification of the **primary setting only** passed all 23 checks. The maximum absolute numerical difference from the main implementation was `5.551115123125783e-17`, below the fixed `1e-12` tolerance.

The checks cover the 352-category dictionary, 185 source EP samples and 20 source contexts, source centroids and donor weights, 75 primary target pools, complete TA31-03 vectors, all 300 primary losses, the date-to-colony-to-species reduction, and the two frozen descriptive claim gates. Both broad descriptive transfer gates fail; a verification PASS does not change that scientific result.

The eight sensitivities and aligned 22-context smaller-extract benchmark were **not independently reimplemented**. Do not extend the primary PASS to those outputs.

## Original paths and companion artifacts

The scripts retain the exact paths used when executed. The original directory was `/workspace/scratch/01c8ab6ba3f4/dsel5_review/`. Raw inputs were under `paired_guano/admission/` and `dsel5_source_search/andriollo2021/`, the frozen specification was under `repo_stage/prospective/diet_selection_transfer/andriollo_dsel5/`, and the main outputs were under `dsel5_results/` within that workspace.

Full independent membership, profile, prediction, loss and weight tables remain in the companion artifact's `dsel5_review/` records. They are intentionally not duplicated here. Relative CSV references in the original reports/receipts refer to that review directory. This repository folder preserves exact code and evidence; it is not a standalone input package.

A faithful rerun requires reconstructing the source/output paths recorded in the scripts and receipts in a separate environment. Direct execution of the copied scripts writes to their original workspace path, not this repository directory. Any future path adaptation must be separately identified code rather than a silent modification of these executed bytes.

The pre-score review and addendum are historical snapshots. `INDEPENDENT_REVIEW_PLAN.json` is the working plan updated after verification; its current PASS status reflects completed execution. `METHOD_REVIEW.md`, `independent_primary_receipt.json` and `main_comparison_receipt.json` are the current completed records.

## Immutable publication readback

After the parent publishes the final commit, compare every copied file's tree blob SHA1 against `COPY_MANIFEST.json`. Read back the two scripts and two execution/comparison receipts from that same immutable commit and compare their SHA256 values. Confirm the frozen commit, primary-only scope, maximum difference, and retained failure of both scientific consistency gates. Publication verification does not require another analysis run.
