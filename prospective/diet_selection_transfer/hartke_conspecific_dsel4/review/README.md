# Preserved independent DSEL4 review

The two Python files are byte-identical copies of the independently executed review code. `METHOD_REVIEW.md`, `independent_review_receipt.json`, and `main_comparison_receipt.json` are also unchanged copies of the completed records. `COPY_MANIFEST.json` records their original locations, sizes, and hashes. Copying these files did not run models or scores.

The primary review passed: WI round 6's 335-category observations and all seven predictions, all 56 primary losses, all colony/species/overall summaries, all donor histories and weights, and all primary sample memberships matched the main outputs. The retrospective status and the NP reversal for SELF versus SAME remain part of the result.

## Location and reproduction

The scripts intentionally retain the paths used in the executed review. Their original directory was `/workspace/scratch/01c8ab6ba3f4/dsel4_review/`, with inputs under `paired_guano/admission/`, the frozen specification under `repo_stage/prospective/diet_selection_transfer/hartke_conspecific_dsel4/`, and the main outputs under `dsel4_results/` within that workspace.

This directory is an exact code/receipt preservation, not a standalone input package. The review CSVs, including the full WI6 prediction vectors, remain in the accompanying artifact's `dsel4_review/` records. The raw pinned inputs and main output tables are also artifact dependencies. Retained relative references in `METHOD_REVIEW.md` refer to that original review directory.

A faithful rerun requires restoring the input/output layout recorded in the scripts and receipts. Executing the copied scripts directly writes to the original workspace path rather than this repository directory. To avoid overwriting preserved review records, reproduce in a separate environment with that layout. Any future portable wrapper or path adaptation must be recorded as new code, not substituted for these executed bytes.

## Final publication readback

After the parent creates the final commit, compare each path's blob identity against `COPY_MANIFEST.json`, then read back the two scripts and the two review receipts from that immutable commit. Confirm `comparison_status=PASS`, all 11 checks in `main_comparison_receipt.json`, and the preserved protocol commit `0e9e45c0e23088cf298ab9b3046ce1706d1953fa`. The original source and output hashes in the receipts must remain unchanged. No additional model execution is required for publication verification.
