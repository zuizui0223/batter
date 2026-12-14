# Independent DSEL6 primary reconstruction

The two Python scripts and seven review records in `COPY_MANIFEST.json` are byte-identical copies of the executed independent review. The completed primary comparison is PASS, with maximum absolute difference `5.551115123125783e-17` against the main implementation and fixed tolerance `1e-12`.

The reviewer saved its independent reconstruction before reading main DSEL6 numerical outputs and did not read or import the main diagnostic code. It verified the complete primary context/category loss and gain arrays, memberships, weights, aggregate means, positive/negative budgets, arithmetic composition summaries, unseen-category zero contrasts, rankings and display rows. This is implementation confirmation of descriptive accounting, not a new biological validation.

The independent scope is **primary only**. The main implementation separately checks identities in all nine saved DSEL5 settings. Do not call those nine checks independently reimplemented sensitivity analyses.

## Current and historical records

`METHOD_REVIEW.md`, `independent_execution_receipt.json` and `independent_comparison_receipt.json` record the completed result. `PRE_DECOMPOSITION_METHOD_REVIEW.md`, `INDEPENDENT_REVIEW_PLAN.json` and `prespec_review_receipt.json` retain their historical pre-freeze state. `INDEPENDENT_RECONSTRUCTION_NOTE.md` records the intermediate completed independent calculation before comparison. Historical pending text does not supersede the final PASS.

Full independent vectors and numeric tables are in the companion data archive's `review/` directory. Only the code and compact records are duplicated in this repository folder. The root's interim primary preview, made after specification freeze but before the formal main CLI, is separately identified by `../EXECUTION_SEQUENCE.json`; it is not the independent review.

## Reproduction from the archived inputs

From the immutable repository root, replace `DELIVERY`, `NEW_REVIEW` and `NEW_MAIN` with the extracted data archive and fresh output directories. The main results must first be reproduced using the parent README, or `NEW_MAIN` can point to the archived complete `results/` directory.

```bash
python prospective/diet_selection_transfer/dsel6_loss_decomposition/review/independent_primary_decomposition.py \
  --input DELIVERY/inputs/dsel5_results \
  --specification prospective/diet_selection_transfer/dsel6_loss_decomposition \
  --output NEW_REVIEW

cp prospective/diet_selection_transfer/dsel6_loss_decomposition/review/independent_primary_decomposition.py \
  NEW_REVIEW/independent_primary_decomposition.py

python prospective/diet_selection_transfer/dsel6_loss_decomposition/review/compare_primary_decomposition.py \
  --independent NEW_REVIEW \
  --main NEW_MAIN
```

Use new output directories to retain the original execution receipts. The copy step is required: the comparison verifies the reconstruction script at `NEW_REVIEW/independent_primary_decomposition.py` against the execution receipt. Copy the exact immutable repository file, without editing it. The full source input hashes and the two executed script identities are recorded in the review and manifests. Publication verification only needs byte comparisons; no additional analysis run is required.
