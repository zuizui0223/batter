# DSEL6 independent primary reconstruction

Status: independent numerical reconstruction complete; comparison against the main DSEL6 output is pending. This note was written after the independent outputs were saved and before any main DSEL6 numerical output or implementation was read.

## Frozen scope

The reconstruction follows DSEL6 specification commit `51c520abc19e7ca01365a724dcaeda8c46caa473`, using the 13 SHA256-pinned files from completed DSEL5. It implements only the primary setting. It does not fit or update predictions, reprocess raw sequences, change membership or taxonomy, perform a significance test, or reassess DSEL5's broad-transfer decision rules.

Executed code: `independent_primary_decomposition.py`, SHA256 `14ddd3b82ec170e87b92151f37d4797d3d35f3b2cce782bad22e9b48c21eceef`. Execution receipt: `independent_execution_receipt.json`.

The fixed specification and all 13 input hashes and byte counts matched. The independent implementation assembled complete arrays from saved DSEL5 observed compositions and predictions by explicit context, species, model, and category keys. It calculated each category loss within each target context before averaging. Saved probabilities were reused, not refitted.

## Checked dimensions and identities

- 75 target colony-date contexts, 352 categories, four saved models: 105,600 loss components.
- Two declared contrasts: 52,800 gain components.
- All 300 saved primary Hellinger losses and 150 saved-score contrast totals recovered.
- Twenty German source contexts with 185 positive EP samples; descriptive source means use equal rounds within colony and equal source colonies within species.
- Seven conditional colony means, two conditional species means, species-balanced overall, and secondary equal-colony overall: 11 groups and 22 signed budgets.
- Saved target weights independently match equal dates, then equal colonies within species, then equal species. Conditional group weights are renormalized within each group.
- The alternative overlap allocation plus the probability offset reproduces every primary gain component. Each context's offsets sum to zero. Species-balanced SWAPPED offsets cancel category by category, as required by exchanged predictions and equal species weights.
- Categories unseen in the selected German training contexts have identical learned-model probabilities and zero comparative gain, while their observed target mass and absolute errors remain represented.
- All-category ranks use unrounded absolute mean gain and lexical category ties. Shared figure rows use the mean of the two absolute species gains. The signed Other row recovers the species contrast together with the eight retained rows.

The largest difference across checked numerical identities and saved values is `6.661338147750939e-16`, below the frozen absolute tolerance `1e-12`. The detailed check log contains both identity checks and repeated membership/weight comparisons; its count is an implementation audit count, not a count of independent scientific tests.

## Interpretation boundary

This is post hoc additive accounting of DSEL5 outcomes that were already known. Numerical agreement does not identify a biological mechanism or provide independent predictive validation.

The category allocation matters materially. For example, for auritus versus POOL, the declared squared-residual component for Forficulidae is negative, whereas its overlap component is positive. Some other leading components have nonzero squared-residual gain and exactly zero overlap gain because the category was not observed in the target species. A report must distinguish strict sign reversals from changes to zero and avoid describing either allocation as a unique ecological cause. Full alternative components and probability offsets are preserved.

The main implementation's nine-setting self-checks are separate from this independent primary-only reconstruction. No sensitivity-setting independent PASS is claimed.

## Reproduction

From the shared project scratch root used for execution:

```bash
python dsel6_review/independent_primary_decomposition.py --input dsel5_results --specification repo_stage/prospective/diet_selection_transfer/dsel6_loss_decomposition --output dsel6_review
```

The paths above describe the actual working layout. When archived elsewhere, use the corresponding local paths through the three explicit command arguments. Full compressed vectors and audit tables belong in the complete artifact; compact code and receipts can be staged separately without changing executed code bytes.
