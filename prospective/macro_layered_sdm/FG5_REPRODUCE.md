# FG5 deliverables and reproduction

The decision is in `FG5_BOUNDED_RESPONSE_DECISION.md`. This is a post hoc sensitivity on the fixed FG4 sample, not independent confirmation. The primary result is a positive mean understory gain whose fixed cross-geography consistency flag fails in fractional logit because broad has only 3/6 positive folds. Do not replace that primary MSE result with the favorable secondary cross-entropy result.

## Complete package

`FG5_results_bundle.zip` contains the actual fitting scripts, fixed protocol and numerical note, frozen original input ZIPs, candidate native-area CSV, output predictions/coefficients/scores, both numerical and scoring reviews, plot sources, and the verified CI artifact. Input and output SHA256 hashes are retained in the manifests. Original FG4 data and scripts are included only for replay; no FG4 fit is needed.

Extract the bundle into its own directory. Python3.12 was used; the successful CI used NumPy2.2.6, pandas2.2.3 and SciPy1.17.0. The local run used NumPy2.3.5 with the other versions unchanged and produced byte-identical nonmanifest outputs. Matplotlib3.10.8 was used for the figure.

```bash
python -m pip install numpy==2.2.6 pandas==2.2.3 scipy==1.17.0 matplotlib==3.10.8
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python fg5_bounded_response.py inputs fg5_replay
```

This reuses only the already frozen models and data. It does not fit the old ridge models, add species, change source exclusions, transform response endpoints, or tune the penalty.

## Check saved results without fitting

From the extracted package directory:

```bash
python review/verify_fg5_scores.py --fits-complete --fg5-root . --fg4-zip inputs/fg4.zip --out score_replay
python review/actual_numerical_review.py --root . --fg4-zip inputs/fg4.zip
```

The first command independently reconstructs every reported score and consistency flag from saved predictions. The second independently recomputes the primary Newton objective, gradient and predictions from saved coefficients. It verifies the saved BFGS certificates rather than reconstructing unarchived BFGS coefficients. Both scripts avoid fitting a new ecological model. The second command writes its audit under `review/`; retain the original ZIP if original file bytes are needed.

The independent full-input reconstruction also checked older food-source metadata. Its original script and receipt are retained under `review/`; the package contains the required pre-FG5 audit inputs under `audit_fg4/`:

```bash
python review/replay_fg4_inputs.py --fg4-root audit_fg4 --out input_replay
```

For numerical testing without ecological inputs, use `fg5_independent_solver.py` and `review/review_main_synthetic.py` as described in the preserved numerical reviews. The original floating-point failure and correction were identified before any FG5 ecological outcome was calculated.

## Tables and figure

`FG5_primary_comparison.csv` contains all12 arm × geography × guild comparisons. `FG5_all_contrasts.csv` contains all72 fixed contrasts. `FG5_species_primary.csv` provides the36 descriptive species-level summaries; these are not additional significance tests. `FG5_between_guild_comparison.csv` keeps the canopy-minus-understory sign convention explicit.

In `FG5_primary_gain.png` and `.svg`, dots are mean gains and horizontal lines show the range of means after omitting each fold. These are not confidence intervals. The plot is produced directly from saved `fg5_results/result.json` by `create_fg5_deliverables.py`.

## Provenance

- Protocol: db10221d25d17c4d77eff913d82bc091525e5902.
- Executed code: faed8ef2e92d1f13cbbf418c4937c56c184fe11c.
- Successful GitHub Actions run: https://github.com/zuizui0223/batter/actions/runs/47649414420.
- Original FG5 CI artifact:15987587457, SHA256 `8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739`.
- All462 BFGS return flags were precision-loss status2, although every frozen numerical certificate passed. The primary Newton fits independently satisfy the stricter final gradient threshold. Preserve this distinction in any report.
