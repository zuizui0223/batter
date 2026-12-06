# FG5 actual-fit numerical review

2026-12-06 JST. **PASS for the frozen numerical acceptance conditions.** This review recalculated diagnostics from all **462 saved primary Newton parameter sets**, using the saved design and frozen FG4 response table. It performed **zero fits**, changed no model or penalty, and did not inspect ecological gains to choose numerical settings.

## 1. Primary solutions independently reconstructed

The audit script imports neither production fitting code nor the reference optimizer. It reconstructs each model's design from its declared columns, verifies training-only means and population standard deviations, and checks that the saved admission mask retains exactly columns with training SD greater than `1e-12`. It then evaluates the saved coefficients with an independently written stable sigmoid calculation.

The reconstructed objective is exactly

`mean(logaddexp(0, eta) - y * eta) + (0.05 / 2) * sum(beta_slopes ** 2)`.

The intercept remains unpenalized, the loss is averaged over training areas without parent-cell weights, endpoint responses are used directly, and the penalty remains `0.05`. The primary solution is accepted only if the gradient infinity norm is at most `1e-10`.

| Check | Maximum error or value | Result |
| --- | ---: | --- |
| Recomputed Newton gradient infinity norm | `9.840495150507944e-11` | All 462 satisfy `<= 1e-10` |
| Recomputed versus saved objective | `1.6653345369377348e-16` | Agreement at floating-point precision |
| Recomputed versus saved gradient norm | `7.137148015447449e-17` | Agreement at floating-point precision |
| Recomputed versus saved held probability | `2.7755575615628914e-16` | All 318 held rows per model replay |
| Recomputed versus saved held linear predictor | `1.7763568394002505e-15` | Finite and consistent |
| Training-mean reconstruction error, normalized by `1 + abs(mean)` | `2.0537212260786552e-16` | Training-only scaling verified |
| Training-SD reconstruction error, normalized by `1 + abs(SD)` | `8.314196414441126e-17` | Training-only scaling verified |

All fitted and held probabilities are finite and in `[0,1]`. All reconstructed Hessians have positive minimum eigenvalues; the smallest is `0.01332160371981617`. Primary fits used 5–7 Newton updates. The saved diagnostics report zero backtracking halvings and 20 roundoff-guard acceptances across 20 of the 462 fits.

## 2. Reference optimizer flags are not success flags

**All 462 SciPy BFGS runs returned `optimizer_success=False`, `status=2`, and the message “Desired error not necessarily achieved due to precision loss.”** They must not be described as 462 optimizer-reported convergence successes.

The fixed reference solver requests BFGS `gtol=2e-11` with a maximum of 1,000 iterations. Independently of SciPy's termination flag, the source fixed before ecological fitting requires finite outputs and a recomputed reference gradient infinity norm at most `1e-8`. Production code additionally requires agreement with the primary solution in objective, held predictions, and coefficients. All 462 saved reference comparisons satisfy every such condition:

| Frozen numerical condition | Observed maximum | Threshold |
| --- | ---: | ---: |
| Reference gradient infinity norm | `6.491821209070325e-9` | `1e-8` |
| Absolute objective difference | `6.661338147750939e-16` | `1e-10` |
| Maximum absolute held-probability difference | `5.950639006546688e-8` | `1e-6` |
| Maximum absolute coefficient difference | `1.1299590940705428e-7` | `1e-6` |

These are **predeclared approximate numerical certifications**, distinct from the BFGS termination flag and from an assertion of exact arithmetic optimization. The stricter primary `1e-10` criterion remains satisfied. The reference certification threshold was not loosened after observing these flags or ecological outcomes.

**Audit boundary:** `fitted_parameters.json` contains the primary Newton coefficients only. Reference BFGS coefficients were not persisted. Consequently, this review independently recalculates the primary objectives, gradients, and predictions, but verifies the reference results through the saved diagnostics, their integrity hashes, and the unchanged reference implementation. It cannot independently reconstruct the reference gradients from absent reference coefficient files. The saved cross-solver differences were calculated during the original run when both coefficient vectors were available.

## 3. Objective and acceptance conditions remain fixed

The executed source hashes match the source reviewed before ecological fitting:

- Production: `22c3e3ea42838340969c3b140eb98f85b5ffb57f4b948088d5bab22f459d5faf`.
- Independent reference: `02db0819bd0a3b948bef772e90b6366a38a8b5cf8ce1d56afe5243e1f50c0dc7`.

The run manifest identifies protocol commit `db10221d25d17c4d77eff913d82bc091525e5902` and protocol SHA256 `e1436114d71cab7366b0135b95879d70a05aed2b3cb0e6c7cbc0d5e02beeb69f`. The audit verified every manifest-listed output hash and the frozen FG4 archive's SHA256 and CRC.

The line-search implementation includes the **explicit, pre-fit correction** documented in `FG5_NUMERICAL_NOTE.md`. Ordinary Armijo acceptance is tried first. Its supplemental guard applies only when full-step predicted descent is at most `8 * machine_epsilon * max(1, abs(previous_objective))`, the candidate objective is at most the previous objective plus that rounding allowance, and the candidate's recomputed gradient infinity norm strictly decreases. It does not alter the objective, model, penalty, final primary convergence threshold, or reference agreement thresholds. The guard's 20 recorded uses are visible in the delivered diagnostics; individual iteration traces were not saved for these actual fits.

The original strict Armijo implementation's synthetic rounding stall and the subsequent 40/40 synthetic pass are documented separately in `NUMERICAL_MAIN_REVIEW.md`. This actual-fit review made no new correction and performed no additional optimization or model comparison.

## 4. Reproduction and reporting

Run the saved-only audit from the workspace root:

```bash
python fg5_work/review/actual_numerical_review.py
```

Inputs: `fg5_work/fg5_results/` and the fixed archive `fg4_work/inputs/fg4_verified.zip`. Outputs: `ACTUAL_NUMERICAL_REVIEW.json` and `actual_numerical_reconstruction.csv` in `fg5_work/review/`. The CSV preserves all 462 reconstructed parameter-set checks.

Suggested result wording:

> All 462 primary Newton fits met the fixed gradient criterion of at most `1e-10`, independently confirmed from their saved coefficients. All 462 BFGS reference runs reported precision loss rather than optimizer success, while satisfying the predeclared approximate numerical certification and cross-solver agreement conditions. No objective, penalty, or acceptance threshold was changed after fitting.

This review establishes numerical consistency within the declared tolerances. Biological interpretation and statistical uncertainty remain outside its scope.
