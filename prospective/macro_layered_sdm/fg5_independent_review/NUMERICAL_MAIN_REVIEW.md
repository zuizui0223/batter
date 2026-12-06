# FG5 main optimizer: independent pre-fit numerical review

Status: **PASS after the narrow floating-point guard**. No ecological data, FG5 performance scores or real-response fits were read or run by this reviewer.

Reviewed production code SHA256:

`22c3e3ea42838340969c3b140eb98f85b5ffb57f4b948088d5bab22f459d5faf`

The objective, analytic score and Hessian match the frozen fractional Bernoulli loss with slope penalty0.05, unpenalized intercept, population-SD training-only standardization and train-SD<=1e-12 column removal. Endpoint responses require no transformation. The independent BFGS helper uses the same objective but no supplied Hessian.

## Failure → cause → correction → verification

The initial implementation passed39/40 fixed synthetic cases, but case13 stopped at200iterations. Its score was8.1400e-10, and the full Newton step would reduce it to3.0358e-17. The predicted objective descent was only1.4705e-17, while evaluated objective arithmetic rounded upward1.6653e-16. Strict Armijo therefore repeatedly halved the step and ultimately accepted a numerically zero step at score2.0881e-10.

The parent added a narrow guard: only when predicted full-step descent is no greater than `8*eps*max(1,abs(previous_objective))`, a proposal within that objective roundoff tolerance may be accepted if its recomputed score infinity norm is strictly lower. The final score threshold remains1e-10. The guard does not change the objective, penalty, response, model selection or stopping threshold, and it was implemented before any ecological FG5 score.

The exact same40 synthetic cases now all pass. Case13 converges in5iterations with score3.0358e-17 and one roundoff acceptance. Three roundoff acceptances occurred across all40cases.

Maximum discrepancies from independent BFGS:

| Quantity | Maximum | Gate |
|---|---:|---:|
| Objective | 2.7756e-16 | <=1e-10 |
| Held probability | 7.0708e-8 | <=1e-6 |
| Standardized coefficient | 2.5548e-8 | <=1e-6 |
| Newton score infinity norm | 8.0339e-11 | <=1e-10 |
| BFGS score infinity norm | 3.5779e-9 | <=1e-8 |

The final code's narrow guard was inspected directly. No further numerical blocker or objective mismatch was found. This review certifies these synthetic numerical checks; it does not replace the planned real-fit diagnostics and independent saved-prediction scoring audit.

## Reproduction and records

Run `python fg5_work/review/review_main_synthetic.py`.

- `main_synthetic_numerical_review.json`: original39/40 result and original main-code hash.
- `synthetic_newton_failure_case_13.npz`: artificial X/y/T fixture, no ecological data.
- `synthetic_newton_stall_trace.json`: original stall trace.
- `main_synthetic_numerical_review_after_guard.json`: corrected40/40 result, main/helper/harness hashes.
- `review_main_synthetic.py`: fixed seed17021 and the unchanged40-case generator.

Cases cover15–30 training rows and3–18predictors, fractional and endpoint responses, near-boundary means, duplicate columns, train-constant/held-variable columns, and held extrapolation. No penalty or model was selected from the synthetic comparison.
