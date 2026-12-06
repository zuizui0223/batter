# FG5 independent fractional-logit reference

## Scope

`independent_solver.py` implements SciPy BFGS without a supplied Hessian. It is separate from the production damped-Newton optimizer. No FG4/FG5 ecological data or new ecological fit was used during its implementation or synthetic verification.

The objective is exactly

`mean(logaddexp(0, X @ beta) - y * (X @ beta)) + 0.05/2 * sum(beta[1:]**2)`.

The first coefficient is an unpenalized intercept. Input columns use training-only population mean and SD, with SD <= 1e-12 columns removed. Held values never determine scale or retention. Fractional responses at 0 and 1 are permitted without transformation. Outputs use `scipy.special.expit`; cross-entropy should be computed from saved eta with `logaddexp`, without clipping probabilities.

All-zero or all-one training responses have no finite optimum for the unpenalized intercept. The helper explicitly rejects them. A constant training response strictly inside (0,1) is valid and was tested.

## API

```python
from independent_solver import fit_fractional_logit
q = fit_fractional_logit(train_x, train_y, test_x)
p = q['probability']
eta = q['eta']
```

Returned metadata includes standardized coefficients, train means/SDs and keep mask, objective, maximum absolute score, intercept score, minimum Hessian eigenvalue (diagnostic only), iterations, SciPy status/message, and an explicit numerical certification flag.

BFGS settings are frozen: `gtol=2e-11`, `maxiter=1000`. Certification requires finite coefficients, logits, predictions, objective and score plus `max(abs(score)) <= 1e-8`. The raw optimizer success flag is preserved separately: floating-point precision loss can produce a false flag at an adequately stationary solution. No uncertified solution is returned.

For comparison with the independent production solver, suggested numerical gates are objective difference <= 1e-10 and maximum standardized-coefficient and held-prediction differences <= 1e-6. Production convergence can use a tighter score threshold. These are verification tolerances, not choices made from ecological results.

## Synthetic verification

Run:

```sh
python fg5_work/review/independent_solver.py --synthetic
```

Four deterministic cases cover fractional responses with endpoints and extreme held extrapolation; perfectly separated binary endpoints; duplicate columns plus a train-constant column that varies strongly in held data; and a constant interior response. Central differences independently check the score. Separate starting points check the same convex optimum. Dropping the train-constant column explicitly gives the same predictions; standardized duplicate columns share the penalty symmetrically. Eta-based cross-entropy stays finite even when expit rounds an extreme prediction to 0 or 1.

The script fixes seed 20261206. `synthetic_solver_check.json` records the cases, tolerances, versions and helper SHA256. The executed synthetic audit passed. It is not evidence of ecological model performance.

## Dependencies

Executed with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The dependency versions and code hash are preserved in the receipt. The primary analysis should retain its own objective and input hashes and compare numerical results after the FG5 protocol freeze.
