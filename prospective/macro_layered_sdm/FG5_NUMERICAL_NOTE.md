# FG5 numerical implementation note — before ecological fitting

2026-12-06 JST. The FG5 protocol was committed as db10221d25d17c4d77eff913d82bc091525e5902. No fractional-logit ecological fit or clipped FG4 score had been computed when this numerical correction was chosen.

## Synthetic diagnosis

An independent comparison of the proposed damped-Newton implementation with BFGS used 40 artificial datasets. Thirty-nine passed the fixed agreement gates. Artificial case 13 (20 training rows, 13 predictors) exposed floating-point cancellation in the strict Armijo comparison. A full Newton step from gradient infinity norm 8.140e-10 would reach 3.036e-17; its expected objective decrease was 1.471e-17, while the separately evaluated objective rounded upward by 1.665e-16. Repeated halving could then accept a zero-size step and stall above the unchanged 1e-10 target.

## Narrow correction

Retain the original objective, initial coefficients, predictors, penalty, gradient, Hessian and final gradient-infinity-norm requirement of at most 1e-10. Try the ordinary Armijo condition first. Only at rounding scale, accept a candidate if all three conditions hold:

1. The full-step predicted decrease is at most `tau = 8 * machine_epsilon * max(1, abs(previous_objective))`.
2. The candidate objective is at most `previous_objective + tau`.
3. Its recomputed gradient infinity norm is strictly smaller than the current one.

Record every such acceptance. This is a numerical guard for a mathematically decreasing step whose objective difference cannot be reliably resolved by double precision. It does not relax final convergence, change the statistical objective, drop a fold, substitute another fit or select a model using ecological outcomes. Every actual fit still has to agree with the independent BFGS solution under all original gates.

The artificial failure inputs, trace and repeated synthetic verification are preserved with the independent review. The original frozen protocol remains unchanged.
