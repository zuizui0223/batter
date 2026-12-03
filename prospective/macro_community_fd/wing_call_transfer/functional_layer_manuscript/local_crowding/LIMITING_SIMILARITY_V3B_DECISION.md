# V3B — conditional assemblage overlap prediction decision (2026-12-03 JST)
Frozen protocol 6afee1cb3945ef7f24291372835368c7d743f21d; execution 5b115b52456e3677b3928e424feab75c21ad8821; result blob 5fb22c63ea3ccd9abfe6946c55f7126e09647662; pair-summary blobs {"acoustic":"9ade1d102bc40f5bb019bc07c80d3d672450099f","capture":"981fd21ea9945a0dffca92f8b1041f8e5a828029"}. **CONDITIONAL_OVERLAP_TRANSFER_SCREEN_FAIL.** Original 13 landscapes, 89 taxa, 159 species-method-forest rows, 821 distinct pairs / 1037 pair-forest records. One joint Gaussian-logit prediction per held forest/model, 2048 shared normal draws, exact V3A training-only fit; 206 fits. Primary 318 I/B marginal means and SDs replay exactly; Cholesky max error 5.329070518200751e-15; covariance symmetry 1.3322676295501878e-15. Independent postprocessing of stored pair summaries 300 checks over 1037 pairs, maximum score discrepancy 0. Numerical audit, not an independent ecological fit. Secondary seed changes primary CRPS scores by at most 0.0014607726591216175 / 0.0018917334172612599 (capture/acoustic).
## Primary results (forest-equal CRPS; lower better)
| method | pair rows | forests | E pair | I pair | B pair | Bperm pair | E mean-gap | I mean-gap | B mean-gap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| acoustic | 357 | 9 | 0.142959 | 0.154730 | 0.155917 | 0.146657 | 0.079478 | 0.090983 | 0.092038 |
| capture | 680 | 6 | 0.135166 | 0.136197 | 0.131543 | 0.130947 | 0.090891 | 0.095731 | 0.093030 |
Capture B improves pair CRPS 3.42% versus I and 2.68% versus E, wins 5/6 versus I but 1/6 versus E. Mean-gap CRPS loses to E by .00214. Acoustic B loses to both I and E for both primary scores. Bperm retains each draw's composition/mean gap/high-similarity fraction identically and randomizes the species labels; average pair CRPS is slightly better than B in both methods (capture wins 5/6 for B against Bperm, one loss outweighs; difference small and comparable to Monte Carlo variation). No robust label-specific overlap transfer. All-species joint holdout also fails the E mean-gap comparison. Minimum10 acoustic has a singleton target forest, cannot score that fold; no posthoc exclusion to rescue full support.
## Mechanism diagnostic: dispersion and high-similarity tail (descriptive)
Observed forest-equal mean gaps acoustic .272002, capture .245955; B expected .191331 and .158427 (underdispersion, not evidence of real repulsion); E .225212 and .228735. High-similarity (gap<=.1) fractions observed .347440/.334353; B .374704/.446690; E .457225/.388541. Pair 90% latent predictive intervals cover .635349/.674334, empirical bootstrap .921078/.929955; comparing against noisy recorded q, not an assessment of latent truth coverage. Fixed tau=4 or minimal target count-dependent noise improves several capture scores but was sensitivity only; tau=.25 fails strongly. Do not select alternative after seeing scores. Pair gaps depend on means, shared covariance and variance, not species-level point prediction alone.
## All sensitivity gains (baseline minus B; positive favors B)
| setting | method | full | I pair | I mean-gap | E pair | E mean-gap | Bperm pair |
|---|---|---|---:|---:|---:|---:|---:|
| primary | acoustic | true | -0.001187 | -0.001055 | -0.012958 | -0.012560 | -0.009260 |
| primary | capture | true | 0.004654 | 0.002701 | 0.003623 | -0.002140 | -0.000596 |
| minimum10 | acoustic | false | -0.003086 | -0.002178 | -0.004307 | -0.010572 | -0.001470 |
| minimum10 | capture | true | 0.004689 | 0.006381 | 0.004070 | -0.008293 | 0.000073 |
| var025 | acoustic | true | -0.004478 | -0.008856 | -0.037713 | -0.060910 | -0.004334 |
| var025 | capture | true | -0.002476 | -0.004106 | -0.026468 | -0.054515 | -0.000292 |
| var4 | acoustic | true | 0.001531 | 0.004966 | -0.011058 | -0.006982 | -0.014340 |
| var4 | capture | true | 0.009728 | 0.010707 | 0.013637 | 0.025407 | -0.001913 |
| target_noise | acoustic | true | 0.000087 | 0.000515 | -0.000784 | -0.000315 | -0.004013 |
| target_noise | capture | true | 0.005826 | 0.004149 | 0.012168 | 0.008779 | 0.002515 |
| strict_roster | acoustic | true | -0.003885 | -0.009612 | -0.003017 | -0.010685 | 0.001210 |
| strict_roster | capture | true | 0.003257 | 0.000147 | 0.002433 | -0.008872 | 0.001908 |
| repeat_seed | acoustic | true | -0.001204 | -0.001052 | -0.013026 | -0.013792 | -0.009289 |
| repeat_seed | capture | true | 0.004406 | 0.002270 | 0.003722 | -0.002568 | -0.000361 |
## Decision and next gate
No V3B method passes the frozen joint criterion. Conditional prediction assumes the observed local roster, not selection into a community. Observation methods differ in taxa, geometry, detection and layer definition. E samples with replacement from a random source forest, which may duplicate q profiles and is not a mechanistic model. B uses fixed variance components from V3A, a latent Gaussian-logit distribution, not validated biological occupancy or height. The discrepancy between observed and simulated spread can reflect model shrinkage, genuine context dependence, or observation variation. It cannot be interpreted as a demonstrated limiting-similarity effect. V1 negative and V2 independent regional-pool STOP unchanged; no global q imputation. Next priority independent paired capture communities with comparable local sampling/effort and local candidate roster; estimate variance/observation kernel using training-only internal forest validation, then test frozen B and E on completely untouched forests. If no independent source, report these limitations and stop tuning the existing archive rather than use a favorable sensitivity as a main result. Main/PR104 unchanged.
