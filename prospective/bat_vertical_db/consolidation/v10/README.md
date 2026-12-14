# BatVerticalDB v0.10: frozen count-model execution

Date: 2026-12-14 JST. This version executes the developmental beta-binomial M0–M4 specification frozen in v0.9. All five models use the same 99 captured-record comparisons, 29 archive keys and nine landscapes. No observation, feature, name, effort, or fold-support gate is changed.

`CONTRACT.json` fixes priors, model terms, sampling/repair schedule, scoring and interpretation before a new posterior fit. `run_models.py --stage prior` checks probability/effort direction, independent likelihood calculation, simulated moments and masked-outcome invariance, and draws 6,000 prior simulations per model. The priors remain unchanged. `--stage full` fits all-data models; `--stage cv` performs the exact supported v0.9 held-landscape and strict held-panel-species/genus folds. `--stage all` runs these in order. Computationally failed fits remain recorded and cannot enter a completed comparison.

All29 species and nine landscape latent effects stay in every fold, with training rows only in the likelihood; test upper counts AND denominators are replaced by zero and masked. This integrates unseen species through the shared external phylogeny and integrates one shared new-landscape effect. Feature scales use unique training taxa and landscapes. Identical training sets can share a fit; focal test panels keep their own canonical fold IDs and scoring weights. Every new training set receives fresh adaptation; only compilation is reused.

## Numerical implementation

NumPyro0.19 with an automatically resolved JAX0.12 initially failed import because that JAX removed a required interface. Runtime is explicitly pinned to JAX0.6.2 and tested before fitting. X64 arithmetic is enabled. Noncentered priors avoid unnecessary funnel geometry. NumPyro/JAX's built-in beta-binomial log-PMF differed from SciPy by up to6.92e-7 in numerical checks, traced to its log-beta approximation. The equivalent direct log-gamma formula is used in the sampler and agrees with independent SciPy values within9.24e-14. This is a numerical implementation correction, not a change of statistical likelihood or priors. Linear predictors are saved as well as probabilities so scoring uses finite log-probabilities even when sigmoid rounds to one.

Four vectorized chains use1,500 warmup and1,000 retained draws per chain at target acceptance0.95. A failed diagnostic triggers the single frozen repair of2,500 warmup and2,000 retained draws at0.99. Diagnostics use rank Rhat<1.01, bulk/tail ESS>=400, no divergences, chain BFMI>=0.3 and recorded treedepth saturation. BFMI uses full Hamiltonian energy. Resume requires matching contract/source hashes and a verified posterior-file checksum.

`summarize.py` computes posterior-mixture beta-binomial predictive log scores and upper-fraction errors; it averages rows within panels, panels within landscapes, and landscapes equally. All five models and all supported canonical folds of a mode must pass before a mode-level comparison is released. Full-fit posterior checks remain descriptive, separate from held-out scoring. Missing/failed fits and the pre-existing cardinality-failed folds remain visible. Standardized coefficient intervals do not establish causal mechanisms or a uniquely identified phylogenetic/IID variance decomposition.

## Execute

```bash
python -m pip install -r requirements.txt
python run_models.py --input-dir /path/to/v09_members --result-dir /path/to/new_results --stage all
python summarize.py --input-dir /path/to/v09_members --result-dir /path/to/new_results
```

The input v0.9 artifact is from Actions run49179304310/artifact16703611786. Exact deterministic CSV/fold/spec hashes and semantic29-key covariance hashes are checked. Input files remain unchanged. Retrospective cross-validation on these exposed records is not a newly acquired independent holdout. Static12-km GEDI context remains unmatched to survey dates and net microhabitats. Acoustic records, first-capture substitutions, diet and other frozen sensitivity cohorts are not silently mixed into the main99-row analysis.

Primary implementation references: [NumPyro0.19 MCMC](https://num.pyro.ai/en/0.19.0/mcmc.html), [NumPyro distributions](https://num.pyro.ai/en/0.19.0/distributions.html#betabinomial), [ArviZ0.22 diagnostics](https://python.arviz.org/en/v0.22.0/api/diagnostics.html), [Stan convergence diagnostics](https://mc-stan.org/learn-stan/diagnostics-warnings.html).
