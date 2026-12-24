# Vertical spacing after accounting for capture uncertainty

24 December 2026 · Retrospective hierarchical analysis following [seven-layer transfer](PC7.md)

![Posterior intervals across capture models](latent.png)

[Posterior estimates](latent_summary.csv) · [Species by panel](latent_species.csv) · [Species pairs](latent_pairs.csv) · [Predictive checks](latent_ppc.csv) · [Removal contrasts](latent_contrast.csv)

## Manuscript results

We analysed 4,347 captures (1,330 upper) across 70 species-panel records from 16 recurring taxa, 11 survey panels and ten landscapes. Under a beta-binomial observation model with assumed intraclass correlation 0.02, common panel shifts alone rarely generated the observed among-species heterogeneity (posterior predictive upper-tail fraction 0.016). A model allowing species-specific forest deviations reproduced this discrepancy (0.540). With stronger assumed overdispersion (0.10), the common-shift model was also compatible with the heterogeneity statistic (0.482). Aggregate counts do not establish the actual level of overdispersion.

Among 205 comparisons retaining observed order, the raw mean absolute change in species separation was 0.278 in upper-share units. In the trait model the posterior median of this mean was 0.216 (95% credible interval 0.156–0.278). Holding panel intercepts common gave 0.210 (0.140–0.285). Across all 284 comparisons, including ties and reversals, the estimate was 0.215 (0.161–0.270). The fitted common-shift model alone implied 0.081 (0.053–0.116) on the selected subset because the inverse logit is nonlinear. Positive absolute changes are expected under continuous random effects and posterior uncertainty. The discrepancy check and individual signed changes are important for interpretation.

Higher acoustic PC1 (narrower bandwidth, lower peak frequency and longer duration) was associated with greater relative upper use in landscapes with denser 30–35 m vegetation. The PC1-by-density interaction was 0.966 (0.442–1.520) on the log-odds scale, with posterior probability 0.9995 of a positive coefficient. Median residual species-by-forest SD was 0.915 without this term and 0.725 with it. This comparison describes fitted models and is not a variance partition. The interaction remained positive with a phylogenetically patterned random density slope (0.957, 0.393–1.523), raw density (0.960, 0.409–1.509), a tighter SD prior (0.967, 0.458–1.505) and assumed overdispersion of 0.10 (0.846, 0.333–1.392).

Setting only the interaction coefficient to zero in each full posterior draw changed the estimated signed spacing shift by 0.083 on average in absolute terms (0.038–0.129). Retaining the term increased average absolute stretching by just 0.008 (−0.012 to 0.028). Changes of opposite directions can offset one another. This conditional contrast leaves other coefficients and residuals fixed and is neither a causal estimate nor a held-out prediction. The previous limited transfer of spacing remains relevant.

## Pair-level evidence

Of 205 comparisons, 30 had marginal 95% intervals excluding zero for signed change. Six comparisons spanning five distinct species pairs had posterior probability at least 0.95 for both preservation of latent order and a change greater than 0.10 in a specific direction. Examples include contraction for Molossus molossus and Sturnira lilium from Paracou to RioDoce (−0.550, −0.799 to −0.216) and expansion for Carollia perspicillata and Phyllostomus hastatus from Amana to BDFFP (+0.342, 0.083–0.625). The 0.10 threshold is descriptive. These overlapping, retrospectively selected comparisons have no multiplicity adjustment. See [audit](latent_audit.csv) for sensitivities. The mean of absolute posterior median changes is 0.182, smaller than the median of draw-wise absolute means because uncertainty is handled differently.

## Methods

- Reconstruct integer upper counts from the archived effort-adjusted share q, total n and upper-to-lower effort ratio r as round(nqr/(1−q+qr)). Verify the inverse identity. For latent log odds η the expected observed upper fraction is logistic(η + log r). Use binomial sampling or beta-binomial sampling with precision (1−ρ)/ρ at fixed ρ = 0.02 or 0.10, as in the earlier simulation scenarios. The latent quantity is standardized capture allocation. Species-specific detection, seasonality, trap placement and ecological use can remain confounded. Seven flight-height bands are not observed.
- Include regularized species and panel intercepts, with independent normal priors of SD 3 and 2. The constant model fixes species differences on the logit scale. Free adds a normal deviation for each species-forest combination shared by both Pinkaiti panels. Control additionally crosses standardized log digit ratio and log mass with balanced density and trough depth and includes acoustic PC1 by trough depth. Full adds PC1 by density. Standardize PC1 from the archived 23-species PCA across 16 recurring species. Use [balanced GEDI descriptors](BALANCE.md) standardized over ten forests. Interactions have independent standard normal priors. Phylo adds a species density slope with fixed covariance 0.25 times the mean correlation across the 20 archived trees. This is a sensitivity analysis. Raw replaces balanced density only.
- Use a half-normal SD prior of scale 1 (tight 0.5), approximated at midpoints every 0.01 from zero to four. The sampler uses auxiliary table counts for beta-binomial successes and failures followed by Pólya–Gamma updates with the polyagamma package default hybrid sampler. Integrate out cell effects for the SD and regression updates, then redraw cell effects. Four chains of 6,000 steps, dropping 2,000 and keeping alternate draws, give 8,000 draws per model. Across stored nonconstant parameters the maximum rank-normalized folded/split R-hat was 1.009 and minimum approximate effective sample size was 520. See [diagnostics](latent_chains.csv).
- Compute change as the second forest's absolute species difference minus the first's. Average absolute changes across dyads within panel comparisons, then panels within forest pairs, then 45 equally weighted forest pairs. Conditioning uses observed stable order from the previous test, not re-selection at each draw. The posterior predictive discrepancy uses all 70 records. Project smoothed empirical log odds adjusted for effort off species and panel indicators with weights n/(1+(n−1)ρ), and compare squared residual norms in observed and replicate data. Tail fractions are Bayesian model checks. They are not ordinary significance tests.
- These data contributed to selection of the canopy band and acoustic axis. Effects require external validation. In particular, neither a fitted latent spacing nor the difference between raw and fitted absolute changes estimates a fraction of variance caused by measurement error.

## Reproduce from this directory

Use Python 3.12, NumPy, SciPy, pandas, Matplotlib and polyagamma 2.0.2. The sampler writes intermediate draws locally. Files in the repository contain the posterior summaries.

~~~sh
export OPENBLAS_NUM_THREADS=1
python latent.py
python summarize_latent.py
python pair_audit.py
python latent_contrast.py
python plot_latent.py
~~~
