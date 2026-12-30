# Environmental tracking models for bats

![AICc gains by panel](comparison.svg)

Exploratory work based on trait_niche_evolution_v1 (14d53ac). The fitted direction is from an ecological predictor to a trait optimum. Feedback from traits to niche, shared history and sampling can all produce associations. In particular, relative use is not a manipulated environment.

## Key results

AICc gain is the constant-optimum OU criterion minus that for an environment-dependent optimum. Larger positive numbers indicate better fit, not a larger slope. Medians across 20 PHYLACINE trees are not independent replications. Ranges are tree sensitivity, not sampling confidence intervals.

* Digit III/V vs capture upper use, 34 species: gain 23.55, positive standardized slopes on all trees. An ordinary current-value regression with independent errors is better by median 3.62. The apparent half-life reaches the fast edge of the support set on 16 trees. The distinct acoustic panel of 22 species gives gain -4.95.
* Diet plant stature, 60 species: gain 12.89, positive slopes in both families. Median gain vs the better static alternative is 0.29. Actual fruit position, availability and selection were not measured. The joint subset has nine species and cannot separate the contributions reliably.
* Low calls, 369 species: gains 9.98 for climate, 6.33 for vegetation. Paired median climate advantage 4.02, positive on 19 trees. The two blocks have three predictors each. No consistent duration result. Results vary across the measured-source and complete six-trait subsets. With instantaneous predictors and OU residuals the climate advantage does not hold. The interpretation depends on the assumed history.
* The 257-species measured-source panel is nested in the 369. The 98-species panel is the earlier common cohort with complete diet and six traits. Do not pool panels or compare absolute AICc across samples. Model rankings do not prove adaptation.

## Input and use

panel.csv copies the adjacent evolutionary panel with an added direct flag. This is 1 when both peak frequency and duration have basis "median of measured sources" in the global_species_matrix.csv.gz atlas at fa8acbec5cccfd2546051e9ec82ecfbbae9ec627. The values for those 257 bats match that source. core.csv uses global panel membership from 14d53ac. trees.npz is the matched subset of the first 20 full PHYLACINE 1.2.1 shared-time matrices reconstructed by ../trait_niche_evolution_v1/trees.py. Branch units are Myr, bat crown 66.52. For full tree regeneration supply the unpruned matrices from that script in ../evo/trees.npz before running pack.py without a local trees.npz. The saved subset is sufficient for all analyses.

Use Python with NumPy, pandas and SciPy. Run here in order. The first commands overwrite result files so a separate checkout is recommended for verification.

```bash
export OPENBLAS_NUM_THREADS=1
python model.py main
python model.py extra
python alt.py instant
python alt.py histories
python integrate.py
python read.py
python profile.py
python audit.py
python checks.py
python verify.py
python figure.py
```

## Model

For standardized transformed trait Y, dY = alpha (theta0 + beta X(t) - Y) dt + sigma dW. The primary fit conditions on expected histories of X from a Gaussian BM, given all terminal values. Root state of X is estimated by GLS and its constant contribution absorbed in the intercept. Baseline offsets for family, biogeographic realm combination and log mass are contemporary nuisance effects, not assigned to ancestors. The nine-species joint diagnostic adjusts only for mass. Predictors are endogenous ecological summaries and may not have evolved exogenously. Species are equally weighted.

For shared time C, root depth T, K(k) = exp[-k(T-C)] (1-exp[-k C])/k, with K(0)=C. Predictor OU rate g defaults to zero. The conditional design for centered tips is alpha/(alpha-g) times [K(2g)-K(g+alpha)] times the inverse predictor covariance times centered tips. Fixed-root OU residuals use K(2 alpha), normalized and mixed with independent variance over 0, .05, .15, .35, .60, .85. Half-life grid 2^-8 to 2^10 Myr in powers of two. ML estimates scale and slopes. AICc counts fixed-effect rank, one variance, OU timing and an extra parameter when the noise fraction is fitted. Likelihood constants common across models are omitted. Grid optima are approximate. OU_only forbids independent variation. The BM and IID alternatives use contemporary predictors. All null models drop ecological predictors while retaining nuisance terms. Scores named null in raw CSV are strings, use keep_default_na=False, na_values=[''].

* Climate: square-root rainfall, cold winter index (negative cold-quarter temperature), annual temperature range. Vegetation: tree cover fraction, GEDI RH100 and ERA5 leaf area index. Blocks contain correlated variables. Peak response is minus log peak frequency, duration is log duration. The digit outcome is log III/V. Food height is log plant stature. Capture uses forest-centered upper use scores. Capture and acoustic data differ in taxa, location and observation method.
* histories.csv and extra.csv test predictor OU half-life 7 Myr (OU7) or added independent tip variance equal to 20% of BM tip variance (tips), as sensitivity assumptions. instant.csv uses contemporary predictors with the same OU residual search. integrated.csv propagates conditional BM bridge uncertainty at the timing and noise selected by the primary fit. It refits slopes and scale with extra covariance beta'Q beta times conditional bridge covariance, Q estimated from predictor contrasts. This plug-in diagnostic does not jointly refit timing or Q.
* summary.csv includes gain vs OU null, vs_static vs better BM/IID regression, and clim_adv = vegetation AICc minus climate AICc, paired by tree. all_nulls.csv compares to the best available no-environment model. audit.csv compares alternatives; primary_adv is alternative criterion minus primary criterion. support.csv spans grid points within two AICc units by tree. Do not treat these spans as confidence intervals. A flat profile makes individual optimum slopes poorly determined.
* Methodological context: Hansen, Pienaar & Orzack (2008), https://doi.org/10.1111/j.1558-5646.2008.00412.x . This is an explicit conditional-history implementation with sensitivity checks, not the SLOUCH package.
