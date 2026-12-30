# Does the direction of bat trait–niche coupling resolve?

Run from this folder with the sibling environmental_ou_v1 inputs at parent commit 79b1f5e. Use Python 3 with NumPy, pandas, SciPy and g++.

```
export OPENBLAS_NUM_THREADS=1
g++ -O3 -shared -fPIC like.cpp -o like.so
python check.py
python run.py base
python run.py subset
python run.py sens
python distinguish.py
python polish.py
python audit.py
```

Each fit is a bivariate OU for (trait, niche). There is no joint causal network. Each pair uses a common cohort for all candidates. Models are compared within pairs only. Unlike the parent conditional-history analysis, both variables are random, the root is stationary, and both variables are standardized again after projection on log mass, family and realm indicators. This two-stage analysis treats estimated residuals as data. It ignores uncertainty and covariance due to projection, which can remove deep phylogenetic signal. Sensitivity fits use mass alone or fixed independent tip error variance of 25% of each stationary marginal variance. The latter is illustrative, not estimated. Subsets and sensitivity use trees 0,4,8,12,16. Primary analysis uses all 20 PHYLACINE matrices. These trees are not independent replications.

* Outcomes are log digit III/V, negative log peak frequency and log duration. Capture is forest-centered upper use in the capture panel. Acoustic is a separate recording-based panel with different taxa. Food height is log stature of consumed plant taxa, not measured fruit position, availability or selection. Only nine species overlap the two primary wing panels. No mediation test.
* The two sound traits use the same 369 species. Climate PC1 uses standardized rain, winter cold and temperature range, with positive rainfall loading. Vegetation PC1 uses standardized tree cover, RH100 and LAI with positive cover loading. Each PC is derived before nuisance projection within its own sample. Rain alone is a targeted comparison nested in climate. PC1 retains about 85% and 95% of the respective standardized variance in the primary sample. These range summaries are not observed historical series. Do not rank different response pairs by raw joint AICc.
* Drift is -A times state with diagonal a,b and off-diagonals -c sqrt(ab), -d sqrt(ab). NtoT frees c, TtoN frees d, both frees both. Independent diffusion is the default. shared and suffix _S free the diffusion correlation tanh(z), allowing correlated innovations without obligate directional coupling. ind has no cross drift or innovation correlation. Correlated innovations can reflect common drivers, measurement processes or omitted variables. They do not establish reciprocal adaptation.
* Stationary S solves AS + SA' = Q. Diffusion SDs are exp(lq), exp(lr). Cross-tip covariance for time t since divergence is exp(-At) S exp(-A't). like.cpp uses exact Gaussian contrasts and includes the final root term. check.py compares 24 likelihoods to direct dense covariance calculations. Rates exp(la), exp(lb) per Myr have log bounds [-6,2.5], c,d in [-.97,.97], z in [-2.5,2.5], log diffusion SDs in [-6,3]. These constraints ensure stability and restrict coupling. Two numerical starts per fit. Nearby boundaries and local solutions limit interpretation of individual rates.
* AICc uses species count as approximate sample size, conditional on preprocessing, k=4 to 7. dev omits constants. No p values. summary.csv lists median within-tree differences to the best candidate for each model and win counts. gain compares ind to the selected best, shared_gain compares ind to shared. adv_N is AICc(TtoN) minus AICc(NtoT), adv_NS likewise with correlated innovations. dir_gain is shared minus best of six coupled fits, subject to model search. bound counts best fits near a rate, drift coupling or correlation bound.
* evidence.csv adds shared-model median innovation correlation and stationary tip correlation. distinguish.csv simulates 500 datasets per tree, pair and pure direction using fixed fitted parameters, then compares those two fixed likelihoods with equal prior weights. correct is the fraction selecting the generating direction, decisive the fraction selecting it by >2 deviance units. Both are averaged over directions before taking tree medians. This is conditional distribution separation, not bootstrap model recovery, cross-validation or a causal probability. Parameter uncertainty is excluded. Simulation acts directly on the modeled residual scale.

## Interpretation

* Capture versus digit ratio favors shared innovations on 16/20 trees. The median shared vs independent gain is 25.87. Pure directions are both worse than shared. Acoustic vertical use does not corroborate capture.
* Food height shows coupling but the pure direction gap is 0.05. Shared gain goes from 10.59 to -1.72 under mass-only projection. On 19/20 trees the best candidate touches a parameter bound. No stable chronology follows.
* Peak frequency tracks rainfall and vegetation statistically. Pure direction gaps on the main projection are -0.26 and -0.51, shifting to -15.62 and -15.23 under mass-only adjustment on five trees. The latter pattern could reflect deep lineage differences or geography. Joint models do not rank climate versus vegetation as alternative predictors of a fixed response.
* 2560 fits converged after polishing one auxiliary optimizer stop. 180000 synthetic datasets assess separability of two fixed distributions. No result establishes niche construction, temporal precedence, or feedback.
