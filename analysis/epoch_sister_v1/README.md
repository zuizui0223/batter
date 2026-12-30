# Two-epoch OU and sister contrasts

Run here beside environmental_ou_v1. Requires Python with NumPy, pandas, SciPy and g++. The sibling directory provides the frozen species panel and 20 PHYLACINE shared-time matrices. No network required.

```
export OPENBLAS_NUM_THREADS=1
g++ -O3 -shared -fPIC epoch.cpp -o epoch.so
python run.py main
python run.py sens
python report.py
python verify.py
python sisters.py
python robustness.py
python null.py
```

## What changes with age?

Each sample has its own pruned tree, recovered by clustering ultrametric distances and verified against every pairwise distance. IDs below n map to tips.csv, internal nodes and their child IDs are in ancestry.csv.gz. Node IDs are local to a tree and panel. Sisters are nearest sampled relatives. Ancestral estimates are conditional BM means with a free root inferred by precision weighting children followed by conditioning descendants on parents. They are standardized residuals, not observations of ancient distributions. The two-epoch OU likelihood integrates over states directly and does not use reconstructed means as observations.

sisters.csv summarizes signed phylogenetic independent contrasts normalized by effective branch length. Use through-origin correlation so that flipping daughter order changes neither coefficient nor sign agreement. Old includes 10 Ma, recent is younger. Tip and genus include terminal pairs regardless of age. robust_summary.csv includes unscaled correlations, sign agreement, and extrema after dropping one contrast per tree, summarized by medians. These are descriptive. Residualization and departure from BM can induce dependence. genus_pairs.csv reports adjusted differences for the wing panels. No claim that all nearest sampled relatives co-occur.

Traits are log digit III/V, negative log peak frequency, log duration. Food height measures stature of diet plants. Capture and acoustic panels have different taxa and methods. Climate and vegetation PCs use the preceding joint_ou_v1 convention. Rain is range-mean square-root precipitation. Breadth combines standardized ranks of within-range SD of winter temperature and square-root precipitation, residualized on range cell count rank. It measures realized climatic breadth relative to range size. Evolution of a wider niche is not directly observed. The main projection removes log body mass, family and realm. The mass-only variant omits the last two. Both condition on estimated nuisance adjustments.

## Epoch test

T allows the trait to influence niche drift, N the reverse, S correlated innovations alone. Two letters denote older then younger processes. TT and NN allow coupling strength to change while its direction is fixed. TN is the target. These are global time intervals including branches crossing the cutoff. They are distinct from binning nodes by age. Each model has correlated diffusion. In standardized diffusion units the restoring matrix has diagonal a,b and one off-diagonal -k sqrt(ab) at row 2 column 1 for T, row 1 column 2 for N. Coupling is signed and bounded at +/-2, innovation correlation at +/-0.98. A fitted path need not be positive or distinguishable from zero. No two-way drift within an epoch.

Half-lives are plug-in univariate OU estimates on powers of two from 0.125 to 256 Myr, held constant across epochs. Diffusion scales are profiled analytically. At the transition the state has the stationary covariance of the old process. Its deviation from the new stationary covariance propagates through the recent transition matrix on both sides. Cross-tip covariance uses each pair's split date. verify.py checks 24 cases against dense covariance calculations. report.py retries failed optimization by Powell. Local solutions and boundaries remain possible. AICc is approximate, counting two rates, two scales, rho and fitted drift coefficients with species count as sample size.

result.csv shows alternative minus TN AICc, positive favoring TN. vs_fixed uses the best of S,T,N per tree. gain2 counts improvements >2 against this set, unique2 against every competitor. retention is the median slowest diagonal decay factor 2^(-cut/max half-life), a diagnostic, not a proportion of variance. Tiny values imply limited information on old coupling. Sensitivities use trees 0,4,8,12,16. Trees share data.

null.csv assesses old minus recent PIC correlation under a homogeneous fitted shared-innovation OU. Simulate 999 replicates per pair per tree, reapply the nuisance projection and contrasts, compare two tails, BH within each tree over 11 pairs. Conditional plug-in diagnostic, not a test of causal order. No parameter refitting or observational uncertainty in the simulations.

## Readout

At 10 Ma none of 220 primary tree-by-pair comparisons favor TN by >2 AICc over the best constant fit. None favor it uniquely by >2 under any sensitivity. Poor early identifiability is a central limitation. Climate breadth does not support the expansion hypothesis. Food plant height shows the largest old–recent contrast difference (median 0.645, median conditional p 0.034, median BH q 0.251, 6/20 trees q<0.05). Treat as exploratory. For capture the high same-genus coefficient 0.948 coexists with 43% sign agreement. As a post hoc influence check, filtering adjusted capture rows of genus_pairs.csv by excluding Phyllostomus lowers the median through-origin correlation of dt/sqrt(age) and dn/sqrt(age) to 0.561. Also excluding Artibeus reduces it to 0.114. These are deletions of contrasts, not tree refits.
