# B59-EXT12 — Predicting measured wing diversity without target-region wing measurements

Frozen 2026-12-06 JST before fitting any EXT12 trait model or calculating its prediction errors. Work remains on `prospective/dual-role-foliage-external-20261206`; main is unchanged. This is a new macro prediction endpoint using existing sources, not independent field replication. Earlier negative foliage, vertical allocation and resource-mechanism decisions remain unchanged.

## 1. Question and distinction from completed work

Can continuous phylogenetic covariance predict the within-cell diversity of measured wing forms when **every measured species mapped anywhere in the target geographic window is excluded from training**? Compare its expected Rao Q with an exchangeable species baseline and a family/genus covariance baseline. This tests a possible substitute for missing measured functional information, not a forest-structure response or observed bat height.

B55/B57/B58X partitioned known trait geography using taxonomy; earlier V11/V27 used clade-centroid CWM or local replacement endpoints. B60A/B tested wing/acoustic association and forest disparity. Current parallel B60C uses saved fruit-resource forecasts and botanical-area marginal composition. None of these audited endpoints is this complete target-species exclusion and conditional mean-plus-covariance prediction of native-cell wing Q. The overlap audit covers the relevant current protocols/scripts, not every historical commit.

## 2. Immutable inputs and support-only audit

| Input | Artifact | ZIP SHA256 |
|---|---:|---|
| B57 measured wing mapping and original axis scales | 15911971675 | `8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213` |
| B54 species range cache | 15909063358 | `1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f` |
| B8 recovered phylogenetic covariance | 15738118665 | `a5d1f6621547da3ed843b1b01dab0493c3da717913f39e06867a26688cafea6b` |
| B58V verified native atlas and support masks | 15977111477 | `61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1` |

Required NPZ members: range SHA256 `dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8`; tree SHA256 `cb237a6d4d097b4b47c4ec376feb342ee519228f3b3821311952899f010a1753`. Verify archive hashes/CRC and save all used member hashes. Range dimensions are 142 by 360, EPSG:6933, 1,141 positive-range taxa, 335,117 incidences and 15,206 positive cells; the atlas includes seven extra zero-richness rows. Exact species order and all native richness counts must replay.

All 264 complete positive AR/WL taxa in B57 have exact names in the 285-tip B8 covariance. No name rescue or trait imputation is added. K is the mean of 20 root-depth-normalized covariance matrices from source tree draws 25,75,...,975. Original tree SHA256 is `85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1`. K is symmetric, positive definite and has unit diagonal. Its distance `2(1-Kij)` is a normalized covariance distance, not divergence time in years; individual tree-draw covariance matrices are not available in this artifact. No tree-uncertainty interval is invented.

Use the six original geographic windows and exact native cells with at least five measured taxa and at least 25% of all mapped richness measured. Exclude the atlas label `other`. A window needs at least 100 such cells and ten aligned 8 by 8 native-grid blocks. Support-only counts before fitting:

| Window | Primary cells | 8 by 8 blocks | All measured taxa excluded | Training taxa |
|---|---:|---:|---:|---:|
| Africa | 2,257 | 59 | 80 | 184 |
| Australasia | 611 | 27 | 43 | 221 |
| East Asia | 911 | 33 | 76 | 188 |
| Europe | 937 | 27 | 28 | 236 |
| North America | 1,421 | 42 | 64 | 200 |
| South America | 1,839 | 43 | 53 | 211 |

Total primary cells: **7,976**. The excluded roster is the union across **all atlas cells in that window**, including cells below the scoring coverage threshold. Training uses the remaining members of the fixed 264-species source roster, one row per species; no target-species measurements enter fitting. Record exact held/training identities, their zero overlap, family/genus novelty and coverage. Minimum training support is 50 taxa, ten genera and three families. Windows are geographic conventions, not complete continental boundaries or independent source replicates.

## 3. Three fixed covariance models

Fit raw two-dimensional log(AR), log(WL) in each training roster using a matrix-normal model with one unknown intercept per axis and a common species covariance V. Estimate the full 2 by 2 axis covariance S. Do not select predictors, tune by held errors or use target traits for standardization.

1. **IID:** V=I, an exchangeable species reference.
2. **TAX:** V=w0 I+wF F+wG G, where F/G indicate identical source family/genus; nonnegative weights sum to one and w0>=1e-6.
3. **PHY:** V=(1-lambda)I+lambda K, lambda in [0,1].

For each admissible covariance, GLS estimates the intercept b; with R=Y-1b, estimate S=R'V^-1R/(n-1). Minimize the profiled REML objective `2 log|V| + 2 log(1'V^-1 1) + (n-1) log|S|`. Optimization is deterministic, training-only, with recorded starts, boundary candidates, objectives and convergence. PHY searches its bounded interval and endpoints; TAX searches its simplex from multiple fixed starts, includes all three edges and the IID vertex. Invalid matrices or rank-deficient S are explicit failures. No undocumented jitter, covariance repair, or fallback promoted to a successful model. A strictly positive definite K permits the lambda=1 endpoint. Estimated mixture weights are model parameters, not evolutionary rates, heritability, or causal variance attribution.

For held taxa H and training taxa T, use universal kriging:

`m_H = 1 b + V_HT V_TT^-1 (Y_T-1b)`

`C_H = V_HH - V_HT V_TT^-1 V_TH + h h'/(1' V_TT^-1 1)`

where `h=1_H-V_HT V_TT^-1 1_T`. C_H is the conditional row covariance and the trait covariance is C_H times S. The last term includes uncertainty in the common intercept. S and covariance parameters are plug-in estimates; their estimation uncertainty is not integrated. The Gaussian separable covariance assumption is a prediction model, not evidence for Brownian evolutionary dynamics or a complete biological model.

Only after prediction, transform m and S into the fixed B57 full-source standardized log-axis units. The B57 mean/SD define the already existing Q endpoint; they are not supplied to model fitting. All three models use the same units and scoring roster.

## 4. Expected diversity and evaluation

Within each scored cell c, p_i=1/k_c for its measured, mapped species, and zero otherwise. The observed endpoint is squared-Euclidean wing Rao Q, `Q_c=sum_ij p_i p_j ||z_i-z_j||^2`. The two squared axis differences are summed, as in B58V, rather than averaged as in the earlier B57 cell-Q export. The fixed scale is inherited from B57, not that earlier factor-of-two convention. Conditional expected pair distance is

`||m_i-m_j||^2 + trace(S) (C_ii+C_jj-2 C_ij)`.

Therefore predicted Q is

`2 [sum_i p_i ||m_i||^2 - ||sum_i p_i m_i||^2 + trace(S){sum_i p_i C_ii - p' C p}]`.

Retain the predicted-mean component and conditional-covariance component separately. Using only imputed trait means would erase unresolved diversity, including giving zero diversity for the IID reference; that plug-in component is a diagnostic, never the primary forecast. Q is diversity of the measured subset in range-defined potential assemblages, not abundance-weighted local functional diversity.

Primary loss is squared error of expected Q. Give equal weight to cells within each aligned 8 by 8 block, blocks within window, and the six windows. Compare PHY with both IID and TAX on identical held cells; record MSE, signed mean error, each window's loss, block improvement counts, and leave-one-window-out mean loss differences. These are held-species prediction scores; thousands of mapped cells are not thousands of independent trait measurements. No pair-wise or cell-wise p values will be calculated.

The broad-transfer adoption screen requires all six windows to complete with 100% paired prediction coverage on their fixed scoring cells, lower equal-window PHY MSE than both baselines, **and lower PHY MSE than both baselines in every window**. A numerical fit or prediction failure is a fold failure; it cannot be hidden by dropping its cells. Failure does not prove phylogeny contains no functional information; it prevents adopting this model as a consistent general substitute for missing measured wing diversity. Any smaller-scope gain remains descriptive, with the failing windows visible. No subset chosen by performance replaces this screen.

Fixed secondary readouts use exactly the same forecasts, with no refitting: (a) primary cells with >=50% measured coverage; (b) primary cells carrying the original B58V forest-quality mask. Keep their original range-window labels; no extra regional-selection rule or new hypothesis test. Report their changed support and do not use them to reverse the primary decision. Record species-level prediction errors as diagnostics, not a second primary endpoint.

## 5. Release and numerical verification

Save source receipts, exact support and folds, the measured source catalogue, fitted parameter/optimization records, held trait means and conditional covariance matrices, native-cell observed/predicted Q and both prediction components, block and window scores, full result JSON, a native-grid map and a compact figure. Do not redistribute raw range masks. The archive is sufficient to replay expected Q from its exported held moments and cell summaries; the pinned range artifact supports independent reconstruction of incidence.

Required checks: hashes/CRC; range and atlas census; all 264 name matches; K symmetry/diagonal/eigenvalues; train/held disjointness; B58V known-wing Q replay on common cells; observed and predicted pair-versus-moment identities; conditional covariance positive semidefiniteness; prediction-component closure; deterministic optimization diagnostics; and an independent replay from exports. Treat numerical failures as implementation defects, not reasons to alter the scientific endpoint. A source or support failure is an explicit stop. No successful prior analysis is refitted, no held-result-driven tuning is allowed, and no merge to main is included.
