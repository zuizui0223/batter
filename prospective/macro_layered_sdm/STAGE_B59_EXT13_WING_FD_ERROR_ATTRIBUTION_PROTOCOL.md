# B59-EXT13 — Where the fixed wing-diversity transfer gain and failures occur

2026-12-06 JST. Freeze before calculating any new EXT13 component or pair attribution. This is a **post-EXT12 descriptive decomposition**, chosen after seeing the completed EXT12 regional errors. It is not a new primary ecological hypothesis test or an independent replication. No models, predictions, support gates, significance tests or adoption decisions are changed.

## 1. One question and fixed comparison

EXT12's continuous phylogenetic predictor (PHY) reduces aggregate cell wing-diversity MSE by 14.03% relative to its family/genus predictor (TAX), but worsens in Africa and Australasia. Individual trait-mean prediction favors TAX in five of six windows, while cell-Q prediction favors PHY in four. Where, in the fixed species-pair composition and predicted mean/covariance terms, do these differences occur?

The focal comparison is **TAX minus PHY squared error of wing Rao Q**. Positive gain favors PHY. IID is retained as historical context only, without a new decomposition. EXT12's broad-transfer non-adoption remains unchanged, whatever the components show.

Recent parallel work already completed food-background-conditioned composition prediction in B60D. B58R already expanded the fruit roster and still had six informative geographic groups. V4/V26/V29 already tested related geographic taxonomic/functional replacement questions. Those routes are not reopened by substituting a beta-diversity index. The resource-source support audit is an ancillary selection receipt, not a new effect test.

## 2. Immutable sources, units and weights

- EXT12 completed release: `zuizui0223/batter` commit `8a3523f2a172ada46316eb57dc21468b9e2e6d0e`, directory `prospective/macro_layered_sdm/ext12_phylogenetic_fd_transfer`.
- Its `release_manifest.json` SHA256: `4b31ec843c6f0cb0b547aec8d89b1b9b8a7abbb621b0fca0b574753597b1c2cd`. Verify the hashes of every EXT12 member consumed by EXT13. Required members include measured species, all six held-moment NPZs, source/support receipts, cell/block/window predictions, fitted-model receipts, full result, species forecasts and independent-review diagnostics.
- B54 original range ZIP, artifact `15909063358`, SHA256 `1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f`; `all_bat_range_cache.npz` SHA256 `dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8`.

Use exactly the EXT12 primary **7,976 cells, 243 active measured taxa, six geographic windows and 231 aligned 8 by 8 blocks**. No support expansion, minimum-count change, new habitat subset or performance-selected cohort is introduced. The full measured source roster has 264 taxa. The same region-specific predictions apply, including predictions for held taxa absent from scored cells; these inactive taxa have zero scoring weight.

Weights are equal cells within each block, equal blocks within each window, and equal windows globally. Thus regional cell weights sum to one; global cell weights are their regional weights divided by six. A species occurring in several windows has a different held prediction in each window. Never pool its predictions, pair-distance differences or error terms before calculating the region-specific quantity.

Raw-log means and axis covariance are transformed with the original B57 mean/SD saved in EXT12. Wing squared distance is the **sum across the two standardized axes**, matching EXT12/B58V. All source labels and species order are exact. No reconstruction of actual height, occupation or abundance is attempted.

## 3. Exact cell and pair accounting

Partition every distinct species pair into exactly one source-taxonomic class:

| Class | Definition |
|---|---|
| BF | Different families |
| BG | Same family, different genera |
| WG | Same genus |

These labels are ranks in the source taxonomy, not chronological age bins or equal evolutionary distances. Genus membership must be consistent with family membership. The self-pair diagonal has zero distance and is excluded from these three classes. For a cell containing k measured taxa, each unordered distinct pair has weight `2/k^2`; total distinct-pair opportunity is `1-1/k`.

For model m and held-window species pair i,j, split its expected squared distance into:

- Mean component: `Dmean_mij = ||mu_mi-mu_mj||^2`.
- Conditional-covariance component: `Dcov_mij = trace(S_m) * (C_mii+C_mjj-2*C_mij)`.

C is the saved universal-kriging row covariance, including the common-intercept estimation term; S is the saved two-axis covariance after unit conversion. Retain the off-diagonal Cij. These are plug-in conditional moments, not uncertainty integrated over covariance parameters or individual source trees.

For each cell and class, save observed Q, pair opportunity, and both predicted components for TAX and PHY. Their three-class sums must reproduce the original cell observed Q, predicted Q, and separate mean/covariance components. No new prediction is fitted.

Let `e_T=Q_T-Q_obs`, `e_P=Q_P-Q_obs`, and `F=e_T+e_P`. Then the original cell error gain obeys:

`G=e_T^2-e_P^2=(Q_T-Q_P)*F`.

For each class g and component h (mean or covariance), define

`gain_g,h=(Q_T,g,h-Q_P,g,h)*F`.

The **six signed contributions sum exactly to G**. Apply the original hierarchical weights to obtain block, window and equal-window global contributions. Negative components oppose the total gain; positive and negative components can cancel. Report absolute signed MSE contributions and their closure, not causal percentages or explained evolutionary variance. Ratios with a small or zero net gain are not a primary presentation.

As a separate diagnostic, each model's three class-specific Q biases `b_m,g=Q_m,g-Q_obs,g` sum to e_m. The products `loss_m,g=b_m,g*e_m` sum to that model's squared error. This loss allocation and the symmetric gain allocation above distribute cross-terms differently. **A class's TAX loss contribution minus its PHY loss contribution is not required to equal that class's gain contribution.** Only each complete partition's appropriate total must agree.

For unordered pair i,j in window r, calculate

`a_rij = sum_cells regional_weight_c * F_c * 2 I_ci I_cj / k_c^2`.

Then `a_rij*(D_T,r,ij,h-D_P,r,ij,h)` is its regional contribution for component h. Aggregate these already evaluated products across windows with weight 1/6. Do not aggregate a_rij first and multiply by one shared distance difference: the predictions change by window. Save all co-mapped pairs and their opportunity, observed/predicted distance components and signed gain.

Allocate half of each pair's contribution to each endpoint species, separately by window before global averaging. This is an explicit accounting convention, not a species' causal influence or a leave-species-out experiment. Save the full tables. Fixed summaries show the five pairs and five species with largest absolute net gain in each window and globally, with lexicographic species names breaking exact ties. Do not convert this ranking into tests of those taxa or drop cancelling components.

## 4. Fixed diagnostic for species means and weighting

The earlier equal-active-species point-prediction MSE and the geographic cell-Q loss have different weights and endpoints. Preserve and replay the earlier species diagnostic. Also compute the point-prediction diagnostic under the same cell-induced species weights as the primary geography:

`u_ri = sum_cells regional_weight_c * I_ci/k_c`.

Within a window, sum_i u_ri=1. Use each window's own prediction before averaging window errors globally. For each model and cell, using `epsilon_i=mu_i-z_i`, save:

- Point MSE: `sum_i p_i ||epsilon_i||^2 / 2`.
- Centroid error: `||sum_i p_i epsilon_i||^2 / 2`.
- Centered error: point MSE minus centroid error.

These are mean errors across the two axes, preserving the earlier individual-trait diagnostic's convention; Q instead sums axis squared distances. Point MSE equals centroid plus centered error in every cell. Its regional weighted average equals the u-weighted species MSE. Record equal-species versus geographic-weighted rankings without treating either as a replacement primary result.

This readout prevents attributing the ranking difference solely to the predictive covariance when spatial weighting or a common displacement of predicted trait means also matters. Centered point error is not the same quantity as mean-only Q error. No new statistical test or empirical model selection follows this diagnostic.

## 5. Outputs, verification and interpretation

Save source/member receipts, unchanged support, full cell components and fixed point-error diagnostics, block/window/global partitions, all pair/species accounting, deterministic top-five readouts, software versions and machine-readable closure checks. Export a native-grid attribution artifact with exact transform/CRS and only the original 7,976 supported pixels, plus a figure of regional signed contributions. Preserve signed values and show the full regional exceptions.

Numerical gates: all input hashes and archive CRC; exact names, taxonomy, masks and counts; source range/roster matching; zero self distance; exhaustive class partition; class and mean/covariance Q closure; cell gain and model-loss closure; block/window/global equality to EXT12 scores; direct cell versus pair-coefficient attribution; pair versus half-endpoint species sums; point/centroid/centered closure; source equal-species diagnostic replay; and native-grid readback. Require absolute numerical discrepancies <=1e-9 with relative tolerance 1e-9 for quantities beyond unit scale; disclose actual maxima. No denominator is silently replaced.

A separate implementation must reconstruct the new accounting from fixed original range bytes, observed traits and saved EXT12 moments without importing the production module. It must not fit models, rerun optimizers or generate a new null. Synthetic checks may verify identities before empirical accounting. Numerical failure leads to diagnosis, not a change of ecological endpoint or support.

The final statement concerns where **these fixed predictions** improve or fail across potential assemblages. Pair contributions cannot establish competition, adaptation, detection effects, realized local coexistence or calibrated vertical niches. The average K is a model input, and taxonomic class labels do not measure branch ages. EXT12's no-adoption decision remains in force. All work stays on `prospective/dual-role-foliage-external-20261206`, with no main merge.
